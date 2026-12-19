#!/usr/bin/env python3
"""Freeze a count-supported gnomAD REF/ALT pair, then query All of Us at the same position."""
import argparse
import bisect
import csv
import fcntl
import gzip
import heapq
import json
import math
import os
import runpy
import tempfile
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import numpy as np
from scipy.stats import t
from avi_scan import query_file, resolve_vcf
from output_layout import data_path
from research_common import (Intervals, atomic_json, bed_rows, chromosomes, identity,
                             number, stable_hash, write_tsv)

HERE = Path(__file__).resolve().parent
FastaContext = runpy.run_path(str(HERE / '0.common.py'))['FastaContext']
BASES = set('ACGT')
COMP = str.maketrans('ACGT', 'TGCA')
BINS = ['01_05', '05_10', '10_20', '20_30', '30_40', '40_50']
BAD = {'REF_conflict', 'filtered_record_at_site', 'mixed_or_duplicate_ALT_record',
       'conflicting_ALT_summary', 'conflicting_or_invalid_ALT_summary', 'invalid_AC_AN_AF',
       'ALT_AC_sum_exceeds_AN'}
H1 = ['chrom','context','anchor','AN_bin','MAF_bin','impact','tested','extra_one','extra_two']
H2 = ['chrom','context','anchor','AN_bin','MAF_bin','score','n','winner_first','closer_first','wins']
QC = ['chrom','MAF_bin','reason','n']
PANEL = ['chrom','pos','ref','anchor','extra','rival','population','eligible_on_chrom','sampled_on_chrom']


def pop_rows(path, chrom, population):
    # Other ancestry rows dominate the file. Decode only the requested population.
    wanted = population.encode()
    with gzip.open(path, 'rb') as f:
        fields = next(f).decode().rstrip('\r\n').split('\t')
        pop_col = fields.index('population')
        prev = 0
        for line in f:
            if line.split(b'\t', pop_col + 1)[pop_col] != wanted:
                continue
            row = dict(zip(fields, line.decode().rstrip('\r\n').split('\t'), strict=True))
            pos = int(row['pos'])
            if pos <= prev or row['chrom'] != chrom:
                raise ValueError(f'Unsorted, duplicate or wrong chromosome in {path}: {pos}')
            prev = pos
            yield pos, row


def sources(root, target, pop, selected):
    store = root / target
    locations = (data_path(store, 'qc'), store/'qc', store/'metadata')
    manifest = next((d/'manifest.json' for d in locations if (d/'manifest.json').is_file()), None)
    if manifest is None:
        raise FileNotFoundError(f'Missing completed step 3 manifest for {target} under {store}')
    meta = json.loads(manifest.read_text())
    if (meta.get('status'),meta.get('build'),meta.get('target')) != ('complete','GRCh38',target) or pop not in meta['populations']:
        raise ValueError(f'Check build, cohort and population in {manifest}')
    paths = {}
    for entry in meta['shards']:
        chrom = entry['chrom']
        if chrom in selected:
            recorded = Path(entry['file'])
            local = store / 'shards' / recorded.name
            paths[chrom] = local if local.is_file() else store / recorded
    if set(paths) != set(selected) or not all(p.is_file() for p in paths.values()):
        raise ValueError(f'Missing requested chromosome in {store}')
    return paths


def anchor(row, min_an):
    ref, alt = row['ref'], row['alts']
    if (row['count_mode'] not in ('joint_VCF_record','joint_declared_counts') or
        row['ref_evidence'] != 'observed' or alt not in BASES or ref not in BASES or
        alt == ref or BAD.intersection(row['flags'].split(';'))):
        return None
    an, ac, rc = map(int, (row['AN'], row['alt_acs'], row['ref_ac']))
    if ac + rc != an or min(ac, rc) <= 0 or an < min_an:
        return None
    maf = min(rc, ac) / an
    if maf < .01:
        return None
    return BINS[bisect.bisect_right([.05,.10,.20,.30,.40], maf)], an.bit_length()-1


def ascertain(row, ref, alt, threshold):
    if row['ref'] != ref:
        return 'peer_REF_mismatch', None
    if row['count_mode'] != 'AF_only' or BAD.intersection(row['flags'].split(';')):
        return 'peer_QC', None
    bases = row['alts'].split(',')
    af = [number(s) for s in row['alt_afs'].split(',')]
    if (len(bases)!=len(af) or len(set(bases))!=len(bases) or not set(bases)<=BASES-{ref}
        or any(v is None or not 0 <= v <= 1 for v in af)):
        return 'peer_incomplete', None
    freq = dict(zip(bases,af))
    if freq.get(alt, 0) < threshold:
        return 'peer_anchor_not_confirmed', None
    rest = {b:v for b,v in freq.items() if b!=alt and v>0}
    called = [b for b,v in rest.items() if v>=threshold]
    # For the choice test the rival must not be reported positive, even below cutoff.
    winner = called[0] if len(called)==len(rest)==1 else '.'
    return 'peer_anchor_confirmed', (len(called),winner)


def canonical(context, base):
    return base.translate(COMP) if context[1] in 'AG' else base


def export_counts(path, fields, data):
    rows = (list(key) + (list(value) if isinstance(value,list) else [value])
            for key,value in sorted(data.items()))
    write_tsv(path, fields, rows)


def scores_for(row, field):
    if not row:
        return {}
    keys = row['alts'].split(',')
    values = [number(s) for s in row[field].split(',')]
    if values == [None]:
        return {}
    if len(keys)!=len(values) or len(set(keys))!=len(keys):
        raise ValueError('Malformed Atlas row at '+row['pos'])
    return dict(zip(keys,values))


def scan_chr(chrom, *, args, inputs):
    gn, ao, atlas = inputs[chrom]
    out = args.out
    shard = out/'shards'/chrom
    shard.mkdir(parents=True,exist_ok=True)
    masks = args.exclude_bed
    with (shard/'lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        request = dict(inputs=[identity(p) for p in (gn,ao,atlas,args.fasta,*masks,
                      __file__,HERE/'avi_stream.cpp',HERE/'avi_scan.py',HERE/'0.common.py')],
                      population=args.population, min_an=args.min_an, af=args.peer_af,
                      phred_cut=args.phred_cut, panel_per_chrom=args.panel_per_chrom)
        receipt = shard/'complete.json'
        outputs = ['counts.tsv','choice.tsv','qc.tsv','profile_targets.tsv']
        if receipt.is_file() and json.loads(receipt.read_text())==request and all((shard/p).is_file() for p in outputs):
            return
        # Aggregators take their inputs from this run's returned chromosome list.
        receipt.unlink(missing_ok=True)
        with tempfile.TemporaryDirectory(dir=shard) as tmp:
            tmp = Path(tmp)
            mask = Intervals((c,s,e,'excluded') for bed in masks for c,s,e,_ in bed_rows(bed,'excluded')
                             if c.removeprefix('chr')==chrom.removeprefix('chr'))
            qc = Counter()
            panel=[]
            panel_eligible=0
            peer = iter(pop_rows(ao,chrom,args.population))
            other_pos, other = next(peer,(math.inf,None))
            with FastaContext(args.fasta) as fasta, (tmp/'anchors').open('w') as f, (tmp/'pos').open('w') as positions:
                write = csv.writer(f,delimiter='\t',lineterminator='\n')
                for pos,row in pop_rows(gn,chrom,args.population):
                    a = anchor(row,args.min_an)
                    if a is None:
                        continue
                    band, an_bin = a
                    qc[chrom,band,'gnomad_anchor']+=1
                    if mask.labels(chrom,pos-1):
                        qc[chrom,band,'masked']+=1
                        continue
                    while other_pos < pos:
                        other_pos,other = next(peer,(math.inf,None))
                    if other_pos!=pos:
                        qc[chrom,band,'no_peer_row']+=1
                        continue
                    ref,alt = row['ref'], row['alts']
                    reason, outcome = ascertain(other,ref,alt,args.peer_af)
                    qc[chrom,band,reason]+=1
                    if outcome is None:
                        continue
                    context = fasta.context(chrom,pos)
                    if context[1]!=ref:
                        raise ValueError(f'FASTA mismatch {chrom}:{pos}')
                    if set(context)-BASES:
                        qc[chrom,band,'ambiguous_flank']+=1
                        continue
                    write.writerow([pos,ref,alt,context,an_bin,band,*outcome])
                    positions.write(f'{pos}\n')
            peer.close()
            score_path = tmp/'scores'
            if (tmp/'pos').stat().st_size:
                query_file(atlas,chrom,tmp/'pos',score_path,out/'bin')
            else:
                score_path.write_text('chrom\tpos\tref\talts\tavi_phred\tsplice\n')
            counts = defaultdict(lambda:[0,0,0])
            choice = defaultdict(lambda:[0,0,0.,0.])
            with (tmp/'anchors').open() as f, score_path.open() as h:
                atlas_rows = iter(csv.DictReader(h,delimiter='\t'))
                s = next(atlas_rows,None)
                for pos,ref,alt,ctx,an,band,n,winner in csv.reader(f,delimiter='\t'):
                    pos,n = int(pos),int(n)
                    if s and int(s['pos']) < pos:
                        raise ValueError(f'Unordered or duplicate Atlas match {chrom}:{pos}')
                    site = s if s and int(s['pos'])==pos else None
                    if site:
                        if site['ref']!=ref or not set(site['alts'].split(','))<=BASES-{ref}:
                            raise ValueError(f'Atlas allele disagreement {chrom}:{pos}')
                        s = next(atlas_rows,None)
                    predictions = scores_for(site,'avi_phred')
                    top = predictions.get(alt)
                    impact = 'missing' if top is None else 'high' if top>=args.phred_cut else 'lower'
                    oriented = ctx.translate(COMP)[::-1] if ref in 'AG' else ctx
                    key = (chrom,oriented,canonical(ctx,alt),int(an),band)
                    cell = counts[key+(impact,)]
                    cell[0]+=1
                    cell[1]+=int(n==1)
                    cell[2]+=int(n==2)
                    if winner=='.':
                        continue
                    rivals = sorted(BASES-{ref,alt},key=lambda b:canonical(ctx,b))
                    panel_eligible+=1
                    item=(-stable_hash('allele3-signed-v1',chrom,pos),int(pos),ref,alt,winner,
                          next(b for b in rivals if b!=winner))
                    if len(panel)<args.panel_per_chrom:
                        heapq.heappush(panel,item)
                    elif item>panel[0]:
                        heapq.heapreplace(panel,item)
                    first = int(winner==rivals[0])
                    for scale,scores in [('PHRED',predictions),('SPLICE',scores_for(site,'splice'))]:
                        if any(scores.get(b) is None for b in BASES-{ref}):
                            qc[chrom,band,'choice_missing_'+scale]+=1
                            continue
                        d0,d1 = (abs(scores[b]-scores[alt]) for b in rivals)
                        pref = .5 if math.isclose(d0,d1,rel_tol=1e-12,abs_tol=1e-14) else float(d0<d1)
                        cell = choice[key+(scale,)]
                        for i,v in enumerate((1,first,pref,pref if first else 1-pref)):
                            cell[i]+=v
                if s:
                    raise ValueError('Unconsumed Atlas rows')
            export_counts(tmp/outputs[0],H1,counts)
            export_counts(tmp/outputs[1],H2,choice)
            export_counts(tmp/outputs[2],QC,qc)
            write_tsv(tmp/outputs[3],PANEL,([chrom,*item[1:],args.population,panel_eligible,len(panel)]
                      for item in sorted(panel,key=lambda x:x[1])))
            for name in outputs:
                os.replace(tmp/name,shard/name)
            atomic_json(receipt,request)
            print(chrom,'complete',sum(v[0] for v in counts.values()),flush=True)


def group_rows(root, selected, name):
    rows = []
    for chrom in selected:
        with (root/'shards'/chrom/name).open() as f:
            rows.extend(csv.DictReader(f,delimiter='\t'))
    return rows


def occurrence_rows(rows, stratify):
    """Direct standardization over chromosome, oriented change/context and AN band."""
    cells=4 if stratify else 2
    groups=defaultdict(lambda: np.zeros((cells,3)))
    for r in rows:
        if r['MAF_bin'] not in (BINS[0],BINS[-1]) or (stratify and r['impact']=='missing'):
            continue
        key=(r['chrom'],r['context'],r['anchor'],r['AN_bin'])
        i=int(r['MAF_bin']==BINS[-1])*(2 if stratify else 1) + int(stratify and r['impact']=='high')
        groups[key][i] += [int(r[c]) for c in H1[-3:]]
    # Each supported stratum contributes all exposure cells with the same weight.
    partial=defaultdict(lambda: np.zeros((cells,4)))
    for (chrom,*_), table in groups.items():
        n=table[:,0]
        w=n.min()
        if w>0:
            partial[chrom] += np.column_stack((n, np.full(cells,w),
                                  w*table[:,1:].sum(axis=1)/n, w*table[:,2]/n))
    def log_ratio(table, numerator, denominator, column):
        a,b=table[numerator,column],table[denominator,column]
        return math.log(a/b) if min(a,b)>0 else math.nan
    for column,outcome in enumerate(('any_additional','both_additional'),2):
        if stratify:
            contrasts=[('balanced_vs_low_MAF_lower_impact',(2,0)),
                       ('balanced_vs_low_MAF_high_impact',(3,1)),
                       ('high_over_lower_impact_ratio_of_RRs',(3,1,2,0))]
        else:
            contrasts=[('balanced_vs_low_MAF_all',(1,0))]
        for label,indices in contrasts:
            def stat(table):
                value=log_ratio(table,*indices[:2],column)
                if len(indices)==4:
                    value-=log_ratio(table,*indices[2:],column)
                return value
            n=sum(int(a[:,0].sum()) for a in partial.values())
            yield interval_row(outcome,label,partial,n,stat,ratio=True)


def interval_row(endpoint,contrast,partial,n,stat,ratio=False):
    m=len(partial)
    point=lo=hi=math.nan
    if m:
        total=sum(partial.values())
        point=stat(total)
        if m>=3 and math.isfinite(point):
            deleted=[stat(total-block) for block in partial.values()]
            if np.all(np.isfinite(deleted)):
                width=t.ppf(.975,m-1)*math.sqrt((m-1)*np.var(deleted))
                lo,hi=point-width,point+width
    if ratio:
        point,lo,hi=map(math.exp,(point,lo,hi))
    return [endpoint,contrast,'ratio' if ratio else 'fraction',point,lo,hi,n,m]


def choice_rows(rows):
    # Each per-chromosome cell already has one oriented context, anchor, AN and MAF band.
    partial=defaultdict(lambda:defaultdict(lambda:np.zeros(3)))
    for r in rows:
        n,first,closer,wins=(float(r[c]) for c in H2[-4:])
        expected=(first*closer + (n-first)*(n-closer))/n
        partial[r['score']][r['chrom']] += [n,wins,expected]
    for scale in ('PHRED','SPLICE'):
        chroms=partial[scale]
        n=sum(int(v[0]) for v in chroms.values())
        for key,stat in [('closer_fraction_ties_half',lambda x:x[1]/x[0]),
                         ('context_null_fraction',lambda x:x[2]/x[0]),
                         ('excess_over_context_null',lambda x:(x[1]-x[2])/x[0])]:
            yield interval_row(scale,key,chroms,n,stat)


def summarize(root, selected, dest):
    h1=group_rows(root,selected,'counts.tsv')
    h2=group_rows(root,selected,'choice.tsv')
    qc=group_rows(root,selected,'qc.tsv')
    out=[*occurrence_rows(h1,False),*occurrence_rows(h1,True),*choice_rows(h2)]
    raw=defaultdict(lambda:[0,0,0])
    for r in h1:
        cell=raw[r['MAF_bin'],r['impact']]
        for i,c in enumerate(H1[-3:]):
            cell[i]+=int(r[c])
    riskrows=[[*k,n,a,b,(a+b)/n,b/n] for k,(n,a,b) in sorted(raw.items())]
    write_tsv(dest/'rates.tsv',['MAF_bin','impact','tested','extra_one','extra_two','risk_any','risk_both'],riskrows)
    write_tsv(dest/'estimates.tsv',['endpoint','contrast','scale','estimate','ci_low','ci_high','n_sites','n_chromosomes'],out)
    write_tsv(dest/'eligibility.tsv',QC,qc)
    write_tsv(dest/'profile_targets.tsv',PANEL,group_rows(root,selected,'profile_targets.tsv'))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--summary-root',type=Path,required=True)
    p.add_argument('--atlas',type=Path,required=True)
    p.add_argument('--fasta',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--exclude-bed',type=Path,action='append',default=[])
    p.add_argument('--population',default='ALL')
    p.add_argument('--chromosomes',default='autosomes')
    p.add_argument('--min-an',type=int,default=10000)
    p.add_argument('--peer-af',type=float,default=.0001)
    p.add_argument('--phred-cut',type=float,default=10)
    p.add_argument('--panel-per-chrom',type=int,default=100)
    p.add_argument('--workers',type=int,default=1)
    args=p.parse_args()
    if args.min_an<2 or args.panel_per_chrom<1 or not 0<args.peer_af<=1 or args.workers<1 or not math.isfinite(args.phred_cut):
        p.error('Invalid thresholds or worker count')
    selected=chromosomes(args.chromosomes)
    if any(x[3:] not in map(str,range(1,23)) for x in selected):
        p.error('Use autosomes')
    gn=sources(args.summary_root,'gnomad',args.population,selected)
    ao=sources(args.summary_root,'allofus',args.population,selected)
    inputs={c:(gn[c],ao[c],resolve_vcf(args.atlas,c)) for c in selected}
    args.out.mkdir(parents=True,exist_ok=True)
    # A second invocation writing the same summary must finish before this one starts.
    with (args.out/'run.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        with ProcessPoolExecutor(max_workers=min(len(selected),args.workers)) as pool:
            list(pool.map(partial(scan_chr,args=args,inputs=inputs),selected))
        with tempfile.TemporaryDirectory(dir=args.out) as stage:
            # Summarize directly from the selected complete shards into staged files.
            stage=Path(stage)
            summarize(args.out,selected,stage)
            for name in ('rates.tsv','estimates.tsv','eligibility.tsv','profile_targets.tsv'):
                os.replace(stage/name,args.out/name)
        atomic_json(args.out/'settings.json',dict(population=args.population,chromosomes=selected,
                    min_gnomad_AN=args.min_an,min_peer_AF=args.peer_af,high_PHRED=args.phred_cut,panel_per_chrom=args.panel_per_chrom,
                    masks=list(map(str,args.exclude_bed)),summary_root=str(args.summary_root),
                    atlas=str(args.atlas),fasta=str(args.fasta)))
    print(args.out/'estimates.tsv',flush=True)

if __name__=='__main__':
    main()
