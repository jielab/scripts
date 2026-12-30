"""Match each extra-positive anchor to up to K peer-confirmed controls from its own discovery stratum."""
import argparse
import os
from concurrent.futures import ProcessPoolExecutor
from collections import Counter, defaultdict
import heapq
import json
from pathlib import Path
import sys

# Also support direct invocation outside the workflow launcher.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd
from cross_cohort_anchor import anchor, ascertain, canonical, COMP, pop_rows, sources
from research_common import Intervals, bed_rows, stable_hash
from shared import reference, stage, write

FIELDS=['chrom','pos','ref','anchor','context','AN_bin','band','extra_count','bases','clean_single','anchor_AF','minor_role']


def rows(gn, ao, chrom, cfg, fa, mask):
    peer=iter(pop_rows(ao,chrom,cfg['population']))
    match,other=next(peer,(float('inf'),None))
    for pos,row in pop_rows(gn,chrom,cfg['population']):
        discovery=anchor(row,cfg['min_gnomad_AN'])
        if discovery is None or mask.labels(chrom,pos-1):
            continue
        while match<pos:
            match,other=next(peer,(float('inf'),None))
        if match!=pos:
            continue
        ref,alt=row['ref'],row['alts']
        _,outcome=ascertain(other,ref,alt,cfg['min_peer_AF'])
        if outcome is None:
            continue
        ctx=fa.context(chrom,pos)
        if ctx[1]!=ref:
            raise ValueError(f'FASTA mismatch at {chrom}:{pos}')
        if set(ctx)-set('ACGT'):
            continue
        band,an=discovery
        canonical_ctx=ctx.translate(COMP)[::-1] if ref in 'AG' else ctx
        key=(canonical_ctx,canonical(ctx,alt),an,band)
        count,winner=outcome
        bases=','.join(sorted(b for b,f in zip(other['alts'].split(','),other['alt_afs'].split(','),strict=True)
                              if b!=alt and float(f)>=cfg['min_peer_AF']))
        ac,rc=int(row['alt_acs']),int(row['ref_ac'])
        minor='anchor' if ac<rc else 'ref' if rc<ac else 'tie'
        yield key,(chrom,pos,ref,alt,canonical_ctx,an,band,count,bases or '.',int(winner!='.'),ac/(ac+rc),minor)
    peer.close()


def draw(iterator, k, seed):
    # Two streaming passes. Only cases and up to K controls per case occupy memory.
    cases=defaultdict(list)
    totals=Counter()
    for key,r in iterator():
        totals[r[6],r[7]]+=1
        if r[7]:
            cases[key].append(r)
    selected=defaultdict(list)
    available=Counter()
    for key,r in iterator():
        if r[7] or key not in cases:
            continue
        available[key]+=1
        entry=(-stable_hash(seed,'control',r[0],r[1]),r)
        heap=selected[key]
        if len(heap)<k*len(cases[key]):
            heapq.heappush(heap,entry)
        elif entry>heap[0]:
            heapq.heapreplace(heap,entry)
    result=[]
    for key,events in cases.items():
        ordered=sorted(events,key=lambda r:stable_hash(seed,'case',r[0],r[1]))
        controls=sorted(selected[key],reverse=True)
        for i,event in enumerate(ordered):
            group=[r for _,r in controls[i::len(events)]]
            match_id=f'{event[0]}:{event[1]}'
            for r in [event,*group]:
                result.append([*r,match_id,len(group),available[key]])
    return result,totals


def draw_chromosome(task):
    c, gn, ao, cfg, masks, fasta_path, controls, seed = task
    mask = Intervals((chrom,s,e,'mask') for bed in masks for chrom,s,e,_ in bed_rows(bed,'mask'))
    with reference(fasta_path) as fasta:
        result = draw(lambda: rows(gn,ao,c,cfg,fasta,mask),controls,seed)
    print(f"panel {cfg['population']} {c} complete",flush=True)
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cross-root',type=Path,required=True,help='step 5 or its paper archive')
    p.add_argument('--population',choices=['ALL','AFR'],required=True)
    p.add_argument('--summary-root',type=Path,help='relocated step-3 root')
    p.add_argument('--fasta',type=Path,help='relocated indexed GRCh38 reference')
    p.add_argument('--exclude-bed',action='append',type=Path,help='all original masks in order if relocated')
    p.add_argument('--controls',type=int,default=3)
    p.add_argument('--seed',type=int,default=2718)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    if a.controls<1:
        p.error('At least one control per matched set is required')
    popdir=a.cross_root/a.population
    cfg=json.loads((popdir/'settings.json').read_text())
    if cfg['population']!=a.population:
        raise ValueError('Population/settings mismatch')
    chroms=cfg['chromosomes']
    masks=a.exclude_bed if a.exclude_bed is not None else list(map(Path,cfg['masks']))
    if [x.name for x in masks]!=[Path(s).name for s in cfg['masks']]:
        raise ValueError('Use the step-5 mask files in their recorded order')
    root=a.summary_root or Path(cfg['summary_root'])
    gn,ao=(sources(root,target,a.population,chroms) for target in ('gnomad','allofus'))
    data=[]; counts=Counter()
    workers=max(1,min(len(chroms),int(os.environ.get('LSB_DJOB_NUMPROC','1'))))
    tasks=[(c,gn[c],ao[c],cfg,masks,a.fasta or cfg['fasta'],a.controls,a.seed) for c in chroms]
    # Ordered collection preserves the original chromosome and match order.
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for sampled,n in pool.map(draw_chromosome,tasks):
            data.extend(sampled); counts.update(n)
    expected=pd.read_table(popdir/'rates.tsv').groupby('MAF_bin')[['tested','extra_one','extra_two']].sum()
    if set(b for b,_ in counts)!=set(expected.index):
        raise ValueError('MAF bands differ from the step-5 archive')
    for b,r in expected.iterrows():
        if [counts[b,0],counts[b,1],counts[b,2]]!=[r.tested-r.extra_one-r.extra_two,r.extra_one,r.extra_two]:
            raise ValueError(f'Eligible events or denominator differ from step 5: {b}')
    with stage(a.out) as out:
        frame=pd.DataFrame(data,columns=FIELDS+['match_id','sampled_controls','available_controls'])
        write(frame.assign(population=a.population),out/'matched_panel.tsv')
        (out/'settings.json').write_text(json.dumps(dict(step5=cfg,controls=a.controls,seed=a.seed,
                      fasta=str(a.fasta or cfg['fasta']),summary_root=str(root),masks=list(map(str,masks))),indent=2)+'\n')


if __name__=='__main__':
    main()
