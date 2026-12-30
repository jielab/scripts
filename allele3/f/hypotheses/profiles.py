"""Score four bases on one fixed GRCh38 background with AlphaGenome 1 DNase tracks."""

# Predict
import argparse
import csv
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import sys

# Also support direct invocation outside the workflow launcher.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import sqlite3

import numpy as np
import pandas as pd
from shared import POPS, reference, stage, targets, write

LENGTH = 16384
MODEL = 'AlphaGenome1:ALL_FOLDS:client0.10.0'
RADIUS = 64


def profile(track):
    matrix = np.asarray(track.values)
    meta = track.metadata
    if matrix.shape != (LENGTH,len(meta)) or not len(meta) or 'name' not in meta:
        raise ValueError('Expected named, 1-bp DNase tracks for the complete model window')
    cols = [c for c in ('name','strand','ontology_curie') if c in meta]
    if meta[cols].isna().any().any():
        raise ValueError('Missing track identifier')
    keys = ['DNASE/'+json.dumps(list(r),separators=(',',':')) for r in meta[cols].astype(str).itertuples(index=False,name=None)]
    center = matrix[LENGTH//2-RADIUS:LENGTH//2+RADIUS+1,:].astype(float)
    if len(set(keys))!=len(keys) or not np.isfinite(center).all() or (center<0).any():
        raise ValueError('Ambiguous track identity or invalid DNase prediction')
    return dict(zip(keys,np.log2(1+center.mean(axis=0))))


def export(panel, fasta, term, predictor, cache, out):
    cache.execute('CREATE TABLE IF NOT EXISTS scores (key TEXT PRIMARY KEY, payload TEXT NOT NULL)')
    schema = None
    audit = []
    with (out/'profiles.tsv').open('w') as handle:
        handle.write(f'##build=GRCh38\n##ontology={term}\n##scorer=log2p1_mean_DNase_129bp\n')
        writer = csv.writer(handle,delimiter='\t',lineterminator='\n')
        writer.writerow('chrom pos ref allele feature_id value semantics background_id model_version'.split())
        for r in panel.itertuples():
            contig = r.chrom.removeprefix('chr')
            left = int(r.pos)-1-LENGTH//2
            if fasta.context(r.chrom,int(r.pos))[1]!=r.ref:
                raise ValueError(f'GRCh38 reference mismatch at {r.chrom}:{r.pos}')
            if left<0 or left+LENGTH>fasta.lengths[contig]:
                audit.append([r.chrom,r.pos,'window_outside_contig']); continue
            seq = fasta._read(contig,left,left+LENGTH)
            if set(seq)-set('ACGT'):
                audit.append([r.chrom,r.pos,'ambiguous_window']); continue
            background = hashlib.sha256(seq.encode()).hexdigest()
            key = f'{MODEL}|{term}|{r.chrom}|{r.pos}|{background}|mean129-log2p1-v1'
            for base in 'ACGT':
                ck = key+'|'+base
                entry = cache.execute('SELECT payload FROM scores WHERE key=?',(ck,)).fetchone()
                if entry:
                    vector = json.loads(entry[0])
                else:
                    variant = seq[:LENGTH//2]+base+seq[LENGTH//2+1:]
                    vector = profile(predictor(variant))
                    with cache:
                        cache.execute('INSERT OR IGNORE INTO scores VALUES (?,?)',(ck,json.dumps(vector,allow_nan=False)))
                if schema is None:
                    schema = sorted(vector)
                if set(schema)!=set(vector):
                    raise ValueError(f'Track panel changed at {r.chrom}:{r.pos}')
                for fid in schema:
                    writer.writerow([r.chrom,r.pos,r.ref,base,fid,vector[fid],'allele_activity',background,MODEL])
            audit.append([r.chrom,r.pos,'complete'])
    if not schema:
        raise ValueError('No complete prediction windows')
    write(pd.DataFrame(dict(feature_id=schema,modality='DNASE',scale=1.,active_threshold=1.,
                            provenance='log2(1+mean_DNase_signal_in_fixed_129bp_window)')),out/'features.tsv')
    write(pd.DataFrame(audit,columns=['chrom','pos','status']),out/'profile_coverage.tsv')


def predict_main():
    p=argparse.ArgumentParser(description=__doc__)
    inputs=p.add_mutually_exclusive_group(required=True)
    inputs.add_argument('--cross-root',type=Path)
    inputs.add_argument('--panel',action='append',type=Path,help='Matched-panel TSV. Repeat for a second population.')
    p.add_argument('--fasta',type=Path,required=True)
    p.add_argument('--ontology',required=True,help='One tissue ontology term, fixed before scoring')
    p.add_argument('--cache',required=True,type=Path,help='Persistent SQLite cache for resume')
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    if importlib.metadata.version('alphagenome')!='0.10.0':
        p.error('This adapter uses alphagenome==0.10.0')
    from alphagenome.models.v1 import dna_client
    model=dna_client.create(os.environ['ALPHA_GENOME_API_KEY'],model_version=dna_client.ModelVersion.ALL_FOLDS,timeout=60)
    def predict(seq):
        return model.predict_sequence(seq,requested_outputs=[dna_client.OutputType.DNASE],ontology_terms=[a.ontology]).dnase
    frames=([pd.read_table(path) for path in a.panel] if a.panel else [targets(a.cross_root,pop) for pop in POPS])
    panel=pd.concat([frame[['chrom','pos','ref']] for frame in frames]).drop_duplicates()
    if panel.duplicated(['chrom','pos']).any():
        raise ValueError('REF differs between populations')
    a.cache.parent.mkdir(parents=True,exist_ok=True)
    with stage(a.out) as out, reference(a.fasta) as fasta, sqlite3.connect(a.cache,timeout=90) as cache:
        export(panel.sort_values(['chrom','pos']),fasta,a.ontology,predict,cache,out)
        (out/'settings.json').write_text(json.dumps(dict(model=MODEL,ontology=a.ontology,window=LENGTH,
                    center_width=2*RADIUS+1,unique_sites=len(panel)),indent=2)+'\n')


# Classify detected extra nucleotides at frozen cross-catalog transversion anchors.
from shared import CHRS, jackknife


PURINES = frozenset("AG")
COMP = str.maketrans("ACGT","TGCA")


def summarize(panel, pop):
    panel = panel.copy()
    # Probability sampling was within chromosome in the full clean-positive
    # frame, before selecting the transversion subset for this diagnostic.
    panel["weight"] = panel.eligible_on_chrom / panel.sampled_on_chrom
    panel["transversion"] = panel.ref.isin(PURINES) != panel.anchor.isin(PURINES)
    panel["anchor_class"] = panel.extra.isin(PURINES) == panel.anchor.isin(PURINES)
    panel["ref_class"] = panel.extra.isin(PURINES) == panel.ref.isin(PURINES)
    versus = panel[panel.transversion].copy()
    if not (versus.anchor_class ^ versus.ref_class).all():
        raise ValueError("Detected extra nucleotide must match exactly one chemical class")
    # Pyrimidine-orient the reference for four complementary transversion pairs.
    def orient(row):
        pair = row.ref + row.anchor
        return pair.translate(COMP) if row.ref in PURINES else pair
    versus["change"] = [orient(r) for r in versus.itertuples()]
    total_eligible = int(panel.groupby("chrom").eligible_on_chrom.first().sum())
    coverage = dict(population=pop,eligible_clean_targets=total_eligible, sampled_clean_targets=len(panel),
                    sampled_transition_anchors=int((~panel.transversion).sum()),
                    sampled_transversion_anchors=len(versus),
                    weighted_transversion_anchors=versus.weight.sum())
    results = []
    present_chroms = [c for c in CHRS if c in set(panel.chrom)]
    for label in ("all_transversions","CA","CG","TA","TG"):
        subset = versus if label=="all_transversions" else versus[versus.change==label]
        counts = pd.DataFrame(dict(n=subset.weight,yes=subset.weight*subset.anchor_class,
                                   chrom=subset.chrom)).groupby("chrom")[["n","yes"]].sum()
        by_chrom = counts.reindex(present_chroms,fill_value=0)
        denom, num = by_chrom.sum()
        point = num/denom if denom else np.nan
        remove = np.divide(num-by_chrom.yes,denom-by_chrom.n,
                           out=np.full(len(by_chrom), np.nan),
                           where=(denom-by_chrom.n).to_numpy()>0)
        lo,hi = jackknife(point,remove) if len(counts)>=3 else (np.nan,np.nan)
        results.append(dict(population=pop,anchor_change=label,sites=len(subset),
                            share_anchor_class_sites=int(subset.anchor_class.sum()),
                            share_ref_class_sites=int(subset.ref_class.sum()),
                            weighted_sites=denom,share_anchor_class=point,ci_low=lo,ci_high=hi,
                            share_ref_class=1-point,ref_ci_low=1-hi,ref_ci_high=1-lo,
                            chromosomes_with_sites=len(counts)))
    return results,coverage


def chemistry_main():
    p=argparse.ArgumentParser(description='Classify detected extra nucleotides at frozen cross-catalog transversion anchors.')
    p.add_argument("--cross-root",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    results,coverage=[],[]
    for pop in POPS:
        rs,counts=summarize(targets(args.cross_root,pop),pop)
        results.extend(rs)
        coverage.append(counts)
    with stage(args.out) as out:
        write(pd.DataFrame(results),out/"class_affinity.tsv")
        write(pd.DataFrame(coverage),out/"coverage.tsv")
        meta=dict(
            input={p:str((args.cross_root/p/"profile_targets.tsv").resolve()) for p in POPS},
            eligibility="Step-5 masked GRCh38 clean positives: a gnomAD-discovered REF/anchor pair confirmed in All of Us, one additional ALT above the peer threshold and no other reported positive ALT. Among sampled clean positives, retain transversion REF/anchor pairs.",
            class_definition="A and G are purines; C and T are pyrimidines. At a transversion anchor, the detected extra and its unreported rival necessarily split between the two classes. At a transition anchor neither can distinguish the reference class from the anchor class.",
            weight="Eligible clean targets divided by sampled targets within each chromosome, before the transversion restriction.",
            effect="Estimated fraction of the detected extras in the same class as the anchor (and its complement for REF); a descriptive chemical identity contrast. No equal-probability mutation null is assumed and no test versus one-half is performed.",
            uncertainty="Pointwise two-sided t-based delete-one-autosome jackknife of the weighted ratio. The two populations are overlapping analyses.",
            ordering="The frozen anchor is the only qualifying discovery ALT. All bases are reported in GRCh38 orientation and no ancestral state or mutation direction is inferred.",
        )
        (out/"settings.json").write_text(json.dumps(meta,indent=2)+"\n")



"""Test the named extra base against REF and calibrate same-site specificity by nucleotide identity."""

# Signed
import argparse
import json
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from allele_functional import load_schema, iter_sites, scaled_profiles, distance
from shared import POPS, jackknife, targets, stage, reference, write

COMP=str.maketrans('ACGT','TGCA')


def measure(panel, profiles, schema, fasta):
    features=load_schema(schema,'GRCh38',{})
    wanted=panel.groupby(['chrom','pos'])
    records=[]
    versions=set()
    for site in iter_sites(profiles,features,'GRCh38',{}):
        if site.coordinate not in wanted.groups:
            continue
        versions.add((site.model_version,site.semantics))
        if len(versions)>1:
            raise ValueError('Model version or effect semantics changed between sites')
        vs=scaled_profiles(site,features)
        context=fasta.context(*site.coordinate)
        for r in wanted.get_group(site.coordinate).itertuples():
            if r.ref!=site.ref or context[1]!=r.ref:
                raise ValueError(f'Conflicting reference at {site.coordinate}')
            if any(set(vs[b])!=set(features) for b in 'ACGT') or set(context)-set('ACGT'):
                continue
            def d(a,b):
                return distance(vs[a],vs[b],features)['distance_rms_scaled']
            def advantage(base):
                return d(base,r.ref)-d(base,r.anchor)
            observed,other=advantage(r.extra),advantage(r.rival)
            flip=r.ref in 'AG'
            def orient(base):
                return base.translate(COMP) if flip else base
            first=orient(r.extra)<orient(r.rival)
            win=.5 if np.isclose(observed,0,rtol=0,atol=1e-12) else float(observed>0)
            records.append(dict(chrom=r.chrom,pos=r.pos,population=r.population,
                context=orient(context)[::-1] if flip else context,anchor_base=orient(r.anchor),
                first=float(first),advantage=observed,rival_advantage=other,win=win,
                to_ref=d(r.extra,r.ref),to_anchor=d(r.extra,r.anchor),model=site.model_version,
                semantics=site.semantics,features=len(features)))
    columns=['chrom','pos','population','context','anchor_base','first','advantage','rival_advantage',
             'win','to_ref','to_anchor','model','semantics','features']
    return panel.merge(pd.DataFrame(records,columns=columns),on=['chrom','pos','population'],how='left',validate='one_to_one')


def estimates(x):
    metrics={'extra_anchor_advantage':np.nan,'closer_than_ref_fraction':np.nan,
             'observed_minus_rival_advantage':np.nan,'excess_advantage_over_context_null':np.nan}
    n_supported=0
    if len(x):
        x=x.copy()
        def avg(col):
            return np.average(x[col],weights=x.w)
        metrics.update(extra_anchor_advantage=avg('advantage'),closer_than_ref_fraction=avg('win'),
                       observed_minus_rival_advantage=avg('advantage')-avg('rival_advantage'))
        # Estimate P(first nucleotide reported) from other chromosomes. Refit inside each deletion.
        keys=['context','anchor_base']
        x['winner_weight']=x.w*x['first']
        cell=x.groupby(keys+['chrom'])[['w','winner_weight']].transform('sum')
        external=x.groupby(keys)[['w','winner_weight']].transform('sum')-cell
        supported=external.w>0
        n_supported=int(supported.sum())
        if n_supported:
            z=x[supported]
            prob=external.loc[supported,'winner_weight']/external.loc[supported,'w']
            expected=np.where(z['first'].eq(1),prob,1-prob)*z.advantage + np.where(z['first'].eq(1),1-prob,prob)*z.rival_advantage
            metrics['excess_advantage_over_context_null']=np.average(z.advantage-expected,weights=z.w)
    return metrics,n_supported


def signed_main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('cross-root','profiles','feature-schema','fasta','out'):
        p.add_argument('--'+k,required=True,type=Path)
    a=p.parse_args()
    panel=pd.concat([targets(a.cross_root,p) for p in POPS],ignore_index=True)
    panel['w']=panel.eligible_on_chrom/panel.sampled_on_chrom
    with reference(a.fasta) as fa:
        x=measure(panel,a.profiles,a.feature_schema,fa)
    outrows=[]
    bounds=[]
    for pop,g in x.groupby('population'):
        z=g.dropna(subset=['advantage'])
        chroms=sorted(z.chrom.unique())
        point,n=estimates(z)
        deleted=[estimates(z[z.chrom.ne(c)])[0] for c in chroms]
        for metric,estimate in point.items():
            lo,hi=jackknife(estimate,[r[metric] for r in deleted])
            outrows.append(dict(population=pop,metric=metric,estimate=estimate,ci_low=lo,ci_high=hi,
                                targets=len(g),complete=len(z),eligible_weight=g.w.sum(),complete_weight=z.w.sum(),
                                supported=n if metric.startswith('excess_') else len(z),chromosomes=len(chroms)))
        # Sharp missing-profile bounds for the sampling-weighted binary/fractional outcome.
        observed=(z.w*z.win).sum()
        bounds.append(dict(population=pop,targets=len(g),complete=len(z),
                      fraction_bound_low=observed/g.w.sum(),
                      fraction_bound_high=(observed+g.w.sum()-z.w.sum())/g.w.sum()))
    with stage(a.out) as out:
        rows=pd.DataFrame(outrows)
        write(pd.DataFrame(bounds),out/'closer_fraction_missingness_bounds.tsv')
        write(rows,out/'signed_estimates.tsv')
        inputs=[a.feature_schema,a.profiles,*[a.cross_root/p/'profile_targets.tsv' for p in POPS]]
        hashes={}
        for path in inputs:
            with path.open('rb') as handle:
                hashes[str(path.resolve())]=hashlib.file_digest(handle,'sha256').hexdigest()
        (out/'inputs.json').write_text(json.dumps(dict(fasta=str(a.fasta.resolve()),sha256=hashes),indent=2)+'\n')
        write(x.assign(status=np.where(x.advantage.isna(),'missing_or_incomplete','complete')),out/'signed_sites.tsv')


# Within matched anchor sets, estimate how functional divergence relates to extra-ALT detection.
import math

from scipy.optimize import brentq
from scipy.special import softmax
from shared import BANDS


def fit(groups):
    # Conditional logistic likelihood, one case per matched set. An infinite MLE is unavailable.
    if not groups:
        return np.nan
    def score(beta):
        return sum(v[0]-np.dot(v,softmax(beta*v)) for _,v in groups)
    if not any(v[0]>min(v) for _,v in groups) or not any(v[0]<max(v) for _,v in groups):
        return np.nan
    limit=1.
    while score(-limit)*score(limit)>0 and limit<1e6:
        limit*=2
    return brentq(score,-limit,limit) if score(-limit)*score(limit)<=0 else np.nan


def matched_main():
    p=argparse.ArgumentParser(description='Within matched anchor sets, estimate how functional divergence relates to extra-ALT detection.')
    for k in ('panel','profiles','feature-schema','out'):
        p.add_argument('--'+k,required=True,type=Path)
    a=p.parse_args()
    x=pd.read_table(a.panel)
    if x.duplicated(['chrom','pos']).any() or x.population.nunique()!=1:
        raise ValueError('Use one unique-coordinate population panel per run')
    x=x.set_index(['chrom','pos'])
    schema=load_schema(a.feature_schema,'GRCh38',{})
    x['divergence']=np.nan
    x['minor_advantage']=np.nan
    x['anchor_advantage']=np.nan
    x['both_mean_advantage']=np.nan
    x['both_closer_fraction']=np.nan
    models=set()
    for s in iter_sites(a.profiles,schema,'GRCh38',{}):
        if s.coordinate not in x.index:
            continue
        r=x.loc[s.coordinate]
        if r.ref!=s.ref:
            raise ValueError(f'REF mismatch at {s.coordinate}')
        models.add((s.model_version,s.semantics))
        if len(models)>1:
            raise ValueError('Mixed molecular readouts')
        v=scaled_profiles(s,schema)
        if any(set(v[b])!=set(schema) for b in 'ACGT'):
            continue
        def d(i,j):
            return distance(v[i],v[j],schema)['distance_rms_scaled']
        x.at[s.coordinate,'divergence']=d(r.ref,r.anchor)
        if r.clean_single or r.extra_count==2:
            bases=r.bases.split(',')
            adv=np.array([d(b,r.ref)-d(b,r.anchor) for b in bases])
            x.at[s.coordinate,'anchor_advantage']=adv.mean()
            if r.minor_role in ('ref','anchor'):
                x.at[s.coordinate,'minor_advantage']=adv.mean()*(1 if r.minor_role=='anchor' else -1)
        if r.extra_count==2:
            bases=r.bases.split(',')
            if set(bases)!=(set('ACGT')-{r.ref,r.anchor}):
                raise ValueError('Expected both remaining bases')
            adv=np.array([d(b,r.ref)-d(b,r.anchor) for b in bases])
            x.at[s.coordinate,'both_mean_advantage']=adv.mean()
            x.at[s.coordinate,'both_closer_fraction']=np.where(np.isclose(adv,0,atol=1e-12,rtol=0),.5,adv>0).mean()
    x=x.reset_index()
    groups={b:[] for b in BANDS}
    for _,g in x.groupby('match_id'):
        case=g.extra_count.gt(0)
        if case.sum()!=1 or len(g)!=1+g.sampled_controls.iloc[0] or g.chrom.nunique()!=1 or g.band.nunique()!=1:
            raise ValueError('Invalid matched set')
        if len(g)<2 or g.divergence.isna().any():
            continue
        v=g.sort_values('extra_count',ascending=False).divergence.to_numpy()
        groups[g.band.iloc[0]].append((g.chrom.iloc[0],v))
    def effects(drop=None):
        fits={b:fit([(c,v) for c,v in groups[b] if c!=drop]) for b in [BANDS[0],BANDS[-1]]}
        return [fits[BANDS[0]],fits[BANDS[-1]],fits[BANDS[-1]]-fits[BANDS[0]]]
    estimates=effects()
    blocks=[{c for c,_ in groups[b]} for b in (BANDS[0],BANDS[-1])]
    results=[]
    for i,label in enumerate(['low_MAF_OR','balanced_MAF_OR','balanced_over_low_ratio_of_ORs']):
        chroms=sorted(blocks[i] if i<2 else blocks[0]|blocks[1])
        point=estimates[i]
        lo,hi=jackknife(point,[effects(c)[i] for c in chroms])
        values=[math.exp(v) if np.isfinite(v) and v<700 else np.nan for v in (point,lo,hi)]
        results.append([label,*values,len(chroms),len(groups[BANDS[0]]),len(groups[BANDS[-1]])])
    both=x.dropna(subset=['both_mean_advantage'])
    bstats=[]
    for k in ('both_mean_advantage','both_closer_fraction'):
        mu=both[k].mean()
        blocks=both.chrom.unique()
        lo,hi=jackknife(mu,[both.loc[both.chrom.ne(c),k].mean() for c in blocks])
        bstats.append([k,mu,lo,hi,len(both),int(x.extra_count.eq(2).sum()),len(blocks)])
    orientation=[]
    for label,mask in [('clean_single',x.clean_single.eq(1)),('both_extra',x.extra_count.eq(2))]:
        for role in ('anchor','ref','tie'):
            subset=x[mask & x.minor_role.eq(role)]
            for metric in ('anchor_advantage','minor_advantage'):
                valid=subset.dropna(subset=[metric])
                mu=valid[metric].mean()
                chrms=valid.chrom.unique()
                lo,hi=jackknife(mu,[valid.loc[valid.chrom.ne(c),metric].mean() for c in chrms])
                orientation.append([label,role,metric,len(subset),len(valid),len(chrms),mu,lo,hi])
    with stage(a.out) as out:
        write(pd.DataFrame(orientation,columns=['outcome','minor_role','metric','eligible','complete','chromosomes',
                                               'estimate','ci_low','ci_high']),out/'orientation.tsv')
        write(x,out/'site_audit.tsv')
        write(pd.DataFrame(results,columns=['contrast','OR','ci_low','ci_high','chromosomes','low_sets','balanced_sets']),out/'conditional_OR.tsv')
        write(pd.DataFrame(bstats,columns=['metric','estimate','ci_low','ci_high','complete','eligible','chromosomes']),out/'both_extra.tsv')



if __name__=='__main__':
    import sys
    mode=sys.argv.pop(1)
    {'matched':matched_main,'anchor-chemistry':chemistry_main,'predict':predict_main,'signed':signed_main}[mode]()
