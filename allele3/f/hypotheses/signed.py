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


def main():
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


if __name__ == "__main__":
    import sys
    if sys.argv[1:2] == ["matched"]:
        del sys.argv[1]
        matched_main()
    else:
        main()
