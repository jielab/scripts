"""Within matched anchor sets, estimate how functional divergence relates to extra-ALT detection."""
import argparse
from pathlib import Path
import math

import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.special import softmax
from allele_functional import iter_sites, load_schema, scaled_profiles, distance
from shared import BANDS, jackknife, stage, write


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


def main():
    p=argparse.ArgumentParser(description=__doc__)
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
    main()
