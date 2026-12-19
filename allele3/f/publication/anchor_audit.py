#!/usr/bin/env python3
"""Audit sparse outcomes and conditional choice from committed step-5 shards."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd

BANDS = ['01_05','05_10','10_20','20_30','30_40','40_50']
KEYS = ['chrom','context','anchor','AN_bin']
EXTREMES = [BANDS[0], BANDS[-1]]

def read_shards(root, name, chroms):
    rows = []
    for chrom in chroms:
        frame = pd.read_csv(root/'shards'/chrom/(name+'.tsv'), sep='\t')
        if not frame.chrom.eq(chrom).all():
            raise ValueError(f'Chromosome mismatch in {root}/{chrom}/{name}')
        rows.append(frame)
    return pd.concat(rows,ignore_index=True)

def standardized(counts, stratified):
    frame = counts[counts.MAF_bin.isin(EXTREMES)].copy()
    if stratified:
        frame = frame[frame.impact.isin(['lower','high'])].copy()
    else:
        frame['impact'] = 'all'
    frame = frame.groupby(KEYS+['MAF_bin','impact'],as_index=False)[['tested','extra_one','extra_two']].sum()
    group = frame.groupby(KEYS)
    common = group.tested.transform('count').eq(4 if stratified else 2)
    frame['w'] = group.tested.transform('min')
    frame = frame[common].copy()
    frame['any'] = frame.extra_one+frame.extra_two
    for name in ['any','extra_two']:
        frame['weighted_'+name] = frame.w*frame[name]/frame.tested
    return frame

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',required=True,type=Path,help='main/cross_cohort directory')
    parser.add_argument('--out',required=True,type=Path)
    args=parser.parse_args()
    tables={k:[] for k in ['raw_rates','standardized_rates','deletion','choice_support','flow','panel']}
    for pop in ('ALL','AFR'):
        root=args.root/pop
        cfg=json.loads((root/'settings.json').read_text())
        chroms=cfg['chromosomes']
        if cfg['population']!=pop or set(chroms)!={f'chr{i}' for i in range(1,23)} or len(chroms)!=22:
            raise ValueError(f'Incomplete settings for {pop}')
        counts=read_shards(root,'counts',chroms)
        if counts.duplicated(KEYS+['impact','MAF_bin']).any() or ((counts.extra_one+counts.extra_two)>counts.tested).any():
            raise ValueError('Invalid occurrence cells')
        qc=read_shards(root,'qc',chroms)
        q=qc.groupby('reason').n.sum()
        tables['flow'].extend(dict(population=pop,reason=k,n=v) for k,v in q.items())
        raw=counts.groupby('MAF_bin')[['tested','extra_one','extra_two']].sum().reindex(BANDS)
        check=pd.read_csv(root/'rates.tsv',sep='\t').groupby('MAF_bin')[list(raw)].sum().reindex(BANDS)
        pd.testing.assert_frame_equal(raw,check,check_dtype=False)
        for band,r in raw.iterrows():
            tables['raw_rates'].append(dict(population=pop,band=band,**r.to_dict(),any_per_100k=(r.extra_one+r.extra_two)*1e5/r.tested,both_per_100k=r.extra_two*1e5/r.tested))
        for split in [False,True]:
            x=standardized(counts,split)
            for (band,impact),g in x.groupby(['MAF_bin','impact']):
                tables['standardized_rates'].append(dict(population=pop,band=band,impact=impact,n_strata=len(g),tested=g.tested.sum(),one=g.extra_one.sum(),both=g.extra_two.sum(),weight=g.w.sum(),any_per_100k=1e5*g.weighted_any.sum()/g.w.sum(),both_per_100k=1e5*g.weighted_extra_two.sum()/g.w.sum(),both_event_chromosomes=g[g.extra_two>0].chrom.nunique()))
            for drop in ['none',*chroms]:
                g=x if drop=='none' else x[x.chrom.ne(drop)]
                by=g.groupby(['impact','MAF_bin'])[['weighted_any','weighted_extra_two']].sum()
                for endpoint in by:
                    for impact in g.impact.unique():
                        low,high=by.loc[impact,endpoint].reindex(EXTREMES)
                        tables['deletion'].append(dict(population=pop,omit=drop,impact=impact,endpoint=endpoint,RR=high/low if low>0 and high>0 else np.nan))
        choice=read_shards(root,'choice',chroms)
        for scale,x in choice.groupby('score'):
            n=x.n
            singleton=n.eq(1)
            mixed=x.winner_first.gt(0)&x.winner_first.lt(n)
            possible=mixed&x.closer_first.gt(0)&x.closer_first.lt(n)
            expect=(x.winner_first*x.closer_first+(n-x.winner_first)*(n-x.closer_first))/n
            tables['choice_support'].append(dict(population=pop,score=scale,n=n.sum(),cells=len(n),singleton_sites=n[singleton].sum(),winner_varies_sites=n[mixed].sum(),potentially_informative_sites=n[possible].sum(),potentially_informative_cells=possible.sum(),excess_pp=100*(x.wins-expect).sum()/n.sum()))
        panel=pd.read_csv(root/'profile_targets.tsv',sep='\t')
        if panel.duplicated(['chrom','pos']).any():raise ValueError('Duplicate target')
        tables['panel'].append(dict(population=pop,requested=len(panel),eligible=panel.groupby('chrom').eligible_on_chrom.first().sum(),chromosomes=panel.chrom.nunique()))
    args.out.mkdir(parents=True,exist_ok=True)
    for name,rows in tables.items():
        pd.DataFrame(rows).to_csv(args.out/(name+'.tsv'),sep='\t',index=False,na_rep='NA')
if __name__=='__main__':
    main()
