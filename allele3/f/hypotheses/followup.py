"""Append locally measured results to the publication products."""
from pathlib import Path
import numpy as np
import pandas as pd

from shared import BANDS, POPS, targets


def collect(args, root):
    extra={}
    paths=[]
    if args.dose_results:
        d=args.dose_results
        paths.extend([d/'effects.tsv',d/'common_support.tsv',d/'step5_settings.json'])
        e=pd.read_table(paths[-3])
        for pop in POPS:
            estimate=e.query("population==@pop and endpoint=='any' and impact=='all' and design=='extremes' and measure=='RR_vs_first'").estimate.item()
            old=pd.read_table(root/'cross_cohort'/pop/'estimates.tsv')
            target=old.query("endpoint=='any_additional' and contrast=='balanced_vs_low_MAF_all'").estimate.item()
            if not np.isclose(estimate,target,equal_nan=True):
                raise ValueError(f'Dose input does not reproduce the archived primary RR for {pop}')
        extra['dose']=e
        extra['support']=pd.read_table(d/'common_support.tsv')
    if args.signed_results:
        d=args.signed_results
        paths.extend([d/'signed_sites.tsv',d/'signed_estimates.tsv',d/'closer_fraction_missingness_bounds.tsv'])
        sites=pd.read_table(d/'signed_sites.tsv')
        keys=['population','chrom','pos','ref','anchor','extra','rival','eligible_on_chrom','sampled_on_chrom']
        expected=pd.concat([targets(root/'cross_cohort',p) for p in POPS])
        pd.testing.assert_frame_equal(sites[keys].sort_values(keys).reset_index(drop=True),
                                      expected[keys].sort_values(keys).reset_index(drop=True),check_dtype=False)
        e=pd.read_table(d/'signed_estimates.tsv')
        if not e.complete.gt(0).any():
            raise ValueError('No measured signed profiles to add to the manuscript')
        extra['signed']=e
        extra['bounds']=pd.read_table(d/'closer_fraction_missingness_bounds.tsv')
        extra['signed_models']=sites.loc[sites.status.eq('complete'),['model','semantics','features']].drop_duplicates()
    if args.matched_results:
        odds=[]; both=[]; orientation=[]
        for d in args.matched_results:
            paths.extend([d/'site_audit.tsv',d/'conditional_OR.tsv',d/'both_extra.tsv',d/'orientation.tsv'])
            audit=pd.read_table(d/'site_audit.tsv')
            pops=audit.population.unique()
            if len(pops)!=1 or pops[0] not in POPS:
                raise ValueError('Expected one matched population')
            pop=pops[0]
            rates=pd.read_table(root/'cross_cohort'/pop/'rates.tsv').groupby('MAF_bin')[['extra_one','extra_two']].sum()
            for k,col in [(1,'extra_one'),(2,'extra_two')]:
                actual=audit[audit.extra_count.eq(k)].groupby('band').size().reindex(rates.index,fill_value=0)
                if not np.array_equal(actual.to_numpy(),rates[col].to_numpy()):
                    raise ValueError('Matched panel event counts differ from archive')
            odds.append(pd.read_table(d/'conditional_OR.tsv').assign(population=pop))
            both.append(pd.read_table(d/'both_extra.tsv').assign(population=pop))
            orientation.append(pd.read_table(d/'orientation.tsv').assign(population=pop))
        extra['matched']=pd.concat(odds)
        extra['both_profiles']=pd.concat(both)
        extra['orientation']=pd.concat(orientation)
        if extra['matched'].duplicated(['population','contrast']).any():
            raise ValueError('Duplicate population in matched inputs')
    return extra,paths


