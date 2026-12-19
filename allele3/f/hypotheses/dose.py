"""Estimate standardized risks and balance-by-impact interactions on a fixed target distribution."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from publication.anchor_audit import read_shards
from shared import BANDS, CHRS, ENDPOINTS, POPS, STRATA, jackknife, stage, write


def support(raw, bands, split):
    x = raw.loc[raw.MAF_bin.isin(bands)].copy()
    if split:
        x = x[x.impact.isin(('lower','high'))].copy()
    else:
        x['impact'] = 'all'
    indices = STRATA + ['MAF_bin','impact']
    x = x.groupby(indices, as_index=False)[['tested','extra_one','extra_two']].sum()
    g = x.groupby(STRATA).tested
    x['w'] = g.transform('min')
    x = x[g.transform('size').eq(len(bands)*(2 if split else 1))].copy()
    x['exactly_one'] = x.extra_one
    x['both'] = x.extra_two
    x['any'] = x.both + x.exactly_one
    for k in ENDPOINTS:
        x['num_'+k] = x.w*x[k]/x.tested
    return x


def run_one(raw, bands, split, population, family):
    x = support(raw, bands, split)
    keys = ['MAF_bin','impact']
    numerators = ['num_'+k for k in ENDPOINTS]
    totals = ['w','tested',*ENDPOINTS,*numerators]
    blocks = x.groupby(['chrom',*keys])[totals].sum()
    sums = blocks.groupby(keys).sum()
    chroms = sorted(set(x.chrom))
    strata = x.groupby(keys).size()
    rates, estimates = [], []
    impacts = ('lower','high') if split else ('all',)
    def evaluate(frame, endpoint):
        rates = frame['num_'+endpoint].div(frame.w.where(frame.w>0)).mul(1e5)
        def risk(b,i):
            return rates.get((b,i),np.nan)
        output = {}
        for i in impacts:
            for b in bands:
                output['risk',i,b] = risk(b,i)
                if b != bands[0]:
                    output['RD_vs_first',i,b] = risk(b,i)-risk(bands[0],i)
                    base = risk(bands[0],i)
                    output['log_RR_vs_first',i,b] = np.log(risk(b,i)/base) if min(base,risk(b,i))>0 else np.nan
        if split:
            for b in bands[1:]:
                for k in ('RD_vs_first','log_RR_vs_first'):
                    output['interaction_'+k,'high_minus_lower',b] = output[k,'high',b]-output[k,'lower',b]
        return output
    for b in bands:
        for impact in impacts:
            key = (b,impact)
            row = sums.loc[key] if key in sums.index else pd.Series(0.,index=totals)
            rates.append(dict(population=population,design=family,impact=impact,band=b,
                              strata=int(strata.get(key,0)),weight=int(row.w),tested=int(row.tested),
                              before_support=int(raw.loc[(raw.MAF_bin==b) & ((raw.impact==impact) if split else True),'tested'].sum()),
                              **{k:int(row[k]) for k in ENDPOINTS}))
    for k in ENDPOINTS:
        full = evaluate(sums,k)
        deleted = [evaluate(sums.subtract(blocks.loc[c],fill_value=0),k) for c in chroms]
        for (measure,impact,band),point in full.items():
            lo,hi = jackknife(point,[d[measure,impact,band] for d in deleted])
            if 'log_RR' in measure:
                point,lo,hi = np.exp([point,lo,hi])
                measure = measure.replace('log_RR','RR')
                if impact=='high_minus_lower':
                    impact='high_over_lower'
            estimates.append(dict(population=population,design=family,endpoint=k,measure=measure,
                                  impact=impact,band=band,estimate=point,ci_low=lo,ci_high=hi,chromosomes=len(chroms)))
    return rates, estimates


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cross-root',type=Path,required=True,help='main/cross_cohort (with shards)')
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    coverage, output, configs = [], [], {}
    for pop in POPS:
        root=a.cross_root/pop
        cfg=json.loads((root/'settings.json').read_text())
        if cfg['population']!=pop or sorted(cfg['chromosomes'])!=sorted(CHRS):
            raise ValueError(f'Expected all 22 autosomes for {pop}')
        configs[pop]=cfg
        frame=read_shards(root,'counts',CHRS)
        count_cols=['tested','extra_one','extra_two']
        counts=frame[count_cols].to_numpy(float)
        if (not np.isfinite(counts).all() or (counts<0).any() or (counts!=counts.astype(int)).any()
            or frame.tested.le(0).any() or (frame.extra_one+frame.extra_two>frame.tested).any()
            or frame.duplicated(STRATA+['MAF_bin','impact']).any()
            or not set(frame.MAF_bin)<=set(BANDS) or not set(frame.impact)<={'missing','high','lower'}
            or frame[STRATA].isna().any().any()):
            raise ValueError(f'Invalid step-5 cells in {pop}')
        observed=frame.groupby(['MAF_bin','impact'])[count_cols].sum().sort_index()
        expected=pd.read_table(root/'rates.tsv').set_index(['MAF_bin','impact'])[count_cols].sort_index()
        pd.testing.assert_frame_equal(observed,expected,check_dtype=False)
        for family,bands in [('extremes',(BANDS[0],BANDS[-1])),('dose',BANDS)]:
            for split in (False,True):
                rr,ee=run_one(frame,bands,split,pop,family)
                coverage.extend(rr); output.extend(ee)
    with stage(a.out) as out:
        write(pd.DataFrame(coverage),out/'common_support.tsv')
        write(pd.DataFrame(output),out/'effects.tsv')
        (out/'step5_settings.json').write_text(json.dumps(configs,indent=2)+'\n')


if __name__=='__main__':
    main()
