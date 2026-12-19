"""Test the named extra base against REF and calibrate same-site specificity by nucleotide identity."""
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


if __name__=='__main__':
    main()
