#!/usr/bin/env python3
"""Test whether an additional ALT's signed molecular profile is closer to the frozen ALT than to REF."""
import argparse
import csv
import math
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from scipy.stats import t

from allele_functional import load_schema, iter_sites, scaled_profiles, distance
from research_common import write_tsv

METRICS = ['extra_to_anchor_minus_extra_to_ref','extra_to_anchor_minus_rival_to_anchor',
           'extra_closer_to_anchor_than_ref_ties_half']


def analyze(targets, profiles, schema):
    with targets.open() as f:
        rows = list(csv.DictReader(f,delimiter='\t'))
    lookup = {(r['chrom'],int(r['pos'])):r for r in rows}
    if len(lookup)!=len(rows) or len({r['population'] for r in rows})!=1:
        raise ValueError('Expected unique targets from one population')
    features=load_schema(schema,'GRCh38',{})
    versions=set()
    for r in rows:
        r['status']='no_profile'
    for site in iter_sites(profiles,features,'GRCh38',{}):
        r=lookup.get(site.coordinate)
        if r is None:
            continue
        if site.ref!=r['ref']:
            raise ValueError(f'REF mismatch at {site.coordinate}')
        versions.add((site.model_version,site.semantics))
        if len(versions)>1:
            raise ValueError('Use a single molecular model version and semantics per run')
        vs=scaled_profiles(site,features)
        if any(set(vs[b])!=set(features) for b in (site.ref,r['anchor'],r['extra'],r['rival'])):
            r['status']='incomplete_common_feature_panel'
            continue
        def rms(a,b):
            return distance(vs[a],vs[b],features)['distance_rms_scaled']
        x=rms(r['extra'],r['anchor'])
        y=rms(r['extra'],site.ref)
        z=rms(r['rival'],r['anchor'])
        r.update(status='complete',weight=int(r['eligible_on_chrom'])/int(r['sampled_on_chrom']),
                 model_version=site.model_version)
        r.update(zip(METRICS,(x-y,x-z,.5 if math.isclose(x,y,rel_tol=1e-12,abs_tol=1e-14) else float(x<y))))
    return rows


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('targets','profiles','feature-schema','out'):
        p.add_argument('--'+name,type=Path,required=True)
    args=p.parse_args()
    rows=analyze(args.targets,args.profiles,args.feature_schema)
    valid=[r for r in rows if r['status']=='complete']
    chromosomes=sorted({r['chrom'] for r in valid})
    def avg(data,key):
        return np.average([r[key] for r in data],weights=[r['weight'] for r in data])
    summary=[]
    for key in METRICS:
        mu=avg(valid,key) if valid else math.nan
        lo=hi=math.nan
        if len(chromosomes)>=3:
            jk=[avg([r for r in valid if r['chrom']!=c],key) for c in chromosomes]
            margin=t.ppf(.975,len(jk)-1)*math.sqrt((len(jk)-1)*np.var(jk))
            lo,hi=mu-margin,mu+margin
        summary.append([key,mu,lo,hi,len(valid),len(rows),len(chromosomes)])
    args.out.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=args.out) as stage:
        stage=Path(stage)
        fields=['chrom','pos','ref','anchor','extra','rival','population','status','model_version','weight',*METRICS]
        write_tsv(stage/'signed_sites.tsv',fields,rows)
        write_tsv(stage/'signed_summary.tsv',['metric','estimate','ci_low','ci_high','complete','requested','chromosomes'],summary)
        for name in ('signed_sites.tsv','signed_summary.tsv'):
            os.replace(stage/name,args.out/name)
    print(args.out/'signed_summary.tsv')

if __name__=='__main__':
    main()
