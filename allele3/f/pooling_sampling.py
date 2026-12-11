"""Calibrate observed segregation of two ALT identities against finite sampling."""
import argparse
import fcntl
import gzip
import itertools
import json
import math
import os
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t
from cross_cohort_anchor import BAD, sources
from research_common import atomic_json, chromosomes, identity, write_tsv
from output_layout import data_path

FIELDS = ['chrom', 'rarer_AC', 'partner_AC_band', 'sites', 'pool_only', 'expected_low', 'expected_high']
BASES = set('ACGT')


def avoid(outside, total, copies):
    """Probability that every copy is drawn from outside the partner groups."""
    if not 0 <= copies <= total or not 0 <= outside <= total:
        raise ValueError('Inconsistent chromosome counts')
    if outside < copies:
        return 0.0
    return math.prod((outside - i) / (total - i) for i in range(copies))


def classify(rows, groups, max_ac):
    by_pop = {r['population']: r for r in rows}
    if len(by_pop) != len(rows):
        raise ValueError('Duplicate population at one position')
    if set(by_pop) != groups | {'ALL'}:
        return 'incomplete_groups', None
    pooled = by_pop['ALL']
    alts = pooled['alts'].split(',')
    if len(alts) != 2 or len(set(alts)) != 2 or not set(alts) <= BASES - {pooled['ref']} or pooled['ref'] not in BASES:
        return 'not_two_listed_SNV_ALTs', None
    ac, an = {}, {}
    for name, r in by_pop.items():
        if (r['ref'] != pooled['ref'] or r['count_mode'] == 'AF_only' or
                BAD.intersection(r['flags'].split(';')) or r['alts'].split(',') != alts):
            return 'allele_or_filter_disagreement', None
        try:
            ac[name], an[name] = ([int(v) for v in r[k].split(',')] for k in ('alt_acs', 'alt_ans'))
        except ValueError:
            return 'missing_counts', None
        if any(len(a) != 2 for a in (ac[name], an[name])) or any(
                n < 1 or not 0 <= c <= n for c, n in zip(ac[name], an[name])):
            return 'invalid_or_zero_AN', None
        if r['count_mode'] in ('joint_VCF_record','joint_declared_counts') and (
                an[name][0] != an[name][1] or sum(ac[name]) > an[name][0]):
            return 'invalid_joint_counts', None
    rare, partner = sorted(range(2), key=lambda i: (ac['ALL'][i], alts[i]))
    k, b = ac['ALL'][rare], ac['ALL'][partner]
    if not 1 <= k <= max_ac:
        return 'outside_rare_AC_range', None
    for i in (rare, partner):
        if any(sum(values[g][i] for g in groups) != values['ALL'][i] for values in (ac, an)):
            return 'subgroups_do_not_sum_to_ALL', None
    occupied = [g for g in sorted(groups) if ac[g][partner] > 0]
    n = an['ALL'][rare]
    outside = n - sum(an[g][rare] for g in occupied)
    # Unknown overlap of the two allele-specific called sets. At most this many
    # counted partner copies could occupy a chromosome callable for the rare ALT.
    removable = sum(min(an[g][rare], ac[g][partner]) for g in occupied)
    if all(by_pop[g]['count_mode'] in ('joint_declared_counts', 'joint_VCF_record')
           and an[g][rare] == an[g][partner] for g in groups):
        low = high = avoid(outside, n - b, k)
    else:
        low, high = avoid(outside, n, k), avoid(outside, max(k, n - removable), k)
    band = '1' if b == 1 else '2-5' if b <= 5 else '6-20' if b <= 20 else '21+'
    return 'eligible', ((k, band), int(all(ac[g][rare] == 0 for g in occupied)), low, high)


def scan(job):
    chrom, path, groups, max_ac, shard = job
    shard.mkdir(parents=True, exist_ok=True)
    receipt = shard / 'complete.json'
    settings = dict(input=identity(path), program=identity(__file__),
                    shared_qc=identity(Path(__file__).with_name('cross_cohort_anchor.py')),
                    groups=sorted(groups), max_ac=max_ac)
    if receipt.is_file() and json.loads(receipt.read_text()) == settings and all((shard / f).is_file() for f in ('counts.tsv', 'flow.tsv')):
        return
    receipt.unlink(missing_ok=True)
    counts = defaultdict(lambda: [0, 0, 0., 0.])
    flow = Counter()
    # Most positions have one ALT. Read the short identifying prefix in bytes
    # and avoid decoding the dozens of unused annotation columns there.
    with gzip.open(path, 'rb') as f:
        fields = next(f).decode().rstrip('\r\n').split('\t')
        if fields[:5] != ['chrom','pos','ref','population','alts']:
            raise ValueError(f'Unexpected step 3 shard header in {path}')
        wanted = ['chrom','pos','ref','population','alts','alt_acs','alt_ans','count_mode','flags']
        indices = [fields.index(k) for k in wanted]
        previous = 0
        parts = (line.split(b'\t', 5) for line in f)
        for raw_pos, items in itertools.groupby(parts, key=lambda v: v[1]):
            pos = int(raw_pos)
            records = list(items)
            if pos <= previous or any(v[0] != chrom.encode() for v in records):
                raise ValueError(f'Unexpected order or chromosome in {path} at {pos}')
            previous = pos
            if all(b',' not in v[4] for v in records):
                flow['not_two_listed_SNV_ALTs'] += 1
                continue
            rows = []
            for v in records:
                values = v[:5] + v[5].rstrip(b'\r\n').split(b'\t', max(indices)-4)
                rows.append({key: values[index].decode() for key,index in zip(wanted,indices)})
            status, result = classify(rows, groups, max_ac)
            flow[status] += 1
            if result is not None:
                key, observed, low, high = result
                cell = counts[key]
                for i, v in enumerate((1, observed, low, high)):
                    cell[i] += v
    with TemporaryDirectory(dir=shard) as stage:
        tmp = Path(stage)
        write_tsv(tmp / 'counts.tsv', FIELDS, ([chrom, *k, *v] for k, v in sorted(counts.items())))
        write_tsv(tmp / 'flow.tsv', ['chrom', 'classification', 'sites'], ([chrom,k,v] for k,v in sorted(flow.items())))
        for name in ('counts.tsv', 'flow.tsv'):
            os.replace(tmp / name, shard / name)
    atomic_json(receipt, settings)
    print(chrom, 'eligible', flow['eligible'], flush=True)


def main():
    import pandas as pd
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--summary-root', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--workers', type=int, default=4)
    p.add_argument('--max-ac', type=int, default=10)
    p.add_argument('--chromosomes', default='autosomes')
    a = p.parse_args()
    if not 1 <= a.max_ac <= 100 or a.workers < 1:
        p.error('Expected positive workers and max-ac in 1..100')
    selected = chromosomes(a.chromosomes)
    if not selected or any(c not in [f'chr{i}' for i in range(1,23)] for c in selected):
        p.error('Select autosomes')
    files = sources(a.summary_root, 'gnomad', 'ALL', selected)
    root = a.summary_root / 'gnomad'
    manifest = next(d/'manifest.json' for d in (data_path(root,'qc'),root/'qc',root/'metadata') if (d/'manifest.json').is_file())
    groups = set(json.loads(manifest.read_text())['populations']) - {'ALL'}
    if len(groups)<2 or {'OTH','REMAINING'} <= groups:
        raise ValueError('Expected a non-overlapping gnomAD group partition, with only one residual category.')
    a.out.mkdir(parents=True, exist_ok=True)
    with (a.out/'run.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        (a.out/'complete.json').unlink(missing_ok=True)
        jobs = [(c, files[c], groups, a.max_ac, a.out/'shards'/c) for c in selected]
        with ProcessPoolExecutor(max_workers=min(a.workers,len(jobs))) as pool:
            list(pool.map(scan,jobs))
        data = pd.concat([pd.read_table(j[-1]/'counts.tsv') for j in jobs],ignore_index=True)
        flow = pd.concat([pd.read_table(j[-1]/'flow.tsv') for j in jobs],ignore_index=True)
        summary = []
        for (k,band),g in data.groupby(['rarer_AC','partner_AC_band']):
            n,o,lo,hi = g[FIELDS[3:]].sum()
            # Conservative end of the sampling envelope. Positive excess is
            # evidence of more segregation than either called-set extreme.
            point = (o-hi)/n
            deleted = (o-g.pool_only-hi+g.expected_high)/(n-g.sites).replace(0,np.nan)
            m=len(g)
            width=t.ppf(.975,m-1)*math.sqrt((m-1)*np.var(deleted)) if m>=3 else np.nan
            summary.append([k,band,int(n),int(o),o/n,lo/n,hi/n,point,point-width,point+width,m])
        cols=['rarer_AC','partner_AC_band','sites','pool_only','observed_fraction','expected_low','expected_high','excess_over_upper','ci_low','ci_high','informative_chromosomes']
        with TemporaryDirectory(dir=a.out) as stage:
            tmp=Path(stage)
            for name,table in [('sampling',pd.DataFrame(summary,columns=cols)),('chromosome_counts',data),('eligibility',flow)]:
                table.to_csv(tmp/(name+'.tsv'),sep='\t',index=False,na_rep='NA')
                os.replace(tmp/(name+'.tsv'),a.out/(name+'.tsv'))
        atomic_json(a.out/'complete.json',dict(status='complete' if len(data) else 'no_eligible_sites',chromosomes=selected,
                    groups=sorted(groups),max_ac=a.max_ac,manifest=identity(manifest)))
    print(a.out/'sampling.tsv',flush=True)


if __name__=='__main__':
    main()
