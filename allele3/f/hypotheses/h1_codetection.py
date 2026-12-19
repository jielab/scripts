"""Composition of extra-base detections and a fixed-margin co-detection benchmark."""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from publication.anchor_audit import read_shards, standardized
from shared import BANDS, CHRS, POPS, STRATA, jackknife, stage, write

COUNTS = ['tested', 'extra_one', 'extra_two']
EXTREMES = (BANDS[0], BANDS[-1])


def validate_counts(x, keys):
    a = x[COUNTS].to_numpy(dtype=float)
    if (x.empty or x[keys].isna().any().any() or x.duplicated(keys).any()
        or not np.isfinite(a).all() or not np.equal(a, np.floor(a)).all()
        or (a < 0).any() or (x.tested <= 0).any()
        or (x.extra_one + x.extra_two > x.tested).any()
        or not set(x.MAF_bin) <= set(BANDS)
        or not set(x.impact) <= {'high','lower','missing'}):
        raise ValueError('Invalid or duplicate occurrence cell')


def full_counts(root):
    cfg = json.loads((root/'settings.json').read_text())
    if cfg['population'] != root.name or sorted(cfg['chromosomes']) != sorted(CHRS):
        raise ValueError(f'Incomplete or inconsistent autosomal scan at {root}')
    x = read_shards(root, 'counts', CHRS)
    validate_counts(x, STRATA + ['MAF_bin','impact'])
    broad = pd.read_table(root/'rates.tsv')
    keys = ['MAF_bin','impact']
    validate_counts(broad, keys)
    observed = x.groupby(keys)[COUNTS].sum().sort_index()
    expected = broad.set_index(keys)[COUNTS].sort_index()
    pd.testing.assert_frame_equal(observed, expected, check_dtype=False)
    return x


def benchmark(x, design):
    # Only K=u+v is known. Maximize the fixed-margin expectation u*v/n.
    x = x.copy()
    k = x.extra_one + 2*x.extra_two
    left = k//2
    x['null_max'] = left.astype(float)*(k-left)/x.tested
    result = []
    for band in ('all', *BANDS):
        for impact in ('all','high','lower'):
            sel = x
            if band != 'all':
                sel = sel[sel.MAF_bin == band]
            if impact != 'all':
                sel = sel[sel.impact == impact]
            n, one, both = sel[COUNTS].sum()
            expected = sel.null_max.sum()
            result.append(dict(design=design, band=band, impact=impact, n_strata=len(sel),
                tested=int(n), extra_one=int(one), extra_two=int(both),
                max_expected_both_under_null=expected,
                observed_over_max_expected=both/expected if expected else np.nan))
    return pd.DataFrame(result)


def divide(numerator, denominator):
    return numerator/denominator if denominator > 0 else np.nan


def report_composition(fracs, deletions, counts):
    low, high = fracs
    point = divide(high, low)
    valid = [v for v in deletions if np.isfinite(v)]
    lo = hi = np.nan
    if point > 0 and len(valid) == len(CHRS) and min(valid) > 0:
        lo, hi = np.exp(jackknife(math.log(point), np.log(valid)))
    return dict(fraction_low=low, fraction_balanced=high, ratio=point,
                ci_low=lo, ci_high=hi, finite_deletions=len(valid),
                deletion_min=min(valid, default=np.nan), deletion_max=max(valid, default=np.nan),
                raw_single_low=counts[0][0], raw_both_low=counts[0][1],
                raw_single_balanced=counts[1][0], raw_both_balanced=counts[1][1])


def composition_full(counts):
    rows = []
    for split in (False, True):
        common = standardized(counts, split)
        for impact in (('lower', 'high') if split else ('all',)):
            tab = common[common.impact == impact]
            cols = ['weighted_any','weighted_extra_two','extra_one','extra_two']
            by = tab.groupby(['chrom','MAF_bin'])[cols].sum()
            keys = pd.MultiIndex.from_product([CHRS, EXTREMES], names=by.index.names)
            by = by.reindex(keys, fill_value=0)
            full = by.groupby('MAF_bin').sum()
            def fractions(t):
                return [divide(t.loc[b,'weighted_extra_two'], t.loc[b,'weighted_any']) for b in EXTREMES]
            deleted = []
            for chrom in CHRS:
                low, high = fractions(full-by.loc[chrom])
                deleted.append(divide(high, low))
            raw = full.loc[list(EXTREMES),['extra_one','extra_two']].to_numpy()
            rows.append(dict(impact=impact, **report_composition(fractions(full), deleted, raw)))
    return pd.DataFrame(rows)


def composition_archive(rates, deletions, pop):
    rows = []
    for impact in ('all', 'lower', 'high'):
        r = rates[(rates.population==pop) & (rates.impact==impact)].set_index('band')
        if set(r.index) != set(EXTREMES) or not r.index.is_unique:
            raise ValueError(f'Unpaired standardization rows for {pop} {impact}')
        d = deletions[(deletions.population==pop) & (deletions.impact==impact)].pivot(
            index='omit', columns='endpoint', values='RR')
        if set(d.index) != {'none', *CHRS}:
            raise ValueError(f'Incomplete chromosome deletions for {pop} {impact}')
        ratios = d.weighted_extra_two / d.weighted_any.where(d.weighted_any>0)
        fracs = [divide(r.at[b,'both_per_100k'],r.at[b,'any_per_100k']) for b in EXTREMES]
        if not np.isclose(divide(fracs[1],fracs[0]), ratios['none'], equal_nan=True):
            raise ValueError(f'Full-sample rates disagree with deletion table for {pop} {impact}')
        raw = r.loc[list(EXTREMES), ['one','both']].to_numpy()
        rows.append(dict(impact=impact, **report_composition(fracs, ratios.loc[list(CHRS)], raw)))
    return pd.DataFrame(rows)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument('--cross-root', type=Path, help='Complete main/cross_cohort with chromosome counts')
    mode.add_argument('--paper-root', type=Path, help='Released paper/ng with source_data and tables/cross_cohort')
    p.add_argument('--out', type=Path, required=True)
    args=p.parse_args()
    benchmarks, estimates = [], []
    if args.paper_root:
        src = args.paper_root/'source_data'
        rates = pd.read_table(src/'standardized_rates.tsv')
        deletions = pd.read_table(src/'deletion.tsv')
        cross = args.paper_root/'tables/cross_cohort'
    else:
        cross = args.cross_root
    for pop in POPS:
        root = cross/pop
        broad = pd.read_table(root/'rates.tsv')
        validate_counts(broad, ['MAF_bin','impact'])
        benchmarks.append(benchmark(broad,'MAF_impact_only').assign(population=pop))
        if args.cross_root:
            fine = full_counts(root)
            benchmarks.append(benchmark(fine,'chrom_context_anchor_AN_MAF_impact').assign(population=pop))
            estimate = composition_full(fine)
        else:
            estimate = composition_archive(rates, deletions, pop)
        estimates.append(estimate.assign(population=pop))
    with stage(args.out) as out:
        write(pd.concat(benchmarks), out/'codetection.tsv')
        write(pd.concat(estimates), out/'conditional_fraction.tsv')
        (out/'settings.json').write_text(json.dumps({
            'inputs':str(cross.resolve()), 'mode':'full_shards' if args.cross_root else 'published_aggregate',
            'risk_set':'Peer-confirmed gnomAD REF/ALT anchors with positive All of Us anchor AF.',
            'fraction':'Standardized both-extra detection rate divided by standardized any-extra detection rate.',
            'contrast':'MAF 40-50% versus 1-5%; common-stratum minimum group size weights; paired chromosome log jackknife.',
            'null':'Place each candidate on a fixed number of uniformly drawn sites independently in each cell. E[both]=u*v/n <= floor((u+v)/2)*ceil((u+v)/2)/n. Sum upper bounds over strata.',
            'interpretation':'Detection heterogeneity, mutation and technical processes can violate uniform placement. The ratio uses a null expectation, not a biological mutation rate. Candidate labels can be oriented consistently within fine strata.',
            'ref_evidence':'The target panel is AF-only. Positive target REF and joint four-base occupancy cannot be established.'
        }, indent=2)+'\n')


if __name__=='__main__':
    main()
