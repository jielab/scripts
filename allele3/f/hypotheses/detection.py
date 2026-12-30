"""Estimate standardized risks and balance-by-impact interactions on a fixed target distribution."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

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


def dose_main():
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

"""Composition of extra-base detections and a fixed-margin co-detection benchmark."""

# H1 codetection
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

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


# Vary the All of Us extra-ALT AF cutoff on the original, fixed anchor risk set.
from concurrent.futures import ProcessPoolExecutor
import gzip
import os


from cross_cohort_anchor import COMP, ascertain, sources


CELL = STRATA + ['MAF_bin']
AUDIT = ['chrom','pos','ref','alt','context','anchor','AN_bin','MAF_bin',
         'anchor_AF_gnomAD','anchor_AF_peer','candidate1','candidate1_AF',
         'candidate2','candidate2_AF','reported_ALT_AF_sum','reported_ALT_AF_sum_gt_one',
         'count_mode','ref_evidence_peer']


def read_cases(job):
    """Decode only the affected positive sites from the autosomal frequency shard."""
    chrom, pop, peer, cases, baseline = job
    targets = {int(r.pos): r for r in cases.itertuples(index=False)}
    if not targets:
        return []
    wanted = pop.encode()
    rows = []
    with gzip.open(peer, 'rb') as handle:
        fields = next(handle).decode().rstrip('\r\n').split('\t')
        i, j = fields.index('pos'), fields.index('population')
        for line in handle:
            prefix = line.split(b'\t', max(i,j)+1)
            if prefix[j] != wanted:
                continue
            pos = int(prefix[i])
            target = targets.get(pos)
            if target is None:
                continue
            raw = dict(zip(fields, line.decode().rstrip('\r\n').split('\t'), strict=True))
            if raw['chrom'] != chrom:
                raise ValueError(f'Wrong chromosome at {peer}:{pos}')
            reason, hit = ascertain(raw, target.ref, target.anchor, baseline)
            if hit is None or hit[0] != target.extra_count:
                raise ValueError(f'Cannot recover baseline count at {chrom}:{pos}: {reason}')
            af = dict(zip(raw['alts'].split(','), map(float,raw['alt_afs'].split(',')),strict=True))
            rest = sorted(set('ACGT') - {target.ref,target.anchor})
            bases = sorted(b for b in rest if af.get(b,0) >= baseline)
            if bases != sorted(target.bases.split(',')):
                raise ValueError(f'Cannot recover baseline base identities at {chrom}:{pos}')
            oriented = target.anchor.translate(COMP) if target.ref in 'AG' else target.anchor
            rows.append(dict(chrom=chrom, pos=pos, ref=target.ref, alt=target.anchor,
                context=target.context, anchor=oriented, AN_bin=target.AN_bin, MAF_bin=target.band,
                anchor_AF_gnomAD=target.anchor_AF, anchor_AF_peer=af[target.anchor],
                candidate1=rest[0], candidate1_AF=af.get(rest[0],np.nan),
                candidate2=rest[1], candidate2_AF=af.get(rest[1],np.nan),
                reported_ALT_AF_sum=sum(af.values()), reported_ALT_AF_sum_gt_one=sum(af.values())>1+1e-10,
                count_mode=raw['count_mode'], ref_evidence_peer=raw['ref_evidence']))
            del targets[pos]
            if not targets:
                break
    if targets:
        raise ValueError(f'Missing {len(targets)} baseline case sites on {chrom} in {peer}')
    return rows


def reclassify(denom, events, threshold):
    cells = denom[CELL + ['tested']].copy()
    updated = events[CELL].copy()
    called = (events[['candidate1_AF','candidate2_AF']] >= threshold).sum(axis=1)
    updated['extra_one'] = called.eq(1).astype(int)
    updated['extra_two'] = called.eq(2).astype(int)
    grouped = updated.groupby(CELL,as_index=False)[['extra_one','extra_two']].sum()
    cells = cells.merge(grouped, how='outer', on=CELL, validate='one_to_one')
    if cells.tested.isna().any():
        raise ValueError('Case in unknown original denominator stratum')
    cells[['extra_one','extra_two']] = cells[['extra_one','extra_two']].fillna(0).astype(int)
    cells['impact'] = 'all'
    return cells


def threshold_main():
    p=argparse.ArgumentParser(description='Vary the All of Us extra-ALT AF cutoff on the original, fixed anchor risk set.')
    p.add_argument('--cross-root', required=True, type=Path)
    p.add_argument('--population', required=True, choices=POPS)
    p.add_argument('--panel', required=True, type=Path, help='Complete hypotheses/panel_POP/matched_panel.tsv')
    p.add_argument('--summary-root', required=True, type=Path)
    p.add_argument('--extra-af', nargs='+', type=float, help='Higher cutoffs. Defaults to 0.0003 and 0.001 when above baseline.')
    p.add_argument('--workers', type=int, default=min(4,int(os.environ.get('LSB_DJOB_NUMPROC',1))))
    p.add_argument('--out', required=True, type=Path)
    a=p.parse_args()
    root = a.cross_root/a.population
    cfg = json.loads((root/'settings.json').read_text())
    baseline = float(cfg['min_peer_AF'])
    extra = a.extra_af if a.extra_af is not None else [x for x in (0.0003,0.001) if x > baseline]
    if a.workers < 1 or any(not baseline <= x <= 1 for x in extra):
        p.error('Require positive workers and extra AF cutoffs at or above the recorded baseline and at most one')
    tiers = sorted(set([baseline, *extra]))
    fine = full_counts(root)
    denom = fine.groupby(CELL,as_index=False)[COUNTS].sum()
    panel = pd.read_table(a.panel)
    if not panel.population.eq(a.population).all() or panel.duplicated(['chrom','pos']).any():
        raise ValueError('Incomplete, duplicate or wrong-population matched panel')
    cases = panel[panel.extra_count > 0].copy()
    if not set(cases.extra_count) <= {1,2} or not set(cases.chrom) <= set(CHRS):
        raise ValueError('Unexpected extra-base count or chromosome')
    paths = sources(a.summary_root, 'allofus', a.population, CHRS)
    jobs = [(c,a.population,paths[c],cases[cases.chrom==c],baseline) for c in CHRS]
    with ProcessPoolExecutor(max_workers=min(len(CHRS),a.workers)) as pool:
        rows = [r for batch in pool.map(read_cases,jobs) for r in batch]
    if len(rows) != len(cases):
        raise ValueError('Baseline cases unavailable or incomplete')
    events = pd.DataFrame(rows, columns=AUDIT)
    rates, effects = [], []
    for cutoff in tiers:
        cells = reclassify(denom, events, cutoff)
        if cutoff == baseline:
            lhs = cells.set_index(CELL)[COUNTS].sort_index()
            rhs = denom.set_index(CELL)[COUNTS].sort_index()
            pd.testing.assert_frame_equal(lhs, rhs, check_dtype=False)
        raw = cells.groupby('MAF_bin',as_index=False)[COUNTS].sum()
        raw['any_per_100k'] = 100000*(raw.extra_one+raw.extra_two)/raw.tested
        raw['both_per_100k'] = 100000*raw.extra_two/raw.tested
        rates.append(raw.assign(population=a.population,extra_AF_cutoff=cutoff))
        for label, bands in [('extremes',(BANDS[0],BANDS[-1])),('dose',BANDS)]:
            _, fitted = run_one(cells,bands,False,a.population,label)
            effects.append(pd.DataFrame(fitted).assign(extra_AF_cutoff=cutoff))
    with stage(a.out) as out:
        write(pd.concat(rates), out/'threshold_rates.tsv')
        write(pd.concat(effects), out/'threshold_effects.tsv')
        write(events.assign(population=a.population), out/'case_audit.tsv')
        (out/'settings.json').write_text(json.dumps({
            'thresholds':tiers,'baseline_anchor_AF_cutoff':baseline,'population':a.population,
            'original_denominator':int(denom.tested.sum()),'audited_positive_sites':len(events),
            'case_panel':str(a.panel.resolve()),'target':str(a.summary_root.resolve()),
            'rule':'Hold peer anchor verification and the entire original denominator fixed. Apply higher thresholds to each remaining candidate separately. Missing candidate AF denotes an unreported base on this ascertained peer row, not a measured zero.',
            'analysis':'Standardize over chromosome, strand-oriented context, anchor, and gnomAD allele number. Impact strata are pooled.',
            'counts':'The released All of Us summary lacks AC/AN. Target allele number, minimum AC and joint REF occupancy cannot be recovered.'
        },indent=2)+'\n')



if __name__=='__main__':
    mode=sys.argv.pop(1)
    {'dose':dose_main,'h1-codetection':main,'h1-threshold':threshold_main}[mode]()
