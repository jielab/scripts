"""Vary the All of Us extra-ALT AF cutoff on the original, fixed anchor risk set."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

from h1_codetection import COUNTS, full_counts
from cross_cohort_anchor import COMP, ascertain, sources
from dose import run_one
from shared import BANDS, CHRS, POPS, STRATA, stage, write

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


def main():
    p=argparse.ArgumentParser(description=__doc__)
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
    main()
