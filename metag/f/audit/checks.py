"""Check the full published bins and prepare deterministic inputs for sensitivity tests."""
from collections import Counter
from pathlib import Path
import json
import shutil

from common import atomic_json, locked, sha256
from rank_paper import analyze, read_sample, truth_rows
from ranked_storage import staging, publish_directory, recover_directory
from read_diagnostics import CACHE_FILES, cache_ok, sample_key, scan, tsv_rows
from audit_io import write_rows


def sample_cache(folder, s, work, n, seed):
    key = sample_key(folder, n, seed)
    target = work / 'cache' / 'read_diagnostics' / s['sample'] / key
    with locked(target.parent / (key + '.lock')):
        recover_directory(target)
        if not cache_ok(target):
            with staging(target.parent, '.audit-') as tmp:
                scan(folder, s, tmp, n, seed)
                atomic_json(tmp / 'complete.json', dict(bytes={k: (tmp / k).stat().st_size for k in CACHE_FILES},
                                                        sha256={k: sha256(tmp / k) for k in CACHE_FILES}))
                publish_directory(tmp, target)
    return target


def inventory(folder, s, dest):
    taxa = list(tsv_rows(folder / 'taxa.tsv'))
    levels = Counter()
    known = {r['taxid']: r for r in taxa}
    target_data = []
    for row in taxa:
        levels[row['group'], row['rank']] += int(row['pairs'])
    totals = Counter()
    by_reason = Counter()
    for row in tsv_rows(folder / 'taxon_evidence.tsv'):
        amount = int(row['pairs'])
        if amount < 0:
            raise ValueError('Negative published evidence count')
        taxon = known[row['final_taxid']]
        if taxon['rank'] == 'species' and taxon['group'] in ('human', 'plant', 'mammal', 'virus'):
            target_data.append((s['sample'], taxon['group'], taxon['taxid'], taxon['name'],
                                taxon['pairs'], row['evidence'], amount))
        totals[row['final_taxid']] += amount
        by_reason[row['evidence']] += amount
    if totals != Counter({r['taxid']: int(r['pairs']) for r in taxa}):
        raise ValueError('taxon_evidence totals differ from taxa.tsv')
    if by_reason != Counter({r['evidence']: int(r['pairs']) for r in tsv_rows(folder / 'evidence.tsv')}):
        raise ValueError('Reason counts disagree with evidence.tsv')
    write_rows(dest / 'historical_evidence.tsv', ['sample', 'reason', 'pairs'],
               [(s['sample'], k, v) for k, v in by_reason.items()])
    write_rows(dest / 'target_species_support.tsv',
               'sample group taxid name bin_pairs evidence supporting_pairs'.split(), target_data)
    n = s['pairs']
    if sum(levels.values()) != n:
        raise ValueError('Sum of taxon bins differs from input pairs')
    species = sum(v for (_, rank), v in levels.items() if rank == 'species')
    higher = n - s['unclassified_pairs'] - species
    if s['exact_species_pairs'] != species or higher < 0:
        raise ValueError('Summary species count differs from taxon bins')
    moves = Counter()
    for row in tsv_rows(folder / 'transitions.tsv'):
        moves[row['kraken_group'] == 'unclassified', row['final_group'] == 'unclassified'] += int(row['pairs'])
    if sum(moves.values()) != n or moves[True, True] + moves[False, True] != s['unclassified_pairs']:
        raise ValueError('Transition counts do not reconcile')
    write_rows(dest / 'inventory.tsv', 'sample input_pairs species higher unclassified initial_unclassified rescued lost_label database confidence'.split(),
               [[s['sample'], n, species, higher, s['unclassified_pairs'], moves[True, True] + moves[True, False],
                 moves[True, False], moves[False, True], s['request']['database'], s['request']['settings']['confidence']]])
    write_rows(dest / 'ranks.tsv', ['sample', 'group', 'rank', 'pairs'],
               [(s['sample'], g, r, num) for (g, r), num in sorted(levels.items())])


def physical(folder, s, dest, truth, single):
    bins, _, _, final, raw, _, issues = analyze(folder, s, True, True, truth, single, {})
    write_rows(
        dest /
        'evidence_issues.tsv',
        'sample scope taxid label expected observed difference'.split(),
        issues)
    if final:
        write_rows(dest / 'truth.tsv', 'sample rank label labeled evaluable positives called tp fp fn precision recall f1 method'.split(),
                   [row + [name] for name, score in [('kraken', raw), ('final', final)] for row in score.tables(s['sample'])[0]])
    if issues:
        raise ValueError(f'{len(issues)} evidence discrepancies; see evidence_issues.tsv')
    expected = {str(Path(r['bin']) / name) for r in bins.values() for name in ('R1.fastq.gz', 'R2.fastq.gz')}
    present = {str(p.relative_to(folder)) for p in (folder / 'bins').rglob('*.fastq.gz')}
    if expected != present:
        raise ValueError('Physical FASTQ manifest mismatch: ' + str(sorted(present ^ expected)[:10]))
    return len(bins)


def paper_counts(work, s, dest, stages):
    source = work / 'paper/main/ranked/samples.tsv'
    sid = s['sample']
    if not source.is_file():
        stages.append(['paper_counts', 'not_run', 'paper/main/ranked/samples.tsv missing'])
        return
    rows = [r for r in tsv_rows(source) if r['sample'] == sid]
    if not rows:
        stages.append(['paper_counts', 'not_run', 'Sample outside current paper report'])
        return
    if len(rows) != 1:
        raise ValueError('Duplicate paper sample: ' + sid)
    row = rows[0]
    expected = {'pairs': s['pairs'], 'species_pairs': s['exact_species_pairs'],
                'unclassified_pairs': s['unclassified_pairs'],
                'higher_rank_pairs': s['pairs'] - s['exact_species_pairs'] - s['unclassified_pairs'],
                'database': s['request']['database'], 'code': s['request']['code']}
    data = [(sid, k, v, row.get(k, 'NA'), str(v) == row.get(k)) for k, v in expected.items()]
    write_rows(dest / 'paper_counts.tsv', ['sample', 'field', 'split', 'paper', 'matches'], data)
    if not all(r[-1] for r in data):
        raise ValueError('Paper report differs from current split; see paper_counts.tsv')


def refine_tables(work, folder, s, dest, stages):
    from metag_refine_tables import SCHEMA, collect
    from contextlib import ExitStack
    import csv

    root = work / 'main/refine'
    if not (root / 'main' / s['sample']).exists() and (work / 'refine/main' / s['sample']).exists():
        root = work / 'refine'
    with ExitStack() as handles:
        writers = {}
        for name, fields in SCHEMA.items():
            h = handles.enter_context((dest / (name + '.tsv.part')).open('w', newline=''))
            writers[name] = csv.writer(h, delimiter='\t', lineterminator='\n')
            writers[name].writerow(fields)
        # The upstream collector checks split identity, table SHA256, headers and sample IDs.
        collect(root, s['sample'], sha256(folder / 'summary.json'), writers)
    for name in SCHEMA:
        (dest / (name + '.tsv.part')).replace(dest / (name + '.tsv'))
    status, = tsv_rows(dest / 'refine_status.tsv')
    sample_state = status['state']
    if sample_state != 'complete':
        outcome = 'not_run' if sample_state == 'not_run' else 'review'
        stages.append(['historical_refine', outcome, sample_state])
    details = []
    for name in SCHEMA:
        count = sum(1 for _ in tsv_rows(dest / (name + '.tsv')))
        assay = name.removeprefix('refine_')
        state = status[assay] if sample_state == 'complete' and assay in ('blast', 'amr') else sample_state
        details.append((s['sample'], name, state, count, int(count == 0)))
    write_rows(dest / 'refine_table_inventory.tsv', 'sample table state data_rows header_only'.split(), details)


def input_stamps(s, dest, stages):
    from rank_workflow import stamp
    details = []
    for kind, records in [('catalog', s['request'].get('catalog', [])),
                          ('program', s['request'].get('programs', [])),
                          ('reference', s.get('reference_states', []))]:
        for previous in records:
            path = Path(previous[0])
            current = stamp(path) if path.is_file() else [str(path), None, None]
            details.append((s['sample'], kind, *previous, current[1], current[2], int(previous == current)))
    write_rows(dest / 'input_provenance.tsv',
               'sample kind path historical_bytes historical_mtime_ns current_bytes current_mtime_ns matches'.split(), details)
    if any(not row[-1] for row in details):
        stages.append(['historical_inputs', 'review', 'Current program, catalog or reference stamp differs from the split receipt'])


def check_sample(spec, i, dest, step, stages):
    folder = Path(spec['folders'][i])
    opts = spec['options']
    with read_sample(folder):
        s = json.loads((folder / 'summary.json').read_text())
        if s['sample'] != '/'.join(folder.parts[-2:]):
            raise ValueError('Folder and sample identity differ')
        work = Path(spec['cfg']['work_dir'])
        step('read_paper_counts', paper_counts, work, s, dest, stages)
        step('read_refine_tables', refine_tables, work, folder, s, dest, stages)
        step('program_and_reference_stamps', input_stamps, s, dest, stages)
        step('full_bin_counts', inventory, folder, s, dest)
        truth = opts.get('truth')
        single = len(spec['folders']) == 1
        if truth:
            found = step('truth_input', lambda: next(truth_rows(truth, s['sample'], single), None) is not None)
            if not found:
                stages.append(['independent_truth', 'not_run', 'No matched labels for this sample'])
                truth = None
        else:
            stages.append(['independent_truth', 'not_run', 'No independent truth supplied'])
        step('raw_assignment_and_physical_fastq', physical, folder, s, dest, truth, single)
        cache = step(
            'paired_sample_cache',
            sample_cache,
            folder,
            s,
            Path(
                spec['cfg']['work_dir']),
            opts['pairs'],
            opts['seed'])
        if cache:
            shutil.copyfile(cache / 'qc.tsv', dest / 'sampled_read_qc.tsv')
            atomic_json(dest / 'cache.json', dict(sample=s['sample'], path=str(cache), pairs=min(opts['pairs'], s['pairs']),
                        split_sha256=sha256(folder / 'summary.json')))
