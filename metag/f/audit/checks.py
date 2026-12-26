"""Check the full published bins and prepare deterministic inputs for sensitivity tests."""

# Publish complete diagnostic tables so a killed worker leaves a readable partial report.
from pathlib import Path

from read_diagnostics import write_rows as write_tsv


def write_rows(path, fields, data):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + '.tmp')
    try:
        write_tsv(tmp, fields, data)
        tmp.replace(path)
    finally:
        tmp.unlink(missing_ok=True)


# Checks
# Checks
from collections import Counter
import json
import shutil

from common import atomic_json, locked, sha256
from rank_paper import analyze, read_sample, truth_rows
from storage_layout import staging, publish_directory, recover_directory
from read_diagnostics import CACHE_FILES, cache_ok, sample_key, scan, tsv_rows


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


# Publish a portable report even when an LSF worker was killed before producing a receipt.
from collections import defaultdict
import csv
from html import escape
from statistics import mean


def report(spec):
    out = Path(spec['out'])
    folders = list(map(Path, spec['folders']))
    checks = []
    inventories = []
    trials = []
    for folder in [*(out / 'samples' / str(i) for i in range(1, len(folders) + 1)), out / 'comparison']:
        scope = 'comparison' if folder.name == 'comparison' else '/'.join(
            folders[int(folder.name) - 1].parts[-2:])
        receipt = folder / 'status.json'
        if receipt.is_file():
            checks.extend((scope, *s) for s in json.loads(receipt.read_text()))
        else:
            checks.append((scope, 'worker', 'failed', 'Missing worker receipt. See scheduler logs.'))
        f = folder / 'inventory.tsv'
        if f.is_file():
            inventories.extend(tsv_rows(f))
    write_rows(out / 'checks.tsv', ['scope', 'check', 'status', 'detail'], checks)
    dest = out / 'tables'
    dest.mkdir(exist_ok=True)
    inputs = [*sorted((out / 'samples').glob('*/*.tsv')), *sorted((out / 'comparison').rglob('*.tsv'))]
    groups = defaultdict(list)
    for p in inputs:
        groups[p.name].append(p)
    for name, paths in groups.items():
        with (dest / name).open('w', newline='') as h:
            writer = csv.writer(h, delimiter='\t', lineterminator='\n')
            head = None
            for path in paths:
                with path.open(newline='') as src:
                    reader = csv.reader(src, delimiter='\t')
                    fields = next(reader)
                    if head is None:
                        head = fields
                        writer.writerow(head)
                    if fields != head:
                        raise ValueError('Inconsistent audit headers: ' + name)
                    writer.writerows(reader)
    trial_file = dest / 'yield.tsv'
    if trial_file.is_file():
        trials = list(tsv_rows(trial_file))
    summary = defaultdict(list)
    def add_cohort(sample, scenario, confidence, counts):
        dataset = sample.split('/')[0]
        for scope in [('dataset', dataset), ('all', 'ALL')]:
            summary[scope + (scenario, confidence)].append(counts)

    for r in inventories:
        counts = tuple(int(r[k]) for k in ('input_pairs', 'species', 'higher', 'unclassified'))
        add_cohort(r['sample'], 'production', 'as_run', counts)
    for r in trials:
        if not int(r['is_control']):
            counts = tuple(int(r[k]) for k in ('pairs', 'final_species', 'higher', 'unclassified'))
            add_cohort(r['sample'], r['scenario'], r['confidence'], counts)
    columns = 'scope dataset scenario confidence samples input_pairs species higher unclassified pooled_species_pct equal_sample_species_pct'.split()
    data = []
    for key, values in sorted(summary.items()):
        n, sp, hi, u = map(sum, zip(*values))
        per = [100 * s / t for t, s, _, _ in values if t]
        data.append((*key, len(values), n, sp, hi, u, round(100 * sp / n, 4)
                    if n else 'NA', round(mean(per), 4) if per else 'NA'))
    write_rows(dest / 'cohort_yield.tsv', columns, data)
    problems = [c for c in checks if c[2] != 'pass']
    failed = sum(c[2] == 'failed' for c in checks)
    untested = sum(c[2] == 'not_run' for c in checks)
    reviews = sum(c[2] == 'review' for c in checks)
    state = 'partial_failure' if failed else 'complete_with_review' if reviews else 'complete'

    def table(fields, rows):
        def tr(tags, tag): return '<tr>' + ''.join(f'<{tag}>{escape(str(v))}</{tag}>' for v in tags) + '</tr>'
        return '<table>' + tr(fields, 'th') + ''.join(tr(row, 'td') for row in rows) + '</table>'
    links = ''.join(f'<li><a href="tables/{p.name}">{p.name}</a></li>' for p in sorted(dest.glob('*.tsv')))
    html = f"""<!doctype html><html lang="zh"><meta charset="utf-8"><title>METAG audit</title>
<style>body{{font:16px system-ui;max-width:1200px;margin:2em auto;padding:0 1em;color:#173643}}table{{border-collapse:collapse}}td,th{{padding:.4em;border:1px solid #c5d4d7}}th{{background:#eaf3f2}}li{{margin:.3em}}</style>
<h1>METAG 分箱审计</h1><p>{state} · 选择 {len(folders)} 个样本 · {failed} 项失败 · {reviews} 项待复核 · {untested} 项未测</p>
<h2>种级读对产出</h2>{table(columns, data)}
<p>production 使用全量原始读对。baseline 与 threshold 在相同抽样内各自重选 panel、计算核窗口、写入并复读临时 FASTQ。比较两种抽样情景可估计阈值效应。全量与抽样对比还受样本量、panel 和窗口数影响。</p>
<p>hit_evidence 给出首轮数据库命中端数及双端降级。transitions 给出历史、抽样原阈值和当前情景的去向。species_bins 和 yield 记录新增或消失的种级读对、改种及单读对物种。accuracy 中的 new_species 只评价新增标签有真值的子集，positive_control 是同参考植物读对，negative_control 是随机读对。随机对照的 called / evaluable 是错误给出标签的比例。</p>
<p>MAG 仅衡量对给定参考集合的回贴及覆盖。样本自身重建的 MAG 可用于评估可回收比例。独立物种正确率需要已知真值。not_run 表示未测。</p>
<h2>失败、待复核和未测项目</h2>{table(['范围', '检查', '状态', '详情'], problems)}
<p><a href="checks.tsv">完整检查清单</a> · <a href="request.json">输入与参数</a></p><h2>结果表</h2><ul>{links}</ul></html>"""
    (out / 'report.html').write_text(html, encoding='utf-8')
    atomic_json(
        out / 'status.json',
        dict(
            status=state,
            selected_samples=len(folders),
            failed_checks=failed,
            review=reviews,
            not_run=untested))
    from zipfile import ZipFile, ZIP_DEFLATED
    archive = out / 'audit_results.zip'
    with ZipFile(archive.with_suffix('.tmp'), 'w', compression=ZIP_DEFLATED) as z:
        members = [
            out / 'checks.tsv',
            out / 'report.html',
            out / 'request.json',
            out / 'status.json',
            *dest.glob('*.tsv')]
        members.extend(p for p in (out / 'logs').rglob('*') if p.is_file() and p.suffix in ('.err', '.out'))
        members.extend(p for p in (out / 'jobs').glob('*') if p.suffix in ('.cmd', '.out', '.err'))
        members.extend(p for p in (out / 'samples').glob('*/status.json'))
        members.extend((out / 'comparison').rglob('*.log'))
        if (out / 'comparison/status.json').is_file():
            members.append(out / 'comparison/status.json')
        if (out / 'jobs.tsv').exists():
            members.append(out / 'jobs.tsv')
        for p in members:
            z.write(p, p.relative_to(out))
    archive.with_suffix('.tmp').replace(archive)
    print(out / 'report.html', flush=True)
    return not failed
