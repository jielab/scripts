"""Publish a portable report even when an LSF worker was killed before producing a receipt."""
from collections import defaultdict
import csv
from html import escape
import json
from pathlib import Path
from statistics import mean
from common import atomic_json
from read_diagnostics import tsv_rows
from audit_io import write_rows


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
