#!/usr/bin/env python3
"""Read only published GU GRCh38 summary files, without handling individual genotypes."""

# Report
import argparse
from collections import Counter, defaultdict
import csv
from html import escape
import json
import os
from pathlib import Path
import sys
import tempfile
from urllib.parse import quote


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def table(rows, fields, limit=None):
    def cell(row, key):
        v = row.get(key, "")
        return escape(str(v))

    h = "".join(f"<th>{escape(title)}</th>" for k, title in fields)
    b = "".join(
        "<tr>" + "".join(f"<td>{cell(r, k)}</td>" for k, title in fields) + "</tr>" for r in rows[:limit]
    )
    return (
        '<div class="scroll"><table><thead><tr>'
        + h
        + "</tr></thead><tbody>"
        + b
        + "</tbody></table></div>"
    )


def read(root, name):
    with (root / name).open(newline="") as h:
        r = csv.DictReader(h, delimiter="\t")
        require(r.fieldnames, f"Missing header {root / name}")
        return list(r)


def ibd(root, plan, rows):
    totals = defaultdict(Counter)
    seen = set()
    for row in rows:
        c = row["chr"]
        path = root / "raw" / row["file"]
        require(
            c in plan["chroms"] and path.is_file() and (root / "jobs" / f"chr{c}.complete").is_file(),
            f"Incomplete {path}",
        )
        require(path.name not in seen, f"Duplicate {path.name}")
        seen.add(path.name)
        require(row["mask_mode"] == plan["mask_mode"], f"Different mask profile in {path.name}")
        ref = next(
            (
                x
                for x in sorted(plan["refs"], key=len, reverse=True)
                if path.name.startswith("chr" + c + "." + x + ".")
            ),
            None,
        )
        require(ref, f"Unrecognized call set {path.name}")
        n, passed = map(int, [row["native_segments"], row["passing_lod_length"]])
        require(0 <= passed <= n, f"Invalid segment counts {path.name}")
        totals[c, ref].update(native=n, passed=passed)
    out = []
    for c in plan["chroms"]:
        q = json.loads((root / "qc" / f"chr{c}.prepare.json").read_text())
        actual = {r["file"] for r in rows if r["chr"] == c}
        manifest = json.loads((root / "work" / f"chr{c}" / "merge" / "published.json").read_text())
        require(
            actual == set(manifest["files"]) and q["n"] == manifest["n"], f"Incomplete inventory chr{c}"
        )
        for r in plan["refs"]:
            require((c, r) in totals, f"Missing chr{c} {r}")
            out.append(
                dict(
                    chr=c,
                    ref=r,
                    n=q["n"],
                    shared=q["per_reference"][r],
                    masked=q["masked"][r],
                    **totals[c, r],
                )
            )
    h = f"<p>LOD ≥ {plan['lod']}，长度 ≥ {plan['min_length']:,} bp。计数按参考和染色体分别汇总。同一个体可能贡献多个片段，同一片段也可能匹配多个参考。</p>"
    h += table(
        out,
        [
            ("chr", "染色体"),
            ("ref", "参考"),
            ("n", "检测人数"),
            ("shared", "共同可判定位点"),
            ("masked", "掩膜位点"),
            ("native", "原始片段"),
            ("passed", "通过阈值的片段"),
        ],
    )
    return h, out


def phy(root, plan, rows):
    counts = Counter(r["status"] for r in rows)
    require(not counts["failed"], f"Failed tree workers in {root}")
    complete = {(r["row"], r["method"]) for r in rows if r["status"] == "ok"}
    for l in plan["leads"]:
        d = root / "loci" / l["unit"]
        require((d / "done.json").is_file(), f"Incomplete {d}")
        result = json.loads((d / "result.json").read_text())
        if result["status"] == "ok":
            for m in plan["methods"]:
                require(
                    (str(l["row"]), m) in complete and (d / m / "tree.nwk").is_file(),
                    f"Missing tree in {d}",
                )
    h = f"<p>成功拟合 {counts['ok']} 棵树，跳过 {counts['skipped']} 条记录。完整记录见 TSV。树叶数表示保留的现代单倍型种类数，古人类参考另外计数。</p>"
    h += table(
        rows,
        [
            ("snp", "COJO lead"),
            ("method", "方法"),
            ("status", "状态"),
            ("reason", "原因"),
            ("retained_copies", "合格拷贝"),
            ("unique_types", "唯一类型"),
            ("tree_modern_types", "现代树叶"),
            ("tree_fraction_total", "树覆盖比例"),
        ],
        200,
    )
    return h, rows


def write_table(path, rows):
    fields = list(rows[0])
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    p = argparse.ArgumentParser(prog="./gu.paper.sh", allow_abbrev=False)
    p.add_argument("mode", choices=["ibdmix", "phyml", "run"])
    p.add_argument("--target", choices=["1kg", "ygb", "both"], default="both")
    p.add_argument("--batches", choices=["ygb"], help=argparse.SUPPRESS)
    p.add_argument("--grch", choices=["38"], default="38")
    p.add_argument("--dir-out", type=Path)
    p.add_argument("--dir-ibdmix", type=Path)
    p.add_argument("--dir-phyml", type=Path)
    p.add_argument("--loci", type=Path)
    a = p.parse_args()
    base = Path(os.environ["GU_ANALYSIS_BASE"])
    dst = a.dir_out or base / "paper/38"
    name = a.loci.name if a.loci else "bald0.jma.cojo2"
    targets = ["1kg", "ygb"] if a.target == "both" else [a.target]
    modes = ["ibdmix", "phyml"] if a.mode == "run" else [a.mode]
    require(not a.dir_phyml or len(targets) == 1, "Use --dir-phyml with a single --target")
    tag = f"{a.mode}.{a.target}" + ("." + name if "phyml" in modes else "")
    sections = []
    tables = {}
    for mode in modes:
        for t in targets:
            if mode == "ibdmix":
                root = a.dir_ibdmix or base / "ibdmix/38"
                if root.name == "raw":
                    root = root.parent
                if not (root / "plan.json").is_file():
                    root = root / t
            else:
                root = a.dir_phyml or base / "phyml/38" / t / name
            plan = json.loads((root / "plan.json").read_text())
            require(
                (plan["mode"], plan["target"], plan["grch"]) == (mode, t, "38"),
                f"Wrong target, module or build: {root}",
            )
            if mode == "phyml" and a.loci:
                require(Path(plan["loci"]).name == name, f"COJO mismatch in {root}")
            rows = read(root, "summary.tsv")
            require(rows, f"Empty summary: {root}")
            body, data = (ibd if mode == "ibdmix" else phy)(root, plan, rows)
            filename = f"{tag}.{mode}.{t}.tsv"
            tables[filename] = data
            label = "IBDmix" if mode == "ibdmix" else "COJO 局部树"
            sections.append(
                f'<section><h2>{t.upper()} · {label}</h2><a href="{quote(filename)}">完整 TSV</a>{body}</section>'
            )
    html = (
        """<!doctype html><html lang="zh"><meta charset="utf-8"><title>GU · GRCh38</title>
<style>body{margin:3em auto;max-width:1120px;padding:0 4%;font:16px/1.7 system-ui;color:#18344a}
h1{font-size:32px;border-bottom:3px solid #128777}h2{display:inline-block;margin-right:1em}
a{color:#007267}section{margin-top:2em}.scroll{overflow:auto;max-height:480px}
table{border-collapse:collapse;width:100%;text-align:right;font-size:14px}
th,td{padding:7px 11px;white-space:nowrap}th{background:#17445c;color:white;position:sticky;top:0}
tr:nth-child(even){background:#eaf3f5}td:first-child{text-align:left}</style>
<h1>GU · GRCh38 分析汇总</h1><p>本页汇总已完成作业的统计量。局部树的相似性和原始片段数均不能单独证明古人类渗入。</p>"""
        + "".join(sections)
        + "</html>"
    )
    dst.mkdir(parents=True, exist_ok=True)
    page = tag + ".html"
    with tempfile.TemporaryDirectory(dir=dst) as temp:
        for file, rows in tables.items():
            write_table(Path(temp) / file, rows)
        (Path(temp) / page).write_text(html)
        for file in [*tables, page]:
            os.replace(Path(temp) / file, dst / file)
    print("DONE", dst / page)


# Generate PhyML summaries, figures and audits from completed GU results.
import subprocess

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parents[1] / '0f'))
from workflow_paths import configured_path


def phyml_paper_main():
    parser = argparse.ArgumentParser(prog='gu.paper.sh', description='Generate PhyML summaries, figures and audits from completed GU results.')
    modules = parser.add_subparsers(dest='module', required=True)
    report = modules.add_parser('phyml', help='Generate PhyML summaries, figures and audits from completed GU results.')
    for name, help_text in (
        ('normalize', 'Normalized results containing phyml/'),
        ('database', 'Existing results database for carrier validation'),
        ('dataset-dir', 'Saved dataset containing chr*/phyml.raw.tar.gz'),
        ('lead-table', 'Original lead table for the audit'),
        ('dir-phyml', 'Completed locus run or parent containing locus runs')):
        report.add_argument('--'+name, required=True, type=Path, help=help_text)
    report.add_argument('--dir-out', '--output', dest='output', type=Path,
        default=Path(configured_path('ANALYSIS_ROOT', 'gu', 'gu.paper', 'phyml')))
    args = parser.parse_args()
    for path in (args.database, args.lead_table):
        if not path.is_file(): parser.error('Missing input file: '+str(path))
    if not list((args.normalize/'phyml').glob('**/final/gwas_loci.tsv')):
        parser.error('--normalize contains no PhyML locus summaries')
    if not list(args.dataset_dir.glob('chr*/phyml.raw.tar.gz')):
        parser.error('--dataset-dir contains no saved PhyML archives')
    runs = sorted({p.parent.parent for p in args.dir_phyml.glob('**/final/evidence_trees.tsv')})
    if not runs or any(not (run/'loci').is_dir() for run in runs):
        parser.error('--dir-phyml must contain completed runs with final/evidence_trees.tsv and loci/')
    output = args.output.resolve()
    inputs = [args.normalize, args.dataset_dir, args.dir_phyml]
    if any(path.resolve().is_relative_to(output) or output.is_relative_to(path.resolve()) for path in inputs):
        parser.error('--dir-out must be separate from the input directories')
    engine = [sys.executable, str(ROOT/'phyml.py')]
    rscript = os.environ.get('WORKFLOW_RSCRIPT') or str(ROOT.parents[1]/'0f/0os.sh')
    commands = [('summary', engine+['report', '--normalize', str(args.normalize),
        '--database', str(args.database), '--output', str(output/'summary')])]
    for run in runs:
        relative = run.relative_to(args.dir_phyml)
        commands.append(('figures/'+str(relative), [rscript, '--vanilla', str(ROOT/'phyml.R'),
            '--out', str(run), '--dir-out', str(output/'figures'/relative)]))
    commands.append(('audit', engine+['audit', '--dataset-dir', str(args.dataset_dir),
        '--lead-table', str(args.lead_table), '--output', str(output/'audit')]))
    output.mkdir(parents=True, exist_ok=True)
    record = dict(status='running', stages=[])
    def save():
        temporary = output/'report.json.partial'
        temporary.write_text(json.dumps(record, indent=2)+'\n')
        temporary.replace(output/'report.json')
    save()
    for stage, command in commands:
        print('[GU paper] '+stage, flush=True)
        try:
            result = subprocess.run(command, check=False)
        except OSError as exc:
            record.update(status='failed', error=str(exc), failed_stage=stage); save()
            raise
        record['stages'].append(dict(stage=stage, returncode=result.returncode))
        if result.returncode:
            record.update(status='failed', failed_stage=stage); save()
            return result.returncode
        save()
    record['status'] = 'complete'; save()
    return 0


if __name__ == "__main__":
    import sys
    if sys.argv[1:2] == ["paper"]:
        del sys.argv[1]
        raise SystemExit(phyml_paper_main())
    else:
        try:
            main()
        except (OSError, ValueError, KeyError) as e:
            sys.exit(f"GU report: {e}")
