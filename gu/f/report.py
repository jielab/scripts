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
    h = f"<p>LOD ≥ {plan['lod']} and length ≥ {plan['min_length']:,} bp. A participant may contribute multiple segments and a segment can match several references.</p>"
    h += table(
        out,
        [
            ("chr", "Chromosome"),
            ("ref", "Reference"),
            ("n", "Samples"),
            ("shared", "Shared callable sites"),
            ("masked", "Masked sites"),
            ("native", "Raw segments"),
            ("passed", "Passing segments"),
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
    h = f"<p>Fitted {counts['ok']} trees and skipped {counts['skipped']} records. Modern tip counts exclude archaic references. The TSV includes all records.</p>"
    h += table(
        rows,
        [
            ("snp", "COJO lead"),
            ("method", "Method"),
            ("status", "Status"),
            ("reason", "Reason"),
            ("retained_copies", "Eligible copies"),
            ("unique_types", "Unique types"),
            ("tree_modern_types", "Modern tips"),
            ("tree_fraction_total", "Tree coverage"),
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
                require(not a.dir_ibdmix or len(targets) == 1, "Use --dir-ibdmix with one --target")
                root = a.dir_ibdmix or Path(os.environ["GU_REF_ROOT"]) / t / "38/ibdmix"
                ready = json.loads((root / "READY.json").read_text())
                require((ready["target"], ready["grch"]) == (t, "38"), f"Unexpected cohort or build: {root}")
                for rel, stamp in ready["files"].items():
                    st = (root / rel).stat()
                    require([st.st_size, st.st_mtime_ns] == stamp, f"Changed {root / rel}")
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
            label = "IBDmix" if mode == "ibdmix" else "Local COJO trees"
            sections.append(
                f'<section><h2>{t.upper()} · {label}</h2><a href="{quote(filename)}">Full TSV</a>{body}</section>'
            )
    html = (
        """<!doctype html><html lang="en"><meta charset="utf-8"><title>GU · GRCh38</title>
<style>body{margin:3em auto;max-width:1120px;padding:0 4%;font:16px/1.7 system-ui;color:#18344a}
h1{font-size:32px;border-bottom:3px solid #128777}h2{display:inline-block;margin-right:1em}
a{color:#007267}section{margin-top:2em}.scroll{overflow:auto;max-height:480px}
table{border-collapse:collapse;width:100%;text-align:right;font-size:14px}
th,td{padding:7px 11px;white-space:nowrap}th{background:#17445c;color:white;position:sticky;top:0}
tr:nth-child(even){background:#eaf3f5}td:first-child{text-align:left}</style>
<h1>GU · GRCh38 results</h1><p>Segment counts and tree similarity alone cannot establish archaic introgression.</p>"""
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


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError) as e:
        sys.exit(f"GU report: {e}")
