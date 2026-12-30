"""Aggregate-only QC, aligned replication table, discovery leads and figures."""

import argparse
import csv
import gzip
import json
import os
import shutil
import sys
from pathlib import Path

from poe import REF, dump, require, table
from results import hit, inside, results


def save(path, rows, fields=()):
    with path.open("w", newline="") as f:
        out = csv.DictWriter(
            f, fieldnames=list(dict.fromkeys([*fields, *(k for r in rows for k in r)])), lineterminator="\n"
        )
        out.writeheader()
        for r in rows:
            out.writerow(r)


def describe(stats):
    result = {}
    for name in ["pat", "mat", "diff", "add", "cond"]:
        r = stats.get(name, {})
        for key in ["n", "b", "se", "p", "logp"]:
            result[key + "_" + name] = r.get(key)
    result["pattern_estimate"] = hit(stats.get("pat"), stats.get("mat"))
    return result


def lookup(w, conf):
    rows = []
    allstats = {}
    qc = {}
    why = {}
    targets = {r["rsid"] for r in REF}
    for c in conf["chrs"]:
        d = w / "tests" / c
        why.update(json.loads((d / "selection.json").read_text()))
        if not json.loads((d / "dosage.json").read_text())["kept"]:
            continue
        with gzip.open(d / "qc.tsv.gz", "rt") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                if row["id"] in targets:
                    qc[row["id"]] = row
        for t in {r["trait"] for r in REF if r["chr"] == c} & set(conf["traits"]):
            for mode in ("pat", "mat", "diff", "add", "cond"):
                kind = "bt" if t == "t2d" else "qt"
                prefix = mode + "." + kind if mode != "cond" else "cond.*"
                for path in d.glob(prefix + "_" + t + ".regenie.gz"):
                    for est in results(path, targets):
                        k = (est["id"], t)
                        stats = allstats.setdefault(k, {})
                        require(mode not in stats, "Duplicate estimate " + str(k))
                        stats[mode] = est
    for r in REF:
        s, t = r["rsid"], r["trait"]
        stats = allstats.get((s, t), {})
        for v in stats.values():
            require(
                (v["A0"], v["A1"], v["chr"], v["bp"]) == (r["A0"], r["A1"], r["chr"], int(r["pos38"])),
                "Allele mismatch " + s,
            )
        d = dict(
            chr=r["chr"],
            pos38=r["pos38"],
            rsid=s,
            trait=t,
            A0=r["A0"],
            A1=r["A1"],
            condition=r["condition"],
        )
        d.update(
            {"ref_" + k: r[k] for k in ["b_pat", "se_pat", "b_mat", "se_mat", "pd", "scan", "pattern"]}
        )
        d.update(
            {
                k: v
                for k, v in qc.get(s, {}).items()
                if k in ["info", "maf", "n_diploid", "n_het", "n_pat_alt", "n_mat_alt"]
            }
        )
        d.update(describe(stats))
        chosen = "diff" if r["condition"] == "." else "cond"
        status = "tested"
        if t not in conf["traits"] or (conf["scan"] == "imprinted" and "I" not in r["scan"]):
            status = "not_requested"
        elif why.get(s) != "included":
            status = why.get(s, "unavailable")
        elif not all(k in stats for k in ["pat", "mat", "diff"]):
            status = "trait_unavailable_or_test_filtered"
        elif chosen not in stats:
            status = "condition_unavailable"
        d.update(status=status)
        if status == "tested":
            z = stats[chosen]
            direction = float(r["b_pat"]) - float(r["b_mat"])
            d.update(
                pd_used=z["p"],
                direction_match=int(z["b"] * direction > 0),
                passes_30=int(z["p"] < 0.05 / len(REF)),
                direction_and_30=int(z["b"] * direction > 0 and z["p"] < 0.05 / len(REF)),
                same_pattern=int(r["pattern"] == d["pattern_estimate"]),
            )
        rows.append(d)
    return rows


def discovery(w, conf):
    records = []
    for c in conf["chrs"]:
        path = w / "tests" / c / "candidates.jsonl"
        if path.exists():
            with path.open() as f:
                records.extend(json.loads(l) for l in f)
    n = sum(r["add_lead"] for r in records)
    eff = 48 if len(conf["traits"]) == 59 else len(conf["traits"])
    rows = []
    for rec in records:
        stats = rec["stats"]
        r = next(iter(stats.values()))
        pd = stats.get("diff", {}).get("p", 1)
        d = {k: r[k] for k in ("chr", "bp", "id", "A0", "A1")}
        d["trait"] = rec["trait"]
        d.update(describe(stats))
        d.update(
            add_lead=rec["add_lead"],
            diff_lead=rec["diff_lead"],
            in_imprinted=inside(r),
            significant_additive_focus=bool(n and rec["add_lead"] and pd < 0.05 / n),
            suggestive_imprinted=rec["diff_lead"] and inside(r) and pd < 0.05 / 16574,
            significant_imprinted=rec["diff_lead"] and inside(r) and pd < 0.05 / 16574 / eff,
            significant_genome=conf["scan"] == "genome" and rec["diff_lead"] and pd < 5e-8 / eff,
        )
        rows.append(d)
    return rows, dict(
        add_leads=n,
        add_threshold=0.05 / n if n else None,
        trait_factor=eff,
        genome_reference=5e-8 / eff,
        imprinted_reference=0.05 / 16574 / eff,
    )


def plots(out, rows, coverage, typed):
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.lines import Line2D

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "pdf.fonttype": 42,
            "font.size": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    title = "YGB   /   " + ("Chip only" if typed else "Phased imputation")
    fig, ax = plt.subplots(figsize=(9.6, 4.5))
    bottom = np.zeros(len(coverage))
    x = np.arange(len(coverage))
    for k, label, color in [
        ("pedigree", "Parent available", "#244259"),
        ("X", "X chromosome", "#3885a1"),
        ("sibling", "Sibling crossovers", "#50ab91"),
        ("mtDNA", "WGS mtDNA", "#e39c48"),
    ]:
        vals = np.array([int(r[k]) for r in coverage])
        ax.bar(x, vals, bottom=bottom, color=color, width=0.79, label=label)
        bottom += vals
    ax.set_xticks(x, [r["chr"] for r in coverage])
    ax.set_xlabel("Autosome")
    ax.set_ylabel("Eligible participants")
    ax.legend(loc="upper left", bbox_to_anchor=(0, 1.15), ncol=4, frameon=False)
    fig.suptitle(
        title + "   •   Evidence for parental orientation", fontweight="bold", x=0.08, ha="left", y=0.98
    )
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#dee5e9")
    fig.subplots_adjust(left=0.11, bottom=0.16, right=0.98, top=0.76)
    for ext in ["pdf", "png"]:
        fig.savefig(out / ("Figure1_Coverage." + ext), dpi=200)
    plt.close(fig)
    a = [r for r in rows if r["status"] != "not_requested"]
    if not a:
        return
    fig, axes = plt.subplots(
        1, 2, figsize=(12, 2.55 + 0.36 * len(a)), gridspec_kw={"width_ratios": [1, 1.25]}, sharey=True
    )
    labels = [
        r["rsid"] + "    " + r["trait"].replace("_", " ") + (" *" if r["condition"] != "." else "")
        for r in a
    ]
    for j, ax in enumerate(axes):
        ax.set_ylim(len(a) - 0.5, -0.5)
        ax.set_yticks(range(len(a)), labels)
        ax.axvline(0, color="#81919e", lw=0.85)
        ax.set_title(["Hofmeister et al. (2025)", "YGB"][j], loc="left", fontweight="bold")
        ax.set_xlabel("Effect per A1 allele (95% CI)")
        for i, r in enumerate(a):
            if i % 2 == 0:
                ax.axhspan(i - 0.5, i + 0.5, color="#f1f5f7", zorder=-2)
            if j and (r["b_pat"] is None or r["b_mat"] is None):
                ax.text(
                    0.03, i, "Unavailable", transform=ax.get_yaxis_transform(), va="center", color="#617380"
                )
                continue
            for mode, dy, col in [("pat", -0.13, "#00688b"), ("mat", 0.13, "#ce5436")]:
                k = "ref_" if not j else ""
                ax.errorbar(
                    float(r[k + "b_" + mode]),
                    i + dy,
                    xerr=1.96 * float(r[k + "se_" + mode]),
                    fmt="o",
                    ms=4,
                    lw=1.2,
                    color=col,
                )
            if j:
                ax.text(
                    1.04,
                    i,
                    format(r["pd_used"], ".2g") if "pd_used" in r else "NA",
                    transform=ax.get_yaxis_transform(),
                    va="center",
                )
        ax.grid(axis="x", lw=0.5, color="#d1dae2")
    axes[1].text(1.04, 1.018, "P differential", transform=axes[1].transAxes, fontweight="bold")
    limits = [max(abs(x) for x in ax.get_xlim()) for ax in axes]
    if max(limits) < 3 * min(limits):
        limits = [max(limits)] * 2
    for ax, lim in zip(axes, limits):
        ax.set_xlim(-lim, lim)
    h = fig.get_figheight()
    fig.subplots_adjust(left=0.24, right=0.87, top=1 - 1.03 / h, bottom=0.96 / h, wspace=0.1)
    fig.text(
        0.04, 1 - 0.3 / h, title + "   •   Parental effects at published loci", weight="bold", fontsize=13
    )
    fig.legend(
        handles=[
            Line2D([], [], color=c, marker="o", label=l)
            for c, l in [("#00688b", "Paternal"), ("#ce5436", "Maternal")]
        ],
        loc="upper right",
        ncol=2,
        frameon=False,
    )
    fig.text(
        0.04,
        0.22 / h,
        "* Conditional differential test. Parent-specific estimates are marginal. Quantitative traits use normal scores and T2D uses log odds.",
        fontsize=8,
    )
    for ext in ["pdf", "png"]:
        fig.savefig(out / ("Figure2_Table1." + ext), dpi=200)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(
        prog="./poe.paper.sh",
        description="Aggregate YGB POE results after all test jobs. Example: ./poe.paper.sh run",
    )
    p.add_argument("action", choices=["run"])
    p.add_argument("--dir-work", type=Path, default=Path(os.environ["DIR_ANALYSIS"]) / "poe/main")
    o = p.parse_args()
    w = o.dir_work.resolve()
    m = json.loads((w / "run.json").read_text())
    from release import verify

    phase = verify(Path(m["dir_hap"]), "phase")
    king = verify(Path(m["dir_king"]), "king")
    require(
        m["phase_id"] == phase["id"] and m["king_id"] == king["id"] == phase["king_id"],
        "Association input releases changed",
    )
    phase_root = Path(m["dir_hap"]) / "poe"
    king_root = Path(m["dir_king"])
    missing = [c for c in m["chrs"] if not (w / "done" / ("test." + c)).exists()]
    require(not missing, "Incomplete association jobs: " + ",".join(missing))
    out = w / "paper"
    out.mkdir(exist_ok=True)
    rows = lookup(w, m)
    tested = [r for r in rows if r["status"] == "tested"]
    save(out / "Table1.csv", rows)
    discovery_rows, thresholds = discovery(w, m)
    if m["scan"] != "table1":
        save(out / "Discovery.csv", discovery_rows, ["chr", "bp", "id", "A0", "A1", "trait"])
    for name in [
        "coverage.tsv",
        "batches.tsv",
        "sex.qc.tsv",
        "validation.tsv",
        "heldout.tsv",
        "pedigree_qc.tsv",
        "families.json",
        "orientation.json",
        "fields.json",
        "model/counts.json",
        "mt.qc.json",
    ]:
        root = king_root if name in ("fields.json", "families.json") else phase_root
        src = (w if name.startswith("model/") else root) / name
        if name == "batches.tsv" and (phase_root / "batches.all.tsv").exists():
            src = phase_root / "batches.all.tsv"
        if src.exists():
            shutil.copyfile(src, out / Path(name).name)
    summary = dict(
        mode=m["scan"],
        chip_only=m["typed_only"],
        mtDNA_WGS=bool(m["mt_vcf"]),
        kinship="supplied" if m["kinship"] else "KING4",
        requested=sum(r["status"] != "not_requested" for r in rows),
        tested=len(tested),
        direction_match=sum(r["direction_match"] for r in tested),
        direction_and_bonferroni=sum(r["direction_and_30"] for r in tested),
        threshold=0.05 / len(REF),
        cohort="YGB, same-cohort reanalysis",
        discovery=thresholds if m["scan"] != "table1" else None,
    )
    dump(out / "summary.json", summary)
    plots(out, rows, table(phase_root / "coverage.tsv"), m["typed_only"])
    print(json.dumps(summary, indent=2), "\n", out)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as exc:
        sys.exit("[poe.paper] " + str(exc))
