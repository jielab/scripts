"""Cell annotation by LDSC-SEG, optionally cross-referenced to published variance components."""

import itertools, json
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import fisher_exact
from c1_correlate import execute, program
from gwas import bh


def ldscores(o, sums, out):
    if not (o.cts and o.cts.is_file() and o.baseline_ld and o.frq):
        return "requires --cts --baseline-ld --frq"
    if not sums:
        return "no_usable_signed_sumstats"
    names = pd.read_csv(o.cts, sep=r"\s+", header=None, comment="#", dtype=str)
    if names.shape[1] != 2 or names[0].duplicated().any():
        raise ValueError("Expect unique cell labels and LD score prefixes")
    data = []
    for y in o.Y:
        prefix = out / y
        status = "missing_input"
        if y in sums:
            command = program(o) + [
                str(o.ldsc_dir / "ldsc.py"),
                "--h2-cts",
                str(sums[y]),
                "--ref-ld-chr",
                o.baseline_ld,
                "--ref-ld-chr-cts",
                str(o.cts),
                "--w-ld-chr",
                o.weights,
                "--frqfile-chr",
                o.frq,
                "--overlap-annot",
                "--out",
                str(prefix),
            ]
            ok = execute(command, Path(str(prefix) + ".console.txt"))
            status = "failed"
            path = Path(str(prefix) + ".cell_type_results.txt")
            if ok and path.is_file():
                raw = pd.read_csv(path, sep=r"\s+")
                raw = raw.rename(
                    columns={"Cell_type": "Name", "Cell_Type": "Name", "cell_type": "Name"}
                )
                raw = raw.rename(
                    columns={
                        "Name": "cell",
                        "Coefficient": "coef",
                        "Coefficient_std_error": "se",
                        "Coefficient_P_value": "p",
                    }
                )
                if not {"cell", "coef", "p"} <= set(raw) or raw.cell.duplicated().any():
                    raise ValueError("Unexpected LDSC-SEG output")
                status = "ok"
        t = pd.DataFrame({"cell": names[0], "trait": y})
        if status == "ok":
            t = t.merge(raw, on="cell", how="left")
            t["status"] = np.where(t.p.between(0, 1) & np.isfinite(t.coef), "ok", "invalid")
            t.loc[t.status != "ok", "p"] = np.nan
        else:
            t["p"] = np.nan
            t["coef"] = np.nan
            t["status"] = status
        data.append(t)
    d = pd.concat(data, ignore_index=True)
    d["q"] = bh(d.p)
    d.to_csv(out / "seg.csv", index=False)
    pairs = []
    for a, b in itertools.combinations(o.Y, 2):
        t = d[d.trait == a].merge(d[d.trait == b], on="cell", suffixes=("1", "2"))
        t["joint_p"] = np.maximum(t.p1, t.p2)
        t.loc[t.joint_p.notna() & ((t.coef1 <= 0) | (t.coef2 <= 0)), "joint_p"] = 1.0
        pairs.append(t)
    r = pd.concat(pairs, ignore_index=True)
    r["joint_q"] = bh(r.joint_p)
    r.to_csv(out / "joint_cells.csv", index=False)
    return dict(valid=int(d.p.notna().sum()), planned=len(d))


def cigma(o, table, build, out):
    if not (o.cigma_cells and o.cigma_cells.is_file() and o.genes and o.genes.is_file()):
        return "requires --cigma-cells and --genes"
    if o.genes.name == "NCBI." + build + ".gene.loc":
        loc = pd.read_csv(o.genes, sep=r"\s+", dtype=str, header=None, comment="#")
        if loc.shape[1] < 6:
            return "gene.loc missing symbols. Supply --genes"
        genes = loc[[5, 1, 2, 3]].copy()
        genes.columns = ["gene", "chr", "start", "end"]
        genes["build"] = build
        genes = genes[genes.gene.notna() & ~genes.gene.isin([".", "-"])]
    else:
        genes = pd.read_csv(o.genes, sep=r"\s+", dtype=str)
    genes.columns = genes.columns.str.lower()
    if not {"gene", "chr", "start", "end", "build"} <= set(genes) or set(genes["build"]) != {build}:
        raise ValueError("Need gene chr start end build in same assembly")
    genes["chr"] = pd.to_numeric(genes.chr.str.replace("^chr", "", regex=True), errors="coerce")
    genes[["start", "end"]] = genes[["start", "end"]].astype(int)
    genes = genes[genes.chr.between(1, 22) & (genes.start <= genes.end)]
    c = pd.read_csv(o.cigma_cells)
    keys = ["gene", "cell_type", "FDR_cell_manifest", "specific_variance"]
    if not set(keys) <= set(c):
        raise ValueError("CIGMA requires " + str(keys))
    if "cohort" not in c:
        c["cohort"] = c["tissue"] if "tissue" in c else "reference"
    c = c.dropna(subset=["gene", "cell_type", "cohort"])
    c["q_cell"] = pd.to_numeric(c.FDR_cell_manifest, errors="coerce")
    c["specific_variance"] = pd.to_numeric(c.specific_variance, errors="coerce")
    if c.duplicated(["gene", "cohort", "cell_type"]).any():
        raise ValueError("Ambiguous reference rows")
    maps = []
    for z in table[table.status == "estimated"].itertuples():
        sub = genes[genes.chr == z.chrom].copy()
        sub["distance"] = np.maximum(
            0, np.maximum(sub.start - z.shared_top_pos, z.shared_top_pos - sub.end)
        )
        near = sub[sub.distance <= 50000].sort_values(["distance", "gene"]).drop_duplicates("gene")
        if near.empty:
            continue
        for g in near[near.distance == near.distance.iloc[0]].itertuples():
            maps.append(
                dict(
                    trait1=z.trait1,
                    trait2=z.trait2,
                    chrom=z.chrom,
                    start=z.start,
                    index_position=z.shared_top_pos,
                    PP4=z.PP4,
                    priority=z.priority,
                    gene=g.gene,
                    distance=g.distance,
                    tied_nearest=int((near.distance == g.distance).sum()),
                )
            )
    if not maps:
        return "no_nearby_genes"
    x = pd.DataFrame(maps)
    x.to_csv(out / "nearest_genes.csv", index=False)
    linked = x.merge(c[["gene", "cohort", "cell_type", "specific_variance", "q_cell"]], on="gene")
    linked.to_csv(out / "cigma_annotation.csv", index=False)
    rows = []
    # Unique untied genes only. Null is all other mapped, estimable loci in this pair.
    v = linked[
        (linked.tied_nearest == 1) & linked.q_cell.between(0, 1) & linked.specific_variance.notna()
    ]
    for key, s in v.groupby(["trait1", "trait2", "cohort", "cell_type"]):
        s = s.sort_values("priority", ascending=False).drop_duplicates("gene")
        a = s.priority.astype(bool)
        b = (s.q_cell < 0.05) & (s.specific_variance > 0)
        n1, n0 = a.sum(), (~a).sum()
        count = [
            [int((a & b).sum()), int((a & ~b).sum())],
            [int((~a & b).sum()), int((~a & ~b).sum())],
        ]
        odds, p = (
            fisher_exact(count, alternative="greater") if min(n1, n0) >= 5 else (np.nan, np.nan)
        )
        rows.append(
            dict(
                zip(["trait1", "trait2", "cohort", "cell_type"], key),
                priority_genes=n1,
                other_genes=n0,
                priority_hits=count[0][0],
                other_hits=count[1][0],
                OR=odds,
                p=p,
            )
        )
    if rows:
        t = pd.DataFrame(rows)
        t["q"] = bh(t.p)
        t.to_csv(out / "cigma_enrichment.csv", index=False)
    return dict(
        links=len(linked),
        tested_groups=len(rows),
        annotation="external cell variance. Proximity is not a causal gene assignment",
    )


def run(o, sums, loci, build, out):
    out.mkdir()
    results = dict(SEG=ldscores(o, sums, out), CIGMA=cigma(o, loci, build, out))
    (out / "status.json").write_text(json.dumps(results, indent=2))
    return results
