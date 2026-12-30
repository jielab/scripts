"""Pairwise common-disease GWAS workflow."""

from pathlib import Path
import json, os
import sys as _runner_sys
_runner_sys.path.append(str(Path(__file__).resolve().parents[2] / "0f"))
from trait_runner import WORK, DATA, parser, publish, setup
from itertools import combinations


def write_connect_status(out):
    out.mkdir()
    (out / "STATUS.txt").write_text("PLACEHOLDER. No network inference or mediation performed.\n")


def options():
    p = parser("5c", "Cross-disease genetics. One allocation for every pair and both directions.")
    ld = Path(os.getenv("DIR_LD", DATA / "LD")) / "ldsc"
    p.add_argument(
        "--dir-gwas-Y",
        "--gwas",
        dest="gwas",
        type=Path,
        default=Path(os.getenv("DIR_GWAS", DATA / "gwas")) / "brain/common",
        help="trait/gwas/trait.gz root",
    )
    p.add_argument(
        "--build",
        choices=["37", "38"],
        help="verified assembly if metadata absent, contradictions always fail",
    )
    p.add_argument(
        "--overlap",
        choices=["unknown", "possible", "none", "known"],
        default="unknown",
        help="cross-trait sample overlap",
    )
    p.add_argument(
        "--effect-scale",
        choices=["logOR", "linear", "unknown"],
        default="unknown",
        help="signed BETA scale, applies to all traits",
    )
    p.add_argument(
        "--instruments",
        choices=["auto", "clumps2", "clumps", "jma.cojo", "jma.cojo2"],
        default="auto",
        help="prefer strict clumping",
    )
    p.add_argument("--p-lead", type=float, default=5e-8, help="instrument and region threshold")
    p.add_argument("--window-kb", type=int, default=500, help="each side of nominated variants")
    p.add_argument("--max-window-kb", type=int, default=3000, help="maximum merged interval")
    p.add_argument(
        "--min-snps", type=int, default=100, help="minimum harmonized regional SNP count"
    )
    p.add_argument(
        "--coverage", type=float, default=0.7, help="minimum coverage relative to the denser trait"
    )
    p.add_argument(
        "--prior-sd",
        type=float,
        help="ABF effect prior SD, defaults to 0.2 log OR or 0.15 standardized quantitative",
    )
    p.add_argument("--chunk", type=int, default=300000, help="streamed source rows")
    p.add_argument(
        "--ldsc-dir",
        type=Path,
        default=Path(os.getenv("DIR_SOFTWARE", WORK / "software")) / "ldsc",
        help="checkout containing ldsc.py and munge_sumstats.py",
    )
    p.add_argument(
        "--ldsc-python", default=os.getenv("LDSC_PYTHON"), help="LDSC interpreter path or command"
    )
    p.add_argument(
        "--ref-ld",
        default=str(ld / "1000G/1000G_Phase3_ldscores/LDscore."),
        help="reference prefix",
    )
    p.add_argument(
        "--weights",
        default=str(ld / "1000G/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC."),
        help="weight prefix",
    )
    p.add_argument(
        "--hm3", type=Path, default=ld / "hm3/w_hm3.snplist", help="signed HM3 reference alleles"
    )
    p.add_argument("--remunge", action="store_true", help="bypass adjacent LDSC cache")
    p.add_argument("--no-ldsc", action="store_true", help="disable LDSC and SEG explicitly")
    p.add_argument("--cts", type=Path, help="two-column SEG cell type manifest")
    p.add_argument("--baseline-ld", help="baseline model LD score prefix")
    p.add_argument("--frq", help="reference allele frequency prefix")
    p.add_argument("--genes", type=Path, help="gene chr start end build table")
    p.add_argument("--cigma-cells", type=Path, default=None, help="published cell variance table")
    o = p.parse_args()
    if len(o.Y) < 2:
        p.error("At least two GWAS required")
    if o.prior_sd is None:
        o.prior_sd = 0.15 if o.effect_scale == "linear" else 0.2
    if not (
        0 < o.p_lead < 1
        and 0 < o.window_kb * 2 <= o.max_window_kb
        and o.min_snps >= 2
        and 0 < o.coverage <= 1
        and o.chunk > 0
        and 0 < o.prior_sd <= 10
    ):
        p.error("Invalid thresholds")
    return o


def run(o, out, tmp):
    import pandas as pd
    from gwas import resolve, stage, read_chr, harmonize
    import c1_correlate as c1, genetics as c2, genetics as c3, c5_cell as c5

    files, build = resolve(o)
    meta = {}
    leads = {}
    # Reuse independent reference files when they can be identified unambiguously.
    annot = Path(os.getenv("DIR_ANNOT", DATA / "annot"))
    if o.genes is None:
        for home in [annot / "genes", Path(os.getenv("DIR_FILES", WORK / "files"))]:
            g = home / ("NCBI." + build + ".gene.loc")
            if g.is_file():
                o.genes = g
                break
    if o.cigma_cells is None:
        known = annot / "5c/cigma/chen2026/cigma.cell_types.csv"
        hits = sorted(annot.glob("*/cigma/chen2026/cigma.cell_types.csv"))
        if known.exists():
            o.cigma_cells = known
        elif len(hits) == 1:
            o.cigma_cells = hits[0]
        elif len(hits) > 1:
            print("Multiple cell references, select --cigma-cells explicitly")
    from concurrent.futures import ProcessPoolExecutor

    workers = min(len(files), max(1, min(4, o.cores // 4)))
    if workers == 1:
        for y, f in files.items():
            print("Preparing", y, flush=True)
            leads[y], meta[y] = stage(o, f, y, build, tmp / y)
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            jobs = {y: pool.submit(stage, o, f, y, build, tmp / y) for y, f in files.items()}
            for y, j in jobs.items():
                leads[y], meta[y] = j.result()
                print("Prepared", y, flush=True)
    pd.DataFrame(list(meta.values())).to_csv(out / "input.csv", index=False)
    sums, rg = c1.run(o, files, tmp, out / "c1_correlate")
    ivs = []
    loci = []
    cs = []
    qc = []
    for chrom in range(1, 23):
        data = {}
        for y in o.Y:
            f = tmp / y / f"{chrom}.tsv"
            if f.exists():
                data[y] = read_chr(f, leads[y])
        if not data:
            continue
        print("Regional and directional tests for chromosome", chrom, flush=True)
        for a, b in combinations(o.Y, 2):
            if a not in data or b not in data:
                qc.append(dict(trait1=a, trait2=b, chrom=chrom, status="missing_chromosome"))
                continue
            u, v = data[a], data[b]
            shared, counts = harmonize(u, v)
            qc.append(dict(trait1=a, trait2=b, chrom=chrom, status="ok", **counts))
            ivs.extend(c2.instruments(o, shared, chrom, a, b, True))
            ivs.extend(c2.instruments(o, shared, chrom, b, a, False))
            rows, sets = c3.scan(o, a, b, chrom, u, v, shared)
            loci.extend(rows)
            cs.extend(sets)
            del shared
        for y in data:
            (tmp / y / f"{chrom}.tsv").unlink()
    pd.DataFrame(qc).to_csv(out / "harmonization.csv", index=False)
    mr = c2.summarize(o, ivs, meta, out / "c2_cause")
    table, counts = c3.summarize_coloc(o, loci, cs, out / "c3_coloc")
    write_connect_status(out / "c4_connect")
    status = c5.run(o, sums, table, build, out / "c5_cell")
    result = rg.rename(
        columns={"status": "rg_status", "q": "rg_q", "p": "rg_p", "se": "rg_se"}
    ).merge(counts.rename(columns={"status": "coloc_status"}), on=["trait1", "trait2"])
    for prefix, cols in [("forward", ["trait1", "trait2"]), ("reverse", ["trait2", "trait1"])]:
        sub = mr.rename(columns={"exposure": cols[0], "outcome": cols[1]})
        sub = sub.rename(columns={k: prefix + "_" + k for k in sub if k not in cols})
        result = result.merge(sub, on=cols, validate="1:1")
    result.to_csv(out / "evidence.csv", index=False)
    note = dict(
        pairs=len(result),
        directions=len(mr),
        rg_estimated=int(rg.p.notna().sum()),
        mr_estimated=int(mr.p.notna().sum()),
        coloc_estimated=int(counts.estimated.sum()),
        connect="placeholder",
        cell=status,
        interpretation="Evidence inventory only. Shared tagging, nested phenotypes, sample overlap and pleiotropy can create concordant signals.",
    )
    print(json.dumps(note, indent=2), flush=True)
    (out / "status.json").write_text(json.dumps(note, indent=2))


def paper(o, out):
    import shutil

    src = o.analysis_root / "main"
    previous = json.loads((src / "run.json").read_text())
    files = [
        "run.json",
        "status.json",
        "evidence.csv",
        "input.csv",
        "harmonization.csv",
        "c1_correlate/rg.csv",
        "c1_correlate/inputs.csv",
        "c2_cause/mr.csv",
        "c2_cause/leave_one_out.csv",
        "c3_coloc/loci.csv",
        "c3_coloc/credible_sets.csv",
        "c3_coloc/pairs.csv",
        "c5_cell/joint_cells.csv",
        "c5_cell/cigma_annotation.csv",
        "c5_cell/cigma_enrichment.csv",
        "c5_cell/status.json",
    ]
    if previous["project"] != "5c":
        raise ValueError("Unexpected input")
    for f in files:
        if (src / f).is_file():
            shutil.copyfile(src / f, out / ("source_" + f.replace("/", "_")))


if __name__ == "__main__":
    o = options()
    for unit in setup(o, "5c", ["comorbidity"]):
        if o.command == "paper":
            with publish(o, "5c", "paper", "paper") as (out, tmp):
                paper(o, out)
        else:
            with publish(o, "5c", "main", unit) as (out, tmp):
                run(o, out, tmp)
