"""Read existing phased YGB PFILEs, encode parental doses and run REGENIE."""

import csv
import gzip
import os
import shutil
import statistics
import subprocess as sp
from contextlib import ExitStack
from itertools import zip_longest

import cyvcf2
import numpy as np
import pgenlib
from cohort import COV
from origin import view
from poe import REF, REG, dump, plink, require, run, tool, write

MODES = ("pat", "mat", "diff", "add")


def ranknorm(x):
    valid = np.isfinite(x)
    u, r, n = np.unique(x[valid], return_counts=True, return_inverse=True)
    phi = statistics.NormalDist().inv_cdf
    z = np.fromiter((phi(p) for p in (n.cumsum() - n * 0.5) / n.sum()), float)
    x[valid] = z[r.ravel()]
    return x


def formatter(x):
    return "NA" if not np.isfinite(x) else str(x)


def null(o):
    d = o.w / "model"
    eligible = set((o.dir_hap / "poe/eligible").read_text().split())
    rows = []
    with (o.dir_king / "meta.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["eid"] in eligible:
                rows.append(row)
    ids = [row["eid"] for row in rows]
    require(
        len(ids) == len(eligible) and len(ids) > len(COV) + 2,
        "Too few informative targets for 22 covariates",
    )
    write(
        d / "covar",
        ["FID IID " + " ".join(COV)] + [" ".join([row["eid"]] * 2 + [row[k] for k in COV]) for row in rows],
    )
    y = {}
    counts = {}
    for k in o.traits:
        x = np.array([float(row[k]) if row[k] != "NA" else np.nan for row in rows])
        counts[k] = int(np.isfinite(x).sum())
        if counts[k] <= len(COV) + 2 or np.nanstd(x) == 0:
            continue
        if k == "t2d":
            if min(sum(x == 0), sum(x == 1)) < 10:
                continue
            y[k] = x
        else:
            y[k] = ranknorm(x)
    dump(d / "counts.json", counts)
    require(y, "No variable traits with sufficient data")
    write(d / "traits", y)
    # Remove markers that became rare or fixed after PofO and ancestry selection.
    write(d / "fit.keep", (x + " " + x for x in ids))
    plink(
        o,
        d / "fit",
        "--bfile",
        o.dir_king / "chip",
        "--keep",
        d / "fit.keep",
        "--maf",
        "0.01",
        "--geno",
        "0.02",
        "--make-bed",
    )
    for kind in ("qt", "bt"):
        keys = [k for k in y if (k == "t2d") == (kind == "bt")]
        if not keys:
            continue
        ph = d / (kind + ".txt")
        with ph.open("w") as f:
            print("FID IID", " ".join(keys), file=f)
            for i, x in enumerate(ids):
                print(x, x, *[formatter(y[k][i]) for k in keys], file=f)
        run(
            tool("REGENIE"),
            "--step",
            "1",
            "--bed",
            d / "fit",
            "--phenoFile",
            ph,
            "--covarFile",
            d / "covar",
            "--" + kind,
            "--threads",
            o.threads,
            "--bsize",
            "1000",
            "--lowmem",
            "--lowmem-prefix",
            d / (kind + ".l0"),
            "--out",
            d / kind,
            cwd=d,
        )
        require((d / (kind + "_pred.list")).is_file(), "Missing REGENIE predictions")


def write_hap(o, c, rows, dst):
    d = o.w / "phase" / c
    ids = [r["eid"] for r in rows]
    ped = np.array([r["method"] == "ped" for r in rows])
    # Direct phase takes precedence. Open both sources on exactly the same IIDs.
    v, ix = view(d / "direct.bcf", ids)
    u, jx = view(d / "inter.bcf", ids)
    a = np.array([ix[x] for x in ids])
    b = np.array([jx[x] for x in ids])
    n = int(sp.check_output(["bcftools", "index", "-n", d / "direct.bcf"], text=True))
    require(n > 0, "Empty phased chromosome")
    write(dst.with_suffix(".psam"), ["#IID"] + ids)
    with (
        dst.with_suffix(".pvar").open("w") as pv,
        pgenlib.PgenWriter(
            os.fsencode(dst.with_suffix(".pgen")),
            len(ids),
            variant_ct=n,
            nonref_flags=False,
            hardcall_phase_present=True,
        ) as w,
    ):
        print("##assembly=GRCh38\n#CHROM\tPOS\tID\tREF\tALT", file=pv)
        for r, s in zip_longest(v, u):
            require(r and s and (r.POS, r.REF, r.ALT) == (s.POS, s.REF, s.ALT), "Phased alleles differ")
            gt = s.genotype.array()[b]
            gt[ped] = r.genotype.array()[a[ped]]
            require(
                gt.shape == (len(ids), 3)
                and not np.any((gt[:, :2] < 0) | (gt[:, :2] > 1))
                and np.all((gt[:, 2] == 1) | (gt[:, 0] == gt[:, 1])),
                "Missing or unphased genotype",
            )
            w.append_alleles(np.ascontiguousarray(gt[:, :2].ravel(), np.int32), all_phased=True)
            print(c, r.POS, f"{c}:{r.POS}:{r.REF}:{r.ALT[0]}", r.REF, r.ALT[0], sep="\t", file=pv)
    v.close()
    u.close()


def selected(o, c, prefix, d):
    # Read PVAR before PLINK export, since PLINK can refresh AF and drop INFO.
    rows = [r for r in REF if r["chr"] == c]
    table = {(int(r["pos38"]), r["A0"], r["A1"]): r["rsid"] for r in rows}
    windows = [(int(r["start38"]), int(r["end38"])) for r in REG if r["chr"] == c]
    why = {rs: "absent_or_allele_mismatch" for rs in table.values()}
    n = 0
    seen = set()
    with (
        prefix.with_suffix(".pvar").open() as f,
        (d / "variants").open("w") as out,
        (d / "selected.tsv").open("w") as info,
    ):
        for line in f:
            if line.startswith("##"):
                continue
            if line.startswith("#"):
                header = line.split()
                continue
            fields = line.rstrip().split("\t")
            chrom, bp, vid, ref, alt = fields[:5]
            bp = int(bp)
            require(chrom.removeprefix("chr") == c, "Wrong chromosome in PVAR")
            if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
                continue
            hit = table.get((bp, ref, alt))
            if o.scan == "table1" and not hit:
                continue
            if o.scan == "imprinted" and not any(a <= bp <= b for a, b in windows):
                continue
            if hit:
                require(hit not in seen, "Ambiguous target " + hit)
                seen.add(hit)
            score = "NA"
            if not o.typed_only:
                require("INFO" in header, "Pooled INFO missing, use current gen/impute.sh")
                attrs = dict(s.split("=", 1) for s in fields[header.index("INFO")].split(";") if "=" in s)
                require("INFO" in attrs and "AF" in attrs, "Missing INFO/AF in YGB imputation")
                score = attrs["INFO"]
                af = attrs["AF"]
                if (
                    score == "."
                    or not 0.8 < float(score) <= 1.00001
                    or af == "."
                    or not 0.01 < float(af) < 0.99
                ):
                    if hit:
                        why[hit] = "INFO_or_MAF"
                    continue
            print(vid, file=out)
            print(vid, bp, ref, alt, hit or vid, score, sep="\t", file=info)
            n += 1
            if hit:
                why[hit] = "included"
    dump(d / "selection.json", why)
    return n


def encode(h, prob):
    # h[:,0] = first haplotype, not necessarily paternal. Prob = Pr(h0 maternal).
    a, b = h.T
    good = np.isfinite(a) & np.isfinite(b) & (a >= 0) & (b >= 0) & (a <= 1) & (b <= 1)
    mat = a * prob + b * (1 - prob)
    pat = b * prob + a * (1 - prob)
    total = a + b
    het = good & (((a > 0.99) & (b < 0.01)) | ((b > 0.99) & (a < 0.01)))
    diff = np.full(len(prob), -9.0, float)
    np.divide(pat, total, out=diff, where=het)
    return dict(
        pat=np.where(good, pat, -9.0),
        mat=np.where(good, mat, -9.0),
        diff=diff,
        add=np.where(good, total, -9.0),
    )


def encode_bcf(o, c, d, rows, n):
    v = cyvcf2.VCF(str(d / "extract.bcf"), threads=min(o.threads, 6))
    prob = {r["eid"]: float(r["p_h0_mat"]) for r in rows}
    ids = v.samples
    require(set(ids) == set(prob) and len(ids) == len(prob), "PofO sample set mismatch")
    p = np.array([prob[x] for x in ids])
    require(np.all((p >= 0) & (p <= 1) & (np.maximum(p, 1 - p) >= 0.99)), "Uncalibrated parent call")
    with (
        ExitStack() as stack,
        (d / "pvar").open("w") as pv,
        (d / "selected.tsv").open() as f,
        gzip.open(d / "qc.tsv.gz", "wt") as qc,
        (d / "include").open("w") as incl,
    ):
        writers = {
            t: stack.enter_context(
                pgenlib.PgenWriter(
                    os.fsencode(d / (t + ".pgen")),
                    len(ids),
                    variant_ct=n,
                    nonref_flags=False,
                    dosage_present=True,
                )
            )
            for t in MODES
        }
        print("#CHROM\tPOS\tID\tREF\tALT", file=pv)
        print("id\tchr\tpos\tref\talt\tinfo\tmaf\tn_diploid\tn_het\tn_pat_alt\tn_mat_alt", file=qc)
        kept = 0
        for r, line in zip_longest(v, f):
            require(r is not None and line, "PLINK export row count differs")
            vid, bp, ref, alt, name, score = line.split()
            require(
                (r.ID, str(r.POS), r.REF, r.ALT) == (vid, bp, ref, [alt]), "Export order or REF/ALT changed"
            )
            if o.typed_only:
                gt = r.genotype.array()
                require(np.all((gt[:, 2] == 1) | (gt[:, 0] == gt[:, 1])), "Unphased chip het")
                h = gt[:, :2].astype(float)
            else:
                require("HDS" in r.FORMAT, "Ordered HDS absent")
                h = r.format("HDS").astype(float)
                require(h.shape == (len(ids), 2), "Need two phased probabilities")
            ds = encode(h, p)
            z = ds["add"]
            ok = z >= 0
            af = z[ok].mean() / 2 if ok.any() else 0.0
            dh = ds["diff"]
            npater = int(np.sum(dh > 0.5))
            nmat = int(np.sum((dh >= 0) & (dh < 0.5)))
            print(
                name,
                c,
                bp,
                ref,
                alt,
                score,
                min(af, 1 - af),
                ok.sum(),
                npater + nmat,
                npater,
                nmat,
                sep="\t",
                file=qc,
            )
            if 0.01 < af < 0.99:
                kept += 1
                print(name, file=incl)
            print(c, bp, name, ref, alt, sep="\t", file=pv)
            for mode, w in writers.items():
                w.append_dosages(np.ascontiguousarray(ds[mode], dtype=np.float64))
    v.close()
    with (o.dir_king / "chip.fam").open() as f:
        sex = {v[1]: v[4] for v in map(str.split, f)}
    for t in MODES:
        write(d / (t + ".psam"), ["#FID\tIID\tSEX"] + [x + "\t" + x + "\t" + sex[x] for x in ids])
        shutil.copyfile(d / "pvar", d / (t + ".pvar"))
    (d / "extract.bcf").unlink()
    return kept


def dosage(o, c):
    d = o.w / "tests" / c
    d.mkdir(exist_ok=True)
    from handoff import verify_input

    prefix, rows = verify_input(o, c)
    n = selected(o, c, prefix, d)
    kept = 0
    if n:
        plink(
            o,
            d / "extract",
            "--pfile",
            prefix,
            "--extract",
            d / "variants",
            "--export",
            "bcf",
            "bgz=1",
            "id-paste=iid",
            *([] if o.typed_only else ["vcf-dosage=HDS-force"]),
        )
        kept = encode_bcf(o, c, d, rows, n)
    dump(d / "dosage.json", dict(selected=n, kept=kept, samples=len(rows)))


def test(o, c):
    import json

    d = o.w / "tests" / c
    model = o.w / "model"
    if not json.loads((d / "dosage.json").read_text())["kept"]:
        return
    traits = (model / "traits").read_text().split()
    if o.scan == "table1":
        traits = [t for t in traits if any(r["chr"] == c and r["trait"] == t for r in REF)]
    for kind in ("qt", "bt"):
        keys = [t for t in traits if (t == "t2d") == (kind == "bt")]
        if not keys:
            continue

        def reg(mode, keys, pfx, extra=(), cov="covar"):
            cv = model / cov if cov == "covar" else d / cov
            run(
                tool("REGENIE"),
                "--step",
                "2",
                "--pgen",
                d / mode,
                "--phenoFile",
                model / (kind + ".txt"),
                "--phenoColList",
                ",".join(keys),
                "--covarFile",
                cv,
                "--" + kind,
                "--pred",
                model / (kind + "_pred.list"),
                "--threads",
                o.threads,
                "--bsize",
                "400",
                "--minMAC",
                "5",
                "--gz",
                *(["--firth", "--approx"] if kind == "bt" else []),
                *extra,
                "--out",
                d / pfx,
                cwd=d,
            )
            for k in keys:
                require(
                    (d / (pfx + "_" + k + ".regenie.gz")).exists(),
                    "Missing association output " + pfx + " " + k,
                )

        for mode in MODES:
            reg(mode, keys, mode + "." + kind, ["--extract", d / "include"])
        if c in ("7", "11"):
            targets = {r["rsid"] for r in REF if r["chr"] == c}
            have = set()
            with (d / "include").open() as f:
                for line in f:
                    if line.strip() in targets:
                        have.add(line.strip())
            for r in REF:
                t = r["trait"]
                snp = r["rsid"]
                conds = r["condition"].split(",")
                if r["chr"] != c or t not in keys or snp not in have or not set(conds) <= have:
                    continue
                # Include signed parent contrast at lead sites, centered missing/homozygotes as zero.
                adjust(d, model, t, conds)
                write(d / "focal", [snp])
                reg("diff", [t], "cond." + snp, ["--extract", d / "focal"], cov="conditional." + t)

    if o.scan != "table1":
        compact(o, d, traits)


def adjust(d, model, t, conds):
    with (d / "diff.psam").open() as f:
        next(f)
        ids = {l.split()[1]: j for j, l in enumerate(f)}
    with (d / "diff.pvar").open() as f:
        next(f)
        markers = {s: i for i, line in enumerate(f) if (s := line.split()[2]) in conds}
    z = np.empty((len(conds), len(ids)), float)
    with pgenlib.PgenReader(os.fsencode(d / "diff.pgen")) as pg:
        for j, s in enumerate(conds):
            pg.read_dosages(markers[s], z[j])
    z = np.where(z < 0, 0.0, 2 * z - 1)
    with (model / "covar").open() as f, (d / ("conditional." + t)).open("w") as out:
        print(next(f).strip(), *conds, file=out)
        for line in f:
            x = line.split()[1]
            if x in ids:
                print(line.strip(), *z[:, ids[x]], file=out)


def compact(o, d, traits):
    # Extract per-chromosome discovery candidates before returning to the login node.
    import json

    from results import inside, results

    threshold = 5e-8 / 48 if len(o.traits) == 59 else 5e-8 / len(o.traits)
    with (d / "candidates.jsonl").open("w") as out:
        for t in traits:
            family = "bt" if t == "t2d" else "qt"
            data = {}

            def path(m):
                return d / (m + "." + family + "_" + t + ".regenie.gz")

            def clump(panel, pairs):
                if not pairs:
                    return set()
                marker = d / "prune.txt"
                write(marker, ["ID P"] + [s + " " + str(max(v["p"], 1e-300)) for s, v in pairs.items()])
                plink(
                    o,
                    d / "ld",
                    "--pfile",
                    d / "add",
                    "--clump",
                    marker,
                    "--clump-kb",
                    "500",
                    "--clump-r2",
                    ".01",
                    "--clump-unphased",
                    "--clump-p1",
                    "0.001",
                    "--clump-p2",
                    "0.001",
                )
                with (d / "ld.clumps").open() as f:
                    i = next(f).split().index("ID")
                    return {r.split()[i] for r in f if r.strip()}

            keep = {}
            for panel in ("diff", "add"):
                for r in results(path(panel)):
                    if r["p"] is None:
                        continue
                    if (
                        panel == "diff"
                        and (
                            (inside(r) and r["p"] < 0.05 / 16574) or (o.scan == "genome" and r["p"] < 5e-8)
                        )
                    ) or (panel == "add" and o.scan == "genome" and r["p"] < threshold):
                        data.setdefault(r["id"], {})[panel] = r
                keep[panel] = clump(panel, {s: u[panel] for s, u in data.items() if panel in u})
            targets = keep["diff"] | keep["add"]
            if not targets:
                continue
            for m in MODES:
                for r in results(path(m)):
                    if r["id"] in targets:
                        data[r["id"]][m] = r
            for s in sorted(targets):
                print(
                    json.dumps(
                        dict(
                            trait=t,
                            id=s,
                            add_lead=s in keep["add"],
                            diff_lead=s in keep["diff"],
                            stats=data[s],
                        )
                    ),
                    file=out,
                )
