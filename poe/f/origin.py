"""Phased chip -> THORIN -> SHAPEIT5. Never orient unanchored chromosomes by a global label."""

import gzip
import math
import os
import shutil
from itertools import groupby, islice, zip_longest
from pathlib import Path

import cyvcf2
import numpy as np
from poe import plink, require, run, tool, write


def index(p):
    run("bcftools", "index", "-f", p)


def subset(inp, out, samples):
    run("bcftools", "view", "-S", samples, "-Ob", "-o", out, inp)
    index(out)


def tags(inp, out):
    run("bcftools", "+fill-tags", inp, "-Ob", "-o", out, "--", "-t", "AC,AN")
    index(out)


def remove(p):
    for q in [p, Path(str(p) + ".csi")]:
        q.unlink(missing_ok=True)


def thorin(o, c, d, src, groups, name, scaf=False):
    # Limit posterior arrays per invocation. No human-readable whole-genome posterior dump.
    parts = []
    with groups.open() as f, (d / (name + ".ibd")).open("w") as out:
        while rows := list(islice(f, o.group_batch)):
            g = d / "batch.groups"
            g.write_text("".join(rows))
            ib = d / "batch.ibd"
            b = d / ("batch" + str(len(parts)) + ".bcf")
            # Avoid loading 500k samples repeatedly for small group batches.
            wanted = {w for r in rows for k in r.split() for w in k.split("=")[-1].split(";")}
            write(d / "ids", sorted(wanted))
            subset(src, d / "set.bcf", d / "ids")
            run(
                tool("THORIN"),
                "-I",
                d / "set.bcf",
                "-H",
                d / "hole.bcf",
                "-M",
                Path(os.environ["POE_MAPS"]) / f"chr{c}.b38.gmap.gz",
                "-R",
                "chr" + c,
                "-G",
                g,
                "-O",
                "/dev/null",
                "--ibd",
                ib,
                "-T",
                o.threads,
                *(["--scaffold", b, "--scaffold-cM", "3"] if scaf else []),
            )
            with ib.open() as data:
                require(
                    next(data).split()[:7] == ["CHR", "start", "end", "Prob", "length_CM", "target", "UPD"],
                    "Unexpected THORIN IBD format",
                )
                shutil.copyfileobj(data, out)
            if scaf:
                index(b)
                parts.append(b)
            remove(d / "set.bcf")
    if not parts:
        return None
    if len(parts) > 1:
        joint = d / "joint.bcf"
        run("bcftools", "merge", "-m", "none", "-Ob", "-o", joint, *parts)
    else:
        joint = parts[0]
    target = d / "scaffold.bcf"
    tags(joint, target)
    for p in set(parts + [joint]):
        remove(p)
    return target


def segments(path):
    with path.open() as f:
        for x, rows in groupby(f, key=lambda l: l.split()[5]):
            yield x, [(int(v[1]), int(v[2]), v[3], float(v[4]), v[6]) for v in map(str.split, rows)]


def crossover(rows):
    out = []
    for h, labels in enumerate(("AD", "BD")):
        runs = []
        for state, group in groupby(rows, key=lambda r: r[2] in labels):
            block = list(group)
            if sum(q[3] for q in block) < 3:
                continue
            if runs and state != runs[-1][0]:
                out.append(((runs[-1][1] + block[0][0]) // 2, h))
            runs.append((state, block[-1][1]))
    return out


def genetic_maps(o, c):
    # Map a 38 event to a unique forward 37 block, then integrate the sex-specific rates.
    pieces = []
    with gzip.open(o.s / "back.chain.gz", "rt") as f:
        use = False
        for line in f:
            if line.startswith("chain "):
                _, _, chrom, _, _, x, _, q, _, strand, y, *_ = line.split()
                use = chrom == q == "chr" + c and strand == "+"
                x, y = int(x), int(y)
            elif use and line.strip():
                n, *g = map(int, line.split())
                pieces.append((x + 1, x + n, y - x))
                if g:
                    x += n + g[0]
                    y += n + g[1]
    start, end, offset = np.array(sorted(pieces)).T
    maps = []
    for sex in ("female", "male"):
        pos, cm = np.loadtxt(
            o.s / "Refined_EUR_genetic_map_b37" / f"{sex}_chr{c}.txt",
            skiprows=1,
            usecols=(1, 3),
            unpack=True,
        )
        require(np.all(np.diff(pos) > 0) and np.min(np.diff(cm)) >= -1e-6, "Invalid genetic map")
        maps.append((pos, cm))

    def score(bp):
        i = start.searchsorted(bp, "right") - 1
        if i < 0 or bp > end[i] or (i and end[i - 1] >= bp):
            return None
        q = bp + offset[i]
        a, b = [np.interp(q + 1000, p, cm) - np.interp(q - 1000, p, cm) for p, cm in maps]
        if min(a, b) <= 0:
            return None
        return math.log10(a / b)

    return score, sum(m[-1] for p, m in maps) / 200


def siblings(o, c, d):
    score, length = genetic_maps(o, c)
    rows = []
    for x, ib in segments(d / "sib.ibd"):
        co = crossover(ib)
        z = [s * (-1 if h else 1) for bp, h in co if (s := score(bp)) is not None]
        rows.append((x, len(co), len(z), sum(z)))
    q1, q3 = np.quantile([v[1] for v in rows], [0.25, 0.75]) if rows else (0, 0)
    write(
        d / "sib.tsv", (f"{x}\t{v}\t{length}\t{n}" for x, k, n, v in rows if n and k <= q3 + 10 * (q3 - q1))
    )


def view(p, ids):
    f = cyvcf2.VCF(str(p), samples=sorted(set(ids)))
    require(set(f.samples) == set(ids), "Missing samples in " + str(p))
    return f, {x: i for i, x in enumerate(f.samples)}


def benchmark(d, ped, anchored):
    """Independent informative meioses. Compare h0 of scaffold phase to the mother."""
    children = sorted(ped)
    v, idx = view(d / "direct.bcf", set(children) | {p for row in ped.values() for p in row if p != "NA"})
    u, ii = view(d / "inter.bcf", children)
    ix = np.array([idx[x] for x in children])
    ix2 = np.array([ii[x] for x in children])
    fa, mo = np.array([[idx.get(p, -1) for p in ped[x]] for x in children]).T
    totals = np.zeros((6, len(ix)), dtype=np.int64)
    for a, b in zip_longest(v, u):
        require(
            a is not None and b is not None and (a.POS, a.REF, a.ALT) == (b.POS, b.REF, b.ALT),
            "phasing marker mismatch",
        )
        g = a.genotype.array()[:, :2]
        z = g.sum(1)
        _, g1 = g[ix].T
        f = np.where(fa < 0, -9, z[fa])
        m = np.where(mo < 0, -9, z[mo])
        known_f = (f == 0) | (f == 2)
        known_m = (m == 0) | (m == 2)
        invalid = (
            (known_f & (abs(z[ix] - f) == 2))
            | (known_m & (abs(z[ix] - m) == 2))
            | (known_f & known_m & (z[ix] != (f + m) // 2))
        )
        use = (z[ix] == 1) & (known_f | known_m) & ~invalid
        maternal = np.where(known_m, m // 2, 1 - f // 2)
        s = b.genotype.array()[ix2]
        totals[0] += invalid
        totals[1] += use
        totals[2] += use & (g1 == maternal)
        ok = use & (s[:, 0] + s[:, 1] == 1) & (s[:, 2] == 1)
        totals[3] += ok
        totals[4] += ok & (s[:, 0] == maternal)
        totals[5] += 1
    v.close()
    u.close()
    with (d / "truth.tsv").open("w") as out:
        for x, (err, n, ok, m, a, k) in zip(children, totals.T):
            print(x, err, n, ok, m, a, k, int(x in anchored), sep="\t", file=out)
    require(
        totals[1].sum() and totals[2].sum() / totals[1].sum() > 0.95,
        "Pedigree haplotype order or Mendelian QC failed",
    )


def phase(o, c):
    if c in ("X", "XY"):
        from sex_phase import phase_sex

        phase_sex(o, c)
        if c == "XY":
            return
    d = o.w / "phase" / c
    d.mkdir(exist_ok=True)
    tag = d / "target.bcf"
    chip = d / "chip.bcf"
    plink(
        o,
        d / "chip",
        "--pgen",
        o.dir_in / f"chr{c}.pgen",
        "--pvar",
        o.dir_in / f"chr{c}.pvar",
        "--psam",
        o.dir_king / "ids" / c,
        "--keep",
        o.dir_king / "keep.txt",
        "--max-alleles",
        "2",
        "--snps-only",
        "just-acgt",
        "--mac",
        "1",
        "--geno",
        "0",
        "--output-chr",
        "chrM",
        "--export",
        "bcf",
        "id-paste=iid",
        "bgz=1",
    )
    if c == "X":
        run("bcftools", "+fixploidy", chip, "-Ob", "-o", tag, "--", "-f", "2")
        index(tag)
    else:
        tags(chip, tag)
    remove(chip)
    # THORIN extrapolation can fail when no markers fall on the map.
    with gzip.open(Path(os.environ["POE_MAPS"]) / f"chr{c}.b38.gmap.gz", "rt") as gm:
        next(gm)
        lo = int(next(gm).split()[0])
        hi = int(list(gm)[-1].split()[0])
    src = cyvcf2.VCF(str(tag), samples=[])
    n = 0
    for v in src:
        require(v.CHROM == "chr" + c, "Unexpected PLINK contig")
        if c == "X":
            require(2781479 < v.POS <= 155701382, "chrX includes a pseudoautosomal marker")
        if lo <= v.POS <= hi:
            n += 1
    src.close()
    require(n > 1, f"chr{c} has fewer than two markers inside the GRCh38 map")
    subset(tag, d / "hole.bcf", o.dir_king / "hole")
    if c == "X":
        thorin(o, c, d, tag, o.dir_king / "groups.X", "x")
        with (d / "x.tsv").open("w") as out:
            for x, ib in segments(d / "x.ibd"):
                for group in [0, 1]:
                    val = max(
                        (
                            v
                            for _, _, label, v, side in ib
                            if label == "D" and side in (("G1", "G") if group == 0 else ("G2",))
                        ),
                        default=0,
                    )
                    print(x, group, val, sep="\t", file=out)
        remove(tag)
        remove(d / "hole.bcf")
        return
    scaf = thorin(o, c, d, tag, o.dir_king / "groups", "rel", True)
    anchored = {
        x
        for x, ib in segments(d / "rel.ibd")
        if any(v >= 3 and label in ("A", "B") for _, _, label, v, _ in ib)
    }
    write(d / "anchored", sorted(anchored))
    cmd = [
        tool("SHAPEIT5"),
        "-I",
        tag,
        "-M",
        Path(os.environ["POE_MAPS"]) / f"chr{c}.b38.gmap.gz",
        "-R",
        "chr" + c,
        "-T",
        o.threads,
        "--filter-maf",
        "0",
        "--seed",
        "15052011",
    ]
    if scaf and anchored:
        run(*cmd, "-S", scaf, "-O", d / "inter.bcf")
        index(d / "inter.bcf")
    else:
        os.replace(tag, d / "inter.bcf")
        remove(tag)
        index(d / "inter.bcf")
        tag = d / "inter.bcf"
    if scaf:
        remove(scaf)
    run(*cmd[:2], tag, *cmd[3:], "--pedigree", o.dir_king / "ped", "-O", d / "direct.bcf")
    index(d / "direct.bcf")
    if tag != d / "inter.bcf":
        remove(tag)
    ped = {x: (a, b) for x, a, b in (l.split() for l in (o.dir_king / "ped").read_text().splitlines())}
    benchmark(d, ped, anchored)
    thorin(o, c, d, d / "inter.bcf", o.dir_king / "sibs", "sib")
    siblings(o, c, d)
    remove(d / "hole.bcf")


def orient(o):
    from calibrate import combine

    combine(o)
