"""Concordance of GRCh38 IMPUTE5 calls with a second, read-only PGEN release."""

import os

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"

import contextlib
import csv
import hashlib
import json
import re
import struct
import sys
import tempfile
import zlib
from array import array
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pgenlib
from cyvcf2 import VCF

from project import part

# Sums are additive across disjoint sample batches. No averaging of batch ratios.
GT_N, GT_EQ, BOTH0, BOTH2, N, SX, SY, SXX, SYY, SXY, AC, AN, H, H2, NH = range(15)
COLS = 15
MAF = [0, 0.0001, 0.001, 0.005, 0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5]
BINS = ["0–0.01", "0.01–0.1", "0.1–0.5", "0.5–1", "1–5", "5–10", "10–20", "20–30", "30–40", "40–50"]
INFO_BINS = np.linspace(0, 1, 21)
SITE = np.dtype([("pos", "<u4"), ("row", "<i4"), ("flip", "?"), ("anchor", "?")])
BAD_ID = re.compile(r"(?:-1|0|\.|NA|redacted\d*)", re.I)


def save_json(dst, data):
    dst.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def lines(path):
    with path.open() as f:
        for line in f:
            if line.strip() and not line.startswith("##"):
                yield line.split()


def samples(path):
    rows = lines(path)
    header = [s.lstrip("#") for s in next(rows)]
    iid = header.index("IID")
    sex = header.index("SEX") if "SEX" in header else None
    return [(r[iid], r[sex].upper() if sex is not None else "0") for r in rows]


def sample_map(base, ref, seg, items, final=None):
    """Match unique original IIDs. s123 is a source PSAM row, never a UKB ID."""
    old = samples(Path(ref + ".psam"))
    lookup = {}
    for i, (sid, _) in enumerate(old):
        if not BAD_ID.fullmatch(sid):
            lookup[sid] = i if sid not in lookup else -1
    if final:
        release = samples(Path(str(final) + ".psam"))
        mapping = Path(str(final) + ".samples.tsv")
        if mapping.exists():
            row_iter = lines(mapping)
            if next(row_iter)[:2] != ["BCF_SAMPLE", "PSAM_ROW"]:
                raise ValueError(f"Unrecognized sample map: {mapping}")
            labels = []
            for i, fields in enumerate(row_iter, 1):
                if int(fields[1]) != i:
                    raise ValueError("Wrong PSAM row in released BCF sample map")
                labels.append(fields[0])
        else:
            labels = [x[0] for x in release]
    else:
        release = samples(base / "release.psam")
        labels = [r[0] for r in samples(base / "cohort.psam")]
    freq = Counter(x[0] for x in release)
    if len(set(labels)) != len(labels) or len(labels) != len(release):
        raise ValueError("Ambiguous internal sample mapping")
    link = dict(zip(labels, release, strict=True))
    used, groups, excluded = set(), {}, Counter()
    for _, batch, ploidy in items:
        names = labels if final else (base / seg / (batch + ".ids")).read_text().splitlines()
        if len(names) != len(set(names)) or not used.isdisjoint(names):
            raise ValueError("Duplicate sample in a segment or across its batches")
        used.update(names)
        take, rows, male = [], [], []
        for j, sid in enumerate(names):
            iid, sex = link[sid]
            if BAD_ID.fullmatch(iid):
                excluded["placeholder"] += 1
                continue
            k = lookup.get(iid)
            if k is None:
                excluded["no_reference_iid"] += 1
                continue
            if freq[iid] != 1 or k < 0:
                excluded["ambiguous_iid"] += 1
                continue
            if seg == "X":
                if sex not in ("1", "2", "M", "F", "MALE", "FEMALE"):
                    raise ValueError("Unknown sex on non-PAR X")
                is_male = sex in ("1", "M", "MALE")
                oldsex = old[k][1]
                if oldsex in ("1", "2", "M", "F", "MALE", "FEMALE") and is_male != (
                    oldsex in ("1", "M", "MALE")
                ):
                    raise ValueError("Non-PAR X sample sex differs between PSAMs")
                if not final and is_male != (ploidy == "male"):
                    raise ValueError("Incorrect non-PAR ploidy group")
            else:
                is_male = False
            take.append(j)
            rows.append(k)
            male.append(is_male)
        groups[batch] = (
            names,
            np.array(take, dtype=np.intp),
            np.array(rows, dtype=np.uint32),
            np.array(male, dtype=bool),
        )
    if used != set(labels):
        raise ValueError(f"{seg}: incomplete sample partition")
    n = sum(len(g[1]) for g in groups.values())
    if not n:
        raise ValueError("No unambiguous overlapping IIDs. Check the two PSAM files.")
    return groups, dict(
        new_samples=len(labels),
        reference_samples=len(old),
        matched_samples=n,
        excluded_samples=dict(excluded),
    )


def pvar(path):
    rows = lines(path)
    header = [s.lstrip("#") for s in next(rows)]
    cols = [header.index(k) for k in ("CHROM", "POS", "REF", "ALT")]
    for r in rows:
        chrom, pos, ref, alt = (r[k] for k in cols)
        yield chrom.removeprefix("chr"), int(pos), ref.upper(), alt.upper()


def belongs(seg, chrom, pos):
    if seg.startswith("PAR"):
        return chrom in {"XY", "25", "X", "23", seg} and part("38", pos) == seg
    if seg == "X":
        return chrom in ("X", "23") and part("38", pos) == "X"
    return chrom == seg


def key(pos, ref, alt):
    return f"{pos}\t{ref}\t{alt}\n".encode()


def panel_sites(base, seg, final):
    d = base / seg / "prepared"
    ref, anchors = d / "ref.bcf", d / "anchors.pvar"
    sites = {}
    if ref.exists() and anchors.exists():
        typed = {pos for _, pos, _, _ in pvar(anchors)}
        vcf = VCF(str(ref), samples=[])
        try:
            for r in vcf:
                pos = int(r.ID.split("@", 1)[0])
                if pos in sites or len(r.ALT) != 1 or pos < 1:
                    raise ValueError(f"Invalid prepared site at {pos}")
                sites[pos] = (r.REF, r.ALT[0], r.POS in typed)
        finally:
            vcf.close()
        if len(typed) != sum(s[2] for s in sites.values()):
            raise ValueError("Could not identify all phased anchors")
        return sites, True
    if final is None:
        raise FileNotFoundError(f"Missing prepared reference or anchors: {d}")
    for chrom, pos, a, b in pvar(Path(str(final) + ".pvar")):
        if belongs(seg, chrom, pos):
            if pos in sites or pos < 1 or "," in b:
                raise ValueError(f"Invalid release variant at {pos}")
            sites[pos] = (a, b, False)
    return sites, False


def variant_map(base, ref, seg, final):
    """Preserve original PGEN row numbers, including failed liftOver rows."""
    sites, know_anchors = panel_sites(base, seg, final)
    counts, hits = Counter(), {}
    offsets = array("Q", [0])
    for i, (chrom, pos, a, b) in enumerate(pvar(Path(ref + ".pvar"))):
        offsets.append(offsets[-1] + 2 + b.count(","))
        counts["reference_rows"] += 1
        if pos < 1:
            counts["invalid_position"] += 1
        elif not belongs(seg, chrom, pos):
            counts["other_segment_or_chromosome"] += 1
        elif "," in b or a == b or not re.fullmatch("[ACGT]+", a + b):
            counts["non_biallelic_or_invalid"] += 1
        elif pos not in sites:
            counts["not_in_panel"] += 1
        else:
            x, y, _ = sites[pos]
            if (x, y) == (a, b):
                flip = False
            elif (x, y) == (b, a):
                if {a, b} in ({"A", "T"}, {"C", "G"}):
                    counts["ambiguous_swap"] += 1
                    continue
                flip = True
            else:
                counts["allele_mismatch"] += 1
                continue
            if pos in hits:
                counts["duplicate_match_rows"] += 1
                hits[pos] = (-1, False)
            else:
                hits[pos] = (i, flip)
    match = np.empty(len(sites), dtype=SITE)
    digest = hashlib.sha256()
    for k, pos in enumerate(sorted(sites)):
        a, b, typed = sites[pos]
        digest.update(key(pos, a, b))
        row, flip = hits.get(pos, (-1, False))
        match[k] = (pos, row, flip, typed)
    n = int((match["row"] >= 0).sum())
    if not n:
        raise ValueError(f"{seg}: no unique, allele-matched variants. Verify builds and chromosome.")
    counts.update(
        panel_sites=len(sites),
        matched_sites=n,
        swapped_sites=int(match["flip"].sum()),
        typed_sites=int(match["anchor"].sum()),
    )
    offset_array = np.asarray(offsets, dtype=np.uintp) if offsets[-1] != 2 * (len(offsets) - 1) else None
    return match, offset_array, dict(counts, site_sha256=digest.hexdigest(), anchors_known=know_anchors)


def pgen(ref, meta, offsets, subset=None):
    return pgenlib.PgenReader(
        os.fsencode(ref + ".pgen"),
        raw_sample_ct=meta["reference_samples"],
        variant_ct=meta["reference_rows"],
        sample_subset=subset,
        allele_idx_offsets=offsets,
    )


def encode_slice(handle, gt, ds, rows):
    # PGEN dosage is a multiple of 1/16384. Preserve actual hardcalls separately,
    # including missing GT with a usable DS. Each block carries a zlib checksum.
    g = gt[:, rows].copy(order="C")
    d = ds[:, rows].copy(order="C")
    d *= 16384
    d[d < 0] = 65535
    payload = zlib.compress(g.tobytes() + d.astype("<u2").tobytes(), 1)
    handle.write(struct.pack("<II", len(g), len(payload)))
    handle.write(payload)


def split_pgen(ref, folder, groups, meta, match, offsets, threads):
    # Read each matched old PGEN row in one preparation job, never in 49 jobs.
    selected = np.sort(np.concatenate([g[2] for g in groups.values()]))
    ids = match["row"][match["row"] >= 0].astype(np.uint32)
    size = max(1, min(2048, 32000000 // len(selected)))
    with (
        contextlib.ExitStack() as stack,
        pgen(ref, meta, offsets, selected) as rd,
        ThreadPoolExecutor(max_workers=max(1, threads - 1)) as pool,
    ):
        writers = [
            (stack.enter_context((folder / (name + ".blocks")).open("wb")), np.searchsorted(selected, g[2]))
            for name, g in groups.items()
        ]
        for i in range(0, len(ids), size):
            rows = ids[i : i + size]
            gt = np.empty((len(rows), len(selected)), dtype=np.int8)
            ds = np.empty(gt.shape, dtype=np.float32)
            rd.read_list(rows, gt)
            rd.read_dosages_list(rows, ds)
            jobs = [pool.submit(encode_slice, fh, gt, ds, cols) for fh, cols in writers]
            for job in jobs:
                job.result()
            if i // size % 1000 == 0:
                print(f"conc reference: {i + len(rows):,}/{len(ids):,} matched rows", flush=True)


def cache_rows(path, n):
    with path.open("rb") as f:
        while header := f.read(8):
            count, size = struct.unpack("<II", header)
            data = zlib.decompress(f.read(size))
            if len(data) != count * n * 3:
                raise ValueError(f"Invalid reference block in {path}")
            gt = np.frombuffer(data, dtype="i1", count=count * n).reshape(count, n)
            ds = np.frombuffer(data, dtype="<u2", offset=count * n).reshape(count, n).astype(np.float32)
            ds[ds == 65535] = -9 * 16384
            ds /= 16384
            yield from zip(gt, ds)


def direct_rows(ref, meta, match, offsets, rows):
    order = np.argsort(rows)
    inverse = np.argsort(order)
    gt, ds = np.empty(len(rows), np.int8), np.empty(len(rows), np.float32)
    with pgen(ref, meta, offsets, rows[order]) as rd:
        for i in match["row"]:
            if i >= 0:
                rd.read(int(i), gt)
                rd.read_dosages(int(i), ds)
                yield gt[inverse], ds[inverse]


def prepare(base, ref, seg, items, folder, threads, final=None):
    groups, meta = sample_map(base, ref, seg, items, final)
    match, offsets, stats = variant_map(base, ref, seg, final)
    meta.update(stats)
    print(
        f"conc {seg}: {meta['matched_samples']:,} samples, {meta['matched_sites']:,} sites, "
        f"{meta['swapped_sites']:,} swaps",
        flush=True,
    )
    np.save(folder / "sites.npy", match)
    if offsets is not None:
        np.save(folder / "offsets.npy", offsets)
    for name, (names, take, cols, male) in groups.items():
        np.savez(
            folder / (name + ".npz"),
            take=take,
            cols=cols,
            male=male,
            digest=hashlib.sha256("\n".join(names).encode()).hexdigest(),
        )
    meta["sharded"] = len(groups) > 1
    if meta["sharded"]:
        split_pgen(ref, folder, groups, meta, match, offsets, threads)
    save_json(folder / "qc.json", meta)


def calculate(gt, ds, oldgt, oldds, flip, male):
    """Compute sufficient statistics on a dense block, using diploid-scale DS for r²."""
    good = (oldgt >= 0) & (oldgt <= 2)
    valid = (oldds >= 0) & (oldds <= 2)
    if flip.any():
        np.subtract(2, oldgt, out=oldgt, where=flip[:, None] & good)
        np.subtract(2, oldds, out=oldds, where=flip[:, None] & valid)
    if male.any():
        good[:, male] &= oldgt[:, male] != 1
    pairs = good & (gt >= 0) & (gt <= 2)
    eq = pairs & (oldgt == gt)
    overlap = valid & (ds >= 0) & (ds <= 2)
    x = np.where(overlap, oldds, 0).astype(np.float64)
    y = np.where(overlap, ds, 0).astype(np.float64)
    af_num = np.where(valid, oldds, 0)
    an = 2 * valid.sum(1)
    if male.any():
        af_num[:, male] *= 0.5
        an -= valid[:, male].sum(1)
    return np.column_stack(
        [
            pairs.sum(1),
            eq.sum(1),
            (eq & (gt == 0)).sum(1),
            (eq & (gt == 2)).sum(1),
            overlap.sum(1),
            x.sum(1),
            y.sum(1),
            (x * x).sum(1),
            (y * y).sum(1),
            (x * y).sum(1),
            af_num.sum(1, dtype=np.float64),
            an,
        ]
    )


def quality(prob):
    valid = np.isfinite(prob) & (prob >= 0) & (prob <= 1)
    p = np.where(valid, prob, 0).astype(np.float64)
    return p.sum(1), (p * p).sum(1), valid.sum(1)


def compare(ref, seg, batch, source, folder, dst, threads):
    meta = json.loads((folder / "qc.json").read_text())
    match = np.load(folder / "sites.npy", mmap_mode="r")
    with np.load(folder / (batch + ".npz")) as spec:
        take, cols, male = (spec[k] for k in ("take", "cols", "male"))
        sample_hash = str(spec["digest"])
    v = VCF(str(source), gts012=True, strict_gt=True, threads=max(1, min(threads, 8)))
    if hashlib.sha256("\n".join(v.samples).encode()).hexdigest() != sample_hash:
        raise ValueError(f"Wrong BCF sample order in {source}")
    n, m = len(v.samples), len(take)
    if meta["sharded"]:
        previous = cache_rows(folder / (batch + ".blocks"), m)
    else:
        offsets = folder / "offsets.npy"
        previous = direct_rows(ref, meta, match, np.load(offsets) if offsets.exists() else None, cols)
    # A batch with zero matched IIDs contributes only to the INFO distribution.
    stats = np.lib.format.open_memmap(dst / "sums.npy", mode="w+", dtype="<f8", shape=(len(match), COLS))
    k = max(1, min(1024, 2000000 // n))
    gt, oldgt = np.empty((k, m), "i1"), np.empty((k, m), "i1")
    ds, oldds = np.empty((k, m), "f4"), np.empty((k, m), "f4")
    ap = np.full((k, 2 * n), np.nan, "f4")
    raw_info = np.full(len(match), np.nan, "f4")
    digest = hashlib.sha256()
    chrom = "X" if seg.startswith("PAR") else seg
    tag = "AP" if "##FORMAT=<ID=AP," in v.raw_header else "HDS"
    seen, filled = 0, 0
    try:
        for rec in v:
            if rec.CHROM.removeprefix("chr") != chrom:
                raise ValueError(f"Wrong BCF contig {rec.CHROM} for {seg}")
            if seg.startswith("PAR") and part("38", rec.POS) != seg:
                continue
            if seen >= len(match) or rec.POS != match["pos"][seen] or len(rec.ALT) != 1:
                raise ValueError(f"BCF order/site disagreement at {rec.CHROM}:{rec.POS}")
            digest.update(key(rec.POS, rec.REF, rec.ALT[0]))
            raw = rec.INFO.get("INFO")
            if raw is not None:
                raw_info[seen] = float(raw)
            probs = rec.format(tag)
            if probs is None or probs.shape[1] not in (1, 2) or (seg != "X" and probs.shape[1] != 2):
                raise ValueError(f"Expected FORMAT/{tag} haplotype probabilities at {rec.POS}")
            ap[filled, : probs.size] = probs.ravel()
            if probs.size != 2 * n:
                ap[filled, probs.size :] = np.nan
            if match["row"][seen] >= 0:
                oldgt[filled], oldds[filled] = next(previous)
                gt[filled] = rec.gt_types[take]
                ds[filled] = rec.format("DS")[:, 0][take]
                if male.any():
                    # PGEN stores 0/2 on haploid X. AP gives the single-haplotype probability.
                    ds[filled, male] = 2 * probs[take[male], 0]
                    gt[filled, male & (gt[filled] == 1)] = 3
            else:
                oldgt[filled].fill(-9)
                gt[filled].fill(3)
                ds[filled].fill(-9)
                oldds[filled].fill(-9)
            seen += 1
            filled += 1
            if filled == k or seen == len(match):
                block = slice(seen - filled, seen)
                stats[block, :H] = calculate(
                    gt[:filled], ds[:filled], oldgt[:filled], oldds[:filled], match["flip"][block], male
                )
                stats[block, H:] = np.column_stack(quality(ap[:filled]))
                filled = 0
            if seen % 100000 == 0:
                print(f"conc {seg}/{batch}: {seen:,}/{len(match):,}", flush=True)
    finally:
        v.close()
    if seen != len(match) or digest.hexdigest() != meta["site_sha256"] or next(previous, None) is not None:
        raise ValueError(f"Truncated input, BCF allele mismatch or unused reference rows: {source}")
    stats.flush()
    values = raw_info[np.isfinite(raw_info)]
    hist = np.histogram(values, INFO_BINS)[0]
    ng, eq = int(stats[:, GT_N].sum()), int(stats[:, GT_EQ].sum())
    save_json(
        dst / "qc.json",
        dict(
            batch=batch,
            samples=m,
            sites=seen,
            gt_pairs=ng,
            equal_pairs=eq,
            concordance=fraction(eq, ng),
            dosage_pairs=int(stats[:, N].sum()),
            info_field=tag,
            raw_info_hist=hist.tolist(),
            raw_info_values=int(len(values)),
            raw_outside=int(len(values) - hist.sum()),
            raw_missing=int(len(match) - len(values)),
        ),
    )


def ratio(a, b):
    return np.divide(a, b, out=np.full(len(a), np.nan), where=b > 0)


def metrics(s):
    af = ratio(s[:, AC], s[:, AN])
    maf = np.minimum(af, 1 - af)
    base = np.where(af <= 0.5, s[:, BOTH0], s[:, BOTH2])
    n = s[:, N]
    x = n * s[:, SXX] - s[:, SX] ** 2
    y = n * s[:, SYY] - s[:, SY] ** 2
    cov = n * s[:, SXY] - s[:, SX] * s[:, SY]
    ok = (n >= 3) & (x > 0) & (y > 0)
    r2 = np.full(len(n), np.nan)
    r2[ok] = np.minimum(1, cov[ok] ** 2 / (x[ok] * y[ok]))
    # Haplotype posterior variance under conditional independence. This is not
    # the original IMPUTE5 INFO tag and is undefined at monomorphic sites.
    p = ratio(s[:, H], s[:, NH])
    info = 1 - ratio(s[:, H] - s[:, H2], s[:, NH] * p * (1 - p))
    info = np.clip(info, 0, 1)
    return maf, base, r2, info


def fraction(a, b):
    return float(a / b) if b else None


def summarize(s, anchors, known):
    maf, base, r2, info = metrics(s)
    hist = np.histogram(info[np.isfinite(info)], INFO_BINS)[0]
    bins = np.searchsorted(MAF[1:-1], maf, side="right")
    valid = np.isfinite(maf)
    result = {}
    for group in ["all", "imputed_only", "anchors"] if known else ["all"]:
        take = valid.copy()
        if group != "all":
            take &= anchors if group == "anchors" else ~anchors
        rows = {}
        for label, keep in [("all", take), ("monomorphic", take & (maf == 0))] + [
            (label, take & (maf > 0) & (bins == i)) for i, label in enumerate(BINS)
        ]:
            vals = r2[keep & np.isfinite(r2)]
            rows[label] = np.array(
                [
                    keep.sum(),
                    s[keep, GT_N].sum(),
                    s[keep, GT_EQ].sum(),
                    base[keep].sum(),
                    s[keep, N].sum(),
                    len(vals),
                    vals.sum(),
                ]
            )
        result[group] = rows
    return result, hist, int((~np.isfinite(info)).sum())


def values(row):
    sites, n, eq, both, nds, nr2, rsum = row
    return [
        int(sites),
        int(n),
        int(eq),
        fraction(eq, n),
        int(n - both),
        fraction(eq - both, n - both),
        int(nds),
        int(nr2),
        fraction(rsum, nr2),
    ]


def figures(dst, chrom, group, data, hist, raw, tag):
    mpl_dir = tempfile.TemporaryDirectory(dir=dst)
    os.environ["MPLCONFIGDIR"] = mpl_dir.name
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter

    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.left": False,
            "axes.edgecolor": "#abbac4",
            "text.color": "#183243",
            "axes.labelcolor": "#183243",
            "xtick.color": "#425862",
            "ytick.color": "#425862",
        }
    )
    a = np.array([values(data[group][b]) for b in BINS], dtype=float)
    x = np.arange(len(BINS))
    fig, (ax, ax2) = plt.subplots(
        2, 1, sharex=True, figsize=(10.8, 6.6), gridspec_kw={"height_ratios": [2.8, 1]}
    )
    fig.subplots_adjust(left=0.09, right=0.97, top=0.8, bottom=0.18, hspace=0.16)
    fig.text(0.09, 0.93, f"{chrom}   |   Concordance by reference MAF", size=17, weight="bold")
    fig.text(
        0.09,
        0.876,
        ("Imputed sites only, excluding phased anchors" if group == "imputed_only" else "All matched sites")
        + "   •   Polymorphic sites in the matched PGEN sample",
    )
    for j, name, color, marker in [
        (3, "Hard-call agreement", "#006c75", "o"),
        (5, "Non-major agreement", "#c55b2b", "s"),
        (8, "Mean dosage r²", "#414c9b", "^"),
    ]:
        ax.plot(x, a[:, j], marker=marker, markersize=5, linewidth=2, color=color, label=name)
    ax.set_ylim(-0.02, 1.04)
    ax.set_ylabel("Agreement or r²")
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#e2eaed")
    ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1), ncol=3)
    ax2.bar(x, a[:, 0], color="#9dcace", width=0.7)
    ax2.set_ylim(0, max(1, a[:, 0].max() * 1.35))
    ax2.set_ylabel("Variants")
    ax2.set_xticks(x, BINS, rotation=22, ha="right")
    ax2.set_xlabel("Minor allele frequency in comparator (%)")
    ax2.ticklabel_format(style="plain", axis="y")
    for i, y in enumerate(a[:, 0]):
        if y:
            ax2.text(i, y, f"{y:,.0f}", ha="center", va="bottom", fontsize=8)
    fig.savefig(dst / "concordance_by_maf.png", dpi=190)
    plt.close(fig)
    both = raw.sum() > 0
    fig, axes = plt.subplots(1 + int(both), 1, figsize=(10, 6.6 if both else 4.8), squeeze=False)
    fig.subplots_adjust(left=0.105, right=0.97, top=0.805, bottom=0.14, hspace=0.64)
    fig.text(0.105, 0.925, f"{chrom}   |   Imputation quality", size=17, weight="bold")
    series = [(hist, f"Estimated INFO from {tag}   •   one value per pooled variant", "#006c75")]
    if both:
        series.append((raw, "IMPUTE5 INFO tag   •   one value per batch and variant", "#414c9b"))
    for ax, (counts, label, color) in zip(axes[:, 0], series, strict=True):
        ax.set_title(label + f"   (n = {int(counts.sum()):,})", loc="left", fontsize=11, pad=11)
        ax.bar(INFO_BINS[:-1] + 0.025, counts / max(1, counts.sum()), color=color, width=0.045)
        if not counts.sum():
            ax.text(0.5, 0.5, "No estimable scores", ha="center", transform=ax.transAxes)
        ax.yaxis.set_major_formatter(PercentFormatter(1))
        ax.set_xticks(np.arange(0, 1.01, 0.1))
        ax.set_xlim(0, 1)
        ax.grid(axis="y", color="#e2eaed")
        ax.set_axisbelow(True)
        ax.set_ylabel("Share of scores")
    axes[-1, 0].set_xlabel("INFO score")
    fig.savefig(dst / "info_distribution.png", dpi=190)
    plt.close(fig)
    mpl_dir.cleanup()


def report(dst, name, sets, ref, inputs, mode):
    raw = np.zeros(20, dtype=np.int64)
    hist = np.zeros_like(raw)
    audit, data, tags = {}, {}, set()
    batch_rows = []
    missing, raw_missing, outside = 0, 0, 0
    for seg, folder, jobs in sets:
        meta = json.loads((folder / "qc.json").read_text())
        sites = np.load(folder / "sites.npy", mmap_mode="r")
        total = np.zeros((len(sites), COLS))
        sample_total = 0
        for job in jobs:
            qc = json.loads((job / "qc.json").read_text())
            batch_rows.append(
                [
                    seg,
                    qc["batch"],
                    qc["samples"],
                    qc["gt_pairs"],
                    qc["equal_pairs"],
                    qc["concordance"] if qc["concordance"] is not None else "NA",
                    qc["dosage_pairs"],
                    qc["raw_info_values"],
                ]
            )
            partial = np.load(job / "sums.npy", mmap_mode="r")
            if partial.shape != total.shape or qc["sites"] != len(sites):
                raise ValueError(f"Incomplete per-batch statistics: {job}")
            total += partial
            del partial
            sample_total += qc["samples"]
            tags.add(qc["info_field"])
            raw += qc["raw_info_hist"]
            raw_missing += qc["raw_missing"]
            outside += qc["raw_outside"]
        if sample_total != meta["matched_samples"]:
            raise ValueError(f"{seg}: sample count mismatch while pooling")
        rows, freq, na = summarize(total, sites["anchor"], meta["anchors_known"])
        if data and data.keys() != rows.keys():
            raise ValueError("Inconsistent anchor availability across PAR segments")
        for g in rows:
            if g not in data:
                data[g] = rows[g]
            else:
                for b in rows[g]:
                    data[g][b] += rows[g][b]
        hist += freq
        missing += na
        audit[seg] = dict(meta, batches=len(jobs))
        del total
    if data["all"]["all"][1] == 0 and data["all"]["all"][4] == 0:
        raise ValueError("No comparable GT or DS calls at matched variants")
    group = "imputed_only" if "imputed_only" in data and data["imputed_only"]["all"][0] else "all"
    with (dst / "concordance_by_batch.tsv").open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(
            [
                "segment",
                "batch",
                "matched_samples",
                "called_pairs",
                "equal_pairs",
                "concordance",
                "dosage_pairs",
                "original_info_values",
            ]
        )
        w.writerows(batch_rows)
    with (dst / "concordance_by_maf.tsv").open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(
            [
                "group",
                "maf_pct",
                "sites",
                "called_pairs",
                "equal_pairs",
                "concordance",
                "nonmajor_pairs",
                "nonmajor_concordance",
                "dosage_pairs",
                "r2_sites",
                "mean_dosage_r2",
            ]
        )
        for g in data:
            for b, row in data[g].items():
                w.writerow([g, b, *["NA" if z is None else z for z in values(row)]])
    with (dst / "info_distribution.tsv").open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["lower", "upper", "estimated_info_sites", "original_info_batch_sites"])
        for i in range(20):
            w.writerow([f"{i / 20:.2f}", f"{(i + 1) / 20:.2f}", int(hist[i]), int(raw[i])])
    figures(dst, name, group, data, hist, raw, "/".join(sorted(tags)))
    overall = values(data["all"]["all"])
    save_json(
        dst / "qc.json",
        dict(
            chromosome=name,
            source=mode,
            comparator=ref,
            inputs=inputs,
            segments=audit,
            plotted_group=group,
            pooled_info_missing=missing,
            original_info_missing=raw_missing,
            original_info_outside_unit_interval=outside,
            called_pairs=overall[1],
            equal_pairs=overall[2],
            concordance=overall[3],
            nonmajor_concordance=overall[5],
            mean_dosage_r2=overall[8],
            dosage_pairs=overall[6],
        ),
    )
    print(
        f"{name}: {overall[1]:,} called pairs, agreement={overall[3]}, mean dosage r2={overall[8]}",
        flush=True,
    )


def compare_job(args):
    ref, seg, batch, source, folder, job, threads = args
    compare(ref, seg, batch, source, folder, job, threads)
    (folder / (batch + ".blocks")).unlink(missing_ok=True)


def standalone(base, c, dst):
    """Read pinned batches if available, otherwise the published GRCh38 BCF."""
    name = c["names"][0]
    ref = c["conc"]["prefix"]
    threads = c["threads"]
    with tempfile.TemporaryDirectory(dir=dst, prefix="work.") as tmp:
        work = Path(tmp)
        paths = {}
        final = None
        try:
            if not c["tasks"]:
                raise FileNotFoundError("No original plan")
            for seg, batch, _ in c["tasks"]:
                path = base / seg / batch / "result.bcf"
                if not (path.parent / "qc.json").is_file():
                    raise FileNotFoundError(path)
                pinned = work / f"{seg}.{batch}.bcf"
                os.link(path, pinned)
                paths[seg, batch] = pinned
        except FileNotFoundError:
            final = Path(c["output"]) / name
            if not all(Path(str(final) + ext).is_file() for ext in (".bcf", ".pvar", ".psam")):
                raise RuntimeError(f"{name}: need all completed batch BCFs or the published BCF/PVAR/PSAM")
            if Path(str(final) + ".pgen").exists() and os.path.samefile(str(final) + ".pgen", ref + ".pgen"):
                raise ValueError("Self-comparison refused")
        sets = []
        for seg in c["segments"]:
            folder = work / seg
            folder.mkdir()
            items = [[seg, "released", "mixed"]] if final else [t for t in c["tasks"] if t[0] == seg]
            prepare(base, ref, seg, items, folder, threads, final)
            jobs = []
            requests = []
            parallel = min(len(items), max(1, threads // 4), max(1, c["memory_gb"] // 8))
            for _, batch, _ in items:
                job = folder / batch
                job.mkdir()
                source = Path(str(final) + ".bcf") if final else paths[seg, batch]
                requests.append((ref, seg, batch, source, folder, job, max(1, threads // parallel - 1)))
                jobs.append(job)
            if parallel > 1:
                with ProcessPoolExecutor(max_workers=parallel) as pool:
                    list(pool.map(compare_job, requests))
            else:
                for request in requests:
                    compare_job(request)
            sets.append((seg, folder, jobs))
        report(dst, name, sets, ref, c["conc"]["inputs"], "release" if final else "batches")


def main():
    op, plan, out, *args = sys.argv[1:]
    plan, out = Path(plan), Path(out)
    c = json.loads((plan / "config.json").read_text())
    ref, threads = c["conc"]["prefix"], c["threads"]
    if op == "standalone":
        standalone(Path(c["basis"]), c, out)
    elif op == "prepare":
        (seg,) = args
        prepare(plan, ref, seg, [t for t in c["tasks"] if t[0] == seg], out, threads)
    elif op == "compare":
        seg, batch = args
        compare(ref, seg, batch, plan / seg / batch / "result.bcf", plan / seg / "conc_ref", out, threads)
    elif op == "report":
        sets = [
            (s, plan / s / "conc_ref", [plan / s / b / "conc" for seg, b, _ in c["tasks"] if seg == s])
            for s in c["segments"]
        ]
        report(out, c["names"][0], sets, ref, c["conc"]["inputs"], "batches")
    else:
        raise ValueError(op)


if __name__ == "__main__":
    main()
