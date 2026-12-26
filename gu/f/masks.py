"""Build portable GRCh38 BED0 exclusions using the GU archaic chain projection."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
import numpy as np
import pysam

sys.path.append(str(Path(__file__).resolve().parents[2] / "0f"))
from archaic_chain import bare, chain_blocks
from common import DEFAULT, HERE, LENGTH, LIMITS, chroms, dump, load, lock, need, stamp

LEN37 = dict(
    zip(
        list(LENGTH)[:23],
        [
            249250621,
            243199373,
            198022430,
            191154276,
            180915260,
            171115067,
            159138663,
            146364022,
            141213431,
            135534747,
            135006516,
            133851895,
            115169878,
            107349540,
            102531392,
            90354753,
            81195210,
            78077248,
            59128983,
            63025520,
            48129895,
            51304566,
            155270560,
        ],
    )
)
TYPES = {"Altai.2013": "Altai", "Denisova.2013": "Denisova3"}
VERSION = 1


def opener(path):
    return gzip.open(path, "rt") if str(path).endswith((".gz", ".bgz")) else open(path)


def cpg_sites(reference, variants, alignments, chrom):
    """Potential CpGs in hg19, 1KG alleles and the three ancestral alignments.

    Same union-of-C/G rule as upstream generate_cpg_mask.py, vectorized per
    chromosome. AXT target starts are 1-based inclusive.
    """
    sequence = np.frombuffer(reference.upper(), dtype="S1")
    can_c = sequence == b"C"
    can_g = sequence == b"G"
    with opener(variants) as handle:
        for line in handle:
            ch, pos, ref, alt = line.split()
            if ch.removeprefix("chr") != chrom:
                continue
            i = int(pos) - 1
            if not 0 <= i < len(sequence):
                raise ValueError("CpG variant outside chromosome")
            if ref not in {"N", "M"} and sequence[i] not in (ref.encode(), b"N", b"M"):
                raise ValueError(f"CpG variant/reference mismatch at chr{chrom}:{pos}")
            if alt == "C":
                can_c[i] = True
            if alt == "G":
                can_g[i] = True
    for path in alignments:
        with opener(path) as handle:
            for line in handle:
                if not line.strip() or line.startswith("#"):
                    continue
                header = line.split()
                human = handle.readline().strip().upper()
                other = handle.readline().strip().upper()
                if len(header) != 9 or len(human) != len(other):
                    raise ValueError(f"Malformed AXT: {path}")
                if header[1].removeprefix("chr") != chrom:
                    raise ValueError(f"Wrong AXT chromosome: {path}")
                h = np.frombuffer(human.encode(), dtype="S1")
                o = np.frombuffer(other.encode(), dtype="S1")
                keep = h != b"-"
                mapped = o[keep]
                start = int(header[2]) - 1
                end = start + len(mapped)
                if end != int(header[3]) or not 0 <= start < end <= len(sequence):
                    raise ValueError(f"Invalid AXT coordinates: {path}")
                can_c[start:end] |= mapped == b"C"
                can_g[start:end] |= mapped == b"G"
    pairs = can_c[:-1] & can_g[1:]
    result = np.zeros(len(sequence), dtype=bool)
    result[:-1] |= pairs
    result[1:] |= pairs
    return result


def published_mask_name(ref, chrom):
    """The publisher's included-base mask for this individual and chromosome."""
    if ref == "Chagyr":
        return f"Chagyr/chr{chrom}_mask.bed.gz"
    elif ref == "Vindija":
        return f"Vindija/chr{chrom}_mask.bed.gz"
    elif ref == "Denisova25":
        suffix = "" if chrom == "X" else ".min10x"
        filename = (
            f"Denisova25.chr{chrom}.hg19.L35MQ25.map35_100.GCcov.noSimpleRepeat.noIndel{suffix}.bed.gz"
        )
        return "Denisova25/" + filename
    else:
        raise ValueError(f"No published mask configured for {ref}")


MINIMAL_MASK_NAMES = {
    "Altai": "Altai/AltaiNea.map35_50.MQ30.Cov.indels.TRF.bed.bgz",
    "Denisova3": "Denisova/DenisovaPinky.map35_50.MQ30.Cov.indels.TRF.bed.bgz",
    "Altai.2013": "Altai/AltaiNea.map35_50.MQ30.Cov.indels.TRF.bed.bgz",
    "Denisova.2013": "Denisova/DenisovaPinky.map35_50.MQ30.Cov.indels.TRF.bed.bgz",
}


def first(paths):
    return next((p for p in paths if p.is_file()), paths[0])


def refpath(gen, build):
    val = os.getenv("IMP_FASTA" + build)
    if build == "37":
        val = os.getenv("IBDMIX_REFERENCE_FASTA") or val
    root = gen / "1hgp" / build
    return (
        Path(val)
        if val
        else first(
            [
                d / ("GRCH" + build + ext)
                for d in (root / "fasta", root)
                for ext in (".fasta.gz", ".gz", ".fa.gz", ".fasta", ".fa")
            ]
        )
    )


def resources(a, c):
    paths = {
        "chain": a.chain_file,
        "segmental_duplications": a.source_root / "common/genomicSuperDups.txt.gz",
    }
    if c != "X":
        paths["strict"] = a.source_root / "common/1kg.strict_mask.autosomes.bed"
    for ref in a.refs:
        paths[ref] = a.source_root / (MINIMAL_MASK_NAMES.get(ref) or published_mask_name(ref, c))
    for build in ["37", "38"] if a.cpg == "full" else ["38"]:
        fa = getattr(a, "fasta" + build)
        paths["fasta" + build] = fa
        paths["fai" + build] = Path(str(fa) + ".fai")
        if str(fa).endswith((".gz", ".bgz")):
            paths["gzi" + build] = Path(str(fa) + ".gzi")
    if a.cpg == "full":
        paths["variants"] = a.variants
        for sp in ("panTro2", "ponAbe2", "rheMac2"):
            name = f"chr{c}.hg19.{sp}.synNet.axt.gz"
            d = a.axt_dir / ("vs" + sp[0].upper() + sp[1:])
            path = first([d / name, a.axt_dir / name])
            paths[sp] = path
            paths[sp + "_md5"] = first(
                [path.parent / "md5sum.txt", path.parent / "checksums" / (sp + ".md5sum.txt")]
            )
    return {k: p.expanduser().resolve() for k, p in paths.items()}


def digest(p, algo="blake2b"):
    h = hashlib.new(algo)
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1048576), b""):
            h.update(b)
    return h.hexdigest()


def check_axt(paths):
    for sp in ("panTro2", "ponAbe2", "rheMac2"):
        p = paths[sp]
        lines = [x.split() for x in paths[sp + "_md5"].read_text().splitlines() if x.strip()]
        expected = [x[0] for x in lines if len(x) == 2 and Path(x[1].lstrip("*")).name == p.name]
        need(expected == [digest(p, "md5")], f"AXT checksum mismatch or missing entry: {p}")


def sequence(p, c, n, read=True):
    with pysam.FastaFile(str(p)) as fa:
        names = [x for x in fa.references if bare(x) == c]
        need(
            len(names) == 1 and fa.get_reference_length(names[0]) == n,
            f"Check FASTA assembly: {p} chr{c}",
        )
        if read:
            b = fa.fetch(names[0]).upper().encode("ascii")
            need(len(b) == n, f"Incomplete FASTA: {p} chr{c}")
            return b


def bed37(path, c, dups=False):
    result = np.zeros(LEN37[c], bool)
    with opener(path) as f:
        for row in f:
            if not row.strip() or row.startswith(("#", "track", "browser")):
                continue
            x = row.split(None, 4)
            k = int(dups)
            if bare(x[k]) != c:
                continue
            u, v = int(x[k + 1]), int(x[k + 2])
            need(0 <= u < v <= len(result), f"Invalid BED0 {path} chr{c} {u} {v}")
            result[u:v] = True
    need(result.any(), f"No chr{c} records in {path}, check chromosome/columns")
    return result


def project(src, blocks, n):
    # New sequence, ambiguous alignments and bases without a chain stay inaccessible.
    dst = np.zeros(n, src.dtype)
    for x, y, off, direction in blocks:
        if direction == 1:
            dst[off + x : off + y] = src[x:y]
        else:
            dst[off - y + 1 : off - x + 1] = src[x:y][::-1]
    return dst


def xregion(cuts):
    labels = np.zeros(cuts[-1], np.uint8)
    for val, (x, y) in enumerate(zip(cuts, cuts[1:])):
        labels[x:y] = val if val % 2 else 0
    return labels


def base_masks(a, c, p, blocks, q):
    n = LEN37[c]
    src = bed37(p["strict"], c) if "strict" in p else np.ones(n, bool)
    src &= ~bed37(p["segmental_duplications"], c, True)
    if a.cpg == "full":
        check_axt(p)
        old = cpg_sites(
            sequence(p["fasta37"], c, n),
            p["variants"],
            [p[s] for s in ("panTro2", "ponAbe2", "rheMac2")],
            c,
        )
        q["potential_cpg37_bp"] = int(old.sum())
        src &= ~old
        del old
    new = np.frombuffer(sequence(p["fasta38"], c, LENGTH[c]), dtype="S1")
    valid = (new == b"A") | (new == b"C") | (new == b"G") | (new == b"T")
    pairs = (new[:-1] == b"C") & (new[1:] == b"G")
    valid[:-1] &= ~pairs
    valid[1:] &= ~pairs
    q["reference_cpg38_pairs"] = int(pairs.sum())
    if c == "X":
        old_labels = xregion([0, 60000, 2699520, 154931043, 155260560, n])
        valid &= project(old_labels, blocks, len(valid)) == xregion(LIMITS)
    return src, valid


def write_exclusion(path, c, allowed):
    # Chunking bounds temporary memory even when the input is highly fragmented.
    start = None
    prev = True
    count = excluded = 0
    with gzip.open(path, "wt", compresslevel=1) as out:
        for i in range(0, len(allowed), 4_000_000):
            chunk = allowed[i : i + 4_000_000]
            edges = np.flatnonzero(np.diff(chunk, prepend=np.bool_(prev))) + i
            prev = chunk[-1]
            if start is not None:
                edges = np.r_[start, edges]
                start = None
            if len(edges) % 2:
                start = int(edges[-1])
                edges = edges[:-1]
            for u, v in zip(edges[::2], edges[1::2]):
                out.write(f"chr{c}\t{u}\t{v}\n")
            count += len(edges) // 2
            excluded += int((edges[1::2] - edges[::2]).sum())
        if start is not None:
            out.write(f"chr{c}\t{start}\t{len(allowed)}\n")
            count += 1
            excluded += len(allowed) - start
    need(excluded == len(allowed) - int(allowed.sum()), "BED coverage mismatch")
    return dict(bytes=path.stat().st_size, blake2b=digest(path), excluded_bp=excluded, intervals=count)


def canonical(ref):
    return TYPES.get(ref, ref)


def receipt(root, c, refs, deep=False):
    c = "X" if c == "XY" else c
    folder = Path(root) / ("chr" + c)
    marker = folder / "qc.json"
    need(marker.is_file(), f"Missing {marker}. Run ./gu.sh mask check and ./gu.sh mask run first.")
    q = load(marker)
    need(
        (q["version"], q["build"], q["format"], q["chrom"], q["length"])
        == (VERSION, "GRCh38", "BED0-exclude", c, LENGTH[c]),
        f"Wrong mask manifest: {marker}",
    )
    files = []
    for r in refs:
        key = canonical(r)
        need(key in q["refs"], f"No published mask for {r} in {marker}")
        rc = q["refs"][key]
        path = folder / (key + ".exclude.bed.gz")
        need(
            0 < rc["callable38_bp"] <= q["aligned_bp"]
            and rc["excluded_bp"] + rc["callable38_bp"] == LENGTH[c]
            and path.stat().st_size == rc["bytes"],
            f"Invalid mask: {path}",
        )
        if deep:
            need(rc["blake2b"] == digest(path), f"Corrupt mask: {path}")
        files.append(str(path))
    return str(marker), files, q


def meta(p):
    return {k: [str(v), *stamp(v)] for k, v in p.items()}


def build(a, c):
    p = resources(a, c)
    root = a.dir_out
    root.mkdir(exist_ok=True, parents=True)
    folder = root / ("chr" + c)
    with lock(root / ("chr" + c + ".lock")):
        before = meta(p)
        if folder.exists():
            _, _, q = receipt(root, c, a.refs, True)
            need(
                q["inputs"] == before and q["cpg"] == a.cpg,
                f"Different inputs at {folder}. Choose a fresh --dir-out.",
            )
            print(f"chr{c} already verified")
            return
        with tempfile.TemporaryDirectory(dir=root, prefix=".chr" + c + ".") as tmp:
            blocks = chain_blocks(p["chain"], c, LEN37[c], LENGTH[c])
            aligned = sum(y - x for x, y, off, d in blocks)
            q = dict(
                version=VERSION,
                build="GRCh38",
                format="BED0-exclude",
                chrom=c,
                length=LENGTH[c],
                source_length=LEN37[c],
                aligned_bp=aligned,
                unaligned_or_ambiguous38_bp=LENGTH[c] - aligned,
                reverse_bp=sum(y - x for x, y, _, d in blocks if d < 0),
                inputs=before,
                cpg=a.cpg,
                strict_autosomes=c != "X",
                refs={},
            )
            src, valid = base_masks(a, c, p, blocks, q)
            for r in a.refs:
                b = bed37(p[r], c)
                published = int(b.sum())
                b &= src
                allowed = project(b, blocks, LENGTH[c])
                mapped = int(allowed.sum())
                allowed &= valid
                k = int(allowed.sum())
                n = int(b.sum())
                need(
                    0 < k <= mapped <= n <= published,
                    f"No callable bases or inconsistent counts for {r} chr{c}",
                )
                stats = write_exclusion(Path(tmp) / (r + ".exclude.bed.gz"), c, allowed)
                q["refs"][r] = dict(
                    published37_bp=published, callable37_bp=n, mapped_bp=mapped, callable38_bp=k, **stats
                )
                print(f"chr{c} {r} callable37={n} mapped={mapped} callable38={k}", flush=True)
                del allowed, b
            need(before == meta(p), "Inputs changed during mask generation")
            dump(Path(tmp) / "qc.json", q)
            os.rename(tmp, folder)
    receipt(root, c, a.refs, True)


def locate(a, allfiles):
    old = Path(os.environ["GU_ANALYSIS_BASE"]) / "ibdmix"
    print("Default/selected mask root:", a.source_root)
    print("Old metadata search:", old)
    seen = set()
    for path in sorted(old.rglob("*run.meta.tsv")):
        meta = {}
        with path.open() as f:
            for line in f:
                k, _, v = line.rstrip("\n").partition("\t")
                if k in ("genome_build", "mask_root", "custom_masks"):
                    meta[k] = v
        val = str(sorted(meta.items()))
        if ("mask_root" in meta or "custom_masks" in meta) and val not in seen:
            print(path, meta)
            seen.add(val)
    if not seen:
        print("No prior mask_root/custom_masks records found under this analysis directory.")
    print("Current IBDMIX_MASK_DIR (old precomputed masks):", os.getenv("IBDMIX_MASK_DIR", "unset"))
    if a.source_root.is_dir():
        for d in sorted(a.source_root.iterdir()):
            if d.is_dir():
                print("Mask subdirectory", d)
    for p in allfiles:
        print("FOUND" if p.is_file() else "MISSING", p)


def verify(a, cs):
    profiles = set()
    for c in cs:
        marker, _, q = receipt(a.dir_out, c, a.refs, True)
        profiles.add(q["cpg"])
        print(
            marker, "OK", q["cpg"], " ".join(r + "=" + str(q["refs"][r]["callable38_bp"]) for r in a.refs)
        )
    need(len(profiles) == 1, "Mixed CpG policies. Use separate mask directories.")
    print("PASS GRCh38", len(cs), "physical chromosomes,", len(a.refs), "references")


def preflight(a, cs):
    allfiles = sorted(set(p for c in cs for p in resources(a, c).values()))
    if a.action == "locate":
        locate(a, allfiles)
        return
    missing = [
        p
        for p in allfiles
        if not p.is_file() or p.stat().st_size == 0 or Path(str(p) + ".aria2").exists()
    ]
    for p in missing:
        print("MISSING, EMPTY OR UNFINISHED:", p, file=sys.stderr)
    need(
        not missing,
        f"{len(missing)} missing/unfinished resources. Inspect ./gu.sh mask locate. No work submitted.",
    )
    for c in cs:
        p = resources(a, c)
        for b, n in [("37", LEN37[c]), ("38", LENGTH[c])]:
            if "fasta" + b in p:
                sequence(p["fasta" + b], c, n, False)
        if a.action == "check":
            blocks = chain_blocks(p["chain"], c, LEN37[c], LENGTH[c])
            print("chr" + c, "chain aligned bp", sum(y - x for x, y, _, _ in blocks))
    print(
        "Checked",
        len(allfiles),
        "source files.",
        a.source_root,
        "->",
        a.dir_out,
        "CpG",
        a.cpg,
        flush=True,
    )


def run(a, cs):
    hpc = a.submit == "hpc" or (
        a.submit == "auto"
        and (shutil.which("bsub") or os.getenv("submit") == "hpc" or str(HERE).startswith("/work/"))
    )
    if not hpc:
        for c in cs:
            build(a, c)
        verify(a, cs)
        return
    need(shutil.which("bsub"), "LSF bsub unavailable")
    if a.wait == "TRUE":
        need(shutil.which("bwait"), "LSF bwait unavailable")
    logs = Path(os.environ["GU_ANALYSIS_BASE"]) / "mask/38/logs"
    logs.mkdir(parents=True, exist_ok=True)
    ids = []
    for c in cs:
        cmd = [
            sys.executable,
            str(HERE / "masks.py"),
            "run",
            "--chr",
            c,
            "--submit",
            "local",
            "--archaic-gen",
            ",".join(a.refs),
            "--cpg",
            a.cpg,
        ]
        for opt in ("source_root", "dir_out", "chain_file", "fasta37", "fasta38", "variants", "axt_dir"):
            cmd += ["--" + opt.replace("_", "-"), str(getattr(a, opt).resolve())]
        body = (
            "#!/bin/bash\nset -euo pipefail\nexport PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1\nexec "
            + shlex.join(cmd)
            + "\n"
        )
        log = str(logs / f"chr{c}.%J")
        r = subprocess.run(
            [
                "bsub",
                "-q",
                a.queue,
                "-J",
                f"gu_mask_chr{c}",
                "-n",
                "1",
                "-W",
                "24:00",
                "-R",
                "span[hosts=1] rusage[mem=12GB/host]",
                "-o",
                log + ".out",
                "-e",
                log + ".err",
            ],
            input=body,
            text=True,
            capture_output=True,
        )
        msg = r.stdout + r.stderr
        print(c, msg.strip(), flush=True)
        m = re.search(r"<(\d+)>", msg)
        need(m and r.returncode == 0, f"bsub failed or uncertain for chr{c}, inspect bjobs")
        ids.append(m[1])
    if a.wait == "TRUE":
        subprocess.run(["bwait", "-w", " && ".join(f"ended({v})" for v in ids)], check=True)
        verify(a, cs)
        for c in cs:
            q = load(a.dir_out / f"chr{c}/qc.json")
            need(
                q["inputs"] == meta(resources(a, c)) and q["cpg"] == a.cpg,
                f"Mask inputs differ on chr{c}",
            )
    else:
        print("Run ./gu.sh mask verify with the same --chr and --dir-out after all jobs finish.")


def main():
    gen = Path(os.environ["GU_REF_ROOT"])
    default = gen / "archaic/38/mask"
    p = argparse.ArgumentParser(
        prog="./gu.sh mask", allow_abbrev=False, formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    p.add_argument("action", choices=("locate", "check", "run", "verify"))
    p.add_argument("--chr", default="autosome", help="Physical X supplies X and XY")
    p.add_argument(
        "--source-root",
        type=Path,
        default=os.getenv("IBDMIX_MASK_ROOT")
        or Path(os.getenv("GU_ARCHAIC37_ROOT") or gen / "archaic/37/raw").parent / "mask",
        help="Original published resources",
    )
    p.add_argument("--dir-out", type=Path, default=default, help="GRCh38 output directory")
    p.add_argument(
        "--chain-file",
        type=Path,
        default=os.getenv("GU_MASK_CHAIN")
        or Path(os.getenv("IMP_CHAIN_DIR") or Path(os.environ["GU_FILES_ROOT"]) / "liftOver")
        / "hg19ToHg38.over.chain.gz",
    )
    p.add_argument("--fasta37", type=Path, default=refpath(gen, "37"))
    p.add_argument("--fasta38", type=Path, default=refpath(gen, "38"))
    p.add_argument(
        "--variants",
        type=Path,
        default=Path(os.getenv("IBDMIX_RUNTIME") or Path(os.environ["GU_SOFT"]) / "ibdmix")
        / "j.cell.2020.01.012-workflow/abridged_variants.gz",
    )
    p.add_argument(
        "--axt-dir", type=Path, default=os.getenv("IBDMIX_AXT_DIR") or gen.parent / "annot/axt/37"
    )
    p.add_argument("--archaic-gen", default=",".join(DEFAULT))
    p.add_argument(
        "--cpg",
        choices=["full", "reference"],
        default="full",
        help="full = projected potential CpGs + native GRCh38 CpGs. reference = native CpGs only, requires separate --dir-out",
    )
    p.add_argument("--submit", choices=["auto", "hpc", "local"], default="auto")
    p.add_argument("--wait", choices=["TRUE", "FALSE"], default="FALSE")
    p.add_argument("--queue", default="38")
    a = p.parse_args()
    a.refs = list(dict.fromkeys(canonical(r) for r in a.archaic_gen.split(",")))
    need(
        set(a.refs) <= set(DEFAULT),
        "No original published mask configured for one or more references. Goyet needs independent GRCh38 masks.",
    )
    cs = list(dict.fromkeys("X" if c == "XY" else c for c in chroms(a.chr)))
    need(cs, "no chromosomes")
    if a.action == "verify":
        verify(a, cs)
        return
    need(
        a.source_root.resolve() != a.dir_out.resolve()
        and not re.search(r"/(?:37|hg19|GRCh37)/", str(a.dir_out.resolve()) + "/", re.I),
        "Choose a separate GRCh38 mask destination",
    )
    need(
        a.cpg == "full" or a.dir_out.resolve() != default.resolve(),
        "Reference-only CpG mode requires a separate --dir-out",
    )
    preflight(a, cs)
    if a.action == "run":
        run(a, cs)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, KeyError, IndexError) as exc:
        sys.exit(f"GU mask: {exc}")
