#!/usr/bin/env python3
"""Reuse a trusted pseudonymized PSAM from the same typed release, without reordering."""
import argparse
import hashlib
from itertools import zip_longest
import json
import os
from pathlib import Path
import re
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "0f"))
from chromosome_selection import select


def stamp(path):
    s = path.stat()
    return [s.st_size, s.st_mtime_ns, s.st_ino]


def check_psam(path, folder, files):
    """The worker must see the same original triplets as the sample-order check."""
    info = json.loads(Path(str(path) + ".json").read_text())
    if (info["source"] != str(folder.resolve()) or
            info["psam_sha256"] != hashlib.sha256(path.read_bytes()).hexdigest() or
            any(info["files"].get(f.name) != stamp(f) for f in files)):
        raise ValueError("BED input or validated PSAM changed. Repeat the sample-order check.")


def fam_rows(path):
    with path.open("rb") as f:
        for n, line in enumerate(f, 1):
            fields = line.split()
            if len(fields) != 6:
                raise ValueError(f"{path.name} row {n}: expected six FAM fields")
            yield fields[0], fields[1], fields[4]


def psam_rows(path):
    with path.open("rb") as f:
        header = next(line for line in f if not line.startswith(b"##")).lstrip(b"#").split()
        iid, sex = header.index(b"IID"), header.index(b"SEX")
        fid = header.index(b"FID") if b"FID" in header else None
        for line in f:
            fields = line.split()
            yield fields[fid] if fid is not None else b"0", fields[iid], fields[sex]


def check_people(fam, psam):
    active = bytearray()
    for i, (raw, old) in enumerate(zip_longest(fam_rows(fam), psam_rows(psam)), 1):
        if not raw or not old:
            raise ValueError(f"FAM and PSAM counts differ at row {i}")
        sex = {b"M": b"1", b"F": b"2", b"NA": b"0", b".": b"0"}.get(old[2], old[2])
        if sex != raw[2] and (sex in (b"1", b"2") or raw[2] in (b"1", b"2")):
            raise ValueError(f"FAM/PSAM sex disagreement at row {i}")
        masked = bool(re.fullmatch(rb"redacted\d*|-[1-9]\d*", old[1], re.I))
        if not masked and (old[1] in (b"0", b".", b"NA") or
                           any(x.isdigit() and x != b"0" and x in raw[:2] for x in old[:2])):
            raise ValueError(f"Expected an existing coded PSAM, check row {i}")
        active.append(not masked)
    if not any(active):
        raise ValueError("No eligible samples in the supplied PSAM")
    return active


def check_chrom(folder, stem, first, n):
    fam = folder / (stem + ".fam")
    if fam != first:
        for i, (row, other) in enumerate(zip_longest(fam_rows(first), fam_rows(fam)), 1):
            if row != other:
                raise ValueError(f"{fam.name}: different sample order, count or sex at row {i}")
    with (folder / (stem + ".bim")).open("rb") as f:
        m = sum(1 for _ in f)
    bed = folder / (stem + ".bed")
    with bed.open("rb") as f:
        if not m or f.read(3) != b"\x6c\x1b\x01" or bed.stat().st_size != 3 + m * ((n + 3)//4):
            raise ValueError(f"{bed.name}: invalid SNP-major header or BED/BIM/FAM dimensions")
    return m


def check_calls(folder, prefix, active):
    """Compare fixed corresponding rows only. Never search for or match people."""
    import numpy as np
    import pgenlib
    n, width = len(active), (len(active) + 3)//4
    candidates = []
    with (folder / (prefix.name + ".bim")).open() as b, prefix.with_suffix(".pvar").open() as p:
        m = 0
        for i, (bim, pvar) in enumerate(zip_longest(b, (s for s in p if not s.startswith("#")))):
            if not bim or not pvar:
                raise ValueError("BIM and old PVAR have different lengths")
            ch, name, _, pos, a1, a2 = bim.split()
            c, bp, vid, ref, alt = pvar.split()[:5]
            if (ch != prefix.name[3:] or c.removeprefix("chr") != ch or
                    (vid, bp, sorted((ref, alt))) != (name, pos, sorted((a1, a2)))):
                raise ValueError(f"Old PVAR differs from original BIM at variant row {i+1}")
            if a1 != a2 and re.fullmatch("[ACGT]{2}", a1+a2):
                candidates.append((i, a1 == ref))
            m += 1
    if len(candidates) < 512:
        raise ValueError("Choose an existing typed autosome with at least 512 biallelic SNPs")
    # BED two-bit codes 00,01,10,11 mean A1/A1, missing, heterozygous, A2/A2.
    codes = ((np.arange(256)[:, None] >> np.arange(0, 8, 2)) & 3)
    lookup = [np.asarray(v, dtype=np.int8)[codes] for v in ([2,-9,1,0],[0,-9,1,2])]
    observed = np.empty(n, np.int8)
    called = np.zeros(n, np.uint16)
    with (folder / (prefix.name+".bed")).open("rb") as bed, pgenlib.PgenReader(
            bytes(prefix.with_suffix(".pgen")), raw_sample_ct=n, variant_ct=m) as pgen:
        for k in np.linspace(0, len(candidates)-1, 512, dtype=int):
            i, flip = candidates[k]
            bed.seek(3 + i*width)
            values = np.frombuffer(bed.read(width), np.uint8)
            expected = lookup[int(flip)][values].reshape(-1)[:n]
            pgen.read(i, observed)
            if not np.array_equal(expected, observed):
                raise ValueError(f"Genotype/order mismatch at variant row {i+1}. No IDs were copied.")
            called += observed >= 0
    if np.any((called < 32) & np.frombuffer(active, np.uint8).astype(bool)):
        raise ValueError("Insufficient callable markers for some sample rows. Check the original ID workflow.")


def run(args):
    folder, out, prefix = args.dir_in.resolve(), args.out.absolute(), args.reuse_pfile.absolute()
    labels = ["chr"+c for c in select(args.chr, ("X", "XY", "Y", "MT"))]
    keep = []
    if not folder.is_dir():
        raise ValueError(f"Missing typed source folder {folder}")
    for stem in labels:
        if any(os.path.lexists(folder/(stem+"."+e)) for e in ("bed","bim","fam","fam.raw")):
            keep.append(stem)
        else:
            print(f"SKIP {stem} (absent)")
    if not keep:
        return
    labels = keep
    if prefix.name not in labels or not re.fullmatch(r"chr([1-9]|1\d|2[0-2])", prefix.name):
        raise ValueError("--reuse-pfile must be a selected, already coded autosome from the same typed release")
    if out.suffix != ".psam" or out.resolve().is_relative_to(folder) or out.resolve().is_relative_to(prefix.parent.resolve()):
        raise ValueError("Use a separate .psam outside both input directories")
    receipt = Path(str(out) + ".json")
    raw = [folder/(stem+"."+ext) for stem in labels for ext in ("bed","bim","fam")]
    old = [prefix.with_suffix("."+ext) for ext in ("pgen","pvar","psam")]
    stamps = [stamp(f) for f in raw+old]
    first, psam = folder/(prefix.name+".fam"), old[2]
    active = check_people(first, psam)
    variants = sum(check_chrom(folder, stem, first, len(active)) for stem in labels)
    check_calls(folder, prefix, active)
    content = psam.read_bytes()
    if stamps != [stamp(f) for f in raw+old]:
        raise ValueError("Inputs changed during the check")
    info = dict(source=str(folder), samples=len(active), chromosomes=labels, variants=variants,
                files={f.name: st for f, st in zip(raw, stamps)}, psam_sha256=hashlib.sha256(content).hexdigest())
    out.parent.mkdir(parents=True, exist_ok=True)
    if os.path.lexists(out) or os.path.lexists(receipt):
        if (out.is_symlink() or receipt.is_symlink() or not out.is_file() or not receipt.is_file() or
                out.read_bytes() != content or json.loads(receipt.read_text()) != info):
            raise ValueError("Output exists and differs. Choose a fresh --out path.")
    else:
        with tempfile.TemporaryDirectory(dir=out.parent) as d:
            tmp, record = Path(d)/"copy", Path(d)/"record"
            tmp.write_bytes(content)
            record.write_text(json.dumps(info,indent=2)+"\n")
            os.link(tmp,out)
            os.link(record,receipt)
    print(f"PASS {len(labels)} filesets, {len(active)} samples, {variants} variants, "
          f"512 concordant markers on {prefix.name}. Reused PSAM: {out}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dir-in", required=True, type=Path, help="Original chr*.bed/.bim/.fam directory")
    parser.add_argument("--reuse-pfile", required=True, type=Path, help="Existing pseudonymized typed chr1 prefix")
    parser.add_argument("--chr", required=True, help="For the complete YGB typed release use autosome,X,XY,Y,MT")
    parser.add_argument("--out", required=True, type=Path, help="New validated .psam path outside the input directories")
    os.umask(0o077)
    try:
        run(parser.parse_args())
    except (OSError, ValueError, RuntimeError, ImportError) as exc:
        sys.exit(f"ERROR: {exc}")
