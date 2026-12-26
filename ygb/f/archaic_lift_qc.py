#!/usr/bin/env python3
"""Read-only QC for the eight-callset GRCh37 -> GRCh38 GU panel (Python 3.8+).

./gen.sh lift-gen --archaic-vcf --check                # progress, including pending whole job
./gen.sh lift-gen --archaic-vcf --check --final        # require all 24 splits and the whole panel
./gen.sh lift-gen --archaic-vcf --check --files-only   # independent GRCh38 file and index check
Add --detail37 to scan GRCh37 duplicate logs or --deep for GRCh38 rejection logs.
No full VCF scan, writes or index rebuilds.
Tab-separated data go to stdout. Diagnostics go to stderr. Exit 1 on error,
2 if incomplete with --final, 0 otherwise. NO_RECEIPT is not an LSF job status.
"""
import argparse
import csv
import gzip
import itertools
import json
import os
import re
import struct
import sys
import zlib
from collections import Counter
from pathlib import Path

BASE = Path("/work/sph-huangj")
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "0f"))
from chromosome_selection import select
GU_ANALYSIS = Path(os.environ.get("GU_ANALYSIS_BASE") or Path(os.environ.get("ANALYSIS_ROOT") or BASE / "analysis") / "gu")
DATA = Path(os.environ.get("DIR_DATA") or BASE / "data")
GEN = Path(os.environ.get("GU_REF_ROOT") or
           (Path(os.environ["GU_DATA_ROOT"]) / "gen" if os.environ.get("GU_DATA_ROOT") else
            os.environ.get("DIR_GEN") or DATA / "gen"))
QC = GU_ANALYSIS / "0.split_archaic/qc"
VCF38 = GEN / "archaic/38/vcf"
PARTS = [str(i) for i in range(1, 23)] + ["X", "XY"]
SAMPLES = "Altai Altai.2013 Chagyr Denisova.2013 Denisova25 Denisova3 Goyet Vindija".split()
EVENTS = ("swap_ref", "added_ref", "reverse_complement", "forward_complex")
ERRORS = (KeyError, IndexError, TypeError, ValueError, AttributeError, OSError,
          EOFError, csv.Error, struct.error, zlib.error)
EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def check(condition, why):
    if not condition:
        raise ValueError(why)


def report(*args):
    print(*args, sep="\t", file=sys.stderr)


def stem(k):
    return "archaic" if k == "whole" else "chr" + k


def chrom(name):
    name = re.sub("^chr", "", name)
    if re.fullmatch(r"NC_\d{6}\.\d+", name):
        name = str(int(name[3:9]))
    return "X" if name == "23" else name


def index_counts(path):
    """Read HTSlib per-contig mapped record counts, not the number of chunks."""
    with path.open("rb") as f:
        compressed = f.read(2) == b"\x1f\x8b"
    with (gzip.open(path, "rb") if compressed else path.open("rb")) as f:
        buf = f.read()
    offset = 4

    def take(fmt):
        nonlocal offset
        value = struct.unpack_from("<" + fmt, buf, offset)
        offset += struct.calcsize("<" + fmt)
        return value

    def skip(n):
        nonlocal offset
        check(0 <= n <= len(buf)-offset, "invalid or truncated index " + str(path))
        offset += n

    csi = buf[:4] == b"CSI\x01"
    if csi:
        _, depth, aux = take("iii")
        check(0 <= depth <= 10 and aux >= 28, "bad CSI header")
        end = offset + aux
    else:
        check(buf[:4] == b"TBI\x01", "unrecognized Tabix index " + str(path))
        nref, = take("i")
        depth = 5
    fmt, _, _, _, _, _, size = take("7i")
    check((fmt & 0xffff) == 2 and size >= 0, "index is not for a VCF")
    names = buf[offset:offset+size].rstrip(b"\0").decode().split("\0") if size else []
    skip(size)
    if csi:
        skip(end-offset)
        nref, = take("i")
    check(nref == len(names), "index contig count differs")
    meta_bin = ((1 << (3 * (depth + 1))) - 1) // 7 + 1
    result = {}
    for name in names:
        nb, = take("i")
        count = None
        for _ in range(nb):
            b, = take("I")
            if csi:
                skip(8)
            nc, = take("i")
            if b == meta_bin:
                check(nc == 2 and count is None, "bad Tabix metadata")
                _, _, count, unmapped = take("4Q")
                check(unmapped == 0, "unmapped records in index")
            else:
                skip(nc * 16)
        if not csi:
            skip(take("i")[0] * 8)
        check(count is not None, "no per-contig record counts in index " + str(path))
        check(chrom(name) not in result, "duplicate index contigs")
        result[chrom(name)] = count
    check(len(buf)-offset in (0, 8), "invalid index trailer")
    if len(buf)-offset == 8:
        check(take("Q")[0] == 0, "index contains records without coordinates")
    return result


def inspect_vcf(vcf, k, build):
    """Check header, first row, BGZF EOF and on-disk index. Not a REF or full-row audit."""
    indices = [Path(str(vcf) + ext) for ext in (".tbi", ".csi")]
    found = [p for p in indices if p.is_file()]
    check(vcf.is_file(), "missing VCF " + str(vcf))
    check(len(found) == 1, "expected one .tbi or .csi index at " + str(vcf))
    for p in (vcf, found[0]):
        check(p.stat().st_size > 0 and not Path(str(p)+".aria2").exists(), "incomplete " + str(p))
    with vcf.open("rb") as f:
        f.seek(-len(EOF), 2)
        check(f.read() == EOF, "missing BGZF EOF " + str(vcf))
    counts = index_counts(found[0])
    wanted = ["X" if k == "XY" else k] if k != "whole" else PARTS[:-1]
    check(list(counts) == wanted or (k == "XY" and not counts),
          "unexpected index contigs in %s: %s" % (vcf, list(counts)))
    check(all(n > 0 for n in counts.values()), "empty indexed contig " + str(vcf))
    with gzip.open(vcf, "rt") as f:
        refs = []
        for line in f:
            if line.startswith("##reference="):
                refs.append(line.strip().split("=", 1)[1])
            if not line.startswith("##"):
                break
        check(refs == ["GRCh"+str(build)], "wrong or absent build in " + str(vcf))
        check(line.startswith("#CHROM\t") and line.rstrip().split("\t")[9:] == SAMPLES,
              "wrong header or sample order in " + str(vcf))
        first = f.readline().rstrip().split("\t")
        if counts:
            check(len(first) == 17 and chrom(first[0]) == wanted[0] and first[8].split(":")[0] == "GT",
                  "first row disagrees with VCF layout or index " + str(vcf))
            if k in ("X", "XY"):
                pos = int(first[1])
                par = ((60001, 2699520), (154931044, 155260560)) if build == 37 else (
                    (10001, 2781479), (155701383, 156030895))
                check(any(lo <= pos <= hi for lo, hi in par) == (k == "XY"), "first X/PAR row misplaced")
        else:
            check(first == [""], "empty index but nonempty VCF " + str(vcf))
    return found[0], counts


def signatures(items):
    """Normalize GU signatures, preserving path, byte count and nanosecond mtime."""
    result = {}
    for item in items:
        check(isinstance(item, list) and len(item) == 3 and isinstance(item[0], str),
              "unsupported file signature %r" % (str(item)[:180],))
        name, size, mtime = item
        path = Path(name)
        check(path.is_absolute() and name not in result, "ambiguous path " + name)
        result[name] = (size, mtime)
    return result


def receipt(qc, build, k, root=None):
    """Resolve by file identity. Optional GU QC files are never positional."""
    name = stem(k)
    path = qc / str(build) / (name + ".json")
    if not path.exists():
        return None
    with path.open() as f:
        r = json.load(f)
    check(r["status"] == "complete" and r["build"] == build, "unexpected status or build")
    check(r["identity"]["parts"] == [k], "wrong partition")
    outputs = signatures(r["outputs"])
    paths = [Path(s) for s in outputs]
    vcfs = [p for p in paths if p.name == name + ".vcf.gz"]
    check(len(vcfs) == 1, "expected %s.vcf.gz, found %s" % (name, [p.name for p in paths]))
    vcf = vcfs[0]
    if root is not None:
        check(vcf == (root / vcf.name).resolve(), "wrong VCF directory " + str(vcf))
    for p in paths:
        size, mtime = outputs[str(p)]
        st = p.stat()
        check(p.is_file() and 0 < size == st.st_size and mtime == st.st_mtime_ns
              and not Path(str(p) + ".aria2").exists(), "missing or changed " + str(p))
    index, counts = inspect_vcf(vcf, k, build)
    check(str(index) in outputs, "missing signature for %s, found %s" % (index, [p.name for p in paths]))
    r["_pair"] = {str(p): outputs[str(p)] for p in (vcf, index)}
    r["_files"] = paths
    r["_counts"] = counts
    if k != "whole":
        check(sum(counts.values()) == r["qc"]["rows"][k], "VCF index count differs from QC")
    return r


def compare_sources(r, expected):
    sources = signatures(r["identity"]["sources"])
    check(len(sources) == len(expected), "unexpected number of source files")
    for path, sig in expected.items():
        check(sources.get(path) == sig, "stale or unrelated input " + path)


def natural(v):
    check(type(v) is int and v >= 0, "invalid record count")
    return v


def numbers(r37, r38, k):
    # X and XY may share an identical mapping dictionary. Count only this key.
    compare_sources(r38, r37["_pair"])
    m = r38["qc"]["mapping"][k]
    c = m["counts"]
    rejected = Counter({reason: natural(n) for reason, n in m["rejected"].items()})
    n, kept = natural(c["input"]), natural(c["kept"])
    check(n == r37["qc"]["rows"][k], "GRCh37 input count differs")
    check(kept == r38["qc"]["rows"][k], "GRCh38 output count differs")
    check(n == kept + sum(rejected.values()), "input != kept + rejected")
    check(kept or k == "XY", "empty non-PAR output")
    e = {tag: natural(c.get(tag, 0)) for tag in EVENTS}
    check(e["swap_ref"] + e["added_ref"] <= kept and all(v <= kept for v in e.values()),
          "impossible mapping event counts")
    return Counter(input=n, kept=kept, rejected=n-kept, **e), rejected


def show(k, status, row=None, reasons=None):
    if row is None:
        fields = ["NA"] * (5 + len(EVENTS))
    else:
        n = row["input"]
        pct = format(100 * row["kept"] / n, ".5f") if n else "NA"
        why = ",".join("%s=%d" % item for item in reasons.most_common()) or "-"
        fields = [n, row["kept"], row["rejected"], pct, *(row[t] for t in EVENTS), why]
    print(k, status, *fields, sep="\t")


def detail38(r38, k, expected):
    """Stream the signed GRCh37-coordinate rejection table and recompute its reason counts."""
    logs = [p for p in r38["_files"] if p.name == stem(k) + ".rejected.tsv.gz"]
    check(len(logs) == 1, "expected a signed GRCh38 rejection log")
    counts = Counter()
    with gzip.open(logs[0], "rt") as stream:
        check(stream.readline().split() == ["CHROM37","POS37","REF37","ALT37","REASON"], "bad rejection header")
        for line in stream:
            c, pos, ref, alt, reason = line.rstrip("\r\n").split("\t")
            pos = int(pos)
            check(chrom(c) == ("X" if k == "XY" else k) and pos > 0 and ref and alt and reason,
                  "wrong or invalid rejection record")
            if k in ("X","XY"):
                is_par = (60001 <= pos <= 2699520 or 154931044 <= pos <= 155260560)
                check(is_par == (k=="XY"), "X/PAR rejection in wrong split")
            counts[reason] += 1
    check(counts == Counter({why:n for why,n in expected.items() if n}), "reject log differs from receipt")
    st = logs[0].stat()
    check([str(logs[0]),st.st_size,st.st_mtime_ns] in r38["outputs"], "rejection log changed while reading")


def detail37(r37, k):
    """Optional scan of the duplicate log only. No VCF decompression."""
    expected = r37["qc"]["duplicates"][k]["TOTAL"]
    calls = Counter()
    logs = [p for p in r37["_files"] if p.name == stem(k) + ".duplicates.tsv.gz"]
    check(len(logs) == 1, "no signed duplicate log for --detail37")
    with gzip.open(logs[0], "rt") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        def key(r):
            return r["PART"], r["SAMPLE"], r["POS"], r["REF"], r["GROUP_ALT"]
        for (part, sample, pos, ref, alt), records in itertools.groupby(rows, key=key):
            group = list(records)
            check(k == part and len(group) == int(group[0]["GROUP_SIZE"]), "bad detail group")
            if len(group) < 2:
                continue
            calls["duplicate_groups"] += 1
            calls["duplicate_rows"] += len(group)
            calls["collapsed_rows"] += len(group)-1
            if any(r["ACTION"] == "MASK_CONFLICT" for r in group):
                calls["gt_conflicts"] += 1
            elif not any(c.isdigit() for r in group for c in r["GT"]):
                calls["all_missing"] += 1
                report("ALL_MISSING", "chr"+k, pos, sample, ref, alt)
            else:
                calls["gt_agree"] += 1
                if any("." in r["GT"] for r in group):
                    calls["agree_with_missing_alleles"] += 1
    for field in ("duplicate_groups", "duplicate_rows", "collapsed_rows", "gt_conflicts",
                  "all_missing", "gt_agree"):
        check(calls[field] == expected[field], "detail count mismatch " + field)
    return calls


def whole_counts(parts):
    by_chrom = Counter()
    for k, n in parts.items():
        by_chrom["X" if k == "XY" else k] += n
    return dict(by_chrom)


def files_only(a):
    """Report structural checks separately from GRCh37 -> GRCh38 provenance."""
    root = a.vcf38 or VCF38
    check(root.is_dir(), "missing directory " + str(root))
    good, errors = {}, 0
    print("PART", "VCF38_STATUS", "INDEX_RECORDS", sep="\t")
    for k in a.parts + (["whole"] if a.include_whole else []):
        vcf = root / (stem(k) + ".vcf.gz")
        if not vcf.exists():
            print(k, "NO_VCF", "NA", sep="\t")
            continue
        try:
            idx, counts = inspect_vcf(vcf, k, 38)
            if k == "whole" and len(good) == len(PARTS):
                check(whole_counts(good) == counts, "whole index differs from the 24 part indices")
            good[k] = sum(counts.values())
            print(k, "OK_"+idx.suffix[1:].upper(), good[k], sep="\t")
        except ERRORS as exc:
            report("ERROR", vcf, str(exc))
            print(k, "ERROR", "NA", sep="\t")
            errors += 1
    n = sum(k in good for k in a.parts)
    whole = ("OK" if "whole" in good else "UNVERIFIED") if a.include_whole else "NOT_REQUESTED"
    report("FILES_ONLY", "checked=%d/%d" % (n, len(a.parts)), "whole="+whole,
           "errors=%d" % errors, "Receipt and mapping counts not tested.")
    if errors or (not good and not a.final):
        return 1
    return 2 if a.final and len(good) != len(a.parts) + int(a.include_whole) else 0


def verify_lift(qc, output, parts):
    """Check this worker's products, including all splits for the whole panel."""
    if parts == ["whole"]:
        check(main(["--qc", str(qc), "--vcf38", str(output), "--final"]) == 0,
              "Whole-panel lift QC failed")
        return
    for k in parts:
        old = receipt(qc, 37, k)
        new = receipt(qc, 38, k, output)
        check(old is not None and new is not None, f"Missing lift receipts for chr{k}")
        counts, reasons = numbers(old, new, k)
        show(k, "OK", counts, reasons)


def main(argv=None):
    p = argparse.ArgumentParser(allow_abbrev=False, description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    location = p.add_mutually_exclusive_group()
    location.add_argument("--runtime", "--dir-runtime", type=Path, help="GU run directory containing qc/")
    location.add_argument("--qc", type=Path, default=QC, help="directory containing 37/ and 38/")
    p.add_argument("--chr", "--chromosomes", default="autosome,X,XY")
    p.add_argument("--whole", type=str.upper, choices=("TRUE","FALSE"), help="default TRUE for a full selection")
    p.add_argument("--dir-in", type=Path, help="require GRCh37 splits under this directory")
    p.add_argument("--vcf38", "--dir-out", "--dir-out-archaic", "--dir-out-lift-gen", type=Path, help="GRCh38 VCF directory, default " + str(VCF38))
    p.add_argument("--final", action="store_true", help="require all selected partitions and the requested whole panel")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--detail37", action="store_true", help="also verify the optional GRCh37 duplicate logs")
    mode.add_argument("--files-only", action="store_true", help="check GRCh38 VCF headers, EOF and index counts without JSON")
    p.add_argument("--deep", action="store_true", help="also read the GRCh38 rejected tables and recount reasons")
    p.add_argument("--diagnose", action="store_true", help="show receipt filenames for chr1 and whole")
    a = p.parse_args(argv)
    a.parts = select(a.chr)
    full = set(a.parts) == set(PARTS)
    if a.whole == "TRUE" and not full:
        p.error("--whole TRUE requires all 24 partitions")
    a.include_whole = full and a.whole != "FALSE"
    if a.runtime is not None:
        a.qc = a.runtime / "qc"
    if a.files_only:
        if a.dir_in is not None or a.deep:
            p.error("--files-only cannot verify --dir-in or --deep")
        return files_only(a)
    if not a.qc.is_dir():
        p.error("missing " + str(a.qc) + ". For VCF checks without receipts use --files-only")
    if a.qc == QC and a.vcf38 is None and a.runtime is None:
        a.vcf38 = VCF38
    total, reasons, details = Counter(), Counter(), Counter()
    good, valid38 = {}, {}
    errors = []
    scanned = 0

    def read(build, k):
        path = a.qc / str(build) / (stem(k) + ".json")
        try:
            if a.diagnose and k in ("1", "whole"):
                data = json.loads(path.read_text()) if path.is_file() else {}
                report("DIAG", path, data.get("outputs", "ABSENT"))
            return receipt(a.qc, build, k, a.vcf38 if build == 38 else a.dir_in)
        except ERRORS as exc:
            errors.append(path)
            report("ERROR", path, str(exc))
            return None

    print("PART", "STATUS", "INPUT37", "KEPT38", "REJECTED", "KEPT_PCT",
          *[t.upper() for t in EVENTS], "REASONS", sep="\t")
    for k in a.parts:
        before = len(errors)
        old = read(37, k)
        new = read(38, k)
        if new is not None:
            valid38[k] = new
        if old is not None and a.detail37:
            try:
                details.update(detail37(old, k))
                scanned += 1
            except ERRORS as exc:
                report("ERROR", "GRCh37", stem(k), "--detail37", str(exc))
                errors.append(k)
        if old is None or new is None:
            missing = "NO_RECEIPT_37" if old is None else "NO_RECEIPT_38"
            if old is None and new is None:
                missing = "NO_RECEIPT_37_38"
            if old is None and len(errors) == before:
                errors.append(k)
                report("ERROR", a.qc / "37" / (stem(k)+".json"), "missing GRCh37 receipt")
            show(k, "ERROR" if len(errors) > before else missing)
            continue
        try:
            counts, why = numbers(old, new, k)
            if a.deep:
                detail38(new, k, why)
            if len(errors) != before:
                show(k, "DETAIL37_ERROR")
                continue
            good[k] = new
            total.update(counts)
            reasons.update(why)
            show(k, "OK", counts, why)
        except ERRORS as exc:
            errors.append(k)
            report("ERROR", "GRCh37 -> GRCh38", stem(k), str(exc))
            show(k, "ERROR")
    if a.detail37:
        report("GRCh37_DETAIL", "%d/%d" % (scanned, len(a.parts)), json.dumps(details, sort_keys=True))

    before = len(errors)
    r = read(38, "whole") if a.include_whole else None
    if not a.include_whole:
        whole = "NOT_REQUESTED"
    elif r is None:
        whole = "ERROR" if len(errors) > before else "NO_RECEIPT"
    else:
        try:
            check(len(valid38) == len(PARTS), "whole panel present without all valid GRCh38 partitions")
            expected = {k: valid38[k]["qc"]["rows"][k] for k in PARTS}
            check(r["qc"]["total"] == sum(expected.values()), "whole GRCh38 total mismatch")
            check(r["qc"]["rows"] == expected, "whole GRCh38 partition counts differ")
            check(r["_counts"] == whole_counts(expected), "whole VCF index and split counts differ")
            compare_sources(r, {p: info for v in valid38.values() for p, info in v["_pair"].items()})
            whole = "OK"
        except ERRORS as exc:
            errors.append("whole")
            whole = "ERROR"
            report("ERROR", a.qc / "38/archaic.json", str(exc))
    state = "ERROR" if errors else ("COMPLETE" if len(good) == len(a.parts) and whole in ("OK", "NOT_REQUESTED") else "INCOMPLETE")
    show("VERIFIED_ONLY", state, total if good else None, reasons)
    report("GRCh38", state, "verified=%d/%d" % (len(good), len(a.parts)), "whole="+whole,
           "errors=%d" % len(errors), "valid38=%d/%d" % (len(valid38), len(a.parts)))
    if errors:
        return 1
    return 2 if a.final and state != "COMPLETE" else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except ERRORS as exc:
        report("ERROR", str(exc))
        sys.exit(1)
