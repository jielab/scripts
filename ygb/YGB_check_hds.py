#!/usr/bin/env python3
"""Read-only YGB audit for published biallelic autosomes, X or XY.

Use the ygb-impute Python and PLINK 2 from the same environment.
    python YGB_check_hds.py --chr 10 --links-only
    python YGB_check_hds.py --chr 10
    python YGB_check_hds.py --chr 10 --validate
The optional --validate reads the entire PGEN. No BCF is scanned in full.
The HDS result is a sample check, not a release or deletion authorization.
It tests preservation of the ordered pair, not biological phasing accuracy.
Only aggregate metrics are printed. All PLINK outputs use a private temp dir.
"""
import argparse
from collections import Counter
from itertools import islice, zip_longest
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory


def require(ok, message):
    if not ok:
        raise ValueError(message)


def stamp(p):
    st = p.stat()
    return [str(p.resolve()), st.st_size, st.st_mtime_ns]


def audit_paths(prefix):
    name = prefix.name
    manifest = prefix.parent / ".chm-imputation.json"
    owner = None
    if manifest.is_file():
        owner = json.loads(manifest.read_text()).get("chromosomes", {}).get(name)
    print("PLAN", owner or "not recorded")
    plan = Path(owner) if owner else None
    if plan:
        receipt = plan / (name + ".published.json")
        if receipt.is_file():
            products = json.loads(receipt.read_text())
            good = all(Path(p).is_file() and stamp(Path(p)) == value
                       for p, value in products.items())
            print("RECEIPT stamps_match=%s bcf_recorded=%s csi_recorded=%s" %
                  (bool(products) and good, str(prefix)+".bcf" in products,
                   str(prefix)+".bcf.csi" in products))
        else:
            print("RECEIPT unavailable")
        for folder in ("workflow.chr", "workflow.parallel"):
            script = plan / folder / "f/imputation.py"
            if script.is_file():
                code = script.read_text()
                print("WORKER", script, "dosage=HDS_in_source=%s" % ("dosage=HDS" in code))
        log = plan / (name + ".finished") / (name + ".log")
        if log.is_file():
            with log.open(errors="replace") as f:
                print("IMPORT_LOG", next(f, "").strip())
                for line in f:
                    if line.strip().startswith(("--bcf ", "--dosage-erase-threshold ", "--hard-call-threshold ")):
                        print(" ", line.strip())
    for ext in (".bcf", ".bcf.csi", ".pgen"):
        file = prefix.with_suffix(ext)
        if not file.exists():
            print("MISSING", file)
            continue
        st = file.stat()
        print(file, "device:inode=%d:%d nlink=%d GB=%.3f" %
              (st.st_dev, st.st_ino, st.st_nlink, st.st_size/1e9))
        accounted = 1
        if plan:
            src = plan / (name + ".finished") / file.name
            if src.is_symlink():
                print("  symlink", src, "->", os.readlink(src))
            elif src.is_file() and not os.path.samestat(file.parent.stat(), src.parent.stat()):
                if src.samefile(file):
                    print("  hardlink", src)
                    accounted += 1
                else:
                    print("  separate file", src)
        if st.st_nlink > accounted:
            print("  unresolved additional hard links:", st.st_nlink - accounted)
    print("No files in the release or plan will be changed.")


def run_plink(exe, tmp, label, options, threads):
    cmd = [exe, *options, "--threads", str(threads), "--memory", "4096", "--out", str(tmp/label)]
    proc = subprocess.run(cmd, cwd=tmp, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode:
        raise RuntimeError("PLINK 2 %s failed\n%s" % (label, proc.stdout[-1400:]))
    return proc.stdout


def select_samples(prefix, vf, tmp, n):
    # Relabel only the temporary PSAM, so a repeated IID or redacted row can
    # never be silently matched by a truncated FID_IID. Check all rows first.
    names = list(vf.header.samples)
    require(names, "BCF has no samples")
    total = len(names)
    k = min(total, n)
    rows = [((2*i+1)*total)//(2*k)+1 for i in range(k)]
    sid = [names[i-1] for i in rows]
    codes = ["r%d" % i for i in rows]
    ploidy = []
    picked = set(rows)
    with prefix.with_suffix(".samples.tsv").open() as s, prefix.with_suffix(".psam").open() as p, \
            (tmp/"rows.psam").open("w") as out:
        header = next(s).strip().split()
        col = header.index("BCF_SAMPLE")
        rowcol = header.index("PSAM_ROW")
        cols = next(x for x in p if x.strip() and not x.startswith("##")).lstrip("#").split()
        iidcol = cols.index("IID")
        ps = (x for x in p if x.strip())
        sexcol = cols.index("SEX") if "SEX" in cols else None
        print("#IID\tSEX", file=out)
        direct = internal = True
        for i, (sample, mapping, person) in enumerate(zip_longest(names, s, ps), 1):
            require(None not in (sample, mapping, person), "Inconsistent sample counts")
            fields = mapping.rstrip().split("\t")
            require(int(fields[rowcol]) == i and fields[col] == sample, "BCF mapping mismatch at row %d" % i)
            direct &= sample == person.split()[iidcol]
            source = int(fields[header.index("SOURCE_PSAM_ROW")])
            internal &= sample == ("s%d" % source)
            sex = person.split()[sexcol].upper() if sexcol is not None else "0"
            sex = {"M":"1","MALE":"1","F":"2","FEMALE":"2"}.get(sex, sex)
            if sex not in ("1", "2"):
                sex = "0"
            if i in picked:
                ploidy.append(1 if prefix.name=="chrX" and sex=="1" else 2)
            print("r%d\t%s" % (i, sex), file=out)
    require(direct or internal, "BCF labels agree with neither PSAM IID nor the full internal row mapping")
    print("SAMPLES total=%d selected=%d mapping=%s" % (total, k, "IID" if direct else "internal-row"))
    (tmp/"keep").write_text("#IID\n" + "\n".join(codes)+"\n")
    vf.subset_samples(sid)
    require(list(vf.header.samples) == sid, "Order changed after BCF subsetting")
    return sid, codes, ploidy


def choose_windows(path, windows):
    # A few adjacent sites per window amortize CSI seeks in a very wide BCF.
    # Sample by PVAR byte offset, then enrich for common and rarer polymorphisms.
    size = path.stat().st_size
    seen = set()
    groups = []
    with path.open("rb") as src:
        for j in range(windows):
            if size > windows * 65536:
                src.seek((2*j+1)*size//(2*windows))
                src.readline()
            else:
                src.seek(0)
            pools = [[], [], [], []]
            for line in islice(src, 128 if size > windows * 65536 else 4096):
                if line.startswith(b"#"):
                    continue
                fields = line.decode().strip().split("\t")
                ch, pos, vid, ref, alt = fields[:5]
                if vid in seen or alt == "." or "," in alt:
                    continue
                af = re.search(r"(?:^|;)AF=([^;]+)", fields[5] if len(fields)>5 else "")
                if af and af.group(1) != ".":
                    freq = float(af.group(1))
                    maf = min(freq, 1-freq)
                    group = 0 if maf >= .05 else 1 if maf >= .005 else 2 if maf > 0 else 3
                else:
                    group = 3
                pools[group].append((int(pos), vid, ref, alt))
            take = [x for pool in pools[:3] for x in pool[:2]]
            for pool in pools:
                for row in pool:
                    if len(take) >= 6:
                        break
                    if row not in take:
                        take.append(row)
            if take:
                groups.append(sorted(take))
                seen.update(x[1] for x in take)
            if size <= windows*65536:
                break
    require(groups, "No sites selected from PVAR")
    return groups


def hds(sample, n):
    h = sample.get("HDS")
    if h is None or all(x is None for x in h):
        return None
    require(len(h) == n and all(x is not None and math.isfinite(x) and 0 <= x <= 1 for x in h),
            "Expected finite HDS values matching ploidy in [0,1] or a fully missing call")
    return h


def compare(a, b, c, tol, n):
    x, y = hds(a, n), hds(b, n)
    c["pairs"] += 1
    if x is None or y is None:
        c["missing_both" if x is y else "missing_mismatch"] += 1
    else:
        c["compared"] += 1
        c["haploid"] += int(n == 1)
        err = max(abs(v-w) for v,w in zip(x,y))
        c["max_abs_HDS"] = max(c["max_abs_HDS"], err)
        c["max_abs_sum"] = max(c["max_abs_sum"], abs(sum(x)-sum(y)))
        c["over_tolerance"] += int(err > tol)
        if n == 2 and abs(x[0]-x[1]) > .1:
            c["direction_informative"] += 1
            c["direction_bad"] += int((x[0]-x[1])*(y[0]-y[1]) <= 0)
            if any(.001 < v < .999 for v in x):
                c["fractional_informative"] += 1
        if n == 2 and min(x) <= .01 and max(x) >= .99:
            c["confident_het"] += 1
            expected = (int(x[0]>.5), int(x[1]>.5))
            c["confident_GT_bad"] += int(not b.phased or b.get("GT") != expected)
        ds = a.get("DS")
        if isinstance(ds, tuple):
            ds = ds[0] if ds else None
        if ds is not None and math.isfinite(ds):
            c["max_abs_source_DS_vs_HDS_sum"] = max(c["max_abs_source_DS_vs_HDS_sum"], abs(ds-sum(x)))
            c["max_abs_source_DS_vs_export"] = max(c["max_abs_source_DS_vs_export"], abs(ds-sum(y)))
    gt1, gt2 = a.get("GT"), b.get("GT")
    if gt1 and None not in gt1:
        c["source_GT_called"] += 1
        if not gt2 or None in gt2:
            c["GT_to_missing"] += 1
        elif sorted(gt1) != sorted(gt2):
            c["GT_changed_unordered"] += 1
        elif gt1 in ((0,1),(1,0)) and a.phased:
            c["source_het_unphased_in_export"] += int(not b.phased)
            c["source_het_swapped_in_export"] += int(b.phased and gt1 != gt2)
    elif gt2 and None not in gt2:
        c["missing_to_GT"] += 1


def check_pvar(prefix, chrom):
    import gzip
    count = 0
    with prefix.with_suffix(".pvar").open("rb") as src, gzip.open(prefix.with_suffix(".info.tsv.gz"), "rb") as tab:
        head = next(tab).rstrip().split(b"\t")
        require(head[:8] == b"#CHROM POS ID REF ALT INFO AF NHAP".split() and len(head)>8,
                "Incorrect INFO table header")
        order = None
        for line in src:
            if line.startswith(b"##ygb_info_order="):
                order = line.rstrip().split(b"=", 1)[1].split(b",")
            if line.startswith(b"#CHROM"):
                require(line.split() == b"#CHROM POS ID REF ALT INFO".split(), "Unexpected PVAR columns")
                break
        require(order and [b"IMP5_"+x for x in order] == head[8:], "PVAR and INFO batch labels disagree")
        prev = 0
        ch = chrom.encode()
        for count, (p, t) in enumerate(zip_longest(src, tab), 1):
            if not p or not t:
                raise ValueError("Different PVAR and INFO row counts")
            a = t.rstrip().split(b"\t")
            if len(a) != len(head) or a[0] != ch or int(a[1]) <= prev:
                raise ValueError("Incorrect chromosome, order or field count at row %d" % count)
            prev = int(a[1])
            # Exact canonical annotation written by impute_info.check_values().
            expected = (b"\t".join(a[:5])+b"\tINFO="+a[5]+b";AF="+a[6]+b";NHAP="+a[7]+
                        b";IMP5_BATCH="+b",".join(a[8:]))
            if p.rstrip() != expected:
                raise ValueError("PVAR vs INFO mismatch at row %d" % count)
    require(count, "No PVAR records")
    print("PVAR_INFO=PASS rows=%d batches=%d all four tags and site columns checked" % (count, len(order)))


def report(c, tol, chrom):
    for k in ("pairs", "compared", "haploid", "missing_both", "missing_mismatch",
              "direction_informative", "fractional_informative", "direction_bad",
              "max_abs_HDS", "max_abs_sum", "over_tolerance", "confident_het", "confident_GT_bad",
              "max_abs_source_DS_vs_HDS_sum", "max_abs_source_DS_vs_export",
              "source_GT_called", "GT_to_missing", "missing_to_GT", "GT_changed_unordered",
              "source_het_unphased_in_export", "source_het_swapped_in_export"):
        print("  %s=%s" % (k, format(c[k], ".8g") if isinstance(c[k], float) else c[k]))
    if c["missing_mismatch"] or c["direction_bad"] or c["over_tolerance"]:
        result = "FAIL"
    elif not c["fractional_informative"] or (chrom=="X" and not c["haploid"]):
        result = "INCONCLUSIVE"
    else:
        result = "PASS"
    print("HDS_SAMPLE=%s tolerance=%g" % (result, tol))
    gt = "FAIL" if c["confident_GT_bad"] else ("PASS" if c["confident_het"] else "INCONCLUSIVE")
    print("CONFIDENT_HET_PHASE="+gt)
    print("GT differences and original DS errors above are separate diagnostics. A pass is not lossless equivalence.")
    return 0 if result==gt=="PASS" else 1


def audit(a, prefix, tmp):
    import pysam
    local = Path(sys.executable).parent/"plink2"
    exe = a.plink2 or (str(local) if local.is_file() else shutil.which("plink2"))
    require(exe, "No plink2 found. Set --plink2 /absolute/path/to/plink2")
    exe = str(Path(exe).absolute())
    def plink(label, *opts):
        return run_plink(exe, tmp, label, list(opts), a.threads)
    info = plink("header", "--pgen", prefix.with_suffix(".pgen"), "--pgen-info")
    print(info.splitlines()[0])
    for line in info.splitlines():
        if line.startswith("  ") and not line.lstrip().startswith("--"):
            print(line)
    if a.validate:
        print("Running PLINK --validate on the entire PGEN ...", flush=True)
        plink("validate", "--pfile", prefix, "--validate")
        print("PGEN_VALIDATE=PASS")
    else:
        print("PGEN_VALIDATE=SKIPPED (use --validate to scan all PGEN records)")
    print("Comparing all PVAR rows with info.tsv.gz ...", flush=True)
    check_pvar(prefix, a.chr)
    groups = choose_windows(prefix.with_suffix(".pvar"), a.windows)
    sites = {vid:(pos,ref,alt) for g in groups for pos,vid,ref,alt in g}
    (tmp/"sites").write_text("\n".join(sites)+"\n")
    bcf = prefix.with_suffix(".bcf")
    require(prefix.with_suffix(".bcf.csi").is_file(), "BCF index not found")
    with pysam.VariantFile(str(bcf), threads=a.threads) as vf:
        contig = "X" if a.chr == "XY" else a.chr
        contig = "chr"+contig if "chr"+contig in vf.header.contigs else contig
        require(contig in vf.header.contigs, "Wrong BCF contig")
        print("BCF_FORMAT_HEADER="+",".join(vf.header.formats))
        sid, codes, ploidy = select_samples(prefix, vf, tmp, a.samples)
        print("SITES windows=%d sites=%d" % (len(groups), len(sites)), flush=True)
        plink("roundtrip", "--pgen", prefix.with_suffix(".pgen"), "--pvar", prefix.with_suffix(".pvar"),
              "--psam", tmp/"rows.psam", "--keep", tmp/"keep", "--extract", tmp/"sites",
              "--export", "bcf", "id-paste=iid", "vcf-dosage=HDS-force")
        # Read the small PLINK export via an open handle. Never build or replace an index.
        with (tmp/"roundtrip.bcf").open("rb") as raw, pysam.VariantFile(raw, "rb") as exported:
            require(list(exported.header.samples) == codes, "PLINK sample order differs")
            recs = {}
            for r in exported:
                require(r.id not in recs and r.contig.removeprefix("chr") == a.chr and
                        (r.pos, r.ref, *r.alts) == sites.get(r.id), "PGEN export variant mismatch")
                require("HDS" in r.format, "Export lacks HDS")
                recs[r.id] = r
            require(recs.keys() == sites.keys(), "PLINK export lacks selected variants")
            c = Counter()
            for window in groups:
                want = {row[1] for row in window}
                for r in vf.fetch(contig, window[0][0]-1, window[-1][0]):
                    if r.id not in want:
                        continue
                    require((r.pos, r.ref, *r.alts) == sites[r.id], "BCF allele or position mismatch")
                    require("HDS" in r.format and "GT" in r.format and "DS" in r.format,
                            "BCF site lacks HDS, GT or DS")
                    other = recs[r.id]
                    for i, j, n in zip(sid, codes, ploidy):
                        compare(r.samples[i], other.samples[j], c, a.tolerance, n)
                    want.remove(r.id)
                    if not want:
                        break
                require(not want, "BCF missing selected positions")
    require(c["pairs"] == len(sites)*len(codes), "Incorrect number of comparisons")
    return report(c, a.tolerance, a.chr)


def main():
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--chr", default="10", choices=[str(i) for i in range(1,23)]+["X","XY"])
    parser.add_argument("--dir-in", type=Path, default=Path("/work/sph-huangj/data/gen/ygb/38/imp"))
    parser.add_argument("--samples", type=int, default=1024, help="number of evenly spread PSAM rows")
    parser.add_argument("--windows", type=int, default=16, help="PVAR locations, up to 6 sites per location")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--tolerance", type=float, default=1e-4, help="absolute per-haplotype HDS error for this test")
    parser.add_argument("--validate", action="store_true", help="also scan all PGEN records using PLINK 2")
    parser.add_argument("--links-only", action="store_true", help="only inspect file paths, plan and links")
    parser.add_argument("--plink2", help="absolute path to PLINK 2")
    a = parser.parse_args()
    require(min(a.samples,a.windows,a.threads)>0 and 0<a.tolerance<.05, "Invalid audit options")
    prefix = a.dir_in.resolve(strict=True)/("chr"+a.chr)
    audit_paths(prefix)
    if a.links_only:
        return 0
    paths = [prefix.with_suffix(s) for s in (".pgen",".psam",".pvar",".info.tsv.gz",".samples.tsv",".bcf",".bcf.csi")]
    before = [stamp(p) for p in paths]
    with TemporaryDirectory(prefix="YGB_check_hds_") as folder:
        code = audit(a, prefix, Path(folder).resolve())
    require(before == [stamp(p) for p in paths], "Inputs changed during the test. Disregard the results.")
    print("AUDIT_COMPLETED", prefix.name)
    return code


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:
        print("AUDIT_ERROR:", str(exc), file=sys.stderr)
        sys.exit(2)
