"""Round-trip selected phased dosages with PLINK before retiring a merged YGB BCF.

Only the two ordered HDS values and high-confidence het phase must agree.
The original GT and standalone DS fields are not losslessly recoverable.
Do not change PLINK hardcall thresholds to force a match.
"""
from collections import Counter
import gzip
from itertools import islice, zip_longest
import math
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

import pysam


def require(ok, message):
    if not ok:
        raise ValueError(message)


def run_plink(tmp, label, options, threads):
    cmd = ["plink2", *options, "--threads", str(threads), "--memory", "4096", "--out", str(tmp/label)]
    proc = subprocess.run(cmd, cwd=tmp, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode:
        raise RuntimeError("PLINK 2 %s failed\n%s" % (label, proc.stdout[-1400:]))
    return proc.stdout


def select_samples(prefix, vf, tmp, n, expected):
    # Relabel only the temporary PSAM, so a repeated IID or redacted row can
    # never be silently matched by a truncated FID_IID. Check all rows first.
    names = list(vf.header.samples)
    require(len(names) == expected > 0, "Sample count differs from release QC")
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

    (tmp/"keep").write_text("#IID\n" + "\n".join(codes)+"\n")
    vf.subset_samples(sid)
    require(list(vf.header.samples) == sid, "Order changed after BCF subsetting")
    return sid, codes, ploidy


def choose_windows(path, windows):
    # A few adjacent sites per window amortize CSI seeks in a very wide BCF.
    # Sample by PVAR byte offset, then enrich for common and rarer polymorphisms.
    size = path.stat().st_size
    windows = min(windows, max(1, size // 65536))
    seen = set()
    groups = []
    with path.open("rb") as src:
        for j in range(windows):
            if windows > 1:
                src.seek((2*j+1)*size//(2*windows))
                src.readline()
            else:
                src.seek(0)
            pools = [[], [], [], []]
            for line in islice(src, 128 if windows > 1 else 4096):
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
            if windows == 1:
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
            if x is not None and n == 2:
                dist = abs(sum(x) - round(sum(x)))
                c["GT_to_missing_far_from_integer"] += int(dist > .1 + tol)
        elif sorted(gt1) != sorted(gt2):
            c["GT_changed_unordered"] += 1
        elif gt1 in ((0,1),(1,0)) and a.phased:
            c["source_het_unphased_in_export"] += int(not b.phased)
            c["source_het_swapped_in_export"] += int(b.phased and gt1 != gt2)
    elif gt2 and None not in gt2:
        c["missing_to_GT"] += 1


def check_pvar(prefix, chrom):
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
    return count


def check(prefix, qc, threads=4, validate=False):
    """Check all metadata and a spread of sites and samples. Never write to the release."""
    with TemporaryDirectory(prefix="ygb-hds-") as folder:
        return _audit(prefix, qc, Path(folder).resolve(), min(4, threads), validate)


def _audit(prefix, qc, tmp, threads, validate):
    chrom = prefix.name.removeprefix("chr")
    tol = 1e-4

    def plink(label, *opts):
        return run_plink(tmp, label, list(opts), threads)

    print(f"{prefix.name}: checking PGEN, PVAR, PSAM and ordered HDS", flush=True)
    info = plink("header", "--pgen", prefix.with_suffix(".pgen"), "--pgen-info")
    for key in ("samples", "variants"):
        match = re.search(rf"(?im)^ *{key}: +([0-9,]+)", info)
        require(match and int(match[1].replace(",", "")) == qc[key] > 0,
                f"{prefix.name}: PGEN {key} differs from verified QC")
    if validate:
        print(f"{prefix.name}: validating every PGEN record ...", flush=True)
        plink("validate", "--pfile", prefix, "--validate")
    require(check_pvar(prefix, chrom) == qc["variants"], "PVAR row count differs from verified QC")
    groups = choose_windows(prefix.with_suffix(".pvar"), 16)
    sites = {vid:(pos,ref,alt) for g in groups for pos,vid,ref,alt in g}
    (tmp/"sites").write_text("\n".join(sites)+"\n")
    bcf = prefix.with_suffix(".bcf")
    require(prefix.with_suffix(".bcf.csi").is_file(), "BCF index not found")
    with pysam.VariantFile(str(bcf), threads=threads) as vf:
        contig = "X" if chrom == "XY" else chrom
        contig = "chr"+contig if "chr"+contig in vf.header.contigs else contig
        require(contig in vf.header.contigs, "Wrong BCF contig")
        require(set(vf.header.formats) == {"GT", "DS", "HDS"},
                "Unexpected FORMAT fields: preserve the original BCF and inspect its header")
        sid, codes, ploidy = select_samples(prefix, vf, tmp, 1024, qc["samples"])

        plink("roundtrip", "--pgen", prefix.with_suffix(".pgen"), "--pvar", prefix.with_suffix(".pvar"),
              "--psam", tmp/"rows.psam", "--keep", tmp/"keep", "--extract", tmp/"sites",
              "--export", "bcf", "id-paste=iid", "vcf-dosage=HDS-force")
        # Read the small PLINK export via an open handle. Never build or replace an index.
        with (tmp/"roundtrip.bcf").open("rb") as raw, pysam.VariantFile(raw, "rb") as exported:
            require(list(exported.header.samples) == codes, "PLINK sample order differs")
            recs = {}
            for r in exported:
                require(r.id not in recs and r.contig.removeprefix("chr") == chrom and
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
                        compare(r.samples[i], other.samples[j], c, tol, n)
                    want.remove(r.id)
                    if not want:
                        break
                require(not want, "BCF missing selected positions")
    require(c["pairs"] == len(sites)*len(codes), "Incorrect number of comparisons")
    require(c["compared"] and not (c["missing_mismatch"] or c["direction_bad"] or
            c["over_tolerance"] or c["confident_GT_bad"]), f"HDS/phase mismatch: {dict(c)}")
    require(c["fractional_informative"] and c["confident_het"] and
            (chrom != "X" or c["haploid"]), "Insufficient informative haplotypes for this release")
    print(f"{prefix.name}: PVAR_INFO=PASS HDS_SAMPLE=PASS CONFIDENT_HET_PHASE=PASS "
          f"pairs={c['pairs']} max_abs_HDS={c['max_abs_HDS']:.6g} GT_to_missing={c['GT_to_missing']} "
          f"full_PGEN_validate={validate}", flush=True)
    return dict(tolerance=tol, plink=info.splitlines()[0], full_validate=validate,
                sites=len(sites), samples=len(codes), stats=dict(c))
