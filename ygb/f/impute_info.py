"""Preserve the native IMPUTE5 values and estimate pooled information from phased AP.

One small fixed-size row per variant per input batch. The temporary rows have
the GRCh38 order of result.bcf. No genotype text export or per-sample Python
loop. A missing native value keeps its place, including in mixed-ploidy chrX.
"""

# Impute info
import gzip
import hashlib
import json
import math
import struct
import subprocess
from array import array
from collections import Counter
from contextlib import ExitStack
from pathlib import Path

import pysam

ROW = struct.Struct("<If")
SCORES = "result.info.bin"
# Accumulate reference and alternative mass independently. This avoids losing
# the minority mass by subtracting a rounded float32 AC from N for AF near 1.
MOMENTS = ("YGB_A:1=sum(FMT/HDS),YGB_R:1=sum(1-FMT/HDS),"
           "YGB_U:1=sum(FMT/HDS*(1-FMT/HDS))")
INFO_HEADER = '##INFO=<ID=INFO,Number=1,Type=Float,Description="Pooled phased-AP information 1 - sum(q*(1-q))/(H*p*(1-p)). Missing for fixed or unobserved sites">'
AF_HEADER = '##INFO=<ID=AF,Number=A,Type=Float,Description="Mean nonmissing imputed haplotype ALT probability">'
NH_HEADER = '##INFO=<ID=NHAP,Number=1,Type=Integer,Description="Number of nonmissing imputed haplotype probabilities">'
BATCH_HEADER = '##INFO=<ID=IMP5_BATCH,Number=.,Type=Float,Description="Original IMPUTE5 INFO values in ygb_info_order, including missing values">'


def check_header(h):
    if "INFO" not in h.info or h.info["INFO"].type != "Float":
        raise ValueError("IMPUTE5 input lacks the Float INFO/INFO score. Cannot preserve native scores.")
    if {"YGB_A", "YGB_R", "YGB_U", "NHAP", "IMP5_BATCH"} & set(h.info):
        raise ValueError("IMPUTE5 input already has reserved pooled INFO tags")


class BatchScores:
    def __init__(self, folder):
        self.file = (folder / SCORES).open("wb")
        self.digest = hashlib.sha256()
        self.valid = self.missing = self.last = 0

    def add(self, rec):
        if rec.pos <= self.last:
            raise ValueError("Non-increasing batch INFO positions")
        self.last = rec.pos
        value = rec.info.get("INFO")
        if isinstance(value, tuple):
            if len(value) != 1:
                raise ValueError(f"Expected a scalar imputation score at {rec.id}")
            value = value[0]
        if value is None or math.isnan(value):
            value = math.nan
            self.missing += 1
        elif not math.isfinite(value):
            raise ValueError(f"Invalid IMPUTE5 score at {rec.id}")
        else:
            self.valid += 1
        data = ROW.pack(rec.pos, value)
        self.file.write(data)
        self.digest.update(data)

    def close(self, successful=True):
        self.file.close()
        if successful and not self.valid:
            raise ValueError(f"No numeric IMPUTE5 INFO scores in {self.file.name}. Refusing to merge.")
        return dict(native_info_valid=self.valid, native_info_missing=self.missing,
                    native_info_sha256=self.digest.hexdigest())


def labels(c, seg):
    return [b for s, b, _ in c["tasks"] if s == seg]


def prepared_dir(plan, c, seg):
    root = Path(c["prepare_root"]) / plan.name if c.get("prepare_root") else plan
    return root / seg / "prepared"


def inputs(plan, c, seg, directory):
    """Recover metadata once from a pre-upgrade batch, without rewriting the BCF."""
    files = []
    expected = json.loads((prepared_dir(plan, c, seg) / "qc.json").read_text())["retained_panel"]
    for batch in labels(c, seg):
        folder = plan / seg / batch
        qc = json.loads((folder / "qc.json").read_text())
        path = folder / SCORES
        if "native_info_sha256" not in qc:
            print(f"{seg}/{batch}: recovering legacy native INFO from result.bcf", flush=True)
            temp = directory / (batch + ".scores")
            temp.mkdir(exist_ok=True)
            with pysam.VariantFile(folder / "result.bcf", drop_samples=True) as src:
                check_header(src.header)
                writer = BatchScores(temp)
                try:
                    for rec in src:
                        writer.add(rec)
                except BaseException:
                    writer.close(False)
                    raise
                qc.update(writer.close())
            path = temp / SCORES
        if (not path.is_file() or path.stat().st_size != expected * ROW.size
                or not qc.get("native_info_valid")
                or qc["native_info_valid"] + qc["native_info_missing"] != expected):
            raise ValueError(f"Incomplete batch INFO at {path}. Batch BCF retained.")
        with path.open("rb") as f:
            check = hashlib.sha256()
            for chunk in iter(lambda: f.read(1 << 20), b""):
                check.update(chunk)
            digest = check.hexdigest()
        if digest != qc["native_info_sha256"]:
            raise ValueError(f"Corrupt batch INFO at {path}. Batch BCF retained.")
        files.append(path)
    if not files:
        raise ValueError(f"No sample batches for {seg}")
    return files


def scores(path, start, end):
    """Open a sorted range independently in each merge shard."""
    with path.open("rb") as f:
        lo, hi = 0, path.stat().st_size // ROW.size
        while lo < hi:
            mid = (lo + hi) // 2
            f.seek(mid * ROW.size)
            if ROW.unpack(f.read(ROW.size))[0] < start:
                lo = mid + 1
            else:
                hi = mid
        f.seek(lo * ROW.size)
        # Read bounded blocks instead of a Python read/unpack per batch per site.
        while data := f.read(8192 * ROW.size):
            if len(data) % ROW.size:
                raise ValueError(f"Truncated native INFO at {path}")
            for pos, score in ROW.iter_unpack(data):
                if pos > end:
                    return
                yield pos, None if math.isnan(score) else score


def pooled(alt, ref, uncertainty):
    """Diploid q1,q2 contribute two probabilities. Male non-PAR X contributes one."""
    if all(x is None for x in (alt, ref, uncertainty)):
        return None, None, 0
    if any(x is None or not math.isfinite(x) or x < 0 for x in (alt, ref, uncertainty)):
        raise ValueError(f"Invalid HDS moments: {alt}, {ref}, {uncertainty}")
    h = round(alt + ref)
    if abs(alt + ref - h) > 0.15:
        raise ValueError(f"Non-integral haplotype count: {alt + ref}")
    if not h:
        return None, None, 0
    p = alt / (alt + ref)
    if not alt or not ref:
        if uncertainty:
            raise ValueError("Nonzero uncertainty at a fixed site")
        return None, p, h
    value = 1 - uncertainty * (alt + ref) / (alt * ref)
    if not -1e-5 <= value <= 1:
        raise ValueError(f"Inconsistent HDS moments: {alt}, {ref}, {uncertainty}")
    return max(0., value), p, h


def check_plugin():
    """Detect incompatible bcftools plugins before scheduling any large merges."""
    vcf = ("##fileformat=VCFv4.2\n##contig=<ID=chrX,length=100>\n"
           '##FORMAT=<ID=HDS,Number=.,Type=Float,Description="Test">\n'
           "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n"
           "chrX\t5\t.\tA\tC\t.\t.\t.\tHDS\t0.25,0.75\t0.5\t.,.\n")
    probe = subprocess.run(["bcftools", "+fill-tags", "--no-version", "-Ov", "--", "-t", MOMENTS],
                           input=vcf, text=True, capture_output=True)
    if probe.returncode or not probe.stdout.strip():
        raise RuntimeError("bcftools +fill-tags failed the HDS check: " + probe.stderr.strip())
    tags = dict(kv.split("=", 1) for kv in probe.stdout.splitlines()[-1].split("\t")[7].split(";")
                if "=" in kv)
    if [float(tags.get(k,"nan")) for k in ("YGB_A", "YGB_R", "YGB_U")] != [1.5, 1.5, 0.625]:
        raise RuntimeError("bcftools +fill-tags failed the mixed-ploidy HDS test")
    print("bcftools +fill-tags: mixed-ploidy and missing HDS check OK", flush=True)


def render(value):
    return "." if value is None else format(value, ".9g")


def annotate(stdin, dest, raw, seg, level, threads, start, end):
    """Stream merged BCF. Verify and insert native values before compression."""
    table = Path(str(dest) + ".info.tsv.gz")
    with ExitStack() as stack:
        streams = [scores(path, start, end) for path in raw]
        for it in streams:
            stack.callback(it.close)
        src = stack.enter_context(pysam.VariantFile(stdin, "rb"))
        h = src.header
        if not {"INFO", "YGB_A", "YGB_R", "YGB_U"} <= set(h.info):
            raise ValueError("Missing native INFO or bcftools HDS summaries")
        if "AF" not in h.info:
            h.add_line(AF_HEADER)
        h.add_line(NH_HEADER)
        h.add_line(BATCH_HEADER)
        out = stack.enter_context(pysam.VariantFile(dest, f"wb{level}", header=h, threads=max(1, threads)))
        data = stack.enter_context(gzip.open(table, "wt", compresslevel=1))
        ch = "XY" if seg.startswith("PAR") else seg
        sources = tuple(zip(streams, raw))
        rows = []
        for rec in src:
            locus = rec.pos
            vals = []
            for it, path in sources:
                pos, val = next(it, (None, None))
                if pos != locus:
                    raise ValueError(f"Native INFO out of order at {rec.id} in {path}: {pos}")
                vals.append(val)
            info = rec.info
            score, freq, count = pooled(info.get("YGB_A"), info.get("YGB_R"), info.get("YGB_U"))
            for k in ("YGB_A", "YGB_R", "YGB_U"):
                if k in info:
                    del info[k]
            info["IMP5_BATCH"] = tuple(vals)
            info["INFO"] = score
            info["AF"] = (freq,)
            info["NHAP"] = count
            out.write(rec)
            # 9 significant digits round-trip all finite binary32 BCF values.
            rows.append("\t".join([ch, str(locus), rec.id, rec.ref, rec.alts[0],
                                  render(info["INFO"]), render(info["AF"][0]), str(count),
                                  *map(render, vals)]) + "\n")
            if len(rows) == 1024:
                data.write("".join(rows))
                rows.clear()
        if rows:
            data.write("".join(rows))
        if any(next(it, None) is not None for it in streams):
            raise ValueError(f"Merged shard lacks native INFO records at {seg}:{start}-{end}")
    return table


def check_values(plink, row):
    """Compare the BCF tags read back by PLINK with the independent 9-digit table."""
    tags = dict(x.split("=", 1) for x in plink.split(";") if "=" in x)
    if not {"INFO", "AF", "NHAP", "IMP5_BATCH"} <= tags.keys():
        raise ValueError(f"PLINK import lost imputation metadata at {row[2]}")
    observed = [tags["INFO"], tags["AF"], tags["NHAP"], *tags["IMP5_BATCH"].split(",")]
    if len(observed) != len(row) - 5:
        raise ValueError(f"Lost a batch score at {row[2]}")
    for a, b in zip(observed, row[5:]):
        if a != b and (a == "." or b == "." or not math.isclose(float(a), float(b), rel_tol=6e-6)):
            raise ValueError(f"BCF/PVAR INFO mismatch at {row[2]}: {a} vs {b}")
    return f"INFO={row[5]};AF={row[6]};NHAP={row[7]};IMP5_BATCH=" + ",".join(row[8:])


# Output order and phased batch projection.



def write_order(folder, positions):
    # One integer per panel site. Native order may cross a GRCh38 window boundary.
    order = array("I", sorted(positions))
    with (folder / "grch38.u32").open("wb") as f:
        order.tofile(f)


def projected_header(header, folder, chrom, length):
    # Preserve the FORMAT/INFO dictionaries via HTSlib translation, even if the
    # IMPUTE5 header lists contigs other than the chromosome being processed.
    path = folder / "projected.header.vcf"
    with path.open("w") as f:
        for line in str(header).splitlines():
            if line.startswith(("##contig=", "##reference=", "##assembly=")):
                continue
            if line.startswith("#CHROM"):
                print(f"##contig=<ID={chrom},length={length}>", file=f)
                print("##reference=GRCh38", file=f)
            print(line, file=f)
    with pysam.VariantFile(path) as vf:
        result = vf.header.copy()
    path.unlink()
    return result


class OrderedBatch:
    """Keep only displaced records. For long jumps, revisit the native BCF by offset."""

    def __init__(self, plan, ready, out, chrom, ids, c):
        positions = array("I")
        with (ready / "grch38.u32").open("rb") as f:
            positions.frombytes(f.read())
        self.order = iter(positions)
        self.want = next(self.order)
        self.out, self.chrom, self.ids = out, chrom, ids
        self.length = int((plan / "grch38.bcf.fai").read_text().split()[1])
        self.threads = c["threads"]
        self.level = c.get("bcf_level", 1)
        self.read_threads = min(4, max(1, self.threads // 4))
        # Conservative upper bound for retained GT + DS + AP + record overhead.
        budget = min(1024**3, c["memory_gb"] * 1024**3 // 8)
        self.limit = max(1, budget // (4096 + 48 * len(ids)))
        self.scoring = BatchScores(out)
        self.dst = self.reader = self.current = None
        self.pending, self.on_disk = {}, Counter()
        self.buffered = self.displaced = self.revisited = self.peak = self.count = 0

    def __enter__(self):
        return self

    def __exit__(self, typ, value, tb):
        try:
            if self.reader is not None:
                self.reader.close()
            if self.dst is not None:
                self.dst.close()
        finally:
            self.score_qc = self.scoring.close(typ is None and self.count > 0)
            if typ is None and (self.want is not None or self.pending or not self.count):
                raise ValueError("Incomplete GRCh38 order or empty IMPUTE5 output")

    def emit(self, rec):
        if rec.pos != self.want or rec.contig != self.chrom:
            raise ValueError("GRCh38 row order or contig mismatch")
        rec.translate(self.dst.header)
        self.scoring.add(rec)
        self.dst.write(rec)
        self.count += 1
        self.want = next(self.order, None)

    def recover(self, item):
        if not isinstance(item, tuple):
            self.buffered -= 1
            return item
        path, offset, native_pos = item
        if self.current != path:
            if self.reader is not None:
                self.reader.close()
            self.reader = pysam.VariantFile(path)
            self.current = path
        if self.reader.tell() != offset:
            self.reader.seek(offset)
        rec = next(self.reader)
        if rec.pos != native_pos or rec.contig != self.chrom:
            raise ValueError(f"Unexpected IMPUTE5 record at {path}:{offset}")
        self.on_disk[path] -= 1
        rec.pos = self.want
        rec.id = f"{self.chrom}:{self.want}:{rec.ref}:{rec.alts[0]}"
        return rec

    def add(self, native, expected):
        with pysam.VariantFile(native, threads=self.read_threads) as src:
            check_header(src.header)
            if list(src.header.samples) != self.ids or not {"GT", "AP", "DS"} <= set(src.header.formats):
                raise ValueError(f"Unexpected IMPUTE5 samples/FORMAT: {native}")
            if self.dst is None:
                header = projected_header(src.header, self.out, self.chrom, self.length)
                self.dst = pysam.VariantFile(
                    self.out / "result.bcf",
                    f"wb{self.level}",
                    header=header,
                    threads=max(1, self.threads - self.read_threads),
                )
            while True:
                # The offset before decoding is needed only when memory is full.
                offset = src.tell() if self.buffered >= self.limit else None
                rec = next(src, None)
                if rec is None:
                    break
                r = next(expected, None)
                if r is None or (r.contig, r.pos, r.alleles) != (rec.contig, rec.pos, rec.alleles):
                    raise ValueError(f"IMPUTE5 output disagrees with reference {self.chrom}:{rec.pos}")
                pos = int(r.id.split("@", 1)[0])
                if self.want is None or pos < self.want or pos in self.pending:
                    raise ValueError(f"Unexpected or duplicate projected site {self.chrom}:{pos}")
                if pos != self.want and offset is not None:
                    self.pending[pos] = (native, offset, rec.pos)
                    self.on_disk[native] += 1
                    self.revisited += 1
                else:
                    rec.pos = pos
                    rec.id = f"{self.chrom}:{pos}:{rec.ref}:{rec.alts[0]}"
                    if pos == self.want:
                        self.emit(rec)
                        while self.want in self.pending:
                            self.emit(self.recover(self.pending.pop(self.want)))
                        continue
                    self.pending[pos] = rec
                    self.buffered += 1
                self.displaced += 1
                self.peak = max(self.peak, len(self.pending))
            if next(expected, None) is not None:
                raise ValueError("Incomplete IMPUTE5 core")
        # Keep a native file only while its nonlocal records are still needed.
        for path in [native, *list(self.on_disk)]:
            if not self.on_disk.get(path, 0):
                if self.current == path:
                    self.reader.close()
                    self.current = self.reader = None
                path.unlink(missing_ok=True)
                Path(str(path) + ".csi").unlink(missing_ok=True)
                self.on_disk.pop(path, None)


# Check native coordinates before submitting jobs. Downloads require an explicit login-node command.
import os
import tempfile
import urllib.request

from project import PAR

PANEL = "1KGP.CHM13v2.0.whole_genome.recalibrated.snp_indel.pass.phased.native_maps.biallelic.2504.bcf.gz"
REV = "fa5ccb118a4543d8e67ad3d3ea1b9b0d448b12e8"
BASE = (f"https://raw.githubusercontent.com/JosephLalli/phasing_T2T/{REV}/"
        "resources/recombination_maps/t2t_native_scaled_maps/")
# Author's Git blob identifiers at REV. Validate every download before installation.
BLOBS = {
    "1": "c3a2a73b721441b828d235c53e869bb64e0209a1",
    "2": "fc3215ad04edba6fe2d214ac8a91c73d1ec5ddc1",
    "3": "520efd8bf2e0ef4f14c03e6bbc1b3b09a58837bc",
    "4": "50696344d8ca1adc47a5bb2599d7cfb54a84f409",
    "5": "9cd80ce80e39aea4b985bbaa46f919fc980ffb75",
    "6": "371a1f21d265f983666adce5f8f4b85facfd6e86",
    "7": "f650803674225c384c56ff67efe7a15b91961d26",
    "8": "83fae75fb3b7628111f1b824c3f5acb3f2e81c4a",
    "9": "c0f74754640d52bc89c32ab59fa50fe41192a356",
    "10": "d7d3847bea096b4fdcac284c732633b70e2bc792",
    "11": "cbea5ac0c4624c61266a3ddc7faa04ad0340bbb5",
    "12": "c32cc55201643eea4406714f718214877937708e",
    "13": "d504cfdc6e91dadef75c9b17602e7a5560284822",
    "14": "89206f7216470a6d1bd71cd7033301caf836b098",
    "15": "93c9ae0824b4f9d3e3015645629cbd8bc88802bc",
    "16": "1b04f40869694989fd77f52b4a2bda73d52b6ecc",
    "17": "82434f3505330f58dfe229df5a4ab101920c177e",
    "18": "75e16e33d6b344575370cb51198f625359a3364b",
    "19": "8c5f690d25395a95624ea9ff1f27af9e3e595b2f",
    "20": "cd719de6e1d7f2429f3f73733e916a27b9af94f2",
    "21": "0190494c5096648b86189f1cd482baccd408c762",
    "22": "42823df46a9eba28353ed18231e042da74ac08bc",
    "X": "0de4273f7b2bc49636418e3564a2b271a740e98c",
    "PAR1": "edff175fa40c84961ae123453819f0085b615576",
    "PAR2": "483f0b4035e57a876317ae727c0712ce46d84719",
}


def ready(p):
    return p.is_file() and p.stat().st_size > 0 and not Path(str(p) + ".aria2").exists()


def segments(ch):
    return ("PAR1", "PAR2") if ch == "XY" else (ch,)


def map_candidates(root, seg):
    filename = f"chr{seg}.t2t.scaled.gmap.gz"
    return [root / sub / filename for sub in (
        "recomb_maps/t2t_native_scaled_maps", "resources/recombination_maps/t2t_native_scaled_maps",
        "t2t_native_scaled_maps", "recomb_maps/chm13", "recomb_maps/t2t", "recomb_maps")]


def validate_map(path, seg):
    # Maps are position, rate, cumulative cM on the physical CHM13 chromosome.
    # The author's PAR2 map starts one bp before the 1-based PAR2 interval.
    with gzip.open(path, "rt") as src:
        header = src.readline().strip().split()
        if len(header) < 3 or header[0].lower() not in ("pos", "position", "position(bp)"):
            raise ValueError(f"{path}: not a native scaled recombination map")
        prev, cm, first = -1, -1e9, None
        n = 0
        for row in src:
            if not row.strip():
                continue
            fields = row.split()
            bp, val = int(fields[0]), float(fields[2])
            if bp < prev or not math.isfinite(val) or val + 1e-6 < cm:
                raise ValueError(f"Invalid map order at {path}:{n + 2}")
            if first is None:
                first = bp
            prev, cm = bp, val
            n += 1
    if n < 2 or first >= prev:
        raise ValueError(f"Incomplete map: {path}")
    if seg in ("PAR1", "PAR2"):
        lo, hi = PAR["hs1"][int(seg[-1]) - 1]
        if first < lo - 1 or prev > hi:
            raise ValueError(f"{path}: positions {first}..{prev} outside native {seg}")
    if seg == "X" and prev > PAR["hs1"][1][1]:
        raise ValueError(f"{path}: positions outside native chrX")


def install_map(path, seg):
    if os.environ.get("LSB_JOBID") or os.environ.get("LSB_JOBINDEX"):
        raise RuntimeError("Fetch missing maps on a login node, never in an LSF job.")
    path.parent.mkdir(parents=True, exist_ok=True)
    if os.path.lexists(path) or Path(str(path) + ".aria2").exists():
        raise FileExistsError(f"Preserving existing or incomplete map {path}")
    url = BASE + path.name
    print(f"Fetching native {seg} map from {url}", flush=True)
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        stage = Path(tmp) / path.name
        try:
            with urllib.request.urlopen(url, timeout=120) as reply:
                data = reply.read(128 * 1024 * 1024)
        except OSError as exc:
            raise RuntimeError(f"Map download failed: {url}: {exc}") from exc
        blob = hashlib.sha1(f"blob {len(data)}\0".encode() + data, usedforsecurity=False).hexdigest()
        if blob != BLOBS[seg]:
            raise ValueError(f"Refusing a map that differs from the pinned file: {url}")
        stage.write_bytes(data)
        validate_map(stage, seg)
        os.link(stage, path)  # Atomic, and never replaces an existing input.


def map_for(ref, seg, old=None, fetch=False):
    choices = map_candidates(ref, seg)
    prior = old.get("maps", {}).get(seg) if old else None
    if prior and Path(prior) in choices:
        path = Path(prior)
        if not ready(path):
            raise ValueError(f"Restore the original map for this plan: {path}")
        return path
    path = next((p for p in choices if ready(p)), None)
    if path is None and fetch:
        path = choices[0]
        install_map(path, seg)
    if path is None:
        raise FileNotFoundError(f"Missing CHM13 map {choices[0]}. On the login node run "
                                "./impute.sh check-ref --fetch-maps. GRCh38 maps cannot be substituted.")
    return path


def index_for(panel):
    indices = [Path(str(panel) + ".csi")]
    if panel.name.endswith(".vcf.bgz"):
        indices.append(Path(str(panel) + ".tbi"))
    return next((p for p in indices if ready(p)), indices[0])


def inspect(panel, ch):
    native = "chrX" if ch == "XY" else "chr" + ch
    idx = index_for(panel)
    if not ready(panel) or not ready(idx):
        raise ValueError(f"missing or incomplete file/index for {panel}")
    with pysam.VariantFile(panel, index_filename=str(idx)) as raw:
        if (len(raw.header.samples) != 2504 or native not in raw.header.contigs
                or not raw.header.contigs[native].length
                or not {"AC", "AN"} <= set(raw.header.info) or "GT" not in raw.header.formats):
            raise ValueError(f"{panel}: expected native biallelic.2504 {native} with AC/AN/GT")
        size = raw.header.contigs[native].length
        if native == "chrX" and size != PAR["hs1"][1][1]:
            raise ValueError(f"{panel}: unexpected chrX length {size}, expected CHM13v2.0")
        (lo1, hi1), (lo2, hi2) = PAR["hs1"]
        intervals = ([("PAR1", lo1, hi1), ("PAR2", lo2, hi2)] if ch == "XY"
                     else [("X non-PAR", hi1 + 1, lo2 - 1)] if ch == "X"
                     else [(native, 1, size)])
        for label, lo, hi in intervals:
            if next((r for r in raw.fetch(native, lo - 1, hi)
                     if r.pos >= lo and r.stop <= hi and len(r.alleles) == 2), None) is None:
                raise ValueError(f"{panel}: no {label} variants in {native}:{lo}-{hi}")


def choose_reference(ref, ch, old=None):
    if ch == "XY":
        choices = [ref / "vcf/chrXY.vcf.bgz", ref / "vcf/chrX.vcf.bgz", ref / "raw" / PANEL]
    elif ch == "X":
        choices = [ref / "vcf/chrX.vcf.bgz", ref / "raw" / PANEL]
    else:
        choices = [ref / "vcf" / f"chr{ch}.vcf.bgz"]
    if old and Path(old["panel"]) in choices:
        choices = [Path(old["panel"])]
    errors = []
    for panel in choices:
        try:
            inspect(panel, ch)
            break
        except (OSError, ValueError, KeyError) as exc:
            errors.append(str(exc))
    else:
        raise ValueError(f"chr{ch}: " + " | ".join(errors) +
                         ("; need both PARs from an indexed native panel. Maps contain no genotypes."
                          if ch == "XY" else ""))
    maps = {s: str(map_for(ref, s, old)) for s in segments(ch)}
    return panel, maps


def check_reference(ref, chroms, fetch):
    failures = []
    print(f"CHM13v2.0 reference root: {ref}", flush=True)
    for ch in chroms:
        try:
            for seg in segments(ch):
                validate_map(map_for(ref, seg, fetch=fetch), seg)
            panel, maps = choose_reference(ref, ch)
            print(f"chr{ch} OK  {panel}  " + "  ".join(f"{s}={v}" for s,v in maps.items()), flush=True)
        except (ValueError, OSError, RuntimeError, EOFError, IndexError) as exc:
            failures.append(ch)
            print(f"chr{ch} ERROR  {exc}", flush=True)
    if failures:
        raise ValueError("Reference check failed for " + ",".join(failures) + ". No jobs submitted.")
