"""Project verified IMPUTE5 rows directly into one indexed-order batch stream."""

from array import array
from collections import Counter
from pathlib import Path

import pysam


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
            if typ is None and (self.want is not None or self.pending or not self.count):
                raise ValueError("Incomplete GRCh38 order or empty IMPUTE5 output")

    def emit(self, rec):
        if rec.pos != self.want or rec.contig != self.chrom:
            raise ValueError("GRCh38 row order or contig mismatch")
        rec.translate(self.dst.header)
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
