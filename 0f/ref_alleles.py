#!/usr/bin/env python3
"""Read indexed plain/BGZF FASTA and annotate forward-strand GWAS pairs."""
import argparse
from collections import Counter, OrderedDict
import contextlib
import os
import re
import sys
from bisect import bisect_right
from functools import lru_cache
import gzip
from pathlib import Path
import struct


def check_build(reference, build):
    # Diagnose a swapped FASTA even when path and contig names look plausible.
    # Nonstandard contigs and short fixtures cannot establish a build.
    for chrom, lengths in {"1": (249250621, 248956422), "20": (63025520, 64444167),
                           "22": (51304566, 50818468), "X": (155270560, 156040895)}.items():
        key = "chr" + chrom if "chr" + chrom in reference.index else chrom
        if key not in reference.index:
            continue
        length = reference.index[key][0]
        if length in lengths and length != lengths[int(build)-37]:
            raise ValueError(f"FASTA {reference.path}: chr{chrom} length {length} disagrees with GRCh{build}")


class IndexedFasta:
    def __init__(self, path):
        # Only format workers opt into the larger, per-FASTA memory budget.
        # Keep small/sparse callers on the original indexed access path.
        self._budget = max(0, int(os.getenv("GWAS_FASTA_CACHE_MB", "0"))) << 20
        self._sequences = OrderedDict()
        self._visits = Counter()
        self._resident = 0
        self.index = {}
        self.path = str(path)
        for line in Path(str(path) + ".fai").read_text().splitlines():
            name, length, offset, bases, width = line.split()[:5]
            self.index[name] = tuple(map(int, (length, offset, bases, width)))
        self._compressed = str(path).endswith((".gz", ".bgz", ".bgzf"))
        if self._compressed:
            # GZI entries map uncompressed byte offsets to BGZF block offsets;
            # the first (0, 0) block is implicit in the on-disk index.
            data = Path(str(path) + ".gzi").read_bytes()
            if len(data) < 8 or len(data) != 8 + 16 * struct.unpack_from("<Q", data)[0]:
                raise ValueError(f"Invalid BGZF index: {path}.gzi")
            pairs = [(0, 0), *struct.iter_unpack("<QQ", data[8:])]
            self._compressed_offsets, self._plain_offsets = map(list, zip(*pairs))
            self._compressed_size = Path(path).stat().st_size
            if (
                any(b[0] <= a[0] or b[1] <= a[1] for a, b in zip(pairs, pairs[1:]))
                or pairs[-1][0] >= self._compressed_size
            ):
                raise ValueError(f"Invalid BGZF block offsets: {path}.gzi")
        self.handle = open(path, "rb")
        if self._compressed:
            header = self.handle.read(18)
            if header[:4] != b"\x1f\x8b\x08\x04" or header[12:16] != b"BC\x02\x00":
                self.handle.close()
                raise ValueError(f"Expected BGZF-compressed FASTA (use bgzip): {path}")
            self._block = lru_cache(maxsize=32)(self._read_block)

    def _read_block(self, block):
        start = self._compressed_offsets[block]
        end = (
            self._compressed_offsets[block + 1] if block + 1 < len(self._compressed_offsets) else self._compressed_size
        )
        # The final indexed block may be followed by the 28-byte BGZF EOF marker.
        if not 0 < end - start <= 65536 + 28:
            raise ValueError("Invalid BGZF compressed block size")
        self.handle.seek(start)
        compressed = self.handle.read(end - start)
        if len(compressed) != end - start:
            raise ValueError("Truncated BGZF FASTA")
        data = gzip.decompress(compressed)
        if len(data) > 65536 or (
            block + 1 < len(self._plain_offsets)
            and len(data) != self._plain_offsets[block + 1] - self._plain_offsets[block]
        ):
            raise ValueError("BGZF index does not match FASTA blocks")
        return data

    def _read_bytes(self, offset, length):
        if not self._compressed:
            self.handle.seek(offset)
            return self.handle.read(length)
        block = bisect_right(self._plain_offsets, offset) - 1
        parts = []
        while length:
            data = self._block(block)
            within = offset - self._plain_offsets[block]
            if not 0 <= within < len(data):
                raise ValueError("FASTA interval exceeds indexed BGZF data")
            part = data[within : within + length]
            parts.append(part)
            offset += len(part)
            length -= len(part)
            block += 1
            if length and block >= len(self._plain_offsets):
                raise ValueError("Truncated indexed BGZF FASTA")
        return b"".join(parts)

    @lru_cache(maxsize=256)
    def contig(self, chrom):
        # GWAS schema: 23=X, 24=Y, 25=MT. PLINK's 25=XY is handled separately.
        label = str(chrom).upper().removeprefix("CHR")
        if label.isdigit():
            label = str(int(label))
        name = {"23": "X", "24": "Y", "25": "MT", "26": "MT", "M": "MT",
                "XY": "X", "PAR1": "X", "PAR2": "X"}.get(label, label)
        for key in (["chrM", "chrMT", "MT", "M", "NC_012920.1"] if name == "MT" else ["chr" + name, name]):
            if key in self.index:
                return key
        raise KeyError(f"{self.path}: no contig for {chrom}")

    def _load_contig(self, name):
        size, offset, bases, width = self.index[name]
        while self._resident + size > self._budget:
            self._resident -= len(self._sequences.popitem(last=False)[1])
        # Read adjacent indexed blocks once, in bounded pieces. Never build a
        # chromosome-sized temporary string or read the entire FASTA at once.
        seq = bytearray(size)
        end = offset + (size-1)//bases * width + (size-1)%bases + 1
        used = 0
        try:
            while offset < end:
                length = min(4 << 20, end - offset)
                chunk = self._read_bytes(offset, length).translate(None, b"\r\n").upper()
                if used + len(chunk) > size:
                    raise ValueError("FASTA index does not match sequence length")
                seq[used:used+len(chunk)] = chunk
                used += len(chunk)
                offset += length
            if used != size:
                raise ValueError("FASTA index does not match sequence length")
        except Exception:
            seq.clear()
            raise
        self._sequences[name] = seq
        self._resident += size
        return seq

    def fetch(self, chrom, pos, length):
        name = self.contig(chrom)
        size, offset, bases, width = self.index[name]
        if pos < 1 or length < 1 or pos + length - 1 > size:
            raise ValueError(f"FASTA interval out of bounds: {chrom}:{pos}+{length}")
        if size <= self._budget:
            seq = self._sequences.get(name)
            if seq is None:
                self._visits[name] += 1
                if self._visits[name] >= 128:
                    self._visits[name] = 0
                    try:
                        seq = self._load_contig(name)
                    except MemoryError:
                        self._budget = 0
                        self._sequences.clear()
                        self._resident = 0
                        print("FASTA cache allocation failed, using indexed reads", file=sys.stderr)
            if seq is not None:
                if len(self._sequences) > 1:
                    self._sequences.move_to_end(name)
                return seq[pos-1:pos-1+length].decode()
        start = pos - 1
        byte_start = offset + start // bases * width + start % bases
        end = start + length - 1
        byte_end = offset + end // bases * width + end % bases
        sequence = self._read_bytes(byte_start, byte_end - byte_start + 1)
        sequence = sequence.replace(b"\n", b"").replace(b"\r", b"").decode().upper()
        if len(sequence) != length:
            raise ValueError("FASTA index does not match sequence length")
        return sequence

    def close(self):
        self._sequences.clear()
        self._resident = 0
        if self._compressed:
            self._block.cache_clear()
        self.handle.close()
        self.contig.cache_clear()


DNA = re.compile("[ACGT]+")
COMPLEMENT = str.maketrans("ACGT", "TGCA")
PAIRS = ("EA_IS_REF", "NEA_IS_REF")


def assign_pair(fasta, chrom, pos, ea, nea):
    """Assign the literal forward pair only. Never infer strand or rewrite effects."""
    ea, nea = ea.upper(), nea.upper()
    if "," in ea or "," in nea:
        return "NA", "NA", "MULTIALLELIC"
    if not DNA.fullmatch(ea) or not DNA.fullmatch(nea) or ea == nea:
        return "NA", "NA", "INVALID_ALLELES"
    try:
        pos = int(pos)
    except (TypeError, ValueError):
        return "NA", "NA", "INVALID_POSITION"
    try:
        size = fasta.index[fasta.contig(chrom)][0]
    except KeyError:
        return "NA", "NA", "NO_CONTIG"
    if pos < 1 or pos > size:
        return "NA", "NA", "INVALID_POSITION"
    seq = fasta.fetch(chrom, pos, min(size - pos + 1, max(len(ea), len(nea))))
    if not DNA.fullmatch(seq):
        return "NA", "NA", "UNKNOWN_BASE"
    a, b = seq.startswith(ea), seq.startswith(nea)
    if a and b:
        return "NA", "NA", "AMBIGUOUS_INDEL"
    if not (a or b):
        status = "MISMATCH"
        if len(ea) == len(nea) == 1 and seq.translate(COMPLEMENT) in (ea, nea):
            status = "POSSIBLE_STRAND_FLIP"
        return "NA", "NA", status
    status = PAIRS[0 if a else 1]
    if len(ea) == len(nea) == 1 and ea.translate(COMPLEMENT) == nea:
        status = "PALINDROMIC_" + status
    return (ea, nea, status) if a else (nea, ea, status)


class Annotation:
    """Stream rows without retaining a GWAS in memory. Keep review data separate."""
    def __init__(self, fasta, header, prefix, build):
        check_build(fasta, build)
        self.fasta, self.header, self.build = fasta, header, build
        self.prefix = str(prefix) + ".ref_allele"
        if len(set(header)) != len(header):
            raise ValueError("GWAS contains duplicate column names")
        self.indices = [header.index(col) for col in ("CHR", "POS", "EA", "NEA")]
        self.keep = [i for i, key in enumerate(header) if key not in ("REF", "ALT", "REF_STATUS")]
        self.output = [header[i] for i in self.keep] + ["REF", "ALT", "REF_STATUS"]
        self.counts = Counter()
        self.review = None

    def __enter__(self):
        self.review_tmp = self.prefix + f".review.{os.getpid()}.gz"
        self.review = gzip.open(self.review_tmp, "wt", compresslevel=1)
        self.review.write("\t".join(self.output) + "\n")
        return self

    def annotate(self, row, resolved=None):
        if len(row) != len(self.header):
            raise ValueError("Malformed GWAS row")
        ref, alt, status = resolved or assign_pair(self.fasta, *(row[i] for i in self.indices))
        self.counts[status] += 1
        result = [row[i] for i in self.keep] + [ref, alt, status]
        if status not in PAIRS:
            self.review.write("\t".join(result) + "\n")
        return result

    def __exit__(self, kind, error, trace):
        try:
            self.review.close()
            if kind:
                return
            n = sum(self.counts.values())
            if not n or self.counts["NO_CONTIG"] == n:
                raise ValueError("Empty GWAS or no GWAS contigs found in reference FASTA")
            summary = self.prefix + ".tsv"
            tmp = summary + f".tmp.{os.getpid()}"
            with open(tmp, "w") as out:
                out.write(f"metric\tvalue\nbuild\t{self.build}\nfasta\t{self.fasta.path}\nrows\t{n}\n")
                for key, value in sorted(self.counts.items()):
                    out.write(f"{key}\t{value}\n")
            os.replace(self.review_tmp, self.prefix + ".review.tsv.gz")
            os.replace(tmp, summary)
            print(f"GRCh{self.build} REF annotation: {n:,} rows {dict(self.counts)}", file=sys.stderr)
        finally:
            Path(self.review_tmp).unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("input", "fasta", "qc-prefix", "build"):
        parser.add_argument("--" + key, required=True, choices=("37", "38") if key == "build" else None)
    args = parser.parse_args()
    opener = gzip.open if args.input.endswith((".gz", ".bgz", ".bgzf")) else open
    with contextlib.closing(IndexedFasta(args.fasta)) as fa, opener(args.input, "rt") as inp:
        header = inp.readline().rstrip("\r\n").split("\t")
        with Annotation(fa, header, args.qc_prefix, args.build) as annotate:
            print(*annotate.output, sep="\t")
            for line in inp:
                row = line.rstrip("\r\n").split("\t")
                sys.stdout.write("\t".join(annotate.annotate(row)) + "\n")


if __name__ == "__main__":
    main()
