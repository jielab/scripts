"""Position-only PVAR projection. All coordinates in the public interface are 1-based."""

import argparse
import os
import subprocess
from collections import Counter
from itertools import islice
from pathlib import Path

PAR = {
    "37": ((60001, 2699520), (154931044, 155260560)),
    "38": ((10001, 2781479), (155701383, 156030895)),
    "hs1": ((1, 2394410), (153925835, 154259566)),
}


def part(build, pos):
    for i, (lo, hi) in enumerate(PAR[build], 1):
        if lo <= pos <= hi:
            return "PAR" + str(i)
    return "X"


def chromosome(label):
    code = label.removeprefix("chr")
    return "chr" + {
        "23": "X",
        "24": "Y",
        "25": "X",
        "XY": "X",
        "PAR1": "X",
        "PAR2": "X",
        "26": "MT",
        "M": "MT",
    }.get(code, code)


def batches(iterator, size=50000):
    while block := list(islice(iterator, size)):
        yield block


class Reference:
    """Use .fai aliases and cache one chromosome. BGZF is read by samtools."""

    def __init__(self, path):
        self._name = None
        self._sequence = None
        self.path = str(path)
        self.index = {}
        for line in Path(self.path + ".fai").read_text().splitlines():
            name, length, offset, bases, width = line.split()[:5]
            self.index[name] = tuple(map(int, (length, offset, bases, width)))

    def contig(self, chrom):
        names = [chrom, chrom.removeprefix("chr")]
        if chrom == "chrMT":
            names += ["chrM", "M", "NC_012920.1", "NC_001807.4"]
        for key in names:
            if key in self.index:
                return key
        code = {"X": "23", "Y": "24"}.get(names[1], names[1])
        if code.isdigit() and 1 <= int(code) <= 24:
            prefix = f"NC_{int(code):06d}."
            hits = [key for key in self.index if key.startswith(prefix)]
            if len(hits) == 1:
                return hits[0]
        raise ValueError(f"{self.path}: missing FASTA contig {chrom}")

    def sequence(self, chrom):
        if chrom == self._name:
            return self._sequence
        key = self.contig(chrom)
        length, offset, bases, width = self.index[key]
        if self.path.endswith((".gz", ".bgz", ".bgzf")):
            # Drop the single FASTA header without allocating millions of short strings.
            output = subprocess.check_output(["samtools", "faidx", self.path, key])
            seq = output[output.index(b"\n") + 1:].replace(b"\n", b"")
            del output
        else:
            with open(self.path, "rb") as f:
                f.seek(offset)
                seq = f.read(length + ((length - 1) // bases) * (width - bases))
                seq = seq.replace(b"\n", b"").replace(b"\r", b"")
        if len(seq) != length:
            raise ValueError(f"FASTA/index length mismatch for {key}")
        self._name = chrom
        self._sequence = seq.upper()
        return self._sequence


def project(rows, chain, ref, tmp, build, stats):
    """rows = (label, pos, REF). Return a position or -1 at each original index."""
    bed, mapped, rejected = (
        Path(tmp) / k for k in ("input.bed", "mapped.bed", "reject.bed")
    )
    with bed.open("w") as out:
        for i, (label, pos, allele) in enumerate(rows):
            chrom = chromosome(label)
            # UKB b37 MT can be rCRS; hg19 chrM is a different sequence.
            if chrom == "chrMT" or pos < 1 or not allele or set(allele) - set("ACGT"):
                continue
            print(chrom, pos - 1, pos - 1 + len(allele), i, 0, "+", sep="\t", file=out)
    hits = {}
    if bed.stat().st_size:
        subprocess.run(
            [
                os.environ.get("LIFTOVER_BIN", "liftOver"),
                "-multiple",
                "-noSerial",
                "-minMatch=1",
                bed,
                chain,
                mapped,
                rejected,
            ],
            check=True,
            stdout=subprocess.DEVNULL,
        )
        with mapped.open() as f:
            for line in f:
                chrom, start, end, i, _, strand = line.split()[:6]
                i = int(i)
                hits[i] = None if i in hits else (chrom, int(start), int(end), strand)
    result = [-1] * len(rows)
    for i, hit in hits.items():
        if not hit:
            continue
        chrom, start, end, strand = hit
        label, _, allele = rows[i]
        if strand != "+" or chrom != chromosome(label) or end - start != len(allele):
            continue
        stats["candidate"] += 1
        if chrom == "chrX" and build:
            kind = label.removeprefix("chr")
            region = part(build, start + 1)
            if (
                region != part(build, end)
                or (kind in ("XY", "25") and region == "X")
                or (kind in ("PAR1", "PAR2") and region != kind)
                or (kind in ("X", "23") and stats.get("nonpar_only") and region != "X")
            ):
                continue
        if ref.sequence(chrom)[start:end] == allele.encode():
            result[i] = start + 1
        else:
            stats["target_ref_mismatch"] = stats.get("target_ref_mismatch", 0) + 1
    return result


def main():
    p = argparse.ArgumentParser()
    for name in ["input", "output", "chain", "fasta", "tmp", "counts"]:
        p.add_argument(name)
    p.add_argument("--build", choices=["37", "38"])
    args = p.parse_args()
    ref = Reference(args.fasta)
    stats = Counter()
    source_build = next(
        (
            build
            for prefix, build in (("hg19ToHg38", "37"), ("hg38ToHg19", "38"))
            if Path(args.chain).name.startswith(prefix)
        ),
        None,
    )
    stats["nonpar_only"] = bool(source_build)
    with open(args.input) as src, open(args.output, "w") as out:
        for line in src:
            out.write(line)
            if line.startswith("#CHROM"):
                break
        else:
            raise ValueError("missing PVAR header")
        for block in batches(src):
            data = [line.split() for line in block]
            rows = [(fields[0], int(fields[1]), fields[3].upper()) for fields in data]
            if source_build:
                for i, (label, pos, allele) in enumerate(rows):
                    if pos < 1 or chromosome(label) != "chrX":
                        continue
                    region = part(source_build, pos)
                    code = label.removeprefix("chr")
                    if (
                        region != part(source_build, pos + len(allele) - 1)
                        or (code in ("XY", "25") and region == "X")
                        or (code in ("PAR1", "PAR2") and code != region)
                    ):
                        pos = -1
                    rows[i] = (region, pos, allele)
            coords = project(rows, args.chain, ref, args.tmp, args.build, stats)
            for fields, pos in zip(data, coords):
                fields[1] = str(pos)
                print(*fields, sep="\t", file=out)
                stats["total"] += 1
                stats["ok"] += pos > 0
    if not stats["total"]:
        raise ValueError("empty PVAR")
    Path(args.counts).write_text(
        f"{stats['total']} {stats['candidate']} {stats['ok']}\n"
    )


if __name__ == "__main__":
    main()
