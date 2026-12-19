"""Translate all four bases in a uniquely mapped MANE Select coding codon."""
from collections import defaultdict
import gzip
import re

BASES = "ACGT"
COMP = str.maketrans("ACGT", "TGCA")
# Standard nuclear code in T,C,A,G order at each position.
CODE = dict(zip((a+b+c for a in "TCAG" for b in "TCAG" for c in "TCAG"),
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", strict=True))
TID = re.compile(r'(?:^|;\s*)transcript_id\s+"([^"]+)"')
SELECT = re.compile(r'(?:^|;\s*)tag\s+"MANE_Select"')
BIN = 16384


def transcripts(path):
    """Parse a GRCh38 GENCODE GTF. CDS phase belongs to the transcript strand."""
    opener = gzip.open if str(path).endswith((".gz", ".bgz")) else open

    def features():
        with opener(path, "rt") as handle:
            for line in handle:
                if line.startswith("#") or not line.strip():
                    if "genome-build GRCh37" in line or "genome-version GRCh37" in line:
                        raise ValueError("GRCh38 GTF required")
                    continue
                chrom, _, kind, start, end, _, strand, phase, attr = line.rstrip("\n").split("\t")
                chrom = chrom.removeprefix("chr")
                if not (chrom.isdigit() and 1 <= int(chrom) <= 22 and kind in ("transcript","CDS")):
                    continue
                tid = TID.search(attr)
                if not tid:
                    raise ValueError("Missing GENCODE transcript_id")
                yield (chrom,tid.group(1)), kind, start, end, strand, phase, attr

    # GTF features need not be in transcript order. Scan twice to avoid
    # retaining millions of CDS segments from transcripts outside MANE Select.
    selected, incomplete = set(), set()
    for key, _, _, _, _, _, attr in features():
        if SELECT.search(attr):
            selected.add(key)
        if '"cds_start_NF"' in attr or '"cds_end_NF"' in attr:
            incomplete.add(key)
    if not selected:
        raise ValueError("No MANE_Select tag in autosomal GRCh38 GTF")
    selected -= incomplete
    cds = defaultdict(list)
    for key, kind, start, end, strand, phase, _ in features():
        if kind=="CDS" and key in selected:
            cds[key].append((int(start)-1,int(end),strand,int(phase)))
    result = defaultdict(list)
    for (chrom,tid), exons in sorted(cds.items()):
        result[chrom].append((tid,exons))
    return result


class CodingIndex:
    """Load translated exon maps one chromosome at a time."""
    def __init__(self, gtf, fasta):
        self.transcripts = transcripts(gtf)
        self.fasta = fasta
        self.chrom = None
        self.bins = {}

    def load(self, chrom):
        self.bins = defaultdict(list)
        self.chrom = chrom
        for tid, exons in self.transcripts.get(chrom, []):
            if len({x[2] for x in exons}) != 1:
                raise ValueError(f"Inconsistent strand in {tid}")
            strand = exons[0][2]
            if strand not in ("+","-"):
                raise ValueError(f"Unknown strand in {tid}")
            ordered = sorted(exons)
            if any(a[1]>b[0] for a,b in zip(ordered,ordered[1:])):
                continue
            if strand == "-":
                ordered.reverse()
            parts, mapping, length = [], [], 0
            for start, end, _, phase in ordered:
                if phase != (-length)%3 or end <= start:
                    break
                seq = self.fasta._read(chrom, start, end)
                parts.append(seq if strand=="+" else seq.translate(COMP)[::-1])
                mapping.append((start,end,length))
                length += end-start
            else:
                if length%3:
                    continue
                full = "".join(parts)
                for start,end,offset in mapping:
                    exon = (start,end,offset,strand,full)
                    for block in range(start//BIN,(end-1)//BIN+1):
                        self.bins[block].append(exon)

    def consequences(self, chrom, pos, ref):
        chrom = chrom.removeprefix("chr")
        if chrom != self.chrom:
            self.load(chrom)
        base = pos-1
        hits = [r for r in self.bins.get(base//BIN, ()) if r[0]<=base<r[1]]
        if len(hits)!=1:
            return ("no_unique_MANE_CDS" if not hits else "overlapping_MANE_CDS"), None
        start,end,offset,strand,sequence = hits[0]
        i = offset+(base-start if strand=="+" else end-1-base)
        codon = sequence[i-i%3:i-i%3+3]
        if set(codon)-set(BASES):
            return "ambiguous_codon", None
        if codon[i%3]!=(ref if strand=="+" else ref.translate(COMP)):
            raise ValueError(f"Coding REF mismatch at {chrom}:{pos}")
        aa = {}
        for nucleotide in BASES:
            b = nucleotide if strand=="+" else nucleotide.translate(COMP)
            aa[nucleotide] = CODE[codon[:i%3]+b+codon[i%3+1:]]
        if "*" in aa.values():
            return "possible_stop_codon", None
        return "complete", aa
