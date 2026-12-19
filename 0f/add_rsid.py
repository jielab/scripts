#!/usr/bin/env python3
"""Fill rsIDs/coordinates using a local map and optionally audit both alleles against FASTA.

Map records can be a PheWeb TSV, a dbSNP VCF, a PLINK PVAR or a directory
of chr*.pvar[.zst] files. REF/ALT order never constrains rsID lookup.
A FASTA alone annotates sequences, never infers rsIDs.
"""
import argparse
from collections import Counter, defaultdict
from contextlib import closing, contextmanager, nullcontext
import gzip
from itertools import chain
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

from ref_alleles import IndexedFasta, assign_pair


@contextmanager
def stream(path, mode="rt"):
    if path.suffix == ".zst" and mode == "rt":
        with subprocess.Popen(["plink2", "--zst-decompress", path], stdout=subprocess.PIPE, text=True) as proc:
            try:
                yield proc.stdout
            finally:
                proc.stdout.close()
            if proc.wait():
                raise ValueError(f"Cannot decompress {path}")
        return
    opener = gzip.open if path.suffix in (".gz", ".bgz", ".bgzf") else open
    with opener(path, mode, encoding="utf-8") as fh:
        yield fh


def norm_chr(ch, plink=False):
    ch = ch.strip().upper().removeprefix("CHR")
    if ch.isdecimal():
        ch = str(int(ch))
    return {"23":"X", "24":"Y", "25":"X" if plink else "MT", "26":"MT", "M":"MT",
            "XY":"X", "PAR1":"X", "PAR2":"X"}.get(ch, ch)


def allele_set(*fields):
    return {x.strip().upper() for f in fields for x in f.split(",") if x.strip() not in ("", ".")}


def alleles_match_subset(input_ref, input_alt, db_ref, db_alt_multi):
    pair = allele_set(input_ref, input_alt)
    return len(pair) >= 2 and pair <= allele_set(db_ref, db_alt_multi)


def database_files(path):
    if path.is_dir():
        paths = sorted(p for p in path.glob("chr*.pvar*") if p.name.endswith((".pvar", ".pvar.zst", ".pvar.gz")))
        if not paths:
            raise ValueError(f"No chr*.pvar[.zst/.gz] under {path}")
        return paths
    return [path]


def db_rows(path, wanted_ids, wanted_sites):
    """Stream a map, keeping only records relevant to this input."""
    plink = ".pvar" in path.name
    with stream(path) as data:
        lines = (ln.rstrip("\r\n") for ln in data if ln.strip() and not ln.startswith("##"))
        first = next(lines, None)
        if first is None:
            return
        sep = "\t" if "\t" in first else (None if len(first.split()) >= 3 else ",")
        header = [x.strip().upper().lstrip("#") for x in first.split(sep)]
        if any(k in header for k in ("CHR","CHROM","CHROMOSOME")):
            def index(*keys):
                return next((header.index(k) for k in keys if k in header), None)
            ci, pi, si, ri, ai = (index("CHROM","CHR","CHROMOSOME"), index("POS","BP","POSITION"),
                                  index("SNP","ID","RSID","RSIDS"), index("REF"), index("ALT"))
            if None in (ci, pi, si):
                raise ValueError(f"Unrecognized chromosome/position/ID columns in {path}")
        else:
            ci, pi, si, ri, ai = 0, 1, 2, 3, 4
            lines = chain([first], lines)
        for line in lines:
            fields = line.split(sep, max(i for i in (ci,pi,si,ri,ai) if i is not None)+1)
            if max(ci,pi,si) >= len(fields):
                raise ValueError(f"Malformed record in {path}: {line[:120]}")
            try:
                pos = int(fields[pi])
            except ValueError:
                continue
            if pos < 1:
                continue
            site = norm_chr(fields[ci], plink), pos
            if not wanted_ids and site not in wanted_sites:
                continue
            for snp in re.split("[;,]", fields[si]):
                if (snp in wanted_ids or site in wanted_sites) and re.fullmatch("rs[0-9]+", snp):
                    ref = fields[ri] if ri is not None and ri < len(fields) else ""
                    alt = fields[ai] if ai is not None and ai < len(fields) else ""
                    yield snp, site, ref, alt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-i", "--input", type=Path, required=True)
    parser.add_argument("-o", "--output", type=Path, required=True)
    parser.add_argument("-d", "--database", type=Path, help="Local same-build TSV/VCF/PVAR or PVAR directory")
    parser.add_argument("--fasta", "--ref-fasta", type=Path, help="Indexed plain or BGZF FASTA, including chr-prefixed names")
    parser.add_argument("-s", "--sep", default="\t")
    parser.add_argument("--snp", default="SNP")
    parser.add_argument("--chr", dest="chrom", default="CHR")
    parser.add_argument("--pos", default="POS")
    parser.add_argument("--ref", help="First allele column (e.g. EA)")
    parser.add_argument("--alt", help="Second allele column (e.g. NEA)")
    parser.add_argument("--na", default="NA")
    a = parser.parse_args()
    if not (a.database or a.fasta):
        parser.error("provide --database, --fasta, or both")
    if bool(a.ref) != bool(a.alt):
        parser.error("supply --ref and --alt together")
    if a.output.resolve() in [p.resolve() for p in (a.input, a.fasta, a.database) if p]:
        parser.error("use a separate output path")
    sep = "\t" if a.sep == r"\t" else a.sep
    def split(line):
        return line.rstrip("\r\n").split(None if sep == " " else sep)
    with stream(a.input) as data:
        header = [x.strip() for x in split(data.readline())]
    if len(set(header)) != len(header) or not all(header):
        parser.error("expected a header with unique column names")
    if not (a.snp in header or {a.chrom,a.pos} <= set(header)):
        parser.error("supply an SNP column or CHR and POS columns")
    explicit_pair = bool(a.ref)
    if not explicit_pair:
        for first, second in (("EA","NEA"), ("REF","ALT"), ("A1","A2"), ("effect_allele","other_allele")):
            if {first,second} <= set(header):
                a.ref, a.alt = first, second
                break
    if (a.fasta or explicit_pair) and (a.ref not in header or a.alt not in header or a.ref == a.alt):
        parser.error("specify two input allele columns via --ref COL --alt COL")
    columns = header + [k for k in (a.snp,a.chrom,a.pos) if k not in header]
    if len(set(columns)) != len(columns) or len({a.snp,a.chrom,a.pos}) != 3:
        parser.error("SNP/CHR/POS names must be distinct")
    si,ci,pi = [columns.index(x) for x in (a.snp,a.chrom,a.pos)]
    if a.ref:
        ri,ai = header.index(a.ref),header.index(a.alt)
    missing = {"", ".", "NA", "N/A", "NAN", a.na.upper()}

    def rows():
        with stream(a.input) as data:
            next(data)
            for number, line in enumerate(data, 2):
                if not line.strip():
                    continue
                row = split(line)
                if len(row) != len(header):
                    raise ValueError(f"Column count mismatch at input row {number}")
                row.extend([a.na] * (len(columns) - len(row)))
                snp = "" if row[si].upper() in missing else row[si]
                ch = "" if row[ci].upper() in missing else norm_chr(row[ci])
                pos = None if row[pi].upper() in missing else int(row[pi])
                yield row, snp, ch, pos

    by_id, by_site = defaultdict(list), defaultdict(list)
    if a.database:
        wanted_ids, wanted_sites = set(), set()
        for row, snp, ch, pos in rows():
            if snp and (not ch or pos is None):
                wanted_ids.add(snp)
            elif not snp and ch and pos and pos > 0:
                wanted_sites.add((ch, pos))
        if wanted_ids or wanted_sites:
            for path in database_files(a.database):
                for snp, site, ref, alt in db_rows(path, wanted_ids, wanted_sites):
                    if snp in wanted_ids:
                        by_id[snp].append((site, ref, alt))
                    if site in wanted_sites:
                        by_site[site].append((snp, ref, alt))
        del wanted_ids, wanted_sites
    else:
        print("FASTA has no rsIDs. Missing IDs will stay missing. Use -d to add IDs.", file=sys.stderr)

    extra = ["FASTA_REF", "FASTA_ALT", "FASTA_STATUS"] if a.fasta else []
    if set(extra).intersection(columns):
        parser.error("input already has FASTA annotations; use the original input")
    counts = Counter()
    fd, name = tempfile.mkstemp(dir=a.output.parent, suffix=a.output.suffix)
    os.close(fd)
    try:
        with (closing(IndexedFasta(a.fasta)) if a.fasta else nullcontext()) as fa, stream(Path(name), "wt") as out:
            print(*columns, *extra, sep=sep, file=out)
            for row, snp, ch, pos in rows():
                counts["rows"] += 1
                def matches(ref, alt):
                    if not a.ref or (not explicit_pair and not ref and not alt):
                        return True
                    return alleles_match_subset(row[ri], row[ai], ref, alt)
                if snp and (not ch or pos is None):
                    choices = {site for site, r, t in by_id.get(snp, ()) if matches(r,t)
                               and (not ch or ch == site[0]) and (pos is None or pos == site[1])}
                    if len(choices) == 1:
                        new_ch, new_pos = choices.pop()
                        if not ch:
                            row[ci] = new_ch
                        if pos is None:
                            row[pi] = str(new_pos)
                        counts["coordinates_added"] += 1
                    else:
                        counts["ambiguous_position" if choices else "unknown_position"] += 1
                elif not snp:
                    choices = {rs for rs,r,t in by_site.get((ch,pos), ()) if matches(r,t)}
                    if len(choices) == 1:
                        row[si] = choices.pop()
                        counts["rsids_added"] += 1
                    else:
                        row[si] = a.na
                        counts["ambiguous_id" if choices else "unknown_id"] += 1
                if fa:
                    r, t, status = assign_pair(fa, row[ci], row[pi], row[ri], row[ai])
                    if (a.ref,a.alt) != ("EA","NEA"):
                        status = status.replace("NEA_IS_REF","SECOND_IS_REF").replace("EA_IS_REF","FIRST_IS_REF")
                    row.extend([a.na if r=="NA" else r, a.na if t=="NA" else t, status])
                    counts[status] += 1
                print(*row, sep=sep, file=out)
        os.replace(name, a.output)
    finally:
        Path(name).unlink(missing_ok=True)
    print(dict(counts), file=sys.stderr)


if __name__ == "__main__":
    main()
