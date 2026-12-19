#!/usr/bin/env python3
"""Create independent FASTA-aligned chromosome PGEN files and audit every variant."""
import argparse
from collections import Counter
from contextlib import contextmanager
import fcntl
import gzip
from itertools import zip_longest
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "0f"))
from ref_alleles import check_build

from lift_layout import EXTS, publish_pfile, recover
from project import Reference, chromosome

SUFFIX = {"pgen": (".pgen",), "bed": (".bed",), "vcf": (".vcf", ".vcf.gz", ".vcf.bgz", ".vcf.bgzf")}
LABELS = [str(i) for i in range(1, 23)] + ["X", "XY", "Y", "MT", "M", "X.male", "23", "24", "25", "26"]
DNA = re.compile("[ACGT]+")


def file(prefix, suffix):
    return Path(str(prefix) + suffix)


def discover(args):
    src, dst = args.dir_in.resolve(), args.dir_out.resolve()
    if not src.is_dir() or src.is_relative_to(dst) or dst.is_relative_to(src):
        raise ValueError("Use an existing input directory and an independent output directory")
    if (dst / ".chm-imputation.json").exists():
        raise ValueError("Refusing to modify a CHM13 imputation directory")
    inputs = []
    for label in args.chrom or LABELS:
        if label not in LABELS:
            raise ValueError(f"Invalid chromosome {label}")
        prefix = src / ("chr" + label)
        paths = [file(prefix, s) for s in SUFFIX[args.gen_format] if file(prefix, s).exists()]
        if not paths and not args.chrom:
            continue
        if len(paths) != 1:
            raise ValueError(f"Expected one {args.gen_format} input for {prefix}, found {paths}")
        if args.gen_format == "pgen":
            variants = [file(prefix, s) for s in (".pvar", ".pvar.zst") if file(prefix, s).exists()]
            if len(variants) != 1:
                raise ValueError(f"Expected .pvar or .pvar.zst for {prefix}")
            paths.extend([variants[0], file(prefix, ".psam")])
            if file(prefix, ".pgen.pgi").exists():
                paths.append(file(prefix, ".pgen.pgi"))
        elif args.gen_format == "bed":
            paths.extend([file(prefix, ".bim"), file(prefix, ".fam")])
        for p in paths:
            if not p.is_file() or not p.stat().st_size:
                raise ValueError(f"Missing/empty input {p}")
        inputs.append((prefix, paths, label.split(".")[0]))
    if not inputs:
        raise ValueError(f"No chr* {args.gen_format} inputs in {src}")
    return inputs


@contextmanager
def opened(path, plink):
    if path.suffix == ".zst":
        with subprocess.Popen([plink, "--zst-decompress", path], stdout=subprocess.PIPE, text=True) as proc:
            try:
                yield proc.stdout
            finally:
                proc.stdout.close()
            if proc.wait():
                raise ValueError(f"Cannot decompress {path}")
    else:
        opener = gzip.open if path.suffix in (".gz", ".bgz", ".bgzf") else open
        with opener(path, "rt") as stream:
            yield stream


def variants(path, plink):
    with opened(path, plink) as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            fields = line.split(None, 5)
            if path.suffix == ".bim":
                ch, name, _, pos, alt, ref = line.split()
            else:
                ch, pos, name, ref, alt = fields[:5]
            if path.suffix == ".bim":
                ref, alt = ("." if x == "0" else x for x in (ref, alt))
            yield ch, int(pos), name, ref.upper(), alt.upper().split(",")


def sample_ids(path):
    with path.open() as stream:
        indices = [0, 1, None]
        for line in stream:
            if line.startswith("##"):
                continue
            if line.startswith("#"):
                header = line[1:].split()
                indices = [header.index(k) if k in header else None for k in ("FID", "IID", "SID")]
                continue
            fields = line.split()
            yield tuple(fields[i] if i is not None else "0" for i in indices)


def vcf_options(path, dosage):
    formats = set()
    with opened(path, None) as stream:
        for line in stream:
            match = re.match(r"##FORMAT=<ID=([^,>]+)", line)
            if match:
                formats.add(match[1])
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n\r").split("\t")[9:]
                break
        else:
            raise ValueError(f"Missing #CHROM in {path}")
    if not samples:
        raise ValueError(f"No genotype samples in {path}")
    if dosage == "AUTO":
        dosage = next((x for x in ("HDS", "DS", "GP") if x in formats), "GT")
    if dosage != "GT" and dosage not in formats:
        raise ValueError(f"No FORMAT/{dosage} in {path}")
    option = [] if dosage == "GT" else ["dosage=" + dosage]
    return ["--vcf", path, *option, "--const-fid", "0"], (("0", s, "0") for s in samples)


def plink_code(ch):
    token = ch.removeprefix("chr")
    return {"23": "X", "24": "Y", "25": "XY", "26": "MT", "M": "MT"}.get(token, token)


def audit(before, after, label, sequence, plink, dest):
    stats = Counter()
    expected = chromosome(label)
    rows = zip_longest(variants(before, plink), variants(after, plink))
    with gzip.open(dest / "review.tsv.gz", "wt", compresslevel=1) as review:
        print("ROW", "CHROM", "POS", "ID", "OLD_REF", "REF", "ALT", "STATUS", sep="\t", file=review)
        for n, (old, new) in enumerate(rows, 1):
            if not old or not new:
                raise ValueError(f"Variant count changed at row {n} of {before}")
            ch, pos, name, ref, alts = new
            alleles = [ref, *alts]
            if (chromosome(ch) != expected or plink_code(old[0]) != plink_code(ch) or old[1:3] != new[1:3]
                    or sorted([old[3], *old[4]]) != sorted(alleles)):
                raise ValueError(f"Variant order, chromosome, ID or alleles changed at row {n}: {old} -> {new}")
            stats["variants"] += 1
            stats["ref_changed"] += old[3] != ref
            stats["multiallelic"] += len(alts) > 1
            stats["indel"] += any(len(a) != len(ref) for a in alts)
            if not 1 <= pos <= len(sequence):
                status = "INVALID_POSITION"
            elif not all(DNA.fullmatch(a) for a in alleles):
                status = "NON_SEQUENCE"
            else:
                matches = [a for a in alleles if sequence.startswith(a.encode(), pos-1)]
                if not matches:
                    status = "MISMATCH"
                elif len(matches) > 1:
                    status = "AMBIGUOUS_INDEL" if ref in matches else "AMBIGUOUS_REF_MISMATCH"
                elif matches[0] != ref:
                    status = "NOT_REASSIGNED"
                else:
                    status = "VERIFIED"
            stats[status] += 1
            if status != "VERIFIED":
                print(n, ch, pos, name, old[3], ref, ",".join(alts), status, sep="\t", file=review)
    if not stats["variants"]:
        raise ValueError("No variants in PLINK output")
    stats["review"] = stats["variants"] - stats["VERIFIED"]
    return stats


def stamp(paths):
    return [[p.name, p.stat().st_size, p.stat().st_mtime_ns, p.stat().st_ino] for p in paths]


def output_files(folder, stem):
    prefix = folder / stem
    return [file(prefix, "." + ext) for ext in EXTS if ext != "pgen.pgi" or file(prefix, "." + ext).exists()]


def align(args, reference, prefix, paths, label, tmp):
    # Supply exactly one contig. PLINK XY/PAR labels refer to bases in chrX.
    sequence = reference.sequence(chromosome(label))
    types = {plink_code(label)}
    if chromosome(label) == "chrX":
        types.update(("X", "XY", "PAR1", "PAR2"))
    fa = tmp / "chrom.fa"
    with fa.open("wb") as out:
        for code in sorted(types):
            out.write((">" + code + "\n").encode())
            for offset in range(0, len(sequence), 65536):
                out.write(sequence[offset:offset+65536] + b"\n")
    if args.gen_format == "vcf":
        opts, samples = vcf_options(paths[0], args.vcf_dosage)
        if chromosome(label) == "chrX":
            opts.append("--lax-chrx-import")
        before = paths[0]
    else:
        before, samples = paths[1], sample_ids(paths[2])
        opts = ["--pfile" if args.gen_format == "pgen" else "--bfile", prefix]
        if before.suffix == ".zst":
            opts.append("vzs")
    cmd = [args.plink2, *opts, "--fa", fa, "--ref-from-fa", "force", "--make-pgen",
           "--indiv-sort", "none", "--threads", args.threads, "--memory", args.memory, "--out", tmp / "data"]
    subprocess.run(cmd, check=True)
    count = 0
    for count, pair in enumerate(zip_longest(samples, sample_ids(tmp / "data.psam")), 1):
        if pair[0] != pair[1]:
            raise ValueError(f"Sample ID/order changed at row {count} in {prefix}")
    stats = audit(before, tmp / "data.pvar", label, sequence, args.plink2, tmp)
    stats["samples"] = count
    (tmp / "qc.tsv").write_text("metric\tcount\n" + "".join(f"{k}\t{v}\n" for k,v in sorted(stats.items())))
    print(prefix.name, dict(stats), flush=True)
    if stats["review"]:
        print(f"WARNING: {prefix.name} retains {stats['review']} sites needing review. See ref_qc.", flush=True)
    if not stats["VERIFIED"] and not stats["AMBIGUOUS_INDEL"]:
        raise ValueError(f"No FASTA matches for {prefix}. Check assembly, contig and coordinates.")
    return stats


def run_one(args, reference, deps, prefix, paths, label):
    dest = args.dir_out.resolve()
    qc = dest / "ref_qc" / prefix.name
    qc.mkdir(parents=True, exist_ok=True)
    receipt = qc / "complete.json"
    with (qc / "lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        recover(dest, prefix.name)
        inputs = [*deps, *paths]
        key = dict(build=args.grch, source=str(prefix), fasta=str(args.fasta), mode=args.gen_format,
                   dosage=args.vcf_dosage, inputs=stamp(inputs))
        outputs = output_files(dest, prefix.name)
        if receipt.exists() and all(p.is_file() for p in [*outputs, qc/"qc.tsv", qc/"review.tsv.gz"]):
            previous = json.loads(receipt.read_text())
            if args.replace != "TRUE" and previous.get("request") == key and previous.get("outputs") == stamp(outputs):
                print("Already verified:", prefix.name)
                return
        if args.replace != "TRUE" and any(os.path.lexists(p) for p in outputs):
            raise ValueError(f"Existing or stale output {dest/prefix.name}. Use a clean destination or --replace TRUE")
        with tempfile.TemporaryDirectory(dir=dest, prefix=f".{prefix.name}.") as work:
            tmp = Path(work)
            try:
                stats = align(args, reference, prefix, paths, label, tmp)
            finally:
                if (tmp/"data.log").exists():
                    os.replace(tmp/"data.log", qc/"plink.last.log")
            if key["inputs"] != stamp(inputs):
                raise ValueError(f"Inputs changed while processing {prefix}")
            receipt.unlink(missing_ok=True)
            # Publish a complete, independent PFILE using the lift workflow's rollback logic.
            (tmp/"data.pvar").rename(tmp/"38.pvar")
            publish_pfile(prefix, tmp, dest)
            for name in ("qc.tsv", "review.tsv.gz"):
                os.replace(tmp/name, qc/name)
            outputs = output_files(dest, prefix.name)
            if any(p.is_symlink() for p in outputs):
                raise ValueError("Unexpected link in aligned PFILE")
            result = dict(request=key, outputs=stamp(outputs), counts=stats)
            (tmp/"complete.json").write_text(json.dumps(result, indent=2) + "\n")
            os.replace(tmp/"complete.json", receipt)


def summarize(dest):
    root = dest / "ref_qc"
    keys = ("samples", "variants", "ref_changed", "multiallelic", "indel", "VERIFIED", "review",
            "AMBIGUOUS_INDEL", "AMBIGUOUS_REF_MISMATCH", "MISMATCH", "NOT_REASSIGNED", "INVALID_POSITION", "NON_SEQUENCE")
    with (root / ".summary.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        temporary = root / f".summary.{os.getpid()}"
        with temporary.open("w") as out:
            print("prefix", "grch", *keys, sep="\t", file=out)
            for label in LABELS:
                stem = "chr" + label
                receipt = root / stem / "complete.json"
                if receipt.is_file():
                    result = json.loads(receipt.read_text())
                    if result["outputs"] != stamp(output_files(dest, stem)):
                        raise ValueError(f"Output changed: {stem}. Check {receipt}.")
                    print(stem, result["request"]["build"], *(result["counts"].get(k,0) for k in keys),
                          sep="\t", file=out)
        os.replace(temporary, root / "summary.tsv")
    print("Review before using these files:", root / "summary.tsv", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("dir-in", "dir-out", "fasta"):
        parser.add_argument("--" + key, required=True, type=Path)
    parser.add_argument("--gen-format", choices=SUFFIX, required=True)
    parser.add_argument("--grch", choices=("37", "38"), required=True)
    parser.add_argument("--chrom", nargs="*")
    parser.add_argument("--threads", default="4")
    parser.add_argument("--memory", default="4096")
    parser.add_argument("--replace", choices=("TRUE", "FALSE"), default="FALSE")
    parser.add_argument("--vcf-dosage", choices=("AUTO", "DS", "HDS", "GP", "GT"), default="AUTO")
    parser.add_argument("--plink2", default="plink2")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    items = discover(args)
    reference = Reference(args.fasta)
    check_build(reference, args.grch)
    deps = [args.fasta, file(args.fasta, ".fai"), Path(__file__),
            Path(__file__).resolve().parents[2] / "0f" / "ref_alleles.py", Path(__file__).with_name("project.py"),
            Path(__file__).with_name("lift_layout.py")]
    if args.fasta.suffix in (".gz", ".bgz", ".bgzf"):
        deps.append(file(args.fasta, ".gzi"))
    stamp(deps)
    for prefix, paths, label in items:
        reference.contig(chromosome(label))
    print(f"GRCh{args.grch} {args.gen_format} => {args.dir_out} using {args.fasta}: {len(items)} files", flush=True)
    if args.check:
        return
    binary = shutil.which(args.plink2)
    if not binary:
        raise FileNotFoundError(args.plink2)
    deps.append(Path(binary))
    for item in items:
        run_one(args, reference, deps, *item)
    summarize(args.dir_out.resolve())


if __name__ == "__main__":
    main()
