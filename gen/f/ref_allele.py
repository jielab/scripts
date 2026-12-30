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
from workflow_lock import flock

CRYPT_DIR = Path(__file__).resolve().parents[2] / "0crypt"
sys.path.insert(0, str(CRYPT_DIR))
from reuse_psam import check_psam
from ygb_ids import FORMATS, bgen_info, oxford_ids, receipt as id_receipt, verified

from lift_layout import EXTS, publish_pfile, recover
from project import Reference, chromosome, part

SUFFIX = {"bgen": (".bgen",), "pgen": (".pgen",), "bed": (".bed",), "vcf": (".vcf", ".vcf.gz", ".vcf.bgz", ".vcf.bgzf")}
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
    protected = src.name in FORMATS
    sample_dir = args.dir_samples.resolve() if args.dir_samples else src
    if args.dir_samples and (args.gen_format not in ("bed", "bgen") or args.bed_psam):
        raise ValueError("--dir-samples requires BED or BGEN input without --bed-psam")
    if args.dir_samples and (not sample_dir.is_dir() or sample_dir.is_relative_to(dst)):
        raise ValueError("Provide an existing sample directory outside the PGEN output")
    if protected and (args.bed_psam or args.gen_format != FORMATS[src.name]):
        raise ValueError("In the original YGB directories use coded FAM or SAMPLE only")
    if (dst / ".ygb_phase.json").exists():
        raise ValueError("Cannot align into the released SHAPEIT hap directory")
    inputs = []
    for label in args.chrom or LABELS[:22]:
        if label not in LABELS:
            raise ValueError(f"Invalid chromosome {label}")
        prefix = src / ("chr" + label)
        sample_prefix = sample_dir / prefix.name
        paths = [file(prefix, s) for s in SUFFIX[args.gen_format] if file(prefix, s).exists()]
        if not paths:
            suffixes = {"bed": (".bim", ".fam", ".fam.raw"), "bgen": (".sample", ".sample.raw", ".bgen.bgi"),
                        "pgen": (".psam", ".pvar", ".pvar.zst", ".pgen.pgi")}.get(args.gen_format, ())
            if (any(os.path.lexists(file(prefix, v)) for v in (*SUFFIX[args.gen_format], *suffixes))
                    or (args.dir_samples and any(os.path.lexists(file(sample_prefix, v))
                                                 for v in (".sample", ".fam")))):
                raise ValueError(f"Incomplete {args.gen_format} fileset: {prefix}")
            if args.chrom:
                print(f"SKIP {prefix} (absent)", flush=True)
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
        elif args.gen_format == "bgen":
            paths.append(file(sample_prefix, ".sample"))
        elif args.gen_format == "bed":
            paths.extend([file(prefix, ".bim"), file(sample_prefix, ".fam")])
            if args.bed_psam:
                check_psam(args.bed_psam, src, paths)
                paths.extend([args.bed_psam, file(args.bed_psam, ".json")])
            elif src.name == "typ.bed.raw" and not args.dir_samples and not id_receipt(paths[2]).exists():
                raise ValueError("Raw typed data require --bed-psam from ../0crypt/reuse_psam.py. Do not import raw IDs.")
        for p in paths:
            if not p.is_file() or not p.stat().st_size:
                raise ValueError(f"Missing/empty input {p}")
        if args.gen_format in ("bed", "bgen") and not args.bed_psam:
            samples = paths[-1]
            if protected or args.dir_samples or file(samples, ".raw").exists() or id_receipt(samples).exists():
                verified(samples, paths[:-1])
                paths.append(id_receipt(samples))
        inputs.append((prefix, paths, label.split(".")[0]))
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


def bed_refs(path, sequence, plink, refs, bim):
    """Choose REF by sequence. Only original A1-first BEDs can resolve ties by order."""
    # Temporary row IDs also support duplicate and missing rsIDs.
    with refs.open("w") as out, path.open() as src, bim.open("w") as b:
        for i, line in enumerate(src, 1):
            fields = line.split()
            name = fields[1] = f"v{i}"
            print(*fields, sep="\t", file=b)
            pos, a1, a2 = int(fields[3]), fields[4].upper(), fields[5].upper()
            if pos < 1 or not (DNA.fullmatch(a1) and DNA.fullmatch(a2)) or a1 == a2:
                continue
            for allele in (a1, a2):
                if sequence.startswith(allele.encode(), pos - 1):
                    print(name, allele, sep="\t", file=out)
                    break
    if not refs.stat().st_size:
        raise ValueError(f"No FASTA matches for {path}")


def restore_bim_names(bim, pvar):
    tmp = pvar.with_suffix(".names")
    with bim.open() as source, pvar.open() as f, tmp.open("w") as out:
        i = 0
        for line in f:
            if line.startswith("#"):
                out.write(line)
                continue
            i += 1
            row = line.split()
            src = next(source, None)
            if not src or row[2] != f"v{i}":
                raise ValueError(f"BED row order changed at {i}")
            row[2] = src.split()[1]
            print(*row, sep="\t", file=out)
        if next(source, None) is not None:
            raise ValueError("Missing BED rows after PLINK import")
    os.replace(tmp, pvar)


def audit(before, after, label, sequence, plink, dest, build=None, first=False):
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
            if expected == "chrX" and build:
                region = part(str(build), pos)
                is_x = plink_code(label) in ("X", "X.male")
                allowed = {"X"} if is_x else {"XY", region}
                if (region == "X") != is_x or plink_code(ch) not in allowed:
                    raise ValueError(f"chr{label} row {n}: {ch}:{pos} is inconsistent with {label} ({region})")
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
            if first and status in ("AMBIGUOUS_INDEL", "AMBIGUOUS_REF_MISMATCH"):
                if ref != old[4][0]:
                    raise ValueError(f"BIM A1 tie-break failed at row {n} in {before}")
                stats["A1_TIEBREAK"] += 1
            if first and status == "VERIFIED":
                stats["A1_UNIQUE" if ref == old[4][0] else "A2_UNIQUE"] += 1
            if first and status == "NOT_REASSIGNED":
                raise ValueError(f"Unique FASTA match was not applied at row {n} in {before}")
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


def hap_reference_paths(args, prefix):
    root = args.hap_typ_ref
    return (root / (prefix.name + ".pvar"), root / "ref_qc" / prefix.name / "complete.json")


def matches_alignment_fasta(fasta, request):
    """Allow an in-place move to 1hgp/37/fasta/ only if the FASTA and index stamps still match."""
    saved = Path(request["fasta"])
    if saved.exists():
        if not fasta.samefile(saved):
            return False
    elif not (saved.parts[-3:] == ("1hgp", "37", "GRCH37.fasta.gz")
              and fasta == saved.parent / "fasta" / saved.name):
        return False
    files = [fasta, file(fasta, ".fai")]
    return [row[1:] for row in request["inputs"][:2]] == [row[1:] for row in stamp(files)]


def validate_typed_source(args, prefix):
    path, receipt = hap_reference_paths(args, prefix)
    meta = json.loads(receipt.read_text())
    req = meta["request"]
    if (req["build"] != "37" or req["mode"] != "bed" or not req.get("ref_first")
            or not matches_alignment_fasta(args.fasta, req)
            or stamp([path])[0] not in meta["outputs"]):
        raise ValueError(f"Need the original audited 37/typ PVAR, BED A1 policy and same FASTA: {path}")
    return path


def hap_refs(args, prefix, imported, sequence, tmp):
    # This option is for typed markers in the original GRCh37 hap release.
    # Fail closed if the typed anchor is stale, incomplete, ambiguous by ID,
    # or incompatible with a unique FASTA match. Never use it on imputed data.
    path = validate_typed_source(args, prefix)
    typed = {}
    for chrom, pos, name, ref, alts in variants(path, args.plink2):
        if not name or name in (".","0") or name in typed:
            raise ValueError(f"Missing or repeated typed marker ID in {path}")
        typed[name] = plink_code(chrom), pos, ref, alts
    seen = set()
    n_tie = n_flip = 0
    refs = tmp / "hap.refs"
    with refs.open("w") as out:
        for ch, pos, name, ref, alts in variants(imported, args.plink2):
            if name in seen or name not in typed or len(alts) != 1:
                raise ValueError(f"Missing, duplicate or multiallelic hap marker: {name}")
            seen.add(name)
            chrom, bp, want, other = typed[name]
            pair = [ref, alts[0]]
            if (chrom != plink_code(ch) or pos != bp or bp < 1 or ref == alts[0]
                    or sorted(pair) != sorted([want, *other])
                    or not all(DNA.fullmatch(a) for a in pair)):
                raise ValueError(f"Typed/hap marker conflict: {name} {ch}:{pos}")
            matches = [a for a in pair if sequence.startswith(a.encode(), pos-1)]
            if want not in matches:
                raise ValueError(f"Typed REF does not match GRCh37: {name} {ch}:{pos}")
            if len(matches) == 2:
                n_tie += 1
                n_flip += ref != want
            print(name, want, sep="\t", file=out)
    if not seen:
        raise ValueError(f"No matched typed markers for {prefix}")
    return refs, n_tie, n_flip


def check_hap_refs(refs, actual, plink):
    with refs.open() as expected:
        for row, rec in zip_longest(expected, variants(actual, plink)):
            if not row or not rec or row.split() != [rec[2], rec[3]]:
                raise ValueError(f"Post-write REF does not match typed markers: {actual}")


def align(args, reference, prefix, paths, label, tmp):
    # XY/PAR use the physical X sequence. PLINK does all genotype recoding.
    sequence = reference.sequence(chromosome(label))
    if args.ref_first:
        refs = tmp / "ref.tsv"
        bed_refs(paths[1], sequence, args.plink2, refs, tmp / "row.bim")
        assign = ["--ref-allele", "force", refs, "2", "1"]
    else:
        types = {plink_code(label)}
        if chromosome(label) == "chrX":
            types.update(("X", "XY", "PAR1", "PAR2"))
        fa = tmp / "chrom.fa"
        with fa.open("wb") as out:
            for code in sorted(types):
                out.write((">" + code + "\n").encode())
                for offset in range(0, len(sequence), 65536):
                    out.write(sequence[offset:offset+65536] + b"\n")
        assign = ["--fa", fa, "--ref-from-fa", "force"]
    if args.gen_format == "bgen":
        # Pure PLINK autoconversion avoids a second unneeded full PGEN rewrite.
        # Always specify the chromosome-specific coded sample, even with embedded IDs.
        n_bgen, m_bgen, embedded = bgen_info(paths[0])
        stage = tmp / "import"
        cmd = [args.plink2, "--bgen", paths[0], "ref-first", "--sample", paths[1],
               "--oxford-single-chr", plink_code(label), "--threads", args.threads,
               "--memory", args.memory, "--out", stage]
        if plink_code(label) == "X":
            cmd.append("--lax-chrx-import")
        subprocess.run(cmd, check=True)
        before = file(stage, ".pvar")
        if args.hap_typ_ref:
            refs, n_tie, n_flip = hap_refs(args, prefix, before, sequence, tmp)
            assign = ["--ref-allele", "force", refs, "2", "1"]
        samples = oxford_ids(paths[1])
        opts = ["--pfile", stage]
    elif args.gen_format == "vcf":
        opts, samples = vcf_options(paths[0], args.vcf_dosage)
        if chromosome(label) == "chrX":
            opts.append("--lax-chrx-import")
        before = paths[0]
    else:
        before, samples = paths[1], sample_ids(paths[2])
        opts = (["--pfile", prefix] if args.gen_format == "pgen" else
                ["--bed", paths[0], "--bim", before, "--fam", paths[2]])
        if args.bed_psam:
            check_psam(args.bed_psam, prefix.parent, paths[:3])
            samples = sample_ids(args.bed_psam)
            opts = ["--bed", paths[0], "--bim", before, "--psam", args.bed_psam]
        if args.ref_first:
            opts = ["--bed", paths[0], "--bim", tmp / "row.bim",
                    *(["--psam", args.bed_psam] if args.bed_psam else ["--fam", paths[2]])]
        if before.suffix == ".zst":
            opts.append("vzs")
    cmd = [args.plink2, *opts, *assign, "--make-pgen",
           "--indiv-sort", "none", "--threads", args.threads, "--memory", args.memory, "--out", tmp / "data"]
    subprocess.run(cmd, check=True)
    count = 0
    for count, pair in enumerate(zip_longest(samples, sample_ids(tmp / "data.psam")), 1):
        if pair[0] != pair[1]:
            raise ValueError(f"Sample ID/order changed at row {count} in {prefix}")
    if args.ref_first:
        restore_bim_names(before, tmp / "data.pvar")
    stats = audit(before, tmp / "data.pvar", label, sequence, args.plink2, tmp, args.grch, args.ref_first)
    if args.gen_format == "bgen":
        if args.hap_typ_ref:
            check_hap_refs(refs, tmp / "data.pvar", args.plink2)
            if stats["AMBIGUOUS_INDEL"] != n_tie or stats["review"] != n_tie:
                raise ValueError(f"Unexpected GRCh37 REF audit status for {prefix}")
            stats["TYP_TIEBREAK"] = n_tie
            stats["TYP_TIE_CHANGED"] = n_flip
        if (count, stats["variants"]) != (n_bgen, m_bgen):
            raise ValueError(f"BGEN header differs from output dimensions: {prefix}")
        stats["embedded_bgen_ids"] = int(embedded)
        if stats["NOT_REASSIGNED"]:
            raise ValueError(f"Unresolved unique FASTA match: {prefix}")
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
        flock(lock, fcntl.LOCK_EX)
        recover(dest, prefix.name)
        inputs = [*deps, *paths]
        if args.hap_typ_ref:
            inputs.extend(hap_reference_paths(args, prefix))
        key = dict(build=args.grch, source=str(prefix), fasta=str(args.fasta), mode=args.gen_format,
                   dosage=args.vcf_dosage, ref_first=args.ref_first, inputs=stamp(inputs))
        if args.hap_typ_ref:
            key["hap_typ_ref"] = str(args.hap_typ_ref)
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
            "AMBIGUOUS_INDEL", "AMBIGUOUS_REF_MISMATCH", "MISMATCH", "NOT_REASSIGNED", "INVALID_POSITION", "NON_SEQUENCE", "A1_TIEBREAK", "A1_UNIQUE", "A2_UNIQUE", "embedded_bgen_ids", "TYP_TIEBREAK", "TYP_TIE_CHANGED")
    with (root / ".summary.lock").open("a") as lock:
        flock(lock, fcntl.LOCK_EX)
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
    parser.add_argument("--dir-samples", type=Path, help="Coded FAM/SAMPLE directory, default --dir-in")
    parser.add_argument("--bed-psam", type=Path, help="Validated PSAM from ../0crypt/reuse_psam.py")
    parser.add_argument("--ref-first", action="store_true", help="Use YGB BIM A1 for GRCh37 FASTA ties")
    parser.add_argument("--hap-typ-ref", type=Path, help="Audited 37/typ directory for GRCh37 hap BGEN")
    args = parser.parse_args()
    if args.hap_typ_ref:
        args.hap_typ_ref = args.hap_typ_ref.resolve(strict=True)
        src = args.dir_in.resolve(strict=True)
        if (args.gen_format != "bgen" or args.grch != "37" or src.name != "hap.bgen🈲"
                or src.parent.name != "37" or args.hap_typ_ref != src.parent / "typ"
                or args.dir_out.resolve() != src.parent / "hap"):
            parser.error("--hap-typ-ref requires 37/hap.bgen🈲, 37/typ and 37/hap")
    if args.gen_format == "bgen":
        args.ref_first = False  # PLINK's BGEN import already uses ref-first.
    if (args.ref_first or args.bed_psam) and (args.gen_format != "bed" or args.grch != "37"):
        parser.error("--ref-first/--bed-psam require GRCh37 BED input")
    args.fasta = args.fasta.absolute()
    items = discover(args)
    if not items:
        print("SKIP no selected inputs", flush=True)
        return
    reference = Reference(args.fasta)
    check_build(reference, args.grch)
    deps = [args.fasta, file(args.fasta, ".fai"), Path(__file__),
            Path(__file__).resolve().parents[2] / "0f" / "ref_alleles.py", Path(__file__).with_name("project.py"),
            Path(__file__).with_name("lift_layout.py")]
    if args.gen_format in ("bed", "bgen"):
        deps.append(CRYPT_DIR / "ygb_ids.py")
    if args.bed_psam:
        deps.append(CRYPT_DIR / "reuse_psam.py")
    if args.fasta.suffix in (".gz", ".bgz", ".bgzf"):
        deps.append(file(args.fasta, ".gzi"))
    stamp(deps)
    for prefix, paths, label in items:
        reference.contig(chromosome(label))
        if args.hap_typ_ref:
            validate_typed_source(args, prefix)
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
    os.umask(0o077)
    main()
