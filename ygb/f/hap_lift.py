"""Build GRCh38 UKB PFILE views from GRCh37 with genotype-safe allele calibration."""

import argparse
import fcntl
import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
from collections import Counter
from contextlib import ExitStack
from pathlib import Path

from lift_layout import (EXTS, archive_old_item, archive_old_jobs, archive_previous_view,
                         link_or_copy, publish_pfile, recover)
from project import Reference, batches, chromosome, part, project

PRIMARY = {"chr"+c for c in [*map(str, range(1, 23)), "X", "Y", "MT"]}
DNA = re.compile(r"[ACGT]+")


def companion(prefix, ext):
    # A dataset name may itself contain dots, e.g. chrX.male.
    return prefix.parent / (prefix.name + "." + ext)


def sample_ids(path):
    with path.open() as src:
        for line in src:
            if not line.startswith("##"):
                break
        cols = line.lstrip("#").split()
        iid = cols.index("IID")
        fid = cols.index("FID") if "FID" in cols else None
        sid = cols.index("SID") if "SID" in cols else None
        for line in src:
            fields = line.split()
            yield (fields[fid] if fid is not None else "0", fields[iid],
                   fields[sid] if sid is not None else "0")


def signatures(files):
    return [(str(p.resolve(strict=True)), p.stat().st_size, p.stat().st_mtime_ns) for p in files]


def read_header(reader, out37, out38):
    for line in reader:
        if out37:
            out37.write(line)
        if not line.startswith(("##contig=", "##reference=", "##assembly=")):
            out38.write(line)
        if not line.startswith("##"):
            cols = line.split()
            if cols[:5] != ["#CHROM", "POS", "ID", "REF", "ALT"]:
                raise ValueError("Expected a PLINK PVAR header")
            return cols
    raise ValueError("Empty PVAR")


def calibrate(fields, source, group, stem, info, stats):
    label, bp, _, ref, alt = fields[:5]
    pos = int(bp)
    chrom = chromosome(label)
    if group == "hap" and stem in ("chrX", "chrXY"):
        expected = {"X", "23"} if stem == "chrX" else {"XY", "25", "PAR1", "PAR2"}
        if label.removeprefix("chr") not in expected:
            raise ValueError(f"{stem}: unexpected chromosome {label}")
    if pos < 1 or chrom not in PRIMARY or not ref or not DNA.fullmatch(ref):
        return label, -1, False
    seq = source.sequence(chrom)
    start = pos - 1
    ref_ok = seq.startswith(ref.encode(), start)
    flip = False
    if group != "imp" and alt != ref and DNA.fullmatch(alt):
        alt_ok = seq.startswith(alt.encode(), start)
        if ref_ok == alt_ok:
            return label, -1, False
        flip = alt_ok
        if flip and info is not None and fields[info] not in (".", "PR"):
            # Allele-specific annotations cannot be moved to the other allele unchanged.
            stats["annotated_swap_masked"] += 1
            return label, -1, False
    elif not ref_ok or ref == alt:
        return label, -1, False
    if chrom == "chrX":
        region = part("37", pos)
        code = label.removeprefix("chr")
        if (region != part("37", pos + len(alt if flip else ref) - 1)
                or (code in ("XY", "25") and region == "X")
                or (code in ("PAR1", "PAR2") and code != region)
                or (group == "hap" and stem.split(".")[0] == "chrX" and region != "X")):
            return label, -1, False
        label = region
    return label, pos, flip


def recode(src, tmp, dest, args):
    out = tmp/"recoded"
    cmd = ["plink2", "--pgen", companion(src, "pgen"), "--psam", companion(src, "psam"),
           "--pvar", tmp/"indexed.pvar", "--threads", str(args.threads), "--memory", str(args.memory),
           "--ref-allele", "force", tmp/"swap.tsv", "2", "1", "--make-pgen", "--out", out]
    subprocess.run(cmd, check=True)
    with (dest/"37.pvar").open() as expected, out.with_suffix(".pvar").open() as actual:
        variants = (line.split() for line in actual if not line.startswith("#"))
        targets = (line.split() for line in expected if not line.startswith("#"))
        for i, (v, target) in enumerate(zip(variants, targets, strict=True), 1):
            if v[:3] != ["1", str(i), f"v{i}"] or v[3:5] != target[3:5]:
                raise ValueError(f"{src}: PLINK changed variant order or alleles at row {i}")
    for a, b in zip(sample_ids(companion(src, "psam")), sample_ids(out.with_suffix(".psam")), strict=True):
        if a != b:
            raise ValueError(f"{src}: PLINK changed sample order")
    out.with_suffix(".pgen").replace(dest/"data.pgen")
    out.with_suffix(".log").replace(dest/"plink.log")
    if companion(out, "pgen.pgi").exists():
        companion(out, "pgen.pgi").replace(dest/"data.pgen.pgi")


def make_generation(args, group, src, tmp, dest, sources, fingerprint):
    stats = Counter()
    policy = Counter(nonpar_only=1)
    with ExitStack() as stack:
        def output(path):
            return stack.enter_context(path.open("w"))
        b38 = output(dest/"38.pvar")
        b37 = indexed = swaps = None
        if group != "imp":
            b37 = output(dest/"37.pvar")
            indexed = output(tmp/"indexed.pvar")
            indexed.write("#CHROM\tPOS\tID\tREF\tALT\n")
            swaps = output(tmp/"swap.tsv")
        srcfile = stack.enter_context(companion(src, "pvar").open())
        header = read_header(srcfile, b37, b38)
        info = header.index("INFO") if "INFO" in header else None
        same_mt = None
        for block in batches(srcfile):
            fields = [line.split() for line in block]
            sites = []
            metadata = []
            for row in fields:
                if len(row) != len(header):
                    raise ValueError(f"{src}: PVAR field count disagrees with header")
                if chromosome(row[0]) == "chrMT" and same_mt is None:
                    # UKB mitochondrial positions require rCRS, while UCSC hg19 chrM differs.
                    try:
                        for r in sources:
                            r.contig("chrMT")
                    except ValueError:
                        same_mt = False
                    else:
                        seq = sources[0].sequence("chrMT")
                        same_mt = (hashlib.md5(seq).hexdigest() == "c68f52674c9fb33aef52dcf399755519"
                                   and seq == sources[1].sequence("chrMT"))
                if chromosome(row[0]) == "chrMT" and not same_mt:
                    label, p37, flip = row[0], -1, False
                else:
                    label, p37, flip = calibrate(row, sources[0], group, src.name, info, stats)
                ref = row[4] if flip else row[3]
                sites.append((label, p37, ref))
                metadata.append(flip)
            coords = project(sites, args.chain, sources[1], tmp, "38", policy)
            for row, (label, p37, ref), p38, flip in zip(fields, sites, coords, metadata, strict=True):
                if same_mt and chromosome(label) == "chrMT" and p37 > 0:
                    p38 = p37
                stats["rows"] += 1
                if indexed is not None:
                    i = stats["rows"]
                    print(1, i, f"v{i}", row[3], row[4], sep="\t", file=indexed)
                    if flip:
                        print(f"v{i}", ref, sep="\t", file=swaps)
                        row[3], row[4] = row[4], row[3]
                        if info is not None and row[info] == "PR":
                            row[info] = "."
                    row[1] = str(p37)
                    print(*row, sep="\t", file=b37)
                # END is coordinate-dependent. Only a verified full REF span can be transferred.
                if info is not None and "END=" in row[info]:
                    entries = []
                    for item in row[info].split(";"):
                        if item.startswith("END="):
                            if p38 > 0 and item == f"END={p37 + len(ref) - 1}":
                                entries.append(f"END={p38 + len(ref) - 1}")
                            else:
                                p38 = -1
                        else:
                            entries.append(item)
                    row[info] = ";".join(entries) or "."
                row[1] = str(p38)
                print(*row, sep="\t", file=b38)
                stats["verified37"] += p37 > 0
                stats["swapped"] += flip
                stats["verified38"] += p38 > 0
                if p38 > 0 and label in ("X", "PAR1", "PAR2"):
                    stats[f"verified38_{label}"] += 1
    if not stats["rows"]:
        raise ValueError(f"{src}: empty PVAR")
    if stats["swapped"]:
        recode(src, tmp, dest, args)
    else:
        for ext in ("pgen", "pgen.pgi"):
            path = companion(src, ext)
            if path.exists():
                (dest/("data."+ext)).symlink_to(os.path.relpath(path, dest))
    (dest/"data.psam").symlink_to(os.path.relpath(companion(src, "psam"), dest))
    stats["masked38"] = stats["rows"] - stats["verified38"]
    (dest/"qc.tsv").write_text("metric\tcount\n"+"".join(
        f"{key}\t{stats[key]}\n" for key in ("rows", "verified37", "swapped", "verified38",
            "masked38", "verified38_X", "verified38_PAR1", "verified38_PAR2", "annotated_swap_masked")))
    (dest/"fingerprint.json").write_text(json.dumps(fingerprint, indent=2)+"\n")


def reusable_legacy(src, group, data, raw_files, dependencies):
    """Recognize the receipt format and calculation shipped in ygb_HPC_lift_impute."""
    root = data/(group+"-lift")/src.name
    current = root/"current"
    if not current.is_symlink() or not re.fullmatch(r"[0-9a-f]{64}", os.readlink(current)):
        return None
    generation = root/os.readlink(current)
    if generation.is_symlink() or not (generation/"fingerprint.json").is_file():
        return None
    try:
        previous = json.loads((generation/"fingerprint.json").read_text())
        if hashlib.sha256(json.dumps(previous).encode()).hexdigest() != generation.name:
            return None
        # Previous receipts have file stats, not source hashes. Only accept the two
        # calculation files from the preceding distributed archive (tar stores seconds).
        release_files = {"hap_lift.py": (16988, 1797000121), "project.py": (7215, 1796999770)}
        seen = set()
        external = []
        for path, size, ns in previous:
            name = Path(path).name
            if name in release_files:
                if (size, ns // 1_000_000_000) != release_files[name]:
                    return None
                seen.add(name)
            else:
                external.append((path, size, ns))
        if seen != release_files.keys() or external != signatures([*raw_files, *dependencies]):
            return None
        qc = dict(line.split("\t") for line in (generation/"qc.tsv").read_text().splitlines()[1:])
        total, mapped, swapped = (int(qc[k]) for k in ("rows", "verified38", "swapped"))
        if total <= 0 or int(qc["masked38"]) != total-mapped or not 0 <= swapped <= total:
            return None
        if swapped and not (generation/"plink.log").is_file():
            return None
        if (generation/"data.pgen").samefile(companion(src, "pgen")) != (swapped == 0):
            return None
        if not (generation/"data.psam").samefile(companion(src, "psam")):
            return None
        expected = ["data.pgen", "data.psam", "38.pvar", "qc.tsv"]
        if group != "imp":
            expected.append("37.pvar")
        if not all((generation/f).stat().st_size > 0 for f in expected):
            return None
        # Confirm row and allele correspondence before promoting the previous PGEN/PVAR.
        with companion(src, "pvar").open() as original, (generation/"38.pvar").open() as lifted:
            left = (line.split()[:5] for line in original if not line.startswith("#"))
            right = (line.split()[:5] for line in lifted if not line.startswith("#"))
            rows = positive = flips = 0
            for a, b in zip(left, right, strict=True):
                if a[0] != b[0] or a[2] != b[2]:
                    return None
                if a[3:] != b[3:]:
                    if a[3:] != b[3:][::-1]:
                        return None
                    flips += 1
                p = int(b[1])
                if p < 1 and p != -1:
                    return None
                rows += 1
                positive += p > 0
            if (rows, positive, flips) != (total, mapped, swapped):
                return None
        return generation
    except (OSError, ValueError, TypeError, KeyError, IndexError):
        return None


def output_stamps(prefix):
    result = {}
    for ext in EXTS:
        path = companion(prefix, ext)
        if ext == "pgen.pgi" and not os.path.lexists(path):
            continue
        if not path.is_file():
            return None
        result[ext] = [*signatures([path])[0], os.readlink(path) if path.is_symlink() else None]
    return result


def publish(args):
    data, group, stem, runtime = args.data, args.group, args.stem, args.runtime
    src = data/"37"/group/stem
    output = data/"38"/group/stem
    if (output.parent/".chm-imputation.json").exists():
        raise ValueError(f"Refusing to replace phased imputation at {output.parent}")
    if output.parent.resolve() == src.parent.resolve():
        raise ValueError("Source and destination directories coincide")
    state = runtime/group/"state"/stem
    state.mkdir(parents=True, exist_ok=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    raw = [companion(src, ext) for ext in ("pvar", "pgen", "psam")]
    if companion(src, "pgen.pgi").is_file():
        raw.append(companion(src, "pgen.pgi"))
    refs = [args.source_fasta, args.target_fasta]
    deps = [*refs, *(Path(str(r)+".fai") for r in refs), args.chain]
    deps.extend(Path(str(r)+".gzi") for r in refs if str(r).endswith((".gz", ".bgz", ".bgzf")))
    for name in ("plink2", "samtools", os.environ.get("LIFTOVER_BIN", "liftOver")):
        binary = shutil.which(name)
        if binary is None:
            raise FileNotFoundError(name)
        deps.append(Path(binary))
    with ExitStack() as locks:
        lock = locks.enter_context((state/"lock").open("a"))
        fcntl.flock(lock, fcntl.LOCK_EX)
        # Also serialize against an already running previous-version worker.
        old_lock = data/(group+"-lift")/stem/"lock"
        if old_lock.is_file():
            try:
                old = locks.enter_context(old_lock.open("r"))
            except FileNotFoundError:
                pass
            else:
                fcntl.flock(old, fcntl.LOCK_EX)
        recover(output.parent, stem)
        inputs = [*raw, *deps, Path(__file__), Path(__file__).with_name("project.py")]
        stamps = signatures(inputs)
        key = hashlib.sha256(json.dumps(stamps).encode()).hexdigest()
        receipt = state/"complete.json"
        last = json.loads(receipt.read_text()) if receipt.is_file() else {}
        if last.get("inputs") == key and last["outputs"] == output_stamps(output) and (state/"qc.tsv").is_file():
            action = "Already complete"
        else:
            generation = reusable_legacy(src, group, data, raw, deps)
            with tempfile.TemporaryDirectory(dir=state) as work:
                tmp = Path(work)
                if generation is None:
                    action = "Projected"
                    generation = tmp/"stage"
                    generation.mkdir()
                    make_generation(args, group, src, tmp, generation, [Reference(p) for p in refs], stamps)
                else:
                    action = "Reused verified previous result"
                if signatures(inputs) != stamps:
                    raise ValueError(f"Inputs changed during liftOver: {src}")
                if not receipt.exists():
                    archive_previous_view(output.parent, stem, state, data, runtime/"legacy")
                publish_pfile(src, generation, output.parent)
                for name in ("37.pvar", "qc.tsv", "plink.log"):
                    if (generation/name).is_file():
                        metadata = tmp/("save-"+name)
                        link_or_copy((generation/name).resolve(), metadata)
                        os.replace(metadata, state/name)
                    else:
                        (state/name).unlink(missing_ok=True)
                stamps_out = output_stamps(output)
                if stamps_out is None:
                    raise ValueError(f"Incomplete output: {output}")
                record = tmp/"complete"
                record.write_text(json.dumps({"inputs": key, "outputs": stamps_out, "action": action})+"\n")
                os.replace(record, receipt)
        archive_old_item(data, group, stem, runtime)
        archive_old_jobs(data, runtime)
    print(f"{action}: {output}.pvar; QC {state}/qc.tsv", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("data", "source-fasta", "target-fasta", "chain", "runtime"):
        parser.add_argument("--"+option, type=Path, required=True)
    for option in ("threads", "memory"):
        parser.add_argument("--"+option, type=int, required=True)
    parser.add_argument("--group", choices=["hap", "typ", "imp"], required=True)
    parser.add_argument("--stem", required=True)
    args = parser.parse_args()
    args.data = args.data.resolve(strict=True)
    args.runtime = args.runtime.resolve()
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", args.stem):
        raise ValueError(f"Invalid PFILE basename: {args.stem}")
    publish(args)


if __name__ == "__main__":
    main()
