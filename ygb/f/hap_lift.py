"""Build GRCh38 UKB PFILE views from GRCh37 without changing allele order."""

import argparse
import fcntl
import hashlib
import json
import os
import re
import shutil
import tempfile
from collections import Counter
from contextlib import ExitStack
from pathlib import Path

from lift_layout import EXTS, archive_previous_view, link_or_copy, publish_pfile, recover
from project import Reference, batches, chromosome, part, project

PRIMARY = {"chr"+c for c in [*map(str, range(1, 23)), "X", "Y", "MT"]}
DNA = re.compile(r"[ACGT]+")


def companion(prefix, ext):
    # A dataset name may itself contain dots, e.g. chrX.male.
    return prefix.parent / (prefix.name + "." + ext)


def signatures(files):
    return [(str(p.resolve(strict=True)), p.stat().st_size, p.stat().st_mtime_ns) for p in files]


def read_header(reader, out38):
    for line in reader:
        if not line.startswith(("##contig=", "##reference=", "##assembly=")):
            out38.write(line)
        if not line.startswith("##"):
            cols = line.split()
            if cols[:5] != ["#CHROM", "POS", "ID", "REF", "ALT"]:
                raise ValueError("Expected a PLINK PVAR header")
            return cols
    raise ValueError("Empty PVAR")


def source_span(fields, source, group, stem, require_ref=False):
    """Use FASTA to choose a mapping span only. Never reorder PVAR alleles."""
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
    alt_ok = bool(alt != ref and DNA.fullmatch(alt) and seq.startswith(alt.encode(), start))
    # A realigned PFILE can only be shared when REF itself matches both builds.
    # Ambiguous prefix matches in typ/hap remain masked under the legacy span policy.
    if require_ref and not ref_ok:
        return label, -1, False
    # Preserve the established REF span for imputed indels with shared prefixes.
    # For hap/typ neither a double match nor a missing match fixes a unique span.
    if ref == alt or (not ref_ok and not alt_ok) or (ref_ok and alt_ok and group != "imp"):
        return label, -1, False
    use_alt = not ref_ok and alt_ok
    if chrom == "chrX":
        region = part("37", pos)
        code = label.removeprefix("chr")
        if (region != part("37", pos + len(alt if use_alt else ref) - 1)
                or (code in ("XY", "25") and region == "X")
                or (code in ("PAR1", "PAR2") and code != region)
                or (group == "hap" and stem.split(".")[0] == "chrX" and region != "X")):
            return label, -1, False
        label = region
    return label, pos, use_alt


def make_generation(args, group, src, tmp, dest, sources, fingerprint):
    stats = Counter()
    policy = Counter(nonpar_only=1)
    with ExitStack() as stack:
        def output(path):
            return stack.enter_context(path.open("w"))
        b38 = output(dest/"38.pvar")
        srcfile = stack.enter_context(companion(src, "pvar").open())
        header = read_header(srcfile, b38)
        info = header.index("INFO") if "INFO" in header else None
        same_mt = None
        for block in batches(srcfile):
            fields = [line.split() for line in block]
            sites = []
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
                    label, p37, use_alt = row[0], -1, False
                else:
                    label, p37, use_alt = source_span(row, sources[0], group, src.name, args.require_ref)
                span = row[4] if use_alt else row[3]
                sites.append((label, p37, span))
                stats["alt_span"] += use_alt
            coords = project(sites, args.chain, sources[1], tmp, "38", policy)
            for row, (label, p37, span), p38 in zip(fields, sites, coords, strict=True):
                if same_mt and chromosome(label) == "chrMT" and p37 > 0:
                    p38 = p37
                stats["rows"] += 1
                # END follows the validated reference span, independent of allele order.
                if info is not None and "END=" in row[info]:
                    entries = []
                    for item in row[info].split(";"):
                        if item.startswith("END="):
                            if p38 > 0 and item == f"END={p37 + len(span) - 1}":
                                entries.append(f"END={p38 + len(span) - 1}")
                            else:
                                p38 = -1
                        else:
                            entries.append(item)
                    row[info] = ";".join(entries) or "."
                row[1] = str(p38)
                print(*row, sep="\t", file=b38)
                stats["verified37"] += p37 > 0
                stats["verified38"] += p38 > 0
                if p38 > 0 and label in ("X", "PAR1", "PAR2"):
                    stats[f"verified38_{label}"] += 1
    if not stats["rows"]:
        raise ValueError(f"{src}: empty PVAR")
    for ext in ("pgen", "psam", "pgen.pgi"):
        path = companion(src, ext)
        if ext != "pgen.pgi" or path.exists():
            (dest/("data."+ext)).symlink_to(os.path.relpath(path, dest))
    stats["require_ref"] = int(args.require_ref)
    stats["target_ref_mismatch"] = policy["target_ref_mismatch"]
    stats["masked38"] = stats["rows"] - stats["verified38"]
    (dest/"qc.tsv").write_text("metric\tcount\n"+"".join(
        f"{key}\t{stats[key]}\n" for key in ("rows", "verified37", "swapped", "verified38",
            "masked38", "verified38_X", "verified38_PAR1", "verified38_PAR2", "alt_span", "require_ref", "target_ref_mismatch")))
    (dest/"fingerprint.json").write_text(json.dumps(fingerprint, indent=2)+"\n")


def check_links(src, output):
    for ext in ("pgen", "psam", "pgen.pgi"):
        raw, view = companion(src, ext), companion(output, ext)
        if ext == "pgen.pgi" and not raw.exists() and not os.path.lexists(view):
            continue
        if not view.is_symlink() or not view.is_file() or not view.samefile(raw):
            return False
    return True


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
    for directory in (output.parent.resolve(), runtime.resolve()):
        if directory.is_relative_to((data/"37").resolve()):
            raise ValueError(f"Output and runtime must be outside build 37: {directory}")
    if output.parent.resolve() == src.parent.resolve():
        raise ValueError("Source and destination directories coincide")
    state = runtime/group/"state"/stem
    state.mkdir(parents=True, exist_ok=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    raw = [companion(src, ext) for ext in ("pvar", "pgen", "psam")]
    if companion(src, "pgen.pgi").is_file():
        raw.append(companion(src, "pgen.pgi"))
    aligned = src.parent / "ref_qc" / stem / "complete.json"
    args.require_ref = aligned.is_file()
    if args.require_ref:
        metadata = json.loads(aligned.read_text())
        if metadata["request"]["build"] != "37":
            raise ValueError(f"Not aligned to GRCh37: {aligned}")
        if sorted(item[:3] for item in metadata["outputs"]) != sorted(
                [p.name, p.stat().st_size, p.stat().st_mtime_ns] for p in raw):
            raise ValueError(f"Aligned source has changed: {src}. Check ref_qc before projection.")
        raw.append(aligned)
    refs = [args.source_fasta, args.target_fasta]
    deps = [*refs, *(Path(str(r)+".fai") for r in refs), args.chain]
    deps.extend(Path(str(r)+".gzi") for r in refs if str(r).endswith((".gz", ".bgz", ".bgzf")))
    for name in ("samtools", os.environ.get("LIFTOVER_BIN", "liftOver")):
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
        key = hashlib.sha256(b"position-only-v1:" + json.dumps(stamps).encode()).hexdigest()
        receipt = state/"complete.json"
        last = json.loads(receipt.read_text()) if receipt.is_file() else {}
        if (last.get("inputs") == key and check_links(src, output)
                and last.get("outputs") == output_stamps(output) and (state/"qc.tsv").is_file()):
            action = "Already complete"
        else:
            with tempfile.TemporaryDirectory(dir=state) as work:
                tmp = Path(work)
                action = "Projected (original allele order)"
                generation = tmp/"stage"
                generation.mkdir()
                make_generation(args, group, src, tmp, generation, [Reference(p) for p in refs], stamps)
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
                if stamps_out is None or not check_links(src, output):
                    raise ValueError(f"Incomplete output: {output}")
                record = tmp/"complete"
                record.write_text(json.dumps({"inputs": key, "outputs": stamps_out, "action": action})+"\n")
                os.replace(record, receipt)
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
