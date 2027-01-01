"""Run phased YGB imputation in the native coordinates of the Lalli et al. panel."""

import argparse
import gzip
import bisect
import contextlib
import fcntl
import hashlib
import json
import os
import re
import resource
import shlex
import shutil
import subprocess as sp
import sys
import tempfile
import time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from functools import cache
from itertools import groupby, zip_longest
from pathlib import Path

import pysam
# In a queued worker the lock module comes from the frozen f/ directory.
sys.path.append(str(Path(__file__).resolve().parents[2] / "0f"))
from workflow_lock import flock as shared_flock
import impute_info as quality
from impute_info import PANEL, choose_reference, check_reference, index_for
from project import PAR, Reference, batches, part, project

HERE = Path(__file__).resolve().parents[1]
PLAN_FORMAT = "ygb-impute-72-v1"


def data_root():
    return Path(os.getenv("IMP_DATA", "/work/sph-huangj/data/gen/ygb"))


def work_root(explicit=None):
    default = Path(os.getenv("ANALYSIS_ROOT", "/work/sph-huangj/analysis")) / "gen/impute"
    return Path(explicit or os.getenv("IMP_WORK") or default).expanduser().resolve()


def read_plan(path):
    data = json.loads(path.read_text())
    if data.get("format") != PLAN_FORMAT:
        raise ValueError(f"{path}: incompatible plan. Start with a separate empty work directory.")
    return data


def auto_prepare_root(work, name):
    cfg = work / name / "config.json"
    if cfg.is_file():
        return read_plan(cfg).get("prepare_root")
    sibling = work.with_name("impute-prepare")
    cfg = sibling / name / "config.json"
    if cfg.is_file() and json.loads(cfg.read_text()).get("format") == PLAN_FORMAT:
        return str(sibling.resolve())
    return None


def run(*args, **kwargs):
    return sp.run(list(map(str, args)), check=True, **kwargs)


def pipe(commands, output=None):
    """Propagate failures from every stage; close intermediate pipe FDs in the parent."""
    with contextlib.ExitStack() as ctx:
        dst = sp.PIPE if callable(output) else (ctx.enter_context(open(output, "wb")) if output else None)
        procs = []
        prev = None
        for i, cmd in enumerate(commands):
            proc = ctx.enter_context(
                sp.Popen(
                    list(map(str, cmd)),
                    stdin=prev,
                    stdout=dst if i + 1 == len(commands) else sp.PIPE,
                )
            )
            if prev is not None:
                prev.close()
            prev = proc.stdout
            procs.append(proc)
        if callable(output):
            try:
                output(prev)
            finally:
                prev.close()
        for proc in reversed(procs):
            if proc.wait():
                raise RuntimeError(f"Command failed ({proc.returncode}): {proc.args}")


def segment_chrom(seg):
    return "chrX" if seg in ("X", "PAR1", "PAR2") else "chr" + seg


def segment_file(seg):
    return "chrXY" if seg in ("PAR1", "PAR2") else segment_chrom(seg)


def plan_samples(psam, plan, chrom, batch_size, pilot_rows):
    """Keep PGEN row IDs stable through selection, PLINK export and publication."""
    redacted = re.compile(r"redacted[0-9]*", re.IGNORECASE)
    sex_names = {"M": "1", "F": "2", "MALE": "1", "FEMALE": "2"}
    groups = defaultdict(list)
    counts = Counter()
    with (
        psam.open() as src,
        (plan / "source.psam").open("w") as full,
        (plan / "eligible.ids").open("w") as eligible,
        (plan / "cohort.psam").open("w") as cohort,
        (plan / "release.psam").open("w") as release,
    ):
        for file_line, line in enumerate(src, 1):
            if not line.strip():
                continue
            release.write(line)
            if not line.startswith("##"):
                columns = line.lstrip("#").split()
                break
        else:
            raise ValueError(f"{psam}: missing PSAM header")
        if "IID" not in columns:
            raise ValueError(f"{psam}: missing IID column")
        iid = columns.index("IID")
        sex_col = columns.index("SEX") if "SEX" in columns else None
        print("#IID", "SEX", sep="\t", file=full)
        print("#IID", "SEX", sep="\t", file=cohort)
        for file_line, line in enumerate(src, file_line + 1):
            fields = line.split()
            if not fields:
                continue
            counts["source"] += 1
            row = counts["source"]
            internal = f"s{row}"
            if len(fields) < len(columns):
                raise ValueError(f"{psam}: incomplete PSAM record at file line {file_line}")
            sex = fields[sex_col] if sex_col is not None else "0"
            # YGB hap PSAMs use -1 ... -247, with no PHENO1 on autosomes.
            placeholder = redacted.fullmatch(fields[iid]) or (
                re.fullmatch(r"-[1-9]\d*", fields[iid]) and
                ("FID" in columns and fields[columns.index("FID")] == fields[iid]) and
                (sex.upper() in {"NA", "0", "."} or any(redacted.fullmatch(v) for v in fields))
            )
            if placeholder:
                print(internal, "0", sep="\t", file=full)
                counts["redacted"] += 1
                continue
            # PLINK uses 1/2 for male/female and 0 for an unknown sex.
            sex = sex_names.get(sex.upper(), sex)
            numeric_sex = sex if sex in ("1", "2") else "0"
            print(internal, numeric_sex, sep="\t", file=full)
            print(internal, file=eligible)
            if pilot_rows and row > pilot_rows:
                continue
            if chrom == "X" and numeric_sex == "0":
                raise ValueError(f"{psam}: non-redacted sample has unknown SEX on non-PAR X "
                                 f"(file line {file_line}, source PSAM row {row}); check the sample's sex")
            print(internal, numeric_sex, sep="\t", file=cohort)
            release.write(line)
            batch = (row - 1) // batch_size + 1
            ploidy = "male" if chrom == "X" and numeric_sex == "1" else "diploid"
            groups[batch, ploidy].append(internal)
            counts["selected"] += 1
    if not groups:
        raise ValueError(f"{psam}: no eligible samples in the requested PSAM rows")
    summary = dict(source=counts["source"], redacted=counts["redacted"],
                   eligible=counts["source"] - counts["redacted"], selected=counts["selected"])
    print(f"{psam.name}: {counts['source']} rows, {counts['selected']} for imputation, "
          f"{counts['redacted']} placeholders", flush=True)
    return groups, summary


def stamp(p):
    st = Path(p).stat()
    return [str(Path(p).resolve()), st.st_size, st.st_mtime_ns]


def verify_bcf(path):
    eof = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
    with open(path, "rb") as f:
        if os.fstat(f.fileno()).st_size > len(eof):
            f.seek(-len(eof), 2)
            if f.read() == eof:
                return
    raise ValueError(f"Truncated BCF or missing BGZF EOF: {path}")


def index(path, threads=1):
    verify_bcf(path)
    run("bcftools", "index", "-f", "--threads", max(1, threads - 1), path)
    n = int(run("bcftools", "index", "-n", path, capture_output=True).stdout)
    if not n:
        raise ValueError(f"Empty variant file {path}")
    return n


def read_ids(path):
    return Path(path).read_text().splitlines()


def write_ids(path, ids):
    Path(path).write_text("".join(x + "\n" for x in ids))


def hashfile(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


WORKFLOW_FILES = ("impute.sh", "f/ref_paths.sh", "f/imputation.py", "f/project.py",
                  "f/impute_info.py", "f/impute_hds.py", "f/workflow_lock.py")


def workflow_source(rel):
    if rel == "f/workflow_lock.py" and HERE.name != SNAPSHOT:
        return HERE.parent / "0f/workflow_lock.py"
    return HERE / rel
SNAPSHOT = "workflow.chr"
DEFAULT_BATCH = 100_000
# Resource changes do not alter the cohort, anchors, panel, or window coordinates.
RUN_SETTINGS = {"threads", "memory_gb", "request_memory", "queue", "hours", "merge_workers", "window_workers", "batch", "check_hds"}


def freeze_workflow(plan, code):
    """Keep queued workers independent of later edits in the scripts directory."""
    dest = plan / SNAPSHOT
    if all((dest / rel).is_file() and hashfile(dest / rel) == expected
           for rel, expected in code.items()):
        return
    with tempfile.TemporaryDirectory(dir=plan) as tmp:
        frozen = Path(tmp) / SNAPSHOT
        (frozen / "f").mkdir(parents=True)
        for rel, expected in code.items():
            shutil.copy2(workflow_source(rel), frozen / rel)
            if hashfile(frozen / rel) != expected:
                raise RuntimeError(f"Source changed during submission: {rel}. Retry the command.")
        previous = None
        if dest.exists():
            previous = plan / (SNAPSHOT + ".previous")
            number = 1
            while previous.exists():
                number += 1
                previous = plan / f"{SNAPSHOT}.previous.{number}"
            dest.rename(previous)
        try:
            frozen.rename(dest)
        except OSError:
            if previous is not None:
                previous.rename(dest)
            raise


def attach_preparation(plan, c):
    """Use only complete matching inputs; never create or repair a cache from run."""
    root = Path(c["prepare_root"]) / plan.name
    cfg = root / "config.json"
    if not cfg.is_file():
        raise ValueError(f"{root}: no prepare plan. Run prepare first.")
    saved = read_plan(cfg)
    if saved.get("prepare_root"):
        raise ValueError(f"{root}: expected a standalone prepare directory")
    for key in ("source", "panel", "fasta", "chain", "maps", "build", "segments",
                "names", "pilot_samples", "window_bp", "buffer_bp", "inputs", "tools"):
        if saved.get(key) != c.get(key):
            raise ValueError(f"{root}: incompatible prepare cache ({key})")
    for name in ("source.psam", "cohort.psam", "release.psam", "grch38.bcf.fai"):
        if hashfile(root / name) != hashfile(plan / name):
            raise ValueError(f"{root}: sample or reference mismatch: {name}")
    for seg in c["segments"]:
        if not prepared(root, saved, seg):
            raise ValueError(f"{root}/{seg}: wait for prepare to finish")


def gen_plan(args, chrom, work):
    kin = Path(args.dir_in).resolve(strict=True)
    if not any(os.path.lexists(kin/f"chr{chrom}.{ext}") for ext in ("pgen","pvar","psam","pgen.pgi","pvar.zst")):
        if getattr(args, "poe_release", None):
            raise ValueError(f"Missing requested phase input: {kin}/chr{chrom}")
        print(f"SKIP chr{chrom}: absent at {kin}")
        return None
    output = Path(args.dir_out).resolve()
    ref = Path(os.environ["IMP_REF"]).resolve()
    segs = ["PAR1", "PAR2"] if chrom == "XY" else [chrom]
    name = "chr" + chrom
    native = segment_chrom(segs[0])
    # Keep the same dependency paths on a verified resume, even if e.g. a
    # separate PAR reference was subsequently installed.
    where = work
    if args.pilot_samples:
        where /= f"pilot-{args.pilot_samples}" + ("-whole" if args.whole_chrom else "")
    prior = where / name / "config.json"
    old = read_plan(prior) if prior.exists() else None
    panel, maps = choose_reference(ref, chrom, old)
    fasta = os.path.abspath(os.environ["IMP_FASTA38"])
    chain = Path(os.environ["IMP_CHAIN_DIR"]).resolve() / "hs1ToHg38.over.chain.gz"
    panel_index = index_for(panel)
    deps = [panel, panel_index, chain, fasta, fasta+".fai"]
    if fasta.endswith((".gz", ".bgz", ".bgzf")):
        deps.append(fasta+".gzi")
    deps.extend(maps.values())
    deps.extend(kin / (name+e) for e in (".pgen", ".psam", ".pvar"))
    if (kin / (name+".pgen.pgi")).is_file():
        deps.append(kin / (name+".pgen.pgi"))
    for item in deps:
        if not Path(item).is_file() or not Path(item).stat().st_size or Path(str(item)+".aria2").exists():
            raise ValueError(f"Missing or incomplete input: {item}")
    tools = {}
    for name_of_tool in ("impute5", "bcftools", "plink2", "liftOver", "samtools"):
        resolved = shutil.which(name_of_tool)
        if not resolved:
            raise FileNotFoundError(f"Missing executable in PATH: {name_of_tool}")
        tools[name_of_tool] = stamp(resolved)
    conf = dict(format=PLAN_FORMAT, source=str(kin), output=str(output), panel=str(panel), fasta=fasta,
                chain=str(chain), maps=maps, build="38", segments=segs, names=[name],
                threads=args.threads, memory_gb=args.memory_gb, request_memory=args.request_memory,
                hours=args.hours, batch=args.batch,
                queue=args.queue, pilot_samples=args.pilot_samples,
                window_bp=(2**31 - 1 if args.whole_chrom else args.window_bp), buffer_bp=args.buffer_bp,
                check_hds=getattr(args, "check_hds", False),
                tools=tools,
                inputs={str(x): stamp(x) for x in deps},
                code={rel: hashfile(workflow_source(rel)) for rel in WORKFLOW_FILES})
    if getattr(args, "poe_release", None):
        from impute_archive import phase_files
        conf["poe_release"] = args.poe_release
        if chrom in ("X", "XY"):
            conf["poe_scope"] = "typed_sites_only"
        rel = "f/impute_archive.py"
        conf["code"][rel] = hashfile(workflow_source(rel))
        for item in phase_files(name):
            conf["inputs"][str(kin / item)] = stamp(kin / item)
    if getattr(args, "dir_prepare", None):
        cache = Path(args.dir_prepare).expanduser().resolve()
        if args.pilot_samples:
            cache /= f"pilot-{args.pilot_samples}" + ("-whole" if args.whole_chrom else "")
        conf["prepare_root"] = str(cache)
    if str(panel_index) != str(panel) + ".csi":
        conf["panel_index"] = str(panel_index)
    if args.bcf_level != 1:
        conf["bcf_level"] = args.bcf_level
    if getattr(args, "window_workers", 0):
        conf["window_workers"] = args.window_workers
    if args.merge_workers:
        conf["merge_workers"] = args.merge_workers
    if args.pilot_samples:
        tag = f"pilot-{args.pilot_samples}" + ("-whole" if args.whole_chrom else "")
        work = work / tag
    plan = work / name
    plan.mkdir(parents=True, exist_ok=True)
    if (plan / "config.json").is_file():
        saved = read_plan(plan / "config.json")
        if saved.get("poe_release") != conf.get("poe_release"):
            raise ValueError(f"{plan}: inconsistent POE release. Use the original work and output paths.")
        if saved.get("prepare_root") != conf.get("prepare_root"):
            raise ValueError(f"{plan}: use the original --dir-prepare or a separate --dir-work")
        prior_inputs = saved.get("inputs", {})
        changed = [k for k in conf if k not in RUN_SETTINGS | {"code", "inputs"} and saved.get(k) != conf[k]]
        if "bcf_level" in saved and "bcf_level" not in conf:
            changed.append("bcf_level")
        if prior_inputs != conf["inputs"]:
            changed.append("inputs")
        if changed:
            raise ValueError(f"{plan}: existing plan differs in {', '.join(changed)}. "
                             "Resume with its original settings or use another work and output directory.")
        # Repartition only after verifying that no previous jobs still own these files.
        for field in ("tasks", "batch_jobs", "sample_counts"):
            conf[field] = saved[field]
        return plan, conf
    if any(plan.iterdir()):
        raise ValueError(f"{plan}: existing work without config.json. Restore its config before resuming.")
    (plan / "logs").mkdir(exist_ok=True)
    assembly = Reference(fasta)
    with (plan / "grch38.bcf.fai").open("w") as index_file:
        print(native, *assembly.index[assembly.contig(native)], sep="\t", file=index_file)
    psam = kin / (name + ".psam")
    groups, sample_counts = plan_samples(psam, plan, chrom, args.batch, args.pilot_samples)
    conf["sample_counts"] = sample_counts
    write_batches(plan, conf, groups)
    freeze_workflow(plan, conf["code"])
    atomic_json(plan / "config.json", conf)
    return plan, conf


def atomic_json(path, value):
    with tempfile.NamedTemporaryFile(dir=path.parent, mode="w", delete=False) as file:
        json.dump(value, file, indent=1)
    os.replace(file.name, path)


def write_batches(plan, c, groups, reuse=()):
    """Partition by original PSAM row. Keep completed old chunks only after ID verification."""
    size = c["batch"]
    used, finished = defaultdict(set), defaultdict(list)
    for seg, name, ploidy in reuse:
        d = plan / seg
        ids = read_ids(d / (name + ".ids"))
        if not ids:
            raise ValueError(f"Empty prior sample list: {seg}/{name}")
        number = (int(ids[0][1:]) - 1) // size + 1
        key = seg, number, ploidy
        remaining = set(ids)
        if (len(remaining) != len(ids) or not remaining.issubset(groups.get((number, ploidy), ()))
                or used[key].intersection(remaining)):
            raise ValueError(f"{seg}/{name}: old IDs overlap or cross a requested batch boundary. "
                             "Keep the previous --batch value.")
        qc = json.loads((d / name / "qc.json").read_text())
        panel = json.loads((quality.prepared_dir(plan, c, seg) / "qc.json").read_text())
        if qc["samples"] != len(ids) or qc["sites"] != panel["retained_panel"]:
            raise ValueError(f"{seg}/{name}: inconsistent completed batch counts")
        with pysam.VariantFile(d / name / "result.bcf") as vf:
            if list(vf.header.samples) != ids:
                raise ValueError(f"{seg}/{name}: completed BCF and sample list differ")
        used[key].update(remaining)
        finished[key].append([seg, name, ploidy])

    tasks, jobs, counts = [], defaultdict(list), Counter()
    for (number, ploidy), ids in groups.items():
        counts[number] += len(ids)
        for seg in c["segments"]:
            d = plan / seg
            d.mkdir(exist_ok=True)
            key = seg, number, ploidy
            for item in finished[key]:
                jobs[number].append(len(tasks))
                tasks.append(item)
            ids_left = [sid for sid in ids if sid not in used[key]]
            if not ids_left:
                continue
            name = f"batch{number:03d}.n{size}.{ploidy}"
            path = d / (name + ".ids")
            if (d/name).exists():
                raise ValueError(f"Untracked batch result {d/name}. Existing files preserved.")
            if path.exists():
                if read_ids(path) != ids_left:
                    raise ValueError(f"Unexpected previous sample list {path}. Existing files preserved.")
            else:
                with tempfile.NamedTemporaryFile(dir=d, mode="w", delete=False) as fh:
                    fh.writelines(sid + "\n" for sid in ids_left)
                os.replace(fh.name, path)
            jobs[number].append(len(tasks))
            tasks.append([seg, name, ploidy])
    if sum(counts.values()) != c["sample_counts"]["selected"]:
        raise ValueError(f"{plan}: sample partition count mismatch")
    c["tasks"] = tasks
    c["batch_jobs"] = [jobs[i] for i in sorted(jobs)]
    end = min(c["sample_counts"]["source"], c["pilot_samples"] or c["sample_counts"]["source"])
    with tempfile.NamedTemporaryFile(dir=plan, mode="w", delete=False) as f:
        print("batch", "first_psam_row", "last_psam_row", "n_samples", sep="\t", file=f)
        for i in sorted(jobs):
            print(f"{i:03d}", (i-1)*size+1, min(i*size,end), counts[i], sep="\t", file=f)
    os.replace(f.name, plan / "batches.tsv")


def repartition(plan, old, c):
    # Recreate only the small sample lists. Never run the panel preparation here.
    source = Path(c["source"]) / (plan.name + ".psam")
    with tempfile.TemporaryDirectory(dir=plan) as tmp:
        groups, counts = plan_samples(source, Path(tmp), plan.name[3:], c["batch"], c["pilot_samples"])
        if counts != old["sample_counts"]:
            raise ValueError(f"{plan}: cohort size changed")
        for name in ("source.psam", "cohort.psam", "release.psam", "eligible.ids"):
            if hashfile(Path(tmp)/name) != hashfile(plan/name):
                raise ValueError(f"{plan/name}: original sample membership or order changed")
    reuse = [item for item in old["tasks"] if batch_complete(plan, item)]
    if not (plan/"batches.previous.tsv").exists():
        shutil.copy2(plan/"batches.tsv", plan/"batches.previous.tsv")
    write_batches(plan, c, groups, reuse)
    print(f"{plan.name}: {len(old['batch_jobs'])} -> {len(c['batch_jobs'])} batches, "
          f"{len(reuse)} completed filesets retained. Prepared panels unchanged.", flush=True)


def batch_complete(plan, item):
    folder = plan / item[0] / item[1]
    if not folder.exists():
        return False
    if not all(nonempty(folder / f) for f in ("qc.json", "result.bcf", "result.bcf.csi")):
        raise ValueError(f"Partial batch at {folder}. Restore it or move it aside before retrying.")
    return True


def select_records(panel, chrom, start, end, stats):
    for _, records in groupby(panel.fetch(chrom, start - 1, end), key=lambda r: r.pos):
        same_position = list(records)
        r = same_position[0]
        if r.pos < start or r.stop > end:
            continue
        stats["native_position"] += 1
        if len(same_position) != 1 or len(r.alleles) != 2:
            stats["multi_position"] += 1
            continue
        if (
            set("".join(r.alleles)) - set("ACGT")
            or abs(len(r.ref) - len(r.alts[0])) >= 50
        ):
            stats["allele_filter"] += 1
            continue
        ac = r.info["AC"][0]
        if not 0 < ac < r.info["AN"]:
            continue
        yield r


def check_anchor_pvar(path, seg, complete, anchors, rows):
    """PLINK must change allele indices and phased calls together, then sort by native POS."""
    code = "1" if seg.startswith("PAR") else seg
    expected = sorted((anchors[int(key[1:]) - 1][0], key) for key in complete)
    swapped = 0
    with path.open() as handle:
        records = (line.split()[:5] for line in handle if not line.startswith("#"))
        for pos, key in expected:
            i = int(key[1:]) - 1
            ref = anchors[i][1]
            a, b = rows[i]
            alt = b if ref == a else a
            if ref not in (a, b) or next(records, None) != [code, str(pos), key, ref, alt]:
                raise ValueError(f"{seg}: PLINK anchor differs from panel at {key} {pos} {ref}/{alt}")
            swapped += ref != a
        if next(records, None) is not None:
            raise ValueError(f"{seg}: unexpected extra PLINK anchors")
    return swapped


def prepare(plan, c, seg, out):
    source = Path(c["source"]) / segment_file(seg)
    chrom = segment_chrom(seg)
    # Project XY/PAR on X, and keep a distinct partition in both assemblies.
    label = seg if seg.startswith("PAR") else chrom
    ref38 = Reference(c["fasta"])
    lookup = defaultdict(list)
    rows = []
    with Path(str(source) + ".pvar").open() as f:
        for line in f:
            if line.startswith("#"):
                continue
            original, pos, _, a, b = line.split()[:5]
            pos = int(pos)
            if original.removeprefix("chr") not in (
                {"X", "23"}
                if seg == "X"
                else {"XY", "25", "PAR1", "PAR2"}
                if seg.startswith("PAR")
                else {seg}
            ):
                raise ValueError(f"Unexpected CHROM {original} in {source}")
            rows.append((a, b))
            if pos < 1 or (chrom == "chrX" and part(c["build"], pos) != seg):
                continue
            if {a, b} in ({"A", "T"}, {"C", "G"}):
                continue
            lookup[(pos, tuple(sorted((a, b))))].append(len(rows) - 1)
    stats = Counter(nonpar_only=(seg == "X"))
    anchors = {}
    seen = set()
    last_projected = 0
    stats["grch38_backward_steps"] = 0
    with pysam.VariantFile(c["panel"], index_filename=c.get("panel_index", c["panel"] + ".csi")) as panel:
        end = panel.header.contigs[chrom].length
        start = 1
        if seg == "X":
            start, end = PAR["hs1"][0][1] + 1, PAR["hs1"][1][0] - 1
        if seg.startswith("PAR"):
            start, end = PAR["hs1"][int(seg[-1]) - 1]
        refbcf = out / "ref.bcf"
        with pysam.VariantFile(
            str(refbcf), "wb", header=panel.header, threads=2
        ) as target:
            print(f"prepare {seg}: reading {c['panel']} at {chrom}:{start}-{end}", flush=True)
            # Bound the memory used for variant projection, independently of sample batches.
            for block_no, block in enumerate(batches(
                select_records(panel, chrom, start, end, stats), 10_000
            ), 1):
                if block_no == 1 or block_no % 10 == 0:
                    print(f"prepare {seg}: native position {block[-1].pos:,}, "
                          f"{stats['native_position']:,} positions examined", flush=True)
                sites = [(label, r.pos, r.ref) for r in block]
                positions = project(sites, c["chain"], ref38, out, "38", stats)
                for r, srcpos in zip(block, positions, strict=True):
                    if srcpos < 1:
                        continue
                    if srcpos in seen:
                        stats["second_projection_to_same_position"] += 1
                        continue
                    seen.add(srcpos)
                    stats["grch38_backward_steps"] += srcpos < last_projected
                    last_projected = srcpos
                    r.id = f"{srcpos}@{r.id or '.'}"
                    target.write(r)
                    hits = lookup.get((srcpos, tuple(sorted(r.alleles))), [])
                    if len(hits) == 1:
                        i = hits[0]
                        if i in anchors:
                            raise ValueError(
                                f"Multiple reference matches to target row {i + 1}"
                            )
                        anchors[i] = (r.pos, r.ref)
    from impute_info import write_order
    write_order(out, seen)
    print(f"prepare {seg}: {stats['grch38_backward_steps']} backward steps after projection, "
          "one GRCh38 order shared by all sample batches", flush=True)
    del seen
    stats["retained_panel"] = index(refbcf, c["threads"])
    if len(anchors) < 2:
        raise ValueError(
            f"{seg}: only {len(anchors)} allele-matched phased anchors; inspect input build/PAR"
        )
    write_ids(out / "extract.ids", ("v" + str(i + 1) for i in anchors))
    with (
        (out / "target.pvar").open("w") as pv,
        (out / "ref-alleles").open("w") as alleles,
    ):
        pv.write("#CHROM\tPOS\tID\tREF\tALT\n")
        for i, (a, b) in enumerate(rows):
            pos, ref = anchors.get(i, (1, None))
            key = "v" + str(i + 1)
            # All X PAR samples are diploid. Use an autosome code for PLINK export.
            code = "1" if seg.startswith("PAR") else seg
            print(code, pos, key, a, b, sep="\t", file=pv)
            if ref is not None:
                print(key, ref, sep="\t", file=alleles)
                stats["flip_ref_alt"] += a != ref
    # Fix one marker set for the source PFILE, including rows outside a pilot.
    # PLINK reads the original PGEN using row IDs and native-coordinate labels.
    # hh-missing also excludes invalid heterozygous male hardcalls on non-PAR X.
    target = ["--pgen", str(source) + ".pgen", "--psam", plan / "source.psam",
              "--pvar", out / "target.pvar", "--extract", out / "extract.ids"]
    run("plink2", *target, "--keep", plan / "eligible.ids", "--geno", "0", "hh-missing", "--write-snplist",
        "--out", out / "complete", *plink_options(c))
    complete = read_ids(out / "complete.snplist")
    positions = sorted(anchors[int(key[1:]) - 1][0] for key in complete)
    stats["matched_anchors"] = len(anchors)
    stats["anchors"] = len(positions)
    stats["excluded_incomplete_anchors"] = len(anchors) - len(positions)
    if len(positions) < 2:
        raise ValueError(f"{seg}: only {len(positions)} complete anchors among {len(anchors)} matched sites in the source cohort")
    # Non-overlapping output cores; extend buffers to carry actual flanking anchors
    # through centromeres and other marker deserts without crossing ploidy boundaries.
    windows = []
    for lo in range(start, end + 1, c["window_bp"]):
        hi = min(end, lo + c["window_bp"] - 1)
        ileft = max(0, bisect.bisect_left(positions, lo) - 10)
        iright = min(len(positions) - 1, bisect.bisect_right(positions, hi) + 9)
        windows.append(
            (
                lo,
                hi,
                max(start, min(lo - c["buffer_bp"], positions[ileft])),
                min(end, max(hi + c["buffer_bp"], positions[iright])),
            )
        )
    (out / "windows.json").write_text(json.dumps(windows))
    # Sort once in native order and swap allele indices and phased genotypes together.
    run(
        "plink2",
        "--pgen",
        str(source) + ".pgen",
        "--psam",
        plan / "source.psam",
        "--keep", plan / "cohort.psam",
        "--pvar",
        out / "target.pvar",
        "--extract",
        out / "complete.snplist",
        "--ref-allele",
        "force",
        out / "ref-alleles",
        "2",
        "1",
        "--sort-vars",
        "--make-pgen",
        "--out",
        out / "anchors",
        *plink_options(c),
    )
    stats["flipped_complete_anchors"] = check_anchor_pvar(
        out / "anchors.pvar", seg, complete, anchors, rows
    )
    stats["verified_anchors"] = len(complete)
    (out / "target.pvar").unlink()
    (out / "qc.json").write_text(json.dumps(stats, indent=2))


def plink_options(c):
    return ["--threads", c["threads"], "--memory", int(c["memory_gb"] * 1024 * 0.65)]


def check_batch_anchors(pvar, target, chrom, ploidy):
    # GT comparisons use bcftools genotype syntax. Unphased homozygotes are safe.
    invalid = 'GT~"[/|]"' if ploidy == "male" else 'GT="hap" || GT="0/1" || GT="1/0"'
    valid = run("bcftools", "query", "-e", f'GT="mis" || ({invalid})',
                "-f", "%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\n", target,
                capture_output=True, text=True).stdout
    with pvar.open() as f:
        expected = (line.split()[:5] for line in f if not line.startswith("#"))
        for i, (row, record) in enumerate(zip_longest(expected, valid.splitlines()), 1):
            if row is None or record is None or record.split("\t") != [chrom, *row[1:]]:
                raise ValueError(f"{target}: anchor row {i} differs from PVAR or has missing GT, "
                                 "incorrect ploidy or an unphased heterozygote")


def window_parallelism(c, samples, windows):
    """Allow two normal-sized windows only with ample memory and CPU."""
    if (c.get("window_workers") == 1 or c["threads"] < 20 or c["memory_gb"] < 160
            or samples > 100000 or len(windows) < 2):
        return 1
    try:
        available = int(Path("/proc/meminfo").read_text().split("MemAvailable:")[1].split()[0]) << 10
        for line in Path("/proc/self/cgroup").read_text().splitlines():
            if line.startswith("0::"):
                root = Path("/sys/fs/cgroup")
                group = root / line[3:].lstrip("/")
                while group.is_relative_to(root):
                    cap = group / "memory.max"
                    if cap.exists() and (limit := cap.read_text().strip()) != "max":
                        available = min(available, int(limit) - int((group / "memory.current").read_text()))
                    group = group.parent
        return 2 if available >= 160 * 1024**3 else 1
    except (OSError, ValueError, IndexError):
        return 1


def window_groups(jobs, workers):
    # Extra flanking anchors can extend a single buffer across a centromere.
    # Drain the pool around such windows without serializing the chromosome.
    def normal(job):
        _, (_, _, left, right) = job
        return right - left + 1 <= 7_000_000
    for regular, group in groupby(jobs, normal):
        chunk = list(group)
        yield (workers if regular and len(chunk) > 1 else 1), chunk


def ordered_windows(compute, jobs, workers):
    """Bound temporary BCFs and finish the oldest window before refilling."""
    if workers == 1:
        yield from map(compute, jobs)
        return
    from collections import deque
    from itertools import islice
    jobs = iter(jobs)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        pending = deque(pool.submit(compute, job) for job in islice(jobs, workers))
        while pending:
            yield pending.popleft().result()
            for job in jobs:
                pending.append(pool.submit(compute, job))
                break


def impute_batch(plan, c, item, out):
    from impute_info import OrderedBatch
    seg, name, ploidy = item
    d = plan / seg
    ready = quality.prepared_dir(plan, c, seg)
    chrom = segment_chrom(seg)
    ids = read_ids(d / (name + ".ids"))
    run(
        "plink2",
        "--pfile",
        ready / "anchors",
        "--keep",
        d / (name + ".ids"),
        "--export",
        "bcf",
        "id-paste=iid",
        "--out",
        out / "calls",
        *plink_options(c),
    )
    rename = out / "chroms"
    rename.write_text(f"{'1' if seg.startswith('PAR') else seg}\t{chrom}\n")
    target = out / "target.bcf"
    pipe(
        [
            ["bcftools", "annotate", "--rename-chrs", rename, "-Ou", out / "calls.bcf"],
            ["bcftools", "+fill-tags", "-Ob1", "--threads", c["threads"], "--", "-t", "AC,AN"],
        ],
        target,
    )
    # Exclude invalid sites from the streamed metadata, then require an exact
    # match to all anchors. This checks GT and REF/ALT in a single BCF scan.
    check_batch_anchors(ready / "anchors.pvar", target, chrom, ploidy)
    n = index(target, c["threads"])
    with pysam.VariantFile(target) as v:
        if list(v.header.samples) != ids:
            raise ValueError("PLINK target sample order changed")
    if n != json.loads((ready / "qc.json").read_text())["anchors"]:
        raise ValueError(f"{seg}/{name}: batch export changed the shared anchor count")
    (out / "calls.bcf").unlink()
    logs = out / "logs"
    logs.mkdir()
    gmap = c["maps"][seg]
    write_seconds = 0
    windows = json.loads((ready / "windows.json").read_text())
    workers = window_parallelism(c, len(ids), windows)
    projection_threads = c["threads"] // workers

    def compute(job):
        i, (lo, hi, left, right) = job
        print(f"impute5 {seg}/{name}: core {i+1} {chrom}:{lo}-{hi}, "
              f"buffer {left}-{right}, {len(ids)} samples", flush=True)
        native = out / f"native.{i:04d}.bcf"
        run(
            "impute5",
            "--h",
            ready / "ref.bcf",
            "--g",
            target,
            "--m",
            gmap,
            "--r",
            f"{chrom}:{lo}-{hi}",
            "--buffer-region",
            f"{chrom}:{left}-{right}",
            "--o",
            native,
            "--l",
            logs / f"{i}.log",
            "--threads",
            per_window,
            "--seed", "42",
            "--out-ap-field",
            "--no-out-gp-field",
            *(["--haploid"] if ploidy == "male" else []),
        )
        verify_bcf(native)
        return native, lo, hi

    # Only the caller touches the shared reference iterator and ordered writer.
    with (pysam.VariantFile(ready / "ref.bcf", drop_samples=True, threads=min(4, projection_threads)) as reference,
          OrderedBatch(plan, ready, out, chrom, ids, dict(c, threads=projection_threads)) as stream):
        def nonempty():
            for i, bounds in enumerate(windows):
                lo, hi, _, _ = bounds
                if any(lo <= r.pos <= hi for r in reference.fetch(chrom, lo - 1, hi)):
                    yield i, bounds

        for width, jobs in window_groups(nonempty(), workers):
            per_window = c["threads"] // width
            print(f"{seg}/{name}: {width} window workers, {per_window} threads each, "
                  f"cores {jobs[0][0]+1}-{jobs[-1][0]+1}", flush=True)
            with contextlib.closing(ordered_windows(compute, jobs, width)) as results:
                for native, lo, hi in results:
                    started = time.monotonic()
                    stream.add(native, (r for r in reference.fetch(chrom, lo - 1, hi) if lo <= r.pos <= hi))
                    write_seconds += time.monotonic() - started
        closing = time.monotonic()
    write_seconds += time.monotonic() - closing
    megabytes = (out/"result.bcf").stat().st_size / 1e6
    print(f"{seg}/{name}: projection and BCF write {megabytes:.1f} MB in {write_seconds:.1f} s "
          f"({megabytes/max(write_seconds,1e-6):.2f} MB/s), excluding IMPUTE5 and indexing", flush=True)
    print(f"{seg}/{name}: {stream.count} projected sites, {stream.displaced} deferred, "
          f"{stream.peak} peak pending, {stream.revisited} reread by offset", flush=True)
    total = index(out / "result.bcf", c["threads"])
    expected = json.loads((ready / "qc.json").read_text())["retained_panel"]
    if total != expected:
        raise ValueError(f"Batch row count {total} != reference {expected}")
    target.unlink()
    Path(str(target) + ".csi").unlink()
    (out / "qc.json").write_text(
        json.dumps({"samples": len(ids), "complete_anchors": n, "sites": total,
                    "deferred": stream.displaced, "peak_pending": stream.peak,
                    "reread": stream.revisited, "bcf_mb": megabytes,
                    "projection_write_seconds": write_seconds, "bcf_level": stream.level, **stream.score_qc})
    )


def merge_inputs(files, directory, c):
    """Fit the file and index handles for bcftools merge within the worker limit."""
    limit, _ = resource.getrlimit(resource.RLIMIT_NOFILE)
    fan_in = len(files) if limit == resource.RLIM_INFINITY else max(2, (limit - 32) // 2)
    level = 0
    while len(files) > fan_in:
        merged = []
        for i in range(0, len(files), fan_in):
            group = files[i : i + fan_in]
            if len(group) == 1:
                merged.append(group[0])
                continue
            path = directory / f"merge-{level}-{i}.bcf"
            listing = path.with_suffix(".list")
            write_ids(listing, map(str, group))
            run("bcftools", "merge", "-l", listing, "-m", "none", "-i", "-",
                "-Ob1", "--threads", c["threads"], "-o", path)
            index(path, c["threads"])
            merged.append(path)
        files = merged
        level += 1
    return files


def checkpoint_id(path):
    # A shared filesystem can have different device numbers on different nodes.
    import stat
    st = path.lstat()
    if not stat.S_ISREG(st.st_mode) or not st.st_size:
        raise ValueError(f"Expected a nonempty checkpoint file: {path}")
    return [path.name, st.st_ino, st.st_size, st.st_mtime_ns]


def reusable(marker, outputs, inputs):
    try:
        saved = json.loads(marker.read_text())
        if saved != [inputs, [checkpoint_id(p) for p in outputs]]:
            return False
        for path in outputs:
            if path.suffix == ".bcf":
                verify_bcf(path)
    except (FileNotFoundError, ValueError):
        return False
    print(f"Resume: reuse {marker.stem}", flush=True)
    return True


@contextlib.contextmanager
def checkpoint(marker, outputs, dependencies=()):
    """Caller holds the chromosome lock. Only a committed receipt permits reuse."""
    inputs = [checkpoint_id(p) for p in dependencies]
    if reusable(marker, outputs, inputs):
        yield False
        return
    marker.unlink(missing_ok=True)
    for path in outputs:
        path.unlink(missing_ok=True)
    yield True
    for path in outputs:
        if path.suffix == ".bcf":
            verify_bcf(path)
    atomic_json(marker, [inputs, [checkpoint_id(p) for p in outputs]])


def merge_regions(cmds, path, chrom, length, threads, raw, seg, level, max_workers=8, positions=None):
    """Split on POS only. Keep all alleles at a boundary in one shard."""
    workers = min(8, max_workers, threads // 3)
    if workers < 2 or cmds[0][1] != "merge" or not length:
        writer_threads = max(1, threads - len(cmds) - (max(0,(threads - 2)//3) if len(cmds) > 1 else 0))
        table = Path(str(path) + ".info.tsv.gz")
        with checkpoint(path.with_suffix(".serial.json"), [path, table]) as build:
            if build:
                pipe(cmds, lambda stream: quality.annotate(stream, path, raw, seg, level,
                                                           writer_threads, 1, 2**31 - 1))
        return [table]
    if positions and positions.is_file():
        # Balance by retained site count, keeping POS-based ownership of indels.
        from array import array
        pos = array("I")
        pos.frombytes(positions.read_bytes())
        n = min(len(pos), workers * 4)
        if not n or not pos[0] or pos[-1] > length:
            raise ValueError(f"Invalid GRCh38 partition for {chrom}")
        cuts = [1] + [pos[i*len(pos)//n] for i in range(1,n)] + [length+1]
        if any(a >= b for a, b in zip(cuts, cuts[1:])):
            raise ValueError(f"Non-increasing shard boundaries for {chrom}")
        spans = [(a, b-1) for a, b in zip(cuts, cuts[1:])]
    else:
        width = (length + workers * 4 - 1) // (workers * 4)
        spans = [(a, min(length, a+width-1)) for a in range(1, length+1, width)]
    parts = [path.with_suffix(f".{start}-{end}.bcf") for start, end in spans]
    tables = [Path(str(p) + ".info.tsv.gz") for p in parts]
    marker = path.with_suffix(".concat.json")
    if reusable(marker, [path, *tables], []):
        return tables
    marker.unlink(missing_ok=True)
    # Report completion as workers finish, but concatenate in genomic order.
    started = time.monotonic()
    def one(span):
        start, end = span
        region = f"{chrom}:{start}-{end}"
        dest = path.with_suffix(f".{start}-{end}.bcf")
        local = [list(cmd) for cmd in cmds]
        local[0].extend(["--regions-overlap", "0", "-r", region])
        # Compression shares the per-pipeline CPU budget.
        local[0][local[0].index("--threads")+1] = "0"
        writers = max(1, threads // workers - len(local))
        with checkpoint(dest.with_suffix(".json"), [dest, Path(str(dest) + ".info.tsv.gz")]) as build:
            if build:
                pipe(local, lambda stream: quality.annotate(stream, dest, raw, seg, level, writers, start, end))
        return dest
    with ThreadPoolExecutor(max_workers=workers) as pool:
        pending = {pool.submit(one, span): span for span in spans}
        for i, future in enumerate(as_completed(pending), 1):
            future.result()
            start, end = pending[future]
            print(f"merged {chrom}:{start}-{end} ({i}/{len(spans)}, "
                  f"{time.monotonic()-started:.0f}s elapsed)", flush=True)
    path.unlink(missing_ok=True)
    run("bcftools", "concat", "--naive", "-o", path, *parts)
    verify_bcf(path)
    atomic_json(marker, [[], [checkpoint_id(p) for p in [path, *tables]]])
    for part_path in parts:
        part_path.unlink()
    return tables


def merge_segment(plan, c, seg, files, directory, order, iids, ordered, target):
    """Label samples in the merge header, so release needs no chromosome-wide reheader."""
    listing, hdr, ren = (directory / s for s in ("files.list", "merged.hdr", "rename"))
    raw = quality.inputs(plan, c, seg, directory)
    write_ids(listing, map(str, files))
    ren.write_text("FORMAT/AP\tHDS\n")
    merge = ["bcftools", "merge", "--no-version", "-l", listing, "-m", "none", "-i", "-"]
    header_cmd = ([*merge, "--print-header"] if len(files) > 1
                  else ["bcftools", "view", "--no-version", "-h", files[0]])
    header = run(*header_cmd, capture_output=True, text=True).stdout.splitlines()
    columns = header.pop().split("\t")
    actual = columns[9:]
    if len(actual) != len(order) or set(actual) != set(order):
        raise ValueError(f"{seg}: merged input sample set mismatch")
    # --use-header assigns the labels by input column. X ploidy batches still
    # need one permutation into cohort order, using the NEW labels.
    names = dict(zip(order, iids, strict=True))
    # Preserve dictionary order for a streamed BCF reheader. The original
    # per-batch scalars are restored as an ordered vector after sample merge.
    header = [quality.INFO_HEADER if line.startswith("##INFO=<ID=INFO,") else
              quality.AF_HEADER if line.startswith("##INFO=<ID=AF,") else
              re.sub(r"^(##FORMAT=<ID=AP,Number=)[12],", r"\g<1>.,", line)
              for line in header if not line.startswith(("##reference=", "##assembly="))]
    header += ["##reference=GRCh38", "##imputation_panel=" + PANEL,
               "##ygb_info_order=" + ",".join(quality.labels(c, seg)),
               "\t".join(columns[:9] + [names[s] for s in actual])]
    write_ids(hdr, header)
    # Bound aggregate reader handles and decompression buffers on large arrays.
    limit, _ = resource.getrlimit(resource.RLIMIT_NOFILE)
    max_fd = 8 if limit == resource.RLIM_INFINITY else max(1, (limit - 32) // (2 * len(files) + 12))
    threads = c["threads"]
    workers = min(max_fd, c.get("merge_workers") or 8, max(1, c["memory_gb"] // 8))
    with pysam.VariantFile(files[0]) as src:
        chrom = segment_chrom(seg)
        contig = src.header.contigs[chrom] if chrom in src.header.contigs else None
        # Split non-PAR X by site, never by sex. Each region sees every
        # haploid/diploid input and the same sample permutation. PARs stay separate.
        length = contig.length if contig and (seg.isdigit() or seg == "X") else None
    readers = max(0, (threads - 2) // 3)
    if len(files) > 1:
        cmds = [[*merge, "--use-header", hdr, "--threads", readers, "-Ou"]]
    else:
        # Reheader on an uncompressed stream avoids a second compression pass.
        cmds = [["bcftools", "view", "--no-version", "-Ou", files[0]],
                ["bcftools", "reheader", "-h", hdr, "-"]]
    cmds.append(["bcftools", "annotate", "--no-version", "--rename-annots", ren, "-Ou"])
    if actual != order:
        cmds.append(["bcftools", "view", "--no-version", "-I", "-S", ordered, "-Ou"])
    # Compute the sufficient statistics in C on the uncompressed stream.
    cmds.append(["bcftools", "+fill-tags", "--no-version", "-Ou", "--", "-t", quality.MOMENTS])
    print(f"merge {seg}: up to {min(workers, max(1, threads // 3)) if length else 1} workers, "
          f"reorder samples={actual != order}", flush=True)
    tables = merge_regions(cmds, target, chrom, length, threads, raw, seg, c.get("bcf_level", 1),
                           workers, quality.prepared_dir(plan, c, seg) / "grch38.u32")

    with target.open("rb") as fh, pysam.VariantFile(fh) as v:
        if list(v.header.samples) != iids or "HDS" not in v.header.formats:
            raise ValueError(f"{seg}: cohort sample order or HDS mismatch")
        if not {"INFO", "AF", "NHAP", "IMP5_BATCH"} <= set(v.header.info):
            raise ValueError(f"{seg}: imputation metadata missing from BCF")
    return tables


def check_release_site(fields, chrom, sequence):
    _, pos, vid, ref, alt = fields[:5]
    if vid != f"{chrom}:{pos}:{ref}:{alt}" or alt in (ref, ".") or "," in alt:
        raise ValueError(f"{chrom}:{pos}: PLINK REF/ALT differ from projected BCF ID {vid}")
    start = int(pos) - 1
    if start < 0 or not sequence.startswith(ref.encode(), start):
        raise ValueError(f"{chrom}:{pos}: released REF {ref} disagrees with GRCh38 FASTA")


def assemble(plan, c, segs, order, iids, padding, ordered, batch_names, work, bcf, table):
    parts, tables = [], []
    for seg in segs:
        items = [item for item in c["tasks"] if item[0] == seg]
        files = [plan / seg / item[1] / "result.bcf" for item in items]
        merge_dir = work / (seg + ".merge")
        if merge_dir.exists():
            shutil.rmtree(merge_dir)
        merge_dir.mkdir()
        if padding:
            # An indexed, zero-record BCF supplies only sample columns. bcftools
            # merge fills absent calls with missing values at every site.
            empty = merge_dir / "missing.bcf"
            with pysam.VariantFile(files[0]) as template:
                header = pysam.VariantHeader()
                for contig in template.header.contigs:
                    header.contigs.add(contig, length=template.header.contigs[contig].length)
                for sid in padding:
                    header.add_sample(sid)
                with pysam.VariantFile(str(empty), "wb", header=header):
                    pass
            run("bcftools", "index", empty)
            files.append(empty)
        files = merge_inputs(files, merge_dir, c)
        path = work / (seg + ".bcf")
        tables.extend(merge_segment(plan, c, seg, files, merge_dir, order, iids, ordered, path))
        shutil.rmtree(merge_dir)
        parts.append(path)
    # This temporary cross-check is never published. The canonical values go into PVAR.
    with gzip.open(table, "wb", compresslevel=1) as dest:
        dest.write(("#CHROM\tPOS\tID\tREF\tALT\tINFO\tAF\tNHAP\t" +
                    "\t".join("IMP5_" + b for b in batch_names) + "\n").encode())
        for shard in tables:
            with gzip.open(shard, "rb") as source:
                shutil.copyfileobj(source, dest)
    if len(parts) > 1:
        run("bcftools", "concat", "--naive", "-o", bcf, *parts)
    else:
        os.link(parts[0], bcf)


def finalize(plan, c, name, out):
    # Verify the entire chromosome before opening a merge or writing any output.
    for seg, batch, _ in c["tasks"]:
        folder = plan / seg / batch
        for filename in ("qc.json", "result.bcf", "result.bcf.csi"):
            path = folder / filename
            if not path.is_file() or not path.stat().st_size:
                raise RuntimeError(f"{name}: incomplete batch {seg}/{batch}, missing or empty {filename}")
    inputs = [plan / seg / batch / "result.bcf" for seg, batch, _ in c["tasks"]]
    for path in inputs:
        verify_bcf(path)
    print(f"finish {name}: merging {len(c['batch_jobs'])} sample batches", flush=True)
    segs = [s for s in c["segments"] if segment_file(s) == name]
    ordered = out / "order"
    sample_path = plan / "release.psam"
    psam = plan / "cohort.psam"
    with psam.open() as cohort:
        next(cohort)  # #IID SEX; the internal IDs encode original PGEN rows.
        order = [line.split()[0] for line in cohort]
    with sample_path.open() as src:
        columns = next(line for line in src if not line.startswith("##")).lstrip("#").split()
        iids = [line.split()[columns.index("IID")] for line in src if line.strip()]
    padding = []
    if c["sample_counts"]["redacted"]:
        # Restore the original rows only at publication. Never assign X ploidy
        # or inferred calls to placeholders. The batch QC uses the typed cohort.
        sample_path = out / "original.psam"
        psam = out / "all.psam"
        typed = set(order)
        order, iids = [], []
        source = Path(c["source"]) / (name + ".psam")
        with source.open() as src, sample_path.open("w") as dst, (plan/"source.psam").open() as ids, psam.open("w") as full:
            full.write(next(ids))
            for line in src:
                if not line.strip():
                    continue
                dst.write(line)
                if not line.startswith("##"):
                    col = line.lstrip("#").split().index("IID")
                    break
            for line in src:
                if not line.strip():
                    continue
                if c["pilot_samples"] and len(order) >= c["pilot_samples"]:
                    break
                internal = next(ids)
                sid = internal.split()[0]
                if sid not in typed:
                    padding.append(sid)
                full.write(internal)
                dst.write(line)
                order.append(sid)
                iids.append(line.split()[col])
        if len(order) != len(typed) + len(padding):
            raise ValueError("Source PSAM and typed cohort disagree")
    if len(iids) != len(order):
        raise ValueError("Inconsistent release and internal sample counts")
    if len(set(iids)) != len(iids) or any(s in {"0", "-1", "."} or s.startswith("#") for s in iids):
        iids = order
    write_ids(ordered, iids)
    with psam.open() as src, (out / "merge.psam").open("w") as dst:
        print(next(src).strip(), file=dst)
        for sid, line in zip(iids, src, strict=True):
            print(sid, line.split()[1], sep="\t", file=dst)
    with (out / (name + ".samples.tsv")).open("w") as f:
        print("BCF_SAMPLE", "PSAM_ROW", "SOURCE_PSAM_ROW", sep="\t", file=f)
        for j, (sid, internal) in enumerate(zip(iids, order, strict=True), 1):
            print(sid, j, int(internal[1:]), sep="\t", file=f)
    batch_names = quality.labels(c, segs[0])
    if any(quality.labels(c, seg) != batch_names for seg in segs):
        raise ValueError(f"{name}: PAR segments have different sample partitions")
    cache = out.parent
    work = cache / "segments"
    bcf = out / (name + ".bcf")
    table = out / (name + ".info.tsv.gz")
    with checkpoint(cache / "concat.json", [bcf, table]) as build:
        if build:
            work.mkdir(exist_ok=True)
            assemble(plan, c, segs, order, iids, padding, ordered, batch_names, work, bcf, table)
    if work.exists():
        shutil.rmtree(work)
    expected = sum(json.loads((quality.prepared_dir(plan, c, s) / "qc.json").read_text())["retained_panel"]
                   for s in segs)
    csi = Path(str(bcf) + ".csi")
    with checkpoint(cache / "index.json", [csi], [bcf]) as build:
        if build and index(bcf, c["threads"]) != expected:
            raise ValueError("Merged sample batches have different sites")
    prefix = out / name
    # Preserve raw sample IDs and PVAR across interruptions in the final QC pass.
    raw_psam, raw_pvar = cache / "raw.psam", cache / "raw.pvar"
    converted = [prefix.with_suffix(".pgen"), raw_psam, raw_pvar]
    with checkpoint(cache / "plink.json", converted, [bcf, csi]) as build:
        if build:
            for ext in (".psam", ".pvar", ".pgen.pgi"):
                prefix.with_suffix(ext).unlink(missing_ok=True)
            run(
                "plink2",
                "--bcf",
                bcf,
                "dosage=HDS",
                "--psam",
                out / "merge.psam",
                "--split-par",
                "b38",
                "--dosage-erase-threshold",
                "0",
                "--make-pgen", "pvar-cols=xheader,info",
                "--out",
                out / name,
                *plink_options(c),
            )
            with open(str(prefix) + ".psam") as f:
                header = (
                    next(line for line in f if not line.startswith("##")).lstrip("#").split()
                )
                actual = [line.split()[header.index("IID")] for line in f]
            if actual != iids:
                raise ValueError("Changed PLINK sample order")
            prefix.with_suffix(".psam").replace(raw_psam)
            prefix.with_suffix(".pvar").replace(raw_pvar)
    shutil.copyfile(sample_path, str(prefix) + ".psam")
    # write_order writes the exact projected BCF allele pair into the ID.
    # Compare it to PLINK's PVAR and check REF against GRCh38 in this same pass.
    # Both PAR intervals share chrXY.pvar, but use the physical X sequence.
    chrom = segment_chrom(segs[0])
    sequence = Reference(c["fasta"]).sequence(chrom)
    count = 0
    with (
        raw_pvar.open() as src,
        (out / "clean.pvar").open("w") as dst,
        gzip.open(table, "rt") as scores,
    ):
        next(scores)
        info_column, scored = None, 0
        for head in (quality.INFO_HEADER, quality.AF_HEADER, quality.NH_HEADER, quality.BATCH_HEADER,
                     "##ygb_info_order=" + ",".join(batch_names), "#CHROM\tPOS\tID\tREF\tALT\tINFO"):
            print(head, file=dst)
        for line in src:
            if line.startswith("#"):
                if line.startswith("#CHROM"):
                    info_column = line.rstrip().split("\t").index("INFO")
                continue
            fields = line.rstrip().split("\t")
            check_release_site(fields, chrom, sequence)
            if name == "chrXY":
                if (
                    fields[0] not in ("PAR1", "PAR2")
                    or part("38", int(fields[1])) != fields[0]
                ):
                    raise ValueError("Unexpected PAR label or coordinate")
                fields[0] = "XY"
            elif fields[0] != name[3:]:
                raise ValueError(f"Unexpected chromosome {fields[0]} in {name}")
            row = next(scores, "").rstrip().split("\t")
            if len(row) != 8 + len(batch_names) or row[:5] != fields[:5] or info_column is None:
                raise ValueError(f"{name}: INFO table and imported PVAR differ at {fields[2]}")
            annotation = quality.check_values(fields[info_column], row)
            print(*fields[:5], annotation, sep="\t", file=dst)
            scored += row[5] != "."
            count += 1
        if next(scores, None) is not None:
            raise ValueError(f"{name}: extra INFO rows")
    if count != expected:
        raise ValueError("Final PVAR row count mismatch")
    (out / "clean.pvar").replace(str(prefix) + ".pvar")
    with (out / "qc.json").open("w") as f:
        json.dump({"samples": len(order), "variants": count, "verified_ref_alt": count,
                   "verified_info_rows": count, "pooled_info_valid": scored,
                   "native_info_columns": batch_names,
                   "pfile": pfile_stats(out, name)}, f)


PRODUCTS = (".pgen", ".psam", ".pvar")
BCF_PRODUCTS = (".bcf", ".bcf.csi")
TABLE_PRODUCTS = (".samples.tsv", ".info.tsv.gz")
TEMP_PRODUCTS = BCF_PRODUCTS + TABLE_PRODUCTS
STAGED_PRODUCTS = PRODUCTS + TEMP_PRODUCTS
OUTPUT_NAME = re.compile(r"(chr(?:[1-9]|1[0-9]|2[0-2]|X|XY))\.(?:pgen|pvar|psam)")


@contextlib.contextmanager
def output_lock(plan, c):
    """Only the working tree tracks jobs. POE additionally retains verified metadata."""
    out = Path(c["output"])
    out.mkdir(parents=True, exist_ok=True)
    if c.get("poe_release"):
        from impute_archive import release_path, check_owner, load
        guard = release_path(out)
    else:
        guard = out.parent / ("." + out.name + ".impute-output.lock")
    with lock(guard):
        if c.get("poe_release"):
            check_owner(out, c, initialize=True)
        # Only a verified POE archive can replace the work tree as proof of ownership.
        names = set()
        for item in out.iterdir():
            if c.get("poe_release") and item.name == "qc" and item.is_dir() and not item.is_symlink():
                continue
            match = OUTPUT_NAME.fullmatch(item.name)
            if not match or item.is_symlink() or not item.is_file() or item.stat().st_nlink != 1:
                raise FileExistsError(f"Unexpected entry in output directory, preserving {item}")
            names.add(match[1])
        for name in names:
            if c.get("poe_release") and (out / "qc" / name).exists():
                load(out, name, Path(c["source"]), c["poe_release"])
                continue
            other = plan.parent / name
            cfg = other / "config.json"
            if not cfg.is_file():
                raise FileExistsError(f"Preserving existing {name} files at {out}. Choose an empty --dir-out.")
            owner = read_plan(cfg)
            if (owner.get("poe_release") != c.get("poe_release")
                    or owner["names"] != [name] or any(owner[k] != c[k] for k in
                    ("source", "output", "pilot_samples", "build"))):
                raise ValueError(f"{name}: different run already uses {out}")
            dest = other / (name + ".finished")
            if not (dest / "move.json").is_file() and not published(other, name):
                raise FileExistsError(f"{name}: unverified files in {out}. Refusing to overwrite them.")
        yield out


def recorded_jobs(plan):
    path = plan / "jobs.tsv"
    if not path.is_file():
        return []
    rows = [line.split() for line in path.read_text().splitlines() if line.strip()]
    if any(len(row) != 4 or not row[0].isdigit() for row in rows):
        raise ValueError(f"Invalid LSF job journal: {path}")
    return rows


@cache
def lsf_states(jid):
    # A grouped job has the same ID in several journals. Query it once per CLI invocation.
    res = sp.run(["bjobs", "-a", "-noheader", "-o", "stat", jid],
                 capture_output=True, text=True, timeout=90, env={**os.environ, "LC_ALL": "C"})
    reply = (res.stdout + " " + res.stderr).strip()
    if re.search(r"Job\s*<[^>]+>\s+(?:is\s+)?not found|No unfinished job|No matching job", reply, re.I):
        return ["EXPIRED"]
    states = res.stdout.split()
    if res.returncode or not states or set(states) - {
        "PEND", "RUN", "WAIT", "PSUSP", "USUSP", "SSUSP", "UNKWN", "ZOMBI", "PROV", "DONE", "EXIT"
    }:
        raise RuntimeError(f"Could not establish LSF status for {jid}: {reply}")
    return states


def active_jobs(rows):
    return [row[0] for row in rows if set(lsf_states(row[0])) - {"DONE", "EXIT", "EXPIRED"}]


def claim(plan, c):
    with output_lock(plan, c):
        pass


def regular_id(path):
    """Never treat a symlink, special file or empty file as a published product."""
    import stat
    st = path.lstat()
    if not stat.S_ISREG(st.st_mode) or not st.st_size:
        raise ValueError(f"Expected a nonempty regular file: {path}")
    return [st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns]


def verified_qc(result):
    qc = json.loads((result / "qc.json").read_text())
    if (not qc.get("verified_info_rows") or qc["verified_info_rows"] != qc["variants"]
            or qc.get("verified_ref_alt") != qc["variants"] or not qc.get("native_info_columns")
            or not qc.get("samples")):
        raise ValueError(f"{result}: no verified INFO release. Batch BCFs preserved.")
    return qc


def checked_folder(plan, c, name):
    result = plan / (name + ".finished")
    out = Path(c["output"])
    if (name != plan.name or c["names"] != [name] or plan.resolve() != plan
            or out.resolve() != out or result.resolve() != result
            or not result.is_dir() or result.samefile(out)
            or out.is_relative_to(plan) or plan.is_relative_to(out)):
        raise ValueError(f"{name}: inconsistent release or working directory")
    return result, out


def release_id(path):
    # st_dev may differ between the compute and login nodes of a shared filesystem.
    return regular_id(path)[1:]


def pfile_stats(folder, name):
    """QC sizes and mtimes are captured before publication. The inode can change on copy."""
    result = {}
    for ext in PRODUCTS:
        path = folder / (name + ext)
        result[ext] = regular_id(path)[2:]
        if path.stat().st_nlink != 1:
            raise ValueError(f"Unexpected hard link: {path}")
    return result


def move_product(src, dst, original):
    """Resume a move using the original file identity. Do not overwrite another file."""
    import errno
    import filecmp
    if os.path.lexists(src):
        if release_id(src) != original or src.stat().st_nlink != 1:
            raise ValueError(f"Changed or linked staging file: {src}")
    if not os.path.lexists(dst):
        try:
            src.rename(dst)
        except OSError as exc:
            if exc.errno != errno.EXDEV:
                raise
            # Keep the only good copy until the destination has been verified.
            parent = dst.parent.parent
            if parent.stat().st_dev != dst.parent.stat().st_dev:
                parent = dst.parent
            with tempfile.TemporaryDirectory(dir=parent, prefix=".impute-") as tmp:
                tmpfile = Path(tmp) / "product"
                shutil.copy2(src, tmpfile)
                if not filecmp.cmp(src, tmpfile, shallow=False) or release_id(src) != original:
                    raise ValueError(f"Cross-filesystem copy failed: {dst}")
                if os.path.lexists(dst):
                    raise FileExistsError(dst)
                tmpfile.rename(dst)
            return
    actual = release_id(dst)
    if dst.stat().st_nlink != 1:
        raise ValueError(f"Linked release file: {dst}")
    if actual == original and not os.path.lexists(src) and dst.stat().st_dev == src.parent.stat().st_dev:
        return
    # A previous cross-filesystem copy may have committed before interruption.
    if (dst.stat().st_dev != src.parent.stat().st_dev and actual[1] == original[1] and src.is_file()
            and filecmp.cmp(src, dst, shallow=False) and release_id(src) == original):
        return
    raise ValueError(f"Cannot identify the staged file at {dst}")


def check_pgen_header(prefix, qc, threads):
    with tempfile.TemporaryDirectory(dir=prefix.parent) as d:
        info = run("plink2", "--pgen", str(prefix) + ".pgen", "--pgen-info",
                   "--threads", min(threads, 4), "--memory", 4096, "--out", Path(d)/"header",
                   capture_output=True, text=True).stdout
    for tag in ("variants", "samples"):
        match = re.search(rf"(?im)^ *{tag}: +([0-9,]+)", info)
        if not match or int(match[1].replace(",", "")) != qc[tag]:
            raise ValueError(f"{prefix}: PGEN {tag} differs from release QC")
    if not all(f"Explicitly phased {tag} present" in info for tag in ("dosages", "hardcalls")):
        raise ValueError(f"{prefix}: cannot confirm phased data. Preserving staged files for inspection.")
    return {"mode": "PGEN header and full release QC", "plink": info.splitlines()[0]}


def publish(plan, c, name):
    """Publish the PFILE, then any requested POE audit, before cleaning staging."""
    result = plan / (name + ".finished")
    qc = verified_qc(result)
    result, out = checked_folder(plan, c, name)
    journal = result / "move.json"
    if not journal.exists() and published(plan, name):
        return
    for folder in (result, out):
        if os.path.lexists(folder / (name + ".pgen.pgi")):
            raise ValueError(f"{name}: external PGI detected. Preserve it. An indexed PGEN is required.")
    if journal.exists():
        txn = json.loads(journal.read_text())
    else:
        files = {}
        for ext in STAGED_PRODUCTS:
            src = result / (name + ext)
            dst = out / src.name
            if os.path.lexists(dst) or src.lstat().st_nlink != 1:
                raise ValueError(f"{name}: pre-existing output or linked work file: {src.name}")
            files[ext] = release_id(src)
        audit = check_pgen_header(result / name, qc, c["threads"])
        if c.get("check_hds"):
            from impute_hds import check
            audit["hds"] = check(result / name, qc, c["threads"])
        if any(release_id(result / (name + e)) != v for e, v in files.items()):
            raise ValueError(f"{name}: staging file changed during verification")
        if pfile_stats(result, name) != qc["pfile"]:
            raise ValueError(f"{name}: staged PFILE changed since conversion")
        txn = {"format": PLAN_FORMAT, "output": str(out), "files": files, "audit": audit}
        atomic_json(journal, txn)
    files = txn["files"]
    if (txn.get("output") != str(out) or set(files) != set(STAGED_PRODUCTS)
            or not txn.get("audit") or txn.get("format") != PLAN_FORMAT):
        raise ValueError(f"Invalid or incompatible publication journal: {journal}")
    with output_lock(plan, c):
        if "moved" not in txn:
            for ext in TEMP_PRODUCTS:
                temp = result / (name + ext)
                if release_id(temp) != files[ext] or os.path.lexists(out / temp.name):
                    raise ValueError(f"{name}: unexpected sidecar state for {temp.name}. Preserving files.")
            released = {}
            for ext in PRODUCTS:
                dst = out / (name + ext)
                move_product(result / dst.name, dst, files[ext])
                regular_id(dst)
                dst.chmod(0o600)
                released[str(dst)] = release_id(dst)
            if pfile_stats(out, name) != qc["pfile"]:
                raise ValueError(f"{name}: release does not match the staged PFILE")
            # This transient journal is in the work tree and is removed below.
            txn["moved"] = released
            atomic_json(journal, txn)
        if (pfile_stats(out, name) != qc["pfile"] or
                {str(out / (name + e)): release_id(out / (name + e)) for e in PRODUCTS} != txn["moved"]):
            raise ValueError(f"{name}: publication not verified. Keeping all temporary files.")
        if c.get("poe_release"):
            from impute_archive import save
            save(plan, c, qc, txn["audit"])
        # Only the checked temporary files and verified cross-filesystem copies can remain.
        for ext, original in files.items():
            src = result / (name + ext)
            if os.path.lexists(src):
                if release_id(src) != original or src.stat().st_nlink != 1:
                    raise ValueError(f"Staged file changed: {src}")
                src.unlink()
    for seg, batch, _ in c["tasks"]:
        if segment_file(seg) == name:
            for ext in (*BCF_PRODUCTS, ".info.bin"):
                (plan / seg / batch / ("result" + ext)).unlink(missing_ok=True)
    journal.unlink()
    print(f"{name}: published PGEN, PVAR and PSAM in {out}", flush=True)


@contextlib.contextmanager
def lock(path, *, shared=False):
    with open(path, "a+") as f:
        shared_flock(f, fcntl.LOCK_SH if shared else fcntl.LOCK_EX)
        yield


def worker(plan, stage, index=None):
    c = read_plan(plan / "config.json")
    if c.get("poe_release"):
        # Include the HDS round-trip and child program scratch space in the chromosome work tree.
        os.environ["TMPDIR"] = tempfile.tempdir = str(plan)
    if stage in ("run", "impute") and (index is None or not 1 <= index <= len(c["batch_jobs"])):
        raise ValueError(f"{plan.name}: invalid batch index {index}")
    for path, expected in c["inputs"].items():
        if stamp(path) != expected:
            raise RuntimeError(f"Input changed after planning: {path}")
    original = (plan / SNAPSHOT).resolve()
    if HERE != original:
        raise RuntimeError(f"This worker must run the plan's workflow snapshot at {original}")
    for rel, expected in c["code"].items():
        if hashfile(original / rel) != expected:
            raise RuntimeError(f"Workflow snapshot changed: {original / rel}")
    for binary, expected in c["tools"].items():
        actual = shutil.which(binary)
        if not actual or stamp(actual) != expected:
            raise RuntimeError(f"Worker PATH resolves a different {binary} from the submitting node")
    # A shared lock lets different indices run on different nodes. Each output
    # directory has its own writer lock. Only final publication is exclusive.
    with lock(plan / ".worker.lock", shared=stage in ("run", "impute")):
        name = c["names"][0]
        if published(plan, name):
            if (plan / (name + ".finished") / "move.json").exists():
                with lock(plan / ".merge.lock"):
                    publish(plan, c, name)
            print(f"{name}: already published", flush=True)
            return
        if c.get("prepare_root"):
            if stage == "prepare":
                raise ValueError("External preparation is read-only")
            attach_preparation(plan, c)
        elif stage in ("prepare", "run"):
            for seg in c["segments"]:
                if not prepared(plan, c, seg):
                    run_stage(plan, c, seg, plan / seg / "prepared", prepare)
            if stage == "prepare":
                return
        if stage in ("run", "impute"):
            if not all(prepared(plan, c, s) for s in c["segments"]):
                raise RuntimeError(f"{plan}: finish prepare first")
            print(f"{name}: batch {index}/{len(c['batch_jobs'])}", flush=True)
            # Non-PAR X ploidies or the two PARs stay in this same sample job.
            for i in c["batch_jobs"][index - 1]:
                item = c["tasks"][i]
                seg, batch, _ = item
                if not batch_complete(plan, item):
                    print(f"Start {seg}/{batch}: {c['threads']} threads", flush=True)
                    run_stage(plan, c, item, plan / seg / batch, impute_batch)
            if stage == "impute":
                return
        finish_chromosome(plan, c, required=stage == "merge")


def finish_chromosome(plan, c, *, required):
    """The last successful batch merges, regardless of its array index."""
    name = c["names"][0]
    # Batch directories appear atomically. A failed or unfinished batch cannot
    # trigger publication. QC files remain after publication removes batch BCFs.
    if not required and not all((plan / s / b / "qc.json").is_file() for s, b, _ in c["tasks"]):
        print(f"{name}: other batches pending", flush=True)
        return
    with (plan / ".merge.lock").open("a+") as handle:
        try:
            shared_flock(handle, fcntl.LOCK_EX | (0 if required else fcntl.LOCK_NB))
        except BlockingIOError:
            print(f"{name}: another task is merging", flush=True)
            return
        if published(plan, name):
            publish(plan, c, name)
            return
        if not all(checkpoints(plan, c)["impute"]):
            raise RuntimeError(f"{name}: unfinished batches, merge blocked")
        run_stage(plan, c, name, plan / (name + ".finished"), finalize)
        publish(plan, c, name)


def finalize_identity(plan, c, name):
    paths = [plan / "cohort.psam", plan / "release.psam"]
    if c["sample_counts"]["redacted"]:
        paths.extend([plan / "source.psam", Path(c["source"]) / (name + ".psam")])
    for seg in c["segments"]:
        folder = quality.prepared_dir(plan, c, seg)
        paths.append(folder / "qc.json")
        positions = folder / "grch38.u32"
        if positions.exists():
            paths.append(positions)
    for seg, batch, _ in c["tasks"]:
        paths.extend(plan / seg / batch / f for f in
                     ("qc.json", "result.bcf", "result.bcf.csi", quality.SCORES))
    return hashlib.sha256(json.dumps([c, [stamp(p) for p in paths]],
                                     sort_keys=True).encode()).hexdigest()


def resume_finalize(plan, c, name, dst):
    # No checkpoint is a published result. A single rename still commits all QC.
    root = plan / ("." + name + ".finalize")
    root.mkdir(mode=0o700, exist_ok=True)
    identity = finalize_identity(plan, c, name)
    cache = root / identity
    cache.mkdir(mode=0o700, exist_ok=True)
    staged = cache / "stage"
    staged.mkdir(exist_ok=True)
    finalize(plan, c, name, staged)
    if identity != finalize_identity(plan, c, name):
        raise RuntimeError(f"{name}: inputs changed during finalization")
    staged.rename(dst)
    shutil.rmtree(cache)
    print(f"Completed {dst}", flush=True)


def run_stage(plan, c, item, dst, fn):
    with lock(str(dst) + ".lock"):
        if fn is prepare and prepared(plan, c, item):
            return
        if not (dst / "qc.json").exists():
            if fn is finalize:
                return resume_finalize(plan, c, item, dst)
            with tempfile.TemporaryDirectory(
                prefix=dst.name + ".", dir=dst.parent
            ) as tmp:
                staged = Path(tmp) / "stage"
                staged.mkdir()
                fn(plan, c, item, staged)
                try:
                    staged.rename(dst)
                except OSError as exc:
                    import errno
                    if (fn is not prepare or exc.errno not in (errno.EEXIST, errno.ENOTEMPTY)
                            or not prepared(plan, c, item)):
                        raise
                    print(f"Reusing verified preparation at {dst}", flush=True)
                    return
            print(f"Completed {dst}", flush=True)


def workflow(plan, c, active):
    """Use the current worker code after checking the data and stopping old writers."""
    path = plan / "config.json"
    old = read_plan(path)
    if active or worker_running(plan) or (plan / "queue-wave.json").exists():
        raise RuntimeError(f"{plan}: wait for previous jobs to exit before upgrading: {sorted(active)}")
    resize = old.get("batch") != c.get("batch")
    if resize or old.get("code") != c["code"]:
        backup = plan / "config.previous.json"
        if not backup.exists():
            atomic_json(backup, old)
    if resize:
        if (plan / (plan.name + ".finished") / "qc.json").is_file():
            c["batch"] = old["batch"]
        else:
            repartition(plan, old, c)
    freeze_workflow(plan, c["code"])
    if old != c:
        atomic_json(path, c)
        # Only move superseded ID lists after committing the new plan. Never
        # move a list still used by a completed fileset or modify prepared data.
        if resize:
            current = {(seg, name) for seg, name, _ in c["tasks"]}
            for seg, name, _ in old["tasks"]:
                src = plan / seg / (name + ".ids")
                dst = plan / "previous_batches" / seg / src.name
                if (seg, name) not in current and src.is_file() and not dst.exists():
                    dst.parent.mkdir(parents=True, exist_ok=True)
                    src.rename(dst)
    return plan / SNAPSHOT


def nonempty(path):
    return path.is_file() and path.stat().st_size > 0


def prepared(plan, c, seg):
    folder = quality.prepared_dir(plan, c, seg)
    if not folder.exists():
        return False
    required = [folder / f for f in ("qc.json", "ref.bcf", "ref.bcf.csi", "windows.json",
                                      "grch38.u32", "anchors.pgen", "anchors.psam", "anchors.pvar")]
    required.extend(plan / f for f in ("grch38.bcf.fai", "source.psam", "cohort.psam", "release.psam"))
    required.extend(plan / s / (name + ".ids") for s, name, _ in c["tasks"] if s == seg)
    for path in required:
        if not nonempty(path):
            raise ValueError(f"Incomplete preparation: missing or empty {path}. Restore this file before resuming.")
    qc = json.loads((folder / "qc.json").read_text())
    windows = json.loads((folder / "windows.json").read_text())
    if (qc.get("anchors", 0) < 2 or qc.get("verified_anchors") != qc["anchors"]
            or (folder / "grch38.u32").stat().st_size != 4 * qc.get("retained_panel", 0)
            or not windows or any(len(w) != 4 for w in windows)):
        raise ValueError(f"{folder}: inconsistent preparation files. Original files preserved.")
    return True


def checkpoints(plan, c):
    name = c["names"][0]
    complete = published(plan, name)
    finished = plan / (name + ".finished")
    if (not complete and (finished / "qc.json").is_file() and
            not (finished / "move.json").exists() and
            not all(nonempty(finished / (name + e)) for e in PRODUCTS)):
        raise ValueError(f"{name}: published products changed. Restore damaged files before retrying.")
    if complete or (finished / "qc.json").is_file():
        if not complete:
            # During an interrupted move each item can be in staging or at its final path.
            moving = (finished / "move.json").is_file()
            for ext in STAGED_PRODUCTS:
                if not nonempty(finished / (name + ext)) and not (
                        moving and ext in PRODUCTS and nonempty(Path(c["output"]) / (name + ext))):
                    raise ValueError(f"Incomplete finished release: {finished / (name + ext)}")
        return {"prepare": [True] * len(c["segments"]), "impute": [True] * len(c["batch_jobs"]),
                "merge": [complete]}

    def batch_done(job):
        return all(batch_complete(plan, c["tasks"][i]) for i in job)

    return {
        "prepare": [prepared(plan, c, seg) for seg in c["segments"]],
        "impute": [batch_done(job) for job in c["batch_jobs"]],
        "merge": [False],
    }


def resume_journal(plan):
    journal = plan / "jobs.tsv"
    pending_receipt = plan / "submission.json"
    if pending_receipt.exists():
        from ygb_lsf_retry import reconcile
        reconcile(pending_receipt)
    # If interrupted between acknowledgement and journaling, recover the ID once.
    if pending_receipt.exists():
        receipt = json.loads(pending_receipt.read_text())
        if receipt["status"] == "submitted":
            if receipt["job_id"] not in {row[0] for row in recorded_jobs(plan)}:
                with journal.open("a") as f:
                    print(receipt["job_id"], *receipt["range"], sep="\t", file=f)
            pending_receipt.unlink()
        else:
            raise RuntimeError(f"Unconfirmed bsub attempt: {pending_receipt}. Check bjobs before retrying.")
    return recorded_jobs(plan)


def select_work(plan, c, mode):
    if published(plan, plan.name):
        if (plan / (plan.name + ".finished") / "move.json").exists():
            with lock(plan / ".worker.lock"), lock(plan / ".merge.lock"):
                if c.get("poe_release"):
                    c = read_plan(plan / "config.json")
                publish(plan, c, plan.name)
        print(f"{plan.name}: already published. No submission.", flush=True)
        return False
    rows = resume_journal(plan)
    active = set(active_jobs(rows))
    if active:
        # An active run owns its snapshot and allocation. Never refresh it
        # just because a later submission uses different code or resources.
        ignored = (RUN_SETTINGS - {"batch"}) | {"code"}
        saved = json.loads((plan/"config.json").read_text())
        if (mode == "run" and all(saved.get(k) == c.get(k) for k in (saved.keys() | c.keys()) - ignored)
                and any(j in active and stage == "run" for j, stage, _, _ in rows)):
            print(f"SKIP {plan.name}: matching run already active {sorted(active)}", flush=True)
            return False
        raise RuntimeError(f"{plan}: wait for previous jobs to exit before resubmitting: {sorted(active)}")
    old = json.loads((plan/"config.json").read_text())
    flags = checkpoints(plan, old)
    if mode == "impute" and not all(flags["prepare"]):
        raise RuntimeError(f"{plan}: complete prepare first")
    if mode == "merge" and not all(flags["impute"]):
        raise RuntimeError(f"{plan}: complete imputation first")
    workflow(plan, c, active)
    flags = checkpoints(plan, c)
    outstanding = sum(not x for x in flags["impute"])
    print(f"{plan.name}: {len(c['batch_jobs'])} sample batches of up to {c['batch']:,} PSAM rows, "
          f"{outstanding} pending. {plan} -> {c['output']}", flush=True)
    if mode != "run" and all(flags[mode]):
        print(f"{plan.name}: {mode} complete. No submission.", flush=True)
        return False
    return True


def batch_indices(indices):
    """Format one-based LSF indices without renumbering a partial retry."""
    ranges = []
    for _, group in groupby(enumerate(indices), key=lambda pair: pair[1] - pair[0]):
        chunk = [i for _, i in group]
        ranges.append(str(chunk[0]) if len(chunk) == 1 else f"{chunk[0]}-{chunk[-1]}")
    return ",".join(ranges)


def submit_group(group, mode, local=False):
    first, c = group[0]
    indices = []
    preparation = None
    if mode in ("run", "impute"):
        if len(group) != 1:
            raise ValueError("A batch array belongs to one chromosome")
        state = checkpoints(first, c)
        flags = state["impute"]
        indices = [i for i, done in enumerate(flags, 1) if not done]
        if indices and not local and mode == "run" and not all(state["prepare"]):
            if c.get("prepare_root"):
                raise RuntimeError(f"{first}: external preparation incomplete")
            # A single producer per chromosome. No batch consumes slots while waiting.
            preparation = submit_group(group, "prepare")
        if not indices:
            if mode == "impute":
                return
            # An interrupted merge needs no new imputation work.
            mode = "merge"

    def command(plan):
        return ["env", "IMP_ENV=" + os.environ["IMP_ENV"], "bash",
                str(plan / SNAPSHOT / "impute.sh"), "worker", str(plan), mode]

    if local:
        for plan, _ in group:
            if indices:
                for idx in indices:
                    run(*command(plan), idx)
            else:
                run(*command(plan))
        return
    sys.path.insert(0, str(HERE.parent / "0f"))
    from qiming_resources import cpu_slots
    from lsf_submit import submit_attempt, require_submitted
    from submission_io import atomic_json as persist_json
    queue, slots = cpu_slots(c["queue"], c["threads"], c["memory_gb"], c["hours"] or 1)
    # Queue 38 supports 7 GiB per slot at the default imputation budget.
    if queue == "38" and c["threads"] == 24 and c["memory_gb"] <= 168:
        slots = 24
    tag = "impute.SELF" if Path(c["output"]).name == "imp.SELF" else "impute"
    if c.get("poe_release"):
        tag = "poe.impute"
    names = "-".join(p.name for p, _ in group)
    if len(names) > 80:
        names = f"{first.name}.group{len(group)}"
    if indices:
        label = f"{tag}.{names}.batch[{batch_indices(indices)}]"
        log = "%J.%I"
    else:
        label = f"{tag}.{names}.{mode}"
        log = "%J"
    args = ["bsub", "-q", queue, "-n", str(slots)]
    if preparation is not None:
        args.extend(["-w", f"done({preparation})"])
    if c["hours"] is not None:
        args.extend(["-W", str(c["hours"]) + ":00"])
    resources = "span[hosts=1]"
    if c.get("request_memory", True):
        resources += f" rusage[mem={c['memory_gb']}GB/host]"
    args.extend(["-R", resources, "-J", label,
                 "-o", str(first / "logs" / (log + ".out")), "-e", str(first / "logs" / (log + ".err"))])
    # Anchor the submitted job in the persistent plan directory.
    body = ["#!/bin/bash", "set -euo pipefail", "cd -- " + shlex.quote(str(first.resolve()))]
    if indices:
        body.append("exec " + shlex.join(command(first)) + ' "${LSB_JOBINDEX:?missing LSF array index}"')
    else:
        body.append("rc=0")
        for plan, _ in group:
            script = shlex.join(command(plan))
            if plan != first:
                folder = shlex.quote(str(plan/"logs"))
                script += f' >{folder}/"$LSB_JOBID".out 2>{folder}/"$LSB_JOBID".err'
            body.append(script + " || rc=$?")
        body.append('exit "$rc"')
    receipts = [plan/"submission.json" for plan, _ in group]
    span = [mode, indices[0] - 1, indices[-1]] if indices else [mode, 0, 1]

    def persist(value):
        for path in receipts:
            persist_json(path, dict(value, range=span))

    receipt = submit_attempt(args, script="\n".join(body)+"\n", persist=persist)
    jid = require_submitted(receipt, receipts[0])
    for plan, _ in group:
        with (plan/"jobs.tsv").open("a") as f:
            print(jid, *span, sep="\t", file=f)
            f.flush()
            os.fsync(f.fileno())
        (plan/"submission.json").unlink()
    print(f"{label}: LSF {jid}, queue {queue}, {len(indices) or 1} job(s), {slots} slots per job", flush=True)
    return jid


def dispatch(plans, mode, local):
    selected = []
    blocked = []
    for plan, c in plans:
        try:
            if select_work(plan, c, mode):
                selected.append((plan, c))
        except RuntimeError as exc:
            if len(plans) == 1:
                raise
            print(f"BLOCKED {plan.name}: {exc}", file=sys.stderr, flush=True)
            blocked.append(plan.name)
    if mode in ("run", "impute", "prepare"):
        for item in selected:
            submit_group([item], mode, local)
    else:
        # Standalone merge uses at most two sequential groups.
        n = min(1 if local else 2, len(selected))
        for i in range(n):
            submit_group(selected[i::n], mode, local)
    if blocked:
        raise RuntimeError("No new submission for: " + ", ".join(blocked) + ". See messages above.")


def chromosomes(value):
    autosomes = list(map(str, range(1, 23)))
    valid = set(autosomes) | {"X", "XY", "Y", "MT"}
    out = []
    for token in value.split(","):
        token = token.strip().upper()
        if token == "AUTOSOME":
            out.extend(autosomes)
            continue
        token = token.removeprefix("CHR")
        match = re.fullmatch(r"(\d+)-(?:CHR)?(\d+)", token)
        if match:
            a, b = map(int, match.groups())
            if not 1 <= a <= b <= 22:
                raise SystemExit(f"Invalid chromosome range: {token}")
            out.extend(map(str, range(a, b+1)))
        else:
            out.append(token)
    if set(out)-valid or len(out) != len(set(out)):
        raise SystemExit("--chr expects unique chromosomes, e.g. autosome,X,XY,Y,MT")
    for ch in out:
        if ch in ("Y","MT"):
            print(f"SKIP chr{ch}: outside this imputation panel")
    return [ch for ch in out if ch not in ("Y","MT")]


def status():
    p = argparse.ArgumentParser(prog="./impute.sh status")
    p.add_argument("--chr", default="autosome")
    p.add_argument("--dir-out", default=os.getenv("IMP_OUT_DIR"))
    p.add_argument("--dir-work")
    p.add_argument("--dir-in", help=argparse.SUPPRESS)
    p.add_argument("--poe-release", action="store_true", help=argparse.SUPPRESS)
    a = p.parse_args(sys.argv[2:])
    if a.poe_release and not (a.dir_in and a.dir_out):
        p.error("Use 3.impute.sh status to check POE releases")
    print("CHR     PREPARE        IMPUTE         MERGE          BATCH_ROWS   N_BATCHES")
    for chrom in chromosomes(a.chr):
        show_status(a, chrom)


def worker_running(plan):
    """Probe an existing lock without creating a file or waiting for a worker."""
    try:
        with (plan / ".worker.lock").open("r+b") as handle:
            shared_flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except FileNotFoundError:
        return False
    except BlockingIOError:
        return True
    return False


def show_status(a, chrom):
    name = "chr" + chrom
    work = work_root(a.dir_work)
    plan = work / name
    if getattr(a, "poe_release", False):
        from impute_archive import load
        out, source = Path(a.dir_out).resolve(), Path(a.dir_in).resolve()
        moving = (plan / (name + ".finished") / "move.json").exists()
        if (out / "qc" / name).exists() and not moving:
            cfg, _ = load(out, name, source)
            print(f"{name:<8}{'DONE':<15}{'DONE':<15}{'DONE':<15}{cfg['batch']:<13}{len(cfg['batch_jobs'])}")
            return
        if not moving and any(os.path.lexists(out / (name + e)) for e in PRODUCTS):
            raise ValueError(f"{name}: missing POE archive. Preserve existing files and inspect {out}")
    if completed(plan, name, a.dir_out, display=True):
        return
    if not (plan / "config.json").is_file():
        print(f"{name:<8}NO PLAN")
        return
    c = read_plan(plan / "config.json")
    if a.dir_out and Path(c["output"]).resolve() != Path(a.dir_out).resolve():
        raise ValueError(f"{plan}: --dir-work and --dir-out belong to different runs")
    flags = checkpoints(plan, c)
    live = {}
    if shutil.which("bjobs"):
        for jid, key, _, _ in recorded_jobs(plan):
            states = set(lsf_states(jid)) - {"DONE", "EXIT", "EXPIRED"}
            if states:
                live[key] = "RUN" if "RUN" in states else sorted(states)[0]
                if live[key] == "RUN" and (plan / SNAPSHOT).is_dir() and not worker_running(plan):
                    live[key] = "WAIT"
    if "run" in live:
        key = next((key for key in ("prepare","impute","merge") if not all(flags[key])), "merge")
        live[key] = live.pop("run")
    if "batch" in live:
        live["impute"] = live.pop("batch")

    def cell(key):
        values = flags[key]
        if flags["merge"][0] or all(values):
            return "DONE"
        return f"{sum(values)}/{len(values)} {live.get(key, '')}"
    print(f"{name:<8}{cell('prepare'):<15}{cell('impute'):<15}{cell('merge'):<15}{c['batch']:<13}{len(c['batch_jobs'])}")
    if set(live) - set(flags):
        print(f"{name}: previous jobs still active. Wait for them to exit before switching versions.")


def published(plan, name):
    finished = plan / (name + ".finished")
    if not (finished / "qc.json").is_file():
        return False
    c = read_plan(plan / "config.json")
    out = Path(c["output"])
    if not all(os.path.lexists(out / (name + e)) for e in PRODUCTS):
        return False
    journal = finished / "move.json"
    if journal.is_file():
        try:
            if "moved" not in json.loads(journal.read_text()):
                return False
        except FileNotFoundError:
            pass  # A concurrent worker finished cleanup.
    elif any(os.path.lexists(finished / (name + e)) for e in STAGED_PRODUCTS):
        return False
    if any(os.path.lexists(out / (name + e)) for e in (*TEMP_PRODUCTS, ".pgen.pgi")):
        raise ValueError(f"{name}: unexpected files in output directory")
    return pfile_stats(out, name) == verified_qc(finished)["pfile"]


def completed(plan, name, output=None, source=None, pilot=None, *, display=False):
    cfg = plan / "config.json"
    if not cfg.is_file():
        if not display and output and any(os.path.lexists(Path(output) / (name + e)) for e in PRODUCTS):
            raise FileExistsError(f"Preserving {name} in {output}. Use a separate empty output directory.")
        return False
    c = read_plan(cfg)
    if not published(plan, name):
        return False
    if ((output and Path(c["output"]) != Path(output).resolve())
            or (source and c["source"] != str(Path(source).resolve()))
            or (pilot is not None and c["pilot_samples"] != pilot)):
        raise ValueError(f"{name}: published release belongs to a different run")
    moving = (plan / (name + ".finished") / "move.json").exists()
    if display:
        step = "CLEANUP" if moving else "DONE"
        print(f"{name:<8}{'DONE':<15}{'DONE':<15}{step:<15}{c['batch']:<13}{len(c['batch_jobs'])}")
    elif moving:
        return False
    else:
        print(f"{name}: already published. No submission.", flush=True)
    return True


def main():
    if sys.argv[1:2] == ["check-ref"]:
        parser = argparse.ArgumentParser(prog="./impute.sh check-ref")
        parser.add_argument("--chr", default="autosome,X,XY")
        a = parser.parse_args(sys.argv[2:])
        quality.check_plugin()
        check_reference(Path(os.environ["IMP_REF"]).resolve(), chromosomes(a.chr))
    elif sys.argv[1:2] == ["status"]:
        status()
    elif sys.argv[1] in ("prepare", "impute", "merge", "run"):
        data = data_root()
        mode = sys.argv[1]
        p = argparse.ArgumentParser(prog=f"./impute.sh {sys.argv[1]}")
        p.add_argument("--chr", default=os.getenv("IMP_CHROMS"))
        p.add_argument("--dir-in", default=str(data / "38/hap"))
        p.add_argument("--batch", type=int, default=DEFAULT_BATCH)
        p.add_argument("--dir-out", default=os.getenv("IMP_OUT_DIR"))
        p.add_argument("--dir-work")
        p.add_argument("--dir-prepare", help="Read completed preparation from a separate work root")
        p.add_argument("--check-hds", action="store_true")
        p.add_argument("--poe-release", action="store_true", help=argparse.SUPPRESS)
        p.add_argument("--bcf-level", type=int, choices=range(1, 10), default=1)
        p.add_argument("--window-workers", type=int, default=0, choices=(0, 1))
        p.add_argument("--merge-workers", type=int, default=0)
        p.add_argument("--pilot-samples", type=int, default=0)
        p.add_argument("--whole-chrom", action="store_true")
        p.add_argument("--queue", default=os.getenv("IMP_QUEUE", "38" if mode == "run" else "33"))
        p.add_argument("--submit", choices=["local","hpc"], default="local" if os.getenv("IMP_LOCAL") == "1" else "hpc")
        for key, default in dict(threads=None, memory_gb=None,
                                 window_bp=5000000, buffer_bp=1000000, hours=None).items():
            p.add_argument("--"+key.replace("_","-"), type=int, default=os.getenv("IMP_"+key.upper(),default))
        a = p.parse_args(sys.argv[2:])
        work = work_root(a.dir_work)
        if a.dir_prepare:
            cache = Path(a.dir_prepare).expanduser().resolve()
            if mode == "prepare" or work.is_relative_to(cache) or cache.is_relative_to(work):
                p.error("Use --dir-prepare only for downstream stages with a separate --dir-work")
        # Keep the two-window memory budget at 20 threads on queue 38. Memory is
        # an internal budget unless the caller explicitly requests a reservation.
        batch_38 = a.submit == "hpc" and a.queue == "38" and mode in ("run","impute","merge")
        if a.threads is None:
            a.threads = 24 if mode == "run" else 20
        a.request_memory = a.memory_gb is not None
        if not a.request_memory:
            a.memory_gb = min(448, max(160 if a.threads >= 20 else 0, 7 * a.threads)) if batch_38 else 64
        if a.merge_workers < 0 or a.merge_workers > 8:
            p.error("--merge-workers must be 0 (auto) or 1..8")
        if not a.chr and sys.argv[1] == "run":
            p.error("Specify the chromosome to submit, e.g. ./impute.sh run --chr 1")
        chroms = chromosomes(a.chr or "autosome")
        if not chroms:
            return
        if (a.pilot_samples < 0 or min(a.threads,a.memory_gb,a.batch,a.window_bp,a.buffer_bp) < 1
                or (a.hours is not None and a.hours < 1)):
            p.error("Expected positive resource settings and a non-negative pilot size")
        if os.getenv("IMP_INPUT_BUILD","38") != "38":
            p.error("This release requires lifted GRCh38 inputs")
        canonical = (data / "38/imp").resolve()
        pilot_tag = f"pilot-{a.pilot_samples}" + ("-whole" if a.whole_chrom else "")
        a.dir_out = a.dir_out or (work / pilot_tag / "imp" if a.pilot_samples else canonical)
        source, output = Path(a.dir_in).resolve(), Path(a.dir_out).resolve()
        if {"imp.LIFT", "hap.LIFT"} & set(output.parts) or output.is_relative_to(source) or source.is_relative_to(output) or output in ((data/"38/hap").resolve(), (data/"38/typ").resolve()):
            p.error("Use a separate output directory. Keep typed, phased and .LIFT inputs read-only.")
        if {"imp.LIFT", "hap.LIFT"} & set(work.parts) or work.is_relative_to(output) or work.is_relative_to(source):
            p.error("Keep --dir-work outside input, protected data and output directories")
        if a.poe_release:
            from impute_archive import phase_release, load
            if (mode != "run" or not a.check_hds or a.pilot_samples or a.dir_prepare
                    or any(not chrom.isdigit() and chrom not in ("X","XY") for chrom in chroms)):
                p.error("Use 3.impute.sh run for autosomes, X and XY with --check-hds")
            if source.is_relative_to(work) or output.is_relative_to(work) or output == canonical:
                p.error("Use separate POE input, output and runtime directories")
            a.poe_release = phase_release(source, chroms)
        if a.pilot_samples and Path(a.dir_out).resolve() == canonical:
            p.error("Pilot output must be separate from the full cohort")
        auto_cache = (mode in ("run", "impute", "merge") and not a.dir_prepare
                      and not a.dir_work and not os.getenv("IMP_WORK") and not a.pilot_samples
                      and source == (data / "38/hap").resolve() and output == canonical)
        work.mkdir(parents=True, exist_ok=True)
        with lock(work / ".submit.lock"):
            try:
                plans = []
                for chrom in chroms:
                    name = "chr" + chrom
                    target = (work / pilot_tag if a.pilot_samples else work) / name
                    if a.poe_release and (output / "qc" / name).exists() and not (
                            target / (name + ".finished") / "move.json").exists():
                        load(output, name, source, a.poe_release)
                        print(f"{name}: POE release verified. No submission.", flush=True)
                        continue
                    if completed(target, name, output, source, a.pilot_samples):
                        if a.poe_release:
                            load(output, name, source, a.poe_release)
                        continue
                    if mode in ("run", "merge") and auto_cache and not plans:
                        quality.check_plugin()
                    if auto_cache:
                        a.dir_prepare = auto_prepare_root(work, "chr" + chrom)
                        if a.dir_prepare:
                            print(f"chr{chrom}: checking preparation in {a.dir_prepare}", flush=True)
                    item = gen_plan(a, chrom, work)
                    if item is None:
                        if auto_cache and mode == "run":
                            raise ValueError(f"Missing requested input: {source}/chr{chrom}.pgen")
                        continue
                    if a.dir_prepare:
                        attach_preparation(*item)
                    plans.append(item)
            except (FileNotFoundError, FileExistsError, ValueError) as exc:
                p.error(str(exc))
            if mode != "prepare":
                for plan, c in plans:
                    claim(plan,c)
            dispatch(plans, mode, a.submit == "local")
    elif sys.argv[1] == "worker" and ((len(sys.argv) == 4 and sys.argv[3] in ("prepare", "merge"))
                                     or (len(sys.argv) == 5 and sys.argv[3] in ("run", "impute"))):
        plan, stage = Path(sys.argv[2]), sys.argv[3]
        print(f"Starting {plan.name} {stage}", flush=True)
        try:
            worker(plan, stage, int(sys.argv[4]) if len(sys.argv) == 5 else None)
        except KeyboardInterrupt:
            print(f"Interrupted {plan.name} {stage} (KeyboardInterrupt)", file=sys.stderr)
            raise SystemExit(130) from None
    else:
        raise SystemExit("Usage: impute.sh run")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, RuntimeError, FileNotFoundError) as exc:
        raise SystemExit(str(exc)) from None
