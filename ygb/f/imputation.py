"""Run phased UKB imputation in the native coordinates of the Lalli et al. panel."""

import argparse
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
from concurrent.futures import ThreadPoolExecutor
from itertools import groupby
from pathlib import Path

import pysam
from project import PAR, Reference, batches, part, project

HERE = Path(__file__).resolve().parents[1]
PANEL = "1KGP.CHM13v2.0.whole_genome.recalibrated.snp_indel.pass.phased.native_maps.biallelic.2504.bcf.gz"


def run(*args, **kwargs):
    return sp.run(list(map(str, args)), check=True, **kwargs)


def pipe(commands, output=None):
    """Propagate failures from every stage; close intermediate pipe FDs in the parent."""
    with contextlib.ExitStack() as ctx:
        dst = ctx.enter_context(open(output, "wb")) if output else None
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
            # UKB hap PSAMs use -1 ... -247, with no PHENO1 on autosomes.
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


def index(path, threads=1):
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


WORKFLOW_FILES = ("impute.sh", "f/ref_paths.sh", "f/imputation.py", "f/project.py", "f/lift_layout.py",
                  "f/impute_order.py", "f/impute_conc.py")


def freeze_workflow(plan, code):
    dest = plan / "workflow"
    if not dest.is_dir():
        with tempfile.TemporaryDirectory(dir=plan) as tmp:
            frozen = Path(tmp) / "workflow"
            (frozen / "f").mkdir(parents=True)
            for rel, expected in code.items():
                shutil.copy2(HERE / rel, frozen / rel)
                if hashfile(frozen / rel) != expected:
                    raise RuntimeError(f"Source changed during submission: {rel}. Retry the command.")
            frozen.rename(dest)
    for rel, expected in code.items():
        if hashfile(dest / rel) != expected:
            raise RuntimeError(f"Incorrect workflow snapshot in {dest}: {rel}")


def gen_plan(args, chrom, work):
    kin = Path(args.dir_in).resolve(strict=True)
    output = Path(args.dir_out).resolve()
    ref = Path(os.environ["IMP_REF"]).resolve()
    segs = ["PAR1", "PAR2"] if chrom == "XY" else [chrom]
    name = "chr" + chrom
    native = segment_chrom(segs[0])
    panel = ref / "ref" / (native + ".vcf.bgz")
    fasta = os.path.abspath(os.environ["IMP_FASTA38"])
    chain = Path(os.environ["IMP_CHAIN_DIR"]).resolve() / "hs1ToHg38.over.chain.gz"
    deps = [panel, str(panel)+".csi", chain, fasta, fasta+".fai"]
    if fasta.endswith((".gz", ".bgz", ".bgzf")):
        deps.append(fasta+".gzi")
    maps = {}
    for seg in segs:
        filename = f"chr{seg}.t2t.scaled.gmap.gz"
        candidates = [ref / folder / "t2t_native_scaled_maps" / filename
                      for folder in ("maps", "resources/recombination_maps")]
        path = next((x for x in candidates if x.is_file() and x.stat().st_size), None)
        if path is None:
            raise FileNotFoundError(f"Missing CHM13 map: {candidates}")
        maps[seg] = str(path)
        deps.append(path)
    deps.extend(kin / (name+e) for e in (".pgen", ".psam", ".pvar"))
    if (kin / (name+".pgen.pgi")).is_file():
        deps.append(kin / (name+".pgen.pgi"))
    for item in deps:
        if not Path(item).is_file() or not Path(item).stat().st_size or Path(str(item)+".aria2").exists():
            raise ValueError(f"Missing or incomplete input: {item}")
    # Inspect indexed native data before reserving a release or submitting jobs.
    with pysam.VariantFile(panel, index_filename=str(panel) + ".csi") as raw:
        if (len(raw.header.samples) != 2504 or native not in raw.header.contigs
                or not raw.header.contigs[native].length
                or not {"AC", "AN"} <= set(raw.header.info) or "GT" not in raw.header.formats
                or next(raw.fetch(native), None) is None):
            raise ValueError(f"{panel}: expected indexed biallelic.2504 native {native} panel with AC, AN and GT")
    tools = {}
    for name_of_tool in ("impute5", "bcftools", "plink2", "liftOver", "samtools"):
        resolved = shutil.which(name_of_tool)
        if not resolved:
            raise FileNotFoundError(f"Missing executable in PATH: {name_of_tool}")
        tools[name_of_tool] = stamp(resolved)
    conf = dict(source=str(kin), output=str(output), panel=str(panel), fasta=fasta,
                chain=str(chain), maps=maps, build="38", segments=segs, names=[name],
                threads=args.threads, memory_gb=args.memory_gb, hours=args.hours, batch=args.batch,
                queue=args.queue, parallel=args.parallel, pilot_samples=args.pilot_samples,
                window_bp=(2**31 - 1 if args.whole_chrom else args.window_bp), buffer_bp=args.buffer_bp,
                keep_batches=os.getenv("IMP_KEEP_BATCHES","0") == "1",
                tools=tools,
                inputs={str(x): stamp(x) for x in deps},
                code={rel: hashfile(HERE / rel) for rel in WORKFLOW_FILES})
    try:
        conf["conc"] = comparison(args, chrom, output)
    except FileNotFoundError:
        if chrom != "XY" or args.dir_conc != str(Path(os.getenv("IMP_DATA", "/work/sph-huangj/data/gen/ygb")) / "38/imp/chr"):
            raise
        prefix = args.dir_conc + "XY"
        if any(Path(prefix + ext).exists() for ext in (".pgen", ".pvar", ".psam")):
            raise
        conf["conc"] = None
        print("chrXY: no comparison PFILE. Preparing PAR panels only; concordance and publication blocked.", flush=True)
    if conf["conc"]:
        conf["inputs"].update(conf["conc"]["inputs"])
    if args.bcf_level != 1:
        conf["bcf_level"] = args.bcf_level
    if args.merge_workers:
        conf["merge_workers"] = args.merge_workers
    if args.pilot_samples:
        tag = f"pilot-{args.pilot_samples}" + ("-whole" if args.whole_chrom else "")
        work = work / tag
    plan = work / name
    plan.mkdir(parents=True, exist_ok=True)
    if (plan / "config.json").is_file():
        saved = json.loads((plan / "config.json").read_text())
        if chrom == "XY" and saved.get("conc") is None and conf["conc"]:
            # Attach a newly available comparator only to a quiescent plan.
            if (plan/"submission.json").exists() or active_jobs(recorded_jobs(plan)):
                raise RuntimeError("Wait for chrXY jobs to finish before attaching comparison data")
            if saved["inputs"] == {k:v for k,v in conf["inputs"].items() if k not in conf["conc"]["inputs"]}:
                saved.update(conc=conf["conc"], inputs=conf["inputs"])
        changed = [k for k in conf if k not in ("code", "parallel") and saved.get(k) != conf[k]]
        changed.extend(k for k in ("merge_workers", "bcf_level") if k in saved and k not in conf)
        if changed:
            raise ValueError(f"{plan}: existing plan differs in {', '.join(changed)}. "
                             "Resume with its original settings or use another IMP_WORK and output directory.")
        freeze_workflow(plan, saved["code"])
        if saved != json.loads((plan/"config.json").read_text()):
            atomic_json(plan/"config.json", saved)
        # Scheduling is per submission. Do not rewrite a frozen config or its stamp.
        return plan, dict(saved, parallel=args.parallel)
    (plan / "logs").mkdir(exist_ok=True)
    assembly = Reference(fasta)
    with (plan / "grch38.bcf.fai").open("w") as index_file:
        print(native, *assembly.index[assembly.contig(native)], sep="\t", file=index_file)
    psam = kin / (name + ".psam")
    groups, sample_counts = plan_samples(psam, plan, chrom, args.batch, args.pilot_samples)
    tasks = []
    jobs = defaultdict(list)
    for seg in segs:
        directory = plan / seg
        directory.mkdir(exist_ok=True)
        for (batch, ploidy), ids in groups.items():
            batchname = f"batch{batch:03d}.{ploidy}"
            write_ids(directory / (batchname + ".ids"), ids)
            jobs[batch].append(len(tasks))
            tasks.append([seg, batchname, ploidy])
    conf["tasks"] = tasks
    conf["batch_jobs"] = [jobs[i] for i in sorted(jobs)]
    conf["sample_counts"] = sample_counts
    retained = Counter()
    for (batch, _), ids in groups.items():
        retained[batch] += len(ids)
    end = min(sample_counts["source"], args.pilot_samples or sample_counts["source"])
    with (plan / "batches.tsv").open("w") as f:
        print("batch", "first_psam_row", "last_psam_row", "n_samples", sep="\t", file=f)
        for i in sorted(jobs):
            first = (i - 1) * args.batch + 1
            print(f"{i:03d}", first, min(i * args.batch, end), retained[i], sep="\t", file=f)
    freeze_workflow(plan, conf["code"])
    atomic_json(plan / "config.json", conf)
    return plan, conf


def atomic_json(path, value):
    with tempfile.NamedTemporaryFile(dir=path.parent, mode="w", delete=False) as file:
        json.dump(value, file, indent=1)
    os.replace(file.name, path)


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
    with pysam.VariantFile(c["panel"], index_filename=c["panel"] + ".csi") as panel:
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
            for block_no, block in enumerate(batches(
                select_records(panel, chrom, start, end, stats), 10000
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
    from impute_order import write_order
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
    (out / "qc.json").write_text(json.dumps(stats, indent=2))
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
    (out / "target.pvar").unlink()


def plink_options(c):
    return ["--threads", c["threads"], "--memory", int(c["memory_gb"] * 1024 * 0.65)]


def impute_batch(plan, c, item, out):
    from impute_order import OrderedBatch
    seg, name, ploidy = item
    d = plan / seg
    ready = d / "prepared"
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
    # IMPUTE5 accepts a uniform target ploidy per process. Catch phase loss
    # explicitly before launching the chromosome windows.
    bad_gt = 'GT~"[/|]"' if ploidy == "male" else 'GT~"^([01]|0/1|1/0)$"'
    invalid = run(
        "bcftools",
        "query",
        "-i",
        f'GT="mis" || ({bad_gt})',
        "-f",
        "%CHROM:%POS\n",
        target,
        capture_output=True,
    ).stdout
    if invalid:
        raise ValueError(
            f"{seg}/{name}: missing GT, incompatible ploidy or unphased heterozygote at "
            f"{invalid.splitlines()[0].decode()}"
        )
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
    with (pysam.VariantFile(ready / "ref.bcf", drop_samples=True, threads=min(4, c["threads"])) as reference,
          OrderedBatch(plan, ready, out, chrom, ids, c) as stream):
        for i, (lo, hi, left, right) in enumerate(
            json.loads((ready / "windows.json").read_text())
        ):
            if not any(lo <= r.pos <= hi for r in reference.fetch(chrom, lo - 1, hi)):
                continue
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
                c["threads"],
                "--seed", "42",
                "--out-ap-field",
                "--no-out-gp-field",
                *(["--haploid"] if ploidy == "male" else []),
            )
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
                    "projection_write_seconds": write_seconds, "bcf_level": stream.level})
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


def merge_regions(cmds, path, chrom, length, threads, max_workers=8, positions=None):
    """Split on POS only. Keep all alleles at a boundary in one shard."""
    workers = min(8, max_workers, threads // 3)
    if workers < 2 or cmds[0][1] != "merge" or not length:
        pipe(cmds, path)
        return
    width = (length + workers * 4 - 1) // (workers * 4)
    starts = range(1, length+1, width)
    spans = [(start, min(length, start+width-1)) for start in starts]
    if positions and positions.is_file():
        # Balance by retained site count, keeping POS-based ownership of indels.
        from array import array
        pos = array("I")
        pos.frombytes(positions.read_bytes())
        n = min(len(pos), workers * 4)
        if not n or pos[-1] > length:
            raise ValueError(f"Invalid GRCh38 partition for {chrom}")
        cuts = [1] + [pos[i*len(pos)//n] for i in range(1,n)] + [length+1]
        spans = [(a, b-1) for a, b in zip(cuts, cuts[1:])]
    def one(span):
        start, end = span
        region = f"{chrom}:{start}-{end}"
        dest = path.with_suffix(f".{start}.bcf")
        local = [list(cmd) for cmd in cmds]
        local[0].extend(["--regions-overlap", "0", "-r", region])
        # Compression shares the per-pipeline CPU budget.
        local[0][local[0].index("--threads")+1] = "0"
        local[-1][local[-1].index("--threads")+1] = str(max(1, threads // workers - len(local)))
        pipe(local, dest)
        print(f"merged {region}", flush=True)
        return dest
    with ThreadPoolExecutor(max_workers=workers) as pool:
        parts = list(pool.map(one, spans))
    run("bcftools", "concat", "--naive", "-o", path, *parts)
    for part_path in parts:
        part_path.unlink()


def merge_segment(plan, c, seg, files, directory, order, iids, ordered, target):
    """Label samples in the merge header, so release needs no chromosome-wide reheader."""
    listing, hdr, ren = (directory / s for s in ("files.list", "merged.hdr", "rename"))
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
    header = [line.replace("ID=AP,Number=2,", "ID=AP,Number=.,") for line in header
              if not line.startswith(("##reference=", "##assembly="))]
    header += ["##reference=GRCh38", "##imputation_panel=" + PANEL,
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
        length = contig.length if contig and seg.isdigit() else None
    readers = max(0, (threads - 2) // 3)
    writers = max(0, threads - readers - (3 if actual != order else 2))
    if len(files) > 1:
        cmds = [[*merge, "--use-header", hdr, "--threads", readers, "-Ou"]]
    else:
        # Reheader on an uncompressed stream avoids a second compression pass.
        cmds = [["bcftools", "view", "--no-version", "-Ou", files[0]],
                ["bcftools", "reheader", "-h", hdr, "-"]]
    cmds.append(["bcftools", "annotate", "--no-version", "-x", "INFO",
                 "--rename-annots", ren])
    if actual != order:
        cmds[-1].append("-Ou")
        cmds.append(["bcftools", "view", "--no-version", "-I", "-S", ordered])
    cmds[-1].extend(["-Ob" + str(c.get("bcf_level", 1)), "--threads", writers])
    print(f"merge {seg}: up to {min(workers, max(1, threads // 3)) if length else 1} workers, "
          f"reorder samples={actual != order}", flush=True)
    merge_regions(cmds, target, chrom, length, threads, workers,
                  plan / seg / "prepared/grch38.u32")

    with target.open("rb") as fh, pysam.VariantFile(fh) as v:
        if list(v.header.samples) != iids or "HDS" not in v.header.formats:
            raise ValueError(f"{seg}: cohort sample order or HDS mismatch")


def finalize(plan, c, name, out):
    # Verify the entire chromosome before opening a merge or writing any output.
    for seg, batch, _ in c["tasks"]:
        folder = plan / seg / batch
        for filename in ("qc.json", "result.bcf", "result.bcf.csi"):
            path = folder / filename
            if not path.is_file() or not path.stat().st_size:
                raise RuntimeError(f"{name}: incomplete batch {seg}/{batch}, missing or empty {filename}")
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
    parts = []
    for seg in segs:
        items = [item for item in c["tasks"] if item[0] == seg]
        files = [plan / seg / item[1] / "result.bcf" for item in items]
        merge_dir = out / (seg + ".merge")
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
        path = out / (seg + ".bcf")
        merge_segment(plan, c, seg, files, merge_dir, order, iids, ordered, path)
        shutil.rmtree(merge_dir)
        parts.append(path)
    bcf = out / (name + ".bcf")
    if len(parts) > 1:
        run("bcftools", "concat", "--naive", "-o", bcf, *parts)
        for f in parts:
            f.unlink()
    elif parts[0] != bcf:
        parts[0].replace(bcf)
    expected = sum(json.loads((plan / s / "prepared/qc.json").read_text())["retained_panel"]
                   for s in segs)
    if index(bcf, c["threads"]) != expected:
        raise ValueError("Merged sample batches have different sites")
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
        "--make-pgen",
        "--out",
        out / name,
        *plink_options(c),
    )
    prefix = out / name
    with open(str(prefix) + ".psam") as f:
        header = (
            next(line for line in f if not line.startswith("##")).lstrip("#").split()
        )
        actual = [line.split()[header.index("IID")] for line in f]
    if actual != iids:
        raise ValueError("Changed PLINK sample order")
    shutil.copyfile(sample_path, str(prefix) + ".psam")
    # Maintain the UKB convention: both PAR intervals share chrXY.pvar, with CHROM=XY.
    count = 0
    with (
        Path(str(prefix) + ".pvar").open() as src,
        (out / "clean.pvar").open("w") as dst,
    ):
        for line in src:
            if line.startswith("#"):
                if line.startswith("#CHROM"):
                    dst.write("#CHROM\tPOS\tID\tREF\tALT\n")
                continue
            fields = line.rstrip().split("\t")
            if name == "chrXY":
                if (
                    fields[0] not in ("PAR1", "PAR2")
                    or part("38", int(fields[1])) != fields[0]
                ):
                    raise ValueError("Unexpected PAR label or coordinate")
                fields[0] = "XY"
            elif fields[0] != name[3:]:
                raise ValueError(f"Unexpected chromosome {fields[0]} in {name}")
            print(*fields[:5], sep="\t", file=dst)
            count += 1
    if count != expected:
        raise ValueError("Final PVAR row count mismatch")
    (out / "clean.pvar").replace(str(prefix) + ".pvar")
    with (out / "qc.json").open("w") as f:
        json.dump({"samples": len(order), "variants": count}, f)


PRODUCTS = (".pgen", ".psam", ".bcf", ".bcf.csi", ".samples.tsv", ".pvar")
MANIFEST = ".chm-imputation.json"


@contextlib.contextmanager
def output_state(c):
    folder = Path(c["output"])
    folder.mkdir(parents=True, exist_ok=True)
    fd = os.open(folder, os.O_RDONLY)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        marker = folder / MANIFEST
        identity = {"format": 1, "build": "GRCh38", "panel": PANEL,
                    "target": c["source"], "first_n_samples": c["pilot_samples"]}
        if marker.is_file():
            state = json.loads(marker.read_text())
            if state.get("identity") != identity:
                raise ValueError(f"Different target cohort or panel already owns {folder}")
        else:
            if any(folder.iterdir()):
                raise FileExistsError(f"{folder} already contains data. Preserve the previous release or choose --dir-out.")
            state = {"identity": identity, "chromosomes": {}}
        yield marker, state
    finally:
        os.close(fd)


def recorded_jobs(plan):
    path = plan / "jobs.tsv"
    if not path.is_file():
        return []
    rows = [line.split() for line in path.read_text().splitlines() if line.strip()]
    if any(len(row) != 4 or not row[0].isdigit() for row in rows):
        raise ValueError(f"Invalid LSF job journal: {path}")
    return rows


def lsf_states(jid):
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


def guard_legacy_jobs(old, owner=False):
    jobs = recorded_jobs(old)
    if (old / "submission.json").exists() or (old / "queue-wave.json").exists() or (owner and not jobs):
        raise RuntimeError(f"Check the submission records of the legacy plan before takeover: {old}")
    active = active_jobs(jobs)
    if active:
        raise RuntimeError(f"Legacy plan {old} has active LSF jobs: {' '.join(active)}. "
                           "Inspect with bjobs -l JOBID and retry when they are terminal.")


def claim(plan, c):
    name = c["names"][0]
    with output_state(c) as (marker, state):
        owner = state["chromosomes"].get(name)
        if owner == str(plan):
            return
        if any(os.path.lexists(marker.parent / (name+e)) for e in (*PRODUCTS, ".pgen.pgi")):
            raise FileExistsError(f"Preserving existing {name} products at {marker.parent}")
        if owner:
            old = Path(owner)
            if old.resolve().parent != plan.resolve() or not (old / "config.json").is_file():
                raise ValueError(f"{name} belongs to another plan: {old}")
            if (old / (name + ".published.json")).exists() or (old / (name + ".finished")).exists():
                raise FileExistsError(f"{name}: previous plan has final or partially published products: {old}")
            guard_legacy_jobs(old, owner=True)
            print(f"{name}: previous plan is inactive. Old logs retained in {old}", flush=True)
        else:
            # The release folder may have been removed while legacy jobs still exist.
            for file in plan.glob("*/config.json"):
                previous = json.loads(file.read_text())
                if previous.get("output") == c["output"] and name in previous.get("names", []):
                    guard_legacy_jobs(file.parent)
        state["chromosomes"][name] = str(plan)
        atomic_json(marker, state)


def publish(plan, c, name):
    from lift_layout import link_or_copy
    result = plan / (name + ".finished")
    with output_state(c) as (marker, state):
        if state["chromosomes"].get(name) != str(plan):
            raise ValueError(f"Lost output ownership: {name}")
        files = []
        products = list(PRODUCTS)
        if (result / (name + ".pgen.pgi")).is_file():
            products.insert(1, ".pgen.pgi")
        for ext in products:
            path = marker.parent / (name + ext)
            src = result / (name + ext)
            if path.is_symlink():
                raise FileExistsError(path)
            if not path.exists() or not path.samefile(src):
                # Re-publish only files explicitly owned by this immutable plan.
                with tempfile.TemporaryDirectory(dir=marker.parent, prefix=".impute-") as tmp:
                    temp = Path(tmp) / "product"
                    link_or_copy(src, temp)
                    temp.replace(path)
            files.append(path)
        atomic_json(plan / (name + ".published.json"), {str(p): stamp(p) for p in files})
    if not c["keep_batches"]:
        for seg, batch, _ in c["tasks"]:
            if segment_file(seg) == name:
                for ext in (".bcf", ".bcf.csi"):
                    (plan / seg / batch / ("result" + ext)).unlink(missing_ok=True)


@contextlib.contextmanager
def lock(path):
    with open(path, "a") as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        yield


def worker(plan, stage, index0):
    c = json.loads((plan / "config.json").read_text())
    for path, expected in c["inputs"].items():
        if stamp(path) != expected:
            raise RuntimeError(f"Input changed after planning: {path}")
    original = (plan / "workflow").resolve()
    if HERE != original:
        raise RuntimeError(f"This worker must run the plan's workflow snapshot at {plan}/workflow")
    for rel, expected in c["code"].items():
        if hashfile(original / rel) != expected:
            raise RuntimeError(f"Workflow snapshot changed: {original / rel}")
    for binary, expected in c["tools"].items():
        actual = shutil.which(binary)
        if not actual or stamp(actual) != expected:
            raise RuntimeError(f"Worker PATH resolves a different {binary} from the submitting node")
    if stage == "conc":
        run_stage(plan, c, ["standalone"], Path(c["basis"])/"conc", conc_stage)
    elif stage == "prepare":
        seg = c["segments"][index0]
        run_stage(plan, c, seg, plan / seg / "prepared", prepare)
        if c.get("conc"):
            run_stage(plan, c, ["prepare", seg], plan / seg / "conc_ref", conc_stage)
    elif stage in ("impute", "compare"):
        for task_index in c["batch_jobs"][index0]:
            item = c["tasks"][task_index]
            if not (plan / item[0] / "prepared/qc.json").is_file():
                raise RuntimeError(f"Missing prepare result for segment {item[0]}; see {plan}/logs")
            if stage == "impute":
                run_stage(plan, c, item, plan / item[0] / item[1], impute_batch)
                continue
            seg, batch, _ = item
            run_stage(plan, c, ["compare", seg, batch], plan/seg/batch/"conc", conc_stage)
            (plan/seg/"conc_ref"/(batch+".blocks")).unlink(missing_ok=True)
    elif stage == "report":
        run_stage(plan, c, ["report"], plan/"conc", conc_stage)
        verify_concordance(plan, c)
    elif stage == "merge":
        name = c["names"][index0]
        verify_concordance(plan, c)
        for seg, batch, _ in c["tasks"]:
            (plan/seg/batch/"conc/sums.npy").unlink(missing_ok=True)
        run_stage(plan, c, name, plan / (name + ".finished"), finalize)
        publish(plan, c, name)
    else:
        raise ValueError(stage)


def run_stage(plan, c, item, dst, fn):
    with lock(str(dst) + ".lock"):
        if not (dst / "qc.json").exists():
            with tempfile.TemporaryDirectory(
                prefix=dst.name + ".", dir=dst.parent
            ) as tmp:
                staged = Path(tmp) / "stage"
                staged.mkdir()
                fn(plan, c, item, staged)
                staged.rename(dst)
            print(f"Completed {dst}", flush=True)


def workflow(plan, c):
    # Preserve the original config stamp and frozen code for pre-split plans.
    code = {rel: hashfile(HERE / rel) for rel in WORKFLOW_FILES}
    if code == c["code"]:
        return plan / "workflow"
    # Scheduler-only changes do not invalidate prepared panels. The workers
    # still execute the exact original snapshot, verified against config.json.
    rel = "f/imputation.py"
    def executable_shell(path):
        # The help text is not used by any worker.
        before, marker, tail = path.read_bytes().partition(b"cat <<'HELP'")
        return before + tail.split(b"\nHELP\n",1)[-1] if marker else before
    if set(code) == set(c["code"]) and all(code[k] == c["code"][k] for k in code if k not in (rel, "impute.sh")):
        if executable_shell(HERE/"impute.sh") != executable_shell(plan/"workflow/impute.sh"):
            raise ValueError(f"{plan}: worker shell changed")
        import ast
        freeze_workflow(plan, c["code"])
        def worker_code(path):
            # Normalize only the previous concurrency settings for prepared plans.
            source = path.read_text().replace("batch=10000, parallel=8,", "batch=10000, parallel=0,")
            source = source.replace('if k != "code" and saved.get(k)', 'if k not in ("code", "parallel") and saved.get(k)')
            source = source.replace("return plan, saved", "return plan, dict(saved, parallel=args.parallel)")
            source = source.replace("a.batch,a.parallel,a.window_bp", "a.batch,a.window_bp")
            tree = ast.parse(source)

            scheduling = {"workflow", "submit", "show_status"}
            tree.body = [node for node in tree.body if not (
                isinstance(node, ast.FunctionDef) and node.name in scheduling)]
            return ast.dump(tree)
        if worker_code(HERE / rel) == worker_code(plan / "workflow" / rel):
            return plan / "workflow"
    raise ValueError(f"{plan}: workflow changed. Use a fresh work and output directory.")


def checkpoints(plan, c):
    def ready(folder):
        return (folder/"qc.json").is_file()

    def batch_done(job, compare):
        for i in job:
            seg, batch, _ = c["tasks"][i]
            folder = plan/seg/batch
            if compare:
                if not ready(folder/"conc"):
                    return False
            elif not ready(folder) or not (folder/"result.bcf").is_file():
                return False
        return True

    return {
        "prepare": [ready(plan/x/"prepared") and (not c.get("conc") or ready(plan/x/"conc_ref")) for x in c["segments"]],
        "impute": [batch_done(j, False) for j in c["batch_jobs"]],
        "compare": [batch_done(j, True) for j in c["batch_jobs"]],
        "report": [ready(plan/"conc")],
        "merge": [published(plan, c["names"][0])],
    }


def missing_ranges(flags):
    start = None
    for i, complete in enumerate(flags + [True]):
        if not complete and start is None:
            start = i
        elif complete and start is not None:
            while start < i:
                yield start, min(start + 800, i)
                start += 800
            start = None


def submit(plan, c, predecessor=None, mode="run", local=False):
    if c["parallel"] < 0:
        raise ValueError("--parallel must be nonnegative (0 means unlimited)")
    root = str(HERE.parent / "0f")
    sys.path.insert(0, root)
    from qiming_resources import cpu_slots

    queue, slots = cpu_slots(c["queue"], c["threads"], c["memory_gb"], c["hours"])
    journal = plan / "jobs.tsv"

    if all(published(plan, name) for name in c["names"]):
        print("All chromosome outputs are complete.")
        return
    pending_receipt = plan / "submission.json"
    # If interrupted between acknowledgement and journaling, recover the ID once.
    if pending_receipt.exists():
        receipt = json.loads(pending_receipt.read_text())
        if receipt["status"] == "submitted":
            if receipt["job_id"] not in {row[0] for row in recorded_jobs(plan)}:
                with journal.open("a") as f:
                    print(receipt["job_id"], *receipt["range"], sep="\t", file=f)
            pending_receipt.unlink()
        elif receipt.get("status") == "failed" and not receipt.get("job_id") and (
                "job not submitted" in (receipt["stderr"] + receipt["stdout"]).lower()
                or receipt.get("returncode") is None and receipt.get("error") and not receipt["stdout"] and not receipt["stderr"]):
            pending_receipt.unlink()
        else:
            raise RuntimeError(f"Unconfirmed bsub attempt: {pending_receipt}. Check bjobs before retrying.")
    rows = recorded_jobs(plan)
    active = set(active_jobs(rows)) if rows else set()
    if local and active:
        raise RuntimeError(f"{plan}: active LSF jobs {active}")
    frozen = workflow(plan, c)

    def array(stage, first, last, deps=()):
        # LSF's default maximum index is often 1000. Offsets stay outside array indices.
        steps = ("impute", "compare") if stage == "batch" else (stage,)
        if local:
            for i in range(first, last):
                for step in steps:
                    run("bash", frozen/"impute.sh", "worker", plan, step, i,
                        env={**os.environ, "LSB_JOBINDEX": "1"})
            return None
        label = f"impute.{c['names'][0]}.{'batch' if stage == 'impute' else stage}"
        size = last - first
        indices = "1" if size == 1 else f"1-{size}"
        spec = f"{label}[{indices}]"
        if 0 < c["parallel"] < size:
            spec += f"%{c['parallel']}"
        args = [
            "bsub",
            "-q",
            queue,
            "-n",
            str(slots),
            "-W",
            str(c["hours"]) + ":00",
            "-R",
            f"span[hosts=1] rusage[mem={c['memory_gb']}GB/host]",
            "-J",
            spec,
            "-o",
            str(plan / "logs/%J.%I.out"),
            "-e",
            str(plan / "logs/%J.%I.err"),
        ]
        if deps:
            args += ["-w", " && ".join(f"done({jid})" for jid in deps), "-ti"]
        # Both steps inherit the same LSB_JOBINDEX and range offset.
        prefix = ["env", "IMP_ENV=" + os.environ["IMP_ENV"], "bash",
                  str(frozen/"impute.sh"), "worker", str(plan)]
        commands = [shlex.join([*prefix, step, str(first)]) for step in steps]
        commands[-1] = "exec " + commands[-1]
        body = "#!/bin/bash\nset -euo pipefail\n" + "\n".join(commands) + "\n"
        from lsf_submit import submit_attempt, require_submitted
        from submission_io import atomic_json as persist_json
        def persist(value):
            persist_json(pending_receipt, dict(value, range=[stage, first, last]))
        receipt = submit_attempt(args, script=body, persist=persist)
        jid = require_submitted(receipt, pending_receipt)
        with journal.open("a") as f:
            print(jid, stage, first, last, sep="\t", file=f)
            f.flush()
            os.fsync(f.fileno())
        pending_receipt.unlink()
        print(f"{spec}: LSF {jid}", flush=True)
        return jid

    if "basis" in c:
        return next(iter(active), None) or array("conc", 0, 1, [predecessor] if predecessor else [])
    flags = checkpoints(plan, c)
    if flags["report"][0]:
        verify_concordance(plan, c)
        for stage in ("compare", "impute", "prepare"):
            flags[stage] = [True] * len(flags[stage])
    wanted = {"prepare": ["prepare"], "impute": ["impute"],
              "conc": ["compare", "report"], "merge": ["merge"], "run": list(flags)}[mode]
    if not c.get("conc"):
        if mode in ("merge", "conc"):
            raise RuntimeError(f"{plan}: comparison PFILE required")
        if mode == "run":
            print(f"{plan}: stopping after impute until a comparison PFILE is available")
            wanted = ["prepare", "impute"]
    required = {"impute": "prepare", "conc": "impute", "merge": "report"}.get(mode)
    if required and not all(flags[required]):
        raise RuntimeError(f"{plan}: complete {required} first")
    running = [(jid, key, int(lo), int(hi)) for jid,key,lo,hi in rows if jid in active]
    if mode == "run" and c.get("conc") and not any(
            key in ("impute","compare") for _,key,_,_ in running):
        # A retry reuses the imputation checkpoint if only comparison failed.
        flags["batch"] = [a and b for a,b in zip(flags["impute"],flags["compare"],strict=True)]
        wanted = ["prepare", "batch", "report", "merge"]
    if any(key not in wanted and key == "batch" for _,key,_,_ in running):
        raise RuntimeError(f"{plan}: combined batches still active; use run or wait for completion")
    if any(key not in flags for _,key,_,_ in running):
        raise RuntimeError(f"{plan}: wait for legacy jobs {active}")
    previous = None if mode == "prepare" else predecessor
    prep = []
    for stage in wanted:
        # Preparation is independent of all earlier chromosomes.
        deps = [] if stage == "prepare" or not previous else [previous]
        if stage in ("impute","batch"):
            deps.extend(prep)
        for jid, key, lo, hi in running:
            if key == stage:
                print(f"{plan.name} {stage}: reuse LSF {jid}")
                flags[stage][lo:hi] = [True] * (hi-lo)
                deps.append(jid)
        for lo, hi in missing_ranges(flags[stage]):
            jid = array(stage, lo, hi, deps)
            deps = [jid] if jid else []
        if stage == "prepare":
            if mode == "prepare":
                return None
            prep = deps
        else:
            previous = deps[-1] if deps else previous
    return previous


def chromosomes(value):
    default = [*map(str, range(1, 23)), "X"]
    valid = default + ["XY"]
    if value.lower() == "all":
        return default
    out = []
    for token in value.split(","):
        token = token.strip().removeprefix("chr")
        match = re.fullmatch(r"(\d+)-(?:chr)?(\d+)", token)
        if match:
            a, b = map(int, match.groups())
            if not 1 <= a <= b <= 22:
                raise SystemExit(f"Invalid chromosome range: {token}")
            out.extend(map(str, range(a, b+1)))
        else:
            out.append(token)
    if set(out)-set(valid) or len(out) != len(set(out)):
        raise SystemExit("--chr expects unique chromosomes, e.g. 2-22,X,XY")
    return out


def status():
    p = argparse.ArgumentParser(prog="./impute.sh status")
    p.add_argument("--chr", default="all")
    p.add_argument("--dir-out", default=os.getenv("IMP_OUT_DIR"))
    a = p.parse_args(sys.argv[2:])
    print("CHR     PREPARE        IMPUTE         CONC           MERGE")
    for chrom in chromosomes(a.chr):
        show_status(a, chrom)


def show_status(a, chrom):
    name = "chr" + chrom
    work = Path(os.getenv("IMP_WORK", "/work/sph-huangj/analysis/ygb/gen/impute"))
    plan = work / name
    if a.dir_out:
        manifest = Path(a.dir_out) / MANIFEST
        if manifest.is_file():
            owner = json.loads(manifest.read_text())["chromosomes"].get(name)
            if owner:
                plan = Path(owner)
    if not (plan / "config.json").is_file():
        print(f"{name:<8}NO PLAN")
        return
    c = json.loads((plan/"config.json").read_text())
    flags = checkpoints(plan, c)
    live = {}
    if shutil.which("bjobs"):
        for jid, key, _, _ in recorded_jobs(plan):
            states = set(lsf_states(jid)) - {"DONE", "EXIT", "EXPIRED"}
            if states:
                live[key] = "RUN" if "RUN" in states else sorted(states)[0]
    if "batch" in live:
        live["impute"] = live["compare"] = live["batch"]
    def cell(key):
        values = flags[key]
        if flags["merge"][0] or all(values):
            return "DONE"
        return f"{sum(values)}/{len(values)} {live.get(key, '')}"
    conc = cell("report") if all(flags["compare"]) else cell("compare")
    print(f"{name:<8}{cell('prepare'):<15}{cell('impute'):<15}{conc:<15}{cell('merge')}")


def published(plan, name):
    receipt = plan / (name + ".published.json")
    if not receipt.is_file():
        return False
    products = json.loads(receipt.read_text())
    return bool(products) and all(Path(p).is_file() and stamp(p) == old for p, old in products.items())


def qc_python():
    explicit = os.getenv("IMP_CONC_PYTHON")
    envs = Path(os.environ["IMP_ENV"]).parent
    qc_env = Path(os.getenv("IMP_CONC_ENV", envs / "ygb-conc"))
    options = [explicit] if explicit else [
        sys.executable, qc_env / "bin/python", os.environ.get("IMP_CALLER_PYTHON"),
        envs / "brics/bin/python", envs / "allele3-evolution/bin/python",
    ]
    check = ("import sys, numpy, cyvcf2, pgenlib, matplotlib; "
             "assert sys.version_info >= (3,10) and hasattr(pgenlib.PgenReader,'read_dosages_list'); "
             "matplotlib.use('Agg'); import matplotlib.pyplot")
    for exe in options:
        if not exe or not Path(exe).is_file() or not os.access(exe, os.X_OK):
            continue
        trial = sp.run([str(exe), "-B", "-c", check], capture_output=True, text=True)
        if trial.returncode == 0:
            print(f"Concordance Python: {exe}", flush=True)
            return str(Path(exe).absolute())
    raise SystemExit("Concordance needs numpy, pgenlib, cyvcf2 and matplotlib. "
                     "Run ./install.sh env once or set IMP_CONC_PYTHON (see IMPUTE_CONC.md).")


def comparison(a, chrom, output):
    raw = Path(a.dir_conc).expanduser()
    if not raw.is_absolute() and raw.parts[:1] == ("data",) and not raw.parent.exists():
        if raw.parts[:3] == ("data", "gen", "ygb"):
            raw = Path(os.getenv("IMP_DATA", "/work/sph-huangj/data/gen/ygb")).joinpath(*raw.parts[3:])
        else:
            raw = Path("/work/sph-huangj") / raw
    prefix = (raw / ("chr" + chrom) if raw.is_dir() else Path(str(raw) + chrom)).absolute()
    files = [Path(str(prefix) + e) for e in (".pgen", ".psam", ".pvar")]
    pgi = Path(str(prefix) + ".pgen.pgi")
    if pgi.exists():
        files.append(pgi)
    for f in files:
        if not f.is_file() or not f.stat().st_size or Path(str(f)+".aria2").exists():
            raise FileNotFoundError(f"Incomplete comparison PFILE: {f}")
    target = Path(output) / ("chr" + chrom + ".pgen")
    if (files[0].resolve() == target.resolve() or (target.exists() and files[0].samefile(target))
            or prefix.parent.resolve() == Path(output).resolve()):
        raise ValueError(f"Preserving comparator {prefix}. Use a different --dir-out (e.g. .../38/imp1).")
    return dict(prefix=str(prefix), python=a.qc_python, inputs={str(f): stamp(f) for f in files})


def verify_concordance(plan, c):
    """Require a complete, matching report before any batch BCF can be merged."""
    folder = plan / "conc"
    result = json.loads((folder/"qc.json").read_text())
    if (result["inputs"] != c["conc"]["inputs"]
            or result["source_stamp"] != stamp(plan/"config.json")
            or result["chromosome"] != c["names"][0]
            or result["source"] != "batches"
            or result["release_directory"] != str(Path(c["output"]).resolve())):
        raise RuntimeError(f"Concordance report belongs to different inputs: {folder}")
    for filename in ("concordance_by_maf.png", "info_distribution.png",
                     "concordance_by_maf.tsv", "concordance_by_batch.tsv", "info_distribution.tsv"):
        f = folder / filename
        if not f.is_file() or f.stat().st_size == 0:
            raise RuntimeError(f"Incomplete concordance report: {f}")
    print(f"{c['names'][0]}: concordance complete. Report: {folder}", flush=True)


def conc_stage(plan, c, item, dst):
    run(c["conc"]["python"], "-Bu", HERE/"f/impute_conc.py", item[0], plan, dst, *item[1:])
    for path, expected in c["inputs"].items():
        if stamp(path) != expected:
            raise RuntimeError(f"Input changed during concordance: {path}")
    if item[0] in ("standalone", "report"):
        report = json.loads((dst/"qc.json").read_text())
        base = Path(c.get("basis", plan))
        report["release_directory"] = str(Path(c["output"]).resolve())
        identity = base/"config.json"
        if not identity.exists():
            identity = Path(c["output"])/(c["names"][0]+".bcf")
        report["source_stamp"] = stamp(identity)
        atomic_json(dst/"qc.json", report)


def run_conc():
    work = Path(os.getenv("IMP_WORK", "/work/sph-huangj/analysis/ygb/gen/impute")).resolve()
    data = Path(os.getenv("IMP_DATA", "/work/sph-huangj/data/gen/ygb"))
    p = argparse.ArgumentParser(prog="./impute.sh conc")
    p.add_argument("--chr", default="auto")
    p.add_argument("--dir-out", default=os.getenv("IMP_OUT_DIR"))
    p.add_argument("--dir-conc", default=str(data / "38/imp/chr"))
    p.add_argument("--format-conc", choices=["pgen"], default="pgen")
    p.add_argument("--queue", default=os.getenv("IMP_QUEUE","33"))
    p.add_argument("--submit", choices=["local","hpc"], default="local" if os.getenv("IMP_LOCAL") == "1" else "hpc")
    for k, v in dict(threads=20, memory_gb=64, hours=120).items():
        p.add_argument("--"+k.replace("_","-"), type=int, default=int(os.getenv("IMP_"+k.upper(),v)))
    a = p.parse_args(sys.argv[2:])
    if min(a.threads,a.memory_gb,a.hours) < 1:
        p.error("Expected positive resource settings")
    auto = a.chr.lower() in {"auto", "all"}
    chroms = chromosomes("all" if auto else a.chr)
    a.qc_python = qc_python()
    release = Path(a.dir_out).resolve() if a.dir_out else None
    owners = {}
    if release and (release / MANIFEST).exists():
        owners = json.loads((release / MANIFEST).read_text())["chromosomes"]
    work.mkdir(parents=True, exist_ok=True)
    found = 0
    with lock(work / ".submit.lock"):
        previous = None
        for ch in chroms:
            name = "chr" + ch
            base = Path(owners.get(name, work / name))
            old = json.loads((base/"config.json").read_text()) if (base/"config.json").exists() else {}
            output = release or Path(old.get("output", data/"38/imp1"))
            if old and Path(old["output"]).resolve() != output.resolve():
                if auto and not (output/(name+".bcf")).exists():
                    continue
                p.error(f"{base} belongs to a different release. Check --dir-out or IMP_WORK.")
            if "conc" in old and old["conc"] is None:
                if auto:
                    print(f"{name}: missing comparator. Repeat prepare with --dir-conc before conc.")
                    continue
                p.error(f"{name}: repeat prepare with --dir-conc before conc")
            dest = base / "conc"
            tasks = old.get("tasks", [])
            ready = bool(tasks) and all((base/s/b/"result.bcf").is_file() and
                                        (base/s/b/"qc.json").is_file() for s,b,_ in tasks)
            released = all((output/(name+ext)).is_file() for ext in (".bcf",".psam",".pvar"))
            if not ready and not released and not dest.exists():
                if auto:
                    continue
                p.error(f"{name}: wait for all sample BCFs or a complete release at {output}")
            found += 1
            qc = comparison(a, ch, output)
            if (dest / "qc.json").is_file():
                prev = json.loads((dest/"qc.json").read_text())
                identity = base/"config.json" if old else output/(name+".bcf")
                if (prev["inputs"] != qc["inputs"] or prev.get("source_stamp") != stamp(identity)
                        or prev.get("release_directory") != str(output.resolve())):
                    raise ValueError(f"Existing concordance used different inputs: {dest}")
                print(f"{name}: concordance already complete at {dest}")
                continue
            if old.get("conc"):
                if old["conc"]["inputs"] != qc["inputs"]:
                    p.error(f"{name}: comparison inputs differ from the frozen plan")
                previous = submit(base, old, previous, "conc", a.submit == "local") or previous
                continue
            plan = base / "conc-job"
            (plan/"logs").mkdir(exist_ok=True, parents=True)
            sources = {}
            if not ready:
                for ext in (".bcf", ".psam", ".pvar", ".samples.tsv"):
                    path = output / (name+ext)
                    if path.is_file():
                        sources[str(path)] = stamp(path)
            if old:
                sources[str(base/"config.json")] = stamp(base/"config.json")
            c = dict(basis=str(base), output=str(output), names=[name], tasks=tasks, conc=qc,
                     segments=old.get("segments", ["PAR1", "PAR2"] if ch == "XY" else [ch]),
                     inputs={**sources, **qc["inputs"]}, tools={}, queue=a.queue, hours=a.hours,
                     threads=a.threads, memory_gb=a.memory_gb, parallel=1,
                     code={rel: hashfile(HERE/rel) for rel in WORKFLOW_FILES})
            if (plan/"config.json").is_file():
                existing = json.loads((plan/"config.json").read_text())
                if existing != c:
                    if (plan/"submission.json").exists() or active_jobs(recorded_jobs(plan)):
                        raise ValueError(f"Concordance jobs are still active at {plan}")
                    if existing["code"] != c["code"]:
                        raise ValueError(f"Existing concordance snapshot differs at {plan}")
            freeze_workflow(plan, c["code"])
            atomic_json(plan/"config.json",c)
            print(f"{name}: read-only concordance with {qc['prefix']} -> {dest}", flush=True)
            if a.submit == "local":
                run("bash", plan/"workflow/impute.sh", "worker", plan, "conc", 0,
                    env={**os.environ, "LSB_JOBINDEX":"1"})
            else:
                previous = submit(plan, c, previous) or previous
    if not found:
        p.error("No completed batch set or published chromosome. Check --dir-out and IMP_WORK.")


def main():
    if sys.argv[1:2] == ["status"]:
        status()
    elif sys.argv[1:2] == ["conc"]:
        run_conc()
    elif sys.argv[1] in ("prepare", "impute", "merge", "run"):
        data = Path(os.getenv("IMP_DATA", "/work/sph-huangj/data/gen/ygb"))
        work = Path(os.getenv("IMP_WORK", "/work/sph-huangj/analysis/ygb/gen/impute")).resolve()
        p = argparse.ArgumentParser(prog="./impute.sh run")
        p.add_argument("--chr", default=os.getenv("IMP_CHROMS", "all"))
        p.add_argument("--dir-in", default=str(data / "38/hap"))
        p.add_argument("--dir-out", default=os.getenv("IMP_OUT_DIR"))
        p.add_argument("--dir-conc", default=str(data / "38/imp/chr"))
        p.add_argument("--format-conc", choices=["pgen"], default="pgen")
        p.add_argument("--bcf-level", type=int, choices=range(1, 10), default=1)
        p.add_argument("--merge-workers", type=int, default=0)
        p.add_argument("--pilot-samples", type=int, default=0)
        p.add_argument("--whole-chrom", action="store_true")
        p.add_argument("--queue", default=os.getenv("IMP_QUEUE","33"))
        p.add_argument("--submit", choices=["local","hpc"], default="local" if os.getenv("IMP_LOCAL") == "1" else "hpc")
        for key, default in dict(threads=20, memory_gb=64, batch=10000, parallel=0,
                                 window_bp=5000000, buffer_bp=1000000, hours=120).items():
            p.add_argument("--"+key.replace("_","-"), type=int, default=int(os.getenv("IMP_"+key.upper(),default)))
        a = p.parse_args(sys.argv[2:])
        if a.merge_workers < 0 or a.merge_workers > 8:
            p.error("--merge-workers must be 0 (auto) or 1..8")
        a.qc_python = qc_python()
        if a.pilot_samples < 0 or min(a.threads,a.memory_gb,a.batch,a.window_bp,a.buffer_bp,a.hours) < 1:
            p.error("Expected positive resource settings and a non-negative pilot size")
        if os.getenv("IMP_INPUT_BUILD","38") != "38":
            p.error("This release requires lifted GRCh38 inputs")
        canonical = (data / "38/imp").resolve()
        pilot_tag = f"pilot-{a.pilot_samples}" + ("-whole" if a.whole_chrom else "")
        a.dir_out = a.dir_out or (work / pilot_tag / "imp" if a.pilot_samples else data/"38/imp1")
        if a.pilot_samples and Path(a.dir_out).resolve() == canonical:
            p.error("Pilot output must be separate from the full cohort")
        chroms = chromosomes(a.chr)
        work.mkdir(parents=True, exist_ok=True)
        with lock(work / ".submit.lock"):
            plans = [gen_plan(a, chrom, work) for chrom in chroms]
            for plan, c in plans:
                claim(plan,c)
            previous = None
            for plan, c in plans:
                print(f"{c['names'][0]}: {len(c['batch_jobs'])} sample batches, up to {c['batch']} people each. Plan: {plan} -> {c['output']}", flush=True)
                previous = submit(plan, c, previous, sys.argv[1], a.submit == "local") or previous
    elif len(sys.argv) == 5 and sys.argv[1] == "worker":
        plan, stage = Path(sys.argv[2]), sys.argv[3]
        index0 = int(sys.argv[4]) + int(os.environ["LSB_JOBINDEX"]) - 1
        print(f"Starting {plan.name} {stage} element {index0+1}", flush=True)
        try:
            worker(plan, stage, index0)
        except KeyboardInterrupt:
            print(f"Interrupted {plan.name} {stage} element {index0+1} (KeyboardInterrupt)", file=sys.stderr)
            raise SystemExit(130) from None
    else:
        raise SystemExit("Usage: impute.sh run")


if __name__ == "__main__":
    main()
