"""YGB POE command line and small LSF DAG."""

import argparse
import csv
import fcntl
import hashlib
import json
import os
import re
import shlex
import shutil
import subprocess as sp
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
A = [str(i) for i in range(1, 23)]
SEX_CHRS = ["X", "XY"]
PHASE_CHRS = A + SEX_CHRS
TABLE_CHRS = "3,4,5,6,7,11,14,15,16,20"


def table(p):
    with Path(p).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


REF = table(HERE / "table1.tsv")
REG = table(HERE / "imprinted.tsv")
FIELDS = {x["trait"]: x["field"].split(",") for x in table(HERE / "traits.tsv")}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def run(*cmd, **kw):
    cmd = list(map(str, cmd))
    print("+", shlex.join(cmd), flush=True)
    return sp.run(cmd, check=True, **kw)


def write(path, lines):
    with Path(path).open("w") as f:
        for line in lines:
            print(line, file=f)


def dump(p, d):
    tmp = Path(str(p) + ".tmp")
    tmp.write_text(json.dumps(d, indent=2, default=str) + "\n")
    tmp.replace(p)


def tool(key):
    return os.environ.get(key, key.lower())


def plink(o, out, *args):
    run(
        tool("PLINK2"),
        *args,
        "--threads",
        o.threads,
        "--memory",
        max(1024, o.memory_gb * 600),
        "--out",
        out,
    )


class Help(argparse.ArgumentDefaultsHelpFormatter, argparse.RawDescriptionHelpFormatter):
    pass


def args():
    p = argparse.ArgumentParser(
        prog="./poe.sh",
        description="YGB | Parent of origin, autosomes GRCh38. Default: Nature Table 1.",
        formatter_class=Help,
        epilog="""
Examples (run from /work/sph-huangj/scripts/poe)
  ./poe.sh check
  ./1.king.sh run
  # Wait for king.poe/READY.json. Phase never launches KING.
  ./2.phase.sh run
  # Wait for poe.ready or poe.extend.sex and review sex chromosome QC.
  cat /work/sph-huangj/data/gen/ygb/38/hap.poe/poe/sex.qc.tsv
  ./3.impute.sh run
  ./3.impute.sh status
  # Wait for all imputation releases. run never submits imputation.
  ./poe.sh run
  # Wait for poe.test jobs.
  ./poe.paper.sh run
  # Optional chip-only analysis after phase:
  ./poe.sh run --typed-only --dir-work /work/sph-huangj/analysis/poe/chip
  # X and XY have typed-site transmission evidence. Current association scans use autosomes.
  ./poe.sh run --scan genome --traits all --dir-work /work/sph-huangj/analysis/poe/genome
""",
    )
    p.add_argument(
        "action",
        choices=["check", "king", "phase", "run", "tools", "worker"],
        metavar="{check,run}",
        help="check software and inputs | run association after 3.impute.sh",
    )
    gen = Path(os.environ["DIR_GEN"]) / "ygb/38"
    p.add_argument("--dir-king", type=Path, default=gen / "king.poe", help="permanent KING release")
    p.add_argument(
        "--from-origin", type=Path, help="1.king.sh only: import a completed legacy five-batch run"
    )
    p.add_argument("--dir-hap", type=Path, default=gen / "hap.poe", help="phased POE chip PFILEs")
    p.add_argument(
        "--dir-imp", type=Path, default=gen / "imp.poe", help="3.impute.sh release including qc/, read only"
    )
    p.add_argument(
        "--dir-in",
        type=Path,
        default=Path(os.environ["DIR_GEN"]) / "ygb/38/hap.2",
        help="phased chip PFILEs, incl. chrX and chrXY for phase",
    )
    p.add_argument(
        "--dir-work",
        type=Path,
        help="stage runtime override. Defaults to analysis/poe/{1.king,2.phase,main}",
    )
    p.add_argument(
        "--phenotypes",
        type=Path,
        default=Path(os.environ["DIR_YGB"]) / "rap/raw/pheno.tab.gz",
        help="RAP-format YGB TSV[.gz]",
    )
    p.add_argument(
        "--kinship", type=Path, help="use existing ID1 ID2 Kinship IBS0 table instead of KING degree 4"
    )
    p.add_argument(
        "--mt-vcf", type=Path, help="optional WGS-only homoplasmic mtDNA calls, GT, same sample IDs"
    )
    p.add_argument(
        "--scan", choices=["table1", "imprinted", "genome"], default="table1", help="variants to test"
    )
    p.add_argument(
        "--traits",
        default="auto",
        help="auto: Table 1 traits or all 59 for larger scans; all or comma list",
    )
    p.add_argument("--typed-only", action="store_true", help="chip diagnostic, no imputation")
    p.add_argument("--queue", default="38", help="LSF queue")
    p.add_argument("--threads", "--cores", type=int, default=24, help="per non-KING task, KING uses 24")
    p.add_argument("--king-memory-gb", type=int, default=96, help="GB per KING comparison job")
    p.add_argument("--hours", type=int, default=168, help="per task")
    p.add_argument("--memory-gb", type=int, default=240, help="per job, raise for large chromosomes")
    p.add_argument("--group-batch", type=int, default=18000, help="THORIN targets per batch")
    p.add_argument("--submit", choices=["local", "hpc"], default="hpc", help="local runs serially")
    p.add_argument("--dry-run", action="store_true", help="print dependencies without submission")
    p.add_argument("--task", help=argparse.SUPPRESS)
    return p.parse_args()


def config(a):
    a.stage = a.action
    if a.action == "worker":
        require(a.task, "Missing internal task name")
        key = a.task.split(".")[0]
        a.stage = (
            "king"
            if key in ("chip", "king")
            else "phase"
            if key in ("phase", "orient", "export", "ready", "extend")
            else "run"
        )
    if not a.dir_work:
        name = {"king": "1.king", "phase": "2.phase"}.get(a.stage, "main")
        a.dir_work = Path(os.environ["DIR_ANALYSIS"]) / "poe" / name
    for k, v in vars(a).items():
        if isinstance(v, Path):
            setattr(a, k, v.resolve())
    a.phasing = a.stage != "run"
    a.extend_sex = False
    if a.stage == "phase":
        flag = a.dir_hap / "READY.json"
        a.extend_sex = (
            a.task == "extend.sex"
            if a.action == "worker"
            else (flag.is_file() and not json.loads(flag.read_text()).get("sex_chromosomes"))
        )
    a.w = a.dir_work / "add_sex" if a.extend_sex else a.dir_work
    roots = [a.dir_in, a.dir_king, a.dir_hap, a.dir_imp, a.dir_work]
    if a.from_origin:
        require(
            a.stage == "king" and not a.kinship, "Use --from-origin with 1.king.sh only, without --kinship"
        )
        roots.append(a.from_origin)
    require(not a.kinship or a.stage in ("king", "check", "tools"), "Provide --kinship to 1.king.sh only")
    require(not a.mt_vcf or a.stage in ("phase", "check"), "Provide --mt-vcf to 2.phase.sh only")
    for i, root in enumerate(roots):
        for other in roots[i + 1 :]:
            require(
                not (root.is_relative_to(other) or other.is_relative_to(root)),
                f"Use separate paths: {root} and {other}",
            )
    if a.phasing:
        require(not a.typed_only, "Use --typed-only with run. phase always uses chip data.")
        require(a.traits == "auto" and a.scan == "table1", "Set --traits and --scan on run only")
        a.traits = "all"
        a.scan = "genome"  # export once, independently of analysis traits

    a.s = Path(os.environ["POE_SOFTWARE"])
    require(min(a.threads, a.group_batch, a.hours, a.memory_gb, a.king_memory_gb) > 0, "invalid resources")
    traits = a.traits
    if traits == "auto":
        traits = ",".join(dict.fromkeys(r["trait"] for r in REF)) if a.scan == "table1" else "all"
    a.traits = list(FIELDS) if traits == "all" else list(dict.fromkeys(traits.split(",")))
    require(set(a.traits) <= set(FIELDS), "Unknown trait, see f/traits.tsv")
    if a.scan == "table1":
        require(
            set(a.traits) <= {r["trait"] for r in REF},
            "Use --scan imprinted or genome for non-Table 1 traits",
        )
    a.chrs = [
        c
        for c in A
        if a.scan == "genome"
        or (a.scan == "imprinted" and any(r["chr"] == c for r in REG))
        or (a.scan == "table1" and any(r["chr"] == c and r["trait"] in a.traits for r in REF))
    ]
    return a


def tools(o):
    if o.phasing:
        require(shutil.which(tool("PLINK2")), "Missing PLINK 2")
        help_text = sp.check_output([tool("PLINK2"), "--help", "maj-ref"], text=True)
        require("--maj-ref" in help_text and "force" in help_text, "PLINK 2 --maj-ref force required")
        if not o.kinship and o.action != "phase":
            require(shutil.which(tool("KING")), "Missing KING")
            banner = sp.run([tool("KING")], check=False, stdout=sp.PIPE, stderr=sp.STDOUT, text=True).stdout
            require(
                "KING " in banner and "--projection" in banner,
                "KING with --projection required (tested 2.3.2)",
            )
            print(banner.splitlines()[0])
        if o.action == "king":
            print("KING stage tools OK")
            return
    import cyvcf2
    import numpy
    import pgenlib
    import pysam

    print("pgenlib", pgenlib.__file__, "pysam", pysam.__version__)
    print(
        "Python",
        sys.executable,
        sys.version.split()[0],
        "cyvcf2",
        cyvcf2.__version__,
        "numpy",
        numpy.__version__,
    )
    binaries = [tool("PLINK2")]
    if o.stage != "phase":
        binaries.append(tool("REGENIE"))
    if o.phasing:
        binaries += [tool("THORIN"), tool("SHAPEIT5"), "bcftools"]
    for binary in binaries:
        require(shutil.which(binary), "Missing program " + binary)
        print(shutil.which(binary))
    for name, flag in [("THORIN", "--scaffold"), ("SHAPEIT5", "--pedigree"), ("REGENIE", "--pgen")]:
        if (name != "REGENIE" and not o.phasing) or (name == "REGENIE" and o.stage == "phase"):
            continue
        r = sp.run([tool(name), "--help"], check=False, stdout=sp.PIPE, stderr=sp.STDOUT, text=True)
        if name == "REGENIE":
            require("--gz" in r.stdout, "Use a REGENIE build with gzip support")
        require(flag in r.stdout, f"{name} missing {flag} or failed loading libraries")
    if o.phasing:
        plugins = sp.check_output(["bcftools", "plugin", "-l"], text=True).split()
        require({"fixploidy", "fill-tags"} <= set(plugins), "bcftools +fixploidy/+fill-tags required")
        for f in (
            [o.s / "back.chain.gz"]
            + [
                o.s / "Refined_EUR_genetic_map_b37" / f"{sex}_chr{c}.txt"
                for c in A
                for sex in ("male", "female")
            ]
            + [Path(os.environ["POE_MAPS"]) / f"chr{c}.b38.gmap.gz" for c in A + ["X"]]
        ):
            require(f.is_file(), f"Missing {f}")
    # Only poe.paper.sh needs a plotting interpreter.
    print("POE tools OK")


def chip_inputs(o):
    return [o.dir_in / f"chr{c}.{ext}" for c in A + ["X"] for ext in ("pgen", "pvar", "psam")]


def inputs(o):
    king = [o.dir_king / key for key in ("RELEASE.json", "READY.json")]
    if o.stage == "run":
        return (
            king
            + [o.dir_hap / key for key in ("RELEASE.json", "READY.json")]
            + ([] if o.typed_only else [o.dir_imp / "qc" / f"chr{c}" / "READY.json" for c in o.chrs])
            + [
                (o.dir_hap if o.typed_only else o.dir_imp) / f"chr{c}.{ext}"
                for c in o.chrs
                for ext in ("pgen", "psam", "pvar")
            ]
        )
    if o.stage == "phase":
        xy = [o.dir_in / f"chrXY.{ext}" for ext in ("pgen", "pvar", "psam")]
        if o.extend_sex:
            return (
                king
                + [o.dir_hap / item for item in ("RELEASE.json", "READY.json", "poe/eligible")]
                + [o.dir_in / f"chrX.{ext}" for ext in ("pgen", "pvar", "psam")]
                + xy
            )
        return king + chip_inputs(o) + xy + ([o.mt_vcf] if o.mt_vcf else [])
    return [o.phenotypes] + [x for x in (o.mt_vcf, o.kinship) if x] + chip_inputs(o)


def check(o):
    from release import bind, check_origin

    if o.extend_sex:
        from handoff import check_extension

        check_extension(o)
        print("Existing 22-autosome release verified. Adding X and XY only.")
        return
    if o.stage in ("phase", "run"):
        bind(o)
    if o.from_origin:
        check_origin(o)
        print("Publish verified 5-batch KING from", o.from_origin)
        return
    if not o.phasing:
        from handoff import verify_input

        failures = []
        for c in o.chrs:
            try:
                prefix, rows = verify_input(o, c)
                print("Verified", prefix, "N =", len(rows))
                del rows
            except (OSError, ValueError, KeyError) as exc:
                failures.append(f"chr{c} {exc}")
        require(
            not failures,
            "Missing or inconsistent external inputs. No jobs submitted.\n" + "\n".join(failures),
        )
        tools(o)
        print("Association only. No phasing or imputation jobs will be submitted.")
        return
    tools(o)
    for f in inputs(o):
        require(f.is_file() and f.stat().st_size, f"Missing {f}")
    from cohort import columns

    if o.stage != "phase":
        columns(o, True)
    if o.mt_vcf:
        import cyvcf2

        v = cyvcf2.VCF(str(o.mt_vcf))
        require(len(v.samples) > 0, "empty mtDNA sample list")
        print("WGS mtDNA samples", len(v.samples))
        v.close()
    elif o.stage != "king":
        print("No mtDNA WGS supplied. Using pedigrees, X and sibling inference only.")
    print(
        "Kinship",
        o.kinship
        or ("reuse king.kin0" if o.action == "phase" else "KING degree 4, 5 batches, 15 comparisons"),
    )
    if o.action == "king":
        print("Only chip and family inference. Runtime", o.w, "release", o.dir_king)
    else:
        print("POE phasing. Release", o.dir_hap, "runtime", o.w)


def jobs(o):
    if o.phasing:
        from king5 import BLOCKS

        if o.stage == "king":
            if o.from_origin:
                yield "king.publish", []
                return
            yield "chip", []
            comparisons = []
            if not o.kinship:
                for i, j in BLOCKS:
                    name = f"king.{i}.{j}"
                    yield name, ["chip"]
                    comparisons.append(name)
            yield "king.merge", comparisons or ["chip"]
            return
        if getattr(o, "extend_sex", False):
            yield "extend.sex", []
            return
        for c in PHASE_CHRS:
            yield "phase." + c, []
        yield "orient", ["phase." + c for c in PHASE_CHRS]
        for c in PHASE_CHRS:
            yield "export." + c, ["orient"]
        yield "ready", ["export." + c for c in PHASE_CHRS]
        return
    yield "null", []
    for c in o.chrs:
        yield "dosage." + c, []
        yield "test." + c, ["null", "dosage." + c]


def resources(o, name):
    from king5 import CORES

    if re.fullmatch(r"king\.[1-5]\.[1-5]", name):
        return CORES, o.king_memory_gb
    return o.threads, o.memory_gb


def worker(o):
    key, *suffix = o.task.split(".")
    deps = dict(jobs(o))[o.task]
    done = o.w / "done"
    with (done / (o.task + ".lock")).open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if (done / o.task).exists():
            return
        require(all((done / d).is_file() for d in deps), "Unfinished dependencies")
        from release import import_origin, owner, publish_king, verify

        if o.extend_sex:
            from handoff import extend_release

            extend_release(o)
            (done / o.task).touch()
            print("SUCCESS", o.task, flush=True)
            return
        if o.phasing:
            meta = owner(o)
            output = o.dir_king if o.stage == "king" else o.dir_hap
            if (output / "READY.json").exists():
                verify(output, o.stage)
                print("Release already published. No changes.")
                return
            if o.stage == "phase":
                require(verify(o.dir_king, "king")["id"] == meta["king_id"], "KING release changed")
        if o.stage == "run":
            spec = json.loads((o.w / "run.json").read_text())
            king = verify(o.dir_king, "king")
            phase = verify(o.dir_hap, "phase")
            require(
                spec["king_id"] == king["id"] == phase["king_id"] and spec["phase_id"] == phase["id"],
                "Input releases changed since submission",
            )
        if o.task == "chip":
            from cohort import prepare_chip

            prepare_chip(o)
        elif o.task == "king.merge":
            from cohort import finish_king

            finish_king(o)
            publish_king(o)
        elif o.task == "king.publish":
            import_origin(o)
        elif key == "king":
            from king5 import compare

            compare(o, *suffix)
        else:
            from assoc import dosage, null, test
            from handoff import export_hap, ready
            from origin import orient, phase

            {
                "phase": phase,
                "orient": orient,
                "export": export_hap,
                "ready": ready,
                "null": null,
                "dosage": dosage,
                "test": test,
            }[key](o, *suffix)
        (done / o.task).touch()
        print("SUCCESS", o.task, flush=True)


def job_active(jid):
    require(re.fullmatch(r"[0-9]+", str(jid)), "Invalid job ID in jobs.json")
    q = sp.run(
        ["bjobs", "-a", "-noheader", "-o", "stat", str(jid)], check=False, text=True, capture_output=True
    )
    msg = (q.stdout + " " + q.stderr).strip()
    if re.search(r"job\s*<" + str(jid) + r">\s+(?:is )?not found", msg, re.IGNORECASE):
        return False
    if q.returncode:
        raise RuntimeError(f"Cannot check LSF job {jid}: {msg}")
    return q.stdout.strip() not in ("", "DONE", "EXIT")


def launch(o):
    if o.dry_run:
        for name, parents in jobs(o):
            cores, gb = resources(o, name)
            print(f"poe.{name} cores={cores} memory={gb}GB <-", *parents)
        return
    from release import claim, target, verify

    if o.phasing and not o.extend_sex and (target(o) / "READY.json").is_file():
        meta = verify(target(o), o.stage)
        if o.stage == "phase":
            require(meta["king_id"] == verify(o.dir_king, "king")["id"], "KING release mismatch")
        require(str(o.dir_in) == meta["dir_in"], "Existing release uses different hap.2 input")
        if o.stage == "king":
            require(
                str(o.phenotypes) == meta["phenotypes"]
                and (str(o.kinship) if o.kinship else None) == meta["kinship"],
                "Different KING inputs",
            )
        else:
            require((str(o.mt_vcf) if o.mt_vcf else None) == meta["mt_vcf"], "Different mtDNA input")
        for path, stamp in meta["sources"].items():
            p = Path(path)
            if p.exists():
                st = p.stat()
                require(
                    [st.st_size, st.st_mtime_ns] == stamp,
                    f"Source changed since publication: {p}. Preserving existing release.",
                )
        print("Already published. No jobs submitted.", target(o) / "READY.json")
        return
    check(o)
    require(o.submit == "local" or shutil.which("bsub"), "Use the LSF login node or --submit local")

    o.w.mkdir(parents=True, exist_ok=True)
    with (o.w / ".launch").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        manifest = o.w / "run.json"
        spec = {
            k: str(v) if isinstance(v, Path) else v
            for k, v in vars(o).items()
            if k
            not in ("action", "task", "submit", "queue", "hours", "memory_gb", "king_memory_gb", "dry_run")
        }
        spec["sources"] = {str(f): [f.stat().st_size, f.stat().st_mtime_ns] for f in inputs(o)}
        spec["code"] = {
            f.name: hashlib.sha256(f.read_bytes()).hexdigest()
            for f in HERE.iterdir()
            if f.suffix in (".tsv", ".py") and f.name not in ("paper.py", "test_poe.py")
        }
        if manifest.exists():
            saved = json.loads(manifest.read_text())
            require(
                saved == spec,
                "Inputs, options or code differ. Keep the same release and options, or start with new work paths.",
            )
        else:
            require(
                not any(f.name != ".launch" for f in o.w.iterdir()),
                f"Use a dedicated empty directory: {o.w}",
            )
            dump(manifest, spec)
        folders = {"king": [], "phase": ["phase"], "run": ["tests", "model"]}
        for folder in ["done", "logs", *folders[o.action]]:
            (o.w / folder).mkdir(exist_ok=True)
        if o.phasing and not o.extend_sex:
            claim(o)
        ids = o.w / "jobs.json"
        known = json.loads(ids.read_text()) if ids.exists() else {}
        # An LSF done(old_id) condition never follows a replacement job.
        # Detect such pending descendants before resubmitting any of their parents.
        pending = {name: parents for name, parents in jobs(o) if not (o.w / "done" / name).is_file()}
        live = {name: known[name] for name in pending if name in known and job_active(known[name])}
        require(not live or o.submit == "hpc", "Cannot switch to local while a prior job is active")
        stale = set()
        for name, parents in pending.items():
            if name in live and any(d in pending and (d not in live or d in stale) for d in parents):
                stale.add(name)
        require(
            not stale,
            "Old LSF dependencies cannot follow a retried parent. Check and cancel the blocked pending jobs before retry: "
            + ", ".join(f"poe.{k} <{live[k]}>" for k in sorted(stale)),
        )
        for name, parents in pending.items():
            if name in live:
                print("Active", name, live[name])
                continue
            if o.submit == "local":
                o.task = name
                worker(o)
                continue
            cores, gb = resources(o, name)
            cmd = [
                "bsub",
                "-q",
                o.queue,
                "-n",
                str(cores),
                "-W",
                f"{o.hours}:00",
                "-R",
                f"span[hosts=1] rusage[mem={gb}GB/host]",
                "-J",
                "poe." + name,
                "-o",
                str(o.w / "logs" / (name + ".%J.log")),
            ]
            waiting = [f"done({live[d]})" for d in parents if d in live]
            if waiting:
                cmd += ["-w", " && ".join(waiting)]
            entry = {"king": "1.king.sh", "phase": "2.phase.sh", "run": "poe.sh"}[o.stage]
            payload = ["bash", str(HERE.parent / entry), "worker", *sys.argv[2:], "--task", name]
            out = sp.check_output(
                cmd,
                input="#!/bin/bash\nset -eu\ncd "
                + shlex.quote(os.getcwd())
                + "\nexec "
                + shlex.join(payload)
                + "\n",
                text=True,
            )
            print(name, out.strip())
            match = re.search(r"<(\d+)>", out)
            require(match, "Could not parse bsub job ID, inspect bjobs")
            live[name] = known[name] = match[1]
            dump(ids, known)
    if o.action == "king":
        print("No phasing submitted. Wait for", o.dir_king / "READY.json")
        print("Then run ./2.phase.sh run.")
    elif o.phasing:
        print("Wait for the 24-chromosome READY.json and review", o.dir_hap / "poe/sex.qc.tsv")
        print("Batch plan", o.dir_hap / ("poe/batches.all.tsv" if o.extend_sex else "poe/batches.tsv"))
        print("Submit separately for all autosomes, X and XY after review:")
        cmd = [
            "bash",
            HERE.parent / "3.impute.sh",
            "run",
            "--dir-in",
            o.dir_hap,
            "--dir-out",
            o.dir_imp,
            "--queue",
            o.queue,
            "--threads",
            o.threads,
        ]
        print(shlex.join(map(str, cmd)))
    else:
        print("After successful test jobs: ./poe.paper.sh run --dir-work", o.w)


if __name__ == "__main__":
    sys.modules["poe"] = sys.modules[__name__]
    try:
        o = config(args())
        {"check": check, "king": launch, "phase": launch, "run": launch, "worker": worker, "tools": tools}[
            o.action
        ](o)
    except (OSError, ValueError, KeyError, sp.CalledProcessError, RuntimeError) as exc:
        sys.exit("[poe] " + str(exc))
