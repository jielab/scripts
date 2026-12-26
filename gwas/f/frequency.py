"""Build reusable biallelic RAF tables and stream GWAS EAF checks (format.sh)."""
from __future__ import annotations

import argparse
import concurrent.futures
import contextlib
import fcntl
import gzip
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "0f"))
from chromosome_selection import select, PAR
from ref_alleles import IndexedFasta, check_build

CPP = HERE / "frequency.cpp"
SCHEMA = 1
CHROMS = [str(i) for i in range(1, 23)] + ["X", "XY", "Y", "MT"]


def stamp(p):
    p = Path(p)
    s = p.stat()
    return [str(p.resolve()), s.st_size, s.st_mtime_ns]


@contextlib.contextmanager
def lock(path):
    with path.open("a+") as fd:
        fcntl.flock(fd, fcntl.LOCK_EX)
        yield


def engine():
    base = Path(os.environ.get("GWAS_ANALYSIS_ROOT", Path.home() / ".cache/gwas")) / "format/cache"
    base.mkdir(parents=True, exist_ok=True)
    exe = base / "frequency"
    with lock(base / "frequency.lock"):
        info = base / "frequency.json"
        if not exe.exists() or not info.exists() or info.read_text() != json.dumps(stamp(CPP)):
            with tempfile.TemporaryDirectory(dir=base) as tmp:
                binary = Path(tmp) / "frequency"
                subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O3", str(CPP),
                                "-o", str(binary)], check=True)
                binary.replace(exe)
                info.write_text(json.dumps(stamp(CPP)))
    return str(exe)


def panels(root, build, csv, tag):
    sources = [s.strip().lower() for s in csv.split(",")]
    if len(set(sources)) != len(sources) or set(sources) - {"ygb", "gnomad", "1kg"}:
        raise ValueError("--eaf-source expects unique names from ygb,gnomad,1kg")
    if build not in ("37", "38"):
        raise ValueError("Specify the final GRCh build (37 or 38)")
    if "gnomad" in sources and build != "38":
        raise ValueError("gnomAD sites here are GRCh38 only. Use ygb on GRCh37 or lift the GWAS first.")
    if not re.fullmatch(r"AF(?:_[A-Za-z0-9_]+)?", tag):
        raise ValueError("--gnomad-af expects AF or an exact INFO field such as AF_nfe")
    return {s: Path(root).resolve() / build / s / (tag if s == "gnomad" else "") for s in sources}


def snapshot(env):
    ds = panels(env["RAF_ROOT"], env["REF_BUILD"], env["EAF_SOURCE"], env["GNOMAD_AF"])
    dif, gap = (float(env[k]) for k in ("EAF_MAX_DIFF", "EAF_MIN_MARGIN"))
    if not (0 <= dif <= 0.5 and 0 < gap <= 1):
        raise ValueError("Expected --eaf-max-diff in [0,0.5] and --eaf-min-margin in (0,1]")
    out = dict(schema=SCHEMA, max_diff=dif, min_margin=gap, sources=list(ds), engine=stamp(CPP),
               helper=stamp(__file__), build=env["REF_BUILD"], files={})
    for name, folder in ds.items():
        entries = {}
        for chrom in CHROMS:
            path = folder / f"chr{chrom}.raf"
            meta = path.with_suffix(".raf.json")
            if not path.exists() and not meta.exists():
                continue
            if not meta.is_file():
                raise ValueError(f"Missing RAF receipt for {path}. Run make-raf again.")
            state = json.loads(meta.read_text())
            sig = state["input"]
            if (sig["schema"], sig["source"], sig["build"], sig["chrom"], sig["tag"]) != (
                    SCHEMA, name, env["REF_BUILD"], chrom, env["GNOMAD_AF"] if name == "gnomad" else "-"):
                raise ValueError(f"Incompatible RAF table: {path}")
            if state["data"] != [stamp(path), stamp(str(path)+".idx")]:
                raise ValueError(f"Changed RAF or index: {path}. Rebuild with make-raf.")
            entries[chrom] = stamp(meta)
        if not entries:
            raise ValueError(f"No RAF for {name} in {folder}. Run ./format.sh make-raf first.")
        out["files"][name] = entries
    return out


def run_fill(env, stdin, stdout, header="-"):
    cfg = snapshot(env)
    ds = panels(env["RAF_ROOT"], cfg["build"], env["EAF_SOURCE"], env["GNOMAD_AF"])
    prefix = Path(env["QC_PREFIX"])
    prefix.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=prefix.parent) as tmp:
        work = Path(tmp)/"eaf"
        args = [engine(), "fill", str(work), str(cfg["max_diff"]), str(cfg["min_margin"]), header, *par_bounds(cfg["build"])]
        for name, folder in ds.items():
            args.extend([name, str(folder)])
        subprocess.run(args, stdin=stdin, stdout=stdout, check=True)
        if snapshot(env) != cfg:
            raise RuntimeError("Reference files changed during EAF processing")
        with (work.with_suffix(".review.tsv")).open("rb") as src, gzip.open(
                work.with_suffix(".review.tsv.gz"), "wb", compresslevel=2) as dst:
            shutil.copyfileobj(src, dst, 2**20)
        for suffix in (".tsv", ".review.tsv.gz"):
            work.with_suffix(suffix).replace(str(prefix)+".eaf"+suffix)


def choose_chroms(value):
    return select(value, ("X", "XY", "Y", "MT"))


def par_bounds(build):
    return [str(x) for pair in PAR[str(build)] for x in pair]


def unique(paths):
    files = sorted({p for p in paths if p.is_file()})
    if len(files) > 1:
        raise ValueError(f"Ambiguous input files: {files}")
    return files[0] if files else None


def sources(a, name, chrom):
    if name == "gnomad":
        base = a.dir_gnomad
        path = unique(p for label in (["MT", "M"] if chrom == "MT" else ["X" if chrom == "XY" else chrom])
                      for ext in (".vcf.bgz", ".vcf.gz", ".vcf", ".vcf.bgzf")
                      for p in [base/f"chr{label}{ext}", *base.glob(f"*.chr{label}{ext}")])
        return [dict(vcf=path)] if path else []
    base = a.dir_ygb if name == "ygb" else a.dir_1kg
    groups = []
    labels = [chrom]
    if chrom == "XY" and not any((base / ("chrXY"+suffix)).is_file()
                                 for suffix in (".pgen", ".acount", ".account", ".pvar", ".pvar.zst")):
        labels = ["PAR1", "PAR2"]
    for label in labels:
        stem = base / ("chr"+label)
        counts = unique(stem.with_suffix(s) for s in (".acount", ".account")) if not a.recount else None
        pvar = unique(stem.with_suffix(s) for s in (".pvar", ".pvar.zst"))
        if not pvar and not counts and not stem.with_suffix(".pgen").exists():
            continue
        if counts:
            group = dict(counts=counts)
            if pvar:
                group["pvar"] = pvar
        else:
            if not pvar:
                raise ValueError(f"No PVAR for {stem}")
            group = dict(pvar=pvar, pgen=stem.with_suffix(".pgen"), psam=stem.with_suffix(".psam"))
            if a.keep:
                group["keep"] = a.keep
        groups.append(group)
    return groups


def plink_counts(group, tmp):
    prefix = group["pgen"].with_suffix("")
    cmd = ["plink2", "--pfile", str(prefix)]
    if group["pvar"].suffix == ".zst":
        cmd += ["vzs"]
    if "keep" in group:
        cmd += ["--keep", str(group["keep"])]
    cmd += ["--nonfounders", "--freq", "counts", "cols=chrom,pos,ref,alt,altfreq,nobs",
            "--threads", "1", "--memory", os.environ.get("GWAS_EAF_MEMORY_MB", "2048"),
            "--out", str(tmp/"recount")]
    subprocess.run(cmd, check=True, stdout=sys.stderr)
    return tmp/"recount.acount"


def pipe(commands, output):
    with contextlib.ExitStack() as stack:
        jobs = []
        for i, cmd in enumerate(commands):
            inp = jobs[-1].stdout if jobs else None
            out = output if i == len(commands)-1 else subprocess.PIPE
            jobs.append(stack.enter_context(subprocess.Popen(cmd, stdin=inp, stdout=out)))
            if inp is not None:
                inp.close()
        for job in reversed(jobs):
            if job.wait():
                raise subprocess.CalledProcessError(job.returncode, job.args)


def metrics(path):
    return dict((a, int(b)) for a,b in (x.split("\t") for x in path.read_text().splitlines()[1:]))


def build_one(a, exe, job):
    name, folder, ch, groups = job
    tag = a.gnomad_af if name == "gnomad" else "-"
    target = folder / f"chr{ch}.raf"
    receipt = target.with_suffix(".raf.json")
    files = [a.ref_fasta, Path(str(a.ref_fasta)+".fai")]
    if a.ref_fasta.suffix in (".gz", ".bgz", ".bgzf"):
        files.append(Path(str(a.ref_fasta)+".gzi"))
    files += [p for group in groups for p in group.values()]
    sig = dict(schema=SCHEMA, source=name, build=a.grch, chrom=ch, tag=tag,
               min_an=a.min_an, files=[stamp(p) for p in files], engine=stamp(CPP), helper=stamp(__file__))
    if ch in ("X", "XY"):
        sig["partition"] = ch
    folder.mkdir(parents=True, exist_ok=True)
    outputs = [target, target.with_suffix(".raf.idx")]
    with lock(target.with_suffix(".raf.lock")):
        if not a.replace and receipt.exists() and all(p.exists() for p in outputs):
            old = json.loads(receipt.read_text())
            if old["input"] == sig and old["data"] == [stamp(p) for p in outputs]:
                print(f"[RAF] Reuse {target}", flush=True)
                return
        with tempfile.TemporaryDirectory(dir=folder) as tmp:
            work = Path(tmp)
            seq = work / "sequence"
            with contextlib.closing(IndexedFasta(a.ref_fasta)) as fa, seq.open("w") as out:
                check_build(fa, a.grch)
                contig = "X" if ch == "XY" else ch
                n = fa.index[fa.contig(contig)][0]
                for i in range(0, n, 2**20):
                    out.write(fa.fetch(contig, i+1, min(2**20, n-i)))
            raw = work / "raw"
            raf = work / "data.raf"
            idx_cmd = [exe, "index", str(raf), str(work/"index.tsv")]
            totals = {}
            for group in groups:
                if "vcf" in group:
                    src, pvar = group["vcf"], "-"
                elif "counts" in group:
                    src, pvar = group["counts"], group.get("pvar", "-")
                    if str(pvar).endswith(".zst"):
                        with (work/"variants.pvar").open("wb") as dst:
                            subprocess.run(["zstd", "-dc", str(pvar)], stdout=dst, check=True)
                        pvar = work/"variants.pvar"
                else:
                    src, pvar = plink_counts(group, work), "-"
                reader = ["gzip", "-dc", str(src)] if src.suffix in (".gz", ".bgz", ".bgzf") else ["cat", str(src)]
                convert = [exe, "extract", ch, tag, str(seq), str(pvar), str(work/"qc.tsv"), str(a.min_an), *par_bounds(a.grch)]
                if name == "gnomad":
                    pipe([reader,convert,idx_cmd], None)
                else:
                    with raw.open("ab") as out:
                        pipe([reader,convert], out)
                for k,v in metrics(work/"qc.tsv").items():
                    totals[k] = totals.get(k,0)+v
            if name != "gnomad":
                # Position-only 38 PVAR views preserve genotype order, not coordinate order.
                pipe([["sort","--parallel=1","-S","256M","-T",tmp,"-k2,2n",str(raw)],idx_cmd], None)
            totals.update(metrics(work/"index.tsv"))
            if not totals.get("INPUT"):
                raise ValueError(f"No input rows for {target}")
            if [stamp(p) for p in files] != sig["files"]:
                raise ValueError(f"Source changed during RAF export: {target}")
            receipt.unlink(missing_ok=True)
            raf.replace(target)
            raf.with_suffix(".raf.idx").replace(outputs[1])
            info = dict(input=sig, data=[stamp(p) for p in outputs], qc=totals)
            (work/"state").write_text(json.dumps(info,indent=2)+"\n")
            (work/"state").replace(receipt)
            print(f"[RAF] {target} {json.dumps(totals,sort_keys=True)}",flush=True)


def boolean(value):
    if value.upper() not in ("TRUE","FALSE"):
        raise argparse.ArgumentTypeError("expected TRUE or FALSE")
    return value.upper() == "TRUE"


def build(argv):
    parser = argparse.ArgumentParser(prog="./format.sh make-raf", description=__doc__)
    parser.add_argument("--grch", choices=["37","38"], required=True)
    parser.add_argument("--eaf-source", default="ygb", help="ygb,gnomad,1kg (comma-separated)")
    parser.add_argument("--gnomad-af", default="AF", help="exact INFO field. Uses matching AN or AN_<group>")
    parser.add_argument("--min-an", type=int, default=100, help="minimum observed alleles [100]")
    parser.add_argument("--chr", help="autosome or 1-22,X,XY or a subset. Default: available autosomes")
    parser.add_argument("--dir-out-raf", "--dir-raf", dest="dir_raf", type=Path, help="RAF root [data/annot/raf]")
    parser.add_argument("--dir-gnomad", type=Path, help="gnomAD sites [data/annot/gnomad/38/sites]")
    parser.add_argument("--dir-ygb", type=Path, help="YGB imputed PFILE prefix directory [data/gen/ygb/BUILD/imp]")
    parser.add_argument("--dir-1kg", type=Path, help="1000G PFILE prefix directory [data/gen/1kg/BUILD/pfile]")
    parser.add_argument("--ref-fasta", type=Path)
    parser.add_argument("--keep", type=Path, help="PLINK sample subset, implies --recount TRUE")
    parser.add_argument("--recount", type=boolean, default=False, help="regenerate counts from PGEN in scratch")
    parser.add_argument("--replace", type=boolean, default=False)
    parser.add_argument("--jobs", type=int, default=8)
    for key in ("--run-cmd","--foreground"):
        parser.add_argument(key, type=boolean, help=argparse.SUPPRESS)
    a = parser.parse_args(argv)
    if a.min_an < 1 or a.jobs < 1:
        parser.error("--min-an and --jobs must be positive")
    root = Path(os.environ["GWAS_DATA_ROOT"])
    a.dir_raf = a.dir_raf or root/"annot/raf"
    a.dir_ygb = a.dir_ygb or root/"gen/ygb"/a.grch/"imp"
    a.dir_1kg = a.dir_1kg or root/"gen/1kg"/a.grch/"pfile"
    a.dir_gnomad = a.dir_gnomad or root/"annot/gnomad/38/sites"
    a.ref_fasta = a.ref_fasta or Path(os.environ.get("IMP_FASTA"+a.grch) or root/f"gen/1hgp/{a.grch}/fasta/GRCH{a.grch}.fasta.gz")
    a.recount = a.recount or bool(a.keep)
    jobs = []
    ds = panels(a.dir_raf, a.grch, a.eaf_source, a.gnomad_af)
    if a.keep and len(ds.keys()-{"gnomad"})!=1:
        parser.error("--keep requires exactly one PLINK panel")
    for name, folder in ds.items():
        found = []
        for ch in choose_chroms(a.chr if a.chr is not None else "autosome"):
            groups = sources(a, name, ch)
            if groups:
                jobs.append((name, folder, ch, groups))
                found.append(ch)
            elif a.chr is not None:
                raise ValueError(f"Missing {name} input for chr{ch}")
        if not found:
            raise ValueError(f"No input chromosomes found for {name}")
        print(f"[RAF] {name} GRCh{a.grch} chromosomes {','.join(found)}",flush=True)
    exe = engine()
    cores = int(os.environ.get("WORKFLOW_CORES") or os.environ.get("GWAS_CORES") or os.cpu_count() or 1)
    workers = min(a.jobs,len(jobs),max(1,cores//(3 if "gnomad" in ds else 2)))
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(lambda job: build_one(a,exe,job),jobs))


if __name__ == "__main__":
    try:
        action, *args = sys.argv[1:]
        if action == "build":
            build(args)
        elif action == "check":
            snapshot(os.environ)
            engine()
        elif action == "fill":
            run_fill(os.environ, sys.stdin.buffer, sys.stdout.buffer)
        else:
            raise ValueError("Use format.sh make-raf or format.sh format --fill-eaf TRUE")
    except (KeyError, ValueError, OSError, subprocess.CalledProcessError, RuntimeError) as exc:
        sys.exit(f"ERROR: {exc}")
