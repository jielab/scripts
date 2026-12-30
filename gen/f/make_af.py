"""Build and reuse BGZF/Tabix AF panels, one file per source PVAR prefix."""
from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
import fcntl
import gzip
import json
import os
from pathlib import Path
import re
import shutil
import subprocess as sp
import sys
import tempfile

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[2]/"0f"))
import allele_frequency as af
import chromosome_selection as chrom

CHROMS = (*chrom.AUTOSOMES, "X", "XY", "Y", "MT")
EXTENSIONS = (".pvar", ".pvar.gz", ".pvar.zst")
NA = {"", ".", "NA", "nan", "NaN"}
HEADER = """##fileformat=VCFv4.2
##reference=GRCh{build}
##source=gen.make-af
##INFO=<ID=AF,Number=A,Type=Float,Description="ALT frequencies in source ALT order">
##INFO=<ID=AF_SRC,Number=A,Type=String,Description="INFO_AF, AC_AN, PGEN or missing per ALT">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
"""


def stamp(path):
    p = Path(path)
    st = p.stat()
    return [str(p.resolve()), st.st_size, st.st_mtime_ns]


def implementation():
    return [stamp(x) for x in (HERE, af.__file__, chrom.__file__)]


def discover(directory, labels=None, name=None):
    files = {}
    for ext in EXTENSIONS:
        for p in sorted(directory.glob("*"+ext)):
            key = p.name[:-len(ext)]
            if not p.is_file() or key.startswith(".") or (name and name != key):
                continue
            if labels is not None and key not in {"chr"+c for c in labels}:
                continue
            if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*", key) or key in files:
                raise ValueError(f"Unsafe or ambiguous PVAR prefix: {p}")
            files[key] = p
    return files


@contextmanager
def reader(p, *, header_only=False):
    if p.suffix == ".zst":
        with sp.Popen(["zstd", "-dc", "--", str(p)], stdout=sp.PIPE, text=True) as job:
            try:
                yield job.stdout
            finally:
                if header_only and job.poll() is None:
                    job.terminate()
                job.stdout.close()
            if job.wait() and not header_only:
                raise RuntimeError(f"zstd failed: {p}")
    else:
        with (gzip.open(p, "rt") if p.suffix == ".gz" else p.open()) as f:
            yield f


def choose_mode(p):
    """Automatic genotype reads are confined to PFILEs without an INFO column."""
    with reader(p,header_only=True) as f:
        h, defs=header(f)
    if "INFO" in h:
        return "info"
    prefix=str(p)[:str(p).rindex(".pvar")]
    if not all(Path(prefix+ext).is_file() for ext in (".pgen",".psam")):
        raise ValueError(f"{p}: no INFO column. Need matching .pgen and .psam to compute AF")
    return "pgen"


def header(f):
    definitions = {}
    for line in f:
        if line.startswith("##"):
            if line.startswith("##INFO=<"):
                key = re.search(r"(?:<|,)ID=([^,>]+)", line)
                num = re.search(r"(?:<|,)Number=([^,>]+)", line)
                if key and key[1] in {"AC", "AN", "AF"}:
                    if key[1] in definitions or not num:
                        raise ValueError(f"Invalid INFO definition: {line.strip()}")
                    definitions[key[1]] = num[1]
            continue
        fields = line.split()
        if not fields or fields[0] != "#CHROM" or len(fields) != len(set(fields)):
            raise ValueError("Expected unique named PVAR columns starting with #CHROM")
        return fields, definitions
    raise ValueError("Missing #CHROM header")


def vector(s, n, *, scalar=False):
    return af.alt_vector(s,n,missing=NA,scalar=scalar)


def extract(info, n, defs, mode):
    """Retain AF tokens exactly. Derive only absent entries from matching AC/AN."""
    tags = {}
    for token in info.split(";"):
        key, sep, value = token.partition("=")
        if key in ("AF", "AC", "AN"):
            if not sep or key in tags:
                raise ValueError(f"Bad or duplicate INFO/{key}")
            tags[key] = value
    vals = vector(tags.get("AF", "."), n)
    source = ["INFO_AF" if v is not None else "." for v in vals]
    if mode == "ygb":
        if defs.get("AF") != "A":
            raise ValueError("YGB INFO/AF must have Number=A")
    elif None in vals and "AC" in tags and "AN" in tags:
        ac = vector(tags["AC"], n)
        an = vector(tags["AN"], n, scalar=defs.get("AN") != "A")
        if defs.get("AN") == "1" and "," in tags["AN"]:
            raise ValueError("Multiple AN values with Number=1")
        for i, (x, y) in enumerate(zip(ac, an)):
            f = af.count_af(int(x) if x is not None else None, int(y) if y is not None else None)
            if vals[i] is None and f is not None:
                vals[i], source[i] = str(f), "AC_AN"
    return vals, source


def physical(raw):
    c = raw.upper().removeprefix("CHR")
    return {"23":"X", "24":"Y", "25":"X", "26":"MT", "XY":"X",
            "PAR1":"X", "PAR2":"X", "M":"MT"}.get(c, c)


def count_rows(p):
    with p.open() as f:
        cols, _ = header(f)
        c, i, r, a, ct, obs = [cols.index(k) for k in ("#CHROM","ID","REF","ALT","ALT_CTS","OBS_CT")]
        pos = cols.index("POS") if "POS" in cols else None
        for line in f:
            v = line.split()
            if len(v) != len(cols):
                raise ValueError("Bad .acount row")
            yield (physical(v[c]), int(v[pos]) if pos is not None else None, v[i], v[r], v[a]), v[ct], v[obs]


class OutOfOrder(RuntimeError):
    pass


def write_records(src, counts, sink, build, key, mode, split_x, qc, *, sorting=False):
    label = key[3:] if key.startswith("chr") and key[3:] in CHROMS else None
    calls = count_rows(counts) if counts else None
    last, prev, closed = None, 0, set()
    with reader(src) as f:
        h, defs = header(f)
        c, p, i, r, a = [h.index(k) for k in ("#CHROM","POS","ID","REF","ALT")]
        info = h.index("INFO") if "INFO" in h else None
        if not calls:
            if info is None:
                raise ValueError("No PVAR INFO column. Use matching PGEN/PSAM with --source pgen.")
            for k, num in defs.items():
                if mode == "ygb" and k != "AF":
                    continue
                if num not in ("A","1"):
                    raise ValueError(f"Unsupported INFO/{k} Number={num}")
        for rowno, line in enumerate(f, 1):
            try:
                v = line.split()
                if len(v) != len(h):
                    raise ValueError("PVAR width differs from header")
                ch, pos, ref, alt = physical(v[c]), int(v[p]), v[r], v[a]
                if pos <= 0 or not re.fullmatch(r"[A-Za-z0-9_.-]+", ch):
                    raise ValueError("Invalid chromosome or POS")
                if label and ch != physical(label):
                    raise ValueError("Wrong chromosome in per-chromosome PVAR")
                if ch == "X" and (label == "XY" or (label == "X" and split_x)):
                    if (chrom.segment(build, pos) == "X") != (label == "X"):
                        raise ValueError("Inconsistent X/XY partition")
                if last != ch:
                    if ch in closed and not sorting:
                        raise OutOfOrder("Noncontiguous chromosome")
                    closed.add(ch)
                    prev, last = 0, ch
                if pos < prev and not sorting:
                    raise OutOfOrder("Unsorted PVAR")
                if pos == prev:
                    qc["repeated_position_rows"] += 1
                prev = pos
                alts = alt.split(",")
                n = len(alts)
                if calls:
                    record = next(calls, None)
                    if record is None:
                        raise ValueError("Short PLINK count file")
                    keys, ct, obs = record
                    if keys != (ch, pos if keys[1] is not None else None, v[i], ref, alt):
                        raise ValueError("Mismatched PLINK count row, ID, REF or ordered ALT")
                    den = int(obs) if obs not in NA else None
                    freqs = [af.count_af(float(x) if x is not None else None, den) for x in vector(ct,n)]
                    vals = [str(x) if x is not None else None for x in freqs]
                    source = ["PGEN" if x is not None else "." for x in vals]
                else:
                    if n>1 and (defs.get("AF")=="1" or defs.get("AC")=="1"):
                        raise ValueError("Scalar AF/AC metadata at a multiallelic site")
                    vals, source = extract(v[info], n, defs, mode)
                qc["input"] += 1
                if alt == "." or ref == ".":
                    qc["no_allele"] += 1
                    continue
                if len(set([ref.upper(), *alt.upper().split(",")])) != n + 1:
                    raise ValueError("Duplicate REF/ALT allele")
                fs = [af.checked_af(x) for x in vals if x is not None]
                if n > 1:
                    qc["multiallelic"] += 1
                    if sum(fs) > 1.000001:
                        # Per-ALT denominators may differ. Never synthesize a joint REF.
                        qc["sum_over_one"] += 1
                        if calls or mode == "ygb" or (all(s=="AC_AN" for s in source) and defs.get("AN")=="1"):
                            raise ValueError("Sum of joint ALT frequencies > 1")
                qc["usable_ALT"] += len(fs)
                qc["missing_ALT"] += n - len(fs)
                for s in source:
                    if s != ".":
                        qc[s] += 1
                values = ",".join(x or "." for x in vals)
                sink.write(f"{ch}\t{pos}\t{v[i]}\t{ref}\t{alt}\t.\t.\tAF={values};AF_SRC={','.join(source)}\n")
                qc["records"] += 1
            except (ValueError, IndexError) as exc:
                raise ValueError(f"{src} data row {rowno}: {exc}") from exc
    if calls and next(calls, None) is not None:
        raise ValueError("Extra PLINK count rows")
    if not qc["usable_ALT"]:
        raise ValueError(f"No usable ALT frequencies in {src}. For genotypes use --source pgen.")


def plink(prefix, pvar, keep, dest, binary):
    if pvar.suffix == ".gz":
        with gzip.open(pvar,"rb") as inp, (dest/"unpacked.pvar").open("wb") as out:
            shutil.copyfileobj(inp, out)
        args = ["--pgen", prefix+".pgen", "--psam", prefix+".psam", "--pvar", str(dest/"unpacked.pvar")]
    else:
        args = ["--pfile", prefix] + (["vzs"] if pvar.suffix == ".zst" else [])
    if keep:
        args += ["--keep", keep]
    sp.run([binary, *args, "--nonfounders", "--freq", "counts", "cols=chrom,pos,ref,alt,altfreq,nobs",
            "--threads", "1", "--memory", "2048", "--out", str(dest/"counts")], check=True)
    return dest/"counts.acount"


def build_one(src, key, directory, build, mode, keep, split_x):
    src, directory = Path(src), Path(directory)
    prefix = str(src.parent/key)
    inputs = [src]
    if mode == "pgen":
        binary = shutil.which(os.environ.get("PLINK2") or "plink2") or shutil.which("plink2")
        if not binary:
            raise ValueError("Cannot find plink2")
        inputs += [prefix+".pgen", prefix+".psam", binary]
        if keep:
            inputs.append(keep)
    data = directory/(key+".af.vcf.gz")
    idx = Path(str(data)+".tbi")
    receipt = directory/(key+".af.json")
    with (directory/(key+".af.lock")).open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        version = dict(inputs=[stamp(x) for x in inputs], code=implementation(), build=build,
                       source=mode, split_x=split_x, schema=2)
        if receipt.exists() and data.exists() and idx.exists():
            old = json.loads(receipt.read_text())
            if old.get("version")==version and old.get("files")==[stamp(data),stamp(idx)]:
                print(f"[AF] REUSED {data}", flush=True)
                return
        with tempfile.TemporaryDirectory(prefix=".af-", dir=directory) as tmp:
            tmp = Path(tmp)
            vcf = tmp/data.name
            qc = Counter()
            counts = plink(prefix, src, keep, tmp, binary) if mode == "pgen" else None
            with vcf.open("wb") as out, sp.Popen(["bgzip","-c"], stdin=sp.PIPE, stdout=out, text=True) as job:
                with job.stdin as sink:
                    sink.write(HEADER.format(build=build))
                    try:
                        write_records(src, counts, sink, build, key, mode, split_x, qc)
                    except OutOfOrder:
                        qc.clear()
                        qc["sorted_copy"]=1
                if job.wait():
                    raise RuntimeError(f"bgzip failed: {src}")
            if qc["sorted_copy"]:
                # Match PGEN in original row order. Only the exported VCF is sorted.
                with (tmp/"records").open("w") as records:
                    write_records(src,counts,records,build,key,mode,split_x,qc,sorting=True)
                qc.pop("repeated_position_rows",None)  # only adjacent duplicates counted in source
                with vcf.open("wb") as out, sp.Popen(["bgzip","-c"],stdin=sp.PIPE,stdout=out) as job:
                    with job.stdin as sink:
                        sink.write(HEADER.format(build=build).encode())
                        sink.flush()
                        sp.run(["sort","--parallel=1","-S","256M","-T",str(tmp),"-s",
                                "-k1,1V","-k2,2n",str(tmp/"records")],stdout=sink,
                               env=dict(os.environ,LC_ALL="C"),check=True)
                    if job.wait():
                        raise RuntimeError(f"bgzip failed: {src}")
            sp.run(["bgzip","-t",str(vcf)], check=True)
            sp.run(["tabix","-p","vcf",str(vcf)], check=True)
            contigs = sp.check_output(["tabix","-l",str(vcf)], text=True).splitlines()
            if not contigs or [stamp(x) for x in inputs] != version["inputs"] or implementation()!=version["code"]:
                raise RuntimeError(f"Empty index or inputs changed during export: {src}")
            receipt.unlink(missing_ok=True)
            vcf.replace(data)
            Path(str(vcf)+".tbi").replace(idx)
            # A stale CSI would shadow the new TBI in some readers.
            Path(str(data)+".csi").unlink(missing_ok=True)
            meta = dict(version=version, files=[stamp(data),stamp(idx)], contigs=contigs, counts=dict(qc))
            (tmp/"ready").write_text(json.dumps(meta,indent=2)+"\n")
            (tmp/"ready").replace(receipt)
            print(f"[AF] BUILT {data} {dict(qc)}", flush=True)


def ensure(files, directory, *, jobs=1, build="38", mode="info", keep=None, split_x=False):
    if keep and mode!="pgen":
        raise ValueError("A sample selection requires PGEN recount")
    if not files or jobs < 1:
        raise ValueError("No matching PVAR inputs or invalid --jobs")
    directory.mkdir(parents=True, exist_ok=True)
    def one(item):
        key, src = item
        if keep and directory.resolve() == src.parent.resolve():
            raise ValueError("Use a separate AF directory for a sample subset")
        actual = choose_mode(src) if mode=="auto" else mode
        args = [str(src),key,str(directory),build,actual,keep,split_x]
        if jobs == 1:
            build_one(*args)
        else:
            # New interpreters avoid forking multithreaded GWAS workers.
            sp.run([sys.executable,"-B",str(HERE),"_one",json.dumps(args)],check=True)
        receipt = directory/(key+".af.json")
        meta = json.loads(receipt.read_text())
        v = meta["version"]
        if (v["inputs"][0]!=stamp(src) or v["source"]!=actual or v["build"]!=build or
            v["split_x"]!=split_x or v["code"]!=implementation() or
            (keep and v["inputs"][-1]!=stamp(keep)) or any(stamp(x[0])!=x for x in meta["files"])):
            raise RuntimeError(f"AF inputs or output changed concurrently: {key}")
        return key, [stamp(receipt), *meta["files"]]
    with ThreadPoolExecutor(max_workers=min(len(files),jobs)) as pool:
        return dict(pool.map(one, files.items()))


def main():
    cli = argparse.ArgumentParser(description=__doc__, allow_abbrev=False,
        epilog="Scheduler flags: --submit local|hpc --queue 38 --cores N --memory-gb GB --wait TRUE --plan-only")
    cli.add_argument("--dir-in",type=Path,help="PVAR folder [DIR_DATA/gen/ygb/38/imp]")
    cli.add_argument("--dir-out",type=Path,help="Output beside the input PGEN/PVAR by default [DIR_IN]")
    chosen = cli.add_mutually_exclusive_group()
    chosen.add_argument("--chr",help="Require named chr*.pvar files, e.g. autosome,X,XY")
    chosen.add_argument("--data",help="One PVAR prefix, e.g. ancient")
    cli.add_argument("--grch",choices=("37","38"),default="38")
    cli.add_argument("--source",choices=("auto","info","ygb","pgen"),default="auto",
                     help="auto: strict YGB INFO/AF at default source, otherwise INFO/AF with AC/AN fallback or PGEN if no INFO column. pgen: recompute from genotypes")
    cli.add_argument("--keep",type=Path,help="PLINK sample list. Forces PGEN recount in a separate directory")
    cli.add_argument("--jobs",type=int,default=1)
    a = cli.parse_args()
    root = Path(os.environ["DIR_DATA"]).resolve()
    default = (Path(os.getenv("DIR_GEN") or root/"gen")/"ygb/38/imp").resolve()
    source = (a.dir_in or default).resolve()
    ygb = source == default
    if ygb and a.grch != "38":
        cli.error("Default YGB imputation directory is GRCh38")
    if a.keep and (a.source not in ("auto","pgen") or not a.dir_out):
        cli.error("--keep requires a separate --dir-out and --source auto or pgen")
    mode = "pgen" if a.keep else a.source
    if mode=="auto" and (ygb or (source.parent==default.parent and source.name.startswith("imp."))):
        mode="ygb"
    if mode=="ygb" and a.grch!="38":
        cli.error("YGB imputation source requires GRCh38")
    out = (a.dir_out or source).resolve()
    if a.keep and out == source:
        cli.error("--keep requires an output directory separate from the full panel")
    if out == default and (mode != "ygb" or not ygb):
        cli.error("Use a separate --dir-out for nonstandard frequencies in the default YGB panel")
    labels = chrom.select(a.chr,("X","XY","Y","MT")) if a.chr else None
    if ygb and not labels and not a.data:
        labels = CHROMS[:-2]
    files = discover(source, labels, a.data)
    if a.chr and (missing := [c for c in labels if "chr"+c not in files]):
        cli.error("Missing PVAR chromosomes: "+",".join(missing))
    if not files:
        cli.error(f"No matching PVAR files in {source}")
    allocated = int(os.getenv("LSB_DJOB_NUMPROC") or os.getenv("WORKFLOW_CORES") or os.cpu_count() or 1)
    if a.jobs < 1 or a.jobs > allocated:
        cli.error(f"--jobs must be between 1 and {allocated}")
    split = mode=="ygb" or bool(discover(source, ["XY"]))
    print(f"[AF] {len(files)} PVARs, GRCh{a.grch}, source={mode}, output={out}",flush=True)
    ensure(files, out, jobs=a.jobs, build=a.grch, mode=mode,
           keep=str(a.keep.resolve()) if a.keep else None, split_x=split)


if __name__ == "__main__":
    os.umask(0o077)
    if sys.argv[1:2] == ["_one"]:
        build_one(*json.loads(sys.argv[2]))
    else:
        main()
