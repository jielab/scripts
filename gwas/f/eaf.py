"""Lazy GRCh38 add-eaf and GWAS output formatting. Reference generation belongs to gen."""
from __future__ import annotations
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
import csv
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
import threading
import time
from collections import Counter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/"0f"))
sys.path.append(str(HERE.parents[1]/"gen/f"))
import make_af
from chromosome_selection import AUTOSOMES
from frequency import pipe, stamp, lock, par_bounds
from format import install_id_files, log_metadata, recorded_build, update_report

CPP = HERE/"eaf.cpp"
HEADER = HERE.parents[1]/"0f/allele_frequency.hpp"
CHROMS = (*AUTOSOMES, "X", "XY")
ROOT = Path(os.environ["GWAS_DATA_ROOT"])
ANALYSIS = Path(os.environ["GWAS_ANALYSIS_ROOT"])/"format"
SOURCE = Path(os.getenv("GWAS_YGB_PVAR") or ROOT/"gen/ygb/38/imp").resolve()
CACHE = Path(os.getenv("GWAS_YGB_CACHE") or SOURCE).resolve()
LIFT = SOURCE == (ROOT/"gen/ygb/38/imp.LIFT").resolve()
REPLACE = os.getenv("GWAS_REPLACE_YGB")=="TRUE"
STRAND = os.getenv("GWAS_YGB_STRAND","skip")
MODE = os.getenv("GWAS_YGB_EAF","AUTO")
BOUNDS = par_bounds("38")
SUFFIXES = (".ygb.json", ".ygb.rows.tsv.gz")
FIELDS = ("GWAS Status total missing_before filled remaining invalid_existing ALT REF "
          "palindromic pair_mismatch multiple_records multiallelic no_position no_chromosome no_AF "
          "invalid_pair unresolved_ref proxy_boundary rounded_to_one hits37 hits38 changed_rows replaced Backup Error").split()


def engine():
    base=ANALYSIS/"cache"
    base.mkdir(parents=True,exist_ok=True)
    binary=base/"pvar_eaf"
    tag=base/"pvar_eaf.json"
    with lock(base/"pvar_eaf.lock"):
        compiler=os.getenv("CXX") or "g++"
        lib=Path(sys.prefix)/"lib/libz.so.1"
        zlib=str(lib) if lib.is_file() else "-lz"
        sig=json.dumps([stamp(CPP),stamp(HEADER),compiler,zlib])
        if not binary.is_file() or not tag.is_file() or tag.read_text()!=sig:
            with tempfile.TemporaryDirectory(dir=base) as tmp:
                new=Path(tmp)/binary.name
                sp.run([compiler,"-std=c++17","-O3",str(CPP),zlib,"-o",str(new)],check=True)
                new.replace(binary)
                tag.write_text(sig)
    return str(binary)


def signature(build="38", *, reference=False):
    files={}
    if reference and str(build)=="38" and MODE!="FALSE":
        files={k[3:]:stamp(p) for k,p in make_af.discover(SOURCE,CHROMS).items()}
    extra={}
    if files and LIFT:
        if CACHE!=SOURCE:raise ValueError("Use imp.LIFT for both input and AF cache")
        extra={k:[stamp(SOURCE/("chr"+k+"."+ext)) for ext in ("pvar","pgen","psam")] for k in files}
    return dict(mode=MODE,build=str(build),source=str(SOURCE),cache=str(CACHE),strand=STRAND,lift=extra,
                pvars=files,par=BOUNDS,engine=[stamp(CPP),stamp(HEADER)],helper=stamp(__file__),
                exporter=make_af.implementation())


def reference_current(prefix):
    """Only an earlier attempt to fill EAF creates a PVAR dependency."""
    try:
        prior=json.loads(Path(str(prefix)+SUFFIXES[0]).read_text())["panel"]
        return not prior.get("pvars") or prior["pvars"]==signature(prior["build"],reference=True)["pvars"]
    except (KeyError,OSError,ValueError,TypeError):
        return False


def bgzip_cmd(threads=1):
    return ["bgzip","-@",str(threads),"-c"]


def index(path, opts, expected=None):
    sp.run(["bgzip","-t",str(path)],check=True)
    sp.run(["tabix",*opts,str(path)],check=True)
    names=sp.check_output(["tabix","-l",str(path)],text=True).splitlines()
    if not names or (expected and names!=[expected]):
        raise ValueError(f"Incorrect or empty index for {path}: {names}")


class LazyPanel:
    def __init__(self,build,jobs):
        self.blank=(signature(build),engine(),{})
        self.enabled=str(build)=="38" and MODE!="FALSE"
        self.jobs=max(1,min(jobs,8))
        self.ready=None
        self.mutex=threading.Lock()
        self.failure=None

    def resolve(self):
        if not self.enabled:
            return self.blank
        with self.mutex:
            if self.failure:
                raise RuntimeError(self.failure)
            if self.ready is None:
                try:
                    sig=signature(reference=True)
                    files={"chr"+k:Path(v[0]) for k,v in sig["pvars"].items()}
                    if not files:
                        raise ValueError(f"Missing EAF but no GRCh38 YGB chr*.pvar in {SOURCE}. "
                                         "Provide --dir-ygb or use --ygb-eaf FALSE during format.")
                    receipts=make_af.ensure(files,CACHE,jobs=min(3,self.jobs) if LIFT else self.jobs,
                                            mode="pgen" if LIFT else "ygb",split_x=True)
                    self.ready=(sig,self.blank[1],{k[3:]:v for k,v in receipts.items()})
                    verify_panel(self.ready)
                except Exception as exc:
                    self.failure=str(exc)
                    raise
            return self.ready


def prepare(build="38",jobs=1):
    return LazyPanel(build,jobs)


def verify_panel(panel):
    sig,_,receipts=panel
    if (signature(sig["build"],reference=bool(receipts))!=sig or
            any(stamp(s[0])!=s for files in receipts.values() for s in files)):
        raise RuntimeError("YGB source or cache changed during processing. Rerun with a stable reference.")


def read_stats(path):
    return {k:int(v) for k,v in (line.split("\t") for line in path.read_text().splitlines())}


def run_pass(src,work,panel,round_values,write=True,prior=None):
    sig,exe,receipts=panel
    path=work/src.name
    root=str(CACHE) if receipts else "-"
    mask=work/"rows.gz"
    cmd=[exe,"transform",str(src),str(work/"stats"),str(mask) if write else "-",root,
         ",".join(receipts),str(int(round_values)),STRAND,str(int(write)),*BOUNDS]
    if prior:cmd.append(prior["mask"][0])
    if write:
        with path.open("wb") as out:
            pipe([cmd,bgzip_cmd(int(os.getenv("GWAS_CLEAN_COMP_THREADS","1")))],out)
    else:
        sp.run(cmd,check=True)
    qc=Counter(read_stats(work/"stats"))
    if prior and (qc["replaced"]!=prior["proxy_total"] or stamp(prior["mask"][0])!=prior["mask"]
                  or stamp(src)!=prior["output"] or qc["total"]!=prior["counts"]["total"]):
        raise ValueError(f"Proxy provenance mismatch: {src}")
    if sig["build"]=="38" and (qc["hits37"]>=2 or (qc["hits37"] and qc["hits38"])):
        raise ValueError(f"GRCh37 or mixed sentinel positions in {src}. Check the build before repair.")
    if qc["missing_before"]!=qc["filled"]+qc["remaining"] or qc["filled"]!=qc["ALT"]+qc["REF"]:
        raise RuntimeError("Inconsistent EAF counts")
    if write and sig["build"]=="38" and MODE!="FALSE" and qc["missing_before"] and not receipts:
        raise FileNotFoundError(f"Missing EAF but no YGB GRCh38 reference at {SOURCE}. Use --ygb-eaf FALSE to opt out.")
    if qc["no_chromosome"] and (write or os.getenv("GWAS_EAF_AUDIT")=="TRUE"):
        print(f"[YGB] {src.name}: {qc['no_chromosome']} rows lack a reference chromosome",file=sys.stderr)
    if write and qc["changed_rows"]:
        i,j=str(qc["chr_column"]),str(qc["pos_column"])
        index(path,["-S","1","-s",i,"-b",j,"-e",j])
        # Re-read the compressed result independently. Never publish a short stream.
        n=int(sp.check_output(["bash","-o","pipefail","-c",'gzip -dc -- "$1" | wc -l',"rows",str(path)]))
        if n!=qc["total"]+1:
            raise ValueError(f"Output row-count mismatch: {path}")
    verify_panel(panel)
    return qc


def projected(dst,src):
    return [str(dst.resolve()),*stamp(src)[1:]]


def refresh_log(src,new,work,qc):
    meta=log_metadata(src)
    if not meta:
        return None
    meta["file"]=[src.name,*stamp(new)[1:]]
    log=src.with_suffix(".log")
    out=work/"id.log"
    with log.open("rb") as inp,out.open("wb") as dst:
        next(inp)
        dst.write(b"# GWAS_ID_QC_v1\t"+json.dumps(meta,separators=(",",":")).encode()+b"\n")
        for line in inp:
            if line.startswith(b"final.EAF_missing_or_invalid\t"):
                line=f"final.EAF_missing_or_invalid\t{qc['remaining']+qc['invalid_existing']}\n".encode()
            elif line.startswith(b"EAF_missing_or_invalid\t"):
                continue  # Old missing-row examples no longer describe the published file.
            elif line.startswith(b"YGB_EAF\t"):
                continue
            dst.write(line)
        dst.write(f"YGB_EAF\tfilled={qc['filled']}\tremaining={qc['remaining']}\n".encode())
    shutil.copymode(log,out)
    return out


def replacement(prefix,src):
    if not REPLACE:return None
    meta=Path(str(prefix)+SUFFIXES[0])
    mask=Path(str(prefix)+SUFFIXES[1])
    if not meta.exists():
        if mask.exists() or any(prefix.parent.glob("before-eaf-*")):
            raise ValueError(f"Missing previous EAF metadata: {meta}")
        return None
    data=json.loads(meta.read_text())
    if data["output"]!=stamp(src) or data["mask"]!=stamp(mask) or mask.is_symlink():
        raise ValueError(f"Stale EAF provenance: {src}")
    return data if data["proxy_total"] else None


def previous_proxy(prefix,src):
    meta=Path(str(prefix)+SUFFIXES[0])
    if not meta.exists():return None
    data=json.loads(meta.read_text())
    if data["output"]!=stamp(src):return None
    if not data.get("proxy_total"):return None
    mask=Path(str(prefix)+SUFFIXES[1])
    if data["mask"]!=stamp(mask):
        raise ValueError(f"Proxy mask changed or missing: {mask}")
    return data


def merge_masks(old,new,tmp):
    def rows(path):
        with gzip.open(path,"rt") as f:
            next(f)
            for line in f:
                a,b,k=line.split()
                yield int(a),int(b),k
    from heapq import merge
    with gzip.open(tmp,"wt",compresslevel=1) as dst:
        dst.write("FIRST_ROW\tLAST_ROW\tYGB_EA\n")
        last=0
        for a,b,k in merge(rows(old),rows(new)):
            if a<=last:raise ValueError("Overlapping proxy provenance")
            dst.write(f"{a}\t{b}\t{k}\n")
            last=b
    tmp.replace(new)


def update_receipt(prefix,src,pairs,qc,state,work):
    receipt=Path(str(prefix)+".format.json")
    if not receipt.exists():return
    old=json.loads(receipt.read_text())
    if not old.get("outputs") or old["outputs"][0]!=stamp(src) or old.get("id")!=src.stem or old.get("status")!="OK":
        pairs.append((None,receipt))
        return
    changed={dest:tmp for tmp,dest in pairs if tmp is not None}
    outputs=[]
    for file in (src,Path(str(src)+".tbi"),Path(str(src)+".grch"),src.with_suffix(".log")):
        t=changed.get(file,file)
        outputs.append(projected(file,t) if t.is_file() else None)
    outputs.extend([projected(Path(str(prefix)+SUFFIXES[0]),work/"meta"),state["mask"]])
    old.update(outputs=outputs,ygb=state)
    old.setdefault("check",{})["EAF_missing_or_invalid"]=str(qc["remaining"]+qc["invalid_existing"])
    # Keep the true original signature: an in-place repair is not a full rerun.
    old["post_format_repair"]=True
    (work/"receipt").write_text(json.dumps(old,indent=2)+"\n")
    pairs.append((work/"receipt",receipt))


def process(src,prefix,panel,*,repair=False,audit=False,round_values=True,report=None):
    lazy=panel
    panel=lazy.blank
    before=stamp(src)
    if src.is_symlink() or src.parent.is_symlink() or src.parent.parent.is_symlink() or prefix.parent.is_symlink():
        raise ValueError(f"Refusing a symlinked output: {src}")
    if repair or audit:
        build=recorded_build(src,src.parent.parent)
        if build not in ("NA","38") or (build=="NA" and os.getenv("GWAS_EAF_EXPECTED")!="38"):
            raise ValueError(f"Need GRCh38 output metadata or explicit --grch 38. Found {build}: {src}")
    prior=replacement(prefix,src) if repair or audit else None
    with tempfile.TemporaryDirectory(prefix=".ygb-",dir=src.parent) as tmp:
        work=Path(tmp)
        # JSON formatting already counted missing/invalid EAF after ID normalization.
        # A clean standalone file needs just one scan, no reference and no rewrite.
        clean=(report is not None and str(report["check"].get("EAF_missing_or_invalid"))=="0")
        if not clean and (lazy.enabled or repair or audit):
            check=run_pass(src,work,panel,False,False,prior)
            if stamp(src)!=before:raise RuntimeError("GWAS changed during preflight")
            if check["missing_before"]:
                panel=lazy.resolve()
            if audit or (repair and not round_values and not check["missing_before"]):
                qc=run_pass(src,work,panel,False,False,prior) if panel[2] else check
                if stamp(src)!=before:raise RuntimeError("GWAS changed during audit")
                return dict(qc,Status="AUDIT" if audit else "UNCHANGED")
        sig=panel[0]
        qc=run_pass(src,work,panel,round_values,prior=prior)
        if stamp(src)!=before:raise RuntimeError("GWAS changed during write")
        changed=bool(qc["changed_rows"])
        if repair and not changed and not prior:return dict(qc,Status="UNCHANGED")
        old=previous_proxy(prefix,src) if report is None and not prior else None
        new=work/src.name if changed else src
        pairs=[]
        if changed:
            shutil.copymode(src,new)
            idx=Path(str(new)+".tbi")
            shutil.copymode(src,idx)
            pairs=[(new,src),(idx,Path(str(src)+".tbi"))]
            for ext in (".csi",".gzi"):
                obsolete=Path(str(src)+ext)
                if obsolete.exists():pairs.append((None,obsolete))
            log=refresh_log(src,new,work,qc)
            if log:pairs.append((log,src.with_suffix(".log")))
        mask=Path(str(prefix)+SUFFIXES[1])
        if old and not qc["filled"]:
            sig=old["panel"]
        if old and old["panel"]["pvars"]!=sig["pvars"]:
            raise ValueError("Would mix existing YGB proxies with a different panel. Reformat from raw.")
        if old and old["panel"].get("lift") and old["panel"]["lift"]!=sig.get("lift"):
            raise ValueError("Panel changed. Use --replace-ygb TRUE.")
        if old:
            merge_masks(mask,work/"rows.gz",work/"merged.gz")
        state=dict(panel=sig,output=projected(src,new),mask=projected(mask,work/"rows.gz"),
                   proxy_total=qc["filled"]+(old["proxy_total"] if old else 0),
                   counts=dict(qc),rounded=round_values)
        (work/"meta").write_text(json.dumps(state,indent=2)+"\n")
        pairs.extend([(work/"rows.gz",mask),(work/"meta",Path(str(prefix)+SUFFIXES[0]))])
        if report is not None:
            report["check"]["EAF_missing_or_invalid"]=str(qc["remaining"]+qc["invalid_existing"])
            report["ygb"]=dict(counts=dict(qc),proxy_total=state["proxy_total"],rounded=True)
        if repair:
            update_receipt(prefix,src,pairs,qc,state,work)
            for ext in (".format.dependencies.json",".rsid.done",".liftover.state.json"):
                prev=Path(str(prefix)+ext)
                if prev.exists():pairs.append((None,prev))
        elif changed:
            lift=Path(str(prefix)+".liftover.state.json")
            if lift.is_file():
                history=json.loads(lift.read_text())
                if history.get("output")==before:
                    history["output"]=state["output"]
                    (work/"lift").write_text(json.dumps(history,indent=2)+"\n")
                    pairs.append((work/"lift",lift))
        backup=Path(tempfile.mkdtemp(prefix="before-eaf-",dir=prefix.parent)) if repair else work
        if stamp(src)!=before:raise ValueError("GWAS changed before publication")
        install_id_files(pairs,backup)
        return dict(qc,Status="UPDATED" if changed else "UNCHANGED",Backup=str(backup) if repair else "")


@contextmanager
def trait_lock(prefix):
    if prefix.parent.is_symlink() or prefix.parent.parent.is_symlink():raise ValueError("Symlinked trait/QC")
    prefix.parent.mkdir(parents=True,exist_ok=True)
    fd=os.open(prefix.parent,os.O_RDONLY)
    try:
        fcntl.flock(fd,fcntl.LOCK_EX|fcntl.LOCK_NB)
        yield
    finally:os.close(fd)


@contextmanager
def summary_lock(path):
    deadline=time.monotonic()+120
    while True:
        try:
            path.mkdir()
            break
        except FileExistsError:
            if time.monotonic()>deadline:raise TimeoutError(path)
            time.sleep(.2)
    try:
        yield
    finally:
        path.rmdir()


def batch(project,label,category,selection,jobs,audit,round_values):
    if not all(re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*",x) for x in (label,category)):
        raise ValueError("Invalid label/category")
    root=Path(project).resolve()/category
    if not root.is_dir() or root.is_symlink():raise ValueError(f"Missing/unsafe GWAS root: {root}")
    tags=(sorted(p.name for p in root.iterdir() if p.is_dir() and not p.name.startswith("."))
          if selection in ("","all") else selection.split(","))
    if not tags or len(set(tags))!=len(tags) or any(not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*",t) for t in tags):
        raise ValueError(f"Empty or invalid GWAS selection in {root}")
    panel=prepare(jobs=jobs)
    if os.getenv("GWAS_EAF_SCREEN"):
        def scan(tag):
            src=root/tag/"gwas"/(tag+".gz")
            before=stamp(src)
            with tempfile.TemporaryDirectory() as tmp:
                prior=replacement(root/tag/"qc"/tag,src)
                qc=run_pass(src,Path(tmp),panel.blank,False,False,prior)
            if before!=stamp(src):raise RuntimeError(f"Changed during screening: {src}")
            return tag,[qc["missing_before"],qc["total"]]
        slots=int(os.getenv("LSB_DJOB_NUMPROC","1"))
        panel.jobs=max(1,min(8,slots//2))
        with ThreadPoolExecutor(max_workers=panel.jobs) as pool:
            counts=dict(pool.map(scan,tags))
        if any(n for n,total in counts.values()):
            print("[EAF] Preparing shared AF reference before dispatch",flush=True)
            panel.resolve()
        Path(os.environ["GWAS_EAF_SCREEN"]).write_text(json.dumps(counts))
        return
    os.environ["GWAS_EAF_AUDIT"]="TRUE" if audit else "FALSE"
    print(f"[YGB] {len(tags)} GWAS. Checking missing EAF before loading the reference. Pooled YGB frequencies are proxies.",flush=True)
    def one(tag):
        prefix=root/tag/"qc"/tag
        src=root/tag/"gwas"/(tag+".gz")
        try:
            if not src.is_file():raise FileNotFoundError(str(src))
            with trait_lock(prefix):
                row=process(src,prefix,panel,repair=not audit,audit=audit,round_values=round_values)
            print(f"[{tag}] {row['Status']} missing={row.get('missing_before',0)} "
                  f"matched={row.get('filled',0)} remaining={row.get('remaining',0)}",flush=True)
            return dict(row,GWAS=tag)
        except Exception as e:
            print(f"[{tag}] FAILED: {e}",file=sys.stderr,flush=True)
            return dict(GWAS=tag,Status="FAILED",Error=" ".join(str(e).split()))
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        rows=list(pool.map(one,tags))
    out=ANALYSIS/f"{label}.{category}.eaf{'-audit' if audit else ''}.tsv"
    with summary_lock(out.with_suffix(".lockdir")):
        merged={}
        if selection not in ("","all") and out.is_file():
            with out.open() as inp:
                merged.update((r["GWAS"],r) for r in csv.DictReader(inp,delimiter="\t"))
        merged.update((r["GWAS"],r) for r in rows)
        with tempfile.NamedTemporaryFile(dir=out.parent,mode="w",delete=False) as tmp:
            w=csv.DictWriter(tmp,fieldnames=FIELDS,delimiter="\t",lineterminator="\n",extrasaction="ignore")
            w.writeheader()
            for k in sorted(merged):
                row=merged[k]
                w.writerow({x:row.get(x,"" if x in ("Backup","Error") or row["Status"]=="FAILED" else 0) for x in FIELDS})
        os.replace(tmp.name,out)
    print(f"[YGB] {out}",flush=True)
    if not audit:
        check=ANALYSIS/f"{label}.check.tsv"
        if check.exists():
            counts={r["GWAS"]:(int(r["total"]),r.get("remaining",0)+r.get("invalid_existing",0))
                    for r in rows if r["Status"]!="FAILED"}
            update_report(check,[],category,False,eaf_counts=counts)
    errors=[r["GWAS"] for r in rows if r["Status"]=="FAILED"]
    if errors:sys.exit("Failed GWAS: "+",".join(errors))


if __name__=="__main__":
    action,*args=sys.argv[1:]
    if action=="batch":
        batch(*args[:4],int(args[4]),args[5]=="TRUE",args[6]=="TRUE")
    elif action=="final":
        path,prefix,build=args
        with trait_lock(Path(prefix)):
            panel=prepare(build)
            print("[YGB]",process(Path(path),Path(prefix),panel))
    else:sys.exit("Use format.sh add-eaf")
