"""Read-only YGB PFILE comparisons on GRCh38. No cohort IDs in output."""
from __future__ import annotations
import argparse
from collections import Counter
from contextlib import ExitStack
import gzip
import io
import multiprocessing as mp
from collections import deque
from concurrent.futures import ProcessPoolExecutor
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import re
import shlex
import sys
import tempfile

HERE = Path(__file__).resolve()
SHARED = HERE.parents[2]/"0f"
sys.path.insert(0, str(SHARED))
from chromosome_selection import select, segment
from workflow_layout import new_run_dir
from submission_io import receipt_lock, atomic_json

STAGES = {"phase": "hap", "impute": "imp"}
FREQ = ["zero", "(0,0.001)", "[0.001,0.01)", "[0.01,0.05)", "[0.05,0.5]", "NA"]
SEX = {"MALE":1, "M":1, "1":1, "FEMALE":2, "F":2, "2":2}
PLACEHOLDER = re.compile(r"redacted\d*|-[1-9]\d*|0|\.|NA", re.I)
DNA = re.compile("[ACGT]+")
FILES = ("variants.tsv.gz","samples.tsv.gz","summary.tsv","maf.tsv","qc.json")


def require(ok, message):
    if not ok:
        raise ValueError(message)


class ComparisonHelp(argparse.ArgumentDefaultsHelpFormatter, argparse.RawDescriptionHelpFormatter):
    pass


def options(mode):
    group = STAGES.get(mode)
    base = Path(os.getenv("DIR_GEN", "/work/sph-huangj/data/gen")) / "ygb"
    data = Path(os.environ.get("IMP_DATA", base))
    if mode == "phase":
        data = Path(os.environ.get("PHASE_DATA", data))
    work = Path(os.environ.get("ANALYSIS_ROOT","/work/sph-huangj/analysis")) / "gen" / "compare" / mode
    description = (f"Compare {group} with {group}.LIFT." if group else
                   "Compare two PFILE directories by dosage and genotype.")
    p = argparse.ArgumentParser(prog=f"./compare.sh {mode}", allow_abbrev=False,
        description=description+" GRCh38, one PGEN/PVAR/PSAM trio per chromosome.",
        formatter_class=ComparisonHelp,
        epilog=(f"./compare.sh {mode} --chr autosome,X,XY" if group else
                "./compare.sh pfile --dir-a /data/a --dir-b /data/b --chr 22 --dir-out /analysis/comparison"))
    p.add_argument("--chr",default="autosome,X,XY",help="autosome, 1-22, X (non-PAR), XY (both PARs) or subset")
    p.add_argument("--dir-a", "--dir-in", dest="dir_in", type=Path, required=not group,
                   default=data/"38"/group if group else None, help="candidate PFILEs (new in tables)")
    p.add_argument("--dir-b", "--dir-lift", dest="dir_lift", type=Path, required=not group,
                   default=data/"38"/(group+".LIFT") if group else None, help="reference PFILEs (lift in tables)")
    p.add_argument("--dir-out", "--dir-work", dest="dir_work", type=Path, default=work,
                   help="result root containing main, logs and jobs")
    p.add_argument("--submit",choices=("local","hpc"),default=os.environ.get("submit","hpc"),help="execution")
    p.add_argument("--queue",default="38",help="LSF queue")
    p.add_argument("--memory-gb",type=int,default=24,help="RAM per chromosome job in GiB")
    p.add_argument("--hours",type=int,default=168,help="LSF wall time in hours")
    p.add_argument("--wait",choices=["TRUE","FALSE"],type=str.upper,default="FALSE",help="wait for LSF completion")
    p.add_argument("--workers",type=int,help="processes per chromosome (16 HPC, 1 local or phase)")
    p.add_argument("--block-size",type=int,default=32,help="matched markers per PGEN block")
    p.add_argument("--allow-swap",action="store_true",help="also recode unique REF/ALT swaps at nonpalindromic SNVs")
    p.add_argument("--strict",action="store_true",help="fail on absent chromosome filesets instead of reporting skips")
    p.add_argument("--force",action="store_true",help="recompute matching results")
    g=p.add_mutually_exclusive_group()
    g.add_argument("--summary-only",action="store_true",help="verify and summarize existing chromosome results")
    g.add_argument("--plan-only",action="store_true",help="check filenames, write job scripts, do not submit")
    a=p.parse_args(sys.argv[2:])
    if a.workers is None:
        a.workers=1 if mode=="phase" or a.submit=="local" else 16
    if mode=="phase" and a.workers!=1:
        p.error("Phase transitions require --workers 1")
    if min(a.workers,a.memory_gb,a.hours,a.block_size)<1 or not re.fullmatch(r'[a-zA-Z0-9_.-]+',a.queue):
        p.error("Invalid resource settings")
    return a


def sample_ids(path):
    n=0
    eligible={}
    with path.open() as f:
        head=next((x for x in f if x.strip() and not x.startswith("##")), "")
        labels=head.strip().lstrip("#").split()
        require(labels.count("IID")==1 and labels.count("SEX")<=1,f"Bad PSAM header in {path}")
        col=labels.index("IID")
        sex=labels.index("SEX") if "SEX" in labels else None
        for line in f:
            fields=line.split()
            if not fields: continue
            n+=1
            require(len(fields)==len(labels),f"Incomplete PSAM {path} row {n}")
            key=fields[col]
            if PLACEHOLDER.fullmatch(key) or any(v.lower().startswith("redacted") for v in fields):
                continue
            if key in eligible:
                raise ValueError(f"Non-unique eligible IID in {path}, row {n}")
            eligible[key]=(n-1, SEX.get(fields[sex].upper(),0) if sex is not None else 0)
    return n,eligible


def cohort(x,y,ch,q):
    n,a=sample_ids(x)
    m,b=sample_ids(y)
    q.update(new_rows=n,lift_rows=m,new_placeholders=n-len(a),lift_placeholders=m-len(b),
             new_eligible=len(a),lift_eligible=len(b),sex_conflicts=0,unknown_x_sex=0)
    pairs=[]
    for key,(i,s) in a.items():
        if key not in b: continue
        j,t=b[key]
        if s and t and s!=t:
            q["sex_conflicts"]+=1
            continue
        if ch=="X" and not (s or t):
            q["unknown_x_sex"]+=1
            continue
        pairs.append((i,j,int(ch=="X" and (s or t)==1)))
    require(pairs,f"chr{ch}: no shared eligible IID. Check encryption keys and SEX.")
    z=np.asarray(pairs,dtype=np.uint32)
    q.update(shared_samples=len(pairs),male_nonpar=int(z[:,2].sum()),
             iid_intersection=len(pairs)+q["sex_conflicts"]+q["unknown_x_sex"])
    return n,m,z


def pvar(path,ch,side,stats):
    """Rows stay aligned with the source PGEN even for markers excluded from matching."""
    previous=0
    with path.open() as f:
        for line in f:
            if line.startswith("##"):
                if line.lower().startswith(("##assembly=","##reference=")) and re.search("grch37|hg19|hs1\\b|chm13",line,re.I):
                    raise ValueError(f"Non-GRCh38 metadata in {path}: {line.strip()}")
                continue
            require(line.split()[:5]==["#CHROM","POS","ID","REF","ALT"],f"Bad PVAR header {path}")
            break
        else:
            raise ValueError(f"Empty PVAR {path}")
        for i,line in enumerate(f):
            row=line.split(None,5)
            if len(row)<5: raise ValueError(f"Malformed PVAR row {i+1}: {path}")
            lab,pos,vid,ref,alt=row[:5]
            bp=int(pos)
            stats[side+"_variants"]+=1
            if bp<1:
                stats[side+"_invalid_pos"]+=1
                continue
            if bp<previous:
                raise ValueError(f"Unsorted {path} at row {i+1}. Sort PVAR and PGEN together.")
            previous=bp
            label=lab.upper().removeprefix("CHR")
            if ch in ("X","XY"):
                region=segment("38",bp)
                valid=(label in ("X","23") and region=="X") if ch=="X" else (
                    region!="X" and label in ("X","23","XY","25",region))
                valid=valid and bp<=156040895
            else:
                valid=label==ch
            if not valid: raise ValueError(f"Wrong GRCh38 chr{ch} partition: {lab}:{pos} in {path}")
            ref,alt=ref.upper(),alt.upper()
            if "," in alt:
                stats[side+"_multiallelic"]+=1
            elif ref==alt or not DNA.fullmatch(ref) or not DNA.fullmatch(alt):
                stats[side+"_other_alleles"]+=1
            else:
                yield bp,(ref,alt),i,vid


def loci(path,ch,side,q):
    for pos,rows in itertools.groupby(pvar(path,ch,side,q),key=lambda rec:rec[0]):
        records={}
        for _,pair,i,vid in rows:
            if pair in records:
                if records[pair] is not None: q[side+"_duplicate_keys"]+=1
                records[pair]=None
            else:
                records[pair]=(i,vid)
        yield pos,records


def match(x,y,ch,swap,q):
    """Sorted merge join. Repeated exact keys are ineligible on both sides."""
    left=loci(x,ch,"new",q)
    right=loci(y,ch,"lift",q)
    l,r=next(left,None),next(right,None)
    while l or r:
        if not r or (l and l[0]<r[0]):
            q["new_only_positions"]+=1
            l=next(left,None)
            continue
        if not l or r[0]<l[0]:
            q["lift_only_positions"]+=1
            r=next(right,None)
            continue
        bp,a=l
        b=r[1]
        q["shared_positions"]+=1
        shared=[]
        for pair,v in a.items():
            if v is None: continue
            w=b.get(pair)
            flip=False
            if pair not in b and len(a)==len(b)==1 and b.get(pair[::-1]) is not None:
                q["reversed_pairs"]+=1
                if swap and all(len(s)==1 for s in pair) and set(pair) not in (set("AT"),set("CG")):
                    w=b[pair[::-1]]
                    flip=True
            if w is None: continue
            q["swapped" if flip else "exact"]+=1
            shared.append((bp,*pair,v[0],w[0],flip,v[1],w[1]))
        if not shared: q["positions_without_match"]+=1
        if len(shared)>1: q["multi_match_sites"]+=len(shared)
        for record in shared:
            yield (*record,len(shared)==1)
        l,r=next(left,None),next(right,None)


def blocks(iterator, size):
    while rows:=list(itertools.islice(iterator,size)):
        yield rows


def read_block(reader,ix,n,phase):
    shape=(len(ix),n)
    if phase:
        codes=np.empty((len(ix),n*2),dtype=np.int32)
        flag=np.empty(shape,dtype=np.uint8)
        reader.read_alleles_and_phasepresent_list(ix,codes,flag)
        a=codes[:,0::2].astype(np.int8)
        b=codes[:,1::2].astype(np.int8)
        gt=a+b
        gt[(a<0)|(b<0)]=-9
        a[flag==0]=-9
        return gt,a
    gt=np.empty(shape,dtype=np.int8)
    dosage=np.empty(shape,dtype=np.float32)
    reader.read_list(ix,gt)
    reader.read_dosages_list(ix,dosage)
    return gt,dosage


def ratio(a,b):
    return a/b if b else None


def fmt(v):
    return "NA" if v is None or (isinstance(v,float) and not math.isfinite(v)) else (
        format(v,".10g") if isinstance(v,float) else str(v))


def write(f,*values):
    f.write("\t".join(map(fmt,values))+"\n")


def maf_bin(x):
    if x is None: return "NA"
    return FREQ[0 if x==0 else 1 if x<0.001 else 2 if x<0.01 else 3 if x<0.05 else 4]


def summary(row,mode):
    d=dict(row)
    d["gt_concordance"]=ratio(row["gt_equal"],row["gt_pairs"])
    d["nonref_concordance"]=ratio(row["nonref_equal"],row["nonref_pairs"])
    if mode=="phase":
        d["switch_discordance"]=ratio(row["switches"],row["transitions"])
        d["switch_concordance"]=ratio(row["transitions"]-row["switches"],row["transitions"])
    else:
        d["ds_mae"]=ratio(row["abs_error"],row["ds_pairs"])
        d["ds_rmse"]=math.sqrt(row["sq_error"]/row["ds_pairs"]) if row["ds_pairs"] else None
        d["mean_variant_r"]=ratio(row["sum_r"],row["r2_sites"])
        d["mean_variant_r2"]=ratio(row["sum_r2"],row["r2_sites"])
    return d


def table(path,rows):
    with path.open("w") as out:
        for j,row in enumerate(rows):
            if not j:
                names=list(row)
                write(out,*names)
            write(out,*(row.get(k) for k in names))


def init_reader(calculate,sources,shared,index):
    # Fork shares immutable PVAR metadata. Each child opens independent PGEN
    # handles and owns one disjoint slice of the sample counters.
    global _calculate,_readers,_samples
    with index.get_lock():
        slot=index.value
        index.value+=1
    _calculate=calculate
    _readers=[pg.PgenReader(path,pvar=pv,sample_subset=sub) for path,pv,sub in sources]
    _samples={key:matrix[slot] for key,matrix in shared.items()}


def run_block(batch):
    return _calculate(batch,_readers,_samples)


def parallel_blocks(batches,workers,calculate,sources,per):
    ctx=mp.get_context("fork")
    shared={}
    for key,arr in per.items():
        buf=ctx.RawArray("b",workers*arr.nbytes)
        shared[key]=np.frombuffer(buf,dtype=arr.dtype).reshape(workers,-1)
    # Bound lookahead even for millions of sites. Only metadata and compact
    # results cross the pipe. Consume in chromosome order for reproducibility.
    with ProcessPoolExecutor(workers,mp_context=ctx,initializer=init_reader,
                             initargs=(calculate,sources,shared,ctx.Value("i",0))) as pool:
        pending=deque()
        for batch in batches:
            pending.append(pool.submit(run_block,batch))
            if len(pending)>=workers*3:
                yield pending.popleft().result()
        while pending:
            yield pending.popleft().result()
    for key,arr in per.items():
        np.sum(shared[key],axis=0,out=arr)


def process(spec, dest):
    ch,mode=spec["chrom"],spec["mode"]
    phase=mode=="phase"
    x,y=(Path(s) for s in spec["prefixes"])
    q=Counter({k:0 for k in ("exact","swapped","reversed_pairs","positions_without_match","multi_match_sites",
         "new_only_positions","lift_only_positions","shared_positions")})
    for side in ("new","lift"):
        for key in ("variants","invalid_pos","multiallelic","other_alleles","duplicate_keys"):
            q[side+"_"+key]=0
    n,m,pairs=cohort(x.with_suffix(".psam"),y.with_suffix(".psam"),ch,q)
    ns=len(pairs)
    male=pairs[:,2].astype(bool)
    # PGEN stores male X on a 0..2 scale. Use one chromosome for frequency.
    weight=np.where(male,0.5,1.0) if male.any() else None
    newsub=np.ascontiguousarray(pairs[:,0])
    liftsub=np.sort(pairs[:,1])
    order=np.searchsorted(liftsub,pairs[:,1])
    if np.array_equal(liftsub,pairs[:,1]): order=None
    gen=("gt_pairs","gt_equal","nonref_pairs","nonref_equal")
    specific=("phased_hets","transitions","switches") if phase else ("ds_pairs","abs_error","sq_error")
    cols=gen+specific
    keys=("sites","gt_new_only","gt_lift_only","gt_neither","male_het_new","male_het_lift",*cols)
    keys+=("both_hets",) if phase else ("ds_new_only","ds_lift_only","ds_neither","r2_sites","sum_r","sum_r2","negative_r_sites")
    def zeros(): return Counter(dict.fromkeys(keys,0))
    totals=zeros()
    byfreq={name:zeros() for name in FREQ}
    per={k:np.zeros(ns,dtype=np.float64 if k in ("abs_error","sq_error") else np.int64) for k in cols}
    last=np.full(ns,-1,dtype=np.int8)
    prior=None
    stream=match(x.with_suffix(".pvar"),y.with_suffix(".pvar"),ch,spec["allow_swap"],q)
    with ExitStack() as stack:
        readers=[]
        sources=[]
        for prefix,sub,count in [(x,newsub,n),(y,liftsub,m)]:
            pv=stack.enter_context(pg.PvarReader(os.fsencode(prefix.with_suffix(".pvar")),omit_chrom=True,omit_pos=True))
            p=stack.enter_context(pg.PgenReader(os.fsencode(prefix.with_suffix(".pgen")),pvar=pv,sample_subset=sub))
            require(p.get_raw_sample_ct()==count and p.get_variant_ct()==pv.get_variant_ct(),f"PGEN dimensions disagree with PSAM or PVAR at {prefix}")
            sources.append((os.fsencode(prefix.with_suffix(".pgen")),pv,sub))
            readers.append(p)
        if phase:
            q["new_has_phase"]=int(readers[0].hardcall_phase_present())
            q["lift_has_phase"]=int(readers[1].hardcall_phase_present())
        out=stack.enter_context(gzip.open(dest/"variants.tsv.gz","wt",compresslevel=1))
        write(out,"chr","pos","ref","alt","row_new","row_lift","swapped","id_new","id_lift",
              "lift_maf","gt_pairs","gt_concordance","nonref_pairs","nonref_concordance",
              *(("phased_hets","transitions","switches","switch_discordance") if phase else
                ("ds_pairs","ds_mae","ds_rmse","ds_r","ds_r2")))
        def calculate(batch,readers,sample_totals):
            nonlocal prior
            out=io.StringIO()
            results=[]
            xa,xb=read_block(readers[0],np.array([r[3] for r in batch],np.uint32),ns,phase)
            ya,yb=read_block(readers[1],np.array([r[4] for r in batch],np.uint32),ns,phase)
            # Accumulate hardcall masks in cache-friendly byte counters; update
            # the large int64 sample vectors just once per block.
            gt_counts=np.zeros((4,ns),dtype=np.uint8 if len(batch)<256 else np.int64)
            # Compute validity once per block, independent of allele orientation.
            valid_a=(xb>=0)&(xb<=2) if not phase else None
            valid_b=(yb>=0)&(yb<=2) if not phase and order is None else None
            for j,(pos,ref,alt,ix,iy,flip,id1,id2,single) in enumerate(batch):
                u,a=xa[j],xb[j]
                v,b=(ya[j],yb[j]) if order is None else (ya[j,order],yb[j,order])
                if flip:
                    np.subtract(2,v,out=v,where=v>=0)
                    np.subtract(1 if phase else 2,b,out=b,where=b>=0)
                row=zeros()
                row["sites"]=1
                if weight is not None:
                    for gt,label in ((u,"new"),(v,"lift")):
                        invalid=male & (gt==1)
                        row["male_het_"+label]=int(np.count_nonzero(invalid))
                        gt[invalid]=-9
                ok1=u>=0
                ok2=v>=0
                ok=ok1 & ok2
                eq=ok & (u==v)
                nr=ok & ((u>0)|(v>0))
                masks=[ok,eq,nr,nr & eq]
                joint=int(np.count_nonzero(ok))
                row["gt_new_only"]=int(np.count_nonzero(ok1))-joint
                row["gt_lift_only"]=int(np.count_nonzero(ok2))-joint
                row["gt_neither"]=ns-joint-row["gt_new_only"]-row["gt_lift_only"]
                if phase:
                    seg=segment("38",pos) if ch=="XY" else ch
                    if seg!=prior:
                        last.fill(-1)
                        prior=seg
                    het=(u==1)&(v==1)
                    row["both_hets"]=int(np.count_nonzero(het))
                    informative=het & (a>=0) & (b>=0)
                    # Split rows at one coordinate do not define independent phase transitions.
                    if not single: informative.fill(False)
                    orient=a^b
                    transitions=informative & (last>=0)
                    switches=transitions & (last!=orient)
                    last[informative]=orient[informative]
                    masks.extend((informative,transitions,switches))
                    base,called=v,ok
                else:
                    # Read actual PGEN dosage, including valid DS with missing GT.
                    # Integer hardcalls are PGEN's fallback when no DS override is stored.
                    aa=valid_a[j]
                    bb=valid_b[j] if valid_b is not None else (b>=0)&(b<=2)
                    called=aa & bb
                    count=int(np.count_nonzero(called))
                    row["ds_new_only"]=int(np.count_nonzero(aa))-count
                    row["ds_lift_only"]=int(np.count_nonzero(bb))-count
                    row["ds_neither"]=ns-count-row["ds_new_only"]-row["ds_lift_only"]
                    diff=np.subtract(a,b,dtype=np.float64)
                    if count!=ns: diff[~called]=0
                    # Reuse the difference buffer after accumulating absolute errors.
                    masks.extend((called,np.abs(diff),np.square(diff,out=diff)))
                    r=r2=None
                    if count>=3:
                        da=(a if count==ns else a[called]).astype(np.float64)
                        db=(b if count==ns else b[called]).astype(np.float64)
                        da-=da.mean()
                        db-=db.mean()
                        den=math.sqrt(float(da@da)*float(db@db))
                        if den>0:
                            r=max(-1.,min(1.,float(da@db)/den))
                            r2=r*r
                            row.update(r2_sites=1,sum_r=r,sum_r2=r2,negative_r_sites=int(r<0))
                    base=b
                for idx,(k,arr) in enumerate(zip(cols,masks,strict=True)):
                    if idx<4:
                        gt_counts[idx]+=arr
                    else:
                        sample_totals[k]+=arr
                    row[k]=int(np.count_nonzero(arr)) if arr.dtype==np.bool_ else float(arr.sum())
                if weight is None:
                    denom=2*(joint if phase else count)
                    freq=ratio(float(np.sum(base,where=called,dtype=np.float64)),denom)
                else:
                    freq=ratio(float(np.sum(base*weight,where=called)),2*float(np.sum(weight,where=called)))
                maf=min(freq,1-freq) if freq is not None else None
                results.append((maf_bin(maf),row))
                data=summary(row,mode)
                write(out,ch,pos,ref,alt,ix+1,iy+1,int(flip),id1,id2,maf,joint,data["gt_concordance"],
                      row["nonref_pairs"],data["nonref_concordance"],
                      *((row["phased_hets"],row["transitions"],row["switches"],data["switch_discordance"])
                        if phase else (count,data["ds_mae"],data["ds_rmse"],r,r2)))
            for k,counts in zip(gen,gt_counts,strict=True):
                sample_totals[k]+=counts
            return out.getvalue(),results

        batches=blocks(stream,spec["block_size"])
        workers=spec.get("workers",1)
        print(f"chr{ch}: {workers} process(es), {ns} shared samples",flush=True)
        if workers==1:
            outputs=(calculate(batch,readers,per) for batch in batches)
        else:
            require(not phase,"Phase transitions require ordered serial processing")
            outputs=parallel_blocks(batches,workers,calculate,sources,per)
        for text,rows in outputs:
            out.write(text)
            for group,row in rows:
                totals.update(row)
                byfreq[group].update(row)
            if totals["sites"]%100000 < len(rows):
                print(f'chr{ch}: {totals["sites"]} matched sites',flush=True)
        for side,reader in zip(("new","lift"),readers):
            require(q[side+"_variants"]==reader.get_variant_ct(),f"Unexpected {side} variant count")
            q[side+"_unmatched_rows"]=reader.get_variant_ct()-totals["sites"]
    require(totals["sites"]==q["exact"]+q["swapped"]>0,f"chr{ch}: no unambiguous shared biallelic variants")
    for k in cols:
        require(math.isclose(float(per[k].sum()),totals[k],rel_tol=1e-9,abs_tol=1e-7),f"Inconsistent {k}")
    for p in ("gt",) if phase else ("gt","ds"):
        require(sum(totals[p+"_"+e] for e in ("pairs","new_only","lift_only","neither"))==ns*totals["sites"],
                f"Incomplete {p} denominators")
    with gzip.open(dest/"samples.tsv.gz","wt",compresslevel=1) as f:
        write(f,"row_new","row_lift",*cols,"gt_concordance","nonref_concordance",
              *(("switch_discordance",) if phase else ("ds_mae","ds_rmse")))
        for i,(ia,ib,_) in enumerate(pairs):
            d={k:per[k][i].item() for k in cols}
            write(f,int(ia)+1,int(ib)+1,*d.values(),ratio(d["gt_equal"],d["gt_pairs"]),
                  ratio(d["nonref_equal"],d["nonref_pairs"]),
                  *((ratio(d["switches"],d["transitions"]),) if phase else
                    (ratio(d["abs_error"],d["ds_pairs"]),math.sqrt(d["sq_error"]/d["ds_pairs"]) if d["ds_pairs"] else None)))
    result=dict(chrom=ch,**q,**summary(totals,mode))
    for side in ("new","lift"):
        result[side+"_sample_overlap"]=ratio(ns,q[side+"_eligible"])
        result[side+"_variant_overlap"]=ratio(totals["sites"],q[side+"_variants"])
    table(dest/"summary.tsv",[result])
    table(dest/"maf.tsv",[dict(chrom=ch,maf_bin=k,**summary(v,mode)) for k,v in byfreq.items()])
    atomic_json(dest/"qc.json",dict(mode=mode,build=38,summary=result,counts=totals,by_maf=byfreq,
                                  pgenlib=getattr(pg,"__version__","unknown"),numpy=np.__version__))
    return result


def stamp(path):
    st=path.stat()
    require(path.is_file() and st.st_size>0 and not Path(str(path)+".aria2").exists(),
            f"Incomplete file {path}")
    # Network mounts can have different st_dev values on login and compute nodes.
    return [st.st_size,st.st_mtime_ns,st.st_ino]


def fingerprint(spec):
    files={}
    for root in spec["prefixes"]:
        for suffix in (".psam",".pvar",".pgen",".pgen.pgi"):
            p=Path(root+suffix)
            if suffix==".pgen.pgi" and not os.path.lexists(p): continue
            files[str(p)]=stamp(p)
        require(not os.path.lexists(root+".pvar.zst"),f"Expected a single plain PVAR: {root}")
    require(not os.path.samefile(*(p+".pgen" for p in spec["prefixes"])),
            "Both PGEN files point to the same underlying data")
    return dict(files=files,mode=spec["mode"],chrom=spec["chrom"],allow_swap=spec["allow_swap"],
                code={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (HERE,SHARED/"chromosome_selection.py")})


def valid(spec,dest):
    marker=dest/"complete.json"
    if not marker.is_file(): return False
    try:
        old=json.loads(marker.read_text())
        return old["identity"]==spec["identity"] and old["outputs"]=={n:stamp(dest/n) for n in FILES}
    except (OSError, ValueError, KeyError): return False


def compute(spec,root):
    global np,pg
    import numpy as np
    import pgenlib as pg
    ch=spec["chrom"]
    main=root/"main"
    main.mkdir(exist_ok=True)
    dest=main/("chr"+ch)
    with receipt_lock(root/"locks"/("chr"+ch)):
        require(fingerprint(spec)==spec["identity"],f"chr{ch} source or code changed after planning")
        if not spec["force"] and valid(spec,dest): return
        require(not dest.is_symlink() and (not dest.exists() or (dest/"complete.json").is_file()
                and set(p.name for p in dest.iterdir())<=set(FILES)|{"complete.json"}), f"Unmanaged result at {dest}")
        with tempfile.TemporaryDirectory(prefix=".chr"+ch+".",dir=main) as tmp:
            stage=Path(tmp)/"result"
            stage.mkdir()
            s=process(spec,stage)
            require(fingerprint(spec)==spec["identity"],f"chr{ch} inputs changed during comparison")
            atomic_json(stage/"complete.json",dict(identity=spec["identity"],outputs={n:stamp(stage/n) for n in FILES}))
            backup=Path(tmp)/"previous"
            if dest.exists(): dest.rename(backup)
            try: stage.rename(dest)
            except BaseException:
                if backup.exists(): backup.rename(dest)
                raise
        print(f"chr{ch}: {s['shared_samples']} people, {s['sites']} matched variants, GT={fmt(s['gt_concordance'])}")


def aggregate(plan,root):
    main=root/"main"
    main.mkdir(exist_ok=True)
    mode=plan["mode"]
    rows=[]
    all_counts=Counter()
    freq={k:Counter() for k in FREQ}
    with ExitStack() as stack:
        stack.enter_context(receipt_lock(root/"locks"/"summary"))
        for s in plan["parts"]:
            ch=s["chrom"]
            if s.get("skip"):
                rows.append(dict(chrom=ch,status=s["skip"]))
                continue
            stack.enter_context(receipt_lock(root/"locks"/("chr"+ch)))
            path=main/("chr"+ch)
            require(fingerprint(s)==s["identity"] and valid(s,path),f"chr{ch} result missing or stale")
            qc=json.loads((path/"qc.json").read_text())
            counts=qc["counts"]
            status="OK"
            if not counts["gt_pairs"]: status="NO_GT_PAIRS"
            elif mode=="phase" and not counts["transitions"]: status="NO_PHASE_TRANSITIONS"
            elif mode!="phase" and not counts["r2_sites"]: status="NO_DEFINED_R2"
            rows.append(dict(status=status,**qc["summary"]))
            all_counts.update(counts)
            for key,d in qc["by_maf"].items(): freq[key].update(d)
        require(all_counts,"No chromosome with both new and LIFT PFILEs")
        rows.append(dict(chrom="ALL",status="PARTIAL" if any(r["status"]!="OK" for r in rows) else "OK",
                         **summary(all_counts,mode)))
        # Never add chromosome-specific sample counts as if they were independent people.
        primary=["chrom","status","shared_samples","sites","gt_pairs","gt_concordance","nonref_concordance"]
        primary+=(["switch_discordance","switch_concordance","switches","transitions"] if mode=="phase" else
                  ["mean_variant_r2","mean_variant_r","ds_mae","ds_rmse","r2_sites","negative_r_sites","ds_pairs"])
        primary+=["new_sample_overlap","lift_sample_overlap","new_variant_overlap","lift_variant_overlap"]
        cols=list(dict.fromkeys([*primary,*(col for row in rows for col in row)]))
        with tempfile.TemporaryDirectory(dir=main) as tmp:
            table(Path(tmp)/"summary.tsv",[{k:r.get(k) for k in cols} for r in rows])
            table(Path(tmp)/"maf.tsv",[dict(maf_bin=k,**summary(v,mode)) for k,v in freq.items()])
            for f in ("maf.tsv","summary.tsv"):
                os.replace(Path(tmp)/f,main/f)
        print(f"{mode} concordance: {main/'summary.tsv'} ({rows[-1]['status']})")


def locate(root,ch):
    labels={"X":("X","23"),"XY":("XY","25")}.get(ch,(ch,))
    found=[]
    for lab in labels:
        prefix=root/("chr"+lab)
        if any(os.path.lexists(str(prefix)+x) for x in (".pgen",".pgen.pgi",".psam",".pvar",".pvar.zst")):
            for ext in (".pgen",".psam",".pvar"): stamp(prefix.with_suffix(ext))
            found.append(prefix)
    require(len(found)<=1,f"Ambiguous chromosome aliases for {ch} at {root}")
    return str(found[0]) if found else None


def launch(mode,args):
    root=args.dir_work.expanduser().resolve()
    x,y=args.dir_in.expanduser().resolve(),args.dir_lift.expanduser().resolve()
    for path in (x,y):
        require(path.is_dir(),f"Missing comparison input: {path}")
        require(not (root.is_relative_to(path) or path.is_relative_to(root)),
                f"Use a separate analysis directory outside {path}")
        require(path.parent.name!="37","Use GRCh38 inputs only")
    require(not x.samefile(y),"Input directories A and B must differ")
    require(not {"hap.LIFT","imp.LIFT"} & set(root.parts),"Do not write to the LIFT baselines")
    parts=[]
    for ch in select(args.chr):
        a,b=locate(x,ch),locate(y,ch)
        if not (a and b):
            reason="MISSING_BOTH" if not a and not b else "MISSING_LIFT" if a else "MISSING_NEW"
            require(not args.strict,f"chr{ch} {reason}")
            print(f"SKIP chr{ch}: {reason}")
            parts.append(dict(chrom=ch,skip=reason))
            continue
        s=dict(chrom=ch,mode=mode,prefixes=[a,b],workers=args.workers,block_size=args.block_size,
               force=args.force,allow_swap=args.allow_swap)
        s["identity"]=fingerprint(s)
        parts.append(s)
    require(any(not p.get("skip") for p in parts),"No comparable chromosomes")
    root.mkdir(parents=True,exist_ok=True)
    plan=dict(mode=mode,work=str(root),parts=parts)
    if args.summary_only: return aggregate(plan,root)
    if args.submit=="local" and not args.plan_only:
        for s in parts:
            if not s.get("skip"): compute(s,root)
        return aggregate(plan,root)
    from submit_jobs import run
    from qiming_resources import cpu_slots
    jobs=new_run_dir(root/"jobs")
    logs=root/"logs"
    logs.mkdir(exist_ok=True)
    manifest=jobs/"plan.json"
    atomic_json(manifest,plan)
    def command(ch):
        tag="conc."+mode+"."+ch
        fn=jobs/(ch+".cmd")
        mem,hours=(4,1) if ch=="summary" else (args.memory_gb,args.hours)
        queue,slots=cpu_slots(args.queue,1 if ch=="summary" else args.workers,mem,hours)
        with fn.open("w") as f:
            f.write(f'#!/usr/bin/env bash\n#BSUB -J {tag}\n#BSUB -q {queue}\n#BSUB -n {slots}\n')
            f.write(f'#BSUB -R "span[hosts=1] rusage[mem={mem}GB/host]"\n#BSUB -W {hours}:00\n')
            f.write(f'#BSUB -oo "{logs}/{tag}.%J.out"\n#BSUB -eo "{logs}/{tag}.%J.err"\n')
            f.write('set -euo pipefail\numask 077\nunset PYTHONPATH PYTHONHOME\n')
            f.write('export PYTHONNOUSERSITE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1\n')
            f.write("exec "+shlex.join([sys.executable,"-Bu",str(HERE),"worker",str(manifest),ch])+"\n")
        return fn
    cmds=[]
    for s in parts:
        if s.get("skip"): continue
        name="chr"+s["chrom"]
        if not args.force and valid(s,root/"main"/name):
            print("REUSE",name)
        else:
            cmds.append(command(name))
    final=command("summary")
    print(f"{len(cmds)} chromosome jobs. Plan: {manifest}",flush=True)
    if args.plan_only: return
    if not cmds: return aggregate(plan,root)
    run(cmds,mode="hpc",wait=args.wait=="TRUE",merge=final,journal=jobs/"submitted.jsonl")


def compare_sites(argv):
    """Compare phased marker lists without reading sample data or invoking LSF."""
    import csv
    p = argparse.ArgumentParser(prog="./compare.sh sites", allow_abbrev=False,
        description="Compare GRCh38 phase marker sets locally. Exclude PVAR headers and count duplicate rows. "
                    "Use --qc-b with the work directory for B to attribute rows absent from B.")
    p.add_argument("--dir-a", type=Path, required=True, help="first directory of chrN.pvar files")
    p.add_argument("--dir-b", type=Path, required=True, help="second directory of chrN.pvar files")
    p.add_argument("--qc-b", type=Path, help="optional work directory containing chrN/sites.tsv.gz for B")
    p.add_argument("--ids", default="", help="comma-separated marker IDs to inspect")
    p.add_argument("--chr", default="autosome,X,XY", help="also accepts Y and MT")
    a = p.parse_args(argv)
    wanted = {v.strip() for v in a.ids.split(",") if v.strip()}

    def markers(root, ch):
        path = root / f"chr{ch}.pvar"
        allowed = {ch, {"X": "23", "Y": "24", "XY": "25", "MT": "26"}.get(ch, ch)}
        if ch == "XY":
            allowed.update(("PAR1", "PAR2"))
        if ch == "MT":
            allowed.add("M")
        rows = Counter()
        with path.open() as f:
            header = next((s.split() for s in f if s.strip() and not s.startswith("##")), [])
            require(header[:5] == ["#CHROM","POS","ID","REF","ALT"], f"Expected PVAR header in {path}")
            for row in f:
                if not row.strip() or row.startswith("#"):
                    continue
                chrom,pos,vid,ref,alt = row.split(None, 5)[:5]
                require(chrom.upper().removeprefix("CHR") in allowed and int(pos)>0,
                        f"Invalid CHROM or POS in {path} at {vid}")
                rows[int(pos),vid,ref,alt] += 1
        require(rows, f"Empty PVAR: {path}")
        return rows

    result, total, reasons, detail = [], [0]*5, Counter(), []
    found = set()
    for ch in select(a.chr, extra=("X","XY","Y","MT")):
        x,y = markers(a.dir_a,ch), markers(a.dir_b,ch)
        missing = x-y
        counts = [sum(c.values()) for c in (x,y,x & y,missing,y-x)]
        total = [u+v for u,v in zip(total,counts)]
        result.append((ch,*counts))
        targets = {k for group in (x,y) for k in group if k[1] in wanted}
        states = {}
        if a.qc_b:
            path = a.qc_b / f"chr{ch}" / "sites.tsv.gz"
            retained, rejected = Counter(), {}
            with gzip.open(path, "rt") as f:
                table = csv.DictReader(f, delimiter="\t")
                require({"POS","ID","REF","ALT","STATUS"} <= set(table.fieldnames or []),
                        f"Missing site QC fields: {path}")
                for row in table:
                    k = int(row["POS"]), row["ID"], row["REF"], row["ALT"]
                    status = row["STATUS"]
                    if status == "kept":
                        retained[k] += 1
                    elif k in missing:
                        rejected.setdefault(k, []).append(status)
                    if k[1] in wanted:
                        targets.add(k)
                        states.setdefault(k, []).append(status)
            require(retained == y, f"{path}: kept rows disagree with B. Check --qc-b and --dir-b.")
            for k,n in missing.items():
                failed = rejected.get(k, [])
                if len(failed) == n:
                    reasons.update(failed)
                else:
                    reasons["unmatched_QC_row" if not failed else "ambiguous_QC_count"] += n
        for k in sorted(targets):
            found.add(k[1])
            detail.append((ch,*k,x[k],y[k],",".join(states.get(k,[])) or "NA"))
    print("CHR\tA\tB\tSHARED\tA_ONLY\tB_ONLY")
    for row in [*result,("TOTAL",*total)]:
        print(*row, sep="\t")
    if a.qc_b:
        require(sum(reasons.values()) == total[3], "Incomplete marker accounting")
        print("\nB_STATUS_FOR_A_ONLY\tROWS")
        for status,n in reasons.most_common():
            print(status,n,sep="\t")
    if wanted:
        print("\nCHR\tPOS\tID\tREF\tALT\tA_ROWS\tB_ROWS\tB_STATUS")
        for row in detail:
            print(*row,sep="\t")
        for name in sorted(wanted-found):
            print("NA","NA",name,"NA","NA",0,0,"NA",sep="\t")


def main():
    if sys.argv[1]=="sites":
        return compare_sites(sys.argv[2:])
    os.umask(0o077)
    if sys.argv[1]=="worker":
        plan=json.loads(Path(sys.argv[2]).read_text())
        root=Path(plan["work"])
        name=sys.argv[3]
        if name=="summary": return aggregate(plan,root)
        spec,=[s for s in plan["parts"] if "chr"+s["chrom"]==name]
        return compute(spec,root)
    launch(sys.argv[1],options(sys.argv[1]))


if __name__=="__main__":
    try: main()
    except (OSError,ValueError,RuntimeError,ImportError,KeyError) as exc:
        sys.exit(f"[compare] {exc}")
