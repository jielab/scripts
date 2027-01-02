"""Three hypothesis workflow. Each scan is independent of the old paper pipeline."""
from __future__ import annotations
import os, sys, json, shutil, subprocess, tempfile, gzip, csv, argparse, fcntl, time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager, ExitStack
from pathlib import Path
import numpy as np
import pandas as pd
import rank_gradient as rg
import history as hist
import three_results as report
from avi_scan import resolve_vcf
from research_common import atomic_json
from three_results import tab, sha

HERE=Path(__file__).resolve().parent
OUTPUTS=("history.tsv","context.tsv","gnomad.tsv","allofus.tsv","effect.tsv","opportunity.tsv","qc.tsv")


def env(k,default):
    return Path(os.environ.get(k) or default)


def stamp(p):
    s=p.stat()
    return [str(p.absolute()),s.st_size,s.st_mtime_ns]


def parse():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("action",choices=["run","archive","paper","check","stability","catalogues","scores"])
    p.add_argument("--analysis-root",type=Path,default=env("ALLELE_ANALYSIS_ROOT","analysis/allele3"))
    p.add_argument("--out",type=Path)
    p.add_argument("--results",type=Path)
    p.add_argument("--source-data",type=Path)
    p.add_argument("--cores",type=int,default=4)
    p.add_argument("--chroms","--chr",default="autosome")
    p.add_argument("--scan-root",type=Path)
    p.add_argument("--herv-root",type=Path)
    p.add_argument("--atlas","--vcf-dir",type=Path,default=env("ALLELE_ATLAS_DIR","atlas"))
    p.add_argument("--exclude-bed",action="append",type=Path,default=[])
    p.add_argument("--ancient",choices=["required","auto","off"],default="required")
    p.add_argument("--profiles",type=Path)
    p.add_argument("--feature-schema",type=Path)
    p.add_argument("--targets",type=Path)
    p.add_argument("--replace",choices=["TRUE","FALSE"],default="FALSE")
    p.add_argument("--grch",choices=["38"],default="38")
    p.add_argument("--plan-only","--dry-run",action="store_true")
    p.add_argument("--queue",default="38")
    p.add_argument("--wait",choices=["TRUE","FALSE"],default="FALSE")
    p.add_argument("--lsf",action="store_true",help=argparse.SUPPRESS)
    p.add_argument("--stage",help=argparse.SUPPRESS)
    p.add_argument("--session",type=Path,help=argparse.SUPPRESS)
    a=p.parse_args()
    if bool(a.stage)!=bool(a.session):p.error("Stage and session must be supplied together")
    if a.stage and (not a.lsf or a.action!="run" or a.source_data or not os.getenv("LSB_JOBID")):
        p.error("Internal stages require an LSF allocation")
    if a.cores<1:p.error("Positive --cores required")
    if bool(a.profiles)!=bool(a.feature_schema):p.error("Supply --profiles with --feature-schema")
    if a.action=="run" and a.source_data:a.action="archive"
    if a.action=="archive" and not a.source_data:p.error("Archive mode needs --source-data")
    if a.action=="scores" and not a.targets:p.error("Specify --targets TSV (chrom, pos)")
    a.chrs=rg.CH if a.chroms=="autosome" else ["chr"+c.removeprefix("chr") for c in a.chroms.split(",")]
    if not a.chrs or len(a.chrs)!=len(set(a.chrs)) or set(a.chrs)-set(rg.CH):p.error("Use unique autosomes 1 through 22")
    a.root=a.analysis_root.absolute()
    a.scan_root=a.scan_root or __import__('product_paths').defaults()['summary']
    a.herv_root=a.herv_root or __import__('product_paths').defaults()['herv']
    os.environ["ALLELE_HERV_SCAN_STORE"]=str(a.herv_root)
    a.refresh=a.replace=="TRUE"
    a.masks="auto";a.three=True
    a.core=a.root/"main"/"three"
    if a.chrs!=rg.CH:
        a.core=a.core/"subsets"/("_".join(a.chrs))
    a.results=a.results or a.core/"results"
    defaults=dict(run=a.results,check=a.results,archive=a.core/"archive",paper=a.root/"paper",
                  stability=a.root/"2.herv_scan/stability_check",catalogues=a.root/"3.allele3_scan/catalogue_check",
                  scores=a.root/"4.avi_scan"/"target_scores")
    if a.action=="paper" and a.chrs!=rg.CH and not a.out:
        p.error("Use a separate --out for a partial paper")
    a.out=(a.out or defaults.get(a.action,a.core)).absolute()
    return a


@contextmanager
def exclusive(root,shared=False):
    root.mkdir(parents=True,exist_ok=True)
    fd=os.open(root,os.O_RDONLY)
    try:
        fcntl.flock(fd,fcntl.LOCK_SH if shared else fcntl.LOCK_EX)
        yield
    finally:
        os.close(fd)


def publish(tmp,target,paper=False):
    """Replace only owned results. Preserve a pre-existing paper in its own directory."""
    if target.is_symlink() or (target.exists() and not target.is_dir()):
        raise ValueError("Unsafe output path "+str(target))
    backup=tmp.parent/("prior_"+tmp.name)
    if target.exists():
        if not (target/".allele3_three").is_file() and any(target.iterdir()):
            if not (paper and (target/"Source_Data").is_dir() and (target/"Results.md").is_file()):
                raise FileExistsError("Choose a fresh --out or the default destination: "+str(target))
            backup=target.with_name(target.name+".before_three."+str(time.time_ns()))
            print("Preserving earlier paper at",backup)
        target.rename(backup)
    try:
        (tmp/".allele3_three").write_text("1\n")
        tmp.rename(target)
    except BaseException:
        if backup.exists():backup.rename(target)
        raise


def stability(a,dest,cache=None):
    base=a.herv_root
    file=next((p/"locus_stability.tsv.gz" for p in (base,base/"qc/archive",base/"data")
               if (p/"locus_stability.tsv.gz").is_file()),None)
    if not file:
        if a.action=="stability":raise FileNotFoundError(str(base)+"/locus_stability.tsv.gz")
        return dict(status="unavailable")
    count=Counter()
    with ExitStack() as stack:
        outs={c:stack.enter_context((cache/(c+".reg")).open("a")) for c in a.chrs} if cache else {}
        bed=stack.enter_context(gzip.open(dest/"H3_retention.bed.gz","wt"))
        bed.write("#chrom\tstart0\tend0\tfamily\tclass\n")
        with gzip.open(file,"rt") as handle:
            for row in csv.DictReader(handle,delimiter="\t"):
                c="chr"+row["chrom"].removeprefix("chr")
                if c not in a.chrs:continue
                family=row["family"]
                l,r=int(row["start0"]),int(row["end0"])
                if family not in hist.FAM or not 0<=l<r:
                    raise ValueError("Invalid HERV locus")
                planned=int(row["planned_samples"]); pops=int(row["planned_populations"])
                if planned<1 or int(row["completed_samples"])!=planned or pops<=0:
                    raise ValueError("Incomplete HERV sample panel")
                if (int(row["evaluable_samples"])<.9*planned or int(row["evaluable_populations"])!=pops
                        or not .95<=float(row["callable_reference_fraction"])<=1 or not int(row["evaluable_haplotypes"])):
                    count[family,"insufficient_coverage"]+=1
                    continue
                fraction=int(row["retained_haplotypes"])/int(row["evaluable_haplotypes"])
                if not 0<=fraction<=1 or not np.isclose(fraction,float(row["retention_fraction"]),atol=1e-6):
                    raise ValueError("HERV retention mismatch")
                k=7 if fraction>=.95 else 8
                label="high" if k==7 else "reduced"
                count[family,label]+=1
                if c in outs:outs[c].write(f"{l}\t{r}\t{k}\n")
                bed.write(f"{c}\t{l}\t{r}\t{family}\t{label}\n")
    if not count:raise ValueError("No HERV loci available")
    tab([dict(family=k[0],retention=k[1],loci=n) for k,n in sorted(count.items())],dest/"H3_coverage.tsv")
    return dict(status="available",path=stamp(file),eligible=sum(n for (f,k),n in count.items() if k!="insufficient_coverage"))


def catalogues(a,dest):
    sources=[rg.atlas_paths(a.scan_root,co,a.chrs) for co in rg.CO]
    rows=[]
    for co,group in zip(rg.CO,sources):
        for c,path in group.items():
            with gzip.open(path,"rt") if path.suffix in (".gz",".bgz") else path.open() as f:
                header=f.readline().rstrip().split("\t")
                required="population chrom pos ref alts alt_acs alt_ans alt_afs flags".split()
                if len(set(header))!=len(header) or set(required)-set(header):
                    raise ValueError("Invalid summary fields: "+str(path))
                first=dict(zip(header,f.readline().rstrip("\n").split("\t")))
                if first.get("chrom","").removeprefix("chr")!=c[3:]:
                    raise ValueError("Unexpected chromosome: "+str(path))
            rows.append(dict(source=co,chrom=c,file=str(path),bytes=path.stat().st_size,
                             first_pos=int(first["pos"]),rank_source="AC/AN" if co=="gnomad" else "AF"))
    tab(rows,dest/"CatalogueInputs.tsv")
    return sources


def scores(a,dest):
    from avi_scan import query_file
    d=pd.read_table(a.targets,dtype={"chrom":str})
    d.chrom="chr"+d.chrom.str.replace("^chr","",regex=True)
    if not set(d.chrom)<=set(a.chrs) or d.empty or not ((d.pos>0)&(d.pos%1==0)).all():
        raise ValueError("Invalid target coordinates")
    seen=[]
    with tempfile.TemporaryDirectory(dir=dest) as td:
        t=Path(td)
        for c,g in d.groupby("chrom"):
            target=t/"positions"
            pd.Series(sorted(set(g.pos.astype(int)))).to_csv(target,header=False,index=False)
            f=query_file(resolve_vcf(a.atlas,c),c,target,t/"exact.tsv",t)
            q=pd.read_table(f,dtype=str,keep_default_na=False)
            if q.pos.duplicated().any():raise ValueError("Ambiguous Atlas locus")
            for r in q.itertuples():
                alts=r.alts.split(",")
                def values(col):
                    return col.split(",") if col!="." else ["."]*len(alts)
                for x,alt in enumerate(alts):
                    seen.append(dict(chrom=c,pos=int(r.pos),ref=r.ref,alt=alt,
                        PHRED=values(r.avi_phred)[x],raw=values(r.avi_raw)[x],splice=values(r.splice)[x]))
    q=pd.DataFrame(seen,columns=["chrom","pos","ref","alt","PHRED","raw","splice"]).replace(".","NA")
    tab(q,dest/"AVI_exact.tsv")
    n=q.groupby(["chrom","pos"]).size().rename("observed_predictions").reset_index()
    tab(d[["chrom","pos"]].drop_duplicates().merge(n,how="left").fillna(0),dest/"AVI_coverage.tsv")


def signed(a,cache,dest,info):
    if not a.profiles:
        info["signed_molecular_profiles"]="unavailable"
        return
    from allele_functional import load_schema,iter_sites,scaled_profiles,distance
    features=load_schema(a.feature_schema,"GRCh38",{})
    targets={}
    for c in a.chrs:
        with (cache/c/"opportunity.tsv").open() as f:
            for r in csv.DictReader(f,delimiter="\t"):
                targets[(c,int(r["pos"]))]=r
    rows=[];models=set()
    for site in iter_sites(a.profiles,features,"GRCh38",{}):
        if site.coordinate not in targets:continue
        r=targets[site.coordinate]
        if r["ref"]!=site.ref:raise ValueError("Signed profile REF mismatch")
        models.add((site.model_version,site.semantics))
        if len(models)>1:raise ValueError("Do not pool molecular models")
        v=scaled_profiles(site,features)
        if any(set(v[b])!=set(features) for b in "ACGT"):continue
        for key in (["ALT2","other"] if r["other_role"]=="ALT3" else ["ALT2"]):
            b=r[key]
            def dist(x,y):
                return distance(v[x],v[y],features)["distance_rms_scaled"]
            advantage=dist(b,site.ref)-dist(b,r["ALT1"])
            rival=r["other"]
            diff=advantage-(dist(rival,site.ref)-dist(rival,r["ALT1"])) if r["other_role"]=="unused" else np.nan
            rows.append(dict(chrom=r["chrom"],pos=r["pos"],base=b,rank=2 if key=="ALT2" else 3,
                             closer_to_ALT1=advantage,relative_to_unused=diff))
    info["signed_molecular_profiles"]=dict(target_sites=len(targets),alleles=len(rows),features=len(features),
            models=sorted(models),profiles=stamp(a.profiles),schema=stamp(a.feature_schema))
    if not rows:raise ValueError("No complete four-base profile intersects the matched opportunities")
    x=pd.DataFrame(rows)
    tab(x,dest/"H2_signed_sites.tsv")
    output=[]
    for rank,g in x.groupby("rank"):
        for col in ("closer_to_ALT1","relative_to_unused"):
            z=g.dropna(subset=[col])
            if not len(z):continue
            stats=rg.jk(z[col].mean(),[z.loc[z.chrom.ne(c),col].mean() for c in z.chrom.unique()])
            if z.chrom.nunique()<15 or z.chrom.value_counts(normalize=True).max()>.2:
                stats["p"]=np.nan
            output.append(dict(rank=rank,contrast=col,n=len(z),chromosomes=z.chrom.nunique(),**stats))
    tab(rg.correct(pd.DataFrame(output)),dest/"H2_signed.tsv")


def prepare_ancient(a,exe,cache,info):
    if a.ancient=="off":return None
    prefix=env("PCA3D_PGEN_PREFIX","ancient")
    if prefix.name=="ancient" and (prefix.parent/"ancient.prepare.inprogress").exists():
        raise RuntimeError("Ancient panel incomplete. Finish 0.split_ancient.sh run before the full scan.")
    if Path(str(prefix)+".prepare.json").is_file():
        from analysis_integrity import require_prepared_panel
        require_prepared_panel(prefix)
    pca=prefix.parent/"pca3d"
    meta=env("ALLELE_METADATA",pca/"tables/sample_metadata.tsv")
    if not meta.is_file():
        alt=pca/"metadata/sample_metadata.tsv"
        if alt.is_file():meta=alt
        else:
            book=prefix.parent.parent/"files/Nature.xlsx"
            if book.is_file() and Path(str(prefix)+".psam").is_file():
                import evolve
                with tempfile.TemporaryDirectory(dir=cache) as td:
                    new=evolve.prepare_metadata(str(prefix)+".psam",book,Path(td))
                    meta=cache/"sample_metadata.tsv"
                    os.replace(new["metadata_path"],meta)
    os.environ["ALLELE_METADATA"]=str(meta)
    index=hist.prepare_index(a,exe,cache,info)
    if index:
        import pgenlib
        import allele_measurement as am
        prefix,people,*_=hist.sample_data()
        if any(s["age_scope"]=="metadata_missing" for s in people):
            raise ValueError("PSAM sample without metadata")
        with am.open_pgen_with_pvar(prefix+".pgen",am.panel_pvar(prefix),len(people)) as rd:
            if rd.get_variant_ct()!=info["index"]["counts"]["n_pvar"] or rd.get_raw_sample_ct()!=len(people):
                raise ValueError("PGEN/PVAR or PGEN/PSAM dimensions differ")
    return index


def tracks(a,cache,info):
    root=env("ALLELE_IBDMIX_ROOT",a.root.parent/"gu/ibdmix/38")
    default=env("ALLELE_ARCHAIC_CACHE",a.root/"main/archaic_overlap")
    trackdir=cache/"tracts"
    from gu_segments import build_track, lift_program
    from types import SimpleNamespace
    for co in ("1kg","ygb"):
        raw=root/co/"raw"; previous=default/co/"track.json"; out=trackdir/co
        out.mkdir(exist_ok=True,parents=True)
        (out/"track.json").unlink(missing_ok=True)
        if raw.is_dir():
            opt=SimpleNamespace(archaic_chain=os.environ.get("ALLELE_CHAIN37TO38",""),
                 liftover=lift_program(),archaic_min_carriers=2,archaic_min_slod=4,archaic_min_bp=50000,archaic_reference="all")
            _,meta=build_track(raw,out,a.chrs,opt)
            info["GU_"+co]=dict(status=meta["status"],surveyed=meta["surveyed_chromosomes"],
                                 skipped=meta["skipped_chromosomes"])
        elif previous.is_file():
            meta=json.loads(previous.read_text())
            if meta.get("status")!="complete":continue
            local=previous.parent/"annotations/archaic.bed"
            if local.is_file():meta["output"]=str(local.absolute())
            if not Path(meta["output"]).is_file():raise FileNotFoundError(meta["output"])
            # Avoid resolving an old cache's relative annotation path.
            shutil.copyfile(meta["output"],out/"existing.bed")
            meta["output"]=str((out/"existing.bed").absolute())
            (out/"annotations/archaic.bed").unlink(missing_ok=True)
            atomic_json(out/"track.json",meta)
            info["GU_"+co]=dict(status="existing_track",path=str(previous))
    os.environ["ALLELE_ARCHAIC_CACHE"]=str(trackdir)
    info["regions"]=hist.regions(a,cache)


def fingerprint():
    # Scan receipts are invalidated when the worker or the allele-count implementation changes.
    roots=HERE.parents[1]/"0f"
    files=[HERE/n for n in ("three.py","three_lsf.py","three_scan.cpp","rank_gradient.cpp","rank_gradient.py",
            "allele3_context.hpp","history.py","three_results.py","allele_functional.py","allele_measurement.py",
            "chronology.py","gu_segments.py","evolve.py","avi_scan.py","research_common.py","analysis_integrity.py")]
    return {p.name:sha(p) for p in files+[roots/"allele_frequency.hpp",roots/"allele_frequency.py"]}


def prepare(a,dest):
    cache=a.core/"cache"
    cache.mkdir(exist_ok=True,parents=True)
    (cache/"generation.json").unlink(missing_ok=True)
    info=dict(GRCh=38,chromosomes=a.chrs,partial=a.chrs!=rg.CH)
    mats=catalogues(a,dest)
    atlas={c:resolve_vcf(a.atlas,c) for c in a.chrs}
    exe=cache/"scan"
    rg.compile_gradient(HERE/"three_scan.cpp",exe)
    info["code"]=fingerprint()
    info["binary"]=sha(exe)
    info["masks"]=rg.prepare_masks(a,cache)
    tracks(a,cache,info)
    info["stability"]=stability(a,dest,cache)
    coverage=[]
    for name,value in info["regions"]["tracks"].items():
        keys=range(1,5) if name=="ERV" else ([5] if name=="1kg" else [6])
        covered=[c for c in a.chrs if any(info["regions"]["intervals"].get(c+":"+str(i),0) for i in keys)]
        coverage.append(dict(annotation=name,available=isinstance(value,dict),chromosomes_with_intervals=len(covered),
                      included=",".join(covered)))
    tab(coverage,dest/"H3_annotations.tsv")
    index=prepare_ancient(a,exe,cache,info)
    info["ancient"]="ready" if index else "unavailable"
    for c in a.chrs:
        f=cache/(c+".hq")
        if index:shutil.copyfile(index/f.name,f)
        else:f.write_text("")
    info["inputs"]={c:inputs(cache,info,c,[m[c] for m in mats]+[atlas[c]]) for c in a.chrs}
    info["metadata"]=os.environ.get("ALLELE_METADATA","")
    return info


def inputs(cache,info,c,paths):
    return dict(code=info["code"],data=[stamp(p) for p in paths],intervals=sha(cache/(c+".reg")),
                mask=sha(cache/(c+".bed")),HQ=sha(cache/(c+".hq")))


def checked_inputs(cache,info,c):
    meta=info["inputs"][c]
    paths=[Path(v[0]) for v in meta["data"]]
    if inputs(cache,info,c,paths)!=meta:raise ValueError("Inputs changed after preparation: "+c)
    return meta,paths


def verified(out,meta):
    receipt=out/"done.json"
    if not receipt.is_file():return False
    try:
        r=json.loads(receipt.read_text())
        return r["inputs"]==meta and all((out/f).is_file() and sha(out/f)==r["files"][f] for f in OUTPUTS)
    except (ValueError,KeyError,TypeError):
        return False


def scan_one(a,info,c):
    cache=a.core/"cache"
    out=cache/c
    meta,paths=checked_inputs(cache,info,c)
    with exclusive(out):
        if not a.refresh and verified(out,meta):
            print("Reusing",c,flush=True)
            return
        exe=cache/"scan"
        if sha(exe)!=info["binary"]:raise ValueError("Native scanner changed")
        print("Scanning",c,flush=True)
        with tempfile.TemporaryDirectory(dir=cache) as td:
            t=Path(td)
            subprocess.run([exe,c,*paths,cache/(c+".bed"),t,cache],check=True)
            checked_inputs(cache,info,c)
            digests={n:sha(t/n) for n in OUTPUTS}
            (out/"done.json").unlink(missing_ok=True)
            for n in OUTPUTS:os.replace(t/n,out/n)
            atomic_json(out/"done.json",dict(inputs=meta,files=digests))


def combine(a,dest,info):
    cache=a.core/"cache"
    if info["metadata"]:os.environ["ALLELE_METADATA"]=info["metadata"]
    for item in info.get("ancient_files",[]):
        if stamp(Path(item[0]))!=item:raise ValueError("Ancient input changed since preparation")
    if info["ancient"]=="ready":
        prefix=env("PCA3D_PGEN_PREFIX","ancient")
        if any(Path(str(prefix)+suffix).exists() for suffix in (".prepare.json",".prepare.inprogress")):
            from analysis_integrity import require_prepared_panel
            require_prepared_panel(prefix)
        key=info["index"]["inputs"]["pvar"]
        if stamp(Path(key[0]))!=key:raise ValueError("PVAR changed since preparation")
    def read(n):
        return pd.concat([pd.read_table(cache/c/n) for c in a.chrs],ignore_index=True)
    qc=read("qc.tsv")
    tab(qc,dest/"ChromosomeQC.tsv")
    counts=qc.pivot(index="chrom",columns="metric",values="value").reindex(index=a.chrs,
            columns=["shared_two_ALT_set","same_set_changed_order"],fill_value=0).fillna(0)
    counts.loc["total"]=counts.sum()
    counts["fraction"]=counts.same_set_changed_order/counts.shared_two_ALT_set.replace(0,np.nan)
    tab(counts.reset_index(),dest/"Supplement_catalogue_order.tsv")
    blocks=read("context.tsv")
    if blocks.empty:raise ValueError("No matched cells. Inspect region annotations and AF ranks")
    hist.matched_tests(blocks,dest)
    report.contexts(pd.read_table(dest/"ContextEffects.tsv"),dest)
    report.compare_effects(read("effect.tsv"),dest)
    signed(a,cache,dest,info)
    if info["ancient"]=="ready":
        pieces=[]
        for c in a.chrs:
            v=pd.read_table(cache/c/"history.tsv")
            if v.empty:continue
            for co,pop in zip(rg.CO,["NFE","EUR"]):
                b=pd.read_table(cache/c/(co+".tsv")).rename(columns={"AF":pop+"_AF","rank":pop+"_rank"})
                v=v.merge(b,on=["pos","ref","base"],how="left",validate="1:1")
            pieces.append(v)
        if pieces:
            hist.history(a,pd.concat(pieces,ignore_index=True),dest,info)
        if (dest/"AncientMatched.tsv").is_file():
            d=pd.read_table(dest/"AncientLaterBases.tsv.gz")
            matched=pd.read_table(dest/"AncientMatched.tsv")
            if "later" not in matched:raise ValueError("No H1 control overlap. Inspect AncientOpportunity")
            z=report.ancient(d,matched,dest)
            report.shape(z[z.support=="same_rank"].copy(),dest,"HQ_rank_concordant")
        elif a.ancient=="required":
            raise ValueError("No eligible late bases found. Verify GRCh38 and exact allele matches.")
        else:info["ancient"]="unassayed"
    report.finalize(dest,"chromosome_scans",info)



def work(a,dest):
    info=prepare(a,dest)
    with ThreadPoolExecutor(max_workers=min(a.cores,len(a.chrs))) as pool:
        list(pool.map(lambda c:scan_one(a,info,c),a.chrs))
    combine(a,dest,info)


def distributed(a):
    session=a.session
    stage=a.stage
    plan=json.loads((session/"plan.json").read_text())
    if (plan["code"]!=fingerprint() or plan["chromosomes"]!=a.chrs or
            plan["output"]!=str(a.out) or stage not in ["prepare","merge",*a.chrs]):
        raise RuntimeError("Plan, code or destination changed. Resubmit the workflow.")
    cache=a.core/"cache"
    receipt=cache/"generation.json"
    support=cache/"support"
    marker=session/(stage+".ok")
    with exclusive(a.core,shared=stage in a.chrs):
        marker.unlink(missing_ok=True)
        if stage=="prepare":
            cache.mkdir(exist_ok=True)
            with tempfile.TemporaryDirectory(dir=cache) as td:
                dest=Path(td)/"support"
                dest.mkdir()
                info=prepare(a,dest)
                info["session"]=session.name
                info["support_files"]={p.name:sha(p) for p in dest.iterdir() if p.is_file()}
                publish(dest,support)
                atomic_json(receipt,info)
            marker.write_text(sha(receipt)+"\n")
            print("Prepared",len(a.chrs),"chromosomes",flush=True)
            return
        ready=session/"prepare.ok"
        if not ready.is_file() or not receipt.is_file() or ready.read_text().strip()!=sha(receipt):
            raise RuntimeError("Preparation failed or cache belongs to a different submission. Inspect "+str(session/"logs"))
        info=json.loads(receipt.read_text())
        if info["session"]!=session.name:raise RuntimeError("Different batch owns this cache")
        if stage in a.chrs:
            scan_one(a,info,stage)
            marker.write_text(sha(cache/stage/"done.json")+"\n")
            return
        missing=[c for c in a.chrs if not (session/(c+".ok")).is_file()]
        if missing:raise RuntimeError("No successful scan for "+",".join(missing)+". Previous results retained.")
        for c in a.chrs:
            out=cache/c
            meta,_=checked_inputs(cache,info,c)
            if ((session/(c+".ok")).read_text().strip()!=sha(out/"done.json") or not verified(out,meta)):
                raise RuntimeError("Chromosome receipt or shard changed: "+c)
        a.out.parent.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(dir=a.out.parent,prefix=".three-") as td:
            dest=Path(td)/"output"
            dest.mkdir()
            for k,digest in info["support_files"].items():
                if sha(support/k)!=digest:raise RuntimeError("Changed preparation table "+k)
                shutil.copyfile(support/k,dest/k)
            combine(a,dest,info)
            publish(dest,a.out)
        marker.write_text(sha(a.out/"manifest.json")+"\n")
        print("Published",a.out,flush=True)


def restart_status(a,status):
    """Read-only inventory. Do not treat an input VCF as a completed downstream scan."""
    def present(p):
        return p.is_file() and p.stat().st_size>0
    def vcf_count(root):
        n=0
        for c in a.chrs:
            try:n+=int(present(resolve_vcf(root,c)))
            except (OSError,ValueError):pass
        return n
    def complete(p):
        try:return json.loads(p.read_text()).get("status")=="complete"
        except (OSError,ValueError,AttributeError):return False
    def record(name,path,state,**kw):
        checks[name]=dict(path=str(path),status=state,**kw)
    n=len(a.chrs)
    checks={}
    sites=env('ALLELE_ALL_OF_US_VCF_DIR','allofus/38/sites')
    gn=env('ALLELE_VCF_DIR','gnomad/38/sites')
    aou=vcf_count(sites)
    gno=vcf_count(gn)
    valid=False
    try:
        from allofus_split import valid_file,VERSION
        prior=json.loads((sites/'manifest.json').read_text())
        records=[r for r in prior['files'] if r['chrom'] in a.chrs]
        valid=(prior['status']=='complete' and prior['signature']['version']==VERSION and
               prior['build']=='GRCh38' and len(records)==n and {r['chrom'] for r in records}==set(a.chrs)
               and all(valid_file(sites,r) for r in records))
    except (KeyError,ValueError,TypeError,OSError):pass
    record('0.split_allofus',sites,'reuse' if valid and aou==n else 'check VCFs, indexes and manifest',vcfs=aou)
    record('gnomAD input',gn,'present' if gno==n else 'check input',vcfs=gno)
    atlas_count=vcf_count(a.atlas)
    record('0.split_alphag',a.atlas,'VCFs present' if atlas_count==n else 'check input',vcfs=atlas_count)
    prefix=env('PCA3D_PGEN_PREFIX','ancient')
    state='check panel and preparation receipt'
    try:
        from analysis_integrity import require_prepared_panel
        require_prepared_panel(prefix)
        state='reuse'
    except (ValueError,TypeError,KeyError,OSError,AttributeError):pass
    record('0.split_ancient',prefix,state)
    pca=env('PCA3D_OUT',prefix.parent/'pca3d')
    meta=env('ALLELE_METADATA',pca/'tables/sample_metadata.tsv')
    alt=pca/'metadata/sample_metadata.tsv'
    if not present(meta) and present(alt):meta=alt
    record('1.ancient_pca',pca,'metadata present' if present(meta) else 'check metadata or Nature.xlsx',
           metadata=str(meta),coordinates=present(env('PCA3D_EIGENVEC',pca/'coordinates/all.sscore')))
    from product_paths import defaults as stores, check_store
    def verify(kind, folder):
        try:
            check_store(kind,folder,a.chrs)
            return 'reuse'
        except (ValueError,KeyError,AttributeError,TypeError,OSError) as exc:
            return 'check: '+str(exc)
    h = a.herv_root
    record('2.herv_scan',h,verify('herv',h),
           projected_tables=sum(present(h/(c+'.tsv.gz')) for c in a.chrs),
           reference_bed=present(h/'reference_herv.bed'),retention=status['HERV_retention'])
    cfg=stores()
    detailed=cfg['detailed'] if a.scan_root==cfg['summary'] else a.scan_root/'gnomad_detailed'
    results={co:verify(co,a.scan_root/co) for co in rg.CO}
    results['gnomad_detailed']=verify('detailed',detailed)
    summaries=all(results[co]=='reuse' and status.get(co+'_chromosomes')==n for co in rg.CO)
    record('3.allele3_scan',a.scan_root,
           'reuse' if summaries and results['gnomad_detailed']=='reuse' else 'check individual stores',
           stores=results, detailed_path=str(detailed), main_summaries_ready=summaries,
           highlights=complete(a.scan_root/'herv_highlights/qc/enrichment_status.json'))
    avi=cfg['avi']
    record('4.avi_scan',avi,verify('avi',avi),required_for_main=False,
           windows=present(avi/'windows.tsv.gz'),hotspots=present(avi/'hotspots.bed'))
    status['restart_checks']=checks
    status['scope']='Read-only receipt, scope and file-size checks. Assumes unchanged inputs/settings. Full scientific validation runs on compute nodes.'


def run():
    a=parse()
    if a.action=="run":
        from three_lsf import layout,schedule
        if a.out==a.core or (a.core/"cache").is_relative_to(a.out) or a.out.is_relative_to(a.core/"cache"):
            raise ValueError("Results must be separate from working caches")
        if a.plan_only:
            jobs=layout(a.chrs,a.cores)
            print(json.dumps(dict(action="run",output=str(a.out),queue=a.queue,job_count=len(jobs),jobs=jobs,
                        scan=str(a.scan_root),atlas=str(a.atlas),herv=str(a.herv_root),ancient=a.ancient,
                        local_threads=a.cores),indent=2))
            return
        if a.stage:return distributed(a)
        if a.lsf:return schedule(a,Path(__file__).resolve(),fingerprint())
    if a.plan_only or a.action=="check":
        if a.action=="check":
            def count_chroms():
                n=0
                for c in a.chrs:
                    try:n+=int(bool(resolve_vcf(a.atlas,c)))
                    except (ValueError,RuntimeError,OSError):pass
                return n
            status={"atlas_chromosomes":count_chroms(),"required_chromosomes":len(a.chrs)}
            for co in rg.CO:
                try: status[co+"_chromosomes"]=len(rg.atlas_paths(a.scan_root,co,a.chrs))
                except (ValueError,KeyError,RuntimeError,OSError) as exc:status[co]=str(exc)
            for k in ("PCA3D_HQ_VARIANTS","ALLELE_METADATA","ALLELE_LOW_MAPPABILITY_BED","ALLELE_REPEAT_MASK_BED"):
                status[k]=env(k,"").is_file()
            status["PGEN"]=Path(str(env("PCA3D_PGEN_PREFIX","ancient"))+".pgen").is_file()
            status["HERV_retention"]=any((a.herv_root/d/"locus_stability.tsv.gz").is_file()
                                              for d in (".","qc/archive","data"))
            restart_status(a,status)
            print(json.dumps(status,indent=2))
        print(json.dumps(dict(action=a.action,output=a.out,root=a.root,source_data=a.source_data,
              h1=env("PCA3D_PGEN_PREFIX","ancient"),metadata=env("ALLELE_METADATA","metadata"),
              h2=a.atlas,h3=a.herv_root,scan=a.scan_root,chromosomes=a.chrs,threads=a.cores),
              default=str,indent=2))
        return
    if (a.action=="archive" or a.source_data) and a.profiles:raise ValueError("Signed profiles require chromosome inputs")
    for src in (a.source_data,a.results if a.action=="paper" and not a.source_data else None):
        if src and (a.out.resolve()==src.resolve() or a.out.resolve().is_relative_to(src.resolve()) or src.resolve().is_relative_to(a.out.resolve())):
            raise ValueError("Output must be separate from source data")
    if a.action=="paper" and not a.source_data:
        if not (a.results/"manifest.json").is_file():
            raise FileNotFoundError("No completed results. Wait for allele3.merge or supply --results: "+str(a.results))
        source_meta=json.loads((a.results/"manifest.json").read_text())
        if source_meta.get("parameters",{}).get("partial") and a.out.resolve()==(a.root/"paper").resolve():
            raise ValueError("Use a separate --out when making a partial chromosome report")
    a.out.parent.mkdir(parents=True,exist_ok=True)
    lockdir=a.core if a.action=="run" else a.out.parent
    with exclusive(lockdir),tempfile.TemporaryDirectory(dir=a.out.parent,prefix=".three-") as td:
        t=Path(td);dest=t/"output";dest.mkdir()
        if a.action=="run":work(a,dest)
        elif a.action=="archive":report.archive(a.source_data,dest)
        elif a.action=="paper":
            import three_paper
            if a.source_data:
                a.results=t/"archive";a.results.mkdir()
                report.archive(a.source_data,a.results)
            three_paper.render(a.results,dest)
        elif a.action=="stability":stability(a,dest)
        elif a.action=="catalogues":catalogues(a,dest)
        elif a.action=="scores":scores(a,dest)
        publish(dest,a.out,a.action=="paper")
    print("Published",a.out,flush=True)


if __name__=="__main__":run()
