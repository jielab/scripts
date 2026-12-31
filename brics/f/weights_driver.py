#!/usr/bin/env python3
"""Produce per-chromosome posterior weights separately from BRICS target fitting."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys
from contextlib import ExitStack

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/"0f"))
from core2 import atomic_json, atomic_table, load_config, stamp
from file_lock import file_lock
from weight_io import install_scores, public_names, raw_source, saved_receipt, visible, weight_root, write_scores
from weight_io import publication_state, output_tags, primary_tag, publication_lock
from workflow_layout import new_run_dir


def inference_sources():
    return sorted([*(HERE/f for f in ("weights_driver.py","driver2.py","weight_io.py","single_gwas.py","core2.py","infer.py","csx_parallel.py","genomics.py","core2.py")),
                   HERE.parents[1]/"0f/prs_common.py",*(HERE.parent/"cs").glob("*.py"),*(HERE.parent/"csx").glob("*.py")])


def signature(cfg, trait, source):
    from genomics import target_pvar
    inp, settings = cfg["inputs"], cfg["inference"]
    files = {Path(source["path"]), *(Path(p) for p in source["channels"].values())}
    roots = set()
    if source["method"] == "csx":
        from infer import select_ld_reference
        select_ld_reference(inp["ld_ref"],cfg["chromosomes"],source["channels"])
        roots.add(Path(inp["ld_ref"]))
    if source["separate_single"]:
        from single_gwas import reference_paths
        reference_paths(cfg,source["population"])
        roots.add(Path(cfg["single_gwas"].get("ld_ref") or inp["ld_ref"]))
    for root in roots:
        for folder in [root,*root.glob("ldblk_*")]:
            files.update(folder.glob("snpinfo*"))
            for chrom in cfg["chromosomes"]:
                files.update(folder.glob(f"*chr{chrom}.hdf5"))
    for chrom in cfg["chromosomes"]:
        files.add(target_pvar(Path(inp["genotype_dir"])/f"chr{chrom}"))
    if inp.get("rsid_map"):
        files.add(Path(inp["rsid_map"]))
    code = hashlib.sha256()
    for path in inference_sources():
        code.update(path.read_bytes())
    return dict(source=source, chromosomes=cfg["chromosomes"], inference=settings, input_phi=cfg["benchmark"].get("input_phi"), outcome=cfg.get("outcome_types",{}).get(trait,"auto"),
                files=[stamp(p) for p in sorted(files)], code=code.hexdigest(),ld_reference=sorted(map(str,roots)),
                genotype_dir=inp["genotype_dir"],rsid_map=inp.get("rsid_map"))


def complete(folder, signature):
    from weight_version import compatible
    receipt = saved_receipt(folder)
    return bool(receipt and compatible(receipt.get("signature"),signature))


def joint(cfg,t,work,stage,chrom=None):
    from driver2 import inference_resources
    o = cfg["inference"]
    manifest = work/"raw_gwas.tsv"
    if stage=="prepare":
        from infer import sample_size
        from infer import select_ld_reference
        import pandas as pd
        _,info,_ = select_ld_reference(cfg["inputs"]["ld_ref"], cfg["chromosomes"])
        snps = set(pd.read_csv(info,sep=r"\s+",usecols=["SNP"]).SNP.str.lower())
        rows=[]
        for pop,path in cfg["discovery"]["channels"].items():
            overrides=o.get("n_gwas",{}).get(t,{})
            label=cfg["discovery"]["labels"][pop]
            n=overrides.get(label,overrides.get(pop))
            detail = {"rule":"explicit configuration"}
            if n is None:
                n,detail=sample_size(path,t,snps,o.get("effective_n_columns",{}).get(t))
            rows.append(dict(trait=t,population=pop,path=path,n_gwas=n,**detail))
        atomic_table(pd.DataFrame(rows),manifest)
    jobs,threads=inference_resources(cfg)
    dest = work/"joint"
    args=[sys.executable,str(HERE/"infer.py"),"--trait",t,"--manifest",str(manifest),
          "--genotype-dir",cfg["inputs"]["genotype_dir"],"--ld-ref",cfg["inputs"]["ld_ref"],
          "--phi-values",",".join(map(str,o["phi_values"])),"--jobs",str(jobs),"--threads",str(threads),
          "--backend",o["backend"]]
    for key in ("n_iter","n_burnin","thin","seed"):
        args+=["--"+key.replace("_","-"),str(o[key])]
    if not o.get("cs_controls",False):args.append("--no-cs-controls")
    elif o.get("cs_fixed"):args.append("--cs-fixed")
    if cfg["inputs"].get("rsid_map"):args+=["--rsid-map",cfg["inputs"]["rsid_map"]]
    if stage=="prepare":args.append("--prepare-only")
    elif stage=="publish":args.append("--merge-only")
    else:
        args+=["--prepared-inputs",str(dest)]
        dest=dest/"chromosomes"/f"chr{chrom}"
    args+=["--output",str(dest),"--chrs",str(chrom) if chrom else ",".join(map(str,cfg["chromosomes"]))]
    subprocess.run(args,check=True)


def export(cfg,t,run):
    import pandas as pd
    from driver2 import read_manifest_weights
    s=cfg["discovery"]; ch=cfg["chromosomes"]; dest=run/"weights"
    dest.mkdir(exist_ok=True)
    records=[]
    def add(row,files):
        row["weight_pattern"]=row["score_name"]+".chr*.tsv"
        for c,path in zip(ch,files,strict=True):
            out=dest/f"{row['score_name']}.chr{c}.tsv"
            if out.exists() and os.path.samefile(path,out):
                continue
            out.unlink(missing_ok=True)
            os.link(path,out)
        records.append(row)
    if s["method"]=="csx":
        joint(cfg,t,run,"publish")
        m=read_manifest_weights(None,t,ch,folder=run/"joint/weights")
        for row in m.to_dict("records"):
            files=row.pop("weight_files")
            add(row,files)
    if s["separate_single"]:
        pop=s["population"]
        row=dict(score_name=f"cs.{pop}",family="cs",population=pop,phi="auto",
                 reference_build="GRCh37",target_build="GRCh38")
        add(row,[run/"single"/f"single.chr{c}.tsv" for c in ch])
    atomic_table(pd.DataFrame(records),dest/"manifest.tsv")
    models=read_manifest_weights(None,t,ch,folder=dest)
    write_scores(cfg,t,dest,models)
    return dest


def worker(config,stage):
    cfg=json.loads(Path(config).read_text())
    t=cfg["traits"][0];s=cfg["discovery"];run=Path(cfg["generation"])
    root=Path(cfg["weight_root"])
    current=root/primary_tag(t,s)/"gwas"/(primary_tag(t,s)+".csx.raw")
    run.mkdir(parents=True,exist_ok=True)
    os.environ["BRICS_ACTIVE_TRAIT"]=t
    os.environ["BRICS_OUTCOME_TYPE"]=cfg.get("outcome_types",{}).get(t,"auto")
    os.environ["BRICS_INFERENCE_PANELS"]=",".join(sorted(s["channels"])) if s["channels"] else s["population"]
    with ExitStack() as lock:
        if stage != "prepare":
            lock.enter_context(file_lock(run/"prepare.lock",exclusive=False))
        if stage == "publish":
            for chrom in cfg["chromosomes"]:
                lock.enter_context(file_lock(run/f"chr{chrom}.lock",exclusive=False))
        lock.enter_context(file_lock(run/(stage+".lock")))
        planned=cfg["input_signature"]
        actual=signature(cfg,t,s)
        if actual!=planned:
            from weight_version import sidecar_upgrade
            resume=os.environ.get("BRICS_PANEL_RESUME_DIR")
            if not (stage=="publish" and resume and Path(resume).resolve()==run.resolve()
                    and sidecar_upgrade(planned,actual)):
                raise ValueError(f"{t}: inputs changed after planning. Submit the weights workflow again.")
            # An in-flight panel job can finish with the corrected exporter.
            cfg["input_signature"]=actual
        single=run/"single"
        if complete(run/"weights",cfg["input_signature"]):
            if stage!="publish":return
        elif stage=="prepare":
            receipt=run/"prepared-inputs.json"
            if receipt.is_file():
                artifacts=json.loads(receipt.read_text())
                if all(Path(s["path"]).is_file() and stamp(s["path"])==s for s in artifacts):
                    return
            if os.environ.get("BRICS_PANEL_RESUME_DIR"):
                raise ValueError(f"Cannot verify {receipt}; preserving existing panel results")
            if s["method"]=="csx":joint(cfg,t,run,stage)
            if s["separate_single"]:
                from single_gwas import prepare_summary
                prepare_summary(cfg,single,t)
            files=[]
            if s["method"]=="csx":
                from csx_parallel import prepared_outputs
                files += [run/"raw_gwas.tsv", *prepared_outputs(run/"joint",cfg["chromosomes"])]
            if s["separate_single"]:
                files += [single/"source.json", *sorted((single/"target").glob("*")),
                          *sorted((single/"normalized").glob("*/*.tsv")), *single.glob("ldblk_*/snpinfo*")]
            atomic_json([stamp(p) for p in files],receipt)
            return
        elif stage.startswith("chr"):
            c=int(stage[3:])
            if s["method"]=="csx":joint(cfg,t,run,stage,c)
            if s["separate_single"]:
                from single_gwas import infer_one
                infer_one(cfg,single,t,c)
            return
        elif stage=="publish":
            dest=export(cfg,t,run)
            receipt=[dict(name=p.name,size=p.stat().st_size,mtime_ns=p.stat().st_mtime_ns) for p in sorted([*dest.glob("*.tsv"),*dest.glob("*.gz")])]
            if signature(cfg,t,s)!=cfg["input_signature"]:raise ValueError(f"{t}: inference inputs changed")
            atomic_json(dict(signature=cfg["input_signature"],exports=receipt),dest/"posterior.json")
        else:raise ValueError(stage)
        with file_lock(publication_lock(cfg,t)):
            if complete(current,cfg["input_signature"]) and visible(current) and not cfg["replace_weights"]:return
            if publication_state(root,t)!=cfg["previous"]:
                raise RuntimeError(f"{t}: another job published weights since planning; rerun with the desired method")
            install_scores(root,run/"weights",t,s)
            print(f"[published] {s['method']} {current}/manifest.tsv",flush=True)


def main():
    from cluster import submit,wait_jobs
    from workflow_mode import resolve_mode
    from single_gwas import discover_traits
    from core2 import valid_trait
    import copy
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("action",choices=["run","infer","inputs","prepare"])
    p.add_argument("--method",choices=["auto","cs","csx"],default="auto")
    p.add_argument("--cs-controls",choices=["TRUE","FALSE"])
    p.add_argument("--panels",help="restrict LD panels, e.g. EUR,AFR,EAS,SAS")
    p.add_argument("--genotype-dir","--dir-imp",dest="genotype_dir")
    p.add_argument("--analysis-root")
    p.add_argument("--traits");p.add_argument("--config",default=str(HERE.parent/"config/brics.yml"))
    p.add_argument("--dir-gwas","--gwas-dir",dest="gwas");p.add_argument("--dir-weights")
    p.add_argument("--submit",choices=["auto","local","hpc"],default="auto");p.add_argument("--queue");p.add_argument("--cores",type=int)
    p.add_argument("--wait",choices=["TRUE","FALSE"],default="FALSE");p.add_argument("--replace",choices=["TRUE","FALSE"],default="FALSE")
    p.add_argument("--grch",choices=["38"],default="38");p.add_argument("--plan-only",action="store_true")
    a=p.parse_args();cfg=load_config(a.config)
    if a.genotype_dir:cfg["inputs"]["genotype_dir"]=str(Path(a.genotype_dir).expanduser().resolve())
    if a.cs_controls:cfg["inference"]["cs_controls"]=a.cs_controls=="TRUE"
    if a.panels:
        from single_gwas import LD_PANELS
        subset=[p.strip().upper() for p in a.panels.split(",")]
        if len(set(subset))!=len(subset) or set(subset)-set(LD_PANELS):
            p.error("Use unique --panels EUR,AFR,EAS,SAS,AMR")
        cfg["inference"]["panels"]=subset
    cfg["inputs"]["gwas_dir"]=str(weight_root(cfg,a.gwas or cfg["inputs"]["gwas_dir"]))
    root=weight_root(cfg,a.dir_weights);cfg["weight_root"]=str(root)
    names=[v.strip() for v in a.traits.split(",")] if a.traits is not None else discover_traits(cfg["inputs"]["gwas_dir"])
    ch=cfg["chromosomes"]
    if not ch or any(type(c) is not int or not 1<=c<=22 for c in ch) or len(ch)!=len(set(ch)):
        p.error("Use distinct autosomes 1 to 22 in chromosomes")
    if not names or len(names)!=len(set(names)) or not all(valid_trait(t) for t in names):
        raise ValueError("Specify unique --traits or supply discoverable raw GWAS files")
    budget=a.cores if a.cores is not None else int(os.getenv("WORKFLOW_CORES",cfg["runtime"]["threads"]))
    if budget<1:raise ValueError("--cores must be positive")
    cfg["runtime"]["threads"]=budget
    hpc=resolve_mode(a.submit)=="hpc"
    # Validate every requested trait before submitting the first job.
    sources={t:raw_source(cfg,t,a.method) for t in names}
    signatures={t:signature(cfg,t,s) for t,s in sources.items()}
    cfg["analysis_root"]=str(Path(a.analysis_root or cfg["analysis_root"]).expanduser().resolve())
    state_root=Path(cfg["analysis_root"])/"2.csx"
    batch=new_run_dir(state_root/"jobs");logs=state_root/"logs"/batch.name
    import pandas as pd
    inventory=[]
    for t,s in sources.items():
        for panel,tag in output_tags(t,s).items():
            inventory.append(dict(trait=t,method=s["method"],label=s["labels"].get(panel,"ALL"),
                                  ld_panel=panel if panel!="META" else "",
                                  input=s["channels"].get(panel,s["path"]) if panel!="META" else "",
                                  output=str(root/tag/"gwas"/(tag+".csx.gz"))))
    atomic_table(pd.DataFrame(inventory),batch/"traits.tsv")
    jobs={}
    print(f"[2.csx] {len(sources)} traits | CS={sum(x['method']=='cs' for x in sources.values())} "
          f"CSx={sum(x['method']=='csx' for x in sources.values())} | jobs={batch}",flush=True)
    for t,s in sources.items():
        state=signatures[t]
        current=root/primary_tag(t,s)/"gwas"/(primary_tag(t,s)+".csx.raw")
        tags=output_tags(t,s)
        print(f"{t}: {s['method']} | " + ", ".join(f"{label} using {panel} LD" for panel,label in s["labels"].items()),flush=True)
        for panel,filename in public_names(t,s).items():
            source="PRS-CSx META" if panel=="META" else s["channels"].get(panel,s["path"])
            print(f"  {source} -> {root/tags[panel]/'gwas'/filename}",flush=True)
        with file_lock(publication_lock(cfg,t),exclusive=False):
            previous=publication_state(root,t)
            if a.replace=="FALSE" and complete(current,state) and visible(current):
                print(f"[reuse] {t}: verified published weights",flush=True);continue
        key=hashlib.sha256(json.dumps(state,sort_keys=True).encode()).hexdigest()[:20]
        run=state_root/"tmp"/t/key
        # A replacement or a damaged completed generation receives a new directory.
        if a.replace=="TRUE" or ((run/"weights/manifest.tsv").exists() and not complete(run/"weights",state)):
            run=state_root/"tmp"/t/(key+"-"+batch.name)
        c=copy.deepcopy(cfg)
        c.update(traits=[t],discovery=s,generation=str(run),input_signature=state,
                 previous=previous,replace_weights=a.replace=="TRUE")
        snapshot=batch/(t+".json");atomic_json(c,snapshot)
        chroms=[f"chr{i}" for i in cfg["chromosomes"]]
        graph={"prepare":[]}
        if a.action in {"run","infer"}:graph.update({k:["prepare"] for k in chroms});graph["publish"]=chroms
        ids={}
        for stage,parents in graph.items():
            name=f"csx.{t}.{stage}"
            chains=cfg["inference"].get("jobs",1)
            blas=cfg["inference"].get("blas_threads",1)
            slots=min(budget,chains*blas) if stage in chroms and s["method"]=="csx" else 1
            cmd=[sys.executable,str(Path(__file__).resolve()),"worker",str(snapshot),stage]
            script=batch/(name+".sh")
            script.write_text("#!/usr/bin/env bash\nset -euo pipefail\nexport OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1\nexec "+shlex.join(cmd)+"\n")
            script.chmod(0o700)
            if a.plan_only:print(name,"after",",".join(parents) or "-");continue
            if hpc:
                logs.mkdir(parents=True,exist_ok=True)
                ids[stage]=submit(script,name,slots,a.queue,False,logs,[ids[k] for k in parents],state_dir=state_root/"jobs/active",
                                  signature={"generation":str(run),"stage":stage},force=a.replace=="TRUE")
                jobs[name]=ids[stage]
            else:subprocess.run([str(script)],check=True)
    if hpc and a.wait=="TRUE" and jobs:wait_jobs(jobs)


if __name__=="__main__":
    if sys.argv[1:2]==["worker"]:worker(*sys.argv[2:])
    else:main()
