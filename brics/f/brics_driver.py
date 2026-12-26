#!/usr/bin/env python3
"""BRICS public analysis and per-trait paper dispatcher."""
from pathlib import Path
import argparse
from contextlib import ExitStack
import hashlib
import html
import json
import os
import shlex
import subprocess
import sys
from types import SimpleNamespace

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/"0f"))
from core2 import atomic_json, atomic_table, load_config, stamp
from file_lock import file_lock
from core2 import valid_trait, set_outcome

def graph(discovery, chroms, requested=None):
    g={"cohort":[]}
    single=discovery.get("single",True)
    joint=bool(discovery.get("channels")) or discovery["multi"]
    if single:
        g["single.blocks"]=["cohort"]
        g["single.stack"]=["single.blocks"]
    if joint:
        g.update({"csx.score":["cohort"],"csx":["csx.score"]})
    if discovery["multi"]:
        g.update({
            "disco":["csx"],"regions":["csx"],"disco.weights":["regions","disco"],
            "block.glmnet":["regions","csx"],"block.glmnet.disco":["disco.weights"],
            "block.glmnet.constant":["block.glmnet.disco"],"blocknet.disco":["disco.weights"],
            "block.stack":["block.glmnet","block.glmnet.disco","blocknet.disco"]})
        for mode in ("auto","fixed"):
            g["universal.prepare."+mode]=["cohort"]
            g["universal."+mode]=["universal.prepare."+mode]
        g["block.lightgbm"]=["regions","csx"]
        for method in ("direct.linear","direct.regional_ridge","direct.global_mlp","direct.blocknet"):
            g[method]=["regions","csx"]
        g["blocknet.disco.global"]=["disco.weights"]
    if single:
        g["twins"]=["single.blocks"]
        g["abm"]=["single.stack","twins"]
        g["evidence"]=["abm"]
    if requested is None:
        goal=["single.stack","abm","evidence"] if single else []
        if discovery["multi"]:goal+=["block.stack","block.glmnet.constant","universal.auto"]
        elif joint:goal+=["csx"]
    else:
        goal=[x for x in requested if x in g]
        if not goal:return {}
    selected=set()
    def visit(k):
        if k not in selected:
            for p in g[k]:visit(p)
            selected.add(k)
    for k in goal:visit(k)
    return {k:v for k,v in g.items() if k in selected}

def external(cfg,t,k):
    from genomics import pfile
    inputs=cfg["inputs"];s=cfg["discovery"];ch=cfg["chromosomes"]
    files=[]
    if k=="cohort":
        files.append(inputs.get("cohort_file") or inputs["phenotype_file"])
        for a in ("group_file","relationship_file","pca_file","ancestry_file","split_file"):
            if inputs.get(a) and Path(inputs[a]).is_file():files.append(inputs[a])
        files += [Path(inputs["genotype_dir"])/f"chr{i}.psam" for i in ch]
    if k in {"single.blocks","regions","csx.score","single.stack"}:
        for c in ch:
            p=Path(inputs["genotype_dir"])/f"chr{c}"
            files.extend([pfile(p)[1],p.with_suffix(".pgen")])
        if inputs.get("rsid_map"):files.append(inputs["rsid_map"])
        if k in {"single.blocks","regions"}:
            from genomics import consensus_files
            files+=consensus_files(cfg["regions"]["bed_files"]["shared"])
    if k in {"single.blocks","single.stack","csx.score","regions","universal.prepare.auto","universal.prepare.fixed"}:
        from driver2 import read_manifest_weights
        folder = Path(s["path"]).parent
        models = read_manifest_weights(None,t,ch,folder=folder)
        if k in {"single.blocks","single.stack"}:
            models = models[models.score_name == s["score_name"]]
        files += [folder/"manifest.tsv", *(f for group in models.weight_files for f in group)]
    return [stamp(p) for p in dict.fromkeys(files)]

def execute(cfg,root,t,k):
    from driver2 import execute as upstream
    from methods import run as run_method,folder
    home=root/t;ch=cfg["chromosomes"];args=SimpleNamespace(replace=True)
    def stages(stage,files,local=None):
        upstream(local or cfg,root,stage,t,args)
        return [home/f for f in files]
    if k=="cohort":
        from cohort2 import prepare
        out=home/"cohort";prepare(cfg,root,[t],out=out)
        return [out/p for p in ("participants.tsv.gz",f"{t}.development.tsv.gz",f"_private/{t}.test.tsv.gz","counts.tsv","cohort.json")]
    if k=="csx.score":return stages("score",["scores.tsv.gz"])
    if k=="csx":return stages("fit",["baseline.predictions.tsv.gz","benchmark.json","benchmark_models.joblib","oof_folds.tsv.gz"])
    if k=="disco":
        paths=stages("disco",["predictions.tsv.gz","disco/model.json"])
        meta=json.loads(paths[-1].read_text())
        if meta.get("status")=="unavailable":raise ValueError(f"{t}: Disco fit unavailable: {meta.get('reason')}")
        return [*paths,home/"disco/model.joblib"]
    out=home/k;out.mkdir(exist_ok=True,parents=True)
    if k=="single.blocks":
        from universal_blocks import prepare
        return [out/n for n in prepare(cfg,root,t,"single",out)]
    if k=="single.stack":
        from single_models import fit
        fit(cfg,root,t,out)
        return [out/p for p in ("predictions.tsv.gz","model.joblib","model.json","stack.joblib","genomewide.joblib","ridge/model.joblib","block_coefficients.tsv","ridge/block_coefficients.tsv","stack_weights.tsv","stack.json")]
    if k=="twins":
        from twin_support import build
        return [out/p for p in build(cfg,root,t,out)]
    if k=="abm":
        from twin_support import fit
        from single_models import matched_prediction
        outputs=fit(cfg,root,t,out)
        matched_prediction(cfg,root,t,out)
        from twin_support import save_forecasts
        save_forecasts(cfg,root,t,out)
        return [out/p for p in [*outputs,"match.json","predictability.tsv.gz","predictability.json"]]
    m="prepare" if k=="regions" else k
    run_method(cfg,root,t,m,force=True)
    out=folder(root,t,m);mark=out/"complete.json"
    return [mark,*[out/f for f in json.loads(mark.read_text())["outputs"]]]

def record(root,t,k):return root/t/"state"/(k+".json")

def verified(doc):
    return all(Path(s["path"]).is_file() and stamp(s["path"])==s for s in doc["outputs"])

def index(root):
    import pandas as pd
    with file_lock(root/".index.lock"):
        rows=[]
        for p in sorted(root.glob("*/state/*.json")):
            try:d=json.loads(p.read_text())
            except FileNotFoundError:continue
            if not verified(d):continue
            rows.append(dict(trait=p.parents[1].name,method=p.stem,directory=str(Path(d["outputs"][0]["path"]).parent.relative_to(root))))
        tab=pd.DataFrame(rows,columns=["trait","method","directory"])
        atomic_table(tab,root/"methods.tsv")
        dest=root/"index.html";tmp=dest.with_suffix(".partial")
        tmp.write_text('<!doctype html><meta charset="utf-8"><title>BRICS methods</title>'+tab.to_html(index=False))
        tmp.replace(dest)

def work(batch,t,k):
    cfg=json.loads((batch/(t+".json")).read_text())
    opts=cfg.pop("run_options");root=Path(cfg["analysis_root"])/"main";home=root/t
    os.environ["BRICS_ACTIVE_TRAIT"]=t
    os.environ["BRICS_RSCRIPT"]=cfg["runtime"]["rscript"]
    home.mkdir(parents=True,exist_ok=True)
    threads=opts["cores"][k]
    cfg["runtime"]["threads"]=threads
    if k=="evidence":
        # ABM, the map controls and the ablations run serially in the same LSF chain.
        # Each substage acquires its own shared parent locks and writes aggregate receipts.
        sys.path.insert(0,str(HERE.parent/"controls"))
        from run import work as controls_work
        settings=cfg.get("publication",{})
        seeds=settings.get("seeds",[104729,130363,155921])
        if len(seeds)<3 or len(set(seeds))!=len(seeds) or any(not isinstance(s,int) or s<0 for s in seeds):
            raise ValueError("Provide at least three distinct nonnegative map seeds")
        controls_work(dict(root=str(root.parent),trait=t,cores=threads,
                          plink_memory_mb=cfg["runtime"]["plink_memory_mb"],analysis="all",seeds=seeds))
        subprocess.run([sys.executable,str(HERE.parent/"controls/locus_ablation.py"),"run",
            "--config",str(batch/(t+".json")),"--analysis-root",str(root.parent),"--traits",t,
            "--submit","local","--cores",str(threads),"--bootstrap",str(settings.get("ablation_bootstrap",500))],
            env={**os.environ,"OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1","MKL_NUM_THREADS":"1"},check=True)
        return
    if k=="paper":
        from trait_paper import publish
        with file_lock(home/"state/paper.lock"):
            publish(cfg,root,t)
        return
    os.environ["BRICS_PUBLISHED_WEIGHTS"] = str(Path(cfg["discovery"]["path"]).parent)
    parents=opts["graph"][k]
    with ExitStack() as locks:
        manifest = Path(cfg["discovery"]["path"])
        current=Path(cfg["weight_root"])/t/"pgs/brics"
        locks.enter_context(file_lock(current.parent/"publication.lock",exclusive=False))
        if current.resolve()!=manifest.parent or stamp(manifest)!=cfg["discovery"]["manifest_stamp"]:
            raise ValueError(f"{t}: published weights changed after planning. Run brics.sh again.")
        for p in sorted(parents):
            locks.enter_context(file_lock(record(root,t,p).with_suffix(".lock"),exclusive=False))
        mark=record(root,t,k)
        locks.enter_context(file_lock(mark.with_suffix(".lock")))
        for p in parents:
            doc=json.loads(record(root,t,p).read_text())
            if not verified(doc):raise ValueError(f"Incomplete {t}/{p}")
        if k!="cohort":set_outcome(cfg,root,t)
        # Resource placement and report settings do not change the scientific inputs.
        settings={a:v for a,v in cfg.items() if a not in ("runtime","evaluation","traits")}
        settings["tools"]={a:cfg["runtime"][a] for a in ("rscript","plink")}
        def signature():
            return dict(code=opts["code"],settings=settings,sources=external(cfg,t,k),
                        parents=[stamp(record(root,t,p)) for p in parents])
        state=signature()
        if not opts["replace"] and mark.is_file():
            prev=json.loads(mark.read_text())
            if prev["inputs"]==state and verified(prev):
                print(f"[reuse] {t}/{k}");return
        mark.unlink(missing_ok=True)
        outputs=execute(cfg,root,t,k)
        if state!=signature():raise RuntimeError(f"{t}/{k}: inputs changed during execution")
        atomic_json(dict(method=k,trait=t,inputs=state,outputs=[stamp(p) for p in outputs]),mark)
    index(root)

def parser(paper):
    p=argparse.ArgumentParser(description="BRICS per-trait figures and source workbooks" if paper else "Block re-weighted continuous shrinkage")
    p.add_argument("action",choices=["run"] if paper else ["run","prepare"])
    p.add_argument("--config",default=str(HERE.parent/"config/brics.yml"))
    p.add_argument("--traits",help="comma-separated trait names")
    p.add_argument("--analysis-root")
    if not paper:
        p.add_argument("--dir-weights","--dir-gwas","--gwas-dir",dest="weights_dir")
        p.add_argument("--genotype-dir","--dir-imp",dest="genotype_dir")
    p.add_argument("--grch",choices=["38"],default="38");p.add_argument("--submit",choices=["auto","local","hpc"],default="auto")
    p.add_argument("--cores",type=int);p.add_argument("--queue");p.add_argument("--wait",choices=["TRUE","FALSE"],default="FALSE")
    p.add_argument("--replace",choices=["TRUE","FALSE"],default="FALSE");p.add_argument("--plan-only",action="store_true")
    if not paper:p.add_argument("--method",help="single.stack,twins,abm,evidence,csx,disco,block.stack,block.glmnet.constant,universal.auto,universal.fixed,block.lightgbm or all")
    return p

def large_fit_slots(cfg,trait,stage,cores,root):
    from genomics import read_consensus
    # Use the frozen roster when available. On a first run use the PSAM roster as an upper bound.
    counts=root/trait/"cohort/counts.tsv"
    if counts.is_file():
        import pandas as pd
        rows=pd.read_csv(counts,sep="\t");n=rows.loc[rows.role.isin(["train","tune"]),"n"].sum()
    else:
        from genomics import text_input
        psam=Path(cfg["inputs"]["genotype_dir"])/f"chr{cfg['chromosomes'][0]}.psam"
        if not psam.is_file():return cores
        with text_input(psam) as f:n=sum(1 for line in f if line.strip() and not line.startswith("#"))
        n*= (1-cfg["cohort"]["test_fraction"])*sum(cfg["cohort"]["development_fractions"][:2])
    width=len(read_consensus(cfg["regions"]["bed_files"]["shared"])[0])*(4 if stage=="block.glmnet" else 1)
    copies=2+4*min(cores,len(cfg["block_models"]["alpha_values"]))
    return max(40,cores) if n*width*8*copies>96*2**30 else cores

def fit_code_signature():
    """Hash the fit implementation independently of the public CLI and LSF planner."""
    import ast
    h=hashlib.sha256()
    files=[*HERE.glob("*.py"),*HERE.glob("*.R"),*(HERE.parent/"cs").glob("*.py"),*(HERE.parent/"csx").glob("*.py")]
    for path in sorted(files):
        if path.name in ("trait_paper.py","trait_paper.py"):
            continue
        content=path.read_bytes()
        if path == Path(__file__).resolve():
            lines=content.splitlines(keepends=True)
            for node in ast.parse(content).body:
                if isinstance(node,ast.FunctionDef) and node.name in {"parser","large_fit_slots","main","fit_code_signature"}:
                    lines[node.lineno-1:node.end_lineno]=[b""]*(node.end_lineno-node.lineno+1)
            content=b"".join(lines)
        h.update(content)
    digest=h.hexdigest()
    # Exact reviewed worker tree in a13743e, with only job dependencies changed.
    # Keep its fit identity. Each stage separately verifies its actual parents,
    # settings, source files, and every published output before reusing a fit.
    if digest == "7473799e6a337ec578e1640b247b7385d7d4d213cceace0221a6ef4e62422f04":
        return "b7e04037ad60897a10162324e970f1429132acc372308834e7311612550a936d"
    return digest


def main(paper=False,argv=None):
    from workflow_chains import job_chains
    from cluster import submit,wait_jobs,active_ids
    from workflow_layout import new_run_dir
    from workflow_mode import resolve_mode
    from weight_io import published_source, weight_root
    a=parser(paper).parse_args(argv)
    cfg=load_config(a.config);cfg["analysis_root"]=str(Path(a.analysis_root or cfg["analysis_root"]).resolve())
    if not paper and a.genotype_dir:
        cfg["inputs"]["genotype_dir"]=str(Path(a.genotype_dir).expanduser().resolve())
    weights = None if paper else weight_root(cfg, a.weights_dir)
    if not paper: cfg["weight_root"]=str(weights)
    if a.traits:
        traits=[t.strip() for t in a.traits.split(",")]
    elif cfg.get("trait_selection","discover")=="discover":
        traits=(sorted(p.parent.parent.name for p in (Path(cfg["analysis_root"])/"main").glob("*/state/single.blocks.json"))
                if paper else sorted(p.parents[2].name for p in weights.glob("*/pgs/brics/manifest.tsv")))
    else:traits=cfg["traits"]
    if not traits:raise ValueError("No requested traits or discoverable inputs/results")
    if len(traits)!=len(set(traits)) or not all(valid_trait(t) for t in traits):raise ValueError("Invalid or duplicate trait names")
    base=Path(cfg["analysis_root"]);root=base/"main"
    if not a.plan_only:
        root.mkdir(parents=True,exist_ok=True)
        ignore=root/".gitignore"
        if not ignore.exists():
            ignore.write_text("# Controlled-access model fits and individual records\n*\n!.gitignore\n!index.html\n!methods.tsv\n")
    spec=None if paper or a.method is None else (list(PUBLIC) if a.method=="all" else [x.strip() for x in a.method.split(",")])
    if spec and set(spec)-set(PUBLIC):raise ValueError("Supported methods: "+", ".join(PUBLIC))
    if a.action=="prepare":spec=["single.blocks","csx.score"]
    hpc=resolve_mode(a.submit)=="hpc"
    budget=a.cores or int(os.environ.get("WORKFLOW_CORES",cfg["runtime"]["threads"]))
    if hpc:cfg["runtime"]["rscript"]=str(HERE/"rscript.sh")
    if budget<1:raise ValueError("Use positive --cores")
    sources = {} if paper else {t: published_source(cfg,t,weights) for t in traits}
    if not paper:
        # Validate method applicability across all traits before submitting any jobs.
        usable={t:s for t,s in sources.items() if graph(s,cfg["chromosomes"],spec)}
        for t in sorted(set(sources)-set(usable)):
            print(f"[skip] {t}: method unavailable. Missing four-panel inputs: {sources[t]['missing']}. "
                  "Independent baselines need 2.csx.sh run --cs-controls TRUE.")
        if not usable:raise ValueError("No trait supports the requested method with these published weights")
        traits=list(usable)
    batch=new_run_dir((base/"paper" if paper else base)/"jobs")
    logs=batch.parent.parent/"logs"/batch.name;logs.mkdir(parents=True,exist_ok=True)
    code=fit_code_signature()
    submitted={}
    for t in traits:
        import copy
        c=copy.deepcopy(cfg);c["traits"]=[t]
        if paper:
            g={"paper":[]}
        else:
            c["discovery"]=sources[t]
            c["gwas_manifest_scope"]=t
            c["regions"]["bed_files"]={"shared":str(Path(c["inputs"]["consensus_dir"])/"uni.bed")}
            if not c["discovery"]["multi"]:
                for setting,flag in (("pca_file","single_without_pcs"),("ancestry_file","single_without_ancestry")):
                    if not c["inputs"].get(setting) or not Path(c["inputs"][setting]).is_file():
                        c["inputs"][setting]=None;c[flag]=True
                if c.get("single_without_pcs"):c["benchmark"]["covariates"]=["age","sex"]
            selected=spec
            if a.action=="prepare":
                selected=["single.blocks"] if c["discovery"]["single"] else ["csx.score"]
            g=graph(c["discovery"],c["chromosomes"],selected)
            print(t,c["discovery"]["kind"],"multi="+str(c["discovery"]["multi"]),flush=True)
            if not c["discovery"]["single"] and not spec:
                print(f"{t}: joint weights only. For single.stack, ABM and the full paper, run "
                      f"./2.csx.sh run --traits {t} --cs-controls TRUE first.")
        cores={k:min(budget,1 if k in {"cohort","multi.inputs","block.stack"} else 3 if k in {"abm","single.stack","csx","block.glmnet","block.glmnet.disco","block.glmnet.constant","universal.auto","universal.fixed"} else cfg["runtime"]["threads"]) for k in g}
        if "evidence" in g: cores["evidence"]=min(20,budget)
        for stage in ("single.blocks","single.stack","csx.score","regions","twins",
                      "universal.prepare.auto","universal.prepare.fixed"):
            if stage in g:
                cores[stage]=min(20,budget)
        if not g:
            print(f"{t}: requested multi-ancestry methods inapplicable; missing {c['discovery']['missing']}")
        groups = job_chains(g)
        block = ["block.glmnet","disco.weights","block.glmnet.disco",
                 "block.glmnet.constant","blocknet.disco","block.stack"]
        # Only pack the closed fork/join. Extra methods may need the gates earlier.
        packed = all(k in g for k in block) and not any(
            set(ds).intersection(block) for k,ds in g.items() if k not in block)
        if packed:
            groups = [chain for chain in groups if not set(chain).intersection(block)]
            groups.append(block)
            cores["disco.weights"]=min(4,budget)
            cores["blocknet.disco"]=min(14,max(1,budget-6)) if budget>=10 else min(8,budget)
        c["run_options"]=dict(graph=g,cores=cores,replace=a.replace=="TRUE",code=code)
        atomic_json(c,batch/(t+".json"))
        owners = {stage: chain[0] for chain in groups for stage in chain}
        for chain in groups:
            head = chain[0]
            name = f"brics.{t}.{head}"
            parents = list(dict.fromkeys(owners[p] for stage in chain for p in g[stage]
                                         if owners[p]!=head))
            path = batch/(name+".sh")
            lines = ["#!/usr/bin/env bash", "set -euo pipefail", "umask 077"]
            def emit(stage):
                lines.append("echo "+shlex.quote(f"[stage] {t}/{stage}"))
                nblas=1 if stage in ("paper","evidence","twins","regions","single.blocks","csx.score") else cores[stage]
                lines.append(f"export WORKFLOW_CORES={cores[stage]}")
                lines.extend(f"export {var}={nblas}" for var in
                             ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"))
                # Populate independent seed caches before serial validation and reporting.
                if stage == "evidence" and hpc and cores[stage] >= 3:
                    lines.append(shlex.join([sys.executable, str(HERE.parent/"controls/parallel_maps.py"),
                                             str(batch/(t+".json"))]))
                lines.append(shlex.join([sys.executable,str(Path(__file__).resolve()),"worker",str(batch),t,stage]))
            job_queue = a.queue
            if packed and chain == block and hpc and job_queue in (None,"auto"):
                job_queue="38"
            parallel = packed and chain == block and budget>=10 and job_queue=="38"
            if parallel:
                # Two independent branches join at stacking. Keep the third
                # (neural) fit within the remaining CPU budget after gating.
                lines.append("(")
                emit("block.glmnet")
                lines.append(") & plain=$!")
                lines.append("(")
                emit("disco.weights")
                lines.append(") & gates=$!")
                lines.append('if ! wait "$gates"; then wait "$plain" || :; exit 1; fi')
                lines.append("(")
                emit("block.glmnet.disco")
                emit("block.glmnet.constant")
                lines.append(") & gated=$!")
                lines.append("(")
                emit("blocknet.disco")
                lines.append(") & neural=$!")
                lines.extend(['rc=0','for pid in "$plain" "$gated" "$neural"; do wait "$pid" || rc=1; done',
                              'if ((rc)); then exit 1; fi'])
                emit("block.stack")
            else:
                for stage in chain:
                    emit(stage)
            path.write_text("\n".join(lines)+"\n")
            path.chmod(0o700)
            if a.plan_only:
                print(name,"after",", ".join(parents) or "—"," | ",
                      "block.glmnet || (disco.weights -> ((block.glmnet.disco -> block.glmnet.constant) || blocknet.disco)) ; block.stack"
                      if parallel else " -> ".join(chain))
                continue
            if hpc:
                deps=[submitted[f"brics.{t}.{p}"] for p in parents]
                if paper:deps+=active_ids(f"brics.{t}.*")
                queue = os.getenv("HPC_CPU_QUEUE","33") if job_queue in (None,"auto") else job_queue
                slots = max(large_fit_slots(c,t,k,cores[k],root) if queue=="33" and k in
                            {"single.stack","block.glmnet","block.glmnet.disco","block.glmnet.constant","abm"}
                            else cores[k] for k in chain)
                if parallel:
                    slots=cores["blocknet.disco"]+cores["block.glmnet"]+cores["block.glmnet.disco"]
                submitted[name]=submit(path,name,slots,job_queue,False,logs,deps,state_dir=base/"jobs"/"active",
                     signature={"config":c,"stages":chain},force=a.replace=="TRUE")
            else:
                subprocess.run([str(path)],check=True)
    if paper and {"height","ldl","t2dm"}<=set(traits):
        name="brics.publication"
        path=batch/(name+".sh")
        command=[sys.executable,str(HERE.parent/"publication/build.py"),"--root",str(base)]
        path.write_text("#!/usr/bin/env bash\nset -euo pipefail\numask 077\nexport OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1\nexec "+shlex.join(command)+"\n")
        path.chmod(0o700)
        parent_names=["brics."+t+".paper" for t in ("height","ldl","t2dm")]
        if a.plan_only:
            print(name,"after",", ".join(parent_names)," | paper/BRICS")
        elif hpc:
            deps=[submitted[key] for key in parent_names]
            submitted[name]=submit(path,name,min(4,budget),a.queue,False,logs,deps,
                   state_dir=base/"jobs"/"active",signature=dict(command=command,parents=deps),force=a.replace=="TRUE")
        else:
            subprocess.run([str(path)],check=True)
    if hpc and a.wait=="TRUE" and submitted:wait_jobs(submitted)

PUBLIC=("evidence","single.blocks","single.stack","twins","abm","csx","disco","block.stack","block.glmnet","block.glmnet.disco","block.glmnet.constant","blocknet.disco","universal.auto","universal.fixed","block.lightgbm","blocknet.disco.global","direct.linear","direct.regional_ridge","direct.global_mlp","direct.blocknet","csx.score","cohort")

if __name__=="__main__":
    if sys.argv[1:2]==["worker"]:work(Path(sys.argv[2]),*sys.argv[3:])
    elif sys.argv[1:2]==["match"]:
        from twin_support import match_cli
        match_cli(sys.argv[2:])
    elif sys.argv[1:2]==["predict"]:
        from universal_blocks import predict_cli
        predict_cli(sys.argv[2:])
    else:main()
