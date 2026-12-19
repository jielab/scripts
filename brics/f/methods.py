"""Producer manifests and the BRICS dependency graph. Completed scientific fits are independent."""
from pathlib import Path
import json

from core2 import atomic_json, read_table, stamp
from file_lock import file_lock
from output_layout import project_path,trait_path

RECEIPT_FORMAT = "brics-method-20261127"

PARENTS={
 "universal.prepare.auto":(), "universal.auto":("universal.prepare.auto",),
 "universal.prepare.fixed":(), "universal.fixed":("universal.prepare.fixed",),
 "prepare":(), "architecture":("prepare",),
 "block.glmnet":("prepare",), "block.lightgbm":("prepare",),
 "disco.weights":("prepare",),
 "block.glmnet.disco":("prepare","disco.weights"),"blocknet.disco":("prepare","disco.weights"),"blocknet.disco.global":("prepare","disco.weights"),
 "block.glmnet.constant":("prepare","disco.weights","block.glmnet.disco"),
 "block.stack":("block.glmnet","block.glmnet.disco","blocknet.disco"),
 "twins":("universal.prepare.auto",), "abm":("universal.prepare.auto","twins","universal.auto"),
 "direct.linear":("prepare",),"direct.global_mlp":("prepare",),
 "direct.blocknet":("prepare",),"direct.regional_ridge":("prepare",)}
DEEP={"blocknet.disco","blocknet.disco.global","direct.blocknet","direct.global_mlp"}
ALIASES={"block_models":["block.glmnet","block.lightgbm"],
         "direct_blocknet":["direct.blocknet","direct.linear"],"blocknet_ablation":["direct.global_mlp","direct.regional_ridge"]}

PUBLIC_METHODS = tuple(m for m in PARENTS if m not in {"prepare", "disco.weights"} and ".prepare." not in m)


def selection(value):
    if value is None or value.strip()=="all":
        return [m for m in PUBLIC_METHODS if m!="robustness"]
    names=[]
    for item in value.split(","):
        for name in ALIASES.get(item.strip(),[item.strip()]):
            if name not in PUBLIC_METHODS:
                raise ValueError(f"Unknown analysis method {name!r}. Choose from "+", ".join(PUBLIC_METHODS)+
                                 ". Use ./brics.paper.sh run to generate the report.")
            if name not in names:names.append(name)
    return names


def folder(root,trait,method):
    return trait_path(root,trait,"regions" if method=="prepare" else method)

def marker(root,trait,method):
    return folder(root,trait,method)/"complete.json"

def source_files(method):
    extra={
      "prepare":["genomics.py","consensus3.py","scoring_parallel.py","ancestry_regions.py"],
      "disco.weights":["disco_weights.py","disco2.py","benchmark2.py"],"architecture":["report2.py"], "twins":["twin_support.py","block_neighbors.py"],
      "abm":["twin_refit.py","twin_support.py","universal_blocks.py","block_models.py","block_glmnet.R","benchmark2.py"]}
    if method=="block.glmnet.constant":return [Path(__file__).with_name(f) for f in ("constant_gate.py","disco_blocks.py","block_models.py","block_glmnet.R","disco_weights.py")]
    if method=="block.stack":return [Path(__file__).with_name("block_stack.py")]
    files=extra.get(method,[])
    if method.startswith("direct."):files=["direct_blocknet.py","blocknet.py","blocknet_ablation.py"]
    if method.startswith("block.") or method.startswith("blocknet.disco"):files=["block_models.py","block_glmnet.R"]
    if method.endswith(".disco") or method.startswith("blocknet.disco"):files=files+["disco_blocks.py","blocknet.py"]
    return [Path(__file__).with_name(f) for f in files]

def contract(cfg,root,t,m):
    from driver2 import dependencies
    if m.startswith("universal."):
        from universal_blocks import inputs_for
        return inputs_for(cfg,root,t,m)
    if m=="prepare":return dependencies(cfg,root,"regions",t)
    sec=["cohort","benchmark"]
    if m.startswith("direct.") or m.startswith("blocknet.disco"):sec+=["direct_blocknet"]
    if m in DEEP:sec+=["block_deep"]
    if (m.endswith(".disco") or m.startswith("blocknet.disco")) and "disco_blocks" in cfg:sec+=["disco_blocks"]
    if m.startswith("block."):sec+=["block_models"]
    if m in ("abm","twins"):sec+=["twins"]
    if m=="abm":sec+=["block_models"]
    files=[project_path(root,"tmp/cohort/participants.tsv.gz"),project_path(root,f"tmp/cohort/{t}.development.tsv.gz")]
    if m not in {"twins","abm"}:files.append(trait_path(root,t,"baseline.predictions.tsv.gz"))
    files.extend(source_files(m))
    if m in {"block.stack","disco.weights","robustness"} or m.endswith(".disco") or m.startswith("blocknet.disco"):files+=[trait_path(root,t,"predictions.tsv.gz")]
    if m=="block.glmnet.constant":
        sec+=["disco_blocks"]
        files.extend([trait_path(root,t,"disco/model.joblib"),trait_path(root,t,"predictions.tsv.gz")])
    if m=="disco.weights":
        files.extend(trait_path(root,t,k) for k in ("disco/model.joblib","benchmark.json"))
    files.extend(marker(root,t,p) for p in PARENTS[m])
    return dict(**({"support_version":2} if m in ("abm","twins") else {}),method=m,settings={k:cfg[k] for k in sec},files=[stamp(p) for p in files])

def published(path):
    if not path.is_file():return None
    doc=json.loads(path.read_text())
    if doc.get("method") in ("abm","twins") and doc.get("inputs",{}).get("support_version") != 2:
        return None
    if doc.get("format") != RECEIPT_FORMAT:
        return None
    for f,record in doc["outputs"].items():
        target=path.parent/f
        if not target.is_file() or stamp(target)!=record:return None
    return doc

def run(cfg,root,t,m,force=False):
    from driver2 import execute,regional_inputs
    from types import SimpleNamespace
    out=folder(root,t,m);out.mkdir(parents=True,exist_ok=True)
    lock=project_path(root,f"tmp/locks/{t}.{m}.lock")
    mark=marker(root,t,m)
    from contextlib import ExitStack
    with ExitStack() as locks:
        for p in sorted(PARENTS[m]):
            locks.enter_context(file_lock(project_path(root,f"tmp/locks/{t}.{p}.lock"),exclusive=False))
            if not published(marker(root,t,p)):raise ValueError(f"Missing completed {t}/{p}")
        locks.enter_context(file_lock(lock))
        state=contract(cfg,root,t,m)
        old=published(mark)
        if old and old["inputs"]==state and not force:return
        mark.unlink(missing_ok=True)
        scorefile="predictions.tsv.gz"
        if m.startswith("universal."):
            from universal_blocks import fit, prepare
            mode=m.split(".")[-1]
            if ".prepare." in m:
                outputs=prepare(cfg,root,t,mode,out);scorefile=None
            else:
                outputs=fit(cfg,root,t,mode,out)
        elif m=="prepare":
            execute(cfg,root,"regions",t,SimpleNamespace(replace=force));scorefile=None
            outputs=["scores.npy","ids.tsv","features.tsv","metadata.json","region_counts.tsv","sum_check.tsv"]
        elif m=="architecture":
            from report2 import architecture
            architecture(cfg,root,t)
            (project_path(root,f"qc/{t}.regional_architecture.tsv")).replace(out/"architecture.tsv")
            outputs=["architecture.tsv"];scorefile=None
        elif m=="twins":
            from twin_support import build
            outputs=build(cfg,root,t,out);scorefile=None
        elif m=="abm":
            from twin_refit import fit
            outputs=fit(cfg,root,t,out)
        elif m.startswith("direct."):
            from direct_blocknet import fit
            fit(cfg,root,t,m);outputs=[scorefile,"model.json","model.joblib"]
            if m=="direct.blocknet":outputs.append("embedding.npy")
        elif m=="block.glmnet.constant":
            from constant_gate import fit
            outputs=fit(cfg,root,t,out)
        elif m=="block.stack":
            from block_stack import fit
            fit(cfg,root,t,out);scorefile="predictions.tsv.gz";outputs=[scorefile,"model.json"]
        elif m=="disco.weights":
            from disco_weights import fit
            fit(cfg,root,t,out);scorefile=None;outputs=["weights.tsv.gz","model.json"]
        elif m.endswith(".disco") or m.startswith("blocknet.disco"):
            from disco_blocks import fit
            fit(cfg,root,t,m,out);outputs=[scorefile,"model.json","model.joblib"]
        else:
            c=read_table(project_path(root,"tmp/cohort/participants.tsv.gz"));x,_=regional_inputs(root,t,c)
            common=(c,read_table(project_path(root,f"tmp/cohort/{t}.development.tsv.gz")),
                    read_table(trait_path(root,t,"baseline.predictions.tsv.gz")),x,
                    read_table(trait_path(root,t,"regions/features.tsv")),out)
            kw=dict(trait=t,seed=cfg["cohort"]["seed"],threads=cfg["runtime"]["threads"])
            from block_models import fit_block_models
            opt=dict(cfg["block_models"],glmnet=m=="block.glmnet",lightgbm=m=="block.lightgbm")
            fit_block_models(*common,config=opt,rscript=cfg["runtime"]["rscript"],**kw)
            outputs=[scorefile,"model.json"]
        if state!=contract(cfg,root,t,m):raise RuntimeError(f"{t}/{m}: upstream inputs changed during fit")
        atomic_json(dict(format=RECEIPT_FORMAT,method=m,trait=t,predictions=scorefile,inputs=state,
                         outputs={f:stamp(out/f) for f in outputs}),mark)

