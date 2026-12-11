"""Evaluate a frozen trait on its own untouched TEST rows and publish aggregate figure data."""
import json
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import numpy as np
import pandas as pd

from core2 import aligned,atomic_json,atomic_table,read_table,stamp
from file_lock import file_lock
from methods_report import evaluate_method,read_scores
from trait_context import set_outcome,is_binary

def collect(cfg,root,t):
    from benchmark2 import CalibratedModel
    from twin_evaluation import evaluate
    home=root/t
    cdir=home/"cohort"
    d=read_table(cdir/"participants.tsv.gz");dev=aligned(read_table(cdir/f"{t}.development.tsv.gz"),d.id,allow_missing=True)
    test=d.role.eq("test");cal=d.role.eq("calibration");train=d.role.eq("train") & dev.y.notna()
    if dev.y[test].notna().any():raise ValueError("TEST outcomes in development")
    te=d.loc[test].reset_index(drop=True)
    yy=aligned(read_table(cdir/f"_private/{t}.test.tsv.gz"),te.id).y.to_numpy(float)
    if np.isinf(yy).any() or not np.isfinite(yy).any():raise ValueError("No usable TEST outcomes")
    binary=is_binary(t)
    if binary and not np.isin(yy[np.isfinite(yy)],[0,1]).all():raise ValueError("Invalid binary TEST outcomes")
    y=dev.y.to_numpy(float)
    covnames=cfg["benchmark"]["covariates"]
    sources={};meta={}
    def add(folder,names,rel="predictions.tsv.gz"):
        path=home/folder/rel
        for n in names:sources[n]=(folder,path,n+".prediction")
    add("single.stack",["single.genomewide","single.global","single.regional","single.ridge","single.stack"])
    add("abm",["abm.trim","abm.random","abm.match.raw","abm.match"])
    if cfg["discovery"]["multi"]:
        add("",["csx.population","covariate"],"baseline.predictions.tsv.gz")
        add("",["disco"])
        for n in ["block.stack","block.glmnet","block.glmnet.disco","blocknet.disco","block.glmnet.constant"]:add(n,[n])
        for n in cfg.get("ready_optional",[]):
            add(n,[n]+(["universal.global."+n.split(".")[-1]] if n.startswith("universal.") else []))
    else:
        mdl=CalibratedModel(covnames,"binary" if binary else "continuous",1.).fit(d[train],y[train])
        meta["covariate_prediction"]=mdl.predict(d)
    preds={}
    for path in {p for _,p,_ in sources.values()}:
        names=[n for n in sources if sources[n][1]==path]
        a=read_scores(path,[sources[n][2] for n in names],d.id)
        for n in names:preds[n]=a[sources[n][2]].to_numpy(float)
    if not cfg["discovery"]["multi"]:preds["covariate"]=meta["covariate_prediction"]
    if binary and any(((v<0)|(v>1)).any() for v in preds.values()):raise ValueError("Invalid frozen probability")
    comparisons={"single.stack":["single.genomewide","single.global","single.regional"],
        "single.regional":["single.global"],"universal.auto":["universal.global.auto","disco","csx.population"],
        "universal.fixed":["universal.global.fixed"],"block.stack":["csx.population","disco"],
        "block.glmnet.disco":["block.glmnet.constant","disco"],
        "abm.match":["single.regional","single.stack","abm.match.raw"],"abm.match.raw":["single.global"],
        "abm.trim":["single.regional","abm.random"]}
    perf=[];contrast=[];curves=[]
    for name,p in preds.items():
        refs={n:preds[n][test] for n in comparisons.get(name,[]) if n in preds}
        a,b,c=evaluate_method(t,name,yy,p[test],p[cal],te,d.ancestry[cal].to_numpy(),refs,preds["covariate"][test],cfg)
        perf.append(a);contrast.append(b);curves.append(c)
    policies,errors,cuts=evaluate(cfg,root,t,home/"twins",sources)
    def table(p):return pd.read_csv(home/p,sep="\t")
    audit=json.loads((home/"twins/model.json").read_text())
    density=table("single.blocks/atlas.tsv")
    base=dict(performance=pd.concat(perf,ignore_index=True),contrasts=pd.concat(contrast,ignore_index=True),
        curves=pd.concat(curves,ignore_index=True),policies=policies,error=errors,cutoffs=cuts,atlas=density,
        coverage=table("twins/coverage.tsv"),stack_weights=table("single.stack/stack_weights.tsv"),
        coefficients=table("single.stack/block_coefficients.tsv"),ridge=table("single.stack/ridge/block_coefficients.tsv"),
        sums=table("single.blocks/sum_check.tsv"),counts=table("single.blocks/region_counts.tsv"),
        match=pd.DataFrame([json.loads((home/"abm/match.json").read_text())]),
        geometry=pd.DataFrame([{key:audit[key] for key in ("radius","radius_k","cutoff","donor_n","retained_donors","blocks","active_blocks","excluded_fraction","signal_fraction")}]))
    if cfg["discovery"]["multi"]:
        base["meta_atlas"]=table("universal.prepare.auto/atlas.tsv")
        base["gate_coefficients"]=table("block.glmnet.constant/regional_coefficients.tsv")
        base["channel_slopes"]=table("block.glmnet.constant/channel_slopes.tsv")
        weights=json.loads((home/"block.stack/model.json").read_text())["weights"]
        base["multi_weights"]=pd.DataFrame(dict(component=list(weights),weight=list(weights.values())))
    return base

def publish(cfg,root,t):
    from brics_driver import record,verified
    from trait_figures import draw
    core=["single.blocks","single.stack","twins","abm"]
    home=root/t;initial=record(root,t,"single.blocks")
    if not initial.is_file():raise ValueError(f"{t}: run brics.sh run --traits {t} first")
    frozen=json.loads(initial.read_text())["inputs"]["settings"]
    frozen.update(runtime=cfg["runtime"],evaluation=cfg["evaluation"])
    m=frozen["discovery"]["multi"]
    need=core+(["block.stack","block.glmnet.constant","disco","csx","universal.auto"] if m else [])
    folder=root.parent/"paper"/t;folder.mkdir(parents=True,exist_ok=True)
    with ExitStack() as locks:
        visited=set()
        def verify(k):
            if k in visited:return
            path=record(root,t,k)
            locks.enter_context(file_lock(path.with_suffix(".lock"),exclusive=False))
            if not path.exists():raise ValueError(f"Missing {t}/{k}. Run the default analysis for this trait before paper.")
            doc=json.loads(path.read_text())
            for par in doc["inputs"]["parents"]:verify(Path(par["path"]).stem)
            if not verified(doc) or any(stamp(p["path"])!=p for p in doc["inputs"]["parents"]):
                raise ValueError(f"Stale fit {t}/{k}. Resume brics.sh run before paper.")
            visited.add(k)
        # Lock child first for reading; workers also take shared locks on parents.
        for k in need:verify(k)
        available=[]
        if m:
            for k in ("universal.auto","universal.fixed","block.lightgbm","blocknet.disco.global","direct.linear","direct.regional_ridge","direct.global_mlp","direct.blocknet"):
                if record(root,t,k).is_file():
                    # An old sensitivity run should not invalidate the primary report.
                    try:verify(k)
                    except (FileNotFoundError,ValueError):continue
                    available.append(k)
        frozen["ready_optional"]=available
        kind=set_outcome(frozen,root,t)
        data=collect(frozen,root,t)
        meta=dict(trait=t,outcome=kind,single_source=frozen["discovery"]["path"],
            single_source_type=frozen["discovery"]["kind"],discovery_population=frozen["discovery"].get("population_label",frozen["discovery"]["population"]),
            multi=m,missing_channels=", ".join(frozen["discovery"]["missing"]),
            validation=frozen["cohort"]["validation_status"],bootstrap=frozen["evaluation"]["bootstrap"])
        with TemporaryDirectory(dir=folder) as tmp:
            draw(Path(tmp),meta,data)
            files=sorted(Path(tmp).iterdir())
            # The index is the last file published after all eight pairs pass validation.
            manifest=folder/"index.tsv";manifest.unlink(missing_ok=True)
            for p in files:os.replace(p,folder/p.name)
            atomic_table(pd.DataFrame([dict(figure=p.stem,png=p.name,workbook=p.stem+".out.xlsx") for p in files if p.suffix==".png"]),manifest)
