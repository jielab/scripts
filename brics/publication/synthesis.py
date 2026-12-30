"""Cross-trait paired analyses on existing frozen BRiCS fits. Writes aggregates only."""
from contextlib import ExitStack
import json
import hashlib
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
PROJECT=HERE.parent
sys.path[:0]=[str(PROJECT/"f"),str(PROJECT/"controls"),str(PROJECT.parent/"0f")]
import numpy as np
import pandas as pd
from scipy.special import ndtr
from core2 import aligned,atomic_table,atomic_json,check_roles,identified,read_table,stamp,set_outcome
from evaluate2 import metrics
from file_lock import file_lock
from output_layout import disco_home
from predictability import auc_influence
from weight_io import current_catalog
from weight_version import equivalent_code

ORIGINAL=("height","ldl","t2dm")
PAIRS=[
    ("csx_regional","block.glmnet","csx.population"),
    ("stack_csx","block.stack","csx.population"),
    ("stack_disco","block.stack","disco"),
    ("stack_plain","block.stack","block.glmnet"),
    ("stack_no_nn","block.stack","stack.no_nn"),
    ("neural_regional","blocknet.disco","blocknet.disco.global"),
    ("neural_raw","net.raw","net.global.raw"),
    ("smooth_regional","block.glmnet.disco","smooth.offset"),
    ("disco_regional","block.glmnet.disco","disco"),
    ("gates","block.glmnet.disco","block.glmnet.constant"),
    ("meta_csx","universal.auto","csx.population"),
    ("single_stack","single.stack","single.global"),
    ("single_ridge","single.regional","single.ridge")]


def score(y,p,binary):
    if binary:return auc_influence(y==1,p)
    n=len(y)
    v=y.var()
    err=(y-p)**2
    m=err.mean()
    return 1-m/v, (m-err)/(n*v)+m*((y-y.mean())**2-v)/(n*v*v)


def paired(y,groups,binary,preds,pairs,trait,group):
    """Paired family sandwich inference. Missing classes never count as zero AUROC."""
    n=len(y)
    if not n:return [],[]
    g,ids=pd.factorize(groups)
    if (g<0).any(): raise ValueError("Missing family")
    nc=int(y.sum()) if binary else np.nan
    common=dict(trait=trait,group=group,metric="AUROC" if binary else "predictive_R2",
                n=n,n_cases=nc,families=len(ids))
    rows=[];stats={};perf=[]
    valid=y.var()>0
    for name,p in preds.items():
        if not np.isfinite(p).all() or (binary and ((p<0)|(p>1)).any()):
            raise ValueError(f"{trait}/{name}: invalid prediction")
        if valid:
            val,inf=score(y,p,binary)
            stats[name]=(val,np.bincount(g,weights=inf,minlength=len(ids)))
        else:stats[name]=(np.nan,np.zeros(len(ids)))
        m=metrics(y,p,binary,fit_calibration=valid)
        perf.append(dict(**common,model=name,value=stats[name][0],loss=m["primary_loss"],
                         AP=m.get("auprc"),calibration_slope=m.get("calibration_slope"),
                         mean_error=m["mean_prediction_minus_outcome"]))
    for family,a,b in pairs:
        if a not in stats or b not in stats:continue
        x,ix=stats[a];z,iz=stats[b]
        d=x-z;f=len(ids)
        se=float(np.linalg.norm(ix-iz)*np.sqrt(f/(f-1))) if f>1 and valid else np.nan
        low=d-1.95996398454*se;high=d+1.95996398454*se
        flag=("no_variation" if not valid else "sparse" if binary and min(nc,n-nc)<20 else
              "few_families" if f<2 else "identical" if se==0 and abs(d)<1e-14 else
              "zero_se" if se==0 else "ok")
        pv=(2*ndtr(-abs(d/se)) if flag=="ok" else 1. if flag=="identical" else np.nan)
        rows.append(dict(**common,family=family,model=a,reference=b,model_value=x,reference_value=z,
                         gain=d,se=se,low=low,high=high,p=pv,status=flag,
                         loss_difference=np.mean((y-preds[a])**2-(y-preds[b])**2)))
    return perf,rows


def read_fit(base,t,locks,require_nn=False,four=False):
    root=base/"main";home=root/t
    checked={}
    def verify(k):
        if k in checked:return checked[k]
        path=home/"state"/(k+".json")
        locks.enter_context(file_lock(path.with_suffix(".lock"),exclusive=False))
        doc=json.loads(path.read_text())
        if doc.get("trait")!=t or doc.get("method")!=k or not doc["outputs"]:
            raise ValueError(f"Unexpected {path}")
        for par in doc["inputs"]["parents"]:
            if (home/"state"/Path(par["path"]).name).resolve()!=Path(par["path"]):raise ValueError(f"Wrong parent of {path}")
            verify(Path(par["path"]).stem)
        if any(stamp(s["path"])!=s for s in doc["inputs"]["parents"]+doc["outputs"]):
            raise ValueError(f"{path}: changed fit. Resume this stage before synthesis.")
        checked[k]=doc
        return doc
    cfg=verify("cohort")["inputs"]["settings"]
    d=cfg["discovery"]
    j=Path(d["path"])
    if stamp(j)!=d["manifest_stamp"] or current_catalog(cfg["weight_root"],t).resolve()!=j.parent:
        raise ValueError(f"{t}: current weight release differs from fitted release")
    receipt=json.loads((j.parent/"posterior.json").read_text())
    posterior=receipt["signature"]
    if posterior["source"]["labels"]!=d["labels"]:raise ValueError(f"{t}: inconsistent panel labels")
    if not d["multi"] and not d["single"]:raise ValueError(f"{t}: no applicable score")
    binary=set_outcome(cfg,root,t)=="binary"
    co=identified(read_table(home/"cohort/participants.tsv.gz"))
    check_roles(co)
    test=co.role.eq("test").to_numpy()
    cal=co.role.eq("calibration").to_numpy()
    dev=aligned(read_table(home/"cohort"/(t+".development.tsv.gz")),co.id,allow_missing=True).y.to_numpy(float)
    if np.isfinite(dev[test]).any() or np.isinf(dev).any():raise ValueError("TEST labels in development")
    # Private, in-memory fingerprint. Compare split membership, training labels and predictors
    # even if two analyses happened to have the same TEST rows. Never publish participant hashes.
    roster_key=None
    if t in ORIGINAL:
        fields=sorted(set(co)&({"id","role","group_id","ancestry","age","sex"}|{f"PC{i}" for i in range(1,21)}))
        keys=pd.util.hash_pandas_object(co[fields].assign(y=dev),index=False).to_numpy()
        roster_key=hashlib.sha256(np.sort(keys).tobytes()).digest()
    pred={};status="not_applicable";reason="";stack=[];architecture=[]
    def add(k,names,filename="predictions.tsv.gz",folder=None):
        doc=verify(k);path=(folder or home/k)/filename
        tracked=doc["inputs"]["sources"] if k=="comparator.check" else doc["outputs"]
        if stamp(path) not in tracked:raise ValueError(f"Untracked predictions: {path}")
        if doc["inputs"]["settings"]["discovery"]!=d:raise ValueError(f"{t}/{k}: inconsistent weights")
        fields=names if isinstance(names,dict) else {a:a+".prediction" for a in names}
        df=aligned(read_table(path,["id",*fields.values()]),co.id)
        for key,col in fields.items():
            pred[key]=df[col].to_numpy(float)
            if not np.isfinite(pred[key]).all(): raise ValueError(f"{t}: missing {key} scores")
    def architecture_of(k,source):
        path=home/k/"block_coefficients.tsv"
        if stamp(path) not in verify(k)["outputs"]: raise ValueError(f"Untracked coefficients: {path}")
        a=pd.read_csv(path,sep="\t")
        if not np.isclose(a.variance_share.sum(),1) or a.block_id.duplicated().any():raise ValueError(path)
        v=a.variance_share.nlargest(10)
        z=(a.score_sd*a.correction_coef_per_score_unit)**2
        architecture.append(dict(trait=t,source=source,n_blocks=len(a),active=int(a.score_sd.gt(0).sum()),
            lead=a.block_id.loc[v.index[0]],top1=v.iloc[0],top10=v.sum(),effective_blocks=1/(a.variance_share**2).sum(),
            squared_correction_top10=z[v.index].sum()/z.sum() if z.sum()>0 else np.nan,
            top10_overlap=len(set(v.index)&set(z[z>0].nlargest(10).index)) if z.sum()>0 else np.nan))
    if d.get("single"):
        add("single.stack",["single.global","single.regional","single.stack","single.ridge","single.genomewide"])
        architecture_of("single.stack","single")
    if d["multi"]:
        add("universal.auto",["universal.global.auto","universal.auto"])
        architecture_of("universal.auto","meta")
        add("csx",["csx.population","csx.auto","covariate"],"baseline.predictions.tsv.gz",home)
        add("block.glmnet",["block.glmnet"])
        from disco_input import checked_result
        folder=disco_home(root,t)
        m=checked_result(root,t,d)
        status=m["status"];reason=m.get("reason","")
        if status=="complete":
            add("comparator.check",["disco"],folder=folder)
            for k in ("block.glmnet.constant","block.stack"):add(k,[k])
            add("block.glmnet.disco",{"block.glmnet.disco":"block.glmnet.disco.prediction",
                "smooth.offset":"block.glmnet.disco.offset.prediction","mixed.raw":"block.glmnet.disco.unblended"})
            add("blocknet.disco",{"blocknet.disco":"blocknet.disco.prediction","net.raw":"blocknet.disco.unblended"})
            if require_nn or (home/"state/blocknet.disco.global.json").is_file():
                add("blocknet.disco.global",{"blocknet.disco.global":"blocknet.disco.global.prediction",
                    "net.global.raw":"blocknet.disco.global.unblended"})
            # Re-estimate only the simplex coefficients on the original CAL, without the neural component.
            from single_models import simplex_weights
            names=["disco","block.glmnet","mixed.raw"]
            x=np.column_stack([pred[name] for name in names])
            fit=cal & np.isfinite(dev)
            if fit.sum()<2:raise ValueError("Empty CAL")
            w=simplex_weights(x[fit],dev[fit])
            pred["stack.no_nn"]=x@w
            original=json.loads((home/"block.stack/model.json").read_text())["weights"]
            full=np.array([original[n] for n in ("disco","block.glmnet","block.glmnet.disco","blocknet.disco")])
            if not np.allclose(np.column_stack([x,pred["net.raw"]])@full,pred["block.stack"],atol=1e-6,rtol=1e-6):
                raise ValueError(f"{t}: saved stack does not reconstruct")
            for label,weights in [("full",full),("without_nn",w)]:
                for name,weight in zip(names+["net.raw"],weights):
                    stack.append(dict(trait=t,stack=label,component=name,weight=weight))
    # Only after fitting all optional development-only blends may TEST outcomes be read.
    tr=co.loc[test].reset_index(drop=True)
    y=aligned(read_table(home/"cohort/_private"/(t+".test.tsv.gz")),tr.id).y.to_numpy(float)
    if not np.isfinite(y).any() or np.isinf(y).any() or (binary and not np.isin(y[np.isfinite(y)],[0,1]).all()):
        raise ValueError(f"{t}: invalid TEST outcomes")
    primary=(("universal.auto","universal.global.auto") if d["multi"] else ("single.regional","single.global"))
    pairs=[("matched",*primary),*PAIRS]
    if four:pairs.append(("independent_EUR","single.regional","single.global"))
    info=dict(trait=t,panels=",".join(d["labels"].values()),disco_status=status,reason=reason,
              validation=cfg["cohort"]["validation_status"],weight_release=receipt.get("publication",str(j.stat().st_mtime_ns)),
              neural_global="net.global.raw" in pred,endpoint=json.loads((home/"cohort/cohort.json").read_text()).get("phenotype_definitions",{}).get(t,{}))
    return dict(info=info,roster=tr,y=y,pred={k:v[test] for k,v in pred.items()},pairs=pairs,
                binary=binary,architecture=architecture,stack=stack,posterior=posterior,cfg=cfg,roster_key=roster_key)


def evaluate_fit(t,fit):
    tr=fit["roster"];y=fit["y"]
    groups={"ALL":np.isfinite(y)}
    for group in sorted(tr.ancestry.unique()):groups[group]=tr.ancestry.eq(group).to_numpy() & np.isfinite(y)
    if t=="ca_breast":
        sex=pd.to_numeric(tr.sex,errors="raise")
        if not sex.isin([0,1]).all(): raise ValueError("Check YGB sex coding")
        groups["female_only"]=sex.eq(0).to_numpy() & np.isfinite(y)
    perf=[];contrasts=[]
    for group,keep in groups.items():
        a,b=paired(y[keep],tr.group_id.to_numpy()[keep],fit["binary"],
                   {k:p[keep] for k,p in fit["pred"].items()},fit["pairs"],t,group)
        perf.extend(a);contrasts.extend(b)
    return perf,contrasts


def four_pairs(t,main,control):
    """Pair actual participant IDs, labels, families and fitted four/five-panel predictions."""
    four=control["posterior"];five=main["posterior"]
    fixed={"EUR","AFR","EAS","SAS"}
    if set(four["source"]["channels"])!=fixed or set(five["source"]["channels"])!=fixed|{"AMR"}:
        raise ValueError(f"{t}: expected four panels versus the same four plus AMR/HIS")
    if any(four["source"]["channels"][p]!=five["source"]["channels"][p] for p in fixed):
        raise ValueError(f"{t}: different shared GWAS inputs")
    if main.get("roster_key")!=control.get("roster_key") or main["binary"]!=control["binary"]:
        raise ValueError(f"{t}: different development labels, roster, covariates or splits")
    if main.get("info",{}).get("endpoint")!=control.get("info",{}).get("endpoint"):
        raise ValueError(f"{t}: different phenotype definitions")
    def common_files(s):
        shared={str(Path(s["source"]["channels"][label]).resolve()) for label in fixed}
        return {f["path"]:f for f in s.get("files",[]) if f["path"] in shared}
    if common_files(four)!=common_files(five) or len(common_files(four))!=4:
        raise ValueError(f"{t}: shared GWAS file versions do not match")
    def inputs(s):
        return {k:v for k,v in s["inference"].items() if k not in ("cs_controls","panels","jobs","blas_threads")}
    if (inputs(four)!=inputs(five) or not equivalent_code(four,five) or any(four.get(k)!=five.get(k) for k in
          ("genotype_dir","input_phi","chromosomes","ld_reference","rsid_map"))):
        raise ValueError(f"{t}: discovery settings differ")
    for key in ("benchmark","block_models","cohort","disco","regions","scoring","direct_blocknet","disco_blocks","block_deep"):
        if main["cfg"].get(key)!=control["cfg"].get(key):raise ValueError(f"{t}: unequal {key}")
    tr=main["roster"];ct=control["roster"]
    order=pd.Index(ct.id).get_indexer(tr.id)
    if len(tr)!=len(ct) or (order<0).any() or not tr[["id","group_id","ancestry"]].equals(ct.iloc[order][["id","group_id","ancestry"]].reset_index(drop=True)):
        raise ValueError(f"{t}: TEST rosters do not match")
    y=main["y"]
    if not np.array_equal(y,control["y"][order],equal_nan=True): raise ValueError("Mismatched TEST labels")
    preds={};pairs=[]
    for key in ("csx.population","block.glmnet","disco","block.stack","universal.global.auto","universal.auto"):
        if key not in main["pred"] or key not in control["pred"]:continue
        preds["four."+key]=control["pred"][key][order];preds["five."+key]=main["pred"][key]
        pairs.append(("panel_"+key,"five."+key,"four."+key))
    return evaluate_fit(t,dict(main,pred=preds,pairs=pairs))[1]


def ablation(base,t,fit,required):
    multi=fit["cfg"]["discovery"]["multi"]
    name="meta_auto" if multi else "train_ranked"
    stage="universal.auto" if multi else "single.stack"
    path=base/"locus_ablation"/t
    with file_lock(base/"main"/t/"locus_ablation/run.lock",exclusive=False):
        for sub in (name+"_core",name):
            out=path/sub
            if not (out/"index.json").is_file():continue
            m=json.loads((out/"index.json").read_text())
            if m.get("stack_state")!=stamp(base/"main"/t/"state"/(stage+".json")):continue
            if not (out/"prediction_contrasts.tsv").is_file():continue
            table=pd.read_csv(out/"prediction_contrasts.tsv",sep="\t")
            if not table.trait.eq(t).all() or table.duplicated(["ancestry","scenario"]).any():
                raise ValueError(f"Invalid ablation: {t}")
            whole=table.loc[table.ancestry.eq("ALL")].set_index("scenario")
            if not {"intact","correct_top10","correct_rest","drop_top10","adjust_pc20"}<=set(whole.index):
                if required:continue
            intact=whole.loc["intact"]
            _,model,ref=fit["pairs"][0]
            ok=np.isfinite(fit["y"])
            for key,value in [(model,intact.regional_value),(ref,intact.global_value)]:
                check=score(fit["y"][ok],fit["pred"][key][ok],fit["binary"])[0]
                if not np.isclose(check,value,atol=1e-9,rtol=1e-8):raise ValueError(f"{t}: unmatched intact fit")
            table["source"]=stage
            table["retained_fraction"]=np.nan
            if intact.low>0 and intact.gain>0:
                keep=table.ancestry.eq("ALL") & table.scenario.str.startswith("correct_")
                table.loc[keep,"retained_fraction"]=table.loc[keep,"gain"]/intact.gain
            return table
    if required:raise ValueError(f"{t}: missing matched ablations. Run ./brics.sh run --traits {t}")
    return None


def plot(table,out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator
    def panels(rows,families,filename):
        fig,axes=plt.subplots(2,len(families),squeeze=False,figsize=(5.3*len(families),9.1),
                gridspec_kw={"height_ratios":[1,3]},layout="constrained")
        for i,(metric,lab) in enumerate([("predictive_R2","Change in predictive R²"),("AUROC","Change in AUROC")]):
            for j,(family,title) in enumerate(families):
                ax=axes[i,j]
                if not i:ax.set_title(title,loc="left",fontsize=12,weight="bold",pad=12)
                ax.axvline(0,color="#9aaeb7",lw=1,zorder=0)
                a=rows.loc[(rows.family==family)&(rows.metric==metric)].sort_values("trait")
                for y,row in enumerate(a.itertuples()):
                    color="#136d68" if getattr(row,"low",0)>0 else "#465f80"
                    if getattr(row,"status","ok")=="sparse":color="#a76023"
                    if np.isfinite(row.low+row.high):ax.plot([row.low,row.high],[y,y],lw=1.5,color=color)
                    if np.isfinite(row.gain):ax.scatter(row.gain,y,color=color,s=31,zorder=3)
                if a.empty:ax.text(.5,.5,"No applicable fits",ha="center",transform=ax.transAxes)
                ax.set_yticks(range(len(a)),a.trait)
                ax.set_ylim(max(len(a)-.4,.6),-.6)
                ax.spines[["right","top","left"]].set_visible(False)
                ax.tick_params(axis="y",length=0)
                ax.xaxis.set_major_locator(MaxNLocator(5))
                ax.set_xlabel(lab)
        for ext in (".pdf",".png"):fig.savefig(out/(filename+ext),dpi=250,bbox_inches="tight")
        plt.close(fig)
    pooled=table.loc[table.group.eq("ALL")]
    panels(pooled,[("matched","A    Same SNP weights"),("csx_regional","B    Regional vs PRS-CSx"),
                   ("stack_csx","C    Ensemble vs PRS-CSx")],"Fig1_paired")
    if (pooled.family=="stack_disco").any():
        panels(pooled,[("stack_disco","A    Ensemble vs DiscoDivas"),("smooth_regional","B    Regional vs smooth offset"),
                       ("stack_no_nn","C    Adding the neural predictor")],"Fig2_components")


def run(base,traits,out):
    perf=[];paired_rows=[];architecture=[];stack=[];refits=[];reports=[];four_rows=[]
    four=base/"cache/four"
    for t in traits:
        print(f"[synthesis] {t}",flush=True)
        with ExitStack() as locks:
            f=read_fit(base,t,locks)
            state=dict(f["info"])
            state["endpoint"]=json.dumps(state["endpoint"],ensure_ascii=False,sort_keys=True)
            arch=f["architecture"]
            architecture.extend(arch);stack.extend(f["stack"])
            perf0,q=evaluate_fit(t,f)
            perf.extend(perf0);paired_rows.extend(q)
            ab=ablation(base,t,f,False)
            state["ablation"]="available" if ab is not None else "missing_or_stale"
            if ab is not None:refits.append(ab)
            reports.append(state)
            state["panel_control"]="not_applicable"
            if t in ORIGINAL and set(f["posterior"]["source"]["channels"])=={"EUR","AFR","EAS","SAS","AMR"}:
                status=four/"status"/(t+".json")
                state["panel_control"]="missing"
                if status.is_file():
                    with file_lock(status.with_suffix(".lock"),exclusive=False):
                        rec=json.loads(status.read_text())
                        state["panel_control"]=rec.get("reason",rec["status"])
                        if rec["primary"]!=f["cfg"]["discovery"]["manifest_stamp"]:
                            state["panel_control"]="older primary release"
                        elif rec["status"]=="ready":
                            if stamp(four/"main"/t/"state/cohort.json")!=rec["cohort"]:
                                raise ValueError(f"{t}: four-panel run changed since fit")
                            ctrl=read_fit(four,t,locks,four=True)
                            d=ctrl["cfg"]["discovery"]
                            if not d["single"] or d["population"]!="EUR" or d["manifest_stamp"]!=rec["control"]:
                                raise ValueError(f"{t}: inconsistent independent EUR weights")
                            four_rows+=four_pairs(t,f,ctrl)
                            four_rows+=evaluate_fit(t,ctrl)[1]
                            del ctrl
            del f
    results=pd.DataFrame(paired_rows)
    primary=results[(results.group=="ALL") & results.family.eq("matched")].copy()
    if len(primary)!=len(traits): raise ValueError("Incomplete paired comparison")
    primary=primary.merge(pd.DataFrame(reports)[["trait","panels","ablation"]],validate="one_to_one")
    sums=[]
    for k,b in results[results.group=="ALL"].groupby("family"):
        sums.append(dict(family=k,n=len(b),positive=int(b.gain.gt(0).sum()),
                         lower_bound_positive=int((b.low.gt(0)&b.status.eq("ok")).sum()),
                         upper_bound_negative=int((b.high.lt(0)&b.status.eq("ok")).sum()),
                         untestable=int(b.p.isna().sum())))
    tables={"Table1_matched":primary,"Table2_methods":pd.DataFrame(sums),"Table3_architecture":pd.DataFrame(architecture),
            "paired":results,"performance":pd.DataFrame(perf),"status":pd.DataFrame(reports)}
    if stack:tables["stack_weights"]=pd.DataFrame(stack)
    if refits:tables["ablation"]=pd.concat(refits,ignore_index=True)
    if four_rows:tables["four_panel_controls"]=pd.DataFrame(four_rows)
    for key,df in tables.items():atomic_table(df,out/(key+".tsv"))
    plot(results,out)
    atomic_json(dict(traits=traits,comparison="matched",validation="exploratory internal TEST",
                interval="Paired family-cluster influence, two-sided 95% CI. Existing bootstrap files unchanged.",
                multiple="Nominal two-sided P values and pointwise intervals for the selected traits.",
                sparse="Fewer than 20 cases or controls: descriptive only.",
                ablation="paired_change = gain minus reference gain.",
                panel="four_panel_controls panel_* contrasts compare five minus four. Other rows are four-panel fits.",
                neural="stack.no_nn re-optimizes nonnegative simplex weights on CAL only. No TEST refitting.",
                sex="female_only is evaluation of the same fitted model, without retraining.",
                figures="Teal: positive lower 95% bound. Ochre: sparse. Blue: other. Rows use separate scales.",
                files=sorted(p.name for p in out.iterdir())),out/"index.json")


def publish(base,traits):
    """Publish only the successful traits selected in this paper run."""
    dest=base/"paper/synthesis"
    dest.mkdir(parents=True,exist_ok=True)
    with file_lock(dest/".write.lock"),TemporaryDirectory(dir=dest) as tmp:
        work=Path(tmp)
        run(base,traits,work)
        idx=dest/"index.json"
        old=json.loads(idx.read_text()) if idx.is_file() else {}
        idx.unlink(missing_ok=True)
        for name in old.get("files",[]):
            if Path(name).name==name and not (work/name).exists() and name.endswith((".tsv",".png",".pdf")):
                (dest/name).unlink(missing_ok=True)
        for file in work.iterdir():
            if file.name!="index.json":file.replace(dest/file.name)
        (work/"index.json").replace(idx)
    print("[done]",dest)


