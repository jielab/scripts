"""Ten-year first hospital CAD after screening all available baseline CAD records."""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
import warnings

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from abm import CensoringKM
from cad_bwas import prepare, sha256
from c1_protocol import stable_hash
from c1_timing_twins import load_roles, load_assay, ROUTINE, SEX
from timing_study import auc_layout
from full_followup import SOURCES
from cad_incident_report import publish
from cad_incident_transfer import project_history

HERE = Path(__file__).resolve().parent
SOLVER = HERE.parents[1] / "le8/f/c1_unified_glmnet.R"
CLINICAL = ["age", "sex", *ROUTINE]
DATE_COLS = ["icd_days", "ref_days", "any_first_days", "src_ref_days", "src_icd10_days",
             "saved_ref_days", *SOURCES]
MODELS = {"Clinical": ("clinical",), "NMR": ("met",), "Routine blood": ("bbc",),
          "NMR + routine blood": ("met","bbc"), "Clinical + NMR": ("clinical","met"),
          "Clinical + routine blood": ("clinical","bbc"),
          "Clinical + NMR + routine blood": ("clinical","met","bbc")}


def read(path, **kwargs):
    return pd.read_csv(path, sep="\t", dtype={"eid":str}, **kwargs)


def flag(values):
    named = values.astype("string").str.lower().map({"true":True,"false":False,"1":True,"0":False})
    if named.isna().any():
        raise ValueError(f"Invalid or missing flag in {values.name}")
    return named.to_numpy(bool)


def cohort(ph, base, extra):
    d = base[["eid","time","event","C"]].merge(ph,on="eid",validate="1:1",how="left",indicator=True)
    if not d.pop("_merge").eq("both").all() or set(base.eid)!=set(extra.eid):
        raise ValueError("History extracts do not match the frozen CAD endpoint")
    d = d.merge(extra,on="eid",validate="1:1")
    valid = np.ones(len(d),bool)
    flow = []
    def restrict(label, keep):
        nonlocal valid
        rejected = valid & ~np.asarray(keep,bool)
        valid = valid & np.asarray(keep,bool)
        flow.append(dict(step=label, excluded=int(rejected.sum()), remaining=int(valid.sum()),
                         subsequent_hospital_events=int(d.event[valid].sum())))
    restrict("Hospital-eligible, valid follow-up and baseline self-report extract", valid)
    restrict("No baseline self-report or dated GP diagnosis or coronary procedure (arm C)", flag(d.C))
    restrict("Resolved incident/control ICD, REF and union states",
             d[["icd_state","ref_state","any_state"]].isin(["control","incident"]).all(axis=1))
    offsets = DATE_COLS + (["clinical_icd_days"] if "clinical_icd_days" in d else [])
    restrict("No disease-source date on or before baseline", ~d[offsets].le(0).any(axis=1) & ~flag(d.any_prior))
    restrict("No unresolved date flag in the hospital or any-source history",
             ~flag(d.any_undated) & ~flag(d.src_icd10_undated))
    for suffix, label in (("_prior","No additional cached pre-baseline CAD"),("_undated","No undated cached CAD")):
        cols = [c for c in extra if c.startswith("cached_") and c.endswith(suffix)]
        if not cols: raise ValueError("Missing cached CAD indicators")
        restrict(label, ~np.column_stack([flag(d[c]) for c in cols]).any(axis=1))
    restrict("No undated qualifying coronary procedure", ~flag(d.undated_procedure))
    restrict("Represented in frozen family split", d.role.isin(["training","test"]))
    out = d.loc[valid].reset_index(drop=True)
    expected = np.where(out.event.eq(1),out.icd_days,out.any_followup_days)
    if not np.isfinite(expected).all() or (expected<=0).any() or not np.array_equal(expected,out.time) or not np.array_equal(out.event,out.icd_state.eq("incident")):
        raise ValueError("Inconsistent follow-up time or first hospital event")
    return out, flow


def assay_panel(assay, ids, fit, allowed=None):
    index, names, raw = assay
    pos = index.reindex(ids)
    rows = pos.notna().to_numpy()
    ix = pos[rows].to_numpy(int)
    selected = [j for j,name in enumerate(names) if (allowed is None or name in allowed) and not re.search(r"_i[1-9](?:$|_)",name)]
    if not selected or not (rows & fit).any(): raise ValueError("No build participants with the requested baseline assay")
    # Read the disk matrix in small blocks and screen features only in build participants.
    accepted, columns = [], []
    for start in range(0,len(selected),24):
        js = selected[start:start+24]
        v = np.asarray(raw[np.ix_(ix,js)])
        v[~np.isfinite(v)] = np.nan
        b = v[fit[rows]]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore",RuntimeWarning)
            keep = (np.isfinite(b).mean(axis=0)>=.70) & (np.nanstd(b,axis=0,dtype=np.float64)>1e-8)
        if keep.any():
            block = np.full((len(ids),int(keep.sum())),np.nan,np.float32)
            block[rows] = v[:,keep]
            columns.append(block)
            accepted.extend(names[j] for j,k in zip(js,keep) if k)
    if not accepted: raise ValueError("No eligible baseline features")
    x = np.column_stack(columns)
    return accepted, x, np.isfinite(x).mean(axis=1)>=.70


def build_data(d, assays, inventory, seed):
    tune = d.group.map({g:stable_hash(g,seed+2903)%5==0 for g in d.group.unique()}).to_numpy(bool)
    roles = np.where(d.role.eq("test"),"test",np.where(tune,"tune_model","build"))
    clinical = d[CLINICAL].copy()
    clinical["sex"] = clinical.sex.astype(str).str.lower().map(SEX)
    clinical = clinical.apply(pd.to_numeric,errors="coerce").to_numpy(np.float32)
    panels = {"clinical":(CLINICAL,clinical)}
    keep = np.isfinite(clinical).all(axis=1)
    coverage={"complete clinical":int(keep.sum())}
    # Require both blood chemistry and blood count coverage as in the primary history study.
    for key in ("met","bb","bc"):
        allowed = None if key=="met" else set(inventory.loc[inventory.block.eq(key) & inventory.use.eq("primary blood"),"field"])
        names,x,valid = assay_panel(assays["met" if key=="met" else "bbc"], d.eid,roles=="build",allowed)
        panels[key] = names,x
        coverage[key+" coverage"] = int(valid.sum())
        keep &= valid
    panels["bbc"] = (panels["bb"][0]+panels["bc"][0],np.column_stack((panels["bb"][1],panels["bc"][1])))
    return d.loc[keep].reset_index(drop=True),roles[keep],{k:(n,x[keep]) for k,(n,x) in panels.items() if k in ("clinical","met","bbc")},coverage


def scale_panels(panels, build):
    out, transforms = {}, []
    for panel,(names,values) in panels.items():
        names_out, columns = [], []
        for i,name in enumerate(names):
            fit = values[build,i]
            finite = fit[np.isfinite(fit)].astype(float)
            if len(finite)<2 or finite.std()<=1e-8:
                if panel=="clinical": raise ValueError("Unusable clinical predictor: "+name)
                continue
            mean,sd = finite.mean(),finite.std()
            col = values[:,i].astype(float)
            col = np.clip((col-mean)/sd,-8,8)
            col[~np.isfinite(col)] = 0
            columns.append(col.astype(np.float32))
            names_out.append(name)
            transforms.append(dict(panel=panel,field=name,mean=mean,sd=sd))
        if not columns: raise ValueError("No variable build predictors in "+panel)
        out[panel] = names_out,np.column_stack(columns)
    return out,pd.DataFrame(transforms)


def fit_model(parts, panels, roles, y, w, seed, work, r_bin):
    features, values, clinical = [], [], set()
    for panel in parts:
        names, x = panels[panel]
        for i,name in enumerate(names):
            if panel=="bbc" and name in clinical: continue
            if panel=="clinical": clinical.add(name)
            features.append(panel+"."+name)
            values.append(x[:,i])
    if len(features)<2: raise ValueError("glmnet requires at least two predictors")
    with tempfile.TemporaryDirectory(dir=work) as td:
        folder = Path(td)
        with (folder/"X.bin").open("wb") as f:
            for i in range(0,len(y),4096):
                np.column_stack([v[i:i+4096] for v in values]).astype("<f8").tofile(f)
        visible = (roles!="test") & (w>0)
        pd.DataFrame(dict(role=roles,y=np.where(visible,y,0),weight=np.where(visible,w,0))).to_csv(folder/"roles.tsv",sep="\t",index=False)
        (folder/"config.json").write_text(json.dumps(dict(n=len(y),p=len(features),seed=seed,maxit=100000,
                                                         feature_names=features)))
        subprocess.run([r_bin,SOLVER,folder,folder],check=True)
        info=json.loads((folder/"glmnet_fit.json").read_text())
        if info.get("status")!="fitted":raise RuntimeError("C1 glmnet could not select lambda: "+str(info))
        scores=np.fromfile(folder/"raw_probability_LOCAL_ONLY.bin",dtype="<f8")
        if len(scores)!=len(y) or not np.isfinite(scores).all() or ((scores<0)|(scores>1)).any():
            raise ValueError("Incorrect glmnet prediction file")
        tuning=read(folder/"glmnet_tuning.tsv")
        selected=tuning.loc[flag(tuning.selected)]
        if len(selected)!=1:raise ValueError("Missing unique selected lambda")
        return scores[roles=="test"],info,int(selected.nonzero.iloc[0]),tuning


def evaluate(pred, y, w, groups, reps, seed, *, risks=True):
    # Resample entire held-out families jointly. The training censoring curve stays frozen.
    known = w>0
    if len(np.unique(y[known]))!=2:raise ValueError("Insufficient ten-year events or controls in test")
    _,g=np.unique(groups,return_inverse=True)
    n=g.max()+1
    prep=[]
    for p in pred.values():
        p=np.asarray(p)[known]
        if not np.isfinite(p).all(): raise ValueError("Missing test score")
        order,start=auc_layout(p)
        prep.append((order,start,(p-y[known])**2,p-y[known]))
    def calc(ww):
        weight=ww[g[known]]*w[known]
        if not weight.sum(): return np.full((len(prep),3 if risks else 1),np.nan)
        case=weight*y[known]; control=weight-case
        estimates=[]
        for order,start,err,bias in prep:
            a=np.add.reduceat(case[order],start);b=np.add.reduceat(control[order],start)
            den=a.sum()*b.sum()
            auc=np.sum(a*(np.cumsum(b)-b*.5))/den if den else np.nan
            estimates.append([auc,100*np.average(err,weights=weight),100*np.average(bias,weights=weight)] if risks else [auc])
        return np.asarray(estimates)
    pt=calc(np.ones(n))
    rng=np.random.default_rng(seed)
    draws=np.array([calc(np.bincount(rng.integers(n,size=n),minlength=n)) for _ in range(reps)])
    metrics=["AUC","Brier x 100","Calibration bias (pp)"] if risks else ["AUC"]
    def summary(est, draws):
        valid=draws[np.isfinite(draws)]
        if len(valid)<max(20,.8*reps): raise ValueError("Insufficient informative bootstrap replicates")
        lo,hi=np.quantile(valid,[.025,.975])
        return dict(estimate=est,lower=lo,upper=hi)
    rows=[]; delta=[]
    for idx,name in enumerate(pred):
        for j,metric in enumerate(metrics):
            rows.append(dict(model=name,metric=metric,**summary(pt[idx,j],draws[:,idx,j])))
            if risks and name.startswith("Clinical +"):
                ref=list(pred).index("Clinical")
                delta.append(dict(model=name,reference="Clinical",metric=metric,
                                  **summary(pt[idx,j]-pt[ref,j],draws[:,idx,j]-draws[:,ref,j])))
    return pd.DataFrame(rows),pd.DataFrame(delta)


def run(a):
    root=a.analysis_root; base=root/"cvd_cad"
    endpoint=base/"aod/tmp/phenotypes_LOCAL_ONLY.tsv.gz"
    private=root/"tmp/incident_cad"; private.mkdir(parents=True,exist_ok=True,mode=0o700)
    if not a.supp_template.is_file() or not SOLVER.is_file():
        raise FileNotFoundError("Missing supplement template or scripts/le8/f/c1_unified_glmnet.R")
    with tempfile.TemporaryDirectory(dir=private) as td, threadpool_limits(limits=a.cores):
        work=Path(td)
        prepare("cvd_cad",a.r_bin,a.ygb_phe,endpoint,work/"cohort",work/"audit",incident=True)
        roles,roster_rec=load_roles(a)
        required={"eid","icd_state","ref_state","any_state","any_prior","any_undated","src_icd10_undated",
                  "any_followup_days","baseline_lipid_i0","center",*DATE_COLS,*CLINICAL}
        ph=read(work/"cohort/endpoint_LOCAL_ONLY.tsv.gz",usecols=lambda c:c in required or c=="clinical_icd_days")
        if required-set(ph):raise ValueError("Missing CAD snapshot columns: "+str(sorted(required-set(ph))))
        for name in ("any_undated","src_icd10_undated","any_prior"):ph[name]=flag(ph[name])
        ph=ph.merge(roles,on="eid",how="left",validate="1:1")
        offsets=DATE_COLS + (["clinical_icd_days"] if "clinical_icd_days" in ph else [])
        source_dates=pd.DataFrame([dict(source=c,dated=int(ph[c].notna().sum()),
                                        on_or_before_baseline=int(ph[c].le(0).sum())) for c in offsets])
        if not ph[["src_gp_days","src_raw_gp_days"]].notna().any().any():
            raise ValueError("No dated GP CAD history in the entire snapshot; check the linked input release")
        d,flow=cohort(ph,read(work/"cohort/cohort_LOCAL_ONLY.tsv.gz"),read(work/"cohort/strict_history_LOCAL_ONLY.tsv.gz"))
        assays={k:load_assay(a.ygb_phe,k,work/k,a.r_bin) for k in ("met","bbc")}
        inv=read(work/"bbc/bbc_fields.tsv")
        before=len(d)
        d,split,panels,coverage=build_data(d,assays,inv,a.seed)
        flow.append(dict(step="Complete clinical variables and common baseline assay coverage",remaining=len(d),
                         excluded=before-len(d),subsequent_hospital_events=int(d.event.sum())))
        build=split=="build"; test=split=="test"; t=d.time.to_numpy(float)/365.25; e=d.event.to_numpy(bool)
        if not build.any() or not test.any():raise ValueError("Missing family-disjoint build or test set")
        km=CensoringKM().fit(t[build],e[build],10.,.01)
        y,w=km.labels_weights(t,e)
        nsplit=[]
        for role in ("build","tune_model","test"):
            mask=split==role
            if min(((w>0)&mask&(y==k)).sum() for k in (0,1))<2:raise ValueError("Inadequate events or controls in "+role)
            nsplit.append(dict(role=role,N=int(mask.sum()),families=d.group[mask].nunique(),events=int(y[mask].sum()),
                               event_free_past_10y=int((mask&(w>0)&(y==0)).sum()),censored=int((mask&(w==0)).sum())))
        panels,transforms=scale_panels(panels,build & (w>0))
        prediction={}; fits=[]; paths=[]
        for name,parts in MODELS.items():
            print("Fitting "+name,flush=True)
            prediction[name],info,nz,path=fit_model(parts,panels,split,y,w,a.seed,work,a.r_bin)
            fits.append(dict(model=name,nonzero=nz,**info)); paths.append(path.assign(model=name))
        perf,delta=evaluate(prediction,y[test],w[test],d.group[test].to_numpy(),a.bootstrap,a.seed)
        status=""; transfer=pd.DataFrame(); checks=pd.DataFrame(); transfer_counts={}
        try:
            history,checks=project_history(ph,assays,inv,d.eid[test],base)
        except ValueError as err:
            status=str(err)
            print("History-score transport unavailable: "+status,flush=True)
        else:
            take=np.logical_and.reduce([np.isfinite(p) for p in history.values()])
            transfer_counts=dict(N=int(take.sum()),events=int(y[test][take].sum()),
                                 known=int((w[test][take]>0).sum()))
            if np.unique(y[test][take & (w[test]>0)]).size==2:
                transfer,_=evaluate({k:p[take] for k,p in history.items()},y[test][take],w[test][take],
                                     d.group[test].to_numpy()[take],a.bootstrap,a.seed,risks=False)
            else:status="Insufficient events or controls with both history scores"
        audit=json.loads((work/"audit/sources.json").read_text())
        metadata=dict(snapshot_sha256=audit["snapshot_sha256"],roster_sha256=roster_rec["roster_sha256"],
                      solver_sha256=sha256(SOLVER),supplement_sha256=sha256(a.supp_template),seed=a.seed,
                      bootstrap=a.bootstrap,horizon_years=10,build_censoring_survival_at_10y=float(km.at([10])[0]),
                      heldout_families=nsplit[-1]["families"],history_transfer_status=status or "verified",
                      **{"transfer_"+k:v for k,v in transfer_counts.items()})
        for layer in assays: metadata[layer+"_rds_sha256"]=sha256(a.ygb_phe/"Rdata"/(layer+".rds"))
        tables={"performance":perf,"paired_changes":delta,"split":pd.DataFrame(nsplit),
                "eligibility":pd.DataFrame(flow),"source_dates":source_dates,"assay_coverage":pd.DataFrame([coverage]),
                "source_counts":read(work/"audit/source_counts.tsv"),"fit":pd.DataFrame(fits),
                "lambda_paths":pd.concat(paths),"preprocessing":transforms,"history_transfer":transfer,
                "history_verification":checks,"provenance":pd.DataFrame([metadata])}
        if (work/"audit/cached_sources.tsv").is_file():tables["cached_sources"]=read(work/"audit/cached_sources.tsv")
        dest=publish(root/"paper/ehj/incident_cad",a.supp_template,tables,metadata)
        print("Published "+str(dest),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("analysis-root","ygb-phe","roster","supp-template"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--r-bin",default="Rscript")
    parser.add_argument("--cores",type=int,default=1)
    parser.add_argument("--seed",type=int,choices=[2026],default=2026)
    parser.add_argument("--bootstrap",type=int,default=1000)
    group=parser.add_mutually_exclusive_group();group.add_argument("--group-file");group.add_argument("--group-col")
    args=parser.parse_args()
    if args.bootstrap<20 or args.cores<1:parser.error("Require at least 20 bootstrap replicates and one CPU")
    run(args)
