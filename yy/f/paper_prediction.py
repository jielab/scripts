"""ICD-only and history-filtered training using the same 10-year test outcome."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess

import numpy as np
import pandas as pd
from sklearn.metrics import roc_curve

from abm import CensoringKM, _harrell_bootstrap_plan
from c1_protocol import stable_hash
from paper_history import evidence_groups, partitions
from timing_study import auc_layout, frozen_scale, metrics

HERE=Path(__file__).resolve().parent
ARMS=("ICD only","REF screen","REF + metabolic screen","REF + random screen")
METRICS=("AUC","Brier","Log loss","Calibration bias")


def run_lasso(raw,names,clinical,clin_names,y,w,fit,validation,test,folder,r_bin):
    ids=np.flatnonzero(fit|validation|test); f=fit[ids]
    with TemporaryDirectory(dir=folder) as wd:
        path=Path(wd)
        fields=[]; penalty=[]
        with (path/"x.f32").open("wb") as stream:
            for data,labels,pen in ((clinical,clin_names,0),(raw,names,1)):
                for j in range(0,len(labels),32):
                    x,indices=frozen_scale(data[ids,j:j+32],f)
                    for k,col in enumerate(indices):
                        np.asarray(x[:,k],dtype="<f4").tofile(stream)
                        fields.append(str(labels[j+col]));penalty.append(pen)
        if len(fields)<2 or not any(penalty): return None
        values=pd.DataFrame(dict(role=np.select([f,validation[ids]],["fit","validation"],default="test"),
                                 y=y[ids],w=w[ids]))
        # Test outcomes are never sent to the external model fitter.
        values.loc[values.role=="test",["y","w"]]=np.nan
        values.to_csv(path/"rows.tsv",sep="\t",index=False,na_rep="NA")
        (path/"features.txt").write_text("\n".join(fields)+"\n")
        pd.DataFrame(dict(penalty=penalty)).to_csv(path/"penalty.tsv",sep="\t",index=False)
        subprocess.run([r_bin,str(HERE/"paper_lasso.R"),str(path)],check=True)
        rd=lambda s:pd.read_csv(path/(s+".tsv"),sep="\t")
        p=rd("pred").prob.to_numpy()
        if len(p)!=test.sum() or not (np.isfinite(p)&(p>=0)&(p<=1)).all():raise ValueError("Invalid glmnet predictions")
        return p,rd("path"),rd("coef")


def compare_models(pred,groups,y,w,time,event,reps,seed,cohort):
    # Each draw reuses exactly the same families in every model.
    labels=list(pred); known=w>0
    if min((known & (y==v)).sum() for v in (0,1))<5:return [],[],[]
    info=dict(test_set=cohort,test_N=len(y),known_N=int(known.sum()),cases=int(y[known].sum()),
              horizon_years=10,families=len(set(groups)))
    _,g=np.unique(groups,return_inverse=True); n=g.max()+1
    orders={k:auc_layout(p[known]) for k,p in pred.items()}
    def evaluate(weight):
        if weight[known].sum()==0:return np.full((len(labels),len(METRICS)),np.nan)
        return np.asarray([metrics(y[known],weight[known],pred[k][known],*orders[k]) for k in labels])
    pt=evaluate(w); rng=np.random.default_rng(seed)
    boot=np.asarray([evaluate(w*np.bincount(rng.integers(n,size=n),minlength=n)[g]) for _ in range(reps)])
    def interval(v):
        v=v[np.isfinite(v)]
        lo,hi=np.quantile(v,[.025,.975]) if len(v)>=max(20,.8*reps) else (np.nan,np.nan)
        return dict(lower=lo,upper=hi,valid_bootstraps=len(v))
    perf=[];delta=[];curve=[]
    for i,name in enumerate(labels):
        p=pred[name]
        for j,measure in enumerate(METRICS):
            perf.append(dict(info,arm=name,metric=measure,estimate=pt[i,j],**interval(boot[:,i,j])))
            refs=[k for k in labels[:i] if k==ARMS[0] or (name==ARMS[2] and k==ARMS[1])]
            if name==ARMS[2] and ARMS[3] in labels:refs.append(ARMS[3])
            for r in refs:
                k=labels.index(r)
                delta.append(dict(info,arm=name,reference=r,metric=measure,difference=pt[i,j]-pt[k,j],
                                  **interval(boot[:,i,j]-boot[:,k,j])))
        c,pairs=_harrell_bootstrap_plan(np.minimum(time,10.),event & (time<=10),p)(np.ones(len(y)))
        perf.append(dict(info,arm=name,metric="Harrell C (10 y)",estimate=c,comparable_pairs=pairs))
        fpr,tpr,_=roc_curve(y[known],p[known],sample_weight=w[known]);grid=np.linspace(0,1,101)
        curve.extend(dict(test_set=cohort,arm=name,FPR=a,TPR=b) for a,b in zip(grid,np.interp(grid,fpr,tpr)))
    return perf,delta,curve


def prediction(d,raw,names,score,cut,folder,r_bin,seed,reps):
    _,_,fit,val=partitions(d,seed)
    broad=(d.icd_state.isin(["incident","control"]) & d.icd_t2e.gt(0)).to_numpy()
    test=d.role.eq("test").to_numpy() & broad
    ref_ok=d.ref_state.isin(["incident","control"]).to_numpy()
    early,_,_=evidence_groups(d)
    t=d.icd_t2e.to_numpy(float);e=d.icd_state.eq("incident").to_numpy()
    y=np.zeros(len(d),int);w=np.zeros(len(d))
    def stop(msg):return {"lasso_status":pd.DataFrame([dict(status=msg)])}
    if not (fit & broad).any() or not test.any():return stop("no fit or test risk set")
    km=CensoringKM().fit(t[fit & broad],e[fit & broad],10.,.01)
    try:y[broad],w[broad]=km.labels_weights(t[broad],e[broad])
    except ValueError:return stop("insufficient censoring support")
    build=fit & broad & (w>0)
    tune=val & broad & ref_ok & (w>0)
    if min((tune & (y==c)).sum() for c in (0,1))<10:return stop("insufficient REF-screened validation events or controls")
    clin=d[["age","bmi","sbp","dbp","bb_TC","bb_HDL","bb_HBA1C"]].apply(pd.to_numeric,errors="coerce")
    clin["sex"]=d.sex.astype(str).str.lower().map({"m":1,"male":1,"1":1,"1.0":1,"f":0,"female":0,"0":0,"0.0":0})
    clin_names=list(clin);clinical=clin.to_numpy(float)
    clean=build & ref_ok
    arms={ARMS[0]:build,ARMS[1]:clean}; info=[];paths=[];coefs=[];pred={}; stored={}
    if score is not None and np.isfinite(cut):
        pool=np.flatnonzero(clean & early)
        drop=pool[score[pool]>=cut];k=len(drop)
        ordered=sorted(pool,key=lambda i:stable_hash(d.eid.iat[i],seed+778))
        for tag,exclude in ((ARMS[2],drop),(ARMS[3],ordered[:k])):
            m=clean.copy();m[exclude]=False;arms[tag]=m
    else:info.append(dict(arm=ARMS[2],status="no independent metabolic cutoff"))
    for name,mask in arms.items():
        row=dict(arm=name,train_N=int(mask.sum()),train_events=int(y[mask].sum()),validation_N=int(tune.sum()),
                 validation_events=int(y[tune].sum()),removed_vs_ICD=int((build & ~mask).sum()),
                 removed_REF_prevalent=int((build & ~mask & d.ref_state.eq("prevalent").to_numpy()).sum()),
                 removed_REF_unresolved=int((build & ~mask & ~ref_ok & ~d.ref_state.eq("prevalent").to_numpy()).sum()),
                 metabolic_or_random_exclusions=int((clean & ~mask).sum()),high_score_cut=cut,risk_assay="protein on paired assay cohort" if "prot" in d and "met" in d else "requested molecular assay")
        if min((mask & (y==v)).sum() for v in (0,1))<10:
            info.append(dict(row,status="insufficient fit events or controls"));continue
        key=mask.tobytes()
        if key not in stored:stored[key]=run_lasso(raw,names,clinical,clin_names,y,w,mask,tune,test,folder,r_bin)
        result=stored[key]
        if result is None:info.append(dict(row,status="no usable omics"));continue
        p,path,coef=result;pred[name]=p;paths.append(path.assign(arm=name));coefs.append(coef.assign(arm=name))
        info.append(dict(row,status="estimated"))
    out=[];diff=[];roc=[]
    for label,mask in (("REF baseline eligible",ref_ok[test]),("All ICD eligible",np.ones(test.sum(),bool))):
        if pred and mask.any():
            items=compare_models({k:v[mask] for k,v in pred.items()},d.group[test].to_numpy()[mask],
                                 y[test][mask],w[test][mask],t[test][mask],e[test][mask],reps,seed,label)
            for a,b in zip((out,diff,roc),items):a.extend(b)
    return {"lasso_status":pd.DataFrame(info),"lasso_performance":pd.DataFrame(out),
            "lasso_differences":pd.DataFrame(diff),"lasso_roc":pd.DataFrame(roc),
            "lasso_path":pd.concat(paths) if paths else pd.DataFrame(),
            "lasso_coefficients":pd.concat(coefs) if coefs else pd.DataFrame()}
