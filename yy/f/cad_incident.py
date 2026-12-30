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

HERE = Path(__file__).resolve().parent
SOLVER = HERE.parents[1] / "le8/f/c1_unified_glmnet.R"
CLINICAL = ["age", "sex", *ROUTINE]
DATE_COLS = ["icd_days", "ref_days", "any_first_days", "src_ref_days", "src_icd10_days",
             "saved_ref_days", *SOURCES]
MODELS = {"Clinical": ("clinical",), "NMR": ("met",), "Routine blood": ("bbc",),
          "NMR + routine blood": ("met","bbc"), "Clinical + NMR": ("clinical","met"),
          "Clinical + routine blood": ("clinical","bbc"),
          "Clinical + NMR + routine blood": ("clinical","met","bbc")}
from sklearn.metrics import roc_auc_score
from full_followup import prepare_blocks, time_frame
from timing_study import fitted, frozen_scale


# Apply the two original history models to strict-risk test participants.
# From CAD_figure_data.xlsx, window_auc, full follow-up in the v3 manuscript.
REFERENCE = {"NMR": ("met_common",0.7718015232279322),
             "Routine blood": ("bbc_common",0.7689442728968165)}
from copy import deepcopy
from datetime import datetime, timezone
from uuid import uuid4
from zipfile import ZipFile
from lxml import etree as ET


# Insert the verified results in a copy of the EHJ supplement.
W="{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
TITLE="Ten-year risk of a first hospital CAD record after baseline history exclusions"


def text_of(e):
    return "".join(t.text or "" for t in e.iter(W+"t"))


def copy_text(element,value):
    out=deepcopy(element)
    texts=list(out.iter(W+"t"))
    if not texts:raise ValueError("Missing template text")
    texts[0].text=value
    for t in texts[1:]:t.text=""
    return out


def ci(row):
    def fmt(x):
        return f"{x:.2f}".replace("-0.00","0.00").replace("-","−")
    return f"{fmt(row.estimate)} ({fmt(row.lower)} to {fmt(row.upper)})"


def render(template, output, tables, meta):
    with ZipFile(template) as src,ZipFile(output,"w") as dest:
        for entry in src.infolist():
            raw=src.read(entry)
            if entry.filename=="word/document.xml":
                tree=ET.fromstring(raw);body=tree.find(W+"body")
                def para(prefix):
                    found=[p for p in body.findall(W+"p") if text_of(p).startswith(prefix)]
                    if len(found)!=1:raise ValueError("Expected one template paragraph beginning "+prefix)
                    return found[0]
                if any(text_of(p).startswith(("Table S13.","Supplementary Table S13.")) for p in body.findall(W+"p")):
                    raise ValueError("Supplement template already contains Table S13")
                toc=para("Table S12.")
                toc.addnext(copy_text(toc,"Table S13. "+TITLE))
                head=para("Supplementary Table S12.")
                methods=para("Clinical and protein risk prediction")
                mbody=methods.getnext()
                marker=para("Baseline profile matching, local risk")
                marker.addprevious(copy_text(methods,"Metabolomic and routine blood profiles and incident hospital CAD"))
                marker.addprevious(copy_text(mbody,"We followed participants whose available records contained no evidence of CAD on or before baseline. We checked hospital diagnoses, baseline self-report, UK Biobank first occurrences, primary care, dated coronary procedures and local CAD phenotype records. Participants with unresolved CAD timing were excluded. A first hospital CAD diagnosis during the first year remained an eligible event. Linked records can miss earlier disease."))
                marker.addprevious(copy_text(mbody,"All models used the same participants with complete clinical measurements and both assay panels. Within each of three blocks (NMR, blood chemistry and blood counts), candidate measures required at least 70% coverage in the fitting partition, and each participant required at least 70% of eligible measures. We standardized measurements using the fitting data, imputed missing values with the fitting mean and limited standardized values to ±8 SD. Approximately 20% of families formed the held-out test set. Among development families, four fifths were allocated to fitting and one fifth to tuning. We selected the penalty for each binomial LASSO (glmnet, α = 1) by weighted log loss in the tuning set."))
                marker.addprevious(copy_text(mbody,"The endpoint was a first hospital CAD diagnosis within ten years of baseline. Death, loss to follow-up and administrative end of follow-up were censoring events. We used a reverse Kaplan–Meier curve from the fitting partition to weight observed ten-year outcomes. This analysis estimates risk under independent censoring of deaths. We estimated cumulative/dynamic AUC and Brier scores in the test set. Paired differences used the same family bootstrap draws for every model."))
                table0=para("REF-eligible (").getnext()
                if table0.tag!=W+"tbl":raise ValueError("Expected the four-column clinical prediction table")
                anchor=para("LDL cholesterol estimates use participants").getnext()
                def add(el):anchor.addprevious(el)
                note=para("LDL cholesterol estimates use participants")
                add(copy_text(head,"Supplementary Table S13. "+TITLE))
                n=tables["split"].set_index("role").loc["test"]
                add(copy_text(note,f"The common test set comprised {n.N:,} participants. Over ten years, {n.events:,} had a first hospital CAD record, {n.event_free_past_10y:,} remained under observation without hospital CAD through ten years and {n.censored:,} were censored before ten-year status could be established."))
                stats=tables["performance"].set_index(["model","metric"])
                delta=tables["paired_changes"].set_index(["model","metric"])
                clinical=stats.loc[("Clinical","AUC"),"estimate"]
                with_nmr=stats.loc[("Clinical + NMR","AUC"),"estimate"]
                with_blood=stats.loc[("Clinical + routine blood","AUC"),"estimate"]
                add(copy_text(note,f"The ten-year AUC was {clinical:.2f} with clinical predictors alone, {with_nmr:.2f} with clinical predictors and NMR, and {with_blood:.2f} with clinical predictors and routine blood tests."))
                rows=[["Model","Ten-year AUC (95% CI)","Change in AUC vs clinical (95% CI)","Brier × 100 (95% CI)"]]
                for model in tables["performance"].model.unique():
                    diff=ci(delta.loc[model,"AUC"]) if (model,"AUC") in delta.index else ("Reference" if model=="Clinical" else "—")
                    rows.append([model,ci(stats.loc[model,"AUC"]),diff,ci(stats.loc[model,"Brier x 100"])])
                tab=deepcopy(table0)
                originals=tab.findall(W+"tr")
                for tr in originals:tab.remove(tr)
                for i,row in enumerate(rows):
                    tr=deepcopy(originals[0 if i==0 else 1+(i-1)%min(2,len(originals)-1)])
                    cells=tr.findall(W+"tc")
                    if len(cells)!=len(row):raise ValueError("Unexpected number of columns in supplement template")
                    for tc,txt in zip(cells,row):
                        p=tc.find(W+"p");tc.replace(p,copy_text(p,txt))
                    tab.append(tr)
                add(tab)
                add(copy_text(note,f"The clinical model included age, sex, BMI, systolic and diastolic blood pressure, total cholesterol, HDL cholesterol and HbA1c. Shared routine blood measures entered a combined model once. Intervals are pointwise 95% intervals from {meta['bootstrap']:,} test-family bootstrap samples."))
                tr=tables["history_transfer"]
                if len(tr):
                    add(copy_text(methods,"Original baseline CAD history scores"))
                    scores=tr.set_index("model")
                    add(copy_text(note,f"We also applied the original NMR and routine blood history scores, with their original weights and direction, to {meta['transfer_N']:,} test participants, including {meta['transfer_events']:,} ten-year cases. For the subsequent hospital endpoint, the AUC was {ci(scores.loc['NMR'])} for NMR and {ci(scores.loc['Routine blood'])} for routine blood. These scores were developed to distinguish baseline histories. The LASSO models above were fitted to subsequent hospital CAD."))
                else:
                    add(copy_text(note,"The original baseline history scores could not be evaluated in this test set."))
                raw=ET.tostring(tree,encoding="UTF-8",xml_declaration=True,standalone=True)
            dest.writestr(entry,raw)


def publish(parent, template, tables, metadata):
    parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=parent) as td:
        stage=Path(td)
        with pd.ExcelWriter(stage/"CAD_incident_glmnet.xlsx",engine="openpyxl") as xls:
            for name,frame in tables.items():
                frame.to_excel(xls,sheet_name=name,index=False,freeze_panes=(1,1))
        render(template,stage/"yy_Supp_FINAL.docx",tables,metadata)
        for product in stage.iterdir():
            os.replace(product,parent/product.name)
    return parent


def project_history(ph, assays, inventory, test_ids, base):
    f,_,_=time_frame(ph,4)
    blocks,_=prepare_blocks(f,assays,inventory)
    labels=("met","bb","bc")
    history_valid=np.logical_and.reduce([blocks[k][2] for k in labels])
    # Keep anchor order, feature order, QC and class weights from full_followup.model.
    fit=history_valid & f.role.eq("training") & (f.pre_icd|f.no_prior)
    check=history_valid & f.role.eq("test") & f.post
    ref=f.loc[check].reset_index(drop=True)
    ids=pd.Index(pd.concat([ref.eid,pd.Series(test_ids,dtype=str)],ignore_index=True).drop_duplicates())
    target={}; target_ok=np.ones(len(ids),bool)
    for key in labels:
        rowmap,names,raw=assays["met" if key=="met" else "bbc"]
        pos=rowmap.reindex(ids); exists=pos.notna().to_numpy()
        fields=list(blocks[key][1]); cols=pd.Index(names).get_indexer(fields)
        if (cols<0).any():raise ValueError("A history-model feature is absent from its baseline assay")
        x=np.full((len(ids),len(fields)),np.nan,np.float32)
        x[exists]=raw[np.ix_(pos[exists].to_numpy(int),cols)]
        target[key]=x
        target_ok &= np.isfinite(x).mean(axis=1)>=.70
    anchor_y=f.loc[fit,"pre_icd"].to_numpy(bool); nt=int(anchor_y.sum()); nn=len(anchor_y)-nt
    if min(nt,nn)<10:raise ValueError("Insufficient original training anchors")
    archived=None
    for study in ("prot_met_bbc","met_bbc"):
        path=base/"tmp/full_followup"/(study+"_scores_LOCAL_ONLY.tsv.gz")
        if path.is_file():
            archived=pd.read_csv(path,sep="\t",dtype={"eid":str},usecols=["eid","met_common","bbc_common"]).set_index("eid",verify_integrity=True)
            break
    result={}; checks=[]
    for name,(archived_col,reference_auc) in REFERENCE.items():
        keys=["met"] if name=="NMR" else ["bb","bc"]
        anchors=np.column_stack([blocks[k][0][fit] for k in keys])
        query=np.column_stack([target[k][target_ok] for k in keys])
        train=np.arange(len(anchors)+len(query))<len(anchors)
        y=np.zeros(len(train),int);y[train]=anchor_y
        w=np.ones(len(y));w[train]=np.where(anchor_y,len(anchor_y)/(2*nt),len(anchor_y)/(2*nn))
        xx,_=frozen_scale(np.vstack([anchors,query]),train)
        s=pd.Series(fitted(xx,train,y,w,~train),index=ids[target_ok])
        original=s.reindex(ref.eid).to_numpy()
        if not np.isfinite(original).all():raise ValueError("Original held-out history participants lost on projection")
        use=(ref.prior|ref.no_prior).to_numpy()
        auc=roc_auc_score(ref.prior[use],original[use])
        maxdiff=np.nan
        if archived is not None:
            a=archived[archived_col].dropna()
            if set(a.index)!=set(ref.eid): raise ValueError("Saved and reconstructed history cohorts differ")
            maxdiff=float((a-s.reindex(a.index)).abs().max())
            if maxdiff>1e-4: raise ValueError("Reconstructed history scores differ from archived scores")
        if (int(ref.prior.sum()),int(ref.no_prior.sum()))!=(678,6156) or abs(auc-reference_auc)>1e-4:
            raise ValueError("Reconstructed history results differ from the v3 full-follow-up reference")
        result[name]=s.reindex(test_ids).to_numpy()
        checks.append(dict(panel=name,original_prevalent_anchors=nt,original_comparison_anchors=nn,
                           reference_AUC=reference_auc,reconstructed_AUC=auc,max_score_difference=maxdiff,
                           checked_archived_scores=archived is not None))
    return result,pd.DataFrame(checks)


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
    offsets = list(DATE_COLS)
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
        ph=read(work/"cohort/endpoint_LOCAL_ONLY.tsv.gz",usecols=lambda c:c in required)
        if required-set(ph):raise ValueError("Missing CAD snapshot columns: "+str(sorted(required-set(ph))))
        for name in ("any_undated","src_icd10_undated","any_prior"):ph[name]=flag(ph[name])
        ph=ph.merge(roles,on="eid",how="left",validate="1:1")
        offsets=list(DATE_COLS)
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
    parser.add_argument("--r-bin",default=str(Path(__file__).resolve().parents[2] / "0f/0os.sh"))
    parser.add_argument("--cores",type=int,default=1)
    parser.add_argument("--seed",type=int,choices=[2026],default=2026)
    parser.add_argument("--bootstrap",type=int,default=1000)
    group=parser.add_mutually_exclusive_group();group.add_argument("--group-file");group.add_argument("--group-col")
    args=parser.parse_args()
    if args.bootstrap<20 or args.cores<1:parser.error("Require at least 20 bootstrap replicates and one CPU")
    run(args)
