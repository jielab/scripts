"""Frozen single-reference global and regional models, stacked only on CAL."""

# CALIBRATION-only convex ensemble of original and ancestry-interpolated regional predictors.
from core2 import is_binary
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from core2 import aligned, atomic_json, atomic_table, check_roles, read_table
from output_layout import project_path, trait_path


def simplex_weights(predictions, outcomes):
    # Center on a frozen reference. This keeps height in cm numerically well-conditioned.
    delta = predictions - predictions[:, [0]]
    gram = delta.T @ delta / len(delta)
    cross = delta.T @ (outcomes - predictions[:, 0]) / len(delta)
    scale = max(np.max(np.abs(gram)), np.max(np.abs(cross)), 1e-12)
    gram, cross = gram/scale, cross/scale
    p = predictions.shape[1]
    fit_stack = minimize(lambda w: (.5*w@gram@w-w@cross, gram@w-cross), np.full(p, 1/p),
                   jac=True, method="SLSQP", bounds=[(0., 1.)]*p,
                   constraints=[{"type":"eq", "fun":lambda w: w.sum()-1,
                                 "jac":lambda w: np.ones(p)}], options={"ftol":1e-12,"maxiter":300})
    if not fit_stack.success:
        raise ValueError("Convex stack optimization failed: "+fit_stack.message)
    w = np.clip(fit_stack.x, 0, 1)
    return w/w.sum()


def fit_stack(cfg, root, trait, out):
    cohort = read_table(project_path(root, "tmp/cohort/participants.tsv.gz"))
    check_roles(cohort)
    dev = aligned(read_table(project_path(root, f"tmp/cohort/{trait}.development.tsv.gz")), cohort.id, allow_missing=True)
    if dev.loc[cohort.role.eq("test"),"y"].notna().any():
        raise ValueError("Development input contains TEST labels")
    cal = cohort.role.eq("calibration").to_numpy() & np.isfinite(dev.y.to_numpy(float))
    if not cal.any():
        raise ValueError("Missing CALIBRATION outcomes for stacking")
    components = {"disco":"disco.prediction", "block.glmnet":"block.glmnet.prediction",
                  "block.glmnet.disco":"block.glmnet.disco.unblended",
                  "blocknet.disco":"blocknet.disco.unblended"}
    cols = []
    for name, column in components.items():
        path = trait_path(root, trait, "predictions.tsv.gz") if name=="disco" else root/trait/name/"predictions.tsv.gz"
        frame = read_table(path, ["id", column])
        cols.append(aligned(frame, cohort.id)[column].to_numpy(float))
    matrix = np.column_stack(cols)
    if not np.isfinite(matrix).all() or (is_binary(trait) and ((matrix<0)|(matrix>1)).any()):
        raise ValueError("Invalid frozen predictions for stacking")
    weights = simplex_weights(matrix[cal], dev.y.to_numpy(float)[cal])
    atomic_table(pd.DataFrame({"id":cohort.id, "block.stack.prediction":matrix@weights}), out/"predictions.tsv.gz")
    atomic_json(dict(trait=trait, weights=dict(zip(components,weights.tolist())), calibration=int(cal.sum()),
                     objective="Brier" if is_binary(trait) else "MSE", test_labels_used=False), out/"model.json")


# Single models
import json
import joblib

from benchmark2 import CalibratedModel
from universal_blocks import BASE_COLS, global_design

def fit(cfg,root,t,out):
    from universal_blocks import fit as regional_fit
    from single_gwas import weight_source
    from scoring_parallel import score_models
    out.mkdir(exist_ok=True,parents=True)
    blocks=root/t/"single.blocks"; roster=root/t/"cohort/participants.tsv.gz"
    # Independent full-genome comparator includes SNPs in gaps in the BED.
    _,row=weight_source(cfg,root,t)
    sources=[p for p in row.weight_files if len(pd.read_csv(p,sep="\t",nrows=1))]
    score_models(roster,{"single":sources},cfg["inputs"]["genotype_dir"],out/"genomewide.tsv.gz",
        plink=cfg["runtime"]["plink"],threads=cfg["runtime"]["threads"],memory_mb=cfg["runtime"]["plink_memory_mb"])
    people=read_table(roster)
    y=aligned(read_table(root/t/f"cohort/{t}.development.tsv.gz"),people.id,allow_missing=True).y.to_numpy(float)
    if np.isfinite(y[people.role.eq("test")]).any():raise ValueError("TEST labels in development")
    design=global_design(people,aligned(read_table(out/"genomewide.tsv.gz"),people.id).single.to_numpy(float))
    train=people.role.eq("train") & np.isfinite(y)
    cal=people.role.eq("calibration") & np.isfinite(y)
    if cal.sum()<2:raise ValueError("Insufficient CAL for stacking")
    glm=CalibratedModel(BASE_COLS,"binary" if is_binary(t) else "continuous",1.).fit(design.loc[train],y[train])
    if 0 in cfg["block_models"].get("alpha_values",[0,.5,1]):
        regional_fit(cfg,root,t,"single",out,ridge_out=out/"ridge")
    else:
        regional_fit(cfg,root,t,"single",out)
        regional_fit(dict(cfg,block_models=dict(cfg["block_models"],alpha_values=[0.])),root,t,"single",out/"ridge")
    preds=aligned(read_table(out/"predictions.tsv.gz"),people.id)
    preds["single.ridge.prediction"]=aligned(read_table(out/"ridge/predictions.tsv.gz"),people.id)["single.regional.prediction"]
    preds["single.genomewide.prediction"]=glm.predict(design)
    parts=["single.global","single.regional","single.ridge"]
    x=preds[[k+".prediction" for k in parts]].to_numpy(float)
    w=simplex_weights(x[cal],y[cal])
    preds["single.stack.prediction"]=x@w
    atomic_table(preds,out/"predictions.tsv.gz")
    joblib.dump(dict(ensemble="single.stack",weights=w,regional=joblib.load(out/"model.joblib"),
                     ridge=joblib.load(out/"ridge/model.joblib")),out/"stack.joblib",compress=2)
    joblib.dump(glm,out/"genomewide.joblib")
    atomic_table(pd.DataFrame(dict(component=parts,weight=w)),out/"stack_weights.tsv")
    note=dict(components=parts,weights=w,training="TRAIN",penalty_selection="TUNE",
              stacking="CAL",n_calibration=int(cal.sum()),test_labels_used=False)
    atomic_json(note,out/"stack.json")

def match_residuals(cfg,root,t,people,y,x):
    """Family-OOF global residuals for matched donor prediction. TRAIN labels only."""
    from core2 import group_folds
    train=np.flatnonzero(people.role.eq("train") & np.isfinite(y))
    totals=np.concatenate([np.sum(x[i:i+512],axis=1,dtype=float) for i in range(0,len(people),512)])
    design=global_design(people,totals)
    folds=group_folds(people.group_id.iloc[train],cfg["benchmark"]["oof_folds"],cfg["cohort"]["seed"])
    residual=np.full(len(people),np.nan)
    for fold in np.unique(folds):
        a,b=train[folds!=fold],train[folds==fold]
        model=CalibratedModel(BASE_COLS,"binary" if is_binary(t) else "continuous",1.).fit(design.iloc[a],y[a])
        residual[b]=y[b]-model.predict(design.iloc[b])
    return residual

def matched_prediction(cfg,root,t,out):
    people=read_table(root/t/"cohort/participants.tsv.gz")
    support=aligned(read_table(root/t/"twins/support.tsv.gz"),people.id)
    preds=aligned(read_table(root/t/"single.stack/predictions.tsv.gz"),people.id)
    counts=support.twin_count.to_numpy(int)
    correction=support.donor_residual_mean.fillna(0).to_numpy(float)
    base=preds["single.global.prediction"].to_numpy(float)
    matched=base+correction
    if is_binary(t):matched=matched.clip(0,1)
    y=aligned(read_table(root/t/f"cohort/{t}.development.tsv.gz"),people.id,allow_missing=True).y.to_numpy(float)
    if np.isfinite(y[people.role.eq("test")]).any():raise ValueError("TEST labels in development")
    cal=people.role.eq("calibration") & np.isfinite(y)
    regional=preds["single.regional.prediction"].to_numpy(float)
    # Availability and fallback are known before outcomes. Calibrate the blend on supported CAL only.
    use=cal & (counts>0)
    blend=0.
    if use.any():
        d=matched[use]-regional[use]
        if d@d>0:blend=float(np.clip(d@(y[use]-regional[use])/(d@d),0,1))
    raw=np.where(counts>0,matched,base)
    final=np.where(counts>0,regional+blend*(matched-regional),regional)
    frame=aligned(read_table(out/"predictions.tsv.gz"),people.id)
    frame["abm.match.raw.prediction"]=raw
    frame["abm.match.prediction"]=final
    atomic_table(frame,out/"predictions.tsv.gz")
    atomic_json(dict(calibration_weight=blend,n_calibration_supported=int(use.sum()),
        donor_signal="mean retained TRAIN outcome minus its family-OOF global prediction",
        zero_support_fallback="single.global for raw, single.regional for calibrated blend"),out/"match.json")
