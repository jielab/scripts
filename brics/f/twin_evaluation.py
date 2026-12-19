"""Pre-outcome selection policies and paired TEST comparisons for regional twins."""
from trait_context import is_binary
import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor

from core2 import aligned, group_fraction, read_table
from evaluate2 import interval, metrics, paired_cluster_contrasts, risk_standardization
from output_layout import project_path
from twin_support import count_policies


def freeze(people, support, anchor, cal_y, seed, cuts):
    """Fit error models on CAL-A; CAL-B fixes coverage. No TEST labels in this interface."""
    cal = people.role.eq("calibration").to_numpy()
    panel = group_fraction(people.group_id, seed, "twin-error-calibration") < .5
    if len(cal_y) != cal.sum():
        raise ValueError("Expected outcomes on CAL only")
    fit = panel[cal] & np.isfinite(cal_y)
    threshold_rows = cal & ~panel
    if fit.sum()<20 or not threshold_rows.any():
        raise ValueError("Insufficient independent calibration families for error forecasts")
    count = support.twin_count.to_numpy(int)
    traits = people[[c for c in ("age","sex","PC1","PC2","PC3","PC4") if c in people]].apply(pd.to_numeric,errors="raise")
    # Ancestry labels are covariates for the error comparator as well as report strata.
    pop = pd.get_dummies(people.ancestry, dtype=float)
    x = np.column_stack([anchor,traits,pop])
    errors = (cal_y[fit] - anchor[cal][fit])**2
    forecasts = {}
    for name, design in (("risk_only",x),("risk_plus_count",np.column_stack([x,np.log1p(count)]))):
        mdl = HistGradientBoostingRegressor(max_iter=70,max_leaf_nodes=9,min_samples_leaf=40,
                                            early_stopping=False,random_state=seed)
        mdl.fit(design[cal][fit],errors)
        forecasts[name] = np.maximum(0,mdl.predict(design))
    keep = support.retained.map({"True":True,"False":False})
    if keep.isna().any(): raise ValueError("Invalid support gate")
    masks = {"all":np.ones(len(count),bool),"retained":keep.to_numpy(bool),"rejected":~keep.to_numpy(bool)}
    masks.update(count_policies(count,people.ancestry.to_numpy(str),cuts))
    thresholds = []
    for name, score in forecasts.items():
        cut = float(np.quantile(score[threshold_rows],.20))
        masks[name+"_20"] = score<=cut
        thresholds.append(dict(policy=name+"_20",cutoff=cut,source="CAL-B",n=int(threshold_rows.sum())))
    edges = np.unique(np.quantile(anchor[threshold_rows],np.arange(.1,1,.1)))
    cells = np.array([f"{a}/{b}" for a,b in zip(people.ancestry,np.searchsorted(edges,anchor))])
    return masks, forecasts, cells, thresholds


def save_forecasts(cfg,root,trait,out):
    """Issue individual forecasts before the paper evaluator can see TEST outcomes."""
    import json
    from core2 import atomic_table, atomic_json
    home=root/trait
    people=read_table(home/"cohort/participants.tsv.gz")
    support=aligned(read_table(home/"twins/support.tsv.gz"),people.id)
    anchor=aligned(read_table(home/"single.stack/predictions.tsv.gz"),people.id)["single.regional.prediction"].to_numpy(float)
    cal=people.role.eq("calibration")
    labels=aligned(read_table(home/f"cohort/{trait}.development.tsv.gz"),people.id[cal]).y.to_numpy(float)
    cuts=json.loads((home/"twins/model.json").read_text())["coverage_cutoffs"]
    masks,forecasts,cells,thresholds=freeze(people,support,anchor,labels,cfg["cohort"]["seed"],cuts)
    data={"id":people.id,"role":people.role,"twin_count":support.twin_count,"risk_cell":cells}
    data.update({"select_"+name:value for name,value in masks.items()})
    data.update({"forecast_"+name:value for name,value in forecasts.items()})
    atomic_table(pd.DataFrame(data),out/"predictability.tsv.gz")
    atomic_json(dict(anchor="single.regional", error="squared loss", fit="CAL-A", threshold="CAL-B",
                     thresholds=thresholds, test_labels_used=False),out/"predictability.json")

def ci_columns(name, point, draws):
    lo,hi,n,status=interval(draws,len(draws))
    return {name:point,name+"_low":lo,name+"_high":hi,name+"_draws":n,name+"_status":status}


def evaluate(cfg,root,trait,twins,sources):
    import json
    people = read_table(project_path(root,"tmp/cohort/participants.tsv.gz"))
    support = aligned(read_table(twins/"support.tsv.gz"),people.id)
    selected = [n for n in ("single.regional","abm.match","abm.match.raw","abm.trim","abm.random","single.stack","block.stack","csx.population","disco")
                if n in sources]
    anchor = "single.regional"
    key = cfg["cohort"]["seed"]
    reps = cfg["evaluation"]["bootstrap"]
    p = {}
    for name in selected:
        _,path,col = sources[name]
        p[name] = aligned(read_table(path,["id",col]),people.id)[col].to_numpy(float)
        if not np.isfinite(p[name]).all(): raise ValueError("Incomplete predictions: "+name)
    cal = people.role.eq("calibration")
    cuts = json.loads((twins/"model.json").read_text())["coverage_cutoffs"]
    issued=aligned(read_table(root/trait/"abm/predictability.tsv.gz"),people.id)
    from evaluate2 import boolean_mask
    masks={col[7:]:boolean_mask(issued[col]) for col in issued if col.startswith("select_")}
    forecasts={col[9:]:issued[col].to_numpy(float) for col in issued if col.startswith("forecast_")}
    cells=issued.risk_cell.to_numpy(str)
    thresholds=json.loads((root/trait/"abm/predictability.json").read_text())["thresholds"]
    test = people.role.eq("test").to_numpy()
    cohort = people.loc[test].reset_index(drop=True)
    y = aligned(read_table(project_path(root,f"tmp/cohort/_private/{trait}.test.tsv.gz")),cohort.id).y.to_numpy(float)
    binary = is_binary(trait)
    names = list(masks)
    mask = np.array([m[test] for m in masks.values()])
    preds = np.array([p[n][test] for n in selected])
    count = support.twin_count.to_numpy(int)[test]
    rows, error_rows = [], []
    for anc in ["ALL",*sorted(cohort.ancestry.unique())]:
        ix = np.ones(len(y),bool) if anc=="ALL" else cohort.ancestry.eq(anc).to_numpy()
        yy,pp,mm = y[ix],preds[:,ix],mask[:,ix]
        group = cohort.group_id.to_numpy()[ix]
        # All selection and model contrasts use identical family draws.
        point, bs, bp, _ = paired_cluster_contrasts(yy,pp,mm,group,reps,key)
        high = names.index("count_pooled_20")
        risk = names.index("risk_only_20")
        adj = risk_standardization(yy,pp,mm[high],group,cells[test][ix],reps,key)
        for i, model in enumerate(selected):
            for j, policy in enumerate(names):
                take = mm[j]
                row = metrics(yy[take],pp[i,take],binary)
                row.update(trait=trait, ancestry=anc, method=model, policy=policy, anchor=anchor,
                           paired_reference=selected[0],n_roster=len(yy),n_selected=int(take.sum()),
                           coverage=take.mean(), median_twins=np.median(count[ix][take]) if take.any() else np.nan)
                row.update(ci_columns("selected_minus_all_loss",point[i,j]-point[i,0],bs[:,i,j]))
                row.update(ci_columns("method_minus_reference_loss",point[i,j]-point[0,j],bp[:,i,j]))
                if model=="abm.trim":
                    for comparator, field in [("abm.random","trim_minus_random_loss"),
                                              ("csx.population","trim_minus_csx_loss"),
                                              ("disco","trim_minus_disco_loss"),
                                              ("block.stack","trim_minus_stack_loss")]:
                        if comparator in selected:
                            k=selected.index(comparator)
                            row.update(ci_columns(field,point[i,j]-point[k,j],bp[:,i,j]-bp[:,k,j]))
                if policy=="risk_plus_count_20":
                    row.update(ci_columns("added_count_selection_loss",point[i,j]-point[i,risk],bs[:,i,j]-bs[:,i,risk]))
                if j==high:
                    row.update(adj[i])
                    row.update(ci_columns("count_minus_risk_only_loss",point[i,j]-point[i,risk],bs[:,i,j]-bs[:,i,risk]))
                if binary:
                    for value,label in [(1,"case"),(0,"control")]:
                        total = np.sum(yy==value)
                        observed = (yy==value)&take
                        row[label+"_retention"] = observed.sum()/total if total else np.nan
                        row[label+"_brier"] = np.square(yy[observed]-pp[i,observed]).mean() if observed.any() else np.nan
                    if np.isfinite(yy).any():
                        rate=np.nanmean(yy)
                        row["brier_at_full_stratum_prevalence"]=rate*row["case_brier"]+(1-rate)*row["control_brier"]
                rows.append(row)
        actual = (yy-p[anchor][test][ix])**2
        predicted = [forecasts[n][test][ix] for n in ("risk_only","risk_plus_count")]
        v,_,draws,_ = paired_cluster_contrasts(actual,predicted,[np.ones(len(yy),bool)],group,reps,key)
        err=dict(trait=trait,ancestry=anc,method=anchor,n_evaluable=int(np.isfinite(actual).sum()),
                 risk_only_forecast_mse=v[0,0],risk_plus_count_forecast_mse=v[1,0])
        err.update(ci_columns("added_count_forecast_mse",v[1,0]-v[0,0],draws[:,1,0]))
        error_rows.append(err)
    cut_rows = [dict(policy=policy,ancestry=a,cutoff=cut,source="CAL features") for
                policy,by_ancestry in cuts.items() for a,cut in by_ancestry.items()]
    return [pd.DataFrame(rows),pd.DataFrame(error_rows),pd.DataFrame(cut_rows+thresholds).assign(trait=trait,anchor=anchor)]
