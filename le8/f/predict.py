"""Distal risk models. This module has no molecular data input."""

# Predict
from itertools import combinations
import json
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from metrics import auc, compare, fmt, platt, standardize
from cohort import SCORES


def joined(*xs):
    return np.column_stack(xs).astype(np.float32, copy=False)


def curve(x):
    # Basis expansions retain continuous inputs and allow changes in slope.
    return joined(x, *[np.maximum(x - k, 0) for k in (0.2, 0.5, 0.8)])


def raw_fields(d, fit, cols):
    out = {}
    for k in cols:
        if k not in d:
            continue
        a = d[k].to_numpy(float)
        good = np.isfinite(a)
        if good[fit].sum() < 50 or np.std(a[good & fit]) <= 1e-10:
            continue
        out[k] = np.where(good, a, np.median(a[good & fit]))
        if not good[fit].all():
            out[k + "_missing"] = (~good).astype(float)
    return out


def derive(d, basic, scores, pgs, y):
    fit = d.role.eq("fit").to_numpy()
    basicx = d[basic].to_numpy(float)
    c = standardize(basicx, fit)
    c = joined(c, np.maximum(c[:, 0], 0), c[:, 0] ** 2, c[:, 0] * c[:, 1])
    x = 1.0 - d[scores].to_numpy(float) / 100.0
    g = standardize(d[pgs].to_numpy(float), fit)
    if np.any(np.std(g[fit], axis=0) < 1e-8):
        raise ValueError("PGS has no training variation")
    own = g[:, pgs.index(y + ".pgs")]
    alc = raw_fields(d, fit, ["alcohol_now", "alcohol_former", "alcohol_missing", "alcohol_dose"])
    a = np.column_stack(list(alc.values())) if alc else np.empty((len(d), 0))
    a = standardize(a, fit) if a.shape[1] else a
    main = joined(x, g, a)
    z = standardize(main, fit).astype("float32")
    names = SCORES + pgs + list(alc)
    labels = []
    paircols = []
    for j, k in combinations(range(len(names)), 2):
        if k < 8:
            kind = "LE8_by_LE8"
        elif k < 8 + len(pgs):
            kind = "LE8_by_PGS" if j < 8 else "PGS_by_PGS"
        elif j == 3 and names[k] in ("alcohol_now", "alcohol_former", "alcohol_dose"):
            kind = "sleep_by_alcohol"
        else:
            continue
        val = z[:, j] * z[:, k]
        if np.std(val[fit]) < 1e-7:
            continue
        labels.append((kind, names[j], names[k]))
        paircols.append(val)
    if not paircols:
        raise ValueError("No estimable product term. Check component variation")
    pairs = joined(*paircols)
    principal = joined(
        curve(x), g, np.maximum(g, 0), np.maximum(-g - 1.0, 0), np.maximum(g - 1.0, 0), a
    )
    raw = raw_fields(d, fit, ["bmi", "sbp", "hba1c_ngsp", "nonhdl"])
    raw_array = joined(*raw.values()) if raw else np.empty((len(d), 0))
    richer = raw_fields(d, fit, ["sleep_duration", "pa_mins", "dbp"])
    rich = joined(raw_array, *richer.values()) if richer else raw_array
    # Derived features use badness = 1 - health score / 100.
    worst = x.max(1)
    mean = x.mean(1)
    zero = (x == 1.0).sum(1)
    poor = (x >= 0.8).sum(1)
    stats = joined(
        worst,
        np.partition(x, 6, axis=1)[:, 6],
        zero,
        poor,
        (zero >= 1),
        (zero >= 2),
        np.std(x, axis=1),
        np.square(x).mean(1),
        np.maximum(x - 0.8, 0).sum(1),
        x[:, 4] * x[:, 7],
    )
    return dict(
        c=c,
        basic_names=basic,
        rich=rich,
        rich_names=list(raw) + list(richer),
        x=x,
        g=g,
        own=own,
        mean=mean,
        zero=zero,
        poor=poor,
        worst=worst,
        stats=stats,
        a=a,
        alc=list(alc),
        labels=labels,
        pairs=pairs,
        principal=principal,
        z=z,
        names=names,
    )


def logistic(x, y, w, train, evaluate, C=0.1):
    mu = x[train].mean(0, dtype=float)
    sd = x[train].std(0, dtype=float)
    sd = np.where(sd > 1e-8, sd, 1.0)
    model = LogisticRegression(C=C, solver="lbfgs", max_iter=1500, tol=1e-7)
    model.fit((x[train] - mu) / sd, y[train], sample_weight=w[train])
    if model.n_iter_.max() >= 1500:
        # Retry the same penalty at a less stringent tolerance on a collinear null.
        model.set_params(tol=1e-6,max_iter=3000,warm_start=True)
        model.fit((x[train]-mu)/sd,y[train],sample_weight=w[train])
        if model.n_iter_.max()>=3000:
            raise ValueError("Logistic regression did not converge")
    return model.decision_function((x[evaluate] - mu) / sd)


def nonnegative_weights(c, g, x, y, w, fit):
    u = joined(np.ones(len(y)), c, g, x)[fit].astype(float)
    yy = y[fit]
    ww = w[fit]
    p = u.shape[1]

    def fn(b):
        a = u @ b
        return (
            ww @ (np.logaddexp(0, a) - a * yy) / ww.sum() + 0.0001 * (b[1:] @ b[1:]) / 2,
            u.T @ (ww * (expit(a) - yy)) / ww.sum() + 0.0001 * np.r_[0, b[1:]],
        )

    opt = minimize(
        fn,
        np.zeros(p),
        method="L-BFGS-B",
        jac=True,
        bounds=[(None, None)] * (p - x.shape[1]) + [(0, None)] * x.shape[1],
        options={"maxiter": 350, "ftol": 1e-11, "gtol": 1e-7},
    )
    if not opt.success:
        raise ValueError("Weight estimation failed")
    b = opt.x[-x.shape[1]:]
    return b / b.sum() if b.sum() > 1e-8 else np.zeros(x.shape[1])


# Every core design sees the SAME eight health scores and just the cognate PGS.
# A deficit of 1 means zero points. A "fail" sets a health index, not outcome probability.
def designs(u, weights, adjusted=False):
    x, g, avg, zero = u["x"], u["g"], u["mean"], u["zero"]
    c = u["c"] if adjusted else np.empty((len(x),0))
    base = joined(c,g)
    if adjusted:
        yield "covariates", c
        if u.get("minus_pgs") is not None:
            yield "minus_pgs", joined(c,u["minus_pgs"])
    yield "equal", joined(c,avg)
    yield "pgs", base
    yield "equal_pgs", joined(base,avg)
    gflex = joined(g,np.maximum(g-1,0),np.maximum(-g-1,0),np.maximum(g,0))
    yield "flex_total", joined(c,gflex,curve(avg))
    yield "weighted", joined(base,x@weights)
    yield "components", joined(base,x)
    yield "weakest", joined(base,u["worst"])
    yield "fail_one", joined(base,np.where(zero>0,1.,avg))
    yield "fail_two", joined(base,np.where(zero>=2,1.,avg))
    yield "graded_penalty", joined(base,np.minimum(1,avg+.20*zero+.05*(u["poor"]-zero)))
    # Secondary non-compensation analysis. Retain the relative component deficits,
    # add a monotone penalty for zeros without collapsing ties into a single bin.
    if "soft_zero" in u:
        yield "soft_zero", joined(base,u["soft_zero"])
    yield "learned_penalty", joined(base,avg,u["worst"],zero,zero>=2,
                                    (x[:,4]==1)&(x[:,7]==1),u["poor"])
    core = joined(c,gflex,curve(x))
    yield "additive", core
    yield "additive_penalty", joined(core,u["stats"])
    le = [i for i,t in enumerate(u["labels"]) if t[0]=="LE8_by_LE8"]
    ge = [i for i,t in enumerate(u["labels"]) if t[0]=="LE8_by_PGS"]
    yield "pairs", joined(core,u["pairs"][:,le])
    yield "gxe", joined(core,u["pairs"][:,ge])
    yield "full", joined(core,u["pairs"][:,le+ge],u["stats"])
    yield "boost_additive", joined(base,x)
    yield "boost_pairs", joined(base,x)
    yield "boost_deep", joined(base,x,u["stats"])
    if adjusted:
        # Sensitivities never enter model selection or omics discovery.
        if u["a"].shape[1]:
            yield "alcohol_sensitivity", joined(c,u["principal"],u["pairs"],u["stats"])
        if u["rich"].shape[1]:
            yield "raw_linear", joined(base,x,u["rich"])
            yield "boost_raw", joined(base,x,u["rich"])


DEPTH={"boost_additive":1,"boost_pairs":2,"boost_deep":5,"boost_raw":4}
EXCLUDE={"minus_pgs","covariates","equal","pgs","equal_pgs","flex_total","raw_linear",
         "alcohol_sensitivity","boost_raw","soft_zero"}


def learner(name,x,y,w,fit,opt,continuous=False):
    use = fit & (w>0)
    if name in DEPTH:
        from sklearn.ensemble import HistGradientBoostingRegressor
        cls = HistGradientBoostingRegressor if continuous else HistGradientBoostingClassifier
        k=DEPTH[name]
        m=cls(learning_rate=.055,max_iter=opt.iterations,max_leaf_nodes=min(2**k,23),
              max_depth=k,min_samples_leaf=max(35,int(use.sum()*.0007)),l2_regularization=4.,
              early_stopping=False,random_state=opt.seed)
        m.fit(x[use],y[use],sample_weight=w[use])
        return m.predict(x[~fit]) if continuous else m.decision_function(x[~fit])
    if continuous:
        from sklearn.linear_model import Ridge
        a=standardize(x.astype(float),use)
        return Ridge(alpha=30.).fit(a[use],y[use]).predict(a[~fit])
    return logistic(x,y,w,use,~fit,C=.015 if name in ("full","pairs","gxe") else .1)


def contrasts(winner, available):
    pairs=[(winner,b) for b in ("equal","equal_pgs","flex_total","components","additive","boost_additive")]
    pairs += [(k,"equal_pgs") for k in ("weighted","components","weakest","fail_one","fail_two",
                    "graded_penalty","learned_penalty","additive","full","boost_deep")]
    pairs += [("soft_zero","weighted"),("soft_zero","equal_pgs"),("equal_pgs","equal"),("equal_pgs","pgs"),("equal_pgs","covariates"),
              ("additive_penalty","additive"),("full","additive_penalty"),("pairs","additive"),
              ("gxe","additive"),("boost_pairs","boost_additive"),("boost_deep","boost_pairs"),
              ("alcohol_sensitivity","full"),("boost_raw","boost_deep"),("boost_raw","raw_linear")]
    return list(dict.fromkeys((a,b) for a,b in pairs if a!=b and a in available and b in available))


def locked(d,u,pgs,opt,out,continuous=False):
    if len(pgs)!=1:
        raise ValueError("Expected exactly one trait-matched PGS")
    y=d.target.to_numpy(float) if continuous else d.case.to_numpy(float)
    w=np.ones(len(y)) if continuous else d.w.to_numpy(float)
    fit,tune,cal,test=[d.role.eq(r).to_numpy() for r in ("fit","tune","calibrate","test")]
    import six
    u["minus_pgs"]=six.project(d,fit,out,opt)
    board=[]; winners={}; pred={}; weight_rows=[]; selected={}
    for scope in ("core","adjusted"):
        adj=scope=="adjusted"
        if continuous:
            # No direction constraint for baseline traits.
            weights=np.repeat(1/8,8)
        else:
            c=u["c"] if adj else np.empty((len(y),0))
            weights=nonnegative_weights(c,u["g"],u["x"],y,w,fit)
            weight_rows.extend(dict(scope=scope,component=k,weight=v) for k,v in zip(SCORES,weights))
            a=u["x"];num=u["zero"]
            terms=joined(a,num>=1,num>=2,(a[:,4]==1)&(a[:,7]==1))
            pen=nonnegative_weights(c,u["g"],terms,y,w,fit)
            u["soft_zero"]=terms@pen
            weight_rows.extend(dict(scope=scope+"_soft",component=k,weight=v) for k,v in
                zip(SCORES+["one_or_more","two_or_more","both_bmi_bp"],pen))
        valid={}; pred[scope]={}
        for name,X in designs(u,weights,adj):
            if continuous and name=="weighted":
                continue
            z=np.full(len(y),np.nan)
            # No TEST labels are passed to a fitting procedure.
            z[~fit]=learner(name,X,y,w,fit,opt,continuous)
            if not np.isfinite(z[~fit]).all():
                raise ValueError("Nonfinite score "+name)
            if continuous:
                va=-np.mean((y[tune]-z[tune])**2)
                ic,sl=np.linalg.lstsq(np.c_[np.ones(cal.sum()),z[cal]],y[cal],rcond=1e-9)[0]
            else:
                va=auc(y[tune],w[tune],z[tune])
                ic,sl=platt(y[cal],w[cal],z[cal])
            ok=bool(np.isfinite(ic+sl) and sl>0)
            if not ok:
                ic,sl=0.,1.
            pred[scope][name]=(ic+sl*z[test] if continuous else expit(ic+sl*np.clip(z[test],-25,25)))
            if name not in EXCLUDE and np.isfinite(va):
                valid[name]=float(va)
            board.append(dict(scope=scope,model=name,columns=X.shape[1],eligible=name not in EXCLUDE,
                              tune_metric="negative_MSE" if continuous else "AUC",tune_value=va,
                              calibration_ok=ok,intercept=ic,slope=sl))
        win=max(valid,key=valid.get)
        winners[scope]=win
        selected[scope]=dict(winner=win,tune_value=valid[win],reference="equal_pgs")
    for row in board:
        row["locked"]=row["model"]==winners[row["scope"]]
    pd.DataFrame(board).to_csv(out/"development.csv",index=False)
    if weight_rows:
        pd.DataFrame(weight_rows).to_csv(out/"weights.csv",index=False)
    meta=dict(selected=selected,pgs=pgs[0],adjustment=list(u["basic_names"]),
              sensitivity_raw=u["rich_names"],alcohol=u["alc"],horizon=None if continuous else opt.horizon,
              selection="minimum tune MSE" if continuous else "maximum tune IPCW AUC")
    (out/"selection.json").write_text(json.dumps(meta,indent=2))
    # Open the held-out labels only after freezing both choices.
    report=dict(winner=winners["core"],adjusted_winner=winners["adjusted"],pgs=pgs[0])
    together={}; pairs=[]
    for scope,pp in pred.items():
        pre="" if scope=="core" else "adj_"
        together.update({pre+k:v for k,v in pp.items()})
        pairs += [(pre+a,pre+b) for a,b in contrasts(winners[scope],pp)]
    main=winners["core"]; adj="adj_"+winners["adjusted"]
    pairs += [(adj,main),("adj_equal_pgs","equal_pgs")]
    keys=six.design(main,adj)
    pairs=list(dict.fromkeys(pairs+[(i,j) for i,j in six.comparisons(keys) if i in together and j in together]))
    if continuous:
        from metrics import continuous_compare
        scores=continuous_compare(d[test],together,pairs,opt.bootstrap,opt.seed,out)
        report.update(test_R2=scores[main],equal_pgs_R2=scores["equal_pgs"],
                      delta_R2=scores[main]-scores["equal_pgs"],adjusted_R2=scores[adj],
                      adjusted_delta_R2=scores[adj]-scores["adj_equal_pgs"])
    else:
        scores=compare(d[test],together,pairs,opt.bootstrap,opt.seed,out,"risk")
        report.update(tune_AUC=selected["core"]["tune_value"],test_AUC=scores[main],
                      test_above_080=scores[main]>.80,equal_AUC=scores["equal"],
                      equal_pgs_AUC=scores["equal_pgs"],delta_AUC=scores[main]-scores["equal_pgs"],
                      delta_vs_flexible_total=scores[main]-scores["flex_total"],
                      adjusted_AUC=scores[adj],adjusted_delta_AUC=scores[adj]-scores["adj_equal_pgs"])
        validation_strata(d,u,together,[main,"equal_pgs",adj,"adj_equal_pgs"],out)
    six.exports(out,keys,d[test],scores,together,continuous)
    pd.DataFrame([report]).to_csv(out/"primary.csv",index=False)
    return main,together,adj


def validation_strata(d,u,preds,keys,out):
    test=d.role.eq("test").to_numpy()
    fit=d.role.eq("fit").to_numpy()
    v=d[test].copy()
    v["pgs_group"]=np.digitize(u["own"][test],np.quantile(u["own"][fit],[.2,.8]))
    v["age_group"]=np.digitize(v.age,[50,60])
    rows=[]
    for k in keys:
        v["pred"]=preds[k]
        v["decile"]=pd.qcut(v.pred,10,labels=False,duplicates="drop")
        for field in ["sex","age_group","decile","pgs_group"]:
            for level,t in v.groupby(field):
                if len(t)<30 or t.case.sum()<5 or t.control.sum()<5: continue
                rows.append(dict(model=k,stratum=field,level=level,N=len(t),events=t.case.sum(),
                    predicted=t.pred.mean(),observed=(t.case*t.w).sum()/t.w.sum(),
                    AUC=auc(t.case.to_numpy(),t.w.to_numpy(),t.pred.to_numpy())))
    pd.DataFrame(rows).to_csv(out/"validation_strata.csv",index=False)


# Secondary interaction analyses. No result here changes model selection.
from scipy.stats import norm, chi2
from metrics import robust_scores, bh


def score_scan(d, u, out):
    # Separate prespecified one-degree-of-freedom score tests with all nonlinear
    # main effects. Project each product off the null design in the Fisher metric.
    parts = []
    joint = []
    risk_terms=[]
    for name, mask in [
        ("development", d.role.eq("fit").to_numpy()),
        ("validation", d.role.eq("test").to_numpy()),
    ]:
        y = d.case.to_numpy(float)[mask]
        w = d.w.to_numpy()[mask]
        grp = d.group.to_numpy()[mask]
        main = joined(u["c"][mask], u["principal"][mask]).astype(float)
        X = standardize(main, np.ones(len(y), bool))
        X = np.column_stack([np.ones(len(y)), X])
        base_pairs=u["pairs"][mask].astype(float)
        comp=u["z"][mask,:8].astype(float)
        pg=u["own"][mask]
        products=[base_pairs]
        info=list(u["labels"])
        gene=u["names"][8]
        # Aggregate GxE comparator under the same component-adjusted null.
        total=standardize(u["mean"][mask],np.ones(len(pg),bool))
        products.append((total*pg)[:,None])
        info.append(("total_by_PGS","mean_deficit",gene))
        # Nonlinear GxE: a 4-term tensor basis per component. Linear product
        # already included in LE8_by_PGS, only append three bends.
        extra_blocks=[]
        for j,nm in enumerate(SCORES):
            v=comp[:,j]
            hit=[i for i,lab in enumerate(info) if lab==("LE8_by_PGS",nm,gene)]
            if not hit: continue
            extra_blocks.append(("tensor_"+nm,[hit[0],len(info),len(info)+1,len(info)+2]))
            products.extend([z[:,None] for z in (v*np.maximum(pg,0),np.maximum(v,0)*pg,
                                           np.maximum(v,0)*np.maximum(pg,0))])
            info.extend([("tensor_basis",nm+"_"+tag,gene) for tag in ("Ghinge","Xhinge","both")])
        Z=np.column_stack(products)
        # Covariate-adjusted absolute-risk interactions using the identity link.
        # Frisch-Waugh residualize each term against the same nonlinear main effects.
        WX0=X.T*w
        B0=np.linalg.pinv(WX0@X,rcond=1e-9)@WX0
        resid0=y-X@(B0@y)
        zz=Z[:,:len(u["labels"])+1]
        z0=zz-X@(B0@zz)
        den0=(z0**2).T@w
        den0[den0<1e-6]=np.nan
        beta0=(z0.T@(w*resid0))/den0
        se0=robust_scores(z0*(resid0[:,None]-z0*beta0),w,grp)/den0
        tab0=pd.DataFrame(info[:z0.shape[1]],columns=["family","x","z"])
        tab0["risk_difference_product"]=beta0
        tab0["se"]=se0
        tab0["lower"]=beta0-1.96*se0
        tab0["upper"]=beta0+1.96*se0
        tab0["partition"]=name
        tab0["p"]=2*norm.sf(abs(beta0/np.where(se0>0,se0,np.nan)))
        tab0["q"]=bh(tab0.p)
        risk_terms.append(tab0)
        del WX0,B0,z0

        allrows = np.ones(len(y), bool)
        eta = logistic(X[:, 1:], y, w, allrows, allrows, C=1000)
        p = expit(eta)
        wt = w * p * (1 - p)
        WX = X.T * wt
        Z -= X @ (np.linalg.pinv(WX @ X, rcond=1e-9) @ (WX @ Z))
        den = (Z**2).T @ wt
        num = Z.T @ (w * (y - p))
        meat = robust_scores(Z, w * (y - p), grp)
        ok = (den > 1e-5) & (meat > 1e-7)
        den[~ok] = np.nan
        meat[~ok] = np.nan
        tab = pd.DataFrame(info, columns=["family", "x", "z"])
        tab["beta_step"] = num / den
        tab["robust_se"] = meat / den
        tab["p"] = 2 * norm.sf(abs(num / meat))
        tab["q"] = bh(tab.p)
        tab["partition"] = name
        tab["N"] = len(y)
        tab["events"] = int(y.sum())
        parts.append(tab)
        # Joint nulls use the family score covariance, allowing correlated products.
        fam = pd.factorize(grp)[0]
        groups = [(k,v) for k,v in tab.groupby("family").groups.items() if k!="tensor_basis"]
        groups.extend(extra_blocks)
        groups.append(("all_nonlinear_GxE",[v for _,ix in extra_blocks for v in ix]))
        for label, ix in groups:
            cols = np.array(ix,dtype=int)
            cols = cols[ok[cols]]
            if not len(cols) or (y.sum() < 2 * len(cols)):
                continue
            influence = np.column_stack(
                [np.bincount(fam, weights=Z[:, i] * w * (y - p)) for i in cols]
            )
            cov = influence.T @ influence
            eig, Q = np.linalg.eigh(cov)
            use = eig > 1.0e-8 * eig.max()
            if not use.any():
                continue
            stat = np.sum((Q[:, use].T @ num[cols]) ** 2 / eig[use])
            joint.append(
                dict(
                    partition=name,
                    block=label,
                    df=use.sum(),
                    score_chisq=stat,
                    p=chi2.sf(stat, use.sum()),
                )
            )
        # Hierarchical three-way tests. Each null includes all lower-order terms.
        for label,v1,v2 in [("smoke_BMI_PGS",comp[:,2],comp[:,4]),
                             ("BMI_BP_PGS",comp[:,4],comp[:,7])]+(
               [("sleep_alcohol_PGS",comp[:,3],u["a"][mask,u["alc"].index("alcohol_now")])]
               if "alcohol_now" in u["alc"] else []):
            small=np.column_stack([v1*v2,v1*pg,v2*pg,v1*v2*pg])
            # Family-robust score test refits the hierarchical null.
            design=np.column_stack([X,small[:,:3]])
            null=expit(logistic(design[:,1:],y,w,allrows,allrows,C=1000))
            W=design.T*(w*null*(1-null))
            term=small[:,3]-design@(np.linalg.pinv(W@design,rcond=1e-9)@(W@small[:,3]))
            infl=np.bincount(fam,weights=term*w*(y-null))
            if infl@infl>1e-10:
                stat=infl.sum()**2/(infl@infl)
                joint.append(dict(partition=name,block=label,df=1,score_chisq=stat,
                                  p=chi2.sf(stat,1),direction=np.sign(infl.sum())))
    pd.concat(risk_terms,ignore_index=True).to_csv(out/"interaction_adjusted.csv",index=False)
    if joint:
        joint = pd.DataFrame(joint)
        joint["q"] = joint.groupby("partition")["p"].transform(lambda v: bh(v.to_numpy()))
        joint.to_csv(out / "interaction_joint.csv", index=False)
    scan = parts[0].merge(parts[1], on=["family", "x", "z"], suffixes=("_fit", "_test"))
    scan["same_direction"] = scan.beta_step_fit * scan.beta_step_test > 0
    scan["replicated"] = (scan.q_fit < 0.05) & (scan.q_test < 0.05) & scan.same_direction
    scan.to_csv(out / "interaction_tests.csv", index=False)


def additive(d, u, out):
    # Unadjusted, IPCW cell risks and difference-in-differences, not causal RERI.
    test = d.role.eq("test").to_numpy()
    fit = d.role.eq("fit").to_numpy()
    t = d[test]
    y = t.case.to_numpy()
    w = t.w.to_numpy()
    g = pd.factorize(t.group)[0]
    n = g.max() + 1
    x = u["x"]
    smoke = d["current_smoker"].to_numpy() if "current_smoker" in d else (x[:, 2] >= 1)
    contrasts = [
        (
            "BMI_lt25_vs_ge30",
            "current_smoking",
            np.where(d.bmi.lt(25),0,np.where(d.bmi.ge(30),1,-1)) if "bmi" in d else
                np.where(x[:,4]==0,0,np.where(x[:,4]>=.7,1,-1)),
            np.where(smoke,1,np.where(d.never_smoker,0,-1)) if "never_smoker" in d else smoke.astype(int),
        )
    ]
    if "alcohol_now" in d:
        curr = d.alcohol_now.to_numpy()
        prev = d.alcohol_former.to_numpy()
        miss = d.alcohol_missing.to_numpy()
        contrasts.append(
            (
                "poor_vs_optimal_sleep",
                "current_vs_never_alcohol",
                np.where(x[:, 3] >= 0.6, 1, np.where(x[:, 3] == 0, 0, -1)),
                np.where((prev + miss) > 0, -1, curr),
            )
        )
    # Component health lead and the cognate inherited liability score.
    for j, key in enumerate(u["names"][8 : 8 + u["g"].shape[1]]):
        a = u["g"][:, j]
        lo, hi = np.quantile(a[fit], [0.2, 0.8])
        high = np.where(a >= hi, 1, np.where(a <= lo, 0, -1)) if hi > lo else np.full(len(d), -1)
        for k, nm in enumerate(SCORES + ["mean"]):
            v = x[:, k] if k < 8 else x.mean(1)
            poor = np.where(v <= 0.2, 0, np.where(v > 0.5, 1, -1))
            contrasts.append((nm, key, poor, high))
    rows = []
    for na, nb, a, b in contrasts:
        acc = {}
        infl = np.zeros(len(t))
        diff = 0.0
        ok = True
        for j, k, s in [(0, 0, 1), (0, 1, -1), (1, 0, -1), (1, 1, 1)]:
            z = (a[test] == j) & (b[test] == k)
            ww = w * z
            good = y[z].sum() >= 10 and t.control.to_numpy()[z].sum() >= 10
            if not good:
                ok = False
                continue
            q = y @ ww / ww.sum()
            acc[f"n{j}{k}"] = z.sum()
            acc[f"risk{j}{k}"] = q
            diff += s * q
            infl += s * ww * (y - q) / ww.sum()
        if ok:
            se = np.linalg.norm(np.bincount(g, weights=infl))
            acc.update(
                risk_interaction=diff,
                robust_se=se,
                lo=diff - 1.96 * se,
                hi=diff + 1.96 * se,
                p=2 * norm.sf(abs(diff / se)) if se else np.nan,
            )
        rows.append(dict(x=na, z=nb, status="descriptive" if ok else "sparse", **acc))
    tab = pd.DataFrame(rows)
    if "p" in tab:
        tab["q"] = bh(tab.p)
    tab.to_csv(out / "interaction_absolute.csv", index=False)


def same_score(d, u, pred, winner, out):
    test = d.role.eq("test").to_numpy()
    v = d.loc[test].copy()
    v["risk"] = pred[winner]
    v["equal_risk"] = pred["equal_pgs"]
    v["total"] = np.round(800 * (1 - u["mean"][test]), 6)
    v["min_score"] = np.rint(100 * (1 - u["worst"][test])).astype(int)
    v["fail"] = np.minimum(2, u["zero"][test])
    v["weighted_event"] = v.w * v.case
    rows = []
    for (m, k), z in v.groupby(["total", "fail"]):
        if len(z) < 50 or z.case.sum() < 10 or z.w.sum() == 0:
            continue
        rows.append(
            dict(
                total=m,
                mean=m / 8,
                n_zero_capped_at_2=k,
                N=len(z),
                events=z.case.sum(),
                risk_ipcw=z.weighted_event.sum() / z.w.sum(),
                mean_equal_pred=z.equal_risk.mean(),
                mean_locked_pred=z.risk.mean(),
                age=z.age.mean(),
                female=(z.sex == 0).mean(),
            )
        )
    pd.DataFrame(
        rows,
        columns=[
            "total",
            "mean",
            "n_zero_capped_at_2",
            "N",
            "events",
            "risk_ipcw",
            "mean_equal_pred",
            "mean_locked_pred",
            "age",
            "female",
        ],
    ).to_csv(out / "equal_score_strata.csv", index=False)
    # Match participants by exact total, sex and pre-set bands of age and own PGS.
    v["age_band"] = np.floor(v.age / 5)
    v["pgs_band"] = pd.cut(u["own"][test], [-np.inf, -1, 0, 1, np.inf], labels=False)
    v["any_fail"] = v.fail.gt(0)
    summarize_matched(v, "any_fail", out / "equal_score_matched.csv")
    composition(v,out)


def composition(v,out):
    """Conditional observed risk contrasts within score, sex, age and genetic bands."""
    keys=["total","sex","age_band","pgs_band"]
    smoker=v.current_smoker if "current_smoker" in v else v["smoke.pts"].eq(0)
    both=v["bmi.pts"].eq(0)&v["bp.pts"].eq(0)
    options=[("any_zero_vs_none",v.any_fail,~v.any_fail),
             ("two_zero_vs_none",v.fail.eq(2),v.fail.eq(0)),
             ("BMI_BP_zero_vs_neither",both,v["bmi.pts"].gt(0)&v["bp.pts"].gt(0)),
             ("PA100_smoker_vs_BMI0_sleep100",v["pa.pts"].eq(100)&smoker,
               v["bmi.pts"].eq(0)&v["sleep.pts"].eq(100))]
    if {"bmi","sleep_duration"}<=set(v):
        options.append(("PA100_smoker_vs_BMI50_sleep8",v["pa.pts"].eq(100)&smoker,
                        v.bmi.ge(50)&v.sleep_duration.eq(8)))
    rows=[]
    for label,a,b in options:
        tmp=v[a^b].copy()
        tmp["arm"]=a[a^b].astype(int)
        z=tmp.groupby(keys+["arm"]).agg(n=("case","size"),ws=("w","sum"),we=("weighted_event","sum"),
                                         pred=("risk","mean"),base=("equal_risk","mean")).reset_index()
        z=z[(z.n>=2)&(z.ws>0)].copy()
        z["obs"]=z.we/z.ws
        j=z[z.arm==1].merge(z[z.arm==0],on=keys,suffixes=("_1","_0"))
        j["mass"]=np.minimum(j.n_0,j.n_1)
        wt=j.mass.sum()
        m=tmp.merge(j.drop(columns=["arm_1","arm_0"]),on=keys,how="inner")
        if wt<25 or any(m.loc[m.arm==i,"case"].sum()<5 for i in (0,1)):
            rows.append(dict(contrast=label,status="insufficient_support",strata=len(j),mass=wt))
            continue
        q=m.mass*m.w/wt*np.where(m.arm==1,(m.case-m.obs_1)/m.ws_1,-(m.case-m.obs_0)/m.ws_0)
        se=np.linalg.norm(np.bincount(pd.factorize(m.group)[0],weights=q))
        delta=np.average(j.obs_1-j.obs_0,weights=j.mass)
        rows.append(dict(contrast=label,status="descriptive",strata=len(j),mass=wt,
                         risk1=np.average(j.obs_1,weights=j.mass),risk0=np.average(j.obs_0,weights=j.mass),
                         RD=delta,lower=delta-1.96*se,upper=delta+1.96*se,
                         p=2*norm.sf(abs(delta/se)) if se>0 else np.nan,
                         predicted_RD=np.average(j.pred_1-j.pred_0,weights=j.mass),
                         equal_RD=np.average(j.base_1-j.base_0,weights=j.mass)))
    pd.DataFrame(rows).to_csv(out/"within_score_composition.csv",index=False)


def summarize_matched(v, flag, path):
    k = ["total", "sex", "age_band", "pgs_band"]
    z = (
        v.groupby(k + [flag], observed=True)
        .agg(
            N=("case", "size"),
            sumw=("w", "sum"),
            we=("weighted_event", "sum"),
            p=("risk", "mean"),
            base=("equal_risk", "mean"),
        )
        .reset_index()
    )
    z = z[(z.N >= 5) & (z.sumw > 0)]
    tab = z[z[flag]].merge(z[~z[flag]], on=k, suffixes=("_1", "_0"))
    if len(tab):
        wt = np.minimum(tab.N_1, tab.N_0)
        ans = dict(strata=len(tab), matched_mass_per_arm=int(wt.sum()))
        for i in ["1", "0"]:
            ans["observed_" + i] = np.average(tab["we_" + i] / tab["sumw_" + i], weights=wt)
            for name in ["p", "base"]:
                ans[name + "_" + i] = np.average(tab[name + "_" + i], weights=wt)
        for name in ["observed", "p", "base"]:
            ans[name + "_difference"] = ans[name + "_1"] - ans[name + "_0"]
    else:
        ans = dict(strata=0, status="no matched support")
    pd.DataFrame([ans]).to_csv(path, index=False)


def restricted_auc(d, u, pred, winner, out, B, seed):
    """Concordance restricted to pairs with equal scores. Exclude within-family case/control pairs."""
    t = d.role.eq("test").to_numpy()
    v = d.loc[t].copy()
    total = np.round(800 * (1 - u["mean"][t]), 6)
    y = v.case.to_numpy()
    w = v.w.to_numpy()
    family = pd.factorize(v.group)[0]
    m = family.max() + 1

    def setup(keys, risk):
        # Sort once. Reuse ordering in all family bootstrap samples.
        unique, k = np.unique(np.column_stack([keys, risk]), axis=0, return_inverse=True)
        k = k.reshape(-1)
        stratum = unique[:, 0].astype(int)
        starts = np.r_[0, 1 + np.flatnonzero(np.diff(stratum))]

        def count(mult):
            a = np.bincount(k, weights=w * y * mult)
            b = np.bincount(k, weights=w * (1 - y) * mult)
            cum = b.cumsum()
            offset = np.r_[0.0, cum][starts]
            return np.sum(a * (cum - offset[stratum] - 0.5 * b)), np.sum(
                np.add.reduceat(a, starts) * np.add.reduceat(b, starts)
            )

        return count

    rows = []
    for label, keys in [
        ("total", total[:, None]),
        (
            "total_sex_age5_ownPGS",
            np.column_stack([total, v.sex, v.age // 5, np.digitize(u["own"][t], [-1, 0, 1])]),
        ),
    ]:
        strata = np.unique(keys, axis=0, return_inverse=True)[1].reshape(-1)
        family_strata = np.unique(np.column_stack([strata, family]), axis=0, return_inverse=True)[
            1
        ].reshape(-1)
        methods = [winner, "equal_pgs"]
        fits = [(setup(strata, pred[k]), setup(family_strata, pred[k])) for k in methods]

        def estimate(counts):
            vals = []
            weight = 0.0
            for full, within in fits:
                num, den = full(counts[family])
                x, z = within(counts[family])
                weight = den - z
                vals.append((num - x) / weight if weight > 0 else np.nan)
            return vals[0], vals[1], weight

        a, b, mass = estimate(np.ones(m))
        rng = np.random.default_rng(seed)
        ds = []
        for _ in range(B):
            v1, v2, _ = estimate(np.bincount(rng.integers(m, size=m), minlength=m))
            ds.append(v1 - v2)
        vals = np.array(ds)
        vals = vals[np.isfinite(vals)]
        lo, hi = (
            np.quantile(vals, [0.025, 0.975]) if len(vals) >= max(0.8 * B, 20) else [np.nan, np.nan]
        )
        rows.append(
            dict(
                restrict_to=label,
                model=winner,
                AUC=fmt(a),
                equal_pgs_AUC=fmt(b),
                delta_AUC=fmt(a - b),
                lower=fmt(lo),
                upper=fmt(hi),
                weighted_pair_mass=mass,
                bootstrap_valid=len(vals),
            )
        )
    pd.DataFrame(rows).to_csv(out / "within_score_auc.csv", index=False)


def health_genetics_grid(d, u, pred, winner, out):
    """3 by 3 observed risk cells at predeclared score and PGS cutpoints."""
    t = d.role.eq("test").to_numpy()
    fit = d.role.eq("fit").to_numpy()
    v = d[t].copy()
    v["prediction"] = pred[winner]
    v["equal_prediction"] = pred["equal_pgs"]
    v["weighted_event"] = v.w * v.case
    rows = []
    for j, key in enumerate(u["names"][8 : 8 + u["g"].shape[1]]):
        low, high = np.quantile(u["g"][fit, j], [0.2, 0.8])
        if high <= low:
            continue
        v["genetic_band"] = np.array(["bottom20", "middle60", "top20"])[
            np.digitize(u["g"][t, j], [low, high])
        ]
        for k, n in enumerate(SCORES + ["mean"]):
            value = 1 - (u["x"][t, k] if k < 8 else u["mean"][t])
            v["health_band"] = np.array(["low", "intermediate", "high"])[
                np.digitize(np.round(value, 7), [0.5, 0.8])
            ]
            for (a, b), r in v.groupby(["genetic_band", "health_band"]):
                if r.case.sum() < 10 or r.control.sum() < 10 or len(r) < 30:
                    continue
                risk = r.weighted_event.sum() / r.w.sum()
                se = (
                    robust_scores(
                        np.ones((len(r), 1)),
                        r.w.to_numpy() * (r.case.to_numpy() - risk),
                        r.group.to_numpy(),
                    )[0]
                    / r.w.sum()
                )
                rows.append(
                    dict(
                        score=key,
                        component=n,
                        PGS_group=a,
                        health_group=b,
                        N=len(r),
                        events=int(r.case.sum()),
                        age=r.age.mean(),
                        female_fraction=r.sex.eq(0).mean(),
                        observed_risk=risk,
                        lo=max(0, risk - 1.96 * se),
                        hi=min(1, risk + 1.96 * se),
                        equal_predicted=r.equal_prediction.mean(),
                        locked_predicted=r.prediction.mean(),
                    )
                )
    if rows:
        pd.DataFrame(rows).to_csv(out / "health_pgs_grid.csv", index=False)

