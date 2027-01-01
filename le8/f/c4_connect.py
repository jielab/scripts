"""Molecular explanation, separated from primary risk fitting.
Risk models are already frozen. No disease prediction is fitted here.
Measured assay values may be targets, or used in validation moment tests.
"""

import json
import numpy as np
import pandas as pd
from scipy.stats import t as tdist, norm
from sklearn.cluster import KMeans, MiniBatchKMeans
from sklearn.decomposition import PCA
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.linear_model import Ridge
from metrics import bh, standardize, final_r2, robust_scores
from predict import joined
from cohort import SCORES, load_biom


def residual(d, x):
    return x - d @ (np.linalg.pinv(d.T @ d, rcond=1e-8) @ (d.T @ x))


def molecular_pillars(u, rows, discovery):
    """Control for age, sex, deprivation and PCs. Remove main effects from products."""
    c = joined(np.ones(len(rows)), u["c"][rows]).astype(float)
    z = u["z"][rows,:9].astype(float)
    core = [i for i,(kind,_,_) in enumerate(u["labels"]) if kind!="sleep_by_alcohol"]
    zz = u["pairs"][rows][:,core].astype(float)
    # Three non-compensation terms beyond flexible main effects.
    failures = joined(u["worst"][rows],u["zero"][rows]>=2,
                      (u["x"][rows,4]==1)&(u["x"][rows,7]==1))
    zz = joined(zz,failures)
    cf = joined(c, u["principal"][rows]).astype(float)

    def adjust(x, y):
        b = np.linalg.pinv(x[discovery].T @ x[discovery], rcond=1e-8) @ (
            x[discovery].T @ y[discovery]
        )
        return standardize(y - x @ b, discovery)

    p = joined(adjust(c, z), adjust(cf, zz))
    labels = u["names"][:9]+[a+"*"+b for kind,a,b in u["labels"] if kind!="sleep_by_alcohol"]
    labels += ["penalty*worst","penalty*two_zero","penalty*bmi_bp_zero"]
    # Alcohol terms adjust the regressions; they do not become ninth health components.
    eligible = [
        i
        for i, k in enumerate(labels)
        if not k.startswith("alcohol_") and p[discovery, i].std() > 1e-6
    ]
    return p[:, eligible], np.array(labels)[eligible], cf


def screen(x, p, labels, C, full, h1, h2):
    """Each half refits its own nuisance regressions. Products condition on main effects."""
    single = np.array(["*" not in s for s in labels])
    stats = []
    for mask in (h1, h2):
        r = np.zeros((len(labels), x.shape[1]))
        pv = np.ones_like(r)
        for cols, design in ((single, C), (~single, full)):
            if not cols.any():
                continue
            control = design[mask].astype(float)
            df = mask.sum() - np.linalg.matrix_rank(control) - 1
            if df < 20:
                continue
            inv = np.linalg.pinv(control.T @ control, rcond=1e-8)

            def res(v):
                return v - control @ (inv @ (control.T @ v))

            a = res(p[mask][:, cols].astype(float))
            den = np.sqrt((a * a).sum(0))[:, None]
            for start in range(0, x.shape[1], 128):
                b = res(x[mask, start : start + 128].astype(float))
                corr = (a.T @ b) / np.maximum(den * np.sqrt((b * b).sum(0)), 1e-12)
                r[cols, start : start + 128] = np.clip(corr, -0.999999, 0.999999)
            pv[cols] = 2 * tdist.sf(abs(r[cols]) * np.sqrt(df / (1 - r[cols] ** 2)), df)
        stats.append((r, pv))
    r1, q1 = stats[0]
    r2, q2 = stats[1]
    pv = np.where(r1 * r2 > 0, np.maximum(q1, q2), 1.0)
    return r1, r2, bh(pv.ravel()).reshape(pv.shape)


def preprocess(x, train):
    z = np.empty_like(x, dtype="float32")
    valid = np.zeros(x.shape[1], bool)
    params = []
    for j in range(x.shape[1]):
        v = x[:, j].astype(float)
        k = v[train]
        ok = np.isfinite(k)
        if ok.mean() < 0.8:
            continue
        k = k[ok]
        med = float(np.median(k))
        mu = float(k.mean())
        sd = float(k.std())
        if sd < 1e-9:
            continue
        valid[j] = True
        z[:, j] = np.clip((np.where(np.isfinite(v), v, med) - mu) / sd, -6, 6)
        params.append((j, mu, sd, med, 1 - ok.mean()))
    return z[:, valid], valid, params


def panels(x, p, labels, r1, r2, q, train, k, budget, seed):
    # NS is blind to LE8, PGS and disease, including assignment to latent groups.
    rng = np.random.default_rng(seed)
    tr = rng.choice(np.flatnonzero(train), size=min(train.sum(), 4000), replace=False)
    sub = x[tr]
    pca = PCA(
        n_components=min(16, len(tr) - 1, x.shape[1] - 1),
        svd_solver="randomized",
        random_state=seed,
    ).fit(sub)
    loading = pca.components_.T * np.sqrt(pca.explained_variance_)
    unsupervised = np.argsort(-np.sum(loading**2, axis=1), kind="stable")
    strength = np.minimum(abs(r1), abs(r2)) * ((q < 0.05) & (r1 * r2 > 0))
    eligible = strength.max(0) > 0
    outside = unsupervised[~eligible[unsupervised]]

    def balance(values):
        top = np.argmax(values, axis=0)
        selected = values.max(0) > 0
        queues = []
        for i in range(len(labels)):
            ix = np.flatnonzero(selected & (top == i))
            if len(ix):
                queues.append(ix[np.argsort(-values[i, ix])])
        queues.sort(key=lambda z: -values[:, z[0]].max())
        order = [
            z[j] for j in range(max(map(len, queues), default=0)) for z in queues if len(z) > j
        ]
        return top, order

    best, ranked = balance(strength)
    # Restrictions on the joint screen. All use the same joint multiplicity correction.
    axes = {
        "LE8_main": np.array([s in SCORES for s in labels]),
        "LE8_pairs": np.array([".pgs" not in s and "alcohol" not in s and not s.startswith("penalty*") for s in labels]),
        "PGS_only": np.array([s.endswith(".pgs") and "*" not in s for s in labels]),
    }
    available = {}
    B = min(len(ranked), budget)
    if len(outside)>=k:
        B=min(B,len(outside))  # equal marker budget including complement when estimable
    sets = {}
    if B >= k:
        sets["NS"] = unsupervised[:B]
        sets["YS"] = np.array(ranked[:B])
        sets["YS_blind"] = sets["YS"].copy()
        plus = min(B - k + 1, max(1, round(B * 0.2)))
        if len(outside) >= plus and B > plus:
            sets["hybrid"] = np.r_[ranked[: B - plus], outside[:plus]].astype(int)
        if len(outside) >= B:
            sets["YSP"] = outside[:B]
        # A secondary disjoint panel if the strict YSP pool is too small.
        # It is not YSP: its members can have replicated pillar associations.
        reserve=unsupervised[~np.isin(unsupervised,sets["YS"])]
        if len(reserve)>=B and "YSP" not in sets:
            sets["reserve"]=reserve[:B]
        for key, mask in axes.items():
            _, choices = balance(strength * mask[:, None])
            available[key] = len(choices)
            if len(choices) >= B:
                sets[key] = np.asarray(choices[:B], int)
    return sets, eligible, loading, best, strength, axes, available


def cluster(x, ix, eligible, name, loading, signature, train, k, seed, feat):
    # Supervised markers cluster by signed multivariate pillar profiles.
    # YSP markers have a separate unsupervised group in the hybrid.
    isplus = ~eligible[ix] if name == "hybrid" else np.zeros(len(ix), bool)
    split = (
        [(ix, k, name in ("YS", "LE8_main", "LE8_pairs", "PGS_only"))]
        if name != "hybrid"
        else [(ix[~isplus], k - 1, True), (ix[isplus], 1, False)]
    )
    scores = []
    members = []
    for subset, nc, supervised in split:
        if len(subset) < nc:
            raise ValueError("Too few markers for matched groups")
        z = signature[subset] if supervised else loading[subset]
        z = z / np.maximum(np.linalg.norm(z, axis=1, keepdims=True), 1e-9)
        orient = np.sign(z[np.arange(len(z)), np.argmax(abs(z), axis=1)])
        z = z * np.where(orient == 0, 1, orient)[:, None]
        if len(np.unique(z, axis=0)) < nc:
            raise ValueError("Degenerate proxy group")
        groups = KMeans(n_clusters=nc, n_init=15, random_state=seed).fit_predict(z)
        if len(np.unique(groups)) != nc:
            raise ValueError("Degenerate proxy group")
        for j in range(nc):
            select = subset[groups == j]
            zz = x[:, select].astype(float)
            mean = zz[train].mean(0)
            zz -= mean
            cov = zz[train].T @ zz[train] / train.sum()
            eigen, V = np.linalg.eigh(cov)
            l = V[:, -1]
            l *= np.sign(l[np.argmax(abs(l))])
            l = l / np.sqrt(max(1e-9, eigen[-1]))
            module = name + "_" + str(len(scores) + 1)
            scores.append(zz @ l)
            for f, coef, center in zip(select, l, mean):
                members.append(
                    dict(
                        panel=name,
                        module=module,
                        feature=feat[f],
                        loading=coef,
                        center=center,
                        in_supervised_pool=bool(eligible[f]),
                        basis="pillar" if supervised else "molecular",
                    )
                )
    return np.column_stack(scores), members


def profile_matches(d, u, rows, train, test, scores, labels, out, seed, k):
    """Real participants only. Compare matched compositions within similar total-score strata."""
    t = d.iloc[rows].reset_index(drop=True)
    z = u["z"][rows,:9]
    alg = MiniBatchKMeans(n_clusters=k, n_init=10, batch_size=1024, random_state=seed).fit(z[train])
    groups = alg.predict(z)
    v = t.loc[test].copy()
    v["profile"] = groups[test]
    if "w" in v:
        v["weighted_event"] = v.case*v.w
    v["total"] = np.round(800 * (1 - u["mean"][rows[test]]), 6)
    v["age5"] = v.age // 5
    v["pgs3"] = np.digitize(u["own"][rows[test]], np.quantile(u["own"][rows[train]], [0.2, 0.8]))
    for j, n in enumerate(labels):
        v[n] = scores[test, j]
    stats = []
    profile_cols = [s + ".pts" for s in SCORES] + [s for s in u["names"] if s.endswith(".pgs")]
    for g, a in v.groupby("profile"):
        if len(a) < 30:
            continue
        stats.append(dict(profile=g,N=len(a),events=a.case.sum(),
                     observed_risk=a.weighted_event.sum()/a.w.sum() if "w" in a and a.case.sum()>=10 and a.w.sum()>0 else np.nan,
                     **a[profile_cols + labels].mean().to_dict()))
    if stats:
        pd.DataFrame(stats).to_csv(out / "exposure_profiles.csv", index=False)
    smoking = v.current_smoker if "current_smoker" in v else v["smoke.pts"].eq(0)
    cases = [
        (
            "PA100_smoker_vs_BMI0_sleep100",
            v["pa.pts"].eq(100) & smoking,
            v["bmi.pts"].eq(0) & v["sleep.pts"].eq(100),
        )
    ]
    cases.append(
        (
            "any_zero_vs_none",
            v[[s + ".pts" for s in SCORES]].min(axis=1).eq(0),
            v[[s + ".pts" for s in SCORES]].min(axis=1).gt(0),
        )
    )
    cases.append(("BMI_BP_both_zero_vs_neither", v["bmi.pts"].eq(0)&v["bp.pts"].eq(0),
                  v["bmi.pts"].gt(0)&v["bp.pts"].gt(0)))
    ans = []
    for name, a, b in cases:
        keep = a ^ b
        sub = v[keep].copy()
        sub["arm"] = a[keep].astype(int)
        keys = ["total", "sex", "age5", "pgs3"]
        means = sub.groupby(keys + ["arm"])[labels].mean().reset_index()
        means["n"] = sub.groupby(keys + ["arm"]).size().to_numpy()
        common = means[means.arm == 1].merge(means[means.arm == 0], on=keys, suffixes=("_1", "_0"))
        common=common[(common.n_1>=2)&(common.n_0>=2)].copy()
        weight = np.minimum(common.n_1, common.n_0)
        if weight.sum() < 20:
            ans.append(dict(contrast=name, status="insufficient matched support",supported_strata=len(common),matched_mass=int(weight.sum())))
            continue
        for lab in labels:
            delta = np.average(common[lab + "_1"] - common[lab + "_0"], weights=weight)
            # Conditional on the observed matched strata and their overlap weights.
            z=sub[keys+["group","arm",lab]].merge(common[keys+["n_1","n_0",lab+"_1",lab+"_0"]],on=keys,how="inner")
            imp=np.minimum(z.n_1,z.n_0)/weight.sum()*np.where(z.arm==1,
                 (z[lab]-z[lab+"_1"])/z.n_1,-(z[lab]-z[lab+"_0"])/z.n_0)
            se=np.linalg.norm(np.bincount(pd.factorize(z.group)[0],weights=imp))
            ans.append(
                dict(
                    contrast=name,p=2*norm.sf(abs(delta/se)) if se>0 else np.nan,
                    lower=delta-1.96*se,upper=delta+1.96*se,
                    status="descriptive",
                    module=lab,supported_strata=len(common),
                    matched_mass=int(weight.sum()),
                    difference_sd=delta,
                )
            )
    pd.DataFrame(ans).to_csv(out / "matched_profiles.csv", index=False)


def explain(layer, d, u, primary, opts, out, tmp, bridge, assays=None, store=None):
    out.mkdir(exist_ok=True)
    rows, raw, names, source, covered = load_biom(opts.data, layer, d, tmp,coverage=True)
    if layer=="prot" and store is not None:
        store["_covered"]=covered
    sub = d.iloc[rows].reset_index(drop=True)
    code = sub.role_code.to_numpy()
    discovery = code < 300
    h1 = code < 150
    h2 = (code >= 150) & discovery
    evals = code >= 800
    if min(h1.sum(), h2.sum(), evals.sum()) < 100:
        return "insufficient_platform_participants"
    x, keep, prep = preprocess(raw, discovery)
    measured=np.isfinite(raw[:,keep]) if layer=="prot" else None
    del raw
    if x.shape[1] < opts.modules:
        return "insufficient_features"
    df = pd.DataFrame(prep, columns=["idx", "mean", "sd", "median", "missing"])
    df["feature"] = names[keep]
    df.drop(columns="idx").to_csv(out / "assay_processing.csv", index=False)
    names = names[keep]
    p, labels, full = molecular_pillars(u, rows, discovery)
    basic = joined(np.ones(len(rows)), u["c"][rows]).astype(float)
    # One representative per family for screening. Partitioning keeps whole families together.
    reps = ~sub.group.duplicated().to_numpy()
    h1 &= reps
    h2 &= reps
    if min(h1.sum(), h2.sum()) < 100:
        return "insufficient_screen_families"
    r1, r2, q = screen(x, p, labels, basic, full, h1, h2)
    del full
    i, j = np.where(q < 0.05)
    pd.DataFrame(
        dict(pillar=labels[i], feature=names[j], r1=r1[i, j], r2=r2[i, j], q=q[i, j])
    ).to_csv(out / "pillar_edges.csv", index=False)
    sets, eligible, load, best, strength, axes, available = panels(
        x, p, labels, r1, r2, q, discovery, opts.modules, opts.budget, opts.seed
    )
    pd.DataFrame(
        dict(
            feature=names,
            eligible=eligible,
            top_pillar=np.where(eligible, labels[best], ""),
            max_strength=strength.max(0),
            min_q=q.min(0),
        )
    ).to_csv(out / "marker_pool.csv", index=False)
    meta = dict(
        source=source,
        discovery=int(discovery.sum()),
        test=int(evals.sum()),
        family1=int(h1.sum()),
        family2=int(h2.sum()),
        measured_features=x.shape[1],
        eligible=int(eligible.sum()),
        outside=int((~eligible).sum()),
        budget=len(sets.get("NS", [])),
        modules=opts.modules,
        available=list(sets),
        reserve_definition="Secondary molecular panel outside selected YS, not outside the eligible pool",
        YSP_definition="equal-budget molecular panel outside all replicated YS-eligible markers",
        YSP_support="matched" if "YSP" in sets else "insufficient complement or insufficient YS",
        discovery_uses_disease_labels=False,
        restricted_pool_sizes=available,
        upstream_imputation_possible=".raw." not in source and source.endswith(".rds"),
    )
    (out / "design.json").write_text(json.dumps(meta, indent=2))
    if "YS" not in sets:
        return "insufficient_replicated_markers"
    # Nuisance models use only discovery rows. The development outcomes play no part
    # in feature screens, unsupervised or supervised clustering, or distillation.
    allmods = []
    names_mod = []
    allmembers = []
    ranges = {}
    reconstruction = []
    errors = {}
    sign = (r1 + r2).T * 0.5
    for key, ix in sets.items():
        signature = sign[:, axes[key]] if key in axes else sign
        try:
            score, mem = cluster(
                x, ix, eligible, key, load, signature, discovery, opts.modules, opts.seed, names
            )
        except ValueError as exc:
            if str(exc) != "Degenerate proxy group":
                raise
            if key in ("NS", "YS", "YS_blind"):
                return "degenerate_proxy_clusters"
            meta.setdefault("skipped", {})[key] = str(exc)
            continue
        ranges[key] = slice(len(names_mod), len(names_mod) + opts.modules)
        labs = [key + "_" + str(i + 1) for i in range(opts.modules)]
        names_mod.extend(labs)
        allmods.append(score)
        allmembers.extend(mem)
        residual_scores = standardize(residual_fit(basic, score, discovery), discovery)
        # Explain targets with equal-dimensional molecular group summaries.
        reg = Ridge(alpha=discovery.sum() * 0.01).fit(residual_scores[discovery], p[discovery])
        proxy = reg.predict(residual_scores[evals])
        vals = final_r2(p[evals], proxy, p[discovery].mean(0))
        errors[key] = np.square(p[evals] - proxy).astype("float32")
        for target, r in zip(labels, vals):
            reconstruction.append(
                dict(
                    panel=key,
                    pillar=target,
                    r2=r,
                    family=(
                        "single"
                        if target in SCORES
                        else (
                            "PGS"
                            if target.endswith(".pgs") and "*" not in target
                            else "interaction"
                        )
                    ),
                )
            )
    meta["available"] = list(ranges)
    if "YSP" not in ranges:
        meta["YSP_support"]="insufficient complement or degenerate clusters"
    (out / "design.json").write_text(json.dumps(meta, indent=2))
    modules = np.column_stack(allmods)
    if assays is not None:
        assays[layer]=(np.asarray(rows),modules[:,ranges['YS']].copy())
    pd.DataFrame(allmembers).to_csv(out / "module_members.csv", index=False)
    fidel = pd.DataFrame(reconstruction)
    fidel["delta_vs_NS"] = fidel.r2 - fidel.pillar.map(
        fidel[fidel.panel == "NS"].set_index("pillar").r2
    )
    fidel.to_csv(out / "pillar_recovery.csv", index=False)
    fidel.groupby(["panel", "family"]).agg(
        mean_R2=("r2", "mean"),
        mean_delta=("delta_vs_NS", "mean"),
        positive=("delta_vs_NS", lambda x: (x > 0).sum()),
        n=("r2", "size"),
    ).reset_index().to_csv(out / "explanation.csv", index=False)
    paired_recovery(
        labels, errors, (p[evals] - p[discovery].mean(0)) ** 2, sub.group.to_numpy()[evals], out
    )
    profile_matches(d, u, rows, discovery, evals, modules, names_mod, out, opts.seed, opts.modules)
    # Opposite direction: distal composition -> covariate-adjusted module.
    # Compare against the same tree learner seeing only average health and PGS.
    zmod=standardize(residual_fit(basic,modules,discovery),discovery)
    features=joined(u["z"][rows,:9],u["stats"][rows])
    total=joined(u["mean"][rows],u["own"][rows])
    reference=zmod[discovery].mean(0)
    gen=np.zeros_like(zmod[evals])
    base=np.zeros_like(gen)
    for key,sl in ranges.items():
        for xx,dest in ((features,gen),(total,base)):
            estimator=ExtraTreesRegressor(n_estimators=opts.trees,max_depth=10,
                     min_samples_leaf=max(15,int(discovery.sum()*.001)),max_features=.75,
                     n_jobs=min(opts.cores,10),random_state=opts.seed)
            estimator.fit(xx[discovery],zmod[discovery,sl])
            dest[:,sl]=estimator.predict(xx[evals])
    target=zmod[evals]
    r2=final_r2(target,gen,reference)
    r0=final_r2(target,base,reference)
    pd.DataFrame(dict(module=names_mod,distal_to_module_test_R2=r2,
                   mean_pgs_to_module_R2=r0,delta_R2=r2-r0)).to_csv(out/"proxy_fidelity.csv",index=False)
    # Does a YS module still align with distal composition at the same point total?
    # TEST-only validation moment, not a regression for predicting disease.
    within_profiles(sub[evals],u["mean"][rows[evals]],u["own"][rows[evals]],target,
                    gen,base,names_mod,out)
    held=rows[evals]
    # Only aggregate summaries are written. Participant-level modules never leave memory.
    chosen=np.array([i for i,k in enumerate(names_mod) if k.rsplit("_",1)[0] in ("YS","NS","YSP")],int)
    bridge[layer]=(held,np.asarray(names_mod)[chosen],target[:,chosen],gen[:,chosen])
    import deep
    expected=None if primary is None else pd.Series(primary,index=np.flatnonzero(d.role.eq("test").to_numpy())).loc[held].to_numpy()
    shared=None
    if store is not None:
        bank={key:modules[:,slice_].astype('float32') for key,slice_ in ranges.items()
              if key in ('YS','NS','YS_blind','YSP')}
        if layer=='prot' and opts.protein_source!='off':
            import projection
            tokens,shared,ref,scope=projection.score_panel(opts,opts.endpoint['trait'],sub,names,names[sets['YS']])
            extra,_=projection.paired_modules(opts,sub,rows,u,x,names,measured,discovery,evals,
                     p,labels,h1,h2,basic,tokens,shared,ref,scope,out,expected)
            bank.update(extra)
        if getattr(opts,'extended',False):
            import challenge
            challenge.run_platform(layer,d,u,np.asarray(rows),x,names,bank,pd.DataFrame(allmembers),
                                   labels,sign,opts,out)
            challenge.stability(d,u,np.asarray(rows),x,names,bank['YS'],pd.DataFrame(allmembers),opts,out)
        store[layer]=(np.asarray(rows),bank)
    deep.molecular_check(layer,sub,rows,u,x,names,measured,discovery,evals,labels,p,
        pd.DataFrame(allmembers),modules,names_mod,expected,opts,out,shared)
    if primary is None:
        return "recovery_only_sparse_risk_endpoint"
    expected=pd.Series(primary,index=np.flatnonzero(d.role.eq("test").to_numpy())).loc[held].to_numpy()
    if sub.loc[evals,"case"].sum()<20 or sub.loc[evals,"control"].sum()<20:
        return "recovery_only_sparse_module_outcomes"
    path_checks(sub[evals],target,gen,p[evals],labels,names_mod,expected,u["c"][held],out)
    return "ok" if "YSP" in ranges else "ok_without_YSP"


def within_profiles(held,mean,own,target,gen,base,labels,out):
    keys=pd.MultiIndex.from_arrays([np.round(800*(1-mean),6),held.sex,held.age//5,
                                    np.digitize(own,[-1,0,1])])
    codes=pd.factorize(keys)[0]
    freq=np.bincount(codes)
    ok=freq[codes]>=2
    def demean(a):
        means=np.column_stack([np.bincount(codes,weights=v)/freq for v in a.T])
        return (a-means[codes])[ok]
    if ok.sum()<50:
        pd.DataFrame([dict(status="insufficient overlap",N=ok.sum())]).to_csv(out/"profile_modules.csv",index=False)
        return
    a,b,c=map(demean,(target,gen,base))
    den=(a*a).sum(0)
    diff=(a-c)**2-(a-b)**2
    est=diff.sum(0)/np.where(den>1e-9,den,np.nan)
    influence=(diff-a*a*est)/np.where(den>1e-9,den,np.nan)
    se=robust_scores(influence,np.ones(ok.sum()),held.group.to_numpy()[ok])
    pv=2*norm.sf(abs(est/np.where(se>0,se,np.nan)))
    pd.DataFrame(dict(module=labels,N=ok.sum(),strata=(freq>=2).sum(),within_delta_R2=est,
                      lower=est-1.96*se,upper=est+1.96*se,p=pv,q=bh(pv))).to_csv(out/"profile_modules.csv",index=False)


def residual_fit(c, x, mask):
    return x - c @ np.linalg.lstsq(c[mask], x[mask], rcond=1e-8)[0]


def path_checks(held, measured, inferred, pillars, targets, labs, expected, clinical, out):
    """Two descriptive moments only. Product is not a natural indirect effect."""
    y = held.case.to_numpy()
    w = held.w.to_numpy()
    idx = np.ones(len(y), bool)
    m = standardize(residual(joined(np.ones(len(y)), clinical).astype(float), measured), idx)
    innovation = standardize(residual(joined(np.ones(len(y)),clinical).astype(float),measured-inferred),idx)
    residual_y = y - expected
    pa=standardize(pillars,idx)
    a=pa.T@m/len(y)
    b = innovation.T @ (w * residual_y) / w.sum()
    influence = w[:, None] * (innovation * residual_y[:, None] - b)
    se = robust_scores(influence, np.ones(len(w)), held.group.to_numpy()) / w.sum()
    sig = 2 * norm.sf(abs(b / np.where(se > 0, se, np.nan)))
    tab = pd.DataFrame(dict(module=labs, residual_covariance=b, cluster_se=se, p=sig, q=bh(sig)))
    tab.to_csv(out / "module_risk_residual.csv", index=False)
    data = []
    for j, mod in enumerate(labs):
        # For each pillar/module pair test BOTH alignment and residual association.
        psi=pa*m[:,j,None]-.5*a[:,j]*(pa**2+m[:,j,None]**2)
        ase=robust_scores(psi,np.ones(len(y)),held.group.to_numpy())/len(y)
        ap=2*norm.sf(abs(a[:,j]/np.where(ase>0,ase,np.nan)))
        for i, key in enumerate(targets):
            data.append(
                dict(
                    module=mod,
                    pillar=key,
                    validation_alignment=a[i, j],
                    alignment_p=ap[i],residual_p=sig[j],p=np.maximum(ap[i],sig[j]),
                    residual_covariance=b[j],
                    descriptive_product=a[i, j] * b[j],
                    causal_identified=False,
                )
            )
    table=pd.DataFrame(data)
    table["q"]=bh(table.p)
    table.to_csv(out/"group_paths.csv",index=False)


def extra_contrasts(sets):
    return [
        (a, b)
        for a, b in [
            ("hybrid", "YS"),
            ("YS", "reserve"),
            ("YS", "LE8_pairs"),
            ("YS", "PGS_only"),
            ("LE8_pairs", "LE8_main"),
        ]
        if a in sets and b in sets
    ]


def paired_recovery(labels, errors, den, group, out):
    """Paired delta-method intervals for mean differences of held-out R² by family of pillars."""
    sets = np.array(
        ["single" if s in SCORES else "PGS" if "*" not in s else "interaction" for s in labels]
    )
    comparisons = [(k, "NS") for k in errors if k != "NS"] + [("YS", "YS_blind")]
    comparisons.extend(extra_contrasts(errors))
    result = []
    for a, b in comparisons:
        for family in ("single", "PGS", "interaction"):
            sel = (sets == family) & (den.sum(0) > 1e-8)
            if not sel.any():
                continue
            y = den[:, sel].astype(float)
            diff = errors[b][:, sel].astype(float) - errors[a][:, sel]
            delta = diff.sum(0) / y.sum(0)
            psi = ((diff - y * delta) / y.sum(0)).mean(1)
            se = robust_scores(psi[:, None], np.ones(len(psi)), group)[0]
            result.append(
                dict(
                    panel=a,
                    reference=b,
                    family=family,
                    n_pillars=len(delta),
                    mean_delta_R2=delta.mean(),
                    lower=delta.mean() - 1.96 * se,
                    upper=delta.mean() + 1.96 * se,
                    p=2 * norm.sf(abs(delta.mean() / se)) if se else np.nan,
                )
            )
    table = pd.DataFrame(result)
    if len(table):
        table["q"] = bh(table.p)
    table.to_csv(out / "paired_recovery.csv", index=False)


def cross_platform(bridge,d,out):
    """Concordance of independent assay modules on overlapping validation families."""
    if set(bridge)!={"prot","met"}: return "unavailable"
    ii,prot,x,gx=bridge["prot"]
    jj,met,y,gy=bridge["met"]
    common,a,b=np.intersect1d(ii,jj,return_indices=True,assume_unique=True)
    if len(common)<100:
        return "insufficient_overlap"
    family=d.group.to_numpy()[common]
    if len(np.unique(family))<80:
        return "insufficient_families"
    def z(t):
        return (t-t.mean(0))/np.where(t.std(0)>1e-7,t.std(0),np.nan)
    x,y,gx,gy=z(x[a]),z(y[b]),z(gx[a]),z(gy[b])
    results=[]
    for j,nm in enumerate(prot):
        panel=nm.rsplit("_",1)[0]
        cols=np.array([k.rsplit("_",1)[0]==panel for k in met])
        if not cols.any():continue
        xy=x[:,j,None]*y[:,cols]
        r=xy.mean(0)
        influence=xy-.5*r*(x[:,j,None]**2+y[:,cols]**2)
        se=robust_scores(influence,np.ones(len(common)),family)/len(common)
        p=2*norm.sf(abs(r/np.where(se>0,se,np.nan)))
        fitted=(gx[:,j,None]*gy[:,cols]).mean(0)
        for k,other in enumerate(met[cols]):
            results.append(dict(panel=panel,protein_module=nm,metabolite_module=other,N=len(common),
                measured_r=r[k],lower=max(-1,r[k]-1.96*se[k]),upper=min(1,r[k]+1.96*se[k]),
                p=p[k],distal_fitted_r=fitted[k],same_direction=bool(fitted[k]*r[k]>0)))
    table=pd.DataFrame(results)
    table["q"]=bh(table.p)
    table.to_csv(out/"cross_platform.csv",index=False)
    return "ok"
