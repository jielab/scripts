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
    basic_legacy = c[:, :5]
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
        legacy=basic_legacy,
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
        raw=raw_array,
        raw_names=list(raw),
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
        bounds=[(None, None)] * (p - 8) + [(0, None)] * 8,
        options={"maxiter": 350, "ftol": 1e-11, "gtol": 1e-7},
    )
    if not opt.success:
        raise ValueError("Weight estimation failed")
    b = opt.x[-8:]
    return b / b.sum() if b.sum() > 1e-8 else np.repeat(1 / 8, 8)


def candidates(u, weights):
    c, x, g, a = u["c"], u["x"], u["g"], u["a"]
    avg, zero = u["mean"], u["zero"]
    base = joined(c, g)
    yield "pure_equal", joined(avg)
    yield "pure_genetics", g
    yield "pure_equal_pgs", joined(avg, g)
    yield "pure_nonlinear_interactions", joined(
        curve(x),
        g,
        np.maximum(g, 0),
        u["stats"],
        u["pairs"][:, [i for i, info in enumerate(u["labels"]) if info[0] != "sleep_by_alcohol"]],
    )
    yield "clinical", c
    yield "equal", joined(c, avg)
    yield "pgs_only", base
    yield "equal_own_pgs", joined(c, avg, u["own"])
    yield "equal_all_pgs", joined(base, avg)
    yield "equal_all_pgs_alcohol", joined(base, avg, a)
    if u["raw"].shape[1]:
        yield "clinical_measured_raw", joined(u["legacy"], x, u["raw"])
        yield "raw_all_pgs_alcohol", joined(base, avg, u["rich"], a)
        yield "raw_components_all_pgs", joined(base, x, u["rich"], a)
    if u["raw"].shape[1]:
        yield "clinical_measured_raw_pgs", joined(base, x, u["raw"], a)
    yield "weighted", joined(base, x @ weights)
    yield "free_weights", joined(base, x)
    yield "weakest", joined(base, u["worst"])
    yield "fail_one", joined(base, np.where(zero > 0, 1, avg))
    yield "fail_two", joined(base, np.where(zero >= 2, 1, avg))
    yield "graded_penalty", joined(
        base, np.minimum(1, avg + 0.20 * zero + 0.05 * (u["poor"] - zero))
    )
    yield "weakest_plus", joined(base, avg, u["stats"])
    yield "nonlinear_no_alcohol", joined(base, curve(x), np.maximum(g, 0), u["stats"])
    yield "nonlinear", joined(c, u["principal"], u["stats"])
    yield "all_interactions", joined(c, u["principal"], u["stats"], u["pairs"])
    yield "boost_additive", joined(base, x, a)
    yield "boost_interactions", joined(base, x, a, u["stats"])
    yield "boost_deep", joined(base, x, a, u["stats"])
    if u["raw"].shape[1]:
        yield "boost_raw_components", joined(base, x, u["rich"], a, u["stats"])
        yield "boost_raw_additive", joined(base, x, u["rich"], a)


def locked(d, u, pgs, opt, out):
    y = d.case.to_numpy()
    w = d.w.to_numpy()
    fit, tune, cal, test = [d.role.eq(r).to_numpy() for r in ["fit", "tune", "calibrate", "test"]]
    weights = nonnegative_weights(u["c"], u["g"], u["x"], y, w, fit)
    pd.DataFrame(dict(component=SCORES, weight=weights)).to_csv(out / "weights.csv", index=False)
    board = []
    pred = {}
    valid = {}
    # Only development AUC chooses the method. The calibration partition is separate.
    for name, x in candidates(u, weights):
        if name.startswith("boost_"):
            k = {
                "boost_additive": 1,
                "boost_interactions": 3,
                "boost_deep": 5,
                "boost_raw_components": 4,
                "boost_raw_additive": 1,
            }[name]
            m = HistGradientBoostingClassifier(
                learning_rate=0.055,
                max_iter=opt.iterations,
                max_leaf_nodes=min(2**k, 23),
                max_depth=k,
                min_samples_leaf=max(40, int(fit.sum() * 0.0007)),
                l2_regularization=4.0,
                early_stopping=False,
                random_state=opt.seed,
            )
            use = fit & (w > 0)
            m.fit(x[use], y[use], sample_weight=w[use])
            z = m.decision_function(x[~fit])
        else:
            z = logistic(x, y, w, fit, ~fit, C=0.015 if name == "all_interactions" else 0.1)
        z0 = np.full(len(d), np.nan)
        z0[~fit] = z
        va = auc(y[tune], w[tune], z0[tune])
        ic, sl = platt(y[cal], w[cal], z0[cal])
        ok = np.isfinite(ic + sl) and sl > 0
        if not ok:
            ic, sl = 0.0, 1.0
        pred[name] = expit(ic + sl * np.clip(z0[test], -25, 25))
        controls = {
            "clinical",
            "equal",
            "pgs_only",
            "equal_own_pgs",
            "equal_all_pgs",
            "equal_all_pgs_alcohol",
            "clinical_measured_raw",
            "clinical_measured_raw_pgs",
            "raw_components_all_pgs",
            "raw_all_pgs_alcohol",
            "boost_raw_additive",
        }
        if name.startswith("pure_"):
            controls.add(name)
        if name not in controls and np.isfinite(va):
            valid[name] = va
        board.append(
            dict(
                model=name,
                inputs=x.shape[1],
                tuning_AUC=fmt(va),
                calibration_ok=ok,
                intercept=ic,
                slope=sl,
                eligible=name not in controls,
            )
        )
    winner = max(valid, key=valid.get)
    for row in board:
        row["locked"] = row["model"] == winner
    pd.DataFrame(board).to_csv(out / "development.csv", index=False)
    # Gate is signed before any test scores are evaluated.
    gate = bool(valid[winner] > 0.80)
    metadata = dict(
        winner=winner,
        tune_AUC=fmt(valid[winner]),
        tuning_gate=gate,
        genes=pgs,
        raw_controls=u["raw_names"],
        raw_extensions=u["rich_names"],
        alcohol=u["alc"],
        model_type="10 year IPCW risk" if opt.horizon == 10 else "fixed horizon IPCW",
        selection="maximum tuning AUC among prelisted component models",
        features="distal only. No measured molecular predictor.",
    )
    (out / "selection.json").write_text(json.dumps(metadata, indent=2))
    refs = [
        r
        for r in [
            "equal",
            "equal_all_pgs",
            "equal_all_pgs_alcohol",
            "clinical_measured_raw",
            "clinical_measured_raw_pgs",
            "raw_all_pgs_alcohol",
            "raw_components_all_pgs",
            "boost_raw_additive",
            "nonlinear",
            "boost_additive",
        ]
        if r in pred
    ]
    pairs = list(
        dict.fromkeys(
            [(winner, r) for r in refs if r != winner]
            + [
                ("pure_nonlinear_interactions", "pure_equal_pgs"),
                ("pure_equal_pgs", "pure_equal"),
                ("equal_all_pgs", "pure_equal_pgs"),
                ("equal_own_pgs", "equal"),
                ("equal_all_pgs", "equal_own_pgs"),
                ("weighted", "equal_all_pgs"),
                ("fail_one", "equal_all_pgs"),
                ("fail_two", "equal_all_pgs"),
                ("graded_penalty", "equal_all_pgs"),
                ("all_interactions", "nonlinear"),
                ("boost_interactions", "boost_additive"),
            ]
        )
    )
    if "boost_raw_components" in pred:
        pairs += [
            ("boost_raw_components", "boost_raw_additive"),
            ("boost_raw_components", "raw_components_all_pgs"),
        ]
    scores = compare(d[test], pred, list(dict.fromkeys(pairs)), opt.bootstrap, opt.seed, out)
    primary_delta = scores[winner] - scores["equal_all_pgs"]
    same_info = (
        "raw_components_all_pgs"
        if winner == "boost_raw_components"
        else (
            "equal_all_pgs_alcohol"
            if winner
            in {
                "nonlinear",
                "all_interactions",
                "boost_additive",
                "boost_interactions",
                "boost_deep",
            }
            else "equal_all_pgs"
        )
    )
    matched = scores[winner] - scores[same_info]
    report = dict(
        winner=winner,
        matched_control=same_info,
        matched_delta=fmt(matched),
        matched_gain_ge_005=matched >= 0.05,
        pgs_provenance=opt.pgs_provenance,
        overlap_unknown_or_in_sample=opt.pgs_provenance in ("unknown", "in_sample"),
        test_AUC=fmt(scores[winner]),
        test_above_080=scores[winner] > 0.8,
        delta_vs_equal_all_pgs=fmt(primary_delta),
        gain_ge_005=primary_delta >= 0.05,
        delta_vs_equal=fmt(scores[winner] - scores["equal"]),
        tune_above_080=gate,
    )
    if "clinical_measured_raw" in scores:
        report["clinical_measured_AUC"] = fmt(scores["clinical_measured_raw"])
        report["complete_raw_control"] = set(["bmi", "sbp", "hba1c_ngsp", "nonhdl"]) <= set(
            u["raw_names"]
        )
        q = scores[winner] - scores["clinical_measured_raw"]
        report.update(delta_vs_clinical_measured=fmt(q), gain_ge_005_vs_clinical_measured=q >= 0.05)
    report["both_targets_vs_matched"] = bool(scores[winner] > 0.8 and matched >= 0.05)
    report["pure_component_interactions_AUC"] = fmt(scores["pure_nonlinear_interactions"])
    report["pure_equal_with_pgs_AUC"] = fmt(scores["pure_equal_pgs"])
    report["equal_all_pgs_AUC"] = fmt(scores["equal_all_pgs"])
    pd.DataFrame([report]).to_csv(out / "primary.csv", index=False)
    # Evaluated only after ranking and calibration are frozen.
    strata = []
    v = d.loc[test].copy()
    v["pred"] = pred[winner]
    v["decile"] = pd.qcut(v.pred, 10, labels=False, duplicates="drop")
    v["pgs_group"] = np.digitize(u["own"][test], np.quantile(u["own"][fit], [0.2, 0.8]))
    for key in ["sex", "decile", "pgs_group"]:
        for level, t in v.groupby(key):
            if len(t) < 50 or t.case.sum() < 10 or t.control.sum() < 10:
                continue
            strata.append(
                dict(
                    stratum=key,
                    level=level,
                    N=len(t),
                    events=int(t.case.sum()),
                    predicted=t.pred.mean(),
                    observed=(t.case * t.w).sum() / t.w.sum(),
                    AUC=fmt(auc(t.case.to_numpy(), t.w.to_numpy(), t.pred.to_numpy())),
                )
            )
    pd.DataFrame(strata).to_csv(out / "validation_strata.csv", index=False)
    return gate, winner, pred


# Secondary interaction analyses. No result here changes model selection.
from scipy.stats import norm, chi2
from metrics import robust_scores, bh


def score_scan(d, u, out):
    # Separate prespecified one-degree-of-freedom score tests with all nonlinear
    # main effects. Project each product off the null design in the Fisher metric.
    parts = []
    joint = []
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
        Z = u["pairs"][mask].astype(float)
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
        tab = pd.DataFrame(u["labels"], columns=["family", "x", "z"])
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
        groups = list(tab.groupby("family").groups.items())
        bypgs = tab[tab.family == "LE8_by_PGS"].groupby("z").groups
        for g, ix in bypgs.items():
            groups.append(("LE8_by_" + g, ix))
        for label, ix in groups:
            cols = np.array(ix)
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
            np.where(x[:, 4] == 0, 0, np.where(x[:, 4] >= 0.7, 1, -1)),
            smoke.astype(int),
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
    # Component health lead and all six inherited liability groups.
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
    v["equal_risk"] = pred["equal_all_pgs"]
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
        methods = [winner, "equal_all_pgs"]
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
                equal_all_pgs_AUC=fmt(b),
                delta_AUC=fmt(a - b),
                lower=fmt(lo),
                upper=fmt(hi),
                reaches_005=bool(a - b >= 0.05),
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
    v["equal_prediction"] = pred["equal_all_pgs"]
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
