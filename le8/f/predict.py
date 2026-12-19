"""Distal risk models. This module has no molecular data input."""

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
