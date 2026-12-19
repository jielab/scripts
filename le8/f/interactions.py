"""Secondary interaction analyses. No result here changes model selection."""

import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import norm, chi2
from predict import joined, logistic
from metrics import robust_scores, bh, standardize, fmt
from cohort import SCORES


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
