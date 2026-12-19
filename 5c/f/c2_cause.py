"""Two-sample MR sensitivities on marginal, allele-aligned association coefficients."""

from itertools import permutations
import numpy as np
import pandas as pd
from scipy.stats import norm, chi2, t
from gwas import bh


def instruments(o, shared, chrom, a, b, forward):
    i, j = ("1", "2") if forward else ("2", "1")
    k = shared.loc[shared["instrument" + i] & (shared["P" + i] <= o.p_lead)].copy()
    if k.empty:
        return []
    # BETA2 has already been oriented to EA1 even in reverse MR.
    d = pd.DataFrame(
        dict(
            exposure=a,
            outcome=b,
            chr=chrom,
            pos=k.POS,
            snp=k["SNP" + i],
            outcome_id=k["SNP" + j],
            ea=k.EA1,
            nea=k.NEA1,
            exposure_eaf=k["EAF" + i],
            outcome_eaf=k["EAF" + j],
            bx=k["BETA" + i],
            sx=k["SE" + i],
            px=k["P" + i],
            by=k["BETA" + j],
            sy=k["SE" + j],
            py=k["P" + j],
            was_swapped=k.swap,
            strand=k.strand,
        )
    )
    d["F"] = (d.bx / d.sx) ** 2
    d["retained"] = d.F >= 10
    return d.to_dict("records")


def fit(d):
    x = d.bx.to_numpy()
    y = d.by.to_numpy()
    w = 1 / d.sy.to_numpy() ** 2
    n = len(d)
    weights = w * x * x
    num = w * x * y
    den = weights.sum()
    b = num.sum() / den
    q = np.sum(w * (y - b * x) ** 2)
    scale = max(1, q / (n - 1)) if n > 1 else 1
    se = np.sqrt(scale / den)
    info = dict(
        method="IVW_MRE" if n > 1 else "Wald_ratio",
        beta=b,
        se=se,
        p=2 * norm.sf(abs(b / se)),
        lo=b - 1.96 * se,
        hi=b + 1.96 * se,
        min_F=d.F.min(),
        max_weight=weights.max() / den,
        Q=q if n > 1 else np.nan,
        Q_p=chi2.sf(q, n - 1) if n > 1 else np.nan,
    )
    loo = []
    if n > 1:
        for i, v in enumerate(d.snp):
            rest = np.arange(n) != i
            estimate = num[rest].sum() / weights[rest].sum()
            loo.append(dict(omitted=v, beta=estimate, direction_changed=bool(b * estimate <= 0)))
        info["loo_flip"] = any(v["direction_changed"] for v in loo)
    if n >= 3:
        ratio = y / x
        order = np.argsort(ratio)
        grid = (np.cumsum(weights[order]) - 0.5 * weights[order]) / den
        info["weighted_median"] = np.interp(0.5, grid, ratio[order])
        z = np.column_stack([np.ones(n), abs(x)])
        m = (z.T * w) @ z
        if np.linalg.cond(m) < 1e10:
            cov = np.linalg.inv(m)
            v = cov @ (z.T @ (w * y * np.sign(x)))
            res = y * np.sign(x) - z @ v
            stderr = np.sqrt(np.diag(cov) * max(1, np.sum(w * res**2) / (n - 2)))
            info.update(
                egger_beta=v[1],
                egger_se=stderr[1],
                egger_p=2 * t.sf(abs(v[1] / stderr[1]), n - 2),
                egger_intercept=v[0],
                egger_intercept_p=2 * t.sf(abs(v[0] / stderr[0]), n - 2),
            )
    return info, loo


def summarize(o, ivs, metadata, out):
    out.mkdir()
    t = (
        pd.DataFrame(ivs)
        if ivs
        else pd.DataFrame(columns=["exposure", "outcome", "snp", "retained"])
    )
    t.to_csv(out / "instruments.csv", index=False)
    rows = []
    loo = []
    for a, b in permutations(o.Y, 2):
        meta = metadata[a]
        d = t[(t.exposure == a) & (t.outcome == b) & (t.retained == True)]
        z = dict(
            exposure=a,
            outcome=b,
            n=len(d),
            lead_source=meta["lead_source"],
            lead_older=meta["lead_file_older"],
            overlap=o.overlap,
            scale=o.effect_scale,
            p=np.nan,
            causality_established=False,
        )
        if len(d):
            estimates, cases = fit(d)
            z.update(
                estimates,
                status=(
                    "sensitivity_only"
                    if (len(d) < 3 or meta["lead_source"] != "clumps2" or meta["lead_file_older"])
                    else "estimated"
                ),
            )
            for v in cases:
                loo.append(dict(exposure=a, outcome=b, **v))
        else:
            z["status"] = (
                "no_lead_file" if meta["lead_source"] == "absent" else "no_usable_instruments"
            )
        rows.append(z)
    r = pd.DataFrame(rows)
    r["q"] = bh(r.p)
    r.to_csv(out / "mr.csv", index=False)
    pd.DataFrame(
        loo, columns=["exposure", "outcome", "omitted", "beta", "direction_changed"]
    ).to_csv(out / "leave_one_out.csv", index=False)
    return r
