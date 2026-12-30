"""Shared routines for genetics."""

# Two-sample MR sensitivities on marginal, allele-aligned association coefficients.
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


# Dense single-signal ABF colocalisation and a conditional shared credible set.
from scipy.special import logsumexp, softmax
from itertools import combinations


def abf(beta, se, prior):
    v = np.square(se)
    w = prior**2
    return 0.5 * (np.log(v / (v + w)) + np.square(beta / se) * w / (v + w))


def post(x, y, prior12=1e-5):
    """Stable sum over distinct causal SNPs, even when both BFs peak on the same SNP."""
    a = np.r_[-np.inf, np.logaddexp.accumulate(y[:-1])]
    b = np.r_[np.logaddexp.accumulate(y[:0:-1])[::-1], -np.inf]
    distinct = logsumexp(x + np.logaddexp(a, b))
    return softmax(
        [
            0.0,
            np.log(1e-4) + logsumexp(x),
            np.log(1e-4) + logsumexp(y),
            np.log(1e-8) + distinct,
            np.log(prior12) + logsumexp(x + y),
        ]
    )


def regions(a, b, o):
    hits = np.union1d(a.POS[a.P <= o.p_lead], b.POS[b.P <= o.p_lead])
    if not len(hits):
        return []
    r = o.window_kb * 1000
    return [
        (max(int(g[0]) - r, 1), int(g[-1]) + r, len(g))
        for g in np.split(hits, np.flatnonzero(np.diff(hits) > 2 * r) + 1)
    ]


def section(d, l, h):
    p = d.POS.to_numpy()
    return d.iloc[np.searchsorted(p, l) : np.searchsorted(p, h, "right")]


def scan(o, x, y, chrom, a, b, s):
    rows = []
    cs = []
    for l, h, nhits in regions(a, b, o):
        u, v, r = [section(d, l, h) for d in (a, b, s)]
        frac = len(r) / max(len(u), len(v), 1)
        t = dict(
            trait1=x,
            trait2=y,
            chrom=chrom,
            start=l,
            end=h,
            genomewide_positions=nhits,
            n1=len(u),
            n2=len(v),
            shared=len(r),
            coverage=frac,
            multiple_leads=max(u.instrument.sum(), v.instrument.sum()) > 1,
            scale=o.effect_scale,
            prior_sd=o.prior_sd,
            overlap=o.overlap,
            priority=False,
            PP4=np.nan,
        )
        if len(r) < o.min_snps:
            t["status"] = "too_few_shared_snps"
        elif frac < o.coverage:
            t["status"] = "low_overlap"
        elif h - l > o.max_window_kb * 1000:
            t["status"] = "complex_region_requires_conditioning"
        else:
            i = u.loc[u.P.idxmin()]
            j = v.loc[v.P.idxmin()]
            t.update(lead1=i.SNP, lead2=j.SNP, minP1=i.P, minP2=j.P)
            if not {i.POS, j.POS} <= set(r.POS):
                t["status"] = "lead_missing_after_alignment"
            else:
                aa = abf(r.BETA1.to_numpy(), r.SE1.to_numpy(), o.prior_sd)
                bb = abf(r.BETA2.to_numpy(), r.SE2.to_numpy(), o.prior_sd)
                probs = post(aa, bb)
                t.update({"PP" + str(q): val for q, val in enumerate(probs)})
                low = post(aa, bb, 1e-6)[4]
                high = post(aa, bb, 5e-5)[4]
                cp = softmax(aa + bb)
                order = np.argsort(-cp, kind="stable")
                n = min(len(cp), 1 + np.searchsorted(cp[order].cumsum(), 0.95))
                top = r.iloc[order[0]]
                both = i.P <= o.p_lead and j.P <= o.p_lead
                priority = bool(both and probs[4] >= 0.8 and low >= 0.5 and not t["multiple_leads"])
                t.update(
                    status="estimated",
                    PP4_p12_1e6=low,
                    PP4_p12_5e5=high,
                    both_significant=both,
                    shared_top=top.SNP1,
                    shared_top_pos=top.POS,
                    conditional_cs95_n=n,
                    priority=priority,
                    direction="same" if top.BETA1 * top.BETA2 > 0 else "opposite_or_zero",
                )
                if probs[4] >= 0.5:
                    for k in order[:n]:
                        z = r.iloc[k]
                        cs.append(
                            dict(
                                trait1=x,
                                trait2=y,
                                chrom=chrom,
                                start=l,
                                end=h,
                                snp1=z.SNP1,
                                snp2=z.SNP2,
                                pos=z.POS,
                                ea=z.EA1,
                                nea=z.NEA1,
                                beta1=z.BETA1,
                                beta2=z.BETA2,
                                conditional_H4=cp[k],
                                PP4=probs[4],
                            )
                        )
        rows.append(t)
    return rows, cs


def summarize_coloc(o, rows, cs, out):
    out.mkdir()
    table = (
        pd.DataFrame(rows)
        if rows
        else pd.DataFrame(
            columns=["trait1", "trait2", "chrom", "start", "end", "status", "PP4", "priority"]
        )
    )
    table.to_csv(out / "loci.csv", index=False)
    pd.DataFrame(
        cs,
        columns="trait1 trait2 chrom start end snp1 snp2 pos ea nea beta1 beta2 conditional_H4 PP4".split(),
    ).to_csv(out / "credible_sets.csv", index=False)
    pairs = []
    for a, b in combinations(o.Y, 2):
        k = table[(table.trait1 == a) & (table.trait2 == b)]
        m = k[k.status == "estimated"]
        pairs.append(
            dict(
                trait1=a,
                trait2=b,
                nominated=len(k),
                estimated=len(m),
                peak_PP4=m.PP4.max(),
                PP4_ge_080=int((m.PP4 >= 0.8).sum()),
                priority_loci=int(m.priority.sum()),
                status=(
                    "estimated" if len(m) else "not_estimable" if len(k) else "no_nominated_locus"
                ),
            )
        )
    sums = pd.DataFrame(pairs)
    sums.to_csv(out / "pairs.csv", index=False)
    return table, sums
