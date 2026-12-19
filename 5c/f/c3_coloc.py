"""Dense single-signal ABF colocalisation and a conditional shared credible set."""

import numpy as np
import pandas as pd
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


def summarize(o, rows, cs, out):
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
