"""Ten-year IPCW estimands. Report six places and apply cutoffs to full precision."""

import numpy as np
import pandas as pd
from scipy.special import expit, logit
from scipy.optimize import minimize
from scipy.stats import norm


def bh(p):
    x = np.asarray(p, dtype=float)
    q = np.full(x.shape, np.nan)
    o = np.flatnonzero(np.isfinite(x))
    o = o[np.argsort(x[o])]
    q[o] = np.minimum(
        1, np.minimum.accumulate((x[o] * len(x) / np.arange(1, len(o) + 1))[::-1])[::-1]
    )
    return q


def censoring(d, h):
    train = d[d.role == "fit"]
    t = train.time.to_numpy()
    # Estimate censoring survival on FIT. In CIF mode deaths are observed
    # competing outcomes. They contribute at their time, not at horizon h.
    censor = (train.event.eq(0) & ~train.competing & train.time.lt(h)).to_numpy()
    a, j, n = np.unique(t, return_inverse=True, return_counts=True)
    g = np.r_[1., np.cumprod(1-np.bincount(j,weights=censor)/np.cumsum(n[::-1])[::-1])]
    gh = g[np.searchsorted(a,h,"left")]
    if gh < 0.05:
        raise ValueError("Insufficient censoring support. Check horizon and cutoff")
    w = d.control.to_numpy(float)/gh
    known = (d.case.eq(1)|d.competing).to_numpy()
    w[known] = 1/g[np.searchsorted(a,d.time.to_numpy()[known],"left")]
    return w


def platt(y, w, z):
    z = np.column_stack([np.ones(len(y)), np.clip(z, -25, 25)])

    def fn(b):
        eta = z @ b
        return (
            w @ (np.logaddexp(0, eta) - y * eta) / w.sum(),
            z.T @ (w * (expit(eta) - y)) / w.sum(),
        )

    opt = minimize(
        fn, [0.0, 1.0], jac=True, method="L-BFGS-B", options={"ftol": 1e-12, "gtol": 1e-9}
    )
    if not opt.success or np.ptp(z[:, 1]) < 1e-9 or not np.isfinite(opt.x).all():
        return np.array([np.nan, np.nan])
    return opt.x


def score(r, y, w, mult=None):
    if mult is not None:
        w = w * mult
    a = np.bincount(r, weights=w * y)
    b = np.bincount(r, weights=w * (1 - y))
    den = a.sum() * b.sum()
    return np.sum(a * (b.cumsum() - 0.5 * b)) / den if den else np.nan


def ranks(p):
    return np.unique(p, return_inverse=True)[1]


def auc(y, w, p):
    return score(ranks(p), y, w)


def fmt(v):
    return f"{v:.6f}" if np.isfinite(v) else "NA"


def baseline_row(y, w, p):
    ic, sl = platt(y, w, logit(np.clip(p, 1e-9, 1 - 1e-9)))
    from sklearn.metrics import average_precision_score
    return dict(
        average_precision=average_precision_score(y,p,sample_weight=w),
        observed_ipcw=float(w@y/w.sum()), predicted_mean=p.mean(),
        AUC=fmt(auc(y, w, p)),
        Brier=np.sum(w * (y - p) ** 2) / len(y),
        calibration_intercept=ic,
        calibration_slope=sl,
    )


def compare(d, preds, pairs, boot, seed, folder, tag="clinical"):
    """Same frozen participants and identical cluster draws for both members of each contrast."""
    y = d.case.to_numpy(float)
    w = d.w.to_numpy()
    groups = pd.factorize(d.group)[0]
    q = {k: ranks(p) for k, p in preds.items()}
    aucs = {k: score(r, y, w) for k, r in q.items()}
    out = []
    for k, p in preds.items():
        out.append(
            dict(
                model=k,
                N=len(d),
                events=int(y.sum()),
                families=int(groups.max() + 1),
                **baseline_row(y, w, p),
                AUC_above_080=aucs[k] > 0.8,
            )
        )
    active = list(preds)
    draws = {k: np.empty(boot) for k in active}
    rng = np.random.default_rng(seed)
    n = groups.max() + 1
    for b in range(boot):
        mult = np.bincount(rng.integers(n, size=n), minlength=n)[groups]
        for k in active:
            draws[k][b] = score(q[k], y, w, mult)
    for row in out:
        values = draws[row["model"]]
        values = values[np.isfinite(values)]
        lo, hi = (
            np.quantile(values, [0.025, 0.975])
            if len(values) >= max(0.8 * boot, 20)
            else (np.nan, np.nan)
        )
        row.update(AUC_lower=fmt(lo), AUC_upper=fmt(hi), lower_above_080=bool(lo > 0.80))
    pd.DataFrame(out).to_csv(folder / (tag + "_test.csv"), index=False)
    rows = []
    for a, b in pairs:
        delta = aucs[a] - aucs[b]
        s = draws[a] - draws[b]
        s = s[np.isfinite(s)]
        lo, hi = (
            np.quantile(s, [0.025, 0.975]) if len(s) >= max(20, 0.8 * boot) else (np.nan, np.nan)
        )
        rows.append(
            dict(
                model=a,
                reference=b,
                delta_AUC=fmt(delta),
                lower=fmt(lo),
                upper=fmt(hi),
                delta_Brier=np.sum(w * ((y - preds[a]) ** 2 - (y - preds[b]) ** 2)) / len(y),
                bootstrap_valid=len(s),
            )
        )
    pd.DataFrame(rows).to_csv(folder / (tag + "_contrasts.csv"), index=False)
    nb = []
    for threshold in (.01,.025,.05,.075,.10,.15,.20):
        payoff = w*(y-(1-y)*threshold/(1-threshold))
        for name, p in preds.items():
            nb.append(dict(threshold=threshold,model=name,net_benefit=payoff[p>=threshold].sum()/len(y),
                           treat_all=payoff.mean(),treat_none=0))
    pd.DataFrame(nb).to_csv(folder/"net_benefit.csv",index=False)
    return aucs


def robust_scores(X, resid, groups):
    """Family-clustered sandwich meat for one-parameter estimating equations."""
    g = pd.factorize(groups)[0]
    m = g.max() + 1
    return np.array(
        [
            np.sqrt(m / max(1, m - 1) * np.square(np.bincount(g, weights=x * resid)).sum())
            for x in X.T
        ]
    )


def standardize(a, fit, clip=6.0):
    mu = np.nanmean(a[fit], axis=0)
    sd = np.nanstd(a[fit], axis=0)
    return np.clip((a - mu) / np.where(sd > 1e-9, sd, 1), -clip, clip)


def final_r2(target, estimate, mu):
    den = np.sum((target - mu) ** 2, axis=0)
    return 1 - np.sum((target - estimate) ** 2, axis=0) / np.where(den > 0, den, np.nan)



def continuous_compare(d,preds,pairs,boot,seed,folder):
    """R² vs TEST mean. Same family resamples for all models."""
    y=d.target.to_numpy(float)
    fam=pd.factorize(d.group)[0]
    n=fam.max()+1
    if y.var()<1e-12:
        raise ValueError("No variation in held-out continuous outcome")
    table=[]; draws={}; scores={}
    # Sufficient statistics by family give paired draws without refitting.
    rng=np.random.default_rng(seed)
    mat=np.column_stack([np.ones(len(y)),y,y*y]+[(y-q)**2 for q in preds.values()])
    totals=np.column_stack([np.bincount(fam,weights=c) for c in mat.T])
    samples=[]
    for start in range(0,boot,16):
        counts=np.array([np.bincount(rng.integers(n,size=n),minlength=n)
                         for _ in range(min(16,boot-start))],float)
        stat=counts@totals
        denom=stat[:,2]-stat[:,1]**2/stat[:,0]
        samples.append(1-stat[:,3:]/np.where(denom>1e-10,denom,np.nan)[:,None])
    for key,v in zip(preds,np.vstack(samples).T): draws[key]=v
    for k,p in preds.items():
        sq=(y-p)**2
        scores[k]=float(1-sq.mean()/y.var())
        lo,hi=np.nanquantile(draws[k],[.025,.975])
        table.append(dict(model=k,N=len(y),families=n,R2=scores[k],lower=lo,upper=hi,
                          RMSE=np.sqrt(sq.mean()),MAE=abs(y-p).mean()))
    pd.DataFrame(table).to_csv(folder/"continuous_test.csv",index=False)
    comp=[]
    for a,b in pairs:
        lo,hi=np.nanquantile(draws[a]-draws[b],[.025,.975])
        comp.append(dict(model=a,reference=b,delta_R2=scores[a]-scores[b],lower=lo,upper=hi))
    pd.DataFrame(comp).to_csv(folder/"continuous_contrasts.csv",index=False)
    return scores
