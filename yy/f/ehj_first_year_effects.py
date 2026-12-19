"""Aggregate the original first-year NMR projections and the paths through two CAD records."""
import numpy as np
import pandas as pd
from scipy.special import expit


def score_effects(scores, phenotype):
    first = scores.loc[scores.anchor_or_query.eq('first_year') &
                       (scores.REF_prior | scores.no_prior_any_source)].copy()
    if (first.REF_prior & first.no_prior_any_source).any():
        raise ValueError('Overlapping first-year history groups')
    dat = first.merge(phenotype, on='eid', how='left', validate='one_to_one', indicator=True)
    if not dat['_merge'].eq('both').all():
        raise ValueError('Missing phenotype rows for first-year NMR scores')
    dat['score_0p10'] = dat.similarity_score / .10
    rows = []
    for label, terms in [('Unadjusted', ['score_0p10']),
                         ('Age, sex and lipid treatment', ['score_0p10','age','sex','baseline_lipid_i0'])]:
        z = dat.dropna(subset=['family',*terms])
        X = np.column_stack([np.ones(len(z)), z[terms] - z[terms].mean()])
        y = z.REF_prior.to_numpy(dtype=float)
        clusters, families = pd.factorize(z.family, sort=True)
        def slope(weights):
            coef = np.zeros(X.shape[1])
            for step in range(50):
                p = expit(X @ coef)
                score = X.T @ (weights * (y-p))
                info = X.T @ (X * (weights*p*(1-p))[:,None])
                delta = np.linalg.solve(info,score)
                coef += delta
                if max(abs(delta)) < 1e-9:
                    return coef[1]
            raise ArithmeticError('First-year logistic model did not converge')
        beta = slope(np.ones(len(z)))
        rng = np.random.default_rng(2026)
        boots = [slope(np.bincount(rng.integers(len(families),size=len(families)),
                                    minlength=len(families))[clusters]) for _ in range(1000)]
        low, high = np.quantile(np.exp(boots), [.025,.975])
        rows.append([label,len(z),int(y.sum()),len(families),beta,np.exp(beta),low,high])
    return pd.DataFrame(rows,columns=['model','N','prior','groups','log_odds_per_0p10','OR','lower','upper'])


def history_paths(cases):
    z = cases.loc[cases.prior].copy()
    z['evidence'] = np.select([z.srd & z.gp_proc, z.srd, z.gp_proc],
                              ['Both','Self-report only','GP/procedure only'], default='Neither')
    z['before'] = np.select([-z.ref_days < 1827, -z.ref_days < 3653],
                            ['<5 y','5–<10 y'], default='≥10 y')
    z['after'] = np.select([z.icd_days <= 365, z.icd_days <= 3652],
                           ['Year 1','Years 2–10'], default='After 10 y')
    return z.groupby(['evidence','before','after'],as_index=False).size().rename(columns={'size':'N'})
