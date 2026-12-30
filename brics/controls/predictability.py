"""CAL-B error endpoint and outcome-blind support policies on the BRICS roster."""
from hashlib import blake2b

import numpy as np
import pandas as pd

from core2 import aligned, atomic_table, check_roles, group_fraction, identified, read_table

Z95 = 1.959963984540054


def cluster_ci(point, influence, families):
    """Sandwich CI. Each row's influence is already divided by its sample denominator."""
    codes, groups = pd.factorize(np.asarray(families))
    if len(groups) < 2 or not np.isfinite(point):
        return (np.nan, np.nan)
    sums = np.bincount(codes, weights=influence, minlength=len(groups))
    se = np.sqrt(len(groups) / (len(groups) - 1) * (sums @ sums))
    return point - Z95 * se, point + Z95 * se


def mean_influence(values, mask):
    mask = np.asarray(mask, dtype=bool)
    if not mask.any():
        return np.nan, np.zeros(len(mask))
    mean = values[mask].mean()
    influence = np.zeros(len(mask))
    influence[mask] = (values[mask] - mean) / mask.sum()
    return mean, influence


def auc_influence(event, score):
    """Midrank ROC AUC and per-person empirical influence, including tied counts."""
    event = np.asarray(event, dtype=bool)
    pos, neg = score[event], score[~event]
    if not len(pos) or not len(neg):
        return np.nan, np.zeros(len(score))
    sn, sp = np.sort(neg), np.sort(pos)
    vp = (sn.searchsorted(pos, 'left') + sn.searchsorted(pos, 'right')) / (2 * len(sn))
    vn = 1 - (sp.searchsorted(neg, 'left') + sp.searchsorted(neg, 'right')) / (2 * len(sp))
    auc = vp.mean()
    infl = np.empty(len(score))
    infl[event] = (vp - auc) / len(pos)
    infl[~event] = (vn - auc) / len(neg)
    return auc, infl


def tie_hash(ids, seed):
    # Same random tie ordering for all methods; independent of labels and cohort size.
    return np.array([int.from_bytes(blake2b(f'{seed}/coverage/{s}'.encode(),
        digest_size=8).digest(), 'big') for s in ids], dtype=np.uint64)


def select_low(score, tie, cal, fraction):
    ref = np.flatnonzero(cal)
    if not len(ref):
        raise ValueError("Empty threshold calibration set")
    rank = ref[np.lexsort((tie[ref], score[ref]))]
    cut = rank[max(0, int(np.ceil(fraction * len(rank))) - 1)]
    return ((score < score[cut]) | ((score == score[cut]) & (tie <= tie[cut])),
            float(score[cut]), int(tie[cut]))


def strata(frame, binary, y):
    yield "ALL", np.ones(len(frame), bool)
    for anc, group in frame.groupby("ancestry", sort=True).indices.items():
        mask = np.zeros(len(frame), bool)
        mask[group] = True
        yield f"ancestry={anc}", mask
    if binary:
        yield "case", y == 1
        yield "control", y == 0


def read_people(home):
    people = identified(read_table(home / "cohort/participants.tsv.gz"))
    check_roles(people)
    if people.ancestry.isna().any():
        raise ValueError("Missing ancestry; use the upstream roster's explicit unknown category")
    return people


def read_labels(home, trait, people, test=False):
    folder = home / "cohort"
    if test:
        return aligned(read_table(folder / f"_private/{trait}.test.tsv.gz"), people.id).y.to_numpy(float)
    labels = aligned(read_table(folder / f"{trait}.development.tsv.gz"), people.id,
                     allow_missing=True).y.to_numpy(float)
    if np.any(np.isfinite(labels[people.role.eq("test")])) or np.isinf(labels).any():
        raise ValueError("Unexpected TEST outcomes or infinite inputs in the development labels")
    return labels


def count_analysis(home, out, trait, seed, binary, map_paths=None):
    people = read_people(home)
    ids = people.id
    p = aligned(read_table(home/"single.stack/predictions.tsv.gz"), ids)["single.regional.prediction"].to_numpy(float)
    issued = aligned(read_table(home/"abm/predictability.tsv.gz"), ids)
    if not np.array_equal(issued.role, people.role):
        raise ValueError("Forecast roles disagree with phenotype roster")
    counts = issued.twin_count.to_numpy(float)
    if not np.isfinite(counts).all() or (counts < 0).any() or (counts != np.floor(counts)).any():
        raise ValueError("Invalid twin count")
    scores = dict(negative_count=-counts, risk_only=issued.forecast_risk_only.to_numpy(float),
                  risk_plus_count=issued.forecast_risk_plus_count.to_numpy(float))
    if map_paths:
        # A separate, fixed error score. No TEST labels or learned combination.
        alternatives=np.column_stack([aligned(read_table(q/"predictions.tsv.gz"),ids)["control.regional"].to_numpy(float)
                                      for q in map_paths])
        if len(map_paths)<2 or (binary and ((alternatives<0)|(alternatives>1)).any()):
            raise ValueError("Invalid alternative maps for dispersion")
        scores["map_sd"]=alternatives.std(axis=1,ddof=0)
    if not all(np.isfinite(arr).all() for arr in [p, *scores.values()]):
        raise ValueError("Nonfinite reference predictions or error scores")
    if binary and ((p < 0) | (p > 1)).any():
        raise ValueError("Invalid frozen probability")
    y_dev = read_labels(home, trait, people)
    cal_b = (people.role.eq("calibration").to_numpy()
             & (group_fraction(people.group_id, seed, "twin-error-calibration") >= .5))
    observed = cal_b & np.isfinite(y_dev)
    if not observed.any():
        raise ValueError("No eligible CAL-B errors")
    if binary and not np.isin(y_dev[observed], [0, 1]).all():
        raise ValueError("Invalid binary CAL-B phenotype")
    threshold = np.quantile((p[observed] - y_dev[observed])**2, .80, method="higher")
    tie = tie_hash(ids, seed)
    test = people.role.eq("test").to_numpy()
    frozen, rules = {}, []
    for name, score in scores.items():
        for fraction in (.2, .5, .8):
            mask, cutoff, tie_cut = select_low(score, tie, cal_b, fraction)
            frozen[(name, fraction)] = mask[test]
            rules.append(dict(trait=trait, score=name, target_coverage=fraction, cal_b_n=int(cal_b.sum()),
                score_ceiling=cutoff, tie_hash_ceiling=str(tie_cut), cal_b_coverage=mask[cal_b].mean(),
                cal_b_outcomes=int(observed.sum()), high_error_if_squared_loss_gt=threshold))
    atomic_table(pd.DataFrame(rules), out/"predictability.rules.tsv")
    # Only now open the test labels; the frozen predictions, threshold and eligibility are fixed.
    tm = people.loc[test].reset_index(drop=True)
    y = read_labels(home, trait, tm, test=True)
    if np.isinf(y).any() or (binary and not np.isin(y[np.isfinite(y)], [0, 1]).all()):
        raise ValueError("Invalid TEST labels")
    loss = (p[test] - y)**2
    event = loss > threshold
    scores = {key: val[test] for key, val in scores.items()}
    rows, cover = [], []
    for name, stratum in strata(tm, binary, y):
        mask = stratum & np.isfinite(loss)
        g = tm.group_id.to_numpy()[mask]
        sub_loss, sub_event = loss[mask], event[mask]
        auc_ref, inf_ref = auc_influence(sub_event, scores["risk_only"][mask])
        ref_mean, ref_inf = mean_influence(sub_loss, np.ones(len(sub_loss), bool))
        common = dict(trait=trait, stratum=name, n_roster=int(stratum.sum()), n_evaluable=int(mask.sum()),
                      families=len(np.unique(g)), n_high_error=int(sub_event.sum()), high_error_cutoff=threshold)
        auc_count, inf_count = auc_influence(sub_event, scores["negative_count"][mask])
        for key, val in scores.items():
            auc, inf = auc_influence(sub_event, val[mask])
            lo, hi = cluster_ci(auc, inf, g)
            delta = auc - auc_ref
            dlo, dhi = cluster_ci(delta, inf - inf_ref, g)
            count_delta=auc-auc_count
            count_lo,count_hi=cluster_ci(count_delta,inf-inf_count,g)
            rows.append(dict(**common, score=key, delta_auc_vs_low_count=count_delta,
                count_delta_low=count_lo,count_delta_high=count_hi,auc=auc, auc_low=max(0.,lo) if np.isfinite(lo) else np.nan,
                auc_high=min(1.,hi) if np.isfinite(hi) else np.nan, delta_auc_vs_risk_only=delta,
                delta_low=dlo, delta_high=dhi))
            for fraction in (.2, .5, .8):
                take = frozen[(key, fraction)]
                selected, sel_inf = mean_influence(sub_loss, take[mask])
                comp, comp_inf = mean_influence(sub_loss, frozen[("risk_only", fraction)][mask])
                dlo, dhi = cluster_ci(selected - comp, sel_inf - comp_inf, g)
                alo, ahi = cluster_ci(selected - ref_mean, sel_inf - ref_inf, g)
                cover.append(dict(**common, score=key, target_coverage=fraction,
                    n_selected_roster=int((take & stratum).sum()), n_selected_evaluable=int(take[mask].sum()),
                    coverage=take[stratum].mean() if stratum.any() else np.nan,
                    selected_loss=selected, full_loss=ref_mean, delta_vs_full=selected-ref_mean,
                    full_delta_low=alo, full_delta_high=ahi, delta_vs_risk_only=selected-comp,
                    risk_delta_low=dlo, risk_delta_high=dhi))
    atomic_table(pd.DataFrame(rows), out/"predictability.discrimination.tsv")
    atomic_table(pd.DataFrame(cover), out/"predictability.coverage.tsv")
