"""Family-held-out record review among patients first coded after enrollment."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from cad_icd_first import contrast
from full_followup import SOURCES


def history_twins(d, geo, sex, valid, fit, test, workers, reps, seed, folder=None):
    post = (d.icd_state.eq("incident") & d.icd_days.gt(0) &
            d.icd_days.le(d.any_followup_days))
    prior = d.ref_days.lt(0) & d.ref_state.eq("prevalent")
    resolved = (d.any_first_days.gt(0) & ~d.any_undated & ~d.ref_days.le(0) &
                ~d.ref_state.isin(["uncertain", "unavailable"]) &
                ~d[SOURCES].le(0).any(axis=1) & ~d.src_icd10_days.le(0) &
                ~d.src_icd10_undated)
    if (prior & resolved).any():
        raise ValueError("Overlapping prior-history labels")
    known = post & (prior | resolved)
    donor = d.loc[fit & known & valid].sort_values("eid").drop_duplicates("group").index.to_numpy()
    query = d.index[test & known].to_numpy()
    if set(d.group.iloc[donor]) & set(d.group.iloc[query]):
        raise ValueError("Family overlap between reference bank and test set")
    screen = d.index[test & post].to_numpy()
    counts = np.zeros(len(d), int)
    positives = counts.copy()
    for code in (0, 1):
        bank = donor[sex[donor] == code]
        rows = screen[valid[screen] & (sex[screen] == code)]
        for label, target in [(False, counts), (True, positives)]:
            refs = bank[prior.iloc[bank].to_numpy()] if label else bank
            if len(refs) and len(rows):
                target[rows] = cKDTree(geo[refs]).query_ball_point(
                    geo[rows], 1., p=np.inf, workers=workers, return_length=True)
    matched = counts > 0
    score = np.divide(positives, counts, out=np.full(len(d), np.nan), where=matched)
    # Comparator uses only baseline age, sex and reported treatment on the same test cases.
    meds = d.baseline_lipid_i0
    clinical = np.column_stack([geo[:, 0], sex, meds.eq(1).fillna(False),
                                ~meds.isin([0, 1])]).astype(float)
    clinical_score = np.full(len(d), np.nan)
    if len(donor) and prior.iloc[donor].nunique() == 2 and matched.any():
        model = LogisticRegression(max_iter=1000).fit(clinical[donor], prior.iloc[donor])
        clinical_score[matched] = model.predict_proba(clinical[matched])[:, 1]
    if folder is not None:
        pd.DataFrame({
            "eid": d.eid.iloc[screen], "family": d.group.iloc[screen],
            "history": np.select([prior.iloc[screen], resolved.iloc[screen]],
                                 ["documented_prior", "no_prior_evidence"], default="unresolved"),
            "complete": valid[screen], "donor_families": counts[screen],
            "prior_donors": positives[screen], "twin_prior_fraction": score[screen],
            "clinical_score": clinical_score[screen]
        }).to_csv(folder / "history_twins.tsv.gz", sep="\t", index=False)
    output = []
    for period, scope in [("all_followup", query), ("first_year", query[d.icd_days.iloc[query].le(365)])]:
        for treatment, rows in [("all", scope)] + [
            (label, scope[d.baseline_lipid_i0.iloc[scope].eq(value).fillna(False)])
            for label, value in [("nonuser", 0), ("user", 1)]]:
            take = rows[matched[rows]]
            row = dict(period=period, lipid_treatment=treatment, donor_families=len(donor),
                       donor_prior=int(prior.iloc[donor].sum()), eligible=len(rows),
                       incomplete=int((~valid[rows]).sum()), matched=len(take),
                       eligible_prior=int(prior.iloc[rows].sum()), matched_prior=int(prior.iloc[take].sum()))
            if len(take):
                y = prior.iloc[take].to_numpy()
                row.update(mean_twin_prior_fraction=score[take].mean(),
                           Brier=np.mean((score[take]-y)**2), median_matches=np.median(counts[take]))
                # Fractional inclusion at the boundary gives a fixed 10% review workload.
                for name, estimates in [("twin", score[take]), ("clinical", clinical_score[take])]:
                    if np.isfinite(estimates).all():
                        budget = len(take) * .10
                        cut = np.sort(estimates)[-int(np.ceil(budget))]
                        above, tied = estimates > cut, estimates == cut
                        found = y[above].sum() + (budget-above.sum()) * y[tied].mean()
                        row[name+"_yield_at_10pct"] = found / budget
                        if name == "clinical" and np.unique(y).size == 2:
                            row["clinical_AUC"] = roc_auc_score(y, estimates)
                row.update(contrast(score[take], y, d.group.iloc[take], .5, reps, seed,
                                    "record_evidence_AUC"))
            else:
                row["status"] = "no_matched_test_cases"
            output.append(row)
            if treatment == "all":
                for low, high in [(1, 1), (2, 9), (10, np.inf)]:
                    ix = take[(counts[take] >= low) & (counts[take] <= high)]
                    if len(ix):
                        y = prior.iloc[ix].to_numpy()
                        output.append(dict(period=period, lipid_treatment="all",
                            match_band=f"{low}-{high}", matched=len(ix), matched_prior=int(y.sum()),
                            observed_prior=y.mean(), mean_twin_prior_fraction=score[ix].mean(),
                            Brier=np.mean((score[ix]-y)**2),
                            **contrast(score[ix], y, d.group.iloc[ix], .5, reps, seed, "record_evidence_AUC")))
    return pd.DataFrame(output)
