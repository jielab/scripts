"""Relate later beverage liking to earlier reported sugar doses in confirmed drinkers."""
import argparse
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t

from bounds import holm
from models import DRINKS, adjust, load_table, prepare, save

# UK Biobank coding 100010 (consumption) and 100002 (teaspoons per drink).
# Code 111 denotes varied. The released dose coding has no explicit zero.
FIELDS = {"coffee": (100240, 100370, 100380), "tea": (100390, 100490, 100500)}
POSITIVE = (555, 1, 2, 300, 111)
QUANTIFIED = (555, 1, 2, 300)
PREFS = ("sweetened", "tie", "unsweetened")


def read_webq(path, eids):
    fields = {26002, 100026, 105010}.union(*map(set, FIELDS.values()))
    candidates = {f"p{field}_i{i}" for field in fields for i in range(5)}
    header = pd.read_csv(path, sep="\t", nrows=0).columns
    wanted = ["eid", *sorted(candidates.intersection(header))]
    chunks = []
    for frame in pd.read_csv(path, sep="\t", usecols=wanted, dtype="string", chunksize=25000):
        chunks.append(frame.loc[frame.eid.isin(eids)])
    w = pd.concat(chunks).set_index("eid")
    if not w.index.is_unique:
        raise ValueError("Duplicate cohort participant in the WebQ file")
    return w


def recall_rows(w, drink):
    records, audit = [], []
    gate, sugar, substitute = FIELDS[drink]
    for i in range(5):
        def key(field):
            return f"p{field}_i{i}"

        def field(num):
            return w.get(key(num), pd.Series(np.nan, index=w.index))

        required = (gate, sugar, 26002)
        missing = [str(num) for num in required if key(num) not in w]
        info = dict(drink=drink, instance=i, sweetener_field=key(substitute) in w,
                    date_field=key(105010) in w, credibility_flag_field=key(100026) in w)
        if missing:
            audit.append(dict(info, status="missing_required_fields", missing=",".join(missing)))
            continue
        consumed = pd.to_numeric(field(gate), errors="coerce")
        amount = pd.to_numeric(field(sugar), errors="coerce")
        art = pd.to_numeric(field(substitute), errors="coerce")
        energy = pd.to_numeric(field(26002), errors="coerce")
        credible = ~pd.to_numeric(field(100026), errors="coerce").eq(1).fillna(False)
        # These five WebQ waves ended in 2012, before the earliest FPQ in May 2019.
        # If an individual timestamp is supplied, check that it matches the wave period.
        dates = pd.to_datetime(field(105010).astype("string").str[:10], errors="coerce", format="%Y-%m-%d")
        date_ok = field(105010).isna() | dates.dt.year.between(2009, 2012)
        valid = energy.gt(0) & np.isfinite(energy) & credible & date_ok
        drinkday = (valid & consumed.eq(1)).fillna(False)
        positive = amount.isin(POSITIVE)
        known_amount = amount.isin(QUANTIFIED)
        unknown = field(sugar).notna() & ~positive
        audit.append(dict(info, status="read", energy_positive=int(energy.gt(0).sum()),
                          noncredible_flags=int((~credible).sum()), invalid_dates=int((~date_ok).sum()),
                          confirmed_drinking_days=int(drinkday.sum()), sugar_report_without_gate_yes=int((positive & ~consumed.eq(1).fillna(False)).sum()),
                          unknown_gate_value=int((field(gate).notna() & ~consumed.isin((0, 1))).sum()),
                          unrecognized_amount=int((drinkday & unknown).sum()),
                          missing_amount=int((drinkday & field(sugar).isna()).sum()),
                          varied_amount=int((drinkday & amount.eq(111)).sum())))
        d = pd.DataFrame({"positive": positive, "quantified": known_amount, "high": amount.isin((2, 300)),
                          "varied": amount.eq(111).fillna(False), "sweetener_positive": art.isin(POSITIVE),
                          "sweetener_unavailable_or_unknown": ~art.isin(POSITIVE),
                          "unrecognized_sugar": unknown}, index=w.index)
        records.append(d.loc[drinkday])
    return (pd.concat(records) if records else pd.DataFrame()), audit


def adjusted_degree(d):
    """HC1 risk difference at common discrete preference levels, one row per person."""
    cols = ["dose_fraction", "degree", "score", "age", "tdi", "sex", "center", "inc"]
    g = d[cols].dropna().copy()
    # A score level contributes only when both qualification groups are represented.
    g = g[g.groupby("score").degree.transform("nunique").eq(2)]
    info = dict(participants=len(g), degree_n=int(g.degree.sum()), no_degree_n=int(len(g)-g.degree.sum()))
    if len(g) < 5 or g.degree.nunique() != 2 or g.dose_fraction.nunique() < 2:
        return dict(info, status="insufficient_variation")
    controls = adjust(g, "webq")
    scores = pd.get_dummies(g.score, drop_first=True, dtype=float)
    Z = np.column_stack((np.ones(len(g)), controls, scores))
    degree = g.degree.to_numpy(float)
    y = g.dose_fraction.to_numpy(float) * 100.0
    proj, _, rank, _ = np.linalg.lstsq(Z, np.column_stack((degree, y)), rcond=None)
    e, v = (np.column_stack((degree, y))-Z @ proj).T
    denom, df = e @ e, len(g) - rank - 1
    if df < 1 or denom < np.finfo(float).eps * len(g):
        return dict(info, status="non_estimable_design")
    b = (e @ v) / denom
    se = np.linalg.norm(e * (v - e*b)) / denom * np.sqrt(len(g)/df)
    if not np.isfinite(se) or se <= 0:
        return dict(info, status="invalid_standard_error")
    crit = t.ppf(.975, df)
    return dict(info, status="ok", difference_pp=b, se_pp=se, lower_pp=b-crit*se,
                upper_pp=b+crit*se, p=2*t.sf(abs(b/se), df))


def run(cache, ygb, out):
    cohort = prepare(load_table(cache/"cohort.tsv"))
    path = Path(os.environ.get("SWEET_WEBQ_CHOICE_TSV", ygb/"rap/diet.tab.gz"))
    if not path.is_file() and os.environ.get("SWEET_WEBQ_CHOICE_TSV"):
        raise FileNotFoundError(path)
    w = read_webq(path, cohort.index) if path.is_file() else pd.DataFrame()
    coverage, groups, effects = [], [], []
    for drink in DRINKS:
        recall, audit = recall_rows(w, drink)
        coverage.extend(audit)
        if recall.empty:
            groups.append(dict(drink=drink, status="no_eligible_drink_days_or_inputs"))
            effects.append(dict(drink=drink, status="no_eligible_drink_days_or_inputs"))
            continue
        sums = recall.groupby(level=0).sum()
        sums["drinking_days"] = recall.groupby(level=0).size()
        d = cohort.join(sums, how="inner").dropna(subset=[drink, "degree"]).copy()
        d["score"] = d[drink]
        d["preference"] = np.select([d.score.lt(0), d.score.gt(0)], ["sweetened", "unsweetened"], default="tie")
        d["dose_fraction"] = d.high / d.quantified.replace(0, np.nan)
        for (pref, degree), g in d.groupby(["preference", "degree"]):
            n_quant = int(g.quantified.sum())
            groups.append(dict(drink=drink, preference=pref, degree=int(degree), status="ok",
                drinkers=len(g), drinking_days=int(g.drinking_days.sum()),
                positive_sugar_days=int(g.positive.sum()), varied_sugar_days=int(g.varied.sum()),
                unclassified_sugar_days=int((g.drinking_days-g.positive).sum()),
                unrecognized_sugar_codes=int(g.unrecognized_sugar.sum()),
                artificial_sweetener_positive_days=int(g.sweetener_positive.sum()),
                artificial_sweetener_unknown_days=int(g.sweetener_unavailable_or_unknown.sum()),
                drinkers_with_documented_sugar=int(g.positive.gt(0).sum()),
                lower_bound_fraction_drinkers_ever_added_sugar=g.positive.gt(0).mean(),
                quantified_days=n_quant, high_dose_days=int(g.high.sum()),
                high_dose_fraction_person_mean=g.dose_fraction.mean()))
        for pref in PREFS:
            for repeat in (1, 2):
                g = d[d.preference.eq(pref) & d.quantified.ge(repeat)]
                estimate = adjusted_degree(g)
                effects.append(dict(drink=drink, preference=pref, min_quantified_days=repeat, **estimate))
    result = pd.DataFrame(effects)
    result["p_holm_primary_two_drinks"] = np.nan
    if "p" in result:
        primary = result.preference.eq("sweetened") & result.min_quantified_days.eq(1)
        ix = {row.drink:idx for idx,row in result[primary].iterrows()}
        p = [result.loc[ix[k], "p"] if k in ix else np.nan for k in DRINKS]
        corrected = holm(np.where(np.isfinite(p), p, 1.))
        for k, raw, q in zip(DRINKS, p, corrected):
            if np.isfinite(raw):
                result.loc[ix[k], "p_holm_primary_two_drinks"] = q
    save(pd.DataFrame(coverage), out/"liking_choice_coverage.csv")
    save(pd.DataFrame(groups), out/"liking_choice_groups.csv")
    save(result, out/"liking_choice_degree.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("cache", "ygb", "out"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    run(args.cache, args.ygb, args.out)
