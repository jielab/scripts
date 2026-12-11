#!/usr/bin/env python3
"""Evaluate calibrated risk from the three fixed-horizon C1 benchmarks."""
from __future__ import annotations

from file_lock import flock as shared_flock

# Shared root defaults come from 0f/0os.sh.
import sys as _paths_sys
from pathlib import Path as _PathsPath
_paths_root = next(p for p in _PathsPath(__file__).resolve().parents if (p / "0f" / "workflow_paths.py").is_file())
# Keep project modules (notably abm.py) ahead of shared helpers.
_paths_sys.path.append(str(_paths_root / "0f"))
from workflow_paths import configured_path


# Common held-out model evaluation
import math
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import abm

METRICS = ("Harrell_C", "AUC_IPCW", "Brier_IPCW", "LogLoss_IPCW", "AUPRC_IPCW")
COUNT_EDGES = np.array([0., 1., 5., 10., 20., 40., 64., 128., 256., 512., 1024., np.inf])
FALLBACK_RISK_EDGES = np.array([.01, .02, .05, .1, .2, .5])
ERROR_EDGES = np.array([0., .01, .02, .05, .1, .2, .4, .6, 1.00000001])
_INVALID_IDS = {"", "nan", "none", "na", "<na>"}


def _ids(values, label):
    raw = np.asarray(values)
    if raw.ndim != 1 or pd.isna(raw).any():
        raise ValueError(f"{label} must be a complete one-dimensional identifier array")
    out = raw.astype(str)
    if any(x.strip().lower() in _INVALID_IDS for x in out):
        raise ValueError(f"{label} contains an empty identifier")
    return out


def _vector(values, n, label, *, boolean=False):
    raw = np.asarray(values)
    if raw.shape != (n,):
        raise ValueError(f"{label} must provide exactly one value per participant")
    if boolean:
        if raw.dtype.kind not in "biuf" or not np.isfinite(raw).all() or not np.isin(raw, [0, 1]).all():
            raise ValueError(f"{label} must be a complete boolean mask")
        return raw.astype(bool)
    return np.asarray(raw, float)


def _align(predictions, truth):
    if not predictions:
        raise ValueError("At least one frozen prediction method is required")
    ids = _ids(truth["eid"], "Truth IDs")
    n = len(ids)
    if not n or len(set(ids)) != n:
        raise ValueError("Truth IDs must be nonempty and unique")
    time = _vector(truth["time"], n, "Truth time")
    event = _vector(truth["event"], n, "Truth event")
    if not np.isfinite(time).all() or (time <= 0).any() or not np.isin(event, [0, 1]).all():
        raise ValueError("Invalid survival outcomes")
    aligned, groups = {}, None
    for name, pred in predictions.items():
        if not isinstance(name, str) or not name:
            raise ValueError("Method names must be nonempty strings")
        pids = _ids(pred["eid"], f"{name} IDs")
        if len(pids) != n or len(set(pids)) != n or set(pids) != set(ids):
            raise ValueError(f"{name}: all methods must have exactly the same participant ID set")
        lookup = {v: j for j, v in enumerate(pids)}
        order = np.array([lookup[v] for v in ids], int)
        current_groups = _ids(pred["group"], f"{name} families")
        if len(current_groups) != n:
            raise ValueError(f"{name}: invalid family roster")
        current_groups = current_groups[order]
        if groups is not None and not np.array_equal(groups, current_groups):
            raise ValueError(f"{name}: family assignments disagree across methods")
        groups = current_groups
        probability = _vector(pred["probability"], n, f"{name} probability")[order]
        finite = np.isfinite(probability)
        if ((probability[finite] < 0) | (probability[finite] > 1)).any():
            raise ValueError(f"{name}: probability outside [0,1]")
        qc = _vector(pred["technical_qc"], n, f"{name} technical_qc", boolean=True)[order]
        supported = (None if pred.get("supported") is None else
                     _vector(pred["supported"], n, f"{name} supported", boolean=True)[order])
        masks = {}
        for q, mask in pred.get("masks", {}).items():
            q = float(q)
            if not np.isfinite(q) or not 0 < q <= 1 or q in masks:
                raise ValueError(f"{name}: invalid or duplicate coverage target")
            masks[q] = _vector(mask, n, f"{name} mask {q:g}", boolean=True)[order]
        diagnostics = {key: _vector(value, n, f"{name} diagnostics {key}")[order]
                       for key, value in pred.get("diagnostics", {}).items()}
        optional = {key: None if pred.get(key) is None else
                    _vector(pred[key], n, f"{name} {key}")[order]
                    for key in ("predicted_error", "predictability", "residual_predictability")}
        if optional["predicted_error"] is not None:
            good = np.isfinite(optional["predicted_error"])
            if ((optional["predicted_error"][good] < 0) |
                (optional["predicted_error"][good] > 1)).any():
                raise ValueError(f"{name}: predicted squared error must lie in [0,1]")
        aligned[name] = dict(probability=probability, technical_qc=qc, supported=supported,
            masks=masks, diagnostics=diagnostics, original=pred, **optional)
    master_qc = np.logical_and.reduce([p["technical_qc"] for p in aligned.values()])
    common_finite = np.logical_and.reduce([np.isfinite(p["probability"]) for p in aligned.values()])
    return ids, groups, time, event.astype(int), aligned, master_qc, common_finite


class _MetricPlan:
    """Cached rank plans, avoiding repeated O(N log N) sorting in bootstrap."""

    def __init__(self, time, event, probability, y, w, *, harrell=True):
        self.p = np.asarray(probability, float)
        self.y, self.w = np.asarray(y, int), np.asarray(w, float)
        self.error = (self.y - self.p) ** 2
        self.loss = abm.logloss_rows(self.y, self.p)
        # Descending scores with all ties collapsed reproduces average precision
        # (step-function PR area), rather than a trapezoidal PR interpolation.
        self.order = np.argsort(-self.p, kind="stable")
        ordered = self.p[self.order]
        self.starts = np.r_[0, np.flatnonzero(ordered[1:] != ordered[:-1]) + 1] if len(ordered) else np.array([], int)
        self.harrell = abm._harrell_bootstrap_plan(time, event, self.p) if harrell else None

    def evaluate(self, multiplicity):
        m = np.asarray(multiplicity, float)
        ww = self.w * m
        total = float(ww.sum())
        out = dict.fromkeys(METRICS, np.nan)
        out["Harrell_comparable_pairs"] = 0.
        if self.harrell is not None:
            out["Harrell_C"], out["Harrell_comparable_pairs"] = self.harrell(m)
        if total <= 0:
            return out
        out["Brier_IPCW"] = float(ww @ self.error / total)
        out["LogLoss_IPCW"] = float(ww @ self.loss / total)
        case, control = ww * self.y, ww * (1 - self.y)
        pos, neg = float(case.sum()), float(control.sum())
        if pos <= 0 or neg <= 0:
            return out
        a = np.add.reduceat(case[self.order], self.starts)
        b = np.add.reduceat(control[self.order], self.starts)
        # For each descending score group: lower scores are concordant controls.
        lower = neg - np.cumsum(b)
        out["AUC_IPCW"] = float(np.sum(a * (lower + .5 * b)) / (pos * neg))
        cumulative_cases = np.cumsum(a)
        cumulative_total = cumulative_cases + np.cumsum(b)
        precision = np.divide(cumulative_cases, cumulative_total,
                              out=np.zeros_like(cumulative_cases), where=cumulative_total > 0)
        out["AUPRC_IPCW"] = float(np.sum(a * precision) / pos)
        return out


def _point_metrics(time, event, probability, km, y, w):
    # Canonical score/weight normalization remains owned by the existing core.
    row = abm.metrics(time, event, probability, km, include_harrell=False, include_uno=False)
    plan = _MetricPlan(time, event, probability, y, w)
    row.update(plan.evaluate(np.ones(len(time))))
    total = float(np.sum(w))
    observed = float(np.sum(w * y) / total) if total else np.nan
    expected = float(np.sum(w * probability) / total) if total else np.nan
    row.update(observed_risk_IPCW=observed, expected_risk_IPCW=expected,
               observed_expected_ratio=(observed / expected if expected > 0 else np.nan),
               calibration_in_the_large_difference=(observed - expected),
               AUPRC_definition="IPCW weighted average precision; tied scores grouped",
               calibration_fit_on_test=False)
    return row


def _interval(point, draws, B, minimum, family_n):
    values = np.asarray(draws, float)
    values = values[np.isfinite(values)]
    if not np.isfinite(point):
        status = "insufficient_information"
    elif B == 0:
        status = "not_requested"
    elif family_n < 2:
        status = "insufficient_independent_groups"
    elif len(values) < minimum:
        status = "insufficient_bootstrap"
    else:
        status = "evaluated"
    lo, hi = (np.quantile(values, [.025, .975]) if status == "evaluated" else (np.nan, np.nan))
    return dict(lower=float(lo), upper=float(hi), bootstrap_valid=len(values), requested_bootstrap=B,
                minimum_valid_bootstrap=minimum, inference_status=status)


def _bootstrap(plans, masks, inverse, family_n, B, seed):
    """The same global family draw is used for every arm and every subset.

    Reinitializing the seeded generator per evaluation block reproduces the exact
    draws without retaining a B x participant matrix. Subsets never resample only
    their own selected families, and group sizes are preserved by multiplicities.
    """
    out = {key: {metric: [] for metric in METRICS} for key in plans}
    if B == 0 or family_n < 2:
        return out
    rng = np.random.default_rng(seed)
    family_maps = {key: inverse[masks[key]] for key in plans}
    for _ in range(B):
        counts = np.bincount(rng.integers(0, family_n, size=family_n), minlength=family_n)
        for key, plan in plans.items():
            values = plan.evaluate(counts[family_maps[key]])
            for metric in METRICS:
                out[key][metric].append(values[metric])
    return out


def benchmark_metrics(predictions, truth, km, bootstrap, seed):
    """Paired metrics on identical people and identical family-bootstrap draws."""
    from itertools import combinations
    ids, groups, time, event, aligned, qc, finite = _align(predictions, truth)
    common = qc & finite
    y, w = km.labels_weights(time, event)
    families, inv = np.unique(groups[common], return_inverse=True)
    n = int(common.sum())
    names = [k for k in ("clinical","glmnet","lightgbm") if k in aligned]
    plans = {k: _MetricPlan(time[common], event[common], aligned[k]["probability"][common],
                            y[common], w[common]) for k in names}
    point = {k: v.evaluate(np.ones(n)) for k,v in plans.items()}
    masks = {k:np.ones(n, bool) for k in plans}
    draws = _bootstrap(plans, masks, inv, len(families), bootstrap, seed)
    info = dict(test_N=len(ids), N=n, families=len(families), events=int(event[common].sum()),
                horizon_events=int(y[common].sum()), known_N=int((w[common]>0).sum()), horizon_years=km.horizon)
    def interval(value, samples):
        return _interval(value, samples, bootstrap, max(20, math.ceil(.8*bootstrap)), len(families))
    results, contrasts = [], []
    for name in names:
        for metric in METRICS:
            value=point[name][metric]
            results.append(dict(model=name,metric=metric,estimate=value,**info,
                                **interval(value,draws[name][metric])))
    for ref,name in combinations(names,2):
        for metric in METRICS:
            value=point[name][metric]-point[ref][metric]
            paired=np.asarray(draws[name][metric])-np.asarray(draws[ref][metric])
            contrasts.append(dict(model=name,reference=ref,metric=metric,difference=value,
                                  **info,**interval(value,paired)))
    return dict(performance=pd.DataFrame(results), contrasts=pd.DataFrame(contrasts),
                evaluation_status=pd.DataFrame([dict(model=k,status="evaluated") for k in names]))
