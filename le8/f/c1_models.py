"""Clinical and molecular benchmark preparation and fitting for incident disease."""
from __future__ import annotations
from dataclasses import asdict
from pathlib import Path
from types import SimpleNamespace
import json
import subprocess
import shutil
import joblib
import numpy as np
import pandas as pd
import abm

VERSION = "icd_ref_benchmark_v1"
HERE = Path(__file__).resolve().parent

class InsufficientDevelopmentSupport(ValueError):
    """A valid cohort cannot support the predeclared prediction protocol."""

    def __init__(self, audit, config):
        self.audit = audit
        self.horizon = config.horizon
        self.minimum = config.min_events
        failures = [f"{row['role']}: cases={row['known_cases']}, controls={row['known_controls']}"
                    for row in audit if row["required"] and not row["sufficient"]]
        super().__init__(
            f"Insufficient known cases/controls after technical QC at horizon={self.horizon:g} years "
            f"(minimum={self.minimum} per class): " + "; ".join(failures) +
            ". Early-censored rows remain unknown; prediction was not fitted.")


def check_development_support(parts, y, w, qc, config, *, require_gate=False, required_roles=None):
    """Conventional assessment can fall back; TwinABM's fitted gate cannot."""
    audit = []
    for role in abm.ROLES[:4]:
        ix = parts[role]
        known = w[ix] > 0
        cases = int(np.sum(known & (y[ix] == 1)))
        controls = int(np.sum(known & (y[ix] == 0)))
        audit.append(dict(role=role, N=len(ix), technical_qc_pass=int(np.sum(qc[ix])),
            technical_qc_failed=int(np.sum(~qc[ix])), known_cases=cases, known_controls=controls,
            unknown_after_qc=int(np.sum(qc[ix] & ~known)), minimum_per_class=config.min_events,
            required=(role in required_roles if required_roles is not None else require_gate or role != "tune_gate"),
            sufficient=min(cases, controls) >= config.min_events))
    if any(row["required"] and not row["sufficient"] for row in audit):
        raise InsufficientDevelopmentSupport(audit, config)
    return audit


def context(development, test_x, config, *, required_roles=None):
    """One numerical contract. The only outcomes accepted are development labels."""
    config.validate()
    d, t = development, test_x
    names = list(map(str, d["feature_names"]))
    if names != list(map(str, t["feature_names"])):
        raise ValueError("Development/test feature schema mismatch")
    if set(d["role"].astype(str)) != set(abm.ROLES):
        raise ValueError("Exactly five development roles are required")
    X = np.concatenate([d["X"], t["X"]])
    ids = np.concatenate([d["eid"], t["eid"]]).astype(str)
    groups = np.concatenate([d["group"], t["group"]]).astype(str)
    roles = np.concatenate([d["role"], np.repeat("test", len(t["eid"]))]).astype(str)
    abm.TwinABM.validate_features(X, ids, groups)
    rg = pd.DataFrame({"g": groups, "r": roles}).groupby("g").r.nunique()
    if (rg > 1).any():
        raise ValueError("A family crosses fitting/tuning/calibration/test roles")
    forbidden = {"time", "event", "outcome", "target", "prevalent_status", "role", "split", "diagnosis_date"}
    if forbidden & {n.lower() for n in names} or any(n.lower().endswith((".t2e", ".yt2e", ".bi2e")) for n in names):
        raise ValueError("Outcome metadata in predictors")
    if len(names) != X.shape[1] or len(set(names)) != len(names):
        raise ValueError("Feature names must be unique and aligned")
    parts = {r: np.flatnonzero(roles == r) for r in (*abm.ROLES, "test")}
    fit_rows = np.concatenate([parts[r] for r in abm.ROLES[:4]])
    dt, de = np.asarray(d["time"], float), np.asarray(d["event"])
    if dt.shape != (len(d["eid"]),) or de.shape != dt.shape:
        raise ValueError("Development outcomes must align with the feature roster")
    if (not np.isfinite(dt[fit_rows]).all() or (dt[fit_rows] <= 0).any()
            or not np.isin(de[fit_rows], [0, 1]).all()):
        raise ValueError("Invalid fitting-role survival outcomes")
    b = parts["build"]
    prep = abm.NumericPrep().fit(X[b], config)
    qc = prep.technical_qc(X)
    km = abm.CensoringKM().fit(d["time"][b][qc[b]], d["event"][b][qc[b]],
                             config.horizon, config.min_censor_survival)
    y, w = np.zeros(len(X), int), np.zeros(len(X))
    y[fit_rows], w[fit_rows] = km.labels_weights(d["time"][fit_rows], d["event"][fit_rows])
    w *= qc
    check_development_support(parts, y, w, qc, config, required_roles=required_roles)
    z = prep.transform(X)
    return SimpleNamespace(development=d, test_x=t, X=X, ids=ids, groups=groups, roles=roles,
        parts=parts, names=names, cfg=config, prep=prep, km=km, y=y, w=w, qc=qc, z=z,
        common_support=None, common_geometry=None, support_cache={}, clinical_cache={}, count_cache={})


class GlmnetPathUnavailable(ValueError):
    """The converged penalties did not bracket a supported tuning choice."""


def freeze_benchmark(c, probability, out, *, fitted, metadata):
    """Publish calibrated risk on the frozen roles without fitting a neighbor model."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    p = np.asarray(probability, float)
    if p.shape != (len(c.ids),) or not np.isfinite(p).all() or np.any((p < 0) | (p > 1)):
        raise ValueError("Expected one finite risk probability per participant")
    fitted.update(feature_names=c.names, config=asdict(c.cfg), version=VERSION)
    joblib.dump(fitted, out/"model_LOCAL_ONLY.joblib", compress=3)
    joblib.dump(c.km, out/"censoring_model_LOCAL_ONLY.joblib", compress=3)
    abm.json_write(out/"MODEL_FROZEN.json", dict(metadata, version=VERSION, test_outcomes_used=False))
    for role in ("tune_gate", "calibration_fit", "calibration_audit", "test"):
        ix = c.parts[role]
        joblib.dump(dict(eid=c.ids[ix], group=c.groups[ix], probability=p[ix],
                         technical_qc=c.qc[ix], metadata=metadata),
                    out/f"{role}_predictions_LOCAL_ONLY.joblib", compress=3)
    return metadata


def fit_glmnet(c, out, r_bin="Rscript"):
    """Actual R glmnet binomial LASSO; never relabel a sklearn surrogate."""
    out = Path(out); out.mkdir(parents=True, exist_ok=True)
    work = out / "tmp/glmnet_inputs"; work.mkdir(parents=True)
    np.asarray(c.z, dtype="<f8").tofile(work / "X.bin")
    pd.DataFrame({"role": c.roles, "y": c.y, "weight": c.w}).to_csv(work / "roles.tsv", sep="\t", index=False)
    abm.json_write(work / "config.json", dict(n=len(c.ids), p=c.z.shape[1], seed=c.cfg.seed,
        maxit=5000, feature_names=[c.names[j] for j in c.prep.keep]))
    subprocess.run([r_bin, str(HERE / "c1_unified_glmnet.R"), str(work), str(out)], check=True)
    tuning = json.loads((out / "glmnet_fit.json").read_text())
    if tuning["status"] == "unavailable_lambda_selection":
        shutil.rmtree(work)
        raise GlmnetPathUnavailable(tuning["reason"])
    raw = np.fromfile(out / "raw_probability_LOCAL_ONLY.bin", dtype="<f8")
    if len(raw) != len(c.ids):
        raise ValueError("R glmnet prediction row count mismatch")
    # These files duplicate the prepared inputs and frozen model; discard only
    # this private bridge's intermediates after successful R projection.
    shutil.rmtree(work)
    (out / "raw_probability_LOCAL_ONLY.bin").unlink()
    cal = c.parts["calibration_fit"]
    calibrator = abm.Calibrator().fit(raw[cal], c.y[cal], c.w[cal])
    p = calibrator.predict(raw)
    return freeze_benchmark(c, p, out, fitted=dict(prep=c.prep, km=c.km,
        calibrator=calibrator, r_model_file="glmnet_model_LOCAL_ONLY.rds"), metadata=dict(
        method="glmnet", engine="R glmnet", target="IPCW fixed-horizon incident logistic LASSO",
        scientific_status="matched-protocol implementation inspired by Pradeep; not exact publication reproduction",
        actual_device="cpu", tuning=tuning, fit_build_N=int(np.sum(c.w[c.parts['build']] > 0)),
        molecular_budget="all build-QC-passed features", case_loss_pruning=False))


def fit_lightgbm(c, out):
    from lightgbm import LGBMClassifier
    b, t, cal = (c.parts[r] for r in ("build", "tune_model", "calibration_fit"))
    b, t = b[c.w[b] > 0], t[c.w[t] > 0]
    best, trials = None, []
    for leaves in (7, 15, 31):
        fit = LGBMClassifier(n_estimators=c.cfg.tree_iterations, num_leaves=leaves,
            learning_rate=.03, min_child_samples=40, reg_lambda=10, n_jobs=c.cfg.cores,
            random_state=c.cfg.seed, verbosity=-1, deterministic=True, force_col_wise=True)
        fit.fit(c.z[b], c.y[b], sample_weight=c.w[b]/c.w[b].mean())
        pred = fit.predict_proba(c.z[t])[:,1]
        score = float(np.average(abm.logloss_rows(c.y[t], pred), weights=c.w[t]))
        trials.append(dict(num_leaves=leaves, tune_logloss=score))
        if best is None or score < best[0]: best = (score, fit)
    raw = best[1].predict_proba(c.z)[:,1]
    calibrator = abm.Calibrator().fit(raw[cal], c.y[cal], c.w[cal])
    return freeze_benchmark(c, calibrator.predict(raw), out,
        fitted=dict(prep=c.prep, km=c.km,
        model=best[1], calibrator=calibrator), metadata=dict(
        method="lightgbm", engine="LightGBM", actual_device="cpu", tuning=trials,
        fit_build_N=len(b), molecular_budget="all build-QC-passed features", case_loss_pruning=False))
