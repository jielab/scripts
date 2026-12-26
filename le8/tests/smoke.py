"""Generates disposable fictional records. No inputs or cluster needed."""

import tempfile, sys, os, subprocess, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "f"))
import sys as _runner_sys
_runner_sys.path.append(str(Path(__file__).resolve().parents[2] / "0f"))
from trait_runner import TRAITS
from cohort import SCORES, split_groups
from metrics import auc, delta_ok, fmt


def simulate(p):
    r = np.random.default_rng(5515)
    n = 5200
    x = r.choice([0, 30, 50, 80, 100], size=(n, 8))
    z = (x - 50.0) / 40.0
    g = r.normal(size=(n, 6))
    d = pd.DataFrame(
        dict(
            eid=np.arange(n) + 1,
            group=np.arange(n) // 2,
            age=r.integers(42, 70, n),
            sex=r.integers(2, size=n),
            tdi=r.normal(size=n),
            PC1=r.normal(size=n),
            PC2=r.normal(size=n),
            birth_date="1955-02-01",
            date_attend="2010-01-01",
            date_lost="",
            date_death="",
        )
    )
    d["ethnic.c"] = "White"
    d.loc[::40, "date_lost"] = "2012-01-01"
    d["alcohol.c"] = r.choice(["never", "previous", "current"], size=n)
    d["smoke.c"] = np.where(x[:, 2] == 0, "current", "never")
    d["sleep_duration"] = np.where(x[:, 3] == 100, 8, 5)
    d["bmi"] = 39 - 0.18 * x[:, 4] + r.normal(size=n)
    d["sbp"] = 165 - 0.4 * x[:, 7] + r.normal(size=n)
    d["hba1c_ngsp"] = 9 - 0.03 * x[:, 6]
    d["nonhdl"] = 180 - 0.7 * x[:, 5]
    for i, s in enumerate(SCORES):
        d[s + ".pts"] = x[:, i]
    for j, y in enumerate(TRAITS.split(",")):
        d[y + ".pgs"] = g[:, j]
        eta = (
            -1.6
            + 0.5 * g[:, j]
            + 0.6 * d.sex
            + 0.05 * (d.age - 53)
            - 0.4 * z[:, 1]
            + 0.5 * z[:, 4] * z[:, 2]
            - 0.35 * z[:, 0] * g[:, j]
        )
        case = r.random(n) < expit(eta)
        d["fod_icd10_" + y] = np.where(case, "2014-02-01", "")
        d["cnt_icd10_" + y] = case.astype(int)
        d["fod_ref_" + y] = ""
        d["cnt_ref_" + y] = 0
        d.loc[0, "fod_icd10_" + y] = "2005-01-01"
        d.loc[1, "fod_icd10_" + y] = ""
        d.loc[1, "cnt_icd10_" + y] = 0
        d.loc[1, "fod_ref_" + y] = "2015-01-01"
    d.to_csv(p / "all.tsv", sep="\t", index=False)
    for layer in ["prot", "met"]:
        signals = np.column_stack([z, g, z[:, 4] * z[:, 2], g[:, 0] * z[:, 0]])
        x = np.column_stack([signals + 0.55 * r.normal(size=signals.shape), r.normal(size=(n, 36))])
        data = pd.DataFrame(
            x + (12 if layer == "met" else 0), columns=["m" + str(i) for i in range(x.shape[1])]
        )
        data["eid"] = d.eid
        data.sample(frac=1, random_state=112).to_csv(p / (layer + ".tsv"), sep="\t", index=False)
    return d


def run():
    assert fmt(0.049) == "0.05" and not delta_ok(0.049) and delta_ok(0.05)
    assert auc(np.array([1, 0, 1, 0]), np.ones(4), np.ones(4)) == 0.5
    with tempfile.TemporaryDirectory() as td:
        p = Path(td)
        d = simulate(p)
        assert np.all(np.diff(split_groups(d.group, 2026))[::2] == 0)
        args = [
            "--data",
            td,
            "--analysis-root",
            str(p / "out"),
            "--submit",
            "local",
            "--cores",
            "1",
            "--iterations",
            "10",
            "--bootstrap",
            "25",
            "--modules",
            "4",
            "--budget",
            "12",
            "--trees",
            "8",
            "--explain",
            "always",
        ]
        subprocess.run(["bash", str(root / "le8.sh"), "run"] + args, check=True)
        subprocess.run(["bash", str(root / "le8.paper.sh"), "run"] + args, check=True)
        base = p / "out/main/cvd_cad"
        meta = json.loads((base / "selection.json").read_text())
        assert len(meta["genes"]) == 6
        assert len(pd.read_csv(p / "out/paper/distal/primary.csv")) == 6
        counts = pd.read_csv(base / "interaction_tests.csv").groupby("family").size()
        assert (
            counts["LE8_by_LE8"] == 28 and counts["LE8_by_PGS"] == 48 and counts["PGS_by_PGS"] == 15
        )
        for layer in ("prot", "met"):
            t = pd.read_csv(base / layer / "module_members.csv")
            assert (t.groupby("panel").size() == 12).all() and t.panel.nunique() >= 5
            assert (
                not t.in_supervised_pool[t.panel == "YSP"].any()
                and t.in_supervised_pool[t.panel == "YS"].all()
            )
            assert (t.groupby("panel").module.nunique() == 4).all()
            test = pd.read_csv(base / layer / "inferred_proxy_test.csv", dtype=str)
            ver = pd.read_csv(base / layer / "proxy_verdict.csv")
            assert len(ver[(ver.model == "YS") & (ver.reference == "NS")]) == 1
            assert test.AUC.str.fullmatch(r"\d\.\d{2}").all()
        # Removing all assay files must leave the primary risk output identical.
        for layer in ("prot", "met"):
            (p / (layer + ".tsv")).unlink()
        old = (base / "clinical_test.csv").read_bytes()
        subprocess.run(
            ["bash", str(root / "le8.sh"), "run"]
            + args
            + ["--Y", "cvd_cad", "--pgs", TRAITS, "--explain", "auto"],
            check=True,
        )
        assert old == (base / "clinical_test.csv").read_bytes()
        from cohort import classify

        example = d.iloc[:4].copy()
        example["fod_icd10_cvd_cad"] = ["2011-01-01", "", "2013-02-01", ""]
        example["cnt_icd10_cvd_cad"] = [1, 0, 1, 0]
        example["fod_ref_cvd_cad"] = ["2009-01-01", "2013-01-01", "", ""]
        example["cnt_ref_cvd_cad"] = [1, 1, 0, 0]
        example = example.mask(example.eq(""))
        status = classify(example, "cvd_cad", "2023-04-01")
        assert status.icd_state.to_list() == ["prevalent", "ref_only", "incident", "control"]
        assert not meta["tuning_gate"]
        assert pd.read_csv(base / "status.csv").prot.iloc[0] == "tuning_gate_not_met"
        d["fod_icd10_cvd_cad"] = ""
        d["cnt_icd10_cvd_cad"] = 0
        d["fod_icd10_mi"] = np.where(
            d["mi.pgs"] + np.random.default_rng(514).normal(0, 0.5, len(d)) > 0.4, "2015-04-11", ""
        )
        d["cnt_icd10_mi"] = d["fod_icd10_mi"].ne("").astype(int)
        d.to_csv(p / "all.tsv", sep="\t", index=False)
        subprocess.run(
            ["bash", str(root / "le8.sh"), "run"]
            + args
            + ["--Y", "cvd_cad,mi", "--explain", "auto"],
            check=True,
        )
        assert pd.read_csv(base / "status.csv").status.iloc[0] == "skipped_sparse_endpoint"
        high = pd.read_csv(base.parent / "mi/status.csv")
        assert high.gate.iloc[0] and high.prot.iloc[0] == "missing_assay"
        print(
            "PASS six outcomes, two proxy platforms, family isolation, assay invariance, both gates and sparse endpoint"
        )


if __name__ == "__main__":
    run()
