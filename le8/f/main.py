"""One unrelated-family split per endpoint. Shared immutable shortlist."""

from pathlib import Path
import json, os, subprocess, traceback
import sys as _runner_sys
_runner_sys.path.append(str(Path(__file__).resolve().parents[2] / "0f"))
from trait_runner import WORK, csv, parser, publish, setup


def options():
    p = parser("le8", "Distal incident risk, interactions and group-level molecular explanation")
    p.add_argument(
        "--data",
        type=Path,
        default=Path(os.getenv("DIR_YGB", WORK / "phe/ygb")),
        help="phenotype root containing Rdata/",
    )
    p.add_argument("--groups", type=Path, help="KING component TSV with eid and group")
    p.add_argument(
        "--pgs", dest="genes", type=csv, help="traits without .pgs, defaults to all traits in --Y"
    )
    p.add_argument(
        "--pgs-provenance",
        choices=["unknown", "external", "out_of_fold", "in_sample"],
        default="unknown",
        help="applies to every included score",
    )
    p.add_argument(
        "--scores", choices=["stored", "rebuild"], default="rebuild", help="baseline scores in RDS"
    )
    p.add_argument("--cutoff", help="last follow-up YYYY-MM-DD, default from pheno.R")
    p.add_argument(
        "--all-ancestries", action="store_true", help="remove default White stratum restriction"
    )
    p.add_argument("--horizon", type=float, default=10.0, help="years")
    p.add_argument(
        "--explain",
        choices=["auto", "always", "off"],
        default="auto",
        help="auto requires locked tuning AUC > 0.80",
    )
    p.add_argument("--biom", type=csv, default="prot,met", help="explanation layers")
    for key, n, desc in [
        ("seed", 2026, "prespecified random seed"),
        ("bootstrap", 500, "paired family draws"),
        ("iterations", 150, "boosting steps"),
        ("trees", 80, "proxy regressor trees"),
        ("budget", 50, "marker cap per panel"),
        ("modules", 6, "modules per panel"),
    ]:
        p.add_argument("--" + key, type=int, default=n, help=desc)
    o = p.parse_args()
    o.genes = o.genes or o.Y
    if not set(o.Y) <= set(o.genes):
        p.error("Include each outcome in --pgs")
    if not set(o.biom) <= {"prot", "met"}:
        p.error("Invalid --biom")
    if not (
        2 <= o.modules <= o.budget
        and o.iterations >= 1
        and o.bootstrap >= 20
        and o.trees >= 1
        and 0 <= o.seed <= 4294967295
        and 0 < o.horizon <= 50
    ):
        p.error("Invalid numerical parameter")
    return o


def analyze(o, y, out, tmp):
    import pandas as pd
    from cohort import prepare, find_file
    from metrics import censoring
    from predict import derive, locked
    from predict import score_scan, additive, same_score, restricted_auc, health_genetics_grid
    from c4_connect import explain

    d, basic, scores, pgs = prepare(o, y, out, tmp)
    counts = d.groupby("role")[["case", "control"]].sum()
    info = dict(
        Y=y,
        horizon=o.horizon,
        provenance=o.pgs_provenance,
        pgs_overlap_unresolved=o.pgs_provenance not in ("external", "out_of_fold"),
    )
    if any(
        k not in counts.index or counts.loc[k].min() < n
        for k, n in [("fit", 40), ("calibrate", 10), ("tune", 10), ("test", 10)]
    ):
        info["status"] = "skipped_sparse_endpoint"
    else:
        d["w"] = censoring(d, o.horizon)
        u = derive(d, basic, scores, pgs, y)
        gate, winner, pred = locked(d, u, pgs, o, out)
        info.update(status="risk_complete", winner=winner, gate=gate)
        same_score(d, u, pred, winner, out)
        health_genetics_grid(d, u, pred, winner, out)
        restricted_auc(d, u, pred, winner, out, o.bootstrap, o.seed)
        additive(d, u, out)
        if (
            counts.loc["test", "case"] >= max(60, u["principal"].shape[1])
            and counts.loc["fit", "case"] >= 100
        ):
            score_scan(d, u, out)
            info["interaction_tests"] = "ok"
        else:
            info["interaction_tests"] = "sparse"
        for layer in o.biom:
            if o.explain == "off" or (o.explain == "auto" and not gate):
                info[layer] = "disabled" if o.explain == "off" else "tuning_gate_not_met"
            elif not (find_file(o.data, layer + ".raw") or find_file(o.data, layer)):
                info[layer] = "missing_assay"
            else:
                temp = tmp / layer
                temp.mkdir()
                # Never publish partial molecular panels or discard a finished risk evaluation
                # because a platform's optional input export failed.
                panel = temp / "results"
                try:
                    info[layer] = explain(layer, d, u, pred[winner], o, panel, temp)
                    panel.rename(out / layer)
                except (OSError, ValueError, subprocess.CalledProcessError) as exc:
                    info[layer] = "failed_" + type(exc).__name__
                    info["status"] = "risk_complete_platform_error"
                    traceback.print_exc()
    pd.DataFrame([info]).to_csv(out / "status.csv", index=False)
    print(info, flush=True)


def aggregate(o, out):
    import pandas as pd

    sources = {}
    files = {}
    for y in o.Y:
        src = o.analysis_root / "main" / y
        if not (src / "run.json").is_file():
            raise FileNotFoundError(f"Missing completed task for {y}. Check job logs or select --Y")
        r = json.loads((src / "run.json").read_text())
        keys = [
            "data",
            "groups",
            "genes",
            "scores",
            "all_ancestries",
            "cutoff",
            "horizon",
            "seed",
            "pgs_provenance",
            "iterations",
            "bootstrap",
            "trees",
            "budget",
            "modules",
            "explain",
            "biom",
        ]
        signature = [r["code_sha256"]] + [r["options"][k] for k in keys]
        if sources and signature != previous:
            raise ValueError("Heterogeneous runs. Aggregate compatible traits separately")
        previous = signature
        sources[y] = r["completed_utc"]
        for f in sorted(src.rglob("*.csv")):
            if f.name in ["assay_processing.csv", "module_members.csv", "marker_pool.csv"]:
                continue
            try:
                df = pd.read_csv(f, dtype=str, keep_default_na=False)
            except pd.errors.EmptyDataError:
                continue
            df["Y"] = y
            if f.parent != src:
                df["platform"] = f.parent.name
            files.setdefault(f.name, []).append(df)
    for f, a in files.items():
        b = pd.concat(a, ignore_index=True)
        if f == "interaction_tests.csv":
            from metrics import bh

            b["q_all_outcomes_test"] = bh(pd.to_numeric(b.p_test, errors="coerce"))
        b[["Y"] + [k for k in b if k != "Y"]].to_csv(out / f, index=False)
    overview = pd.concat(files["status.csv"], ignore_index=True)
    if "primary.csv" in files:
        overview = overview.merge(
            pd.concat(files["primary.csv"], ignore_index=True),
            on=["Y", "winner"],
            how="left",
            validate="1:1",
        )
    overview.to_csv(out / "overview.csv", index=False)
    (out / "sources.json").write_text(json.dumps(sources, indent=2))


if __name__ == "__main__":
    o = options()
    for unit in setup(o, "le8", o.Y):
        if o.command == "paper":
            with publish(o, "le8", "paper/distal", "paper") as (out, tmp):
                aggregate(o, out)
        else:
            with publish(o, "le8", "main/" + unit, unit) as (out, tmp):
                analyze(o, unit, out, tmp)
