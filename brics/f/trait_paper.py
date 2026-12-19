"""Evaluate a frozen trait on its own untouched TEST rows and publish aggregate figure data."""
import json
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import numpy as np
import pandas as pd

from core2 import aligned,atomic_json,atomic_table,read_table,stamp
from file_lock import file_lock
from methods_report import evaluate_method,read_scores
from trait_context import set_outcome,is_binary

def prsformer_report(cfg, root, trait, roster, development, test_y, preds, *, check_only=False):
    """Compare a completed single-trait PRSformer export on precisely the same TEST families."""
    from core2 import check_roles, identified
    from file_state import file_record
    from output_layout import module_root

    folder = module_root(root, "prsformer")
    receipt_path = folder / "qc" / f"export-{trait}.json"
    def status(state, reason, **details):
        row = dict(trait=trait, status=state, detail=reason, **details)
        return {"prsformer_status": pd.DataFrame([row])}

    standard = folder / "main" / trait
    has_receipt = receipt_path.is_file()
    evidence = "export_receipt" if has_receipt else "validated_worker_outputs"
    try:
        if has_receipt:
            receipt = json.loads(receipt_path.read_text())
            if receipt["status"] != "predicted" or set(receipt["predictions"]) != {trait}:
                raise ValueError("Export receipt is incomplete or for a different task")
            raw_path = Path(receipt["source"]["path"])
            if stamp(raw_path) != receipt["source"]:
                raise ValueError("Raw predictions changed after export")
            exported = Path(receipt["predictions"][trait])
        else:
            # A historical completed worker may lack only its separate export receipt.
            # Both prediction files, the worker records and the original masked
            # preparation must still agree. No files are regenerated or overwritten.
            raw_path = standard / "test_predictions.tsv.gz"
            exported = standard / "prsformer.predictions.tsv.gz"
            if not raw_path.is_file() or not exported.is_file():
                missing=[str(f) for f in (raw_path,exported) if not f.is_file()]
                return status("no_completed_export", "Missing " + ", ".join(missing))

        # The worker evaluation binds the actual prepared cohort and output used for this checkpoint.
        run = raw_path.parent
        evaluation = json.loads((run / "evaluation.json").read_text())
        if file_record(raw_path) != evaluation["outputs_file_record"][raw_path.name]:
            raise ValueError("Raw predictions differ from the completed worker run")
        data_path = folder / "tmp" / trait / "data.tsv.gz"
        adapter = run / "adapter.json"
        if adapter.is_file():
            cmd = json.loads(adapter.read_text())["worker_command"]
            if "--data" not in cmd:
                raise ValueError("Missing cohort path in PRSformer worker command")
            data_path = Path(cmd[cmd.index("--data") + 1])
        else:
            # Predict-only exports can use a custom cache and have no training adapter in run/.
            from prsformer2 import trait_config, _options
            options = _options(trait_config(cfg, root, [trait]), "prepare")
            data_path = Path(options["cache_dir"]) / "data.tsv.gz"
        if file_record(data_path) != evaluation["inputs"]["data_file_record"]:
            raise ValueError("Prepared cohort differs from the actual worker inputs")
        prepared = json.loads((data_path.parent / "preparation.json").read_text())
        if evaluation.get("preparation_signature") and evaluation["preparation_signature"] != prepared.get("signature"):
            raise ValueError("Worker and preparation signatures differ")
        if prepared["traits"] != [trait] or prepared["covariates"] != list(cfg["benchmark"]["covariates"]):
            raise ValueError("Modeled task or covariate set differs")
        n_people, n_variants = map(int, prepared["shape"])
        small_run = bool(prepared["small_data_experiment"])
        if prepared["outputs"]["data"] != stamp(data_path):
            raise ValueError("Prepared cohort stamp changed")

        # An internal audit can run before the next BRICS cohort exists.
        # It cannot certify a match to that new cohort or produce TEST metrics.
        internal_only = roster is None
        if not check_only and (internal_only or development is None or test_y is None):
            raise ValueError("Formal scoring requires the BRICS cohort and labels")
        data = identified(read_table(data_path), "Prepared PRSformer input")
        if n_people != len(data) or n_variants < 1:
            raise ValueError("Invalid dimensions in preparation record")
        if internal_only:
            roster = data[["id","target","group","brics_role"]].rename(
                columns={"target":"ancestry","group":"group_id","brics_role":"role"})
        else:
            roster = identified(roster)
            if set(data.id) != set(roster.id):
                raise ValueError("Different participant roster")
            data = aligned(data, roster.id)
            for a, b in (("target", "ancestry"), ("group", "group_id"), ("brics_role", "role")):
                if not np.array_equal(data[a].astype(str), roster[b].astype(str)):
                    raise ValueError("Different " + b + " assignments")
        check_roles(roster)
        if roster.ancestry.isna().any() or roster.group_id.astype(str).str.strip().eq("").any():
            raise ValueError("Missing genetic reference group or family assignment")
        ids = roster.id
        test = roster.role.eq("test").to_numpy()
        cal = roster.role.eq("calibration").to_numpy()
        held = test | cal
        for field in cfg["benchmark"]["covariates"]:
            vals=data[field].to_numpy(float)
            if np.isinf(vals).any():
                raise ValueError("Infinite covariate values: " + field)
            if not internal_only and not np.allclose(vals, roster[field].to_numpy(float), rtol=1e-10, atol=1e-12, equal_nan=True):
                raise ValueError("Different covariate values: " + field)
        worker_split = roster.role.map({"train":"train", "tune":"validation", "calibration":"test", "test":"test"})
        if not np.array_equal(worker_split, data.split):
            raise ValueError("Different worker training/validation/held-out assignments")
        labels = data[trait].to_numpy(float)
        if not np.isnan(labels[held]).all() or np.isinf(labels).any():
            raise ValueError("Unmasked held-out outcomes or infinite labels")
        for role in ("train","tune"):
            observed = labels[roster.role.eq(role).to_numpy() & np.isfinite(labels)]
            if not len(observed) or (is_binary(trait) and not np.isin(observed,[0,1]).all()):
                raise ValueError("Invalid or empty " + role + " labels")
        if development is not None and not np.allclose(labels[~held], development[~held], equal_nan=True, rtol=1e-10, atol=1e-12):
            raise ValueError("Mismatched training or tuning labels")

        output = identified(read_table(exported, ["id", "prsformer.prediction"]))
        if set(output.id) != set(ids):
            raise ValueError("Mismatched export roster")
        values = aligned(output, ids)["prsformer.prediction"].to_numpy(float)
        if not np.isnan(values[~held]).all() or not np.isfinite(values[held]).all():
            raise ValueError("Incomplete or incorrectly masked held-out predictions")
        raw = identified(read_table(raw_path))
        if set(raw.id) != set(ids[held]) or not raw.trait.eq(trait).all() or not raw.split.eq("test").all() or raw.y.notna().any():
            raise ValueError("Invalid held-out worker records")
        raw = aligned(raw, ids[held])
        if "target" in raw and not np.array_equal(raw.target.astype(str), roster.loc[held,"ancestry"].astype(str)):
            raise ValueError("Worker reference groups differ")
        if not np.allclose(raw.prediction.to_numpy(float), values[held], rtol=1e-12, atol=1e-12):
            raise ValueError("Export no longer agrees with worker predictions")
        own_base = raw.baseline.to_numpy(float)
        if not np.isfinite(own_base).all():
            raise ValueError("Invalid PRSformer covariate-only predictions")
        if is_binary(trait) and (np.any((values[held] < 0) | (values[held] > 1)) or np.any((own_base < 0) | (own_base > 1))):
            raise ValueError("Invalid probabilities")
    except (OSError, EOFError, KeyError, ValueError, IndexError, TypeError, AttributeError) as exc:
        return status("incompatible_export", str(exc))

    if check_only:
        # Resolve symlinks before telling the operator the export can survive a clean run.
        required=[raw_path, exported, run/"evaluation.json", data_path, data_path.parent/"preparation.json"]
        if has_receipt:required.append(receipt_path)
        if adapter.is_file():required.append(adapter)
        for path in required:
            for name in ("main","jobs","logs","controls","locus_ablation","paper"):
                if path.resolve().is_relative_to((root.parent/name).resolve()):
                    return status("depends_on_old_output", "Preserve this PRSformer dependency before cleanup: "+str(path))
        if internal_only or development is None:
            return status("export_ok", f"PRSformer export internally verified. BRICS cohort match pending. PRSformer TEST n={int(test.sum())}",
                          evidence=evidence, variants=n_variants, small_data_experiment=small_run)
        return status("ready", f"Matched current roster, roles, families, covariates and masked labels. TEST n={int(test.sum())}",
                      evidence=evidence, variants=n_variants, small_data_experiment=small_run)
    refs = {n: preds[n][test] for n in (
        "covariate", "single.global", "single.regional", "single.stack",
        "csx.population", "disco", "block.stack", "universal.auto") if n in preds}
    refs["prsformer.covariate"] = own_base[test[held]]
    # The exported prediction already includes the TRAIN-only linear/logistic covariate baseline.
    perf, pairs, curves = evaluate_method(trait, "prsformer", test_y, values[test], values[cal],
        roster.loc[test].reset_index(drop=True), roster.loc[cal, "ancestry"].to_numpy(), refs, preds["covariate"][test], cfg)
    out = status("evaluated", "Matched TEST comparison of frozen single-trait predictions",
        evidence=evidence, test_roster=int(test.sum()),
        train_labeled=int(np.isfinite(labels[roster.role.eq("train")]).sum()),
        tune_labeled=int(np.isfinite(labels[roster.role.eq("tune")]).sum()), test_evaluable=int(np.isfinite(test_y).sum()),
        variants=n_variants, small_data_experiment=small_run,
        bootstrap=cfg["evaluation"]["bootstrap"])
    # Raw contrasts use the existing evaluated-method minus reference convention.
    # For the displayed summary, positive means the comparator exceeds PRSformer.
    metric = "AUROC" if is_binary(trait) else "predictive_R2"
    value = "auroc" if is_binary(trait) else "r2"
    primary = pairs.loc[pairs.metric.eq(metric)].copy()
    primary = primary.merge(perf[["trait","ancestry","n_evaluable","families",value]],
                              on=["trait","ancestry"],validate="many_to_one")
    primary["prsformer_value"] = primary[value]
    primary["comparator_value"] = primary[value] - primary.difference
    primary["comparator_minus_prsformer"] = -primary.difference
    primary["low"] = -primary.ci_high
    primary["high"] = -primary.ci_low
    primary["small_data_experiment"] = small_run
    primary = primary.rename(columns={"reference":"comparator"})[
        ["trait","ancestry","n_evaluable","families","metric","comparator","comparator_value",
         "prsformer_value","comparator_minus_prsformer","low","high","valid_draws","ci_status","small_data_experiment"]]
    out.update(prsformer_performance=perf, prsformer_contrasts=pairs, prsformer_curves=curves,
               prsformer_comparison=primary)
    return out


def collect(cfg,root,t):
    from benchmark2 import CalibratedModel
    from twin_evaluation import evaluate
    home=root/t
    cdir=home/"cohort"
    d=read_table(cdir/"participants.tsv.gz");dev=aligned(read_table(cdir/f"{t}.development.tsv.gz"),d.id,allow_missing=True)
    test=d.role.eq("test");cal=d.role.eq("calibration");train=d.role.eq("train") & dev.y.notna()
    if dev.y[test].notna().any():raise ValueError("TEST outcomes in development")
    te=d.loc[test].reset_index(drop=True)
    yy=aligned(read_table(cdir/f"_private/{t}.test.tsv.gz"),te.id).y.to_numpy(float)
    if np.isinf(yy).any() or not np.isfinite(yy).any():raise ValueError("No usable TEST outcomes")
    binary=is_binary(t)
    if binary and not np.isin(yy[np.isfinite(yy)],[0,1]).all():raise ValueError("Invalid binary TEST outcomes")
    y=dev.y.to_numpy(float)
    covnames=cfg["benchmark"]["covariates"]
    sources={};meta={}
    def add(folder,names,rel="predictions.tsv.gz"):
        path=home/folder/rel
        for n in names:sources[n]=(folder,path,n+".prediction")
    add("single.stack",["single.genomewide","single.global","single.regional","single.ridge","single.stack"])
    add("abm",["abm.trim","abm.random","abm.match.raw","abm.match"])
    if cfg["discovery"]["multi"]:
        add("",["csx.population","covariate"],"baseline.predictions.tsv.gz")
        add("",["disco"])
        for n in ["block.stack","block.glmnet","block.glmnet.disco","blocknet.disco","block.glmnet.constant"]:add(n,[n])
        for n in cfg.get("ready_optional",[]):
            add(n,[n]+(["universal.global."+n.split(".")[-1]] if n.startswith("universal.") else []))
    else:
        mdl=CalibratedModel(covnames,"binary" if binary else "continuous",1.).fit(d[train],y[train])
        meta["covariate_prediction"]=mdl.predict(d)
    preds={}
    for path in {p for _,p,_ in sources.values()}:
        names=[n for n in sources if sources[n][1]==path]
        a=read_scores(path,[sources[n][2] for n in names],d.id)
        for n in names:preds[n]=a[sources[n][2]].to_numpy(float)
    if not cfg["discovery"]["multi"]:preds["covariate"]=meta["covariate_prediction"]
    if binary and any(((v<0)|(v>1)).any() for v in preds.values()):raise ValueError("Invalid frozen probability")
    comparisons={"single.stack":["single.genomewide","single.global","single.regional"],
        "single.regional":["single.global"],"universal.auto":["universal.global.auto","disco","csx.population"],
        "universal.fixed":["universal.global.fixed"],"block.stack":["csx.population","disco"],
        "block.glmnet.disco":["block.glmnet.constant","disco"],
        "abm.match":["single.regional","single.stack","abm.match.raw"],"abm.match.raw":["single.global"],
        "abm.trim":["single.regional","abm.random"]}
    perf=[];contrast=[];curves=[]
    for name,p in preds.items():
        refs={n:preds[n][test] for n in comparisons.get(name,[]) if n in preds}
        a,b,c=evaluate_method(t,name,yy,p[test],p[cal],te,d.ancestry[cal].to_numpy(),refs,preds["covariate"][test],cfg)
        perf.append(a);contrast.append(b);curves.append(c)
    policies,errors,cuts=evaluate(cfg,root,t,home/"twins",sources)
    def table(p):return pd.read_csv(home/p,sep="\t")
    audit=json.loads((home/"twins/model.json").read_text())
    density=table("single.blocks/atlas.tsv")
    base=dict(performance=pd.concat(perf,ignore_index=True),contrasts=pd.concat(contrast,ignore_index=True),
        curves=pd.concat(curves,ignore_index=True),policies=policies,error=errors,cutoffs=cuts,atlas=density,
        coverage=table("twins/coverage.tsv"),stack_weights=table("single.stack/stack_weights.tsv"),
        coefficients=table("single.stack/block_coefficients.tsv"),ridge=table("single.stack/ridge/block_coefficients.tsv"),
        sums=table("single.blocks/sum_check.tsv"),counts=table("single.blocks/region_counts.tsv"),
        match=pd.DataFrame([json.loads((home/"abm/match.json").read_text())]),
        geometry=pd.DataFrame([{key:audit[key] for key in ("radius","radius_k","cutoff","donor_n","retained_donors","blocks","active_blocks","excluded_fraction","signal_fraction")}]))
    if cfg["discovery"]["multi"]:
        base["meta_atlas"]=table("universal.prepare.auto/atlas.tsv")
        base["gate_coefficients"]=table("block.glmnet.constant/regional_coefficients.tsv")
        base["channel_slopes"]=table("block.glmnet.constant/channel_slopes.tsv")
        weights=json.loads((home/"block.stack/model.json").read_text())["weights"]
        base["multi_weights"]=pd.DataFrame(dict(component=list(weights),weight=list(weights.values())))
    base.update(prsformer_report(cfg, root, t, d, y, yy, preds))
    return base

def publish(cfg,root,t):
    from brics_driver import record,verified
    from trait_figures import draw
    core=["single.blocks","single.stack","twins","abm"]
    home=root/t;initial=record(root,t,"single.blocks")
    if not initial.is_file():raise ValueError(f"{t}: run brics.sh run --traits {t} first")
    frozen=json.loads(initial.read_text())["inputs"]["settings"]
    frozen.update(runtime=cfg["runtime"],evaluation=cfg["evaluation"])
    m=frozen["discovery"]["multi"]
    need=core+(["block.stack","block.glmnet.constant","disco","csx","universal.auto"] if m else [])
    folder=root.parent/"paper"/t;folder.mkdir(parents=True,exist_ok=True)
    with ExitStack() as locks:
        visited=set()
        def verify(k):
            if k in visited:return
            path=record(root,t,k)
            locks.enter_context(file_lock(path.with_suffix(".lock"),exclusive=False))
            if not path.exists():raise ValueError(f"Missing {t}/{k}. Run the default analysis for this trait before paper.")
            doc=json.loads(path.read_text())
            for par in doc["inputs"]["parents"]:verify(Path(par["path"]).stem)
            if not verified(doc) or any(stamp(p["path"])!=p for p in doc["inputs"]["parents"]):
                raise ValueError(f"Stale fit {t}/{k}. Resume brics.sh run before paper.")
            visited.add(k)
        # Lock child first for reading; workers also take shared locks on parents.
        for k in need:verify(k)
        available=[]
        if m:
            for k in ("universal.auto","universal.fixed","block.lightgbm","blocknet.disco.global","direct.linear","direct.regional_ridge","direct.global_mlp","direct.blocknet"):
                if record(root,t,k).is_file():
                    # An old sensitivity run should not invalidate the primary report.
                    try:verify(k)
                    except (FileNotFoundError,ValueError):continue
                    available.append(k)
        frozen["ready_optional"]=available
        kind=set_outcome(frozen,root,t)
        data=collect(frozen,root,t)
        state=data["prsformer_status"].iloc[0]
        print(f"[PRSformer] {t} {state.status} | {state.detail}",flush=True)
        meta=dict(trait=t,outcome=kind,single_source=frozen["discovery"]["path"],
            single_source_type=frozen["discovery"]["kind"],discovery_population=frozen["discovery"].get("population_label",frozen["discovery"]["population"]),
            multi=m,missing_channels=", ".join(frozen["discovery"]["missing"]),
            validation=frozen["cohort"]["validation_status"],bootstrap=frozen["evaluation"]["bootstrap"])
        with TemporaryDirectory(dir=folder) as tmp:
            draw(Path(tmp),meta,data)
            atomic_table(data["prsformer_status"],Path(tmp)/"prsformer_status.tsv")
            cols=["trait","ancestry","n_evaluable","families","metric","comparator","comparator_value",
                  "prsformer_value","comparator_minus_prsformer","low","high","valid_draws","ci_status","small_data_experiment"]
            atomic_table(data.get("prsformer_comparison",pd.DataFrame(columns=cols)),Path(tmp)/"prsformer_comparison.tsv")
            files=sorted(Path(tmp).iterdir())
            # The index is the last file published after all eight pairs pass validation.
            manifest=folder/"index.tsv";manifest.unlink(missing_ok=True)
            for p in files:os.replace(p,folder/p.name)
            atomic_table(pd.DataFrame([dict(figure=p.stem,png=p.name,workbook=p.stem+".out.xlsx") for p in files if p.suffix==".png"]),manifest)


def check_exports(base, cfg, traits):
    """Check frozen PRSformer files, optionally against an existing BRICS cohort."""
    base=Path(base).expanduser().resolve()
    root=base/"main"
    print(f"[PRSformer] analysis_root={base}",flush=True)
    if not base.is_dir() or not (base/"4.prsformer").is_dir():
        print(f"[PRSformer] missing_root | Cannot find {base/'4.prsformer'}. Check --analysis-root.",flush=True)
        return 1
    failed=False
    for trait in traits:
        try:
            c=root/trait/"cohort"
            participants=c/"participants.tsv.gz"
            labels=c/f"{trait}.development.tsv.gz"
            d=dev=None
            missing=[]
            if participants.is_file():
                d=read_table(participants)
                if labels.is_file():
                    dev=aligned(read_table(labels),d.id,allow_missing=True).y.to_numpy(float)
                    if np.isfinite(dev[d.role.eq("test")]).any() or np.isinf(dev).any():
                        raise ValueError("Invalid development labels")
                else:
                    missing.append(str(labels))
            else:
                missing.append(str(participants))
            state=prsformer_report(cfg,root,trait,d,dev,None,{},check_only=True)["prsformer_status"].iloc[0]
            context=(" | Missing BRICS input: "+", ".join(missing)) if missing else ""
            print(f"[PRSformer] {trait} | {state.status} | {state.detail}{context}", flush=True)
            failed |= state.status not in ("ready","export_ok")
        except (OSError,EOFError,KeyError,ValueError,TypeError,AttributeError) as exc:
            print(f"[PRSformer] {trait} | check_failed | {exc}", flush=True)
            failed=True
    return int(failed)


if __name__=="__main__":
    import argparse
    from core2 import load_config
    from trait_context import valid_trait
    cli=argparse.ArgumentParser(description="Read-only PRSformer export check, with optional comparison to the current BRICS cohort.")
    cli.add_argument("action",choices=["check-prsformer"])
    cli.add_argument("--analysis-root",type=Path)
    cli.add_argument("--config",type=Path,default=Path(__file__).resolve().parents[1]/"config/brics.yml")
    cli.add_argument("--traits")
    args=cli.parse_args()
    cfg=load_config(args.config)
    traits=args.traits.split(",") if args.traits else cfg["traits"]
    if not traits or not all(valid_trait(t) for t in traits):cli.error("Invalid trait list")
    raise SystemExit(check_exports(args.analysis_root or cfg["analysis_root"],cfg,traits))
