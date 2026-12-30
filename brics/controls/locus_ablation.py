"""Refit matched global and regional single-GWAS or PRS-CSx META models after removing prespecified blocks."""
import argparse
from contextlib import ExitStack
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import sys
from tempfile import TemporaryDirectory

PROJECT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(PROJECT / "f"), str(PROJECT.parent / "0f")]
import joblib
import numpy as np
import pandas as pd

from benchmark2 import CalibratedModel
from core2 import aligned, atomic_json, atomic_table, load_config, read_table, stamp
from evaluate2 import interval, metrics, paired_cluster_contrasts
from file_lock import file_lock
from core2 import is_binary, set_outcome, valid_trait
from twin_support import fit_arm
from twin_support import load_inputs
from core2 import identified,check_roles
from universal_blocks import BASE_COLS, global_design


class BlockSubset:
    """Expose only selected columns of an existing matrix as batch-sized row slices."""

    def __init__(self, matrix, columns):
        self.matrix = matrix
        self.columns = np.flatnonzero(columns)
        self.shape = (len(matrix), len(self.columns))

    def __len__(self):
        return self.shape[0]

    def __getitem__(self, rows):
        return self.matrix[rows][:, self.columns]


def block_masks(atlas, region=None):
    share = atlas.variance_share.to_numpy(float)
    if not np.isfinite(share).all() or (share < 0).any() or (share > 0).sum() <= 11:
        raise ValueError("Expected at least twelve variable TRAIN blocks and finite variance shares")
    # Preserve the published ordering for exact ties by using the BED order.
    order = np.argsort(-share, kind="stable")
    rank = np.empty(len(order), dtype=int)
    rank[order] = np.arange(1, len(order) + 1)
    masks = {"drop_top1": rank > 1, "drop_top10": rank > 10,
             "only_top1": rank == 1, "only_top10": rank <= 10}
    masks.update(drop_top4=rank>4,only_top4=rank<=4)
    if region:
        match = re.fullmatch(r"(?:chr)?([1-9]|1[0-9]|2[0-2]):(\d+)-(\d+)", region)
        if not match:
            raise ValueError("Expected an autosomal GRCh38 BED interval such as chr19:44000000-46000000")
        chrom, start, end = map(int, match.groups())
        if not 0 <= start < end:
            raise ValueError("Expected a zero-based half-open interval with start < end")
        overlap = ((atlas.chrom38.to_numpy(int) == chrom) & (atlas.end38.to_numpy(int) > start)
                   & (atlas.start38.to_numpy(int) < end))
        if not overlap.any() or not share[overlap].sum() or not share[~overlap].sum():
            raise ValueError("Both the specified interval and its complement need variable blocks")
        masks.update(drop_interval=~overlap, only_interval=overlap)
    return rank, masks


def ldl_region_masks(atlas):
    """Resolve the three observed GRCh38 intervals by their full BED coordinates."""
    chrom=atlas.chrom38.to_numpy(int)==19
    start=atlas.start38.to_numpy(int)
    end=atlas.end38.to_numpy(int)
    edges=[(43452809,44538508),(44538777,44935569),(44935569,46005096)]
    a,b,c=[chrom & (start==lo) & (end==hi) for lo,hi in edges]
    if any(m.sum()!=1 for m in (a,b,c)):
        raise ValueError("LDL chr19 blocks changed. Check the GRCh38 consensus map.")
    trio=a|b|c
    flanks=a|c
    if not (atlas.variance_share.to_numpy()[trio]>0).all():
        raise ValueError('Missing score variation in LDL-C focal blocks')
    return dict(drop_chr19_triplet=~trio,correct_chr19_triplet=trio,
                correct_outside_triplet=~trio,drop_chr19_flanks=~flanks,
                correct_chr19_flanks=flanks,correct_outside_flanks=~flanks,
                correct_outside_center=~b)


def fit_subset(cfg, trait, people, y, matrix, catalog, weight_spec, mask, active_count, out, fixed_global=False, pcs=False):
    x = BlockSubset(matrix, mask)
    total = np.empty(len(people), dtype=float)
    for i in range(0, len(total), 512):
        total[i:i+512] = np.sum((matrix if fixed_global else x)[i:i+512], axis=1, dtype=float)
    design = global_design(people, total)
    cols=list(BASE_COLS)
    if pcs:
        pc=[f"PC{i}" for i in range(1,21)]
        design[pc]=people[pc].apply(pd.to_numeric, errors="raise")
        cols.extend(pc)
    if active_count == 1:
        # One block supplies one genetic predictor: report the matched global fit only.
        train = people.role.eq("train") & np.isfinite(y)
        model = CalibratedModel(BASE_COLS, "binary" if is_binary(trait) else "continuous", 1.)
        model.fit(design.loc[train], y[train])
        joblib.dump(model, out / "global.joblib")
        pred = pd.DataFrame({"id": people.id, "global": model.predict(design)})
    else:
        regional, _ = fit_arm(cfg, trait, "regional", people, x, catalog.loc[mask].reset_index(drop=True),
                              weight_spec, design, y, np.ones(len(y), bool), out, base_cols=cols)
        bundle = joblib.load(out / "regional/model.joblib")
        pred = pd.DataFrame({"id": people.id, "global": bundle["global_model"].predict(design),
                             "regional": regional})
    if not np.isfinite(pred.drop(columns="id").to_numpy()).all():
        raise ValueError("Nonfinite frozen prediction")
    atomic_table(pred, out / "predictions.tsv.gz")


def source_stages(home, requested="auto"):
    if requested=="auto":
        source=json.loads((home/"state/cohort.json").read_text())["inputs"]["settings"]["discovery"]
        requested="single" if source.get("single",source.get("kind")=="independent_cs") else "meta"
    return ("single.blocks","single.stack") if requested=="single" else ("universal.prepare.auto","universal.auto")


def meta_inputs(home,trait):
    source=home/"universal.prepare.auto"
    ids=identified(read_table(source/"ids.tsv")).id
    people=aligned(read_table(home/"cohort/participants.tsv.gz"),ids)
    check_roles(people)
    labels=aligned(read_table(home/"cohort"/f"{trait}.development.tsv.gz"),ids,allow_missing=True).y.to_numpy(float)
    if np.isfinite(labels[people.role.eq("test")]).any() or np.isinf(labels).any():
        raise ValueError("TEST outcomes detected in development data")
    x=np.load(source/"scores.npy",mmap_mode="r",allow_pickle=False)
    features=read_table(source/"features.tsv")
    if x.shape!=(len(ids),len(features)) or not features["map"].eq("META").all() or features.block_id.duplicated().any():
        raise ValueError("Expected one META score per block")
    return people,labels,x,source


def checked_states(home, requested="auto"):
    docs = {}
    for stage in ("cohort", *source_stages(home,requested)):
        marker = home / "state" / (stage + ".json")
        doc = json.loads(marker.read_text())
        for item in doc["outputs"] + doc["inputs"].get("parents", []):
            if stamp(item["path"]) != item:
                raise ValueError(f"{stage} contains stale inputs or outputs. Resume brics.sh first.")
        docs[stage] = doc
    return docs


def fit_scenarios(opts, root, trait, runtime):
    home = root / trait
    source=getattr(opts,"source","auto")
    prep,stage=source_stages(home,source)
    meta=stage=="universal.auto"
    docs = checked_states(home,source)
    cfg = docs[stage]["inputs"]["settings"].copy()
    if (meta and not cfg["discovery"].get("multi")) or (not meta and cfg["discovery"]["kind"]!="independent_cs"):
        raise ValueError(f"{trait}: no matching discovery channel for {stage}")
    if any(doc["inputs"]["settings"]["discovery"]!=cfg["discovery"] for doc in docs.values()):
        raise ValueError("Mismatched discovery weights across frozen stages")
    cfg["runtime"] = dict(runtime, threads=opts.cores)
    cfg["runtime"]["rscript"] = opts.rscript or cfg["tools"]["rscript"]
    os.environ["BRICS_ACTIVE_TRAIT"] = trait
    set_outcome(cfg, root, trait)
    people, y, matrix, src = meta_inputs(home,trait) if meta else load_inputs(root, trait)
    catalog = pd.read_csv(src / "features.tsv", sep="\t")
    atlas = pd.read_csv(src / "atlas.tsv", sep="\t")
    if not catalog.block_id.equals(atlas.block_id) or not (atlas.n_train == people.role.eq("train").sum()).all():
        raise ValueError("Atlas order or TRAIN roster differs from frozen block matrix")
    rank, masks = block_masks(atlas, opts.interval)
    if opts.interval is None:
        # Controls that retain every SNP in the global predictor while limiting correction inputs.
        masks["correct_top10"]=rank<=10
        masks["correct_rest"]=rank>10
        if all(f"PC{i}" in people for i in range(1,21)):
            masks["adjust_pc20"]=rank>0
            masks["adjust_pc20_drop_top10"]=rank>10
        if trait=="ldl" and len(rank)==2356:
            masks.update(ldl_region_masks(atlas))
            if not np.array_equal(masks['drop_top1'],masks['correct_outside_center']):
                # If a different block ranks first, evaluate the centre separately as well.
                masks["drop_chr19_center"]=masks['correct_outside_center']
        if trait in {"asthma","ra","cd","uc"} and len(rank)==2356:
            # Match the observed block by coordinates, never by the rank in another trait.
            mhc=atlas.block_id.eq("chr6:21684610-33895225").to_numpy()
            if mhc.sum()!=1: raise ValueError("Check the GRCh38 consensus MHC block")
            masks.update(drop_mhc=~mhc,correct_outside_mhc=~mhc)
    if getattr(opts,"scope","full")=="core" and opts.interval is None:
        keys={"drop_top1","drop_top10","only_top10","correct_top10","correct_rest",
              "adjust_pc20","adjust_pc20_drop_top10","drop_mhc","correct_outside_mhc"}
        masks={k:v for k,v in masks.items() if k in keys or "chr19" in k or "outside_" in k}
    atlas["train_variance_rank"] = rank
    weights = json.loads((src / "weight_spec.json").read_text())
    global_col,region_col=(("universal.global.auto.prediction","universal.auto.prediction") if meta
                           else ("single.global.prediction","single.regional.prediction"))
    baseline=aligned(read_table(home/stage/"predictions.tsv.gz",["id",global_col,region_col]),people.id)
    prediction={"intact.global":baseline[global_col].to_numpy(float),
                "intact.regional":baseline[region_col].to_numpy(float)}
    cfg["_ablation_stage"]=stage
    cfg["_ablation_score"]="csx.auto" if meta else cfg["discovery"]["score_name"]
    provenance = {stage: stamp(home / "state" / (stage + ".json")) for stage in docs}
    model_files = [Path(__file__), *(PROJECT / "f" / name for name in
        ("universal_blocks.py", "benchmark2.py", "block_models.py", "twin_support.py",
         "block_glmnet.R", "core2.py"))]
    provenance["implementation"] = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in model_files}
    provenance["rscript"] = cfg["runtime"]["rscript"]
    for name, mask in masks.items():
        atlas[name] = mask
        signature = hashlib.sha256(json.dumps([provenance, name, catalog.block_id[mask].tolist()],
                                             sort_keys=True).encode()).hexdigest()
        dst = home / "locus_ablation" / ("meta" if meta else "") / name / signature
        dst.parent.mkdir(parents=True, exist_ok=True)
        if not dst.is_dir():
            with TemporaryDirectory(dir=dst.parent) as tmp:
                result = Path(tmp) / "result"
                result.mkdir()
                n_active = int((mask & (atlas.variance_share.to_numpy() > 0)).sum())
                fit_subset(cfg, trait, people, y, matrix, catalog, weights, mask, n_active, result, fixed_global=name.startswith("correct_"), pcs=name.startswith("adjust_pc20"))
                atomic_json(dict(scenario=name, blocks=catalog.block_id[mask].tolist(),
                                 inputs=provenance, test_outcomes_used=False), result / "manifest.json")
                result.rename(dst)
        saved=json.loads((dst/"manifest.json").read_text())
        if saved["inputs"]!=provenance or saved["scenario"]!=name or saved["test_outcomes_used"] is not False:
            raise ValueError(f"Stale ablation cache in {dst}")
        pred = aligned(read_table(dst / "predictions.tsv.gz"), people.id)
        if name.startswith("correct_") and not np.allclose(pred["global"].to_numpy(float),prediction["intact.global"],rtol=1e-6,atol=1e-7):
            raise RuntimeError("Fixed-global contrast changed the underlying prediction")
        for column in pred.columns.difference(["id"]):
            prediction[name + "." + column] = pred[column].to_numpy(float)
    if not np.isfinite(list(prediction.values())).all():
        raise ValueError("Incomplete scenario predictions")
    return people, prediction, atlas, cfg


def evaluate(trait, people, predictions, labels, seed, reps):
    test = people.role.eq("test")
    roster = people.loc[test].reset_index(drop=True)
    y = aligned(labels, roster.id).y.to_numpy(float)
    if np.isinf(y).any() or not np.isfinite(y).any():
        raise ValueError("Invalid or empty TEST outcomes")
    binary = is_binary(trait)
    if binary and not np.isin(y[np.isfinite(y)], [0, 1]).all():
        raise ValueError("Expected observed TEST labels coded 0/1")
    names = list(predictions)
    models = np.asarray([predictions[n][test] for n in names])
    if binary and ((models < 0) | (models > 1)).any():
        raise ValueError("Invalid frozen probabilities")
    scenarios = list(dict.fromkeys(n.split(".")[0] for n in names))
    performance, contrasts = [], []
    for anc in ["ALL", *sorted(roster.ancestry.unique())]:
        ix = np.isfinite(y)
        if anc != "ALL":
            ix &= roster.ancestry.eq(anc).to_numpy()
        if not ix.any():
            continue
        yy, pp, group = y[ix], models[:, ix], roster.group_id.to_numpy()[ix]
        pt, _, draws, nf = paired_cluster_contrasts(yy, pp, [np.ones(len(yy), bool)], group, reps, seed)
        pt, draws = pt[:, 0], draws[:, :, 0]
        baseline = dict(trait=trait, ancestry=anc, n_evaluable=len(yy), families=nf)
        for n, pred in zip(names, pp):
            performance.append(dict(**{**baseline, **metrics(yy, pred, binary)}, model=n))
        for arm in scenarios:
            g = names.index(arm + ".global")
            def add(label, terms):
                idx, weights = zip(*terms)
                point = pt[list(idx)] @ weights
                boot = draws[:, list(idx)] @ weights
                lo, hi, good, status = interval(boot, reps)
                contrasts.append(dict(**baseline, scenario=arm, contrast=label,
                    loss="Brier" if binary else "MSE", difference=point, ci_low=lo, ci_high=hi,
                    valid_draws=good, ci_status=status))
            if arm != "intact":
                add("global_minus_intact_global", [(g, 1), (names.index("intact.global"), -1)])
            if arm + ".regional" in names:
                r = names.index(arm + ".regional")
                add("regional_minus_global", [(r, 1), (g, -1)])
                if arm != "intact":
                    add("regional_minus_intact_regional", [(r, 1), (names.index("intact.regional"), -1)])
                    add("regional_minus_global_change_from_intact",
                        [(r, 1), (g, -1), (names.index("intact.regional"), -1), (names.index("intact.global"), 1)])
    return pd.DataFrame(performance), pd.DataFrame(contrasts)


def paired_prediction(trait,people,predictions,labels):
    """Paired, family-clustered inference for differences in discrimination / R².
    The same influence vectors supply the change in gain after a refit.
    """
    from predictability import auc_influence,cluster_ci
    test=people.role.eq("test")
    roster=people.loc[test].reset_index(drop=True)
    y=aligned(labels,roster.id).y.to_numpy(float)
    models={k:np.asarray(v)[test] for k,v in predictions.items()}
    rows=[]
    bi=is_binary(trait)
    for anc in ["ALL",*sorted(roster.ancestry.unique())]:
        keep=np.isfinite(y)
        if anc!="ALL":keep &= roster.ancestry.eq(anc).to_numpy()
        yy=y[keep];g=roster.group_id.to_numpy()[keep]
        n=len(yy)
        if not n or np.var(yy)<=0: continue
        v=np.var(yy); iv=((yy-yy.mean())**2-v)/n
        stats={}
        for key,p in models.items():
            if bi: stats[key]=auc_influence(yy==1,p[keep])
            else:
                e=(yy-p[keep])**2; mse=e.mean()
                stats[key]=(1-mse/v,-(e-mse)/(n*v)+mse*iv/v**2)
        def diff(arm):
            a,b=stats[arm+".regional"],stats[arm+".global"]
            return a[0]-b[0],a[1]-b[1]
        ref,ir=diff("intact")
        for arm in dict.fromkeys(k.split(".")[0] for k in models):
            if arm+".regional" not in models:continue
            est,inf=diff(arm);lo,hi=cluster_ci(est,inf,g);l,h=cluster_ci(est-ref,inf-ir,g)
            against={'correct_chr19_flanks':'correct_chr19_triplet',
                     'correct_outside_flanks':'correct_outside_center',
                     'drop_chr19_flanks':'drop_chr19_center' if 'drop_chr19_center.regional' in models else 'drop_top1',
                     'adjust_pc20_drop_top10':'adjust_pc20'}.get(arm,'intact')
            r0,if0=diff(against)
            cl,ch=cluster_ci(est-r0,inf-if0,g)
            from scipy.special import ndtr
            sparse=bi and min(yy.sum(),n-yy.sum())<20
            paired_se=(ch-cl)/(2*1.959963984540054)
            pv=np.nan
            if not sparse and arm!=against and np.isfinite(paired_se):
                if paired_se>0:pv=2*ndtr(-abs((est-r0)/paired_se))
                elif abs(est-r0)<1e-14:pv=1.
            rows.append(dict(trait=trait,ancestry=anc,n=n,scenario=arm,
                 n_cases=int(yy.sum()) if bi else np.nan,families=len(np.unique(g)),
                 paired_se=paired_se,paired_p=pv,sparse=sparse,paired_reference=against,paired_change=est-r0,paired_low=cl,paired_high=ch,
                 metric="AUROC" if bi else "predictive_R2",global_value=stats[arm+".global"][0],
                 regional_value=stats[arm+".regional"][0],gain=est,low=lo,high=hi,
                 gain_minus_intact=est-ref,change_low=l,change_high=h))
    return pd.DataFrame(rows)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=["run"])
    cli.add_argument("--config", type=Path, default=PROJECT / "config/brics.yml")
    cli.add_argument("--analysis-root", type=Path, help="BRICS analysis directory containing main/")
    cli.add_argument("--traits", default="height,ldl,t2dm")
    cli.add_argument("--source",choices=["auto","single","meta"],default="auto")
    cli.add_argument("--scope",choices=["core","full"],default="full")
    cli.add_argument("--plan-only",action="store_true")
    cli.add_argument("--interval", help="Single-trait GRCh38 BED interval, e.g. chr19:44000000-46000000")
    cli.add_argument("--cores", type=int, default=int(os.environ.get("LSB_DJOB_NUMPROC", 20)))
    cli.add_argument("--bootstrap", type=int, default=500)
    cli.add_argument("--rscript", help="Override the R executable from the frozen fit")
    cli.add_argument("--submit", choices=["auto", "hpc", "local"], default="auto")
    cli.add_argument("--queue", default=os.environ.get("HPC_CPU_QUEUE", "33"))
    cli.add_argument("--wait", choices=["TRUE", "FALSE"], default="FALSE")
    opts = cli.parse_args()
    cfg = load_config(opts.config)
    root = Path(opts.analysis_root or cfg["analysis_root"]).resolve() / "main"
    traits = opts.traits.split(",")
    if (not all(valid_trait(t) for t in traits) or len(set(traits)) != len(traits)
            or (opts.interval and len(traits) != 1) or opts.cores < 1 or opts.bootstrap < 2):
        cli.error("Choose unique traits, one trait for --interval, positive cores and at least two draws")
    for t in traits:
        stages=source_stages(root/t,opts.source)
        for stage in stages:
            if not (root/t/"state"/(stage+".json")).exists():
                cli.error(f"Missing {t}/{stage}; finish the applicable main fit first")
        print(f"[ablation] {t}: {stages[-1]} ({opts.scope})",flush=True)
    if opts.plan_only:return
    from workflow_mode import resolve_mode
    if opts.submit != "local" and resolve_mode(opts.submit) == "hpc":
        from workflow_layout import new_run_dir
        from cluster import submit, wait_jobs
        batch = new_run_dir(root.parent / "locus_ablation/jobs")
        logs = batch.parent.parent / "logs" / batch.name
        logs.mkdir(parents=True, exist_ok=True)
        jobs = {}
        for t in traits:
            stage = root / t / "state" / (source_stages(root/t,opts.source)[1]+".json")
            if not stage.is_file():
                cli.error(f"Missing {stage}")
            name = "brics.ablation." + t
            cmd = [sys.executable, str(Path(__file__).resolve()), "run", "--traits", t, "--config", str(opts.config.resolve()),
                   "--analysis-root", str(root.parent), "--submit", "local", "--cores", str(opts.cores),
                   "--bootstrap", str(opts.bootstrap),"--source",opts.source,"--scope",opts.scope]
            if opts.interval:
                cmd += ["--interval", opts.interval]
            if opts.rscript:
                cmd += ["--rscript", opts.rscript]
            job = batch / (name + ".sh")
            job.write_text("#!/usr/bin/env bash\nset -euo pipefail\numask 077\n"
                           "export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1\nexec " + shlex.join(cmd) + "\n")
            job.chmod(0o700)
            jobs[name] = submit(job, name, opts.cores, opts.queue, False, logs,
                                state_dir=batch.parent / "active", signature={"command": cmd, "input": stamp(stage),
                                "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()})
        if opts.wait == "TRUE":
            wait_jobs(jobs)
        return
    for t in traits:
        home = root / t
        with ExitStack() as locks:
            locks.enter_context(file_lock(home / "locus_ablation/run.lock"))
            for stage in (*reversed(source_stages(home,opts.source)), "cohort"):
                locks.enter_context(file_lock(home / "state" / (stage + ".lock"), exclusive=False))
            people, predictions, atlas, frozen = fit_scenarios(opts, root, t, cfg["runtime"])
            # The protected TEST file is first opened after every scenario for this trait has been frozen.
            labels = read_table(home / "cohort/_private" / (t + ".test.tsv.gz"))
            perf, contrasts = evaluate(t, people, predictions, labels, frozen["cohort"]["seed"], opts.bootstrap)
            effect = paired_prediction(t,people,predictions,labels)
            stage=frozen["_ablation_stage"]
            prefix="meta_auto" if stage=="universal.auto" else "train_ranked"
            sub=(("meta_" if prefix=="meta_auto" else "")+opts.interval.replace(":","_")) if opts.interval else prefix
            if opts.scope=="core" and not opts.interval:sub+="_core"
            out = root.parent/"locus_ablation"/t/sub
            (out/"index.json").unlink(missing_ok=True)
            atomic_table(effect,out/"prediction_contrasts.tsv")
            atomic_table(atlas, out / "blocks.tsv")
            atomic_table(perf, out / "performance.tsv")
            atomic_table(contrasts, out / "paired_contrasts.tsv")
            atomic_json(dict(trait=t, discovery=frozen["_ablation_score"],stage=stage,scope=opts.scope, interval=opts.interval,
                            bootstrap=opts.bootstrap, validation=frozen["cohort"]["validation_status"],
                            training="TRAIN", penalty_selection="TUNE", selection="TRAIN score variance or a priori interval",
                            coverage="BED-covered sums in both arms", results=["blocks.tsv","performance.tsv","paired_contrasts.tsv","prediction_contrasts.tsv"],
                            stack_state=stamp(home/"state"/(stage+".json")),
                            fixed_global=[a for a in effect.scenario.unique() if a.startswith("correct_")]),
                        out / "index.json")
            print(f"[{t}] {out}", flush=True)


if __name__ == "__main__":
    main()
