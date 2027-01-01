"""One unrelated-family split per endpoint. Shared immutable shortlist."""

from pathlib import Path
import json, os, subprocess, traceback, datetime
import sys as _runner_sys
_runner_sys.path.append(str(Path(__file__).resolve().parents[2] / "0f"))
from trait_runner import WORK, DATA, csv, parser, publish, setup
from score_paths import gwas_root, score_file


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_TRAITS = csv("ad,asthma,bip,ca_breast,ca_prostate,cd,cvd_afib,cvd_cad,dementia,edu,gout,height,mdd,poag,ra,stroke_i,t2dm,uc")


def options():
    p = parser("le8", "Distal incident risk, interactions and group-level molecular explanation")
    p.add_argument("--traits",dest="Y",type=csv)
    p.set_defaults(Y=DEFAULT_TRAITS,cores=24,queue="38")
    p.add_argument("--tables-only",action="store_true",help="Only pool CSV results")
    p.add_argument("--history",choices=["linked","icd"],default="linked")
    p.add_argument("--death",choices=["competing","censor"],default="competing")
    p.add_argument("--lag",type=float,default=0.)
    p.add_argument("--check-only",action="store_true")
    p.add_argument("--cojo-root",type=Path,default=gwas_root(DATA)/"prot/common")
    p.add_argument("--protein-scores",type=Path,help="Alternative external wide pPGS TSV[.gz], eid and one column per protein")
    p.add_argument("--protein-source",choices=("cojo","OmicsPred","OOF","FinnGen","off"),default="cojo")
    p.add_argument("--pathways",type=Path,default=ROOT/"ref/ReactomePathways.gmt.gz")
    p.add_argument(
        "--data",
        type=Path,
        default=Path(os.getenv("DIR_YGB", WORK / "phe/ygb")),
        help="phenotype root containing Rdata/",
    )
    p.add_argument("--component-pgs",type=Path,help="Optional M4 TSV with component and trait or path")
    p.add_argument("--groups", type=Path, help="KING component TSV with eid and group")
    p.add_argument(
        "--pgs", dest="genes", type=csv, help="traits without .pgs, defaults to all traits in --Y"
    )
    p.add_argument(
        "--pgs-format", choices=["csx", "cojo", "top"], default="csx",
        help="method used for all requested traits",
    )
    p.add_argument("--dir-pgs", "--pgs-dir", dest="pgs_dir", type=Path,
                   help="GWAS common root holding Y/pgs/METHOD/Y.METHOD.pgs[.gz]")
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
        default="always",
        help="run all requested assay layers for every disease (auto is an alias for always)",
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
    p.add_argument("--pgs-panel",choices=["auto","compact","all"],default="auto")
    p.add_argument("--flux",choices=["auto","off","required"],default="auto")
    p.add_argument("--flux-root",type=Path)
    o = p.parse_args()
    o.flux_root=(o.flux_root or o.analysis_root.parent/"flux").resolve()
    o.flux_inputs={}
    if o.flux!="off":
        for subdir in ("main/data",""):
            root=o.flux_root/subdir
            if (root/"cohort.sqlite").is_file():
                o.flux_root=root
                for name in ("cohort.sqlite","meta.json"):
                    f=root/name
                    if f.is_file():o.flux_inputs[name]=[f.stat().st_size,f.stat().st_mtime_ns]
                break
    o.cojo_root=o.cojo_root.resolve()
    o.pathways=o.pathways.resolve()
    if o.protein_scores:o.protein_scores=o.protein_scores.resolve()
    if o.command=='run' and not o.plan_only and not o.check_only and o.explain!="off" and 'prot' in o.biom:
        if o.protein_source in ("OmicsPred","OOF","FinnGen"):
            if not o.protein_scores or not o.protein_scores.is_file():p.error("External source requires --protein-scores FILE")
        elif o.protein_scores:p.error("Specify --protein-source OmicsPred|OOF|FinnGen with a wide file")
        if not o.pathways.is_file():p.error("Missing pathway GMT")
    # Old CLI invocations should receive the same unconditional behavior.
    if o.explain == "auto":
        o.explain = "always"
    o.assay_policy = "paired_plasma_flux_v3"
    o.genes = o.genes or o.Y
    if set(o.genes)!=set(o.Y):
        p.error("--pgs, if supplied, must name exactly the selected outcomes. Each analysis uses only its own score.")
    if not 0<=o.lag<o.horizon: p.error("Require 0 <= lag < horizon")
    if o.command!="paper" and o.tables_only:p.error("--tables-only belongs to le8.paper.sh")
    if o.cutoff: datetime.date.fromisoformat(o.cutoff)
    if o.command=="paper" and o.check_only: p.error("--check-only belongs to run")
    o.trait_spec="inferred-v1"
    o.pgs_dir = (o.pgs_dir or gwas_root(DATA) / "main/common").expanduser().resolve()
    if o.command == "run" and not o.plan_only:
        files = [score_file(o.pgs_dir, y, o.pgs_format) for y in (o.genes if not o._worker else [o._worker])]
        missing = [str(f) for f in files if not f.is_file() or f.stat().st_size == 0]
        if missing:
            p.error("Missing or empty PGS files:\n" + "\n".join(missing))
        o.pgs_files = {f.name: [f.stat().st_size, f.stat().st_mtime_ns] for f in files}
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
    from c4_connect import explain,cross_platform

    d, basic, scores, pgs = prepare(o, y, out, tmp)
    spec=o.endpoint
    continuous=spec["type"]=="continuous"
    info=dict(Y=y,kind=spec["type"],role=spec["role"],n=len(d),horizon=None if continuous else o.horizon,
              pgs_format=o.pgs_format,provenance=o.pgs_provenance,
              pgs_overlap_unresolved=o.pgs_provenance not in ("external","out_of_fold"))
    counts=d.groupby("role").size() if continuous else d.groupby("role")[["case","control"]].sum().min(axis=1)
    sparse=any(k not in counts or counts[k]<n for k,n in [("fit",40),("calibrate",10),("tune",10),("test",10)])
    expected = None
    if o.check_only or (continuous and sparse):
        info["status"]="skipped_sparse_endpoint" if sparse else "inputs_ok"
    elif continuous:
        u=derive(d,basic,scores,pgs,y)
        winner,_,_=locked(d,u,pgs,o,out,continuous=True)
        info.update(status="continuous_complete",winner=winner,interaction_tests="not_incident")
    elif sparse:
        # Omics discovery and held-out recovery need no fitted risk model.
        # Never manufacture an outcome residual when risk cannot be estimated.
        info.update(status="risk_not_estimable_sparse_endpoint", interaction_tests="sparse")
    else:
        d["w"]=censoring(d,o.horizon)
        pd.DataFrame([dict(role=r,mean_weight=t.w.mean(),max_weight=t.w.max(),
                    effective_n=t.w.sum()**2/(t.w*t.w).sum()) for r,t in d.groupby("role")]).to_csv(
                    out/"ipcw.csv",index=False)
        u=derive(d,basic,scores,pgs,y)
        winner,pred,adj=locked(d,u,pgs,o,out)
        expected=pred[adj]
        info.update(status="risk_complete",winner=winner)
        import tails
        import masked
        masked.analyze(d,u,pred,adj,out,o.seed,o.horizon)
        tails.clinical(d,u,pred,adj,out,o.seed)
        same_score(d,u,pred,winner,out)
        health_genetics_grid(d,u,pred,winner,out)
        restricted_auc(d,u,pred,winner,out,o.bootstrap,o.seed)
        additive(d,u,out)
        import interaction
        interaction.run(d,u,out)
        interaction.risk_check(d,u,pred["adj_additive"],out)
        counts=d.groupby("role")[["case","control"]].sum()
        if (
            counts.loc["test", "case"] >= max(60, u["principal"].shape[1])
            and counts.loc["fit", "case"] >= 100
        ):
            try:
                score_scan(d, u, out)
                info["interaction_tests"] = "ok"
            except ValueError as exc:
                if "did not converge" not in str(exc): raise
                info["interaction_tests"]="nonconvergence"
                traceback.print_exc()
        else:
            info["interaction_tests"] = "sparse"
    if not continuous and not o.check_only:
        bridge={}
        assays={}
        store={}
        if sparse and o.explain != "off" and d.role.eq("fit").sum() >= 200:
            u=derive(d,basic,scores,pgs,y)
        for layer in o.biom:
            if o.explain == "off":
                info[layer] = "disabled"
            elif sparse and d.role.eq("fit").sum() < 200:
                # Each of the two screening halves needs at least 100 people.
                info[layer] = "insufficient_platform_participants"
            elif not (find_file(o.data, layer + ".raw") or find_file(o.data, layer)):
                info[layer] = "missing_assay"
            else:
                temp = tmp / layer
                temp.mkdir()
                # Never publish partial molecular panels or discard a finished risk evaluation
                # because a platform's optional input export failed.
                panel = temp / "results"
                try:
                    info[layer] = explain(layer, d, u, expected, o, panel, temp, bridge, assays, store)
                    panel.rename(out / layer)
                except (OSError, ValueError, subprocess.CalledProcessError) as exc:
                    info[layer] = "failed_" + type(exc).__name__
                    info["status"] = "sparse_endpoint_platform_error" if sparse else "risk_complete_platform_error"
                    bridge.pop(layer,None)
                    assays.pop(layer,None)
                    store.pop(layer,None)
                    traceback.print_exc()
        import identity, dynamics
        covered=store.pop("_covered",None)
        innovations=identity.finish(d,u,store,out,o.seed)
        if not sparse:
            import transfer
            transfer.run(d,u,store,out,o.seed,covered)
        store.clear()
        if not sparse:
            info['flux_status']=dynamics.run(o,y,d,u,innovations,out)
            tails.incremental(d,u,out,assays)
        if len(o.biom)==2:
            info["cross_platform"]=cross_platform(bridge,d,out)
        rows=[]
        for layer in ("prot","met"):
            folder=out/layer
            rows.append(dict(platform=layer, status=info.get(layer,"not_requested"),
                             module_recovery=(folder/"proxy_fidelity.csv").is_file(),
                             outcome_paths=(folder/"group_paths.csv").is_file()))
        pd.DataFrame(rows).to_csv(out/"omics_status.csv",index=False)
    if not continuous and not o.check_only and o.explain!="off":
        for name in o.biom:
            failure=str(info.get(name,""))
            if failure.startswith(("failed_","missing_","insufficient_","degenerate_","recovery_only")):
                print(f"{y} {name}: {failure}. Retaining all estimable results.",flush=True)
    if not o.component_pgs:
        info["M4_status"]="not_requested"
    elif o.check_only and not sparse:
        import six
        result=six.project(d,d.role.eq("fit").to_numpy(),out,o)
        info["M4_status"]="inputs_ok" if result is not None else "unavailable_component_pgs"
    elif (out/"six_models.csv").is_file():
        info["M4_status"]=pd.read_csv(out/"six_models.csv").set_index("id").loc["M4","model_status"]
    else:
        info["M4_status"]="not_fitted"
    info.setdefault("winner","")
    pd.DataFrame([info]).to_csv(out / "status.csv", index=False)
    print(info, flush=True)


def aggregate(o, out):
    import pandas as pd

    codes = {}
    sources = {}
    previous = None
    files = {}
    for y in o.Y:
        src = o.analysis_root / "main" / y
        if not (src / "run.json").is_file():
            raise FileNotFoundError(f"Missing completed task for {y}. Check job logs or select --Y")
        r = json.loads((src / "run.json").read_text())
        if "endpoint" in r["options"]:
            codes[y] = r["options"]["endpoint"]["icd10"]
        else:
            codes[y] = pd.read_csv(src/"endpoint_source.csv").iloc[0]["pattern"]
        keys = [
            "data",
            "groups",
            "trait_spec",
            "history","death","lag","shared_inputs","baseline_env",
            "pgs_format",
            "pgs_dir",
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
            "assay_policy","pgs_panel","flux","flux_root","flux_inputs",
            "explain",
            "biom",
        ]
        if r.get("unit")!=y or r.get("options",{}).get("trait_spec") not in (o.trait_spec, "6b54f98c1ba97044de3fabcb9f2b49c9e0e0949fe7382373137377936647ee1c") or "pgs_files" not in r["options"]:
            raise ValueError(f"Re-run {y} with explicit per-trait PGS files before aggregation")
        if r["options"].get("assay_policy") != o.assay_policy:
            raise ValueError(f"{y} uses an earlier analysis policy. Re-run selected traits with this version.")
        import six
        legacy_m4=(src/"six_models.csv").is_file() and r["options"].get("m4_definition")!=six.DEFINITION
        if legacy_m4:
            print(f"{y} | Suppressing the old M4 until refit with component PGSs.",flush=True)
        keys += [k for k in ("pathways","cojo_root","protein_scores","protein_source","m4_definition","m4_inputs") if k in r["options"]]
        signature = [r["code_sha256"],r["packages"]] + [r["options"][k] for k in keys]
        if sources and signature != previous:
            raise ValueError("Heterogeneous runs. Aggregate compatible traits separately")
        previous = signature
        sources[y] = dict(completed=r["completed_utc"], pgs=r["options"]["pgs_files"],
                         version=r["code_sha256"],options={k:r["options"][k] for k in keys})
        for platform in ("prot","met"):
            design=src/platform/"design.json"
            if design.is_file():
                choices=json.loads(design.read_text())
                flat={k:v for k,v in choices.items() if not isinstance(v,(list,dict))}
                files.setdefault("design.csv",[]).append(pd.DataFrame([dict(Y=y,platform=platform,**flat)]))
        for f in sorted(src.rglob("*.csv")):
            if f.name in ["assay_processing.csv","marker_pool.csv","design.csv"]:
                continue
            try:
                df = pd.read_csv(f, dtype=str, keep_default_na=False)
            except pd.errors.EmptyDataError:
                continue
            if legacy_m4 and f.parent == src:
                df=six.without_old_m4(f.name, df)
            df["Y"] = y
            if f.parent != src:
                df["platform"] = f.parent.name
            files.setdefault(f.name, []).append(df)
    for f, a in files.items():
        b = pd.concat(a, ignore_index=True)
        if f.startswith(("proxy_","flux_")) and "p" in b:
            from metrics import bh
            b["q_across_requested"]=bh(pd.to_numeric(b.p,errors="coerce").fillna(1))
        if f.startswith("tail_") and "p" in b:
            from metrics import bh
            use=b.scope.eq("test") if "scope" in b else pd.Series(True,index=b.index)
            if "mean_source" in b:use &= b.mean_source.eq("fit")
            b["q_across_requested"]=float("nan")
            b.loc[use,"q_across_requested"]=bh(pd.to_numeric(b.loc[use,"p"],errors="coerce"))
            if "exact_p" in b:
                b["exact_q"]=bh(pd.to_numeric(b.exact_p,errors="coerce"))
        if f=="pillar_pathways.csv":
            from pathway import padded
            n=int(pd.concat(files["pillar_tests.csv"]).total.astype(int).sum())
            b["global_q"]=padded(b.p,n)
        if f=="interaction_screen.csv":
            from interaction import combine
            b=combine(b)
        if f=="interaction_joint.csv":
            # Prespecified block across three CVD endpoints. Missing tests count as p=1.
            import numpy as np
            mask=b.block.eq("LE8_by_PGS")&b.partition.eq("validation")&b.Y.isin(["cvd_cad","cvd_afib","stroke_i"])
            pv=pd.to_numeric(b.loc[mask,"p"],errors="coerce").fillna(1).sort_values()
            b["holm_three_cvd"]=np.nan
            if len(pv):
                b.loc[pv.index,"holm_three_cvd"]=np.minimum(1,np.maximum.accumulate(pv.to_numpy()*(3-np.arange(len(pv)))))
        if f == "matched_profiles.csv" and "p" in b:
            # The original matching estimator included strata with a singleton arm.
            # Keep its descriptive estimates but suppress their precision in the new report.
            if "supported_strata" not in b:
                for col in ["lower","upper","p","q"]:
                    if col in b:b[col]=""
                b["precision"]="legacy_descriptive_only"
        if f == "interaction_tests.csv":
            from metrics import bh

            b["q_all_outcomes_test"] = bh(pd.to_numeric(b.p_test, errors="coerce"))
            b["replicated_global"]=(b.q_all_outcomes_test<.05)&(pd.to_numeric(b.q_fit,errors="coerce")<.05)&b.same_direction.eq("True")
        if f in ("protein_alignment.csv","pathway_validation.csv","interaction_excess.csv","YS_pathway.csv","module_ablations.csv","marker_residual.csv","protein_adjustment.csv","interaction_absolute.csv","interaction_joint.csv","interaction_adjusted.csv",
                 "module_risk_residual.csv","group_paths.csv","paired_recovery.csv","matched_profiles.csv",
                 "profile_modules.csv","within_score_composition.csv","cross_platform.csv") and "p" in b:
            from metrics import bh
            b["q_across_requested"]=float("nan")
            ix=b.partition.eq("validation") if "partition" in b else b.index==b.index
            b.loc[ix,"q_across_requested"]=bh(pd.to_numeric(b.loc[ix,"p"],errors="coerce"))
        b[["Y"] + [k for k in b if k != "Y"]].to_csv(out / f, index=False)
    if (out/"pillar_edges.csv").exists() and (out/"module_members.csv").exists():
        import linkage
        qdir=o.analysis_root/'1.pQTL'
        target=linkage.crosswalk(pd.read_csv(out/'pillar_edges.csv'),pd.read_csv(out/'module_members.csv'),qdir)
        if len(target):
            target.to_csv(out/'protein_crosswalk.csv.gz',index=False)
            aux=[qdir/k for k in ('R2.tsv.gz','PGS_protein.tsv.gz','R2.json','run.json')]
            (out/'crosswalk_inputs.json').write_text(json.dumps({str(k):[k.stat().st_size,k.stat().st_mtime_ns] for k in aux if k.is_file()},indent=2))
    if (out/"YS_pathway.csv").exists():
        from pathway import concordance
        concordance(pd.read_csv(out/"YS_pathway.csv")).to_csv(out/"pathway_agreement.csv",index=False)
    overview = pd.concat(files["status.csv"], ignore_index=True)
    if "primary.csv" in files:
        overview = overview.merge(
            pd.concat(files["primary.csv"], ignore_index=True),
            on=["Y", "winner"],
            how="left",
            validate="1:1",
        )
    if "risk_contrasts.csv" in files:
        ref=pd.concat(files["risk_contrasts.csv"],ignore_index=True)
        ref=ref[ref.reference.eq("equal_pgs")][["Y","model","lower","upper"]].rename(
            columns={"model":"winner","lower":"delta_AUC_low","upper":"delta_AUC_high"})
        overview=overview.merge(ref,on=["Y","winner"],how="left",validate="1:1")
    overview.to_csv(out / "overview.csv", index=False)
    (out / "sources.json").write_text(json.dumps(sources, indent=2))
    from tail_report import export
    export(out,o.tables_only)
    if not o.tables_only:
        from submission import create
        create(out,out)
        from tail_report import index
        index(out)
    import proxy_report
    proxy_report.export(out,o.tables_only)
    from cohort import write_traits
    write_traits(o.analysis_root, codes)
    o.trait_spec = r["options"]["trait_spec"]


if __name__ == "__main__":
    o = options()
    units=setup(o,"le8",o.Y)
    if o.plan_only: raise SystemExit(0)
    if o.command=="run":
        from cohort import find_file
        import six
        o.m4_definition=six.DEFINITION
        o.m4_inputs=six.inputs(o,set(DEFAULT_TRAITS)|set(o.Y)) if o.component_pgs else {}
        inp=find_file(o.data,"all")
        if not inp: raise FileNotFoundError(str(o.data/"Rdata/all.rds"))
        o.baseline_env={k:os.environ.get(k,"") for k in ("LE8_BASELINE_MED_COLUMNS","LE8_BASELINE_MAP","LE8_BASELINE_MED_FILE")}
        paths=[inp,o.groups or o.data/"rap/raw/ygb_kinship_groups.tsv",o.data/"rap/raw/ygb_rel.dat",
               o.data/"common/icd10.lst",o.data/"common/fod.lst",ROOT.parent/"0f/pheno.R",
               Path(os.environ.get("LE8_BASELINE_MED_FILE",o.data/"rap/vip.tab.gz"))]
        if o.baseline_env["LE8_BASELINE_MAP"]: paths.append(Path(o.baseline_env["LE8_BASELINE_MAP"]))
        paths += [o.data/"Rdata"/v for v in ("icd10.code0.rds","icd10.date0.rds","fod.date0.rds")]
        for layer in o.biom:
            f=find_file(o.data,layer+".raw") or find_file(o.data,layer)
            if f: paths.append(f)
        if o.flux!='off':paths += [o.flux_root/k for k in o.flux_inputs]
        paths += [o.pathways]+([o.protein_scores] if o.protein_scores else [])
        o.shared_inputs={str(p):[p.stat().st_size,p.stat().st_mtime_ns] for p in paths if p.is_file()}
    for unit in units:
        if o.command == "paper":
            from paper_output import release
            with release(o) as out:
                aggregate(o,out)
        else:
            import copy
            job=copy.copy(o)
            filename=score_file(o.pgs_dir,unit,o.pgs_format).name
            job.pgs_files={filename:o.pgs_files[filename]}
            with publish(job,"le8",("checks/" if o.check_only else "main/")+unit,unit) as (out,tmp):
                analyze(job,unit,out,tmp)
                for f,stamp in o.shared_inputs.items():
                    st=Path(f).stat()
                    if [st.st_size,st.st_mtime_ns]!=stamp:
                        raise RuntimeError("Input changed while running: "+f)

