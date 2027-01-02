"""One unrelated-family split per endpoint. Shared immutable shortlist."""

from pathlib import Path
import json, os, subprocess, traceback, datetime, shlex, shutil
import sys
sys.path.append(str(Path(__file__).resolve().parents[2] / "0f"))
from trait_runner import WORK, DATA, csv, parser, publish, receipt
from score_paths import gwas_root, score_file
from accelerator import CVD as CVD_TRAITS


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_TRAITS = csv("ad,asthma,bip,ca_breast,ca_prostate,cd,cvd_afib,cvd_cad,dementia,edu,gout,height,mdd,poag,ra,stroke_i,t2dm,uc")


def check_flux(flux):
    import csv, sqlite3
    from contextlib import closing
    data=flux if (flux/'cohort.sqlite').is_file() else flux/'main/data'
    base=data.parents[1] if data.parts[-2:]==('main','data') else flux
    path=data/'cohort.sqlite'
    print('[Flux] checking',path,flush=True)
    for f in [path,data/'meta.json']:
        if not f.is_file() or not f.stat().st_size:
            sys.exit('Missing or empty: '+str(f))
    mode=json.loads((data/'meta.json').read_text()).get('event_source_mode')
    if mode not in ('hospital_episode_records','dated_long_events'):
        sys.exit('Event history unavailable. event_source_mode='+str(mode))
    with closing(sqlite3.connect(path.resolve().as_uri()+'?mode=ro',uri=True)) as db:
        db.execute('PRAGMA query_only=ON')
        if db.execute('SELECT eid,day,code FROM events WHERE day IS NOT NULL LIMIT 1').fetchone() is None:
            sys.exit('Missing dated events')
        q="""SELECT o.values_json FROM observations o JOIN participants p ON p.eid=o.eid
         WHERE o.modality='img' AND o.day>p.baseline_day AND o.day<p.exit_day
         AND (p.death_day IS NULL OR o.day<p.death_day) LIMIT 32"""
        sample=db.execute(q).fetchall()
        if not sample or not any(json.loads(s[0]) for s in sample):
            sys.exit('No post-baseline imaging detected in the scan check. Inspect dates and image import.')
    print('[OK] Dated events and post-baseline imaging found. Source:',mode)
    print('     This does not establish IDP eligibility, participant alignment or follow-up.')
    for rel,keys in [('main/flux.metrics.tsv',{'endpoint','horizon_years','recorded_auroc','ipcw_auroc'}),
                     ('paper/main/ablations.tsv',{'variant','mean_delta','lower','upper','endpoints'})]:
        f=base/rel
        ok=False
        if f.is_file():
            with f.open() as h:
                rows=csv.reader(h,delimiter='\t')
                ok=keys.issubset(next(rows,[])) and bool(next(rows,[]))
        print('[OK]' if ok else '[WARN] optional benchmark missing or incompatible:',rel)


def options():
    p = parser("le8", "Four LE8 models, matched tails and cross-fitted blood proxies")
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
    p.add_argument("--outer-folds",type=int,default=10)
    p.add_argument("--cv-folds",type=int,choices=(0,10),default=10,help="rotating CVD outcome folds, 0 disables")
    p.add_argument("--stack-folds",type=int,default=3,help="cross-fitting inside outcome training families")
    p.add_argument("--inner-folds",type=int,default=3)
    p.add_argument("--screen",type=int,default=120)
    p.add_argument("--max-markers",type=int,default=20)
    p.add_argument("--seek",choices=("on","off","required"),default="on")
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
    p.add_argument("--biom", type=csv, default="met", help="met by default, optional prot,met")
    for key, n, desc in [
        ("seed", 2026, "prespecified random seed"),
        ("bootstrap", 500, "paired family draws"),
        ("iterations", 150, "legacy compatibility, no effect on the four models"),
        ("trees", 80, "proxy regressor trees"),
        ("budget", 50, "marker cap per panel"),
        ("modules", 6, "modules per panel"),
    ]:
        p.add_argument("--" + key, type=int, default=n, help=desc)
    p.add_argument("--pgs-panel",choices=["auto","compact","all"],default="auto")
    p.add_argument("--flux",choices=["auto","off","required"],default="auto")
    p.add_argument("--flux-root",type=Path)
    p.add_argument('--depth',choices=['standard','extended'],default='extended')
    p.add_argument('--null-draws',type=int,help='Random group refits per null type, CAD 100 and others 20')
    p.add_argument('--pair-repeats',type=int,default=25)
    p.add_argument('--former',choices=['all','off','clinical','objective'],default='all')
    p.add_argument('--epochs',type=int,default=12)
    p.add_argument('--patience',type=int,default=3)
    p.add_argument('--former-batch',type=int,default=1024)
    p.add_argument('--gpu-queue',default=os.getenv('LE8_TRAIN_QUEUE','8v100-32-sc'))
    p.add_argument('--gpu-cores',type=int,default=8)
    p.add_argument('--model-root',type=Path,default=os.getenv('LE8_MODEL_ROOT'))
    p.add_argument('--fold-jobs',type=int,choices=range(1,11),metavar='1..10')
    p.add_argument('--check-flux',action='store_true',help='read-only Flux migration check')
    p.add_argument('--image-years',type=float,default=5.)
    p.add_argument('--imaging',choices=['auto','required','off'],default='auto')
    p.add_argument('--idp-map',type=Path)
    selection=sys.argv[1]
    steps=['fit_risk_models','prepare_cv_folds','train_transformer','evaluate_predictions']
    stages={'run':steps,'paper':['evaluate_predictions']}.get(selection,selection.split(','))
    if stages!=[v for v in steps if v in stages]:p.error('Use a nonempty, ordered subset of fit_risk_models,prepare_cv_folds,train_transformer,evaluate_predictions')
    o=p.parse_args(['run' if set(stages)&{'fit_risk_models','prepare_cv_folds'} else 'paper',*sys.argv[2:]])
    o.hpc=(os.getenv('submit')=='hpc') if o.submit=='auto' else o.submit=='hpc'
    if not o.model_root:
        o.model_root=(DATA if o.hpc else Path(os.getenv('DIR_BIG','/mnt/f'))/'data')/'AI_model/trained/le8'
    for k,v in vars(o).items():
        if isinstance(v,Path):setattr(o,k,v.expanduser().resolve())
    if o.check_only:
        if 'fit_risk_models' not in stages:p.error('Use --check-only with fit_risk_models or run')
        stages=['fit_risk_models']
    if o.former=='off' or not set(o.Y).intersection(CVD_TRAITS):
        stages=[v for v in stages if v not in ('prepare_cv_folds','train_transformer')]
        if not stages:p.error('prepare_cv_folds and train_transformer require an enabled Transformer and at least one CVD endpoint')
    if not 1<=o.gpu_cores<=256 or not o.gpu_queue.strip():p.error('Invalid train_transformer resources')
    o.stages=stages
    o.former_device='cuda'
    if not 1<=o.cores<=256:p.error('Cores must be in 1..256')
    if not o.queue.strip():p.error('Empty LSF queue name')
    if o._worker and (o.plan_only or o.check_flux):p.error('Worker cannot submit or check plans')
    if min(o.epochs,o.patience,o.former_batch)<1 or not 0<o.image_years<=20:p.error('Invalid Former configuration')
    if o.idp_map and o.command=='run' and not o.plan_only:o.idp_map=o.idp_map.resolve(strict=True)
    if o.imaging=='required' and o.former not in ('all','objective'):p.error('--imaging required needs --former all or objective')
    if o.imaging=='required' and o.flux=='off':p.error('--imaging required needs Flux data')
    if o.flux=='off':o.imaging='off'
    if o.null_draws is not None and o.null_draws<1:p.error('Use at least one draw')
    if o.pair_repeats<1:p.error('Use at least one pairing')
    o.extended=o.depth=='extended'
    o.flux_root=(o.flux_root or o.analysis_root/"2.flux").expanduser().resolve()
    o.flux_inputs={}
    if o.flux!="off" and not o.plan_only and (o.stages!=['train_transformer'] or o.check_flux):
        for subdir in ("main/data",""):
            root=o.flux_root/subdir
            if (root/"cohort.sqlite").is_file():
                o.flux_root=root
                for name in ("cohort.sqlite","meta.json"):
                    f=root/name
                    if f.is_file():o.flux_inputs[name]=[f.stat().st_size,f.stat().st_mtime_ns]
                break
    if o.check_flux:
        if o.command!='run' or o.plan_only or o.flux=='off':p.error('Use ./le8.sh check [--flux-root DIR]')
        check_flux(o.flux_root)
        raise SystemExit(0)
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
    if not (2<=o.stack_folds<=10 and 2<=o.outer_folds<=20 and 2<=o.inner_folds<=10 and 1<=o.max_markers<=o.screen):
        p.error('Invalid nested CV configuration')
    if 'prot' not in o.biom or o.explain=='off':
        if o.protein_scores is not None:p.error("External protein scores require --biom prot,met --explain always")
        o.protein_source="off"
    o.assay_policy = "le8former-cuda-v1"
    o.genes = o.genes or o.Y
    if set(o.genes)!=set(o.Y):
        p.error("--pgs, if supplied, must name exactly the selected outcomes. Each analysis uses only its own score.")
    if not 0<=o.lag<o.horizon: p.error("Require 0 <= lag < horizon")
    if "evaluate_predictions" not in o.stages and o.tables_only:p.error("--tables-only requires evaluate_predictions or run")
    if o.cutoff: datetime.date.fromisoformat(o.cutoff)
    if o.command=="paper" and o.check_only: p.error("--check-only belongs to run")
    o.trait_spec="inferred-v1"
    o.pgs_dir = (o.pgs_dir or gwas_root(DATA) / "main/common").expanduser().resolve()
    if not o.biom or len(set(o.biom))!=len(o.biom) or not set(o.biom) <= {"prot", "met"}:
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
    from predict import derive,run_four
    from c4_connect import explain,cross_platform

    if o.seek!="off" and not o.check_only and not (find_file(o.data,'bbc.raw') or find_file(o.data,'bbc')):
        (tmp/'export_bbc').touch()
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
        run_four(d,u,o,out,continuous=True)
        info.update(status="continuous_complete",interaction_tests="not_incident")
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
        import tails,interaction
        pred,offset=run_four(d,u,o,out,False)
        expected=pred['M4']
        info.update(status="risk_complete")
        tails.evaluate_tails(d,u,pred,offset,o,out)
        import cvd
        if y in cvd.CVD:
            tails.follow_up(d,u,pred,offset,o,out)
            cvd.bp_scale(d,u,out)
            if o.cv_folds:
                import validation
                info['clinical_validation']=validation.run(d,u['basic_names'],o,out)

        info['tail']='complete'
        assay=None
        if o.seek!='off':
            import proxy_seek
            info['biom']=proxy_seek.run(d,u,o,out,tmp,assay)
            if o.seek=='required' and info['biom']!='ok':raise ValueError('Proxy availability '+info['biom'])
        else:info['biom']='disabled'
        del assay
        if o.extended:
            import longitudinal
            longitudinal.ablations(d,u,out,o.cores)
            interaction.run(d,u,out)
            info['interaction_tests']='screened'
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
        if o.extended and store:
            import challenge
            challenge.paired_assays(d,u,store,out,o)
            if not sparse:
                import longitudinal
                longitudinal.run(d,u,store,innovations,o,out)
        store.clear()
        if not sparse:
            info['flux_status']=dynamics.run(o,y,d,u,innovations,out)

        if set(o.biom)=={"prot","met"}:
            info["cross_platform"]=cross_platform(bridge,d,out)
        rows=[]
        for layer in o.biom:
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
    info['number_models']=4 if (out/'four_models.csv').exists() else 0
    pd.DataFrame([info]).to_csv(out / "status.csv", index=False)
    print(info, flush=True)


def aggregate(o, out):
    import pandas as pd

    codes = {}
    sources = {}
    previous = None
    neural_device = None
    files = {}
    audit = []
    for y in o.Y:
        src = o.analysis_root / "fit_risk_models" / y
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
            "assay_policy","depth","null_draws","pair_repeats","pgs_panel","flux","flux_root","flux_inputs",
            "explain",
            "biom",
        ]
        if r.get("unit")!=y or r.get("options",{}).get("trait_spec") not in (o.trait_spec, "6b54f98c1ba97044de3fabcb9f2b49c9e0e0949fe7382373137377936647ee1c") or "pgs_files" not in r["options"]:
            raise ValueError(f"Re-run {y} with explicit per-trait PGS files before aggregation")
        # Accept the previous release after its two input directories are renamed.
        if r["options"].get("assay_policy") not in (o.assay_policy,"le8former-x1-x4-v1"):
            raise ValueError(f"{y} uses an earlier analysis policy. Re-run selected traits with this version.")
        keys += ['former','epochs','patience','former_batch','former_device','image_years','imaging','idp_map']
        keys += ["pathways","cojo_root","protein_scores","protein_source","seek","outer_folds","inner_folds","max_markers","screen","cv_folds","stack_folds"]
        # Controls do not fit a Transformer. Require one neural backend across
        # the CVD fits while retaining each trait's actual device in the manifest.
        if y in CVD_TRAITS and r['options']['former']!='off':
            engine=r['options']['former_device']
            if neural_device is not None and neural_device!=engine:
                raise ValueError('CVD Transformer devices differ. Aggregate compatible CVD runs together.')
            neural_device=engine
        signature = [r["code_sha256"],r["packages"]] + [r["options"][k] for k in keys if k!='former_device']
        if sources and signature != previous:
            raise ValueError("Heterogeneous runs. Aggregate compatible traits separately")
        previous = signature
        sources[y] = dict(completed=r["completed_utc"], pgs=r["options"]["pgs_files"],
                         version=r["code_sha256"],options={k:r["options"][k] for k in keys})
        status = pd.read_csv(src/"status.csv",keep_default_na=False).iloc[0].to_dict()
        for platform in r["options"]["biom"]:
            counts={}
            for name in ("stress_tube","stress_random","stress_stability","stress_genetic_gain","stress_protein_drop",
                         "stress_pathway_drop","stress_joint_tube","course_ablation","course_cox","course_discordant","course_donor"):
                loc = src if name.startswith("course") or name=="stress_joint_tube" else src/platform
                path = loc/(name+".csv")
                if path.exists():
                    dat=pd.read_csv(path,low_memory=False)
                    if "scope" in dat and name.startswith("course"):
                        if name=="course_cox":
                            counts["joint_cox"]=int((dat.scope=="joint").sum())
                        dat=dat[dat.scope==platform]
                    counts[name]=len(dat)
                    if "status" in dat:
                        counts[name+"_ok"]=int(dat.status.eq("ok").sum())
                else:counts[name]=0
            avail=src/platform/"stress_availability.csv"
            details=pd.read_csv(avail).status.iloc[0] if avail.exists() else "no_table"
            if details=="no_table" and counts["stress_tube"] and counts["stress_random"]:details="ok"
            audit.append(dict(Y=y,platform=platform,kind=status.get("kind"),depth=r["options"]["depth"],
                              overall=status.get("status"),models=status["number_models"],behaviour_proxy=status.get("biom","not_applicable"),tail=status.get("tail","not_applicable"),assay=status.get(platform,"not_applicable"),
                              flux=status.get("flux_status","not_applicable"),challenges=details,**counts))
            design=src/platform/"design.json"
            if design.is_file():
                choices=json.loads(design.read_text())
                flat={k:v for k,v in choices.items() if not isinstance(v,(list,dict))}
                files.setdefault("design.csv",[]).append(pd.DataFrame([dict(Y=y,platform=platform,**flat)]))
        returned=False
        csvs=sorted(src.rglob('*.csv'))
        if y in CVD_TRAITS and r['options']['former']!='off':
            import accelerator
            extra,ready_status,model_key=accelerator.collect(o,y,r['options'])
            returned=True
            sources[y].update(training_device='cuda',inference_device='cpu',model_key=model_key)
            for name,frame in extra.items():
                frame['Y']=y
                files.setdefault(name,[]).append(frame)
            csvs+=sorted((o.analysis_root/'prepare_cv_folds'/y/'tables').glob('former_*.csv'))
        for f in csvs:
            if f.name in ["assay_processing.csv","marker_pool.csv","design.csv"]:
                continue
            try:
                df = pd.read_csv(f, dtype=str, keep_default_na=False)
            except pd.errors.EmptyDataError:
                continue
            if returned and f.name=='status.csv':
                df['former']=json.dumps({k:('complete' if v=='prepared' else v) for k,v in ready_status.items()})
                df['training_device']='cuda'
            df["Y"] = y
            if f.parent != src and f.parent.name!='tables':
                df["platform"] = f.parent.name
            files.setdefault(f.name, []).append(df)
    pd.DataFrame(audit).to_csv(out/"analysis_coverage.csv",index=False)
    for f, a in files.items():
        b = pd.concat(a, ignore_index=True)
        if f.startswith(("cvclinical_","cvstandard_","cvcommon_")) and f.endswith("_contrasts.csv"):
            from metrics import bh
            b['q_across_requested']=bh(pd.to_numeric(b.p,errors="coerce").fillna(1))
        if f.startswith(("standard_","proxy_","flux_","stress_","course_","biom_","four_")) and "p" in b:
            from metrics import bh
            b["q_across_requested"]=bh(pd.to_numeric(b.p,errors="coerce").fillna(1))
            if f in ("standard_probes.csv","biom_probes.csv") and "estimable" in b:
                b.loc[~b.estimable.astype(str).str.lower().eq("true"),"q_across_requested"]=float("nan")
        if f=="course_ablation.csv" and "attenuation_p" in b:
            k=b["analysis"].eq("condition_on_values") | b.omit.ne("none")
            b.loc[k,"attenuation_q"]=bh(pd.to_numeric(b.loc[k,"attenuation_p"],errors="coerce").fillna(1))
        if f.startswith("tail_") and "p" in b:
            from metrics import bh
            use=pd.Series(True,index=b.index)
            if "mean_source" in b:use &= b.mean_source.eq("fit")
            b["q_across_requested"]=float("nan")
            b.loc[use,"q_across_requested"]=bh(pd.to_numeric(b.loc[use,"p"],errors="coerce"))
            if f=="tail_matches.csv":
                b["highlight"]=b.effect_gate.eq("True") & (b.q_across_requested<.05) & (pd.to_numeric(b.RR_lo,errors="coerce")>1) if "RR_lo" in b else False
            if "exact_p" in b:
                b["exact_q"]=bh(pd.to_numeric(b.exact_p,errors="coerce"))
        if f=="pillar_pathways.csv":
            from pathway import padded
            n=int(pd.concat(files["pillar_tests.csv"]).total.astype(int).sum())
            b["global_q"]=padded(b.p,n)
        if f=="interaction_screen.csv":
            from interaction import combine
            b=combine(b)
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
        qdir=o.analysis_root/'1.pgs'
        target=linkage.crosswalk(pd.read_csv(out/'pillar_edges.csv'),pd.read_csv(out/'module_members.csv'),qdir)
        if len(target):
            target.to_csv(out/'protein_crosswalk.csv.gz',index=False)
            aux=[qdir/k for k in ('R2.tsv.gz','PGS_protein.tsv.gz','R2.json','run.json')]
            (out/'crosswalk_inputs.json').write_text(json.dumps({str(k):[k.stat().st_size,k.stat().st_mtime_ns] for k in aux if k.is_file()},indent=2))
    if (out/"YS_pathway.csv").exists():
        from pathway import concordance
        concordance(pd.read_csv(out/"YS_pathway.csv")).to_csv(out/"pathway_agreement.csv",index=False)
    pd.concat(files["status.csv"],ignore_index=True).to_csv(out/"overview.csv",index=False)
    (out/"sources.json").write_text(json.dumps(sources,indent=2))
    import cvd
    cvd.export(out,o.tables_only)
    from report import export
    export(out,o.tables_only)
    import proxy_report
    proxy_report.export(out,o.tables_only)
    if any(f.startswith(('stress_', 'course_')) for f in files):
        import evidence
        evidence.export(out,o.tables_only)
    import former_report
    former_report.export(out,o,sources)
    from cohort import write_traits
    write_traits(o.analysis_root, codes)
    o.trait_spec = r["options"]["trait_spec"]


def stamp_inputs(o):
    if o.command=="run":
        from cohort import find_file
        inp=find_file(o.data,"all")
        if not inp: raise FileNotFoundError(str(o.data/"Rdata/all.rds"))
        o.baseline_env={k:os.environ.get(k,"") for k in ("LE8_BASELINE_MED_COLUMNS","LE8_BASELINE_MAP","LE8_BASELINE_MED_FILE")}
        paths=[inp,o.groups or o.data/"rap/raw/ygb_kinship_groups.tsv",o.data/"rap/raw/ygb_rel.dat",
               o.data/"common/icd10.lst",o.data/"common/fod.lst",ROOT.parent/"0f/pheno.R",
               Path(os.environ.get("LE8_BASELINE_MED_FILE",o.data/"rap/vip.tab.gz"))]
        if o.baseline_env["LE8_BASELINE_MAP"]: paths.append(Path(o.baseline_env["LE8_BASELINE_MAP"]))
        paths += [o.data/"Rdata"/v for v in ("icd10.code0.rds","icd10.date0.rds","fod.date0.rds")]
        for layer in sorted(set(o.biom)|{"bbc","met"}):
            f=find_file(o.data,layer+".raw") or find_file(o.data,layer)
            if f: paths.append(f)
        if o.idp_map:paths.append(o.idp_map)
        if o.flux!='off':paths += [o.flux_root/k for k in o.flux_inputs]
        if "prot" in o.biom and o.explain!="off":paths += [o.pathways]+([o.protein_scores] if o.protein_scores else [])
        o.shared_inputs={str(p):[p.stat().st_size,p.stat().st_mtime_ns] for p in paths if p.is_file()}


def prepare_folds(o,y,out,tmp):
    import accelerator,former,proxy_seek
    from cohort import prepare,find_file
    from metrics import censoring
    if o.former in ('all','objective') and not (find_file(o.data,'bbc.raw') or find_file(o.data,'bbc')):
        (tmp/'export_bbc').touch()
    d,basic,_,_=prepare(o,y,out,tmp)
    d['w']=censoring(d,o.horizon)
    assay=proxy_seek.measured(d,o.data,tmp,out) if o.former in ('all','objective') else None
    tables=out/'tables'
    tables.mkdir()
    status=former.run(d,basic,o,tables,tmp,assay)
    accelerator.finish(o,y,out,status)


def cpu_job(o,y):
    import accelerator,copy
    job=copy.copy(o)
    f=score_file(o.pgs_dir,y,o.pgs_format)
    if not f.is_file() or not f.stat().st_size:raise FileNotFoundError('Missing/empty PGS: '+str(f))
    job.pgs_files={f.name:[f.stat().st_size,f.stat().st_mtime_ns]}
    job.fold_jobs=min(o.cores,o.fold_jobs or min(10,max(1,o.cores//6)))
    job.threads_per_fold=min(6,o.cores//job.fold_jobs)
    job.former_fold_jobs=job.fold_jobs
    stamp=receipt(job,'le8',y)
    ignore=set('Y genes stages _worker hpc command plan_only tables_only submit queue cores analysis_root gpu_queue gpu_cores model_root fold_jobs threads_per_fold former_fold_jobs'.split())
    job.pipeline_key=accelerator.key([y,stamp['code_sha256'],stamp['packages'],
                                  {k:v for k,v in vars(job).items() if k not in ignore}])
    return job


def valid(o,y,stage):
    import accelerator
    folder=o.analysis_root/stage/y
    try:
        r=json.loads((folder/'run.json').read_text())
        if r['project']!='le8' or r['options']['pipeline_key']!=o.pipeline_key:return False
        if stage=='fit_risk_models':return (folder/'status.csv').is_file()
        m=accelerator.load_manifest(o.analysis_root,y)
        return (m['key']==r['options']['model_key'] and
                all((folder/'input'/fold/k).is_file() for fold in m['folds'] for k in m['folds'][fold])
                and all((folder/'private'/k).is_file() for k in r['options']['private_files']))
    except (OSError,KeyError,TypeError,ValueError):
        return False


def perform(o,task):
    import accelerator
    step,_,y=task.partition('.')
    print('[LE8]',task,flush=True)
    if step=='train_transformer':
        accelerator.train(o,[k for k in o.Y if k in CVD_TRAITS])
    elif step=='evaluate_predictions':
        from paper_output import release
        with release(o) as out:aggregate(o,out)
    else:
        stamp_inputs(o)
        job=cpu_job(o,y)
        if step=='prepare_cv_folds':
            if not valid(job,y,'fit_risk_models'):raise ValueError('Finish fit_risk_models first with the same scientific options: '+y)
            directory='prepare_cv_folds/'+y
            parent=o.analysis_root/'prepare_cv_folds'
            parent.mkdir(exist_ok=True,parents=True)
            try:
                with (parent/'.gitignore').open('x') as f:f.write('*/input/\n*/private/\n.*/\n')
            except FileExistsError:pass
        else:
            directory=('checks/' if o.check_only else 'fit_risk_models/')+y
        print('[LE8]',job.cores,'cores,',job.fold_jobs,'fold workers,',job.threads_per_fold,'threads/fold',flush=True)
        with publish(job,'le8',directory,y if step=='fit_risk_models' else task) as (out,tmp):
            (analyze if step=='fit_risk_models' else prepare_folds)(job,y,out,tmp)
            for f,stamp in job.shared_inputs.items():
                st=Path(f).stat()
                if [st.st_size,st.st_mtime_ns]!=stamp:
                    raise RuntimeError('Input changed while running: '+f)
            if cpu_job(o,y).pipeline_key!=job.pipeline_key:raise RuntimeError('Code or PGS changed during '+task)


def schedule(o):
    import accelerator,re
    traits=[y for y in o.Y if y in CVD_TRAITS]
    jobs={}
    def add(name,deps=()):
        gpu=name=='train_transformer'
        stage,_,trait=name.partition('.')
        destination={'fit_risk_models':'checks' if o.check_only else 'fit_risk_models','prepare_cv_folds':'prepare_cv_folds','train_transformer':'train_transformer.GPU','evaluate_predictions':'evaluate_predictions'}[stage]
        jobs[name]=dict(name='le8.'+name,depends=[k for k in deps if k in jobs],
                        output=o.analysis_root/destination/trait,
                        cores=o.gpu_cores if gpu else o.cores,gpus=int(gpu),
                        queue=(o.gpu_queue if gpu else o.queue) if o.hpc else None)
    if 'fit_risk_models' in o.stages:
        for y in o.Y:add('fit_risk_models.'+y)
    if 'prepare_cv_folds' in o.stages:
        for y in traits:add('prepare_cv_folds.'+y,['fit_risk_models.'+y])
    if 'train_transformer' in o.stages:add('train_transformer',['prepare_cv_folds.'+y for y in traits])
    if 'evaluate_predictions' in o.stages:add('evaluate_predictions',list(jobs))
    if o.plan_only:
        print(json.dumps(dict(backend='LSF' if o.hpc else 'local',jobs=jobs,analysis_root=o.analysis_root,
              cores=o.cores,queue=o.queue,explain=o.explain,biom=o.biom,protein_source=o.protein_source,
              paper=o.analysis_root/'paper',model_root=o.model_root,runtime=o.analysis_root/'train_transformer.GPU',traits=o.Y),default=str,indent=2))
        return
    for var in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
        os.environ[var]=str(min(o.cores,64))
    if o._worker:
        if o._worker not in jobs:raise ValueError('Worker not in plan')
        perform(o,o._worker)
        return
    # Check caches before requesting a GPU, and again inside the worker once dispatched.
    skip=set()
    if set(o.stages)&{'fit_risk_models','prepare_cv_folds'}:
        stamp_inputs(o)
        for y in (o.Y if 'fit_risk_models' in o.stages else traits):
            cpu=cpu_job(o,y)
            old=valid(cpu,y,'fit_risk_models')
            if old and not o.check_only and 'fit_risk_models.'+y in jobs:skip.add('fit_risk_models.'+y)
            if 'prepare_cv_folds.'+y in jobs:
                if not old and 'fit_risk_models' not in o.stages:raise ValueError('Missing or outdated fit_risk_models. Run fit_risk_models,prepare_cv_folds with matching options for '+y)
                if old and valid(cpu,y,'prepare_cv_folds'):skip.add('prepare_cv_folds.'+y)
    if 'train_transformer' in jobs and all(k in skip for k in jobs['train_transformer']['depends']):
        manifests=[accelerator.load_manifest(o.analysis_root,y) for y in traits]
        if all(not accelerator.missing(o.model_root,m) for m in manifests):
            skip.add('train_transformer')
    if o.hpc and not shutil.which('bsub') and set(jobs)-skip:raise SystemExit('LSF bsub not found')
    ids={}
    for task,resources in jobs.items():
        if task in skip:
            print('[reuse]',task,flush=True)
            continue
        step=task.partition('.')[0]
        worker=['bash',str(ROOT/'le8.sh'),step,*sys.argv[2:],'--_worker',task]
        # The combined invocation may carry report-only options.
        if step!='evaluate_predictions':worker=[a for a in worker if a!='--tables-only']
        if not o.hpc:
            subprocess.run(worker,check=True)
            continue
        logs=o.analysis_root/('train_transformer.GPU' if step=='train_transformer' else 'logs')
        logs.mkdir(exist_ok=True,parents=True)
        log=str(logs/(task+'.%J'))
        cmd=['bsub','-J',resources['name'],'-q',resources['queue'],'-n',str(resources['cores']),
             '-R','span[hosts=1]','-o',log+'.out','-e',log+'.err']
        if resources['gpus']:cmd+=['-gpu','num=1']
        waits=['done('+ids[d]+')' for d in resources['depends'] if d in ids]
        if waits:cmd+=['-w',' && '.join(waits)]
        print('[LSF]',shlex.join(cmd),flush=True)
        res=subprocess.run(cmd+[shlex.join(worker)],stdout=subprocess.PIPE,text=True,check=True)
        print(res.stdout.strip(),flush=True)
        match=re.search(r'<(\d+)>',res.stdout)
        if not match:raise RuntimeError('LSF did not return a job id. Inspect bjobs before resubmitting.')
        ids[task]=match[1]


if __name__=='__main__':
    try:schedule(options())
    except subprocess.CalledProcessError as e:raise SystemExit(e.returncode)
    except (OSError,ValueError) as e:raise SystemExit('[LE8] '+str(e))
