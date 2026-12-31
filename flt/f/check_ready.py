"""Read-only software and stage input checks plus per-run GWAS provenance."""
import csv
import json
import subprocess
import shutil
from pathlib import Path

from gwas_inputs import inspect_gwas, outcomes, table, adjustments, gwas_common
from phewas_reference import CATALOG, FDR, PAIR_SUFFIX, raw_files, validate_references
from publication_python import inspect


def gwas_audit(env, output=None):
    root = env["FLT_GWAS"]
    registry = outcomes(env)
    release_ids = {r["id"]: r["release_id"] for r in registry}
    selected = [("brain", trait) for trait in release_ids]
    selected.extend((r["group"], r["id"]) for r in adjustments(env))
    traits = env.get("FLT_TRAITS")
    if traits:
        selected.extend(("flt", r["gwas_id"]) for r in table(traits))
    else:
        # The launcher can be a lightweight interpreter. Read the workbook with
        # the same managed Python used on the analysis host.
        from publication_python import interpreter
        script = ("import json,pandas as pd,sys; "
                  "ids=pd.read_excel(sys.argv[1], sheet_name='item182', usecols=['gwas_id'],dtype=str).gwas_id; "
                  "print(json.dumps(ids.fillna('').tolist()))")
        ids = json.loads(subprocess.check_output([interpreter(env), "-c", script,
                                                  env["FLT_DICTIONARY"]], text=True))
        if not ids or any(not x for x in ids) or len(ids)!=len(set(ids)):
            raise ValueError("Empty or duplicated gwas_id in item182 of "+env["FLT_DICTIONARY"])
        selected.extend(("flt", trait) for trait in ids)
    if "edu" in release_ids:
        from provenance import RELEASE, selected_components
        paths = selected_components(env)
        if paths:
            selected.extend(("edu", label) for label in paths)
            if output is None:
                for label, path in paths.items():
                    print(f"[GWAS] {label} = {RELEASE[label]} | {path}")
        else:
            print("[OPTIONAL] No eduYcog or eduNcog inputs. Component estimates unavailable.")
    audit = []
    errors = []
    for group, trait in dict.fromkeys(selected):
        try:
            info = inspect_gwas(root, group, trait, env.get("FLT_OUTCOME_COMMON", ""),
                                env.get("FLT_EXPOSURE_COMMON", ""), env.get("FLT_COVARIATE_COMMON", ""))
            release = release_ids.get(trait, trait) if group == "brain" else trait
            if group == "edu":
                release = RELEASE[trait]
                if str(paths[trait].resolve()) != info["path"]:
                    raise ValueError(f"Component path mismatch: {trait}")
                if not info["first_N"]:
                    print(f"[GWAS] {release}: first N missing, later records have usable N.")
            if output is None and (group == "brain" or info["file_id"] != (RELEASE[trait] if group == "edu" else trait)):
                print(f"[GWAS] {trait} -> {info['file_id']} | {info['path']}")
            audit.append(dict(release_id=release, **info))
        except (ValueError, OSError, EOFError) as exc:
            errors.append(str(exc))
    if errors:
        raise RuntimeError("GWAS input check failed:\n  " + "\n  ".join(errors))
    if output:
        with output.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(audit[0]), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(audit)
    else:
        print(f"[GWAS] {len(registry)} outcomes: " + ", ".join(r["id"] for r in registry))
        declared = [r["release_id"] for r in audit if r["group"] in ("brain","edu") and r["build"] == "38 (declared; no sidecar)"]
        if declared:
            print("[GWAS] Declared GRCh38 without a .gz.grch sidecar: " + ", ".join(declared))
        foods = [r for r in audit if r["group"] == "flt"]
        if foods:
            print(f"[GWAS] Food GWAS headers checked: {len(foods)}")
        print("[MR] Fresh instrument selection from GWAS and LD", "with GCTA-COJO" if env.get("FLT_GCTA") else "with PLINK clumping")


def check(jobs, env):
    stages = {job["stage"] for job in jobs.values()}
    if all(name.startswith("flt-paper-") for name in jobs):
        pointer = Path(env["FLT_PROJECT"])/"main"/"active.json"
        if not pointer.is_file():
            raise FileNotFoundError(f"No active analysis for panel {env['FLT_PANEL']}: {pointer}")
        return
    errors = []
    def require(paths):
        errors.extend(f"Missing or empty input: {p}" for p in paths if not p.is_file() or not p.stat().st_size)

    issues = inspect(env)
    if "pair-smr" in stages or "pair-coloc" in stages:
        for key in ("smr", "BrainMeta_Cortex", "eQTLGen", "Whole_Blood", "mr_ld"):
            if key in issues:
                errors.append(issues[key])
        if "BrainMeta_Cortex" not in issues:
            from brain_panel import prefixes
            print(f"[SMR] BrainMeta_Cortex: {len(prefixes(env['FLT_BRAINMETA']))} source prefix(es) at {env['FLT_BRAINMETA']}")
        for key in ("FLT_SINGLEBRAIN_OPC", "FLT_SINGLEBRAIN_AST","FLT_GTEX_CORTEX_ALL","FLT_SINGLEBRAIN_COLUMNS"):
            if env.get(key): require([Path(env[key])])
        for key, variable in (("eQTLGen", "FLT_EQTLGEN"), ("Whole_Blood", "FLT_GTEX")):
            if key not in issues:
                print(f"[SMR] {key}: {env[variable]}")
    if {"uvmr-instruments", "pair-loci", "ea-discovery"} & stages and "mr_ld" in issues:
        errors.append(issues["mr_ld"])
    if env.get("FLT_GCTA"):
        require([Path(env.get("FLT_COJO_LD38","")+ext) for ext in (".bed",".bim",".fam")])
    if env.get("FLT_GCTA") and not shutil.which(env["FLT_GCTA"]):
        errors.append("Cannot execute FLT_GCTA: "+env["FLT_GCTA"])
    if "pair-annotation" in stages:
        if not shutil.which(env["FLT_MAGMA"]):
            errors.append("Missing MAGMA: " + env["FLT_MAGMA"])
        require([Path(env["FLT_CODE"]).parents[1]/"gwas/f/format.py"])
    if "ldsc-input" in stages:
        ldsc = Path(env.get("FLT_LDSC_REF", str(Path(env["FLT_LDREF"])/"ldsc/hm3")))
        require([ldsc/"w_hm3.snplist", *(ldsc/f"{chrom}{suffix}" for chrom in range(1, 23)
                 for suffix in (".l2.ldscore.gz", ".l2.M_5_50"))])
        if "hdl" in issues:
            print("[OPTIONAL] " + issues["hdl"])
    refs = raw_files(env)
    ref_errors = validate_references(refs)
    errors.extend(ref_errors)
    if FDR in refs and not ref_errors:
        print(f"[QTL] eQTLGen FDR <= 0.05 | {refs[FDR]}")
        print(f"[GTEx] {sum(k.endswith(PAIR_SUFFIX) for k in refs)} tissue pair files | {refs['tpm.gct'].parent}")
    if CATALOG in refs and not ref_errors:
        print(f"[PheWAS] Local GWAS Catalog | {refs[CATALOG]} | P < 1e-5")
    if "pair-annotation" in stages and "edu" in {r["id"] for r in outcomes(env)}:
        for key in ("FLT_SINGLEBRAIN_OPC","FLT_SINGLEBRAIN_AST","FLT_GTEX_CORTEX_ALL"):
            if not env.get(key):
                print(f"[OPTIONAL] {key} not set. This full nominal panel will be omitted.")

    ygb = Path(env["FLT_YGB"])
    if env.get('FLT_ARTICLE')=='1' and "prepare" in stages:
        require([ygb/'rap/vip.tab.gz',ygb/'rap/diet.tab.gz'])
        from provenance import selected_components
        if set(selected_components(env) or {}) != {'Cog','NonCog'}:
            errors.append("NHB requires eduYcog and eduNcog in main/common.")
        if not errors:
            import gzip
            for file, columns in [('vip', ['p'+str(i)+'_i0' for i in [20116,1558,21001,23099,48,49]]),
                                  ('diet',['p'+str(i)+'_i'+str(j) for i in [100370,100490] for j in range(5)])]:
                with gzip.open(ygb/'rap'/(file+'.tab.gz'),'rt',encoding='utf-8-sig') as fh:
                    actual=set(fh.readline().rstrip().replace('"','').split('\t'))
                absent=sorted(set(['eid',*columns])-actual)
                if absent:errors.append(file+'.tab.gz lacks fields: '+', '.join(absent))

    if "prepare" in stages and env.get("FLT_DESIGN", "integrated") == "integrated":
        require([ygb/"Rdata"/f"{name}.rds" for name in ("all", "icd10.code0", "icd10.date0", "diet.fudan")])
        from provenance import check_panel, prepared_tab
        check_panel(env, outcomes(env))
        require([ygb/"common"/file for file in ("vip.lst","icd10.lst","icd9.lst","srd.lst","opcs4.lst","gp2.lst","gp3.lst","fod.lst","behavioral.lst","xx.life.lst")])
        names = ["xx.life","behavioral","flt"]
        require([Path(env["FLT_DICTIONARY"]),ygb/"common/flt.lst"])
        for name in names:
            if not prepared_tab(ygb, name).is_file():
                require([ygb/"common"/f"{name}.lst", Path(env.get("FLT_RAW", str(ygb/"rap/raw/pheno.tab.gz")))])
    if not env.get("FLT_TRAITS"):
        require([Path(env["FLT_DICTIONARY"])])
    if "sweet-export" in stages:
        from tract_atlas import locate, verified
        tract = locate(env)
        if verified(tract):
            print(f"[MRI] Verified tract atlas | {tract}")
        else:
            print(f"[OPTIONAL] Tract atlas not verified: {tract}. Needed for pooled anatomical plots.")
        for name, raw in (("img.raw","img.tab.gz"),("img.visits","img.tab.gz"),("prot.raw","raw/prot.tab.gz"),("met.raw","met.tab.gz")):
            if not (ygb/"Rdata"/(name+".rds")).is_file():
                require([ygb/"rap"/raw])
                if name=="met.raw":require([ygb/"common/met.lst"])
        require([ygb/"rap/diet.tab.gz", Path(env["FLT_MRI_DICTIONARY"])])
    if "pair-cohort" in stages:
        require([ygb/"Rdata/prot.rds", Path(env["FLT_MRI_DICTIONARY"]),
                 Path(env.get("FLT_MRI_RAW", str(ygb/"rap/img.tab.gz")))])
    exposure = gwas_common(env["FLT_GWAS"], "flt", exposure_common=env.get("FLT_EXPOSURE_COMMON", ""))
    if not any(p.parent.parent.name + ".gz" == p.name
               for p in exposure.glob("*/gwas/*.gz")):
        errors.append("No format.sh food GWAS under " + str(exposure))
    if errors:
        raise RuntimeError("Starting input check failed:\n  " + "\n  ".join(dict.fromkeys(errors)))
    gwas_audit(env)
