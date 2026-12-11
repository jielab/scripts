"""Read-only software and stage input checks plus per-run GWAS provenance."""
import csv
import shutil
from pathlib import Path

from gwas_inputs import inspect_gwas, outcomes, table, adjustments, gwas_common
from reference_inputs import official_eqtlgen, raw_files
from resources import inspect


def gwas_audit(env, output=None):
    root = env["FLT_GWAS"]
    registry = outcomes(env)
    release_ids = {r["id"]: r["release_id"] for r in registry}
    selected = [("brain", trait) for trait in release_ids]
    selected.extend((r["group"], r["id"]) for r in adjustments(env))
    traits = env.get("FLT_TRAITS")
    if traits:
        selected.extend(("flt", r["gwas_id"]) for r in table(traits))
    elif output is not None:
        import pandas as pd
        data = pd.read_excel(env["FLT_DICTIONARY"], sheet_name="item182", usecols=["gwas_id"], dtype=str)
        selected.extend(("flt", trait) for trait in data.gwas_id)
    audit = []
    errors = []
    for group, trait in dict.fromkeys(selected):
        try:
            info = inspect_gwas(root, group, trait, env.get("FLT_OUTCOME_COMMON", ""),
                                env.get("FLT_EXPOSURE_COMMON", ""), env.get("FLT_COVARIATE_COMMON", ""))
            release = release_ids.get(trait, trait) if group == "brain" else trait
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
        brain = [r for r in audit if r["group"] == "brain" and r["id"] in release_ids]
        declared = [r["id"] for r in brain if r["build"] == "38 (declared; no sidecar)"]
        if declared:
            print("[GWAS] Declared GRCh38 without a .gz.grch sidecar: " + ", ".join(declared))
        print(f"[GWAS] {sum(r['cojo_jma'] for r in brain)} brain releases with a local .jma.cojo")


def check(jobs, env):
    stages = {job["stage"] for job in jobs.values()}
    if all(name.startswith("flt-paper-") for name in jobs):
        pointer = Path(env["FLT_PROJECT"])/"main/results"/env["FLT_PANEL"]/"active.json"
        if not pointer.is_file():
            raise FileNotFoundError(f"No active analysis for panel {env['FLT_PANEL']}: {pointer}")
        return
    errors = []
    def require(paths):
        errors.extend(f"Missing or empty input: {p}" for p in paths if not p.is_file() or not p.stat().st_size)

    issues = inspect(env)
    if "pair-smr" in stages or "pair-coloc" in stages:
        if env.get("FLT_BRAINMETA") and ("BrainMeta_Cortex" in issues or "smr" in issues or "mr_ld" in issues):
            errors.append("Requested brain SMR is incomplete: " + "; ".join(issues[k] for k in ("BrainMeta_Cortex","smr","mr_ld") if k in issues))
        if env.get("FLT_BRAINMETA") and "BrainMeta_Cortex" not in issues:
            from brain_panel import prefixes
            print(f"[SMR] BrainMeta_Cortex: {len(prefixes(env['FLT_BRAINMETA']))} source prefix(es) at {env['FLT_BRAINMETA']}")
        elif not env.get("FLT_BRAINMETA"):
            print("[SMR] BrainMeta_Cortex not configured or found at the default location")
        for key in ("FLT_SINGLEBRAIN_OPC", "FLT_SINGLEBRAIN_AST"):
            if env.get(key): require([Path(env[key])])
        for key in ("smr", "eQTLGen", "Whole_Blood"):
            if key in issues:
                print(f"[OPTIONAL] {key}: {issues[key]}")
    if {"uvmr-instruments", "pair-loci", "ea-discovery"} & stages and "mr_ld" in issues:
        errors.append(issues["mr_ld"])
    if "pair-annotation" in stages:
        if not shutil.which(env["FLT_MAGMA"]):
            errors.append("Missing MAGMA: " + env["FLT_MAGMA"])
        require([Path(env["FLT_CODE"]).parents[1]/"gwas/f/format.py"])
        optional = official_eqtlgen(env["FLT_RESOURCE_DIR"], env.get("FLT_EQTLGEN_SIGNIFICANT", ""))
        print("[QTL] " + (str(optional) if optional else
              "Official eQTLGen FDR table absent. Use local BESD candidate-SNP mapping when available."))
    if "ldsc-input" in stages:
        ldsc = Path(env.get("FLT_LDSC_REF", str(Path(env["FLT_LDREF"])/"ldsc/hm3")))
        require([ldsc/"w_hm3.snplist", *(ldsc/f"{chrom}{suffix}" for chrom in range(1, 23)
                 for suffix in (".l2.ldscore.gz", ".l2.M_5_50"))])
        if "hdl" in issues:
            print("[OPTIONAL] " + issues["hdl"])
    require(raw_files(env["FLT_RESOURCE_DIR"], env["FLT_REFERENCE_FILES"].split()).values())

    ygb = Path(env["FLT_YGB"])
    if "prepare" in stages and env.get("FLT_DESIGN", "integrated") == "integrated":
        require([ygb/"Rdata"/f"{name}.rds" for name in ("all", "icd10.code0", "icd10.date0", "diet.fudan")])
        require([ygb/"common"/"icd10_brain.lst"])
        names = ["cmd_anthropometry_lifestyle", "behavioral"]
        if not env.get("FLT_COHORT_RDS"):
            names.append("flt")
        else:
            require([Path(env["FLT_COHORT_RDS"])])
        for name in names:
            if not (ygb/"rap"/f"{name}.tab.gz").is_file():
                require([ygb/"common"/f"{name}.lst", Path(env.get("FLT_RAW", str(ygb/"rap/raw/pheno.tab.gz")))])
    if not env.get("FLT_TRAITS"):
        require([Path(env["FLT_DICTIONARY"])])
    if "sweet-export" in stages:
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
