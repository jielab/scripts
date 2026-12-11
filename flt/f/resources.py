"""Check the executable and reference files used by each genetic method."""
import os
import shutil
from pathlib import Path


def complete(prefix, suffixes):
    return all(path.is_file() and path.stat().st_size > 0
               for path in (Path(str(prefix) + suffix) for suffix in suffixes))


def smr_panels(env):
    panels = {"eQTLGen":"FLT_EQTLGEN", "Whole_Blood":"FLT_GTEX"}
    if env.get("FLT_BRAINMETA"):
        panels["BrainMeta_Cortex"] = "FLT_BRAINMETA"
    return panels


def inspect(env=None):
    env = os.environ if env is None else env
    issues = {}
    if not shutil.which(env["FLT_PLINK"]) or not complete(env["FLT_MR_LD_PREFIX"], (".bed", ".bim", ".fam")):
        issues["mr_ld"] = "PLINK 1.9 or complete GRCh37 EUR BED/BIM/FAM unavailable: " + env["FLT_MR_LD_PREFIX"]
    if not shutil.which(env["FLT_SMR"]):
        issues["smr"] = "SMR executable unavailable: " + env["FLT_SMR"]
    for tissue, key in smr_panels(env).items():
        if tissue == "BrainMeta_Cortex":
            from brain_panel import prefixes
            try:
                prefixes(env[key])
            except (OSError, ValueError) as error:
                issues[tissue] = str(error)
        elif not complete(env[key], (".besd", ".esi", ".epi")):
            issues[tissue] = f"Complete BESD/ESI/EPI unavailable: {env[key]}"
    hdl = Path(env.get("FLT_HDL_REF", str(Path(env["FLT_LDREF"])/"hdl/YGB_imputed_SVD_eigen99_extraction")))
    files = list(hdl.glob("*"))
    bims = [p for p in files if p.suffix == ".bim"]
    eigens = [p for p in files if "eigen" in p.name and p.suffix.lower() in {".rda", ".rdata"}]
    if not (bims and len(eigens) >= len(bims) and all(p.stat().st_size > 0 for p in bims + eigens)
            and any("_snp_counter" in p.name for p in files) and any("_snp_list" in p.name for p in files)):
        issues["hdl"] = f"HDL panel incomplete or absent: {hdl}"
    return issues
