"""Validate local resources before expensive downstream analysis begins."""
from pathlib import Path
import re
from importlib.util import find_spec

GMT_PATTERNS = (
    r"GO_Biological_Process_[0-9]{4}", r"Reactome_[0-9]{4}",
    r"KEGG_[0-9]{4}_Human", r"WikiPathways?_[0-9]{4}_Human",
)
STRING_FILES = tuple(f"9606.protein.{kind}.v12.0.txt.gz" for kind in ("info", "aliases", "links"))


def fsaverage_dir(env):
    if env.get("DOSE_FSAVERAGE_DIR"):
        return Path(env["DOSE_FSAVERAGE_DIR"])
    local = Path(env["DOSE_FILES_DIR"]) / "fsaverage5"
    if local.is_dir():
        return local
    # Read data shipped with the installed package, without calling a fetch API.
    spec = find_spec("nilearn")
    if spec and spec.origin:
        bundled = Path(spec.origin).parent / "datasets/data/fsaverage5"
        if bundled.is_dir():
            return bundled
    return local


def check_resources(env, steps):
    files = Path(env["DOSE_FILES_DIR"])
    missing = []
    if "pathways" in steps:
        root = Path(env.get("DOSE_GMT_DIR", str(files / "pathways")))
        names = [p.stem for p in root.glob("*.gmt") if p.is_file() and p.stat().st_size]
        missing += [f"{root}: {pattern}.gmt" for pattern in GMT_PATTERNS
                    if not any(re.fullmatch(pattern, name) for name in names)]
    if "network" in steps:
        root = Path(env.get("DOSE_STRING_DIR", str(files / "STRING_network")))
        missing += [str(root / name) for name in STRING_FILES
                    if not (root / name).is_file() or not (root / name).stat().st_size]
    if "mri_plot" in steps:
        from unpack_atlases import atlas_root, validate_atlas
        atlas = atlas_root(env)
        validate_atlas(atlas)
        root = fsaverage_dir(env)
        missing += [str(root / f"{kind}_{side}.gii.gz")
                    for kind in ("pial", "infl", "white") for side in ("left", "right")
                    if not (root / f"{kind}_{side}.gii.gz").is_file()]
    if missing:
        raise RuntimeError("Missing resources for the selected analysis step:\n  "
                           + "\n  ".join(missing)
                           + "\nPrepare these locally before rerunning. No downloads/installations are performed.")


def check_inputs_for_entry(entry, action, env, out, profiles, scope):
    """Check external inputs at submission and worker start. Stage code checks derived inputs."""
    files, directories = [], []
    ygb = Path(env["DIET_YGB"])
    if entry == "disco":
        if "ygb" in profiles:
            files.extend([Path(env["DIET_FOODS"]), ygb / "rap/diet.tab.gz"])
            default = ygb / "common/diet.lst"
            if "dose" in profiles["ygb"]:
                files.append(default)
            if "maha" in profiles["ygb"]:
                files.append(Path(env.get("DIET_YGB_DIET_LST", default)))
        if "nhanes" in profiles:
            if "maha" in profiles["nhanes"]:
                directories.append(Path(env["DIET_NHANES"]) / "raw")
            if "dose" in profiles["nhanes"]:
                directories.extend([Path(env["NHANES_DATA"]),
                                    Path(env.get("NHANES_FPED_DIR", Path(env["DOSE_FILES_DIR"]) / "fped"))])
        if "chns" in profiles:
            root = Path(env["DIET_CHNS"]) / "MAHA_foodcode"
            files.append(Path(env.get("CHNS_FOOD_MAP", root / "chns_foodcode_map.tsv")))
            if env.get("CHNS_REQUIRE_NUTRIENT_MAP", "1") != "0":
                files.append(Path(env.get("CHNS_NUTRIENT_MAP", root / "chns_foodcode_nutrients.tsv")))
        if "charls" in profiles:
            files.extend([Path(env.get("DIET_CHARLS_INPUT", Path(env["DIET_CHARLS"]) / "food_components.tsv")),
                          Path(env.get("DIET_CHARLS_CONFIG", Path(env["DIET_ROOT"]) / "config/charls.json"))])
    elif action in {"paper", "paper,web"}:
        for cohort, studies in profiles.items():
            directories.extend(out / "main" / study / cohort for study in studies if study in {"maha", "dose"})
        if scope == "all" and "dose" in profiles.get("ygb", []):
            from enrichr import current_rows, PATHWAY
            current_rows(out / "main/dose" / PATHWAY)
    elif action == "web":
        directories.append(out / "main")
    elif action in ("run", "assoc") or action in profiles:
        files.extend(out / "main/disco" / f"{cohort}.{kind}.rds" for cohort in profiles for kind in ("disco", "raw"))
        if action in {"run", "assoc"} and "maha" in profiles.get("ygb", []):
            directories.append(Path(env.get("MAHA_TILE_CACHE", ygb / "map/maha/rosm.cache")) / "osm")
    missing = [str(p) for p in dict.fromkeys(files) if not p.is_file() or not p.stat().st_size]
    missing.extend(str(d) for d in directories if not d.is_dir())
    if missing:
        raise FileNotFoundError("Missing inputs for " + action + ":\n  " + "\n  ".join(missing))
