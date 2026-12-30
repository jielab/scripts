"""Validate local resources before expensive downstream analysis begins."""

# Extract the DOSE MRI reference files from ATLAS_DIR/downloads (offline).
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import tarfile
import tempfile

MANIFEST = Path(__file__).resolve().parents[1] / "config/mri_atlases.sha256"
TRACT = "ygb_tracts27/"
ATLAS_MEMBERS = {
    "data/atlases/" + name: name.rsplit("/", 1)[-1] for name in (
        "Cerebellum/Cerebellum-MNIfnirt-maxprob-thr25-2mm.nii.gz",
        "HarvardOxford/HarvardOxford-cort-maxprob-thr25-2mm.nii.gz",
        "HarvardOxford/HarvardOxford-sub-maxprob-thr25-2mm.nii.gz",
        "Cerebellum_MNIfnirt.xml", "HarvardOxford-Cortical.xml", "HarvardOxford-Subcortical.xml")
}
SOURCES = {
    "fsl-data_atlases-2103.0-0.tar.bz2": ATLAS_MEMBERS,
    "fsl-data_standard-2208.0-0.tar.bz2": {
        "data/standard/MNI152_T1_1mm_brain_mask.nii.gz": TRACT + "MNI152_T1_1mm_brain_mask.nii.gz"},
    "autoPtx_0_1_1.tgz": {"structureList": TRACT + "structureList.source.txt"},
    "TractsSummed_Tracts1-27.nii.gz": {},
    "T1_T2FLAIR_fMRI.nii.gz": {},
}


def atlas_root(env):
    if env.get("DOSE_MRI_ATLAS_DIR"):
        return Path(env["DOSE_MRI_ATLAS_DIR"])
    return Path(env["DOSE_FILES_DIR"]) / "mri_atlases"


def validate_atlas(root):
    errors = []
    for line in MANIFEST.read_text().splitlines():
        checksum, name = line.split(maxsplit=1)
        path = root / name
        if not path.is_file():
            errors.append(f"Missing: {path}")
            continue
        sha = hashlib.sha256()
        with path.open("rb") as stream:
            for block in iter(lambda: stream.read(1024 * 1024), b""):
                sha.update(block)
        if sha.hexdigest() != checksum:
            errors.append(f"SHA-256 mismatch: {path}")
    if errors:
        raise ValueError("\n".join(errors) + "\nSee the MRI download and unpack commands in diet/README.md.")


def unpack(root):
    downloads = root / "downloads"
    missing = [str(downloads / name) for name in SOURCES if not (downloads / name).is_file()]
    if missing:
        raise FileNotFoundError("Missing aria2c downloads:\n" + "\n".join(missing))
    with tempfile.TemporaryDirectory(dir=root) as folder:
        stage = Path(folder)
        (stage / TRACT).mkdir()
        for name, members in SOURCES.items():
            path = downloads / name
            if not members:
                shutil.copyfile(path, stage / TRACT / name)
                continue
            remaining = dict(members)
            with tarfile.open(path, "r|*") as archive:
                for item in archive:
                    if item.name in remaining and item.isfile():
                        dest = stage / remaining.pop(item.name)
                        with archive.extractfile(item) as src, dest.open("wb") as out:
                            shutil.copyfileobj(src, out)
                        if not remaining:
                            break
            if remaining:
                raise ValueError(f"Missing entries in {path}: {', '.join(remaining)}")
        validate_atlas(stage)
        shutil.copyfile(MANIFEST, stage / "SHA256SUMS")
        (root / TRACT).mkdir(exist_ok=True)
        for path in stage.rglob("*"):
            if path.is_file():
                os.replace(path, root / path.relative_to(stage))
    print(f"DOSE MRI atlas files ready in {root}")


# Offline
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
        files.extend(out / "1.disco" / f"{cohort}.{kind}.rds" for cohort in profiles for kind in ("disco", "raw"))
        if action in {"run", "assoc"} and "maha" in profiles.get("ygb", []):
            directories.append(Path(env.get("MAHA_TILE_CACHE", ygb / "map/maha/rosm.cache")) / "osm")
    missing = [str(p) for p in dict.fromkeys(files) if not p.is_file() or not p.stat().st_size]
    missing.extend(str(d) for d in directories if not d.is_dir())
    if missing:
        raise FileNotFoundError("Missing inputs for " + action + ":\n  " + "\n  ".join(missing))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Extract the DOSE MRI reference files from ATLAS_DIR/downloads (offline).')
    parser.add_argument("atlas_dir", type=Path)
    try:
        unpack(parser.parse_args().atlas_dir.expanduser().resolve())
    except (OSError, ValueError, tarfile.TarError, EOFError) as exc:
        raise SystemExit(str(exc))
