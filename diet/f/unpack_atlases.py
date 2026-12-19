"""Extract the DOSE MRI reference files from ATLAS_DIR/downloads (offline)."""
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


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("atlas_dir", type=Path)
    try:
        unpack(parser.parse_args().atlas_dir.expanduser().resolve())
    except (OSError, ValueError, tarfile.TarError, EOFError) as exc:
        raise SystemExit(str(exc))
