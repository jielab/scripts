"""Install a staged GU directory plus YGB and shared dependencies. No analysis data."""

import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime

PACKAGE = Path(__file__).resolve().parents[2]
EXTRA = ("0f/archaic_chain.py", "0f/cli_dirs.sh", "ygb/f/archaic_panel.py", "ygb/0.split_archaic.sh", "ygb/gen.sh")


def make_gen(old, shipped):
    """Update the one dispatch and its help, preserving local YGB edits."""
    first = '/../gu" && pwd -P)/0.split_archaic.sh" _lift'
    final = '" && pwd -P)/0.split_archaic.sh" _lift'
    if old.count(first) == 1:
        old = old.replace(first, final)
    if old.count(final) != 1 or first in old:
        raise ValueError("Unrecognized ygb/gen.sh archaic dispatch, compare it with the packaged gen.sh")
    old = old.replace("_lift_gu", "_lift_archaic")
    marker = "Examples:\n"
    examples = shipped.split(marker, 1)[1].split("\n\n", 1)[0]
    if examples not in old:
        if marker not in old:
            raise ValueError("Missing gen.sh Examples header")
        old = old.replace(marker, marker + examples + "\n\n", 1)
    return old


def deploy(dest):
    if PACKAGE == dest or dest / "gu" in PACKAGE.parents:
        raise ValueError("Extract into a separate staging directory first")
    for path in (
        "0f/0os.sh",
        "ygb/gen.sh",
        "ygb/f/archaic_lift_qc.py",
        "ygb/f/ref_paths.sh",
        "ygb/f/project.py",
    ):
        if not (dest / path).is_file():
            raise ValueError("Missing repository dependency: " + str(dest / path))
    for path in ("gu", "0f", "ygb", "ygb/f", *EXTRA):
        file = dest / path
        if file.is_symlink() or (
            file.exists() and (file.is_file() if path not in EXTRA else not file.is_file())
        ):
            raise ValueError("Unexpected destination type: " + str(file))
    for path in ("gu/gu.sh", "gu/f/main.py", "gu/IBDmix/LICENSE", "gu/config/1kg.phase3.panel.tsv", *EXTRA):
        if not (PACKAGE / path).is_file():
            raise ValueError("Incomplete archive: " + path)
    updated = make_gen((dest / "ygb/gen.sh").read_text(), (PACKAGE / "ygb/gen.sh").read_text())
    backups = dest.parent / "gu_backups"
    if backups.is_symlink():
        raise ValueError("Backup root must be a real directory")
    backups.mkdir(mode=0o700, exist_ok=True)
    if backups.stat().st_dev != dest.stat().st_dev:
        raise ValueError("Place scripts and gu_backups on the same filesystem")
    with tempfile.TemporaryDirectory(prefix=".gu-stage-", dir=dest) as tmp:
        stage = Path(tmp)
        shutil.copytree(
            PACKAGE / "gu", stage / "gu", ignore=shutil.ignore_patterns("__pycache__", "*.pyc")
        )
        (stage / "0f").mkdir(parents=True)
        (stage / "ygb/f").mkdir(parents=True)
        for name in EXTRA:
            shutil.copy2(PACKAGE / name, stage / name)
        (stage / "ygb/gen.sh").write_text(updated)
        for path in stage.rglob("*.sh"):
            subprocess.run(["bash", "-n", str(path)], check=True)
            path.chmod(path.stat().st_mode | 0o110)
        backup = backups / datetime.now().strftime("%Y%m%d_%H%M%S_%f")
        (backup / "0f").mkdir(parents=True)
        (backup / "ygb/f").mkdir(parents=True)
        print("Backup:", backup, flush=True)
        moved, installed = [], []
        try:
            for name in (*EXTRA, "gu"):
                if (dest / name).exists():
                    os.replace(dest / name, backup / name)
                    moved.append(name)
                os.replace(stage / name, dest / name)
                installed.append(name)
        except BaseException:
            for name in reversed(installed):
                os.replace(dest / name, stage / name)
            for name in reversed(moved):
                os.replace(backup / name, dest / name)
            raise
    print("Installed:", dest / "gu", *EXTRA)
    print("Next: cd " + str(dest / "gu") + " && ./install.sh run && ./install.sh check")


if __name__ == "__main__":
    try:
        deploy(Path(sys.argv[1]).resolve(strict=True))
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        sys.exit("Deploy: " + str(exc))
