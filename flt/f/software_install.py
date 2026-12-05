"""Install missing FLT executables only; never fetch analysis reference data."""
import os
from pathlib import Path
import shutil
import sys
import tempfile
import zipfile

from downloads import fetch

TOOLS = {
    "FLT_PLINK": ("plink", "plink.zip", "https://s3.amazonaws.com/plink1-assets/plink_linux_x86_64_20241022.zip"),
    "FLT_MAGMA": ("magma", "magma.zip", "https://vu.data.surfsara.nl/index.php/s/lxDgt2dNdNr6DYt/download"),
    "FLT_SMR": ("smr", "smr-1.4.3-linux-x86_64.zip", "https://yanglab.westlake.edu.cn/software/smr/download/smr-1.4.3-linux-x86_64.zip"),
}


def prepare(check=False):
    missing = [key for key in TOOLS if not shutil.which(os.environ[key])]
    if check:
        if missing:
            raise RuntimeError("Missing executables: " + ", ".join(os.environ[k] for k in missing))
        return
    root = Path(os.environ["FLT_SOFTWARE_DIR"])
    cache = root/"downloads"
    for key in missing:
        name, archive_name, url = TOOLS[key]
        candidates = [Path(os.environ["FLT_RESOURCE_DIR"])/"gtex"/archive_name,
                      Path(os.environ["FLT_RESOURCE_DIR"])/archive_name,
                      cache/archive_name]
        archive = next((p for p in candidates if p.is_file() and p.stat().st_size), None)
        if archive is None:
            cache.mkdir(parents=True, exist_ok=True)
            archive = fetch(cache, archive_name, url)
        target = Path(os.environ[key])
        if not target.is_absolute():
            raise ValueError("Missing executable override must be an absolute path: " + str(target))
        target.parent.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(archive) as z, tempfile.TemporaryDirectory(dir=target.parent) as tmp:
            members = [n for n in z.namelist() if Path(n).name == name and "__MACOSX" not in n]
            if len(members) != 1:
                raise ValueError(f"Expected one {name} executable in {archive}")
            pending = Path(tmp)/name
            with z.open(members[0]) as source, pending.open("wb") as dest:
                shutil.copyfileobj(source, dest)
            pending.chmod(0o755)
            with pending.open("rb") as handle:
                is_appimage = name == "smr" and handle.read(12)[8:11] == b"AI\x02"
            if is_appimage:
                pending.replace(target.with_name("smr.AppImage"))
                shutil.copy2(Path(__file__).with_name("smr_launcher.sh"), pending)
                pending.chmod(0o755)
            pending.replace(target)
        print("[INSTALLED] " + str(target))


if __name__ == "__main__":
    prepare("--check" in sys.argv)
