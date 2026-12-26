"""Install missing FLT executables only; never fetch analysis reference data."""
import os
from pathlib import Path
import shutil
import sys
import tempfile
import zipfile


TOOLS = {
    "FLT_PLINK": ("plink", "plink.zip", "https://s3.amazonaws.com/plink1-assets/plink_linux_x86_64_20241022.zip"),
    "FLT_MAGMA": ("magma", "magma.zip", "https://vu.data.surfsara.nl/index.php/s/lxDgt2dNdNr6DYt/download"),
    "FLT_SMR": ("smr", "smr-1.4.3-linux-x86_64.zip", "https://yanglab.westlake.edu.cn/software/smr/download/smr-1.4.3-linux-x86_64.zip"),
}
import hashlib
import subprocess
import time


# Resumable software downloads; analysis inputs are supplied separately.
def fetch(folder,name,url):
    target = folder/name
    if target.is_file() and target.stat().st_size:
        return target
    urls = [url]
    if url.startswith("https://download.gcc.rug.nl/"):
        urls.append(url.replace("download.gcc.rug.nl","molgenis26.gcc.rug.nl"))
    if url.startswith("https://vu.data.surfsara.nl/"):
        urls.append(url.replace("vu.data.surfsara.nl","vu.data.surf.nl"))
    if url.startswith("https://www.dropbox.com/s/"):
        urls.append(url.replace("www.dropbox.com","dl.dropboxusercontent.com"))
    attempts = int(os.getenv("FLT_DOWNLOAD_ATTEMPTS", "3"))
    speed_time = int(os.getenv("FLT_DOWNLOAD_SPEED_TIME", "300"))
    speed_limit = int(os.getenv("FLT_DOWNLOAD_SPEED_LIMIT", "1"))
    if attempts < 1 or speed_time < 0 or speed_limit < 0:
        raise ValueError("Invalid FLT_DOWNLOAD_ATTEMPTS/SPEED_TIME/SPEED_LIMIT")
    errors = []
    for source in urls:
        # Keep interrupted downloads across runs, but never join bytes from
        # different mirrors. Mutable 'latest' releases must start fresh.
        key = hashlib.sha256(source.encode()).hexdigest()[:12]
        part = folder / (name + "." + key + ".part")
        resumable = "/latest/" not in source
        for attempt in range(1, attempts + 1):
            command = ["curl", "-fLsS", "--connect-timeout", "25"]
            if speed_time and speed_limit:
                command += ["--speed-limit", str(speed_limit), "--speed-time", str(speed_time)]
            if resumable and part.is_file() and part.stat().st_size:
                command += ["--continue-at", "-"]
            print(f"[DOWNLOAD] {name} attempt {attempt}/{attempts}; partial: {part}", flush=True)
            status = subprocess.run(command + ["-o", str(part), source])
            if status.returncode:
                errors.append(f"{source}: curl exit {status.returncode}")
                # curl cannot resume if the server ignores/rejects ranges.
                if status.returncode == 33:
                    part.unlink(missing_ok=True)
                if attempt < attempts:
                    time.sleep(2)
                continue
            with part.open("rb") as f:
                header = f.read(100).lstrip().lower()
            if header and not header.startswith((b"<html",b"<!doctype")):
                part.replace(target)
                return target
            errors.append(f"{source}: empty or HTML response")
            part.unlink(missing_ok=True)
    raise RuntimeError(f"Software download failed for {name}: {'; '.join(errors)}. "
                       f"Partial downloads are retained in {folder}; rerun ./install.sh run to resume. "
                       "Set FLT_DOWNLOAD_SPEED_TIME=0 to disable the low-speed timeout, "
                       f"or copy the complete software archive to {target} from a network-enabled machine.")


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
        # Only the MAGMA distribution is shipped under files/flt.
        archive = (Path(os.environ["FLT_RESOURCE_DIR"]) if key == "FLT_MAGMA" else cache)/archive_name
        if not archive.is_file() or not archive.stat().st_size:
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
