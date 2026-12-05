"""Resumable software downloads; analysis inputs are supplied separately."""
import hashlib
import os
import subprocess
import time
from pathlib import Path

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

