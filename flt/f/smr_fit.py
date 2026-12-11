"""Reuse identical tissue-by-GWAS SMR fits across pairs and preserve their QC logs."""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

OPTIONS = ("--cis-wind", "2000", "--peqtl-smr", "5e-8", "--heidi-max-m", "20",
           "--diff-freq", "0.20", "--diff-freq-prop", "0.05")
QC = re.compile(r"the analysis stopped because more than .* of the SNPs were removed by the allele frequency difference check", re.I)

def identity(path):
    path = Path(path).resolve(strict=True)
    stat = path.stat()
    return [str(path), stat.st_size, stat.st_mtime_ns]

def link(source, destination):
    stage = destination.with_name(destination.name + ".link")
    stage.unlink(missing_ok=True)
    stage.symlink_to(source.resolve())
    stage.replace(destination)

def fit(args):
    binary = Path(shutil.which(os.environ["FLT_SMR"]) or os.environ["FLT_SMR"])
    refs = [Path(str(args.reference) + s) for s in (".besd", ".esi", ".epi")]
    ld = os.environ["FLT_MR_LD_PREFIX"]
    refs.extend(Path(ld + s) for s in (".bed", ".bim", ".fam"))
    appimage = binary.resolve().parent / "smr.AppImage"
    inputs = [binary, args.gwas, *refs]
    if appimage.is_file(): inputs.append(appimage)
    signature = [list(OPTIONS), [identity(p) for p in inputs], "fit-v1"]
    key = hashlib.sha256(json.dumps(signature).encode()).hexdigest()
    folder = Path(os.environ["FLT_CACHE"]) / "smr-fits" / key
    folder.mkdir(parents=True, exist_ok=True)
    with (folder / "fit.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        receipt = folder / "status.json"
        state = json.loads(receipt.read_text()) if receipt.exists() else {}
        cached = ((folder / "smr.log").is_file() and
                  (state.get("status") == "frequency_QC_failed" or
                   (state.get("status") == "completed" and (folder/"fit.smr").is_file()
                    and (folder/"fit.smr").stat().st_size == state.get("bytes"))))
        if not cached:
            with tempfile.TemporaryDirectory(dir=folder) as tmp:
                stage = Path(tmp)
                command = [str(binary), "--bfile", ld, "--gwas-summary", str(args.gwas),
                           "--beqtl-summary", str(args.reference), "--out", str(stage / "fit"),
                           *OPTIONS, "--thread-num", os.environ["WORKFLOW_CORES"]]
                with (stage / "smr.log").open("w") as log:
                    ret = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT).returncode
                with (stage / "smr.log").open(errors="replace") as log:
                    failed_qc = any(QC.search(line) for line in log)
                smr = stage / "fit.smr"
                if failed_qc: status = "frequency_QC_failed"
                elif ret or not smr.is_file() or not smr.stat().st_size:
                    shutil.copyfile(stage / "smr.log", args.log)
                    raise RuntimeError(f"SMR returned {ret} without a valid fit; see {args.log}")
                else: status = "completed"
                size = smr.stat().st_size if status == "completed" else None
                outputs = []
                for p in stage.iterdir():
                    if p.is_file():
                        outputs.append(p.name)
                        p.replace(folder / p.name)
                state = dict(status=status, bytes=size, inputs=signature, files=outputs)
                tmp_receipt = receipt.with_suffix(".part")
                tmp_receipt.write_text(json.dumps(state))
                tmp_receipt.replace(receipt)
        shutil.copyfile(folder / "smr.log", args.log)
        for item in state["files"]:
            if item.startswith("fit.") and (item != "fit.smr" or state["status"] == "completed"):
                link(folder / item, Path(str(args.output) + item[len("fit"):]))
        return 42 if state["status"] == "frequency_QC_failed" else 0

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "gwas", "output", "log"):
        p.add_argument("--" + name, type=Path, required=True)
    raise SystemExit(fit(p.parse_args()))
