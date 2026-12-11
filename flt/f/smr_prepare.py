"""Prepare each GWAS once, with a locked, source-keyed cache shared by pairs."""
import fcntl
import hashlib
import json
import os
from pathlib import Path
import subprocess


def main():
    env = dict(os.environ)
    code = Path(env["FLT_CODE"])
    script = code / "s4_1_reform_smr.R"
    cache = Path(env["FLT_CACHE"]) / "smr-formatted"
    destination = Path(env["FLT_SMR_INPUT"])
    for group, trait in (("flt", env["FLT_PAIR_FLT"]), ("brain", env["FLT_PAIR_BRAIN"])):
        key_env = "FLT_EXPOSURE_COMMON" if group == "flt" else "FLT_OUTCOME_COMMON"
        root = Path(env.get(key_env, str(Path(env["FLT_GWAS"]) / ("main" if group == "brain" else group) / "common")))
        source = root / trait / "gwas" / (trait + ".gz")
        stat = source.stat()
        identity = [str(source.resolve()), stat.st_size, stat.st_mtime_ns,
                    hashlib.sha256(script.read_bytes()).hexdigest(),
                    hashlib.sha256((code / "runtime.R").read_bytes()).hexdigest()]
        key = hashlib.sha256(json.dumps(identity).encode()).hexdigest()
        folder = cache / key
        folder.mkdir(parents=True, exist_ok=True)
        result = folder / (trait + ".ma")
        receipt = folder / "complete.json"
        with (folder / "prepare.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            ready = (result.is_file() and receipt.is_file()
                     and json.loads(receipt.read_text()).get("bytes") == result.stat().st_size)
            if not ready:
                child = dict(env, FLT_SMR_INPUT=str(folder), FLT_SMR_ONLY_TRAIT=trait)
                launcher = env["FLT_RSCRIPT"]
                argv = ["bash", launcher] if launcher.endswith(".sh") else [launcher]
                subprocess.run(argv + ["--vanilla", str(script)], env=child, check=True)
                if not result.is_file() or not result.stat().st_size:
                    raise RuntimeError(f"Missing formatted GWAS: {result}")
                with result.open() as handle:
                    if handle.readline().strip().split("\t") != ["SNP", "A1", "A2", "freq", "b", "se", "p", "n"]:
                        raise RuntimeError(f"Invalid formatted GWAS header: {result}")
                marker = receipt.with_suffix(".new")
                marker.write_text(json.dumps(dict(bytes=result.stat().st_size, source=identity)))
                marker.replace(receipt)
        destination.mkdir(parents=True, exist_ok=True)
        link = destination / (trait + ".ma")
        temporary = destination / (trait + ".ma.link")
        temporary.unlink(missing_ok=True)
        temporary.symlink_to(result)
        temporary.replace(link)
        print(f"[SMR INPUT] {trait}: {result}", flush=True)


if __name__ == "__main__":
    main()
