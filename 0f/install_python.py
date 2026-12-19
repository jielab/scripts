"""Install only unsatisfied PEP 508 requirements in the selected interpreter.

No pip/network operation occurs if everything is present or --check is used.
Direct URL requirements must have matching pip provenance; a package name alone
does not prove that the requested pinned source is installed.
"""
import argparse
import importlib.metadata as metadata
import json
from pathlib import Path
import subprocess
import sys

try:
    from packaging.requirements import Requirement
except ImportError:
    from pip._vendor.packaging.requirements import Requirement


def satisfied(text):
    req = Requirement(text)
    if req.marker and not req.marker.evaluate():
        return True
    if req.extras:
        raise ValueError("Extras need a project-specific dependency check: " + text)
    try:
        dist = metadata.distribution(req.name)
    except metadata.PackageNotFoundError:
        return False
    if not req.specifier.contains(dist.version):
        return False
    if req.url:
        direct = json.loads(dist.read_text("direct_url.json") or "{}")
        return direct.get("url") == req.url
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("-r", "--requirement", action="append", default=[])
    parser.add_argument("--extra-index-url")
    parser.add_argument("requirements", nargs="*")
    args = parser.parse_args()
    requirements = list(args.requirements)
    for name in args.requirement:
        content = sys.stdin.read() if name == "-" else Path(name).read_text()
        requirements.extend(line.strip() for line in content.splitlines()
                            if line.strip() and not line.lstrip().startswith("#"))
    missing = [req for req in requirements if not satisfied(req)]
    if not missing:
        print("[REUSE] Python requirements satisfied: " + sys.executable)
        return 0
    print("[MISSING] " + ", ".join(missing), flush=True)
    if args.check:
        return 1
    command = [sys.executable, "-m", "pip", "install"]
    if args.extra_index_url:
        command.extend(["--extra-index-url", args.extra_index_url])
    subprocess.run(command + missing, check=True)
    remaining = [req for req in requirements if not satisfied(req)]
    if remaining:
        raise RuntimeError("Requirements remain unsatisfied: " + ", ".join(remaining))
    return 0


if __name__ == "__main__":
    sys.exit(main())
