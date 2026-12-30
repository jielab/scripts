"""Choose the scientific interpreter before freezing an LSF job plan."""
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys


def hpc_python(explicit=None):
    inherited = os.environ.get("ALLELE_PYTHON", "")
    # /bin and /usr/bin can differ between the login node and compute nodes.
    # A command-line selection and a site-specific environment remain available.
    generic = re.fullmatch(r"(?:(?:/usr)?/bin/)?python(?:[23](?:\.\d+)?)?", inherited)
    if explicit:
        requested = explicit
    elif inherited and not generic:
        requested = inherited
    else:
        requested = str(Path(os.environ["DIR_WORK"]) / ".conda/envs/allele3-evolution/bin/python")

    executable = shutil.which(os.path.expanduser(requested))
    if not executable:
        raise ValueError(f"Scientific Python is missing or not executable: {requested}. "
                         "Use --python with the path of the shared scientific environment.")
    # Keep the environment's bin path even when its interpreter is a symlink.
    executable = os.path.abspath(executable)
    try:
        probe = subprocess.run(
            [executable, "-c", "import sys; print(sys.version.split()[0]); sys.exit(sys.version_info[0] != 3)"],
            capture_output=True, text=True, timeout=15, check=True,
        )
    except (OSError, subprocess.SubprocessError) as exc:
        raise ValueError(f"Cannot start scientific Python 3 at {executable}: {exc}") from exc
    print(f"[allele3] Scientific Python: {executable} ({probe.stdout.strip()})", file=sys.stderr, flush=True)
    return executable


if __name__ == "__main__":
    try:
        print(hpc_python(sys.argv[1] if len(sys.argv) > 1 else None))
    except ValueError as exc:
        sys.exit(str(exc))
