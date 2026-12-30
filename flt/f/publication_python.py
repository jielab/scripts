"""Prepare a project-local plotting interpreter only if the selected Python needs it."""

# Check the executable and reference files used by each genetic method.
import os
import shutil
from pathlib import Path


def complete(prefix, suffixes):
    return all(path.is_file() and path.stat().st_size > 0
               for path in (Path(str(prefix) + suffix) for suffix in suffixes))


def smr_panels(env):
    panels = {"eQTLGen":"FLT_EQTLGEN", "Whole_Blood":"FLT_GTEX"}
    if env.get("FLT_BRAINMETA"):
        panels["BrainMeta_Cortex"] = "FLT_BRAINMETA"
    return panels


def inspect(env=None):
    env = os.environ if env is None else env
    issues = {}
    if not shutil.which(env["FLT_PLINK"]) or not complete(env["FLT_MR_LD_PREFIX"], (".bed", ".bim", ".fam")):
        issues["mr_ld"] = "PLINK 1.9 or complete GRCh37 EUR BED/BIM/FAM unavailable: " + env["FLT_MR_LD_PREFIX"]
    if not shutil.which(env["FLT_SMR"]):
        issues["smr"] = "SMR executable unavailable: " + env["FLT_SMR"]
    for tissue, key in smr_panels(env).items():
        if tissue == "BrainMeta_Cortex":
            from brain_panel import prefixes
            try:
                prefixes(env[key])
            except (OSError, ValueError) as error:
                issues[tissue] = str(error)
        elif not complete(env[key], (".besd", ".esi", ".epi")):
            issues[tissue] = f"Complete BESD/ESI/EPI unavailable: {env[key]}"
    hdl = Path(env.get("FLT_HDL_REF", str(Path(env["FLT_LDREF"])/"hdl/YGB_imputed_SVD_eigen99_extraction")))
    files = list(hdl.glob("*"))
    bims = [p for p in files if p.suffix == ".bim"]
    eigens = [p for p in files if "eigen" in p.name and p.suffix.lower() in {".rda", ".rdata"}]
    if not (bims and len(eigens) >= len(bims) and all(p.stat().st_size > 0 for p in bims + eigens)
            and any("_snp_counter" in p.name for p in files) and any("_snp_list" in p.name for p in files)):
        issues["hdl"] = f"HDL panel incomplete or absent: {hdl}"
    return issues


# Publication python
import json
import subprocess
import sys

PACKAGES = ("numpy", "pandas>=1.5", "openpyxl>=3.1", "matplotlib>=3.8", "scipy>=1.11",
            "packaging")
MRI_PACKAGES = ("nibabel>=5", "scikit-image>=0.21", "vtk>=9.2")
PROBE = """import numpy, pandas, openpyxl, matplotlib
from scipy.stats import false_discovery_control
from packaging.version import Version
assert Version(matplotlib.__version__) >= Version('3.8')
assert Version(openpyxl.__version__) >= Version('3.1')
"""

WORD_PACKAGES = ("lxml>=3.1",)
WORD_VENDOR = Path(__file__).resolve().parents[1] / "article/vendor/word"
WORD_PROBE = f"""
import sys
from importlib.util import find_spec
if find_spec("docx") is None:
    sys.path.insert(0, {str(WORD_VENDOR)!r})
from io import BytesIO
from docx import Document
from lxml import etree
Document().save(BytesIO())
"""

MRI_PROBE = "\nimport nibabel, vtk\nfrom skimage.measure import marching_cubes\n"


def interpreter(env=None):
    env = os.environ if env is None else env
    managed = Path(env["FLT_SOFTWARE_DIR"])/"resources/publication-python/bin/python"
    return str(managed) if managed.is_file() else env["FLT_PYTHON"]

STATUS_PROBE = r"""
import importlib.metadata as metadata
import json, sys
try:
    from packaging.requirements import Requirement
except ImportError:
    from pip._vendor.packaging.requirements import Requirement
missing = []
versions = {}
for text in json.loads(sys.argv[1]):
    req = Requirement(text)
    try:
        version = metadata.version(req.name)
    except metadata.PackageNotFoundError:
        version = None
    versions[req.name] = version
    if version is None or not req.specifier.contains(version):
        missing.append(text)
print(json.dumps({"missing": missing, "versions": versions}))
"""


def package_status(python, packages):
    result = subprocess.run([python, "-c", STATUS_PROBE, json.dumps(packages)],
                            capture_output=True, text=True)
    if result.returncode:
        raise RuntimeError("Cannot inspect Python dependencies:\n" + result.stderr.strip())
    return json.loads(result.stdout)


def verify(python, probe):
    result = subprocess.run([python, "-c", probe], capture_output=True, text=True)
    if result.returncode:
        raise RuntimeError("Python packages are present, but the import/API check failed. "
                           "No automatic reinstall was attempted. Check module/library paths:\n" +
                           result.stderr.strip())


def prepare(check=False, mri=False, analysis_only=False):
    python = interpreter()
    packages = PACKAGES + (MRI_PACKAGES if mri else ())
    probe = PROBE + (MRI_PROBE if mri else "")
    if not analysis_only:
        packages += WORD_PACKAGES
        probe = WORD_PROBE + probe
    # First use the real workflow environment, including existing shared Python
    # libraries. Distribution metadata alone cannot certify that imports work.
    test = subprocess.run([python, "-c", probe], capture_output=True, text=True)
    status = package_status(python, packages)
    if test.returncode == 0 and not status["missing"]:
        print("[REUSE] Python plotting dependencies: " + python, flush=True)
        return
    if not status["missing"]:
        verify(python, probe)
    if check:
        raise RuntimeError("Missing/incompatible Python requirements: " +
                           ", ".join(status["missing"]) + "\n" + test.stderr.strip())
    folder = (Path(os.environ["FLT_SOFTWARE_DIR"]) / "resources") / "publication-python"
    if not (folder / "bin/python").is_file():
        subprocess.run([os.environ["FLT_PYTHON"], "-m", "venv", "--system-site-packages", str(folder)],check=True)
    python = str(folder / "bin/python")
    # Recheck after selecting/creating the overlay. Never pass the whole package
    # list to pip when only one dependency is absent.
    missing = package_status(python, packages)["missing"]
    if missing:
        print("[INSTALL] Python requirements: " + ", ".join(missing), flush=True)
        subprocess.run([python, "-m", "pip", "install", *missing], check=True)
    if package_status(python, packages)["missing"]:
        raise RuntimeError("Python requirements remain unsatisfied after installation")
    verify(python, probe)


if __name__ == "__main__":
    prepare("--check" in sys.argv, "--mri" in sys.argv, "--analysis-only" in sys.argv)
