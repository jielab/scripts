"""Bind workers, resume and reports to one FLT analysis and disease dictionary."""
import csv
import hashlib
import json
import re
import shutil
from pathlib import Path
from gwas_files import candidates, resolve_gwas

CONTRACT = "flt-icd-panel-6"


def compatible_contract(version, design):
    # Pure GWAS runs have no participant ICD-10 inputs.
    return version == CONTRACT or (design == "gwas" and version in {"flt-icd44-4", "flt-icd-panel-5"})


def prepared_tab(ygb, name):
    path = Path(ygb)/"rap"/(name+".tab.gz")
    if name == "xx.life" and not path.is_file():
        previous = path.with_name("cmd_anthropometry_lifestyle.tab.gz")
        if previous.is_file():
            return previous
    return path


# Labels in the statistical models differ from the release IDs on disk.
RELEASE = {"Cog": "eduYcog", "NonCog": "eduNcog"}


def component_paths(env):
    root = Path(env.get("FLT_OUTCOME_COMMON") or Path(env["FLT_GWAS"])/"main/common")
    return {label: resolve_gwas(root, name, required=False) for label, name in RELEASE.items()}


def selected_components(env):
    paths = component_paths(env)
    missing = [p for p in paths.values() if not p.is_file()]
    if missing:
        if len(missing) == 1 or env.get("FLT_REQUIRE_COMPONENTS") == "1":
            searched = [" or ".join(map(str, candidates(p.parents[2], p.parent.parent.name))) for p in missing]
            raise FileNotFoundError("Missing education component GWAS: " + ", ".join(searched))
        return {}
    if paths["Cog"].samefile(paths["NonCog"]):
        raise ValueError("eduYcog and eduNcog resolve to the same file")
    return paths


def signature(paths):
    result = {}
    for label, path in paths.items():
        stat = path.stat()
        result[label] = dict(release_id=RELEASE[label], path=str(path.resolve()),
                             size=stat.st_size, mtime_ns=stat.st_mtime_ns)
    return result


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def check_panel(env, registry):
    p=Path(env["FLT_YGB"])/"common/icd10.lst"
    with p.open(encoding="utf-8-sig") as f:
        rows=[row for row in csv.reader(f,delimiter="\t",quoting=csv.QUOTE_NONE) if row]
    if not rows or any(len(r) not in (2,3) or not r[0].strip() or re.search(r"\s", r[0]) or not re.fullmatch("[a-z][a-z0-9_]*",r[1]) for r in rows):
        raise ValueError(f"Malformed ICD-10 table: {p}")
    names={r[1] for r in rows}
    if len(rows)!=len(names) or any(x.endswith("_clinical") or x in {"depress","depression","stroke_i_raw","acd","sle2"} for x in names):
        raise ValueError(f"Duplicate or retired ICD-10 endpoint: {p}")
    missing=({r["cohort"] for r in registry if r["cohort"]} | {"dementia","epilepsy","ckd","dm"})-names
    if missing:raise ValueError("Unknown cohort endpoints: "+", ".join(sorted(missing)))
    return p

def record(env, registry):
    root=Path(env["FLT_OUT"])
    design=root/"design"
    info=dict(contract=CONTRACT,run=root.name,generation=env.get("FLT_RUN_ID"),panel=env.get("FLT_PANEL"),design=env["FLT_DESIGN"],
              instrument_selection="GCTA-COJO + PLINK" if env.get("FLT_GCTA") else "PLINK",
              outcomes=[x["id"] for x in registry])
    if "edu" in info["outcomes"]:
        info["components"] = signature(selected_components(env))
        (design/"education-components.json").write_text(json.dumps(info["components"],indent=2)+"\n")
    if env["FLT_DESIGN"]=="integrated":
        p=check_panel(env,registry)
        shutil.copyfile(p,design/"icd10.lst")
        info.update(icd10_sha256=sha(design/"icd10.lst"),icd10_input=str(p.absolute()))
    info["outcomes_sha256"]=sha(design/"outcomes.tsv")
    (design/"provenance.json").write_text(json.dumps(info,indent=2)+"\n")
    env["FLT_RUN_CONTRACT"]=CONTRACT

def verify(root, complete=False, current=True):
    root=Path(root)
    p=root/"design/provenance.json"
    if not p.is_file():raise ValueError("No current FLT provenance. Start ./flt.sh run")
    info=json.loads(p.read_text())
    if not compatible_contract(info.get("contract"),info.get("design")) or info.get("run")!=root.name or sha(root/"design/outcomes.tsv")!=info["outcomes_sha256"]:
        raise ValueError("FLT run or metadata mismatch")
    if info["design"]=="integrated":
        digest=info["icd10_sha256"]
        if digest!=sha(root/"design/icd10.lst") or (current and digest!=sha(info["icd10_input"])):
            raise ValueError("ICD-10 definitions changed. Start a fresh FLT run.")
    if complete:
        doc=json.loads((root/"complete.json").read_text())
        if doc.get("run")!=root.name or doc.get("contract")!=info["contract"] or doc.get("manifest_sha256")!=sha(p):
            raise ValueError("Mismatched or obsolete completion receipt")
        for rel, digest in doc["outputs"].items():
            if sha(root/rel)!=digest:raise ValueError(f"Output changed after completion: {rel}")
    return info

def receipt(root):
    info=verify(root)
    # Include all analysis tables used by the article. Do not reread the full GWAS scans.
    tables={}
    for p in root.rglob("*"):
        if p.suffix not in (".tsv",".csv",".txt",".json") or not p.is_file():continue
        rel=p.relative_to(root).as_posix()
        if rel=="complete.json" or p.stat().st_size>32*(1<<20):continue
        if p.is_symlink() and not p.resolve().is_relative_to(root.resolve()):continue
        tables[rel]=sha(p)
    return dict(run=root.name,contract=info["contract"],manifest_sha256=sha(root/"design/provenance.json"),outputs=tables)
