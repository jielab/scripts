#!/usr/bin/env python3
"""C1 scientific methods, execution policy, family rosters and cohort preparation."""
from __future__ import annotations

# Outputs
from pathlib import Path

def default_cohort_path(root, seed=2026):
    name = f"c1_outer_roster_seed{seed}.tsv"
    return Path(root)/"tmp/freeze"/name

def resolve_cohort_path(path):
    """Use the requested current path; no old-output relocation is performed."""
    return Path(path).expanduser()

def cohort_lock_path(path):
    path = resolve_cohort_path(path)
    return Path(str(path) + ".lock")


# C1 protocol
from file_lock import flock as shared_flock
# Resolve data roots through the shared 0os.sh table.
import sys as _paths_sys
from pathlib import Path as _PathsPath
_paths_root = next(p for p in _PathsPath(__file__).resolve().parents if (p / "0f" / "workflow_paths.py").is_file())
# Keep project modules (notably abm.py) ahead of shared helpers.
_paths_sys.path.append(str(_paths_root / "0f"))
from workflow_paths import configured_path



# Frozen family rosters and cohort preparation
import argparse, fcntl, hashlib, json, os, re, shutil, subprocess, tempfile
import numpy as np
import pandas as pd

RELEASE="LE8-current-only-20261128"
PRIMARY_SELECTOR = "risk_resid_error"
COVERAGES = (.2, .4, .5, .6, .8, 1.0)
SEED = 2026
PREDICTABILITY_TARGET_MODEL = "elasticnet_full"
DEFAULT_YGB_REL_FILE = os.getenv("LE8_YGB_REL_FILE", configured_path('DIR_YGB', 'rap/raw/ygb_rel.dat'))
from ygb_kinship import KINSHIP_PROTOCOL, GROUPING_SOURCE, validate_kinship_groups
COHORT_CACHE_ROOT = Path(os.getenv("LE8_COHORT_CACHE_ROOT", str(Path(os.getenv("TMPDIR", "/tmp")) / f"le8-cohort-{os.getuid()}")))
GROUPING_AUDIT_FIELDS = (
    "relatedness_source_file", "relatedness_source_sha256", "group_map_sha256",
    "pair_rows", "related_participant_N", "singleton_participant_N", "component_N",
    "largest_component_size", "grouping_unit", "grouping_source",
    "family_disjoint_outer_split", "family_disjoint_ABM_roles",
)


def grouping_audit(record):
    """Allowlist for public tables: never include IDs or component membership."""
    return {k: record[k] for k in GROUPING_AUDIT_FIELDS if k in record}


def _protocol_path(path):
    return Path(str(resolve_cohort_path(path)) + ".protocol.json")


def _validate_ids(values, context, unique=False):
    s = pd.Series(values, dtype="string")
    if s.empty or s.isna().any() or s.str.contains(r"\s|^$", regex=True).any():
        raise ValueError(f"Missing/invalid IDs in {context}")
    if unique and s.duplicated().any():
        raise ValueError(f"Duplicate eid in {context}")
    return s.astype(str)


def _assert_frozen_cohort(current_ids, frozen_ids):
    """Preserve the exact participant roster and frozen roles."""
    current = set(_validate_ids(current_ids, "current all.rds", unique=True))
    frozen = set(_validate_ids(frozen_ids, "frozen protocol", unique=True))
    added, removed = current - frozen, frozen - current
    if added or removed:
        raise RuntimeError("Frozen protocol cohort changed: "
                           f"added={len(added)}, removed={len(removed)}; "
                           "review the input cohort explicitly; the frozen split was not modified")
    return dict(current_N=len(current), frozen_N=len(frozen))


def _cohort_projection(allrds, expected_sha, r_bin, group_col=""):
    """Cache only IDs/group columns, bound to exact file bytes; avoid repeated large RDS loads."""
    key = hashlib.sha256(json.dumps([1, str(allrds.resolve()), expected_sha, group_col]).encode()).hexdigest()
    root = COHORT_CACHE_ROOT
    root.mkdir(parents=True, exist_ok=True, mode=0o700)
    target, meta = root / f"{key}.tsv", root / f"{key}.json"
    with open(root / f"{key}.lock", "a") as lock:
        shared_flock(lock, fcntl.LOCK_EX)
        try:
            record = json.loads(meta.read_text())
            valid = record == dict(source_sha256=expected_sha, group_col=group_col, projection_sha256=sha(target))
        except (OSError, ValueError):
            valid = False
        if not valid:
            with tempfile.TemporaryDirectory(dir=root) as td:
                staged = Path(td) / "cohort.tsv"
                _rds_export(allrds, staged, r_bin, group_col)
                if sha(allrds) != expected_sha:
                    raise RuntimeError("Phenotype source changed during cohort validation")
                staged.chmod(0o600)
                record = dict(source_sha256=expected_sha, group_col=group_col, projection_sha256=sha(staged))
                staged_meta = Path(td) / "cohort.json"
                staged_meta.write_text(json.dumps(record) + "\n")
                staged_meta.chmod(0o600)
                os.replace(staged, target)
                os.replace(staged_meta, meta)
        data = pd.read_csv(target, sep="\t", dtype=str)
        expected = ["eid", "group"] if group_col else ["eid"]
        if list(data) != expected:
            raise RuntimeError("Invalid cohort projection columns")
        _validate_ids(data.eid, "current all.rds", unique=True)
        return data


def _report_cohort_reuse(kind, audit):
    print(f"[LE8] SKIP {kind}: updated all.rds verified; current_N={audit['current_N']}; "
          f"frozen_N={audit['frozen_N']}; "
          "original family groups and outer roles retained", flush=True)


def kinship_record(group_file, *, ygb_phe=None, r_bin=None):
    """Recognize generated maps even when supplied explicitly with --group-file."""
    if not group_file:
        return {}
    meta = _protocol_path(group_file)
    if not meta.is_file():
        if Path(group_file).name == "ygb_kinship_groups.tsv":
            raise RuntimeError("Kinship group map protocol sidecar is missing")
        return {}
    record = json.loads(meta.read_text())
    if "kinship_protocol" not in record:
        if Path(group_file).name == "ygb_kinship_groups.tsv":
            raise RuntimeError("Kinship group map protocol marker is missing")
        return {}
    if r_bin is None:
        r_bin = os.environ.get("LE8_RSCRIPT") or os.environ.get("R_BIN")
        if not r_bin:
            launcher = Path(__file__).resolve().parents[2] / "0f/0os.sh"
            r_bin = str(launcher) if launcher.is_file() else "Rscript"
    return validate_kinship_groups(group_file, ygb_phe=ygb_phe, r_bin=r_bin)


def _kinship_audit(record):
    if not record:
        return {}
    return dict(relatedness_source_file=record["source_file"], relatedness_source_sha256=record["source_sha256"],
                group_map_sha256=record["group_map_sha256"], pair_rows=record["pair_rows"],
                related_participant_N=record["all_rds_related_N"], singleton_participant_N=record["all_rds_singleton_N"],
                component_N=record["component_N"], largest_component_size=record["largest_analysis_component_size"],
                grouping_unit="family", grouping_source=GROUPING_SOURCE)


def validate_seed(seed):
    if int(seed) != SEED or float(seed) != SEED:
        raise ValueError("C1 LOCKPAPER fixes the analysis seed at 2026; "
                         "do not change the outer split after inspecting prior results.")


def eid_hash(ids):
    """Language-independent SHA256 of sorted unique IDs, one per line."""
    return hashlib.sha256("".join(x + "\n" for x in sorted(set(map(str, ids)))).encode()).hexdigest()


def roster_record(path):
    path = resolve_cohort_path(path)
    meta = path.with_suffix(path.suffix + ".protocol.json")
    record = json.loads(meta.read_text())
    validate_seed(record.get("seed", -1))
    if record.get("release") != RELEASE or record.get("roster_sha256") != sha(path):
        raise RuntimeError("Frozen outer roster integrity/protocol mismatch: " + str(path))
    if record.get("group_file") and record.get("group_file_sha256") != sha(record["group_file"]):
        raise RuntimeError("Frozen outer roster group-file SHA256 mismatch")
    if record.get("relatedness_source_file"):
        current = kinship_record(record["group_file"])
        if not current or any(record.get(k) != v for k, v in _kinship_audit(current).items()):
            raise RuntimeError("Frozen outer roster kinship protocol mismatch")
    return record


def sha(path, block=1<<20):
    path = resolve_cohort_path(path)
    h=hashlib.sha256()
    with open(path,"rb") as f:
        for b in iter(lambda:f.read(block),b""): h.update(b)
    return h.hexdigest()

def stable_hash(x,seed):
    return int.from_bytes(hashlib.sha256(f"{seed}:{x}".encode()).digest()[:8],"big")

def _rds_export(rds,out,r_bin,group_col=""):
    code = r'''
args<-commandArgs(trailingOnly=TRUE)
x<-readRDS(args[1])
if(!is.data.frame(x)||!"eid"%in%names(x))stop("all.rds must be a data.frame with eid")
g<-args[3]
z<-data.frame(eid=as.character(x$eid),stringsAsFactors=FALSE)
if(nzchar(g)){
 if(!g%in%names(x))stop("Group column missing: ",g)
 z$group<-as.character(x[[g]])
}
data.table::fwrite(z,args[2],sep="\t",quote=FALSE,na="NA")
'''
    subprocess.run([r_bin,"--vanilla","-e",code,str(rds),str(out),group_col],check=True)

def _read_group_file(path,r_bin):
    path=resolve_cohort_path(path)
    if path.suffix.lower()==".rds":
        with tempfile.TemporaryDirectory() as td:
            out=Path(td)/"group.tsv"
            code = r'''
args<-commandArgs(trailingOnly=TRUE)
x<-readRDS(args[1]);if(!is.data.frame(x))stop("group RDS must be data.frame")
if(!all(c("eid","group")%in%names(x)))stop("group file requires eid,group")
data.table::fwrite(data.frame(eid=as.character(x$eid),group=as.character(x$group)),
                   args[2],sep="\t",quote=FALSE,na="NA")
'''
            subprocess.run([r_bin,"--vanilla","-e",code,str(path),str(out)],check=True)
            return pd.read_csv(out,sep="\t",dtype=str)
    text_path = path.with_suffix("") if path.suffix.lower() == ".gz" else path
    sep="\t" if text_path.suffix.lower() in {".tsv",".txt"} else ","
    return pd.read_csv(path,sep=sep,dtype=str)

def ensure_roster(*,ygb_phe,output,seed=2026,test_fraction=.20,group_file="",group_col="",r_bin=str(Path(__file__).resolve().parents[2] / "0f/0os.sh"),force=False):
    validate_seed(seed)
    output = resolve_cohort_path(output)
    group_file = str(resolve_cohort_path(group_file)) if group_file else ""
    output.parent.mkdir(parents=True, exist_ok=True)
    lock_path = cohort_lock_path(output)
    lock_path.parent.mkdir(parents=True, exist_ok=True)
    with open(lock_path, "a") as lock:
        shared_flock(lock, fcntl.LOCK_EX)
        return _ensure_roster(ygb_phe=ygb_phe, output=output, seed=seed,
                              test_fraction=test_fraction, group_file=group_file,
                              group_col=group_col, r_bin=r_bin, force=force)


def _ensure_roster(*,ygb_phe,output,seed,test_fraction,group_file,group_col,r_bin,force):
    if test_fraction != .20:
        raise ValueError("C1 LOCKPAPER fixes the outer test fraction at 0.20")
    ygb_phe=Path(ygb_phe); output=Path(output)
    allrds=ygb_phe/"Rdata"/"all.rds"
    if not allrds.is_file(): raise FileNotFoundError(allrds)
    kin = kinship_record(group_file, ygb_phe=ygb_phe, r_bin=r_bin)
    meta=output.with_suffix(output.suffix+".protocol.json")
    requested=dict(release=RELEASE,seed=int(seed),test_fraction=float(test_fraction),
                   source=str(allrds.resolve()),source_sha256=sha(allrds),
                   group_file=str(Path(group_file).resolve()) if group_file else "",
                   group_file_sha256=sha(group_file) if group_file else "",
                   group_col=str(group_col or ""))
    requested.update(_kinship_audit(kin))
    # --replace (model fitting) and --force must never rerandomize a frozen roster.
    if force and (output.exists() or meta.exists()):
        raise RuntimeError("Frozen outer roster cannot be overwritten; use a separate analysis root for another study")
    if output.exists() != meta.exists() and not force:
        raise RuntimeError("Frozen outer roster or its protocol sidecar is missing")
    if output.is_file() and meta.is_file() and not force:
        old=roster_record(output)
        if not re.fullmatch(r"[0-9a-f]{64}", str(old.get("source_sha256", ""))):
            raise RuntimeError("Frozen outer roster is missing its original source SHA256")
        for k,v in requested.items():
            if k == "group_file" and old.get(k) and v and resolve_cohort_path(old[k]).resolve() == Path(v).resolve():
                continue
            if k != "source_sha256" and old.get(k)!=v:
                raise RuntimeError(f"Frozen outer roster protocol mismatch for {k}; review protocol inputs explicitly")
        if old.get("source_sha256") != requested["source_sha256"]:
            # A phenotype-defined group needs an independently frozen map to
            # prove that its memberships have not changed with all.rds.
            if group_col and not group_file:
                raise RuntimeError("Changed all.rds with a phenotype group column requires explicit grouping review")
            current = _cohort_projection(allrds, requested["source_sha256"], r_bin, group_col)
            frozen = pd.read_csv(output, sep="\t", dtype=str)
            audit = _assert_frozen_cohort(current.eid, frozen.eid)
            if group_col:
                groups = _read_group_file(group_file, r_bin)
                supplied = current.eid.map(groups.set_index("eid").group)
                if current.group.isna().any() or not current.group.eq(supplied).all():
                    raise RuntimeError("Phenotype family definitions changed from the frozen group map")
        if group_file:
            _assert_outer_groups(output, _read_group_file(group_file, r_bin))
        if sha(allrds) != requested["source_sha256"] or (group_file and sha(group_file) != requested["group_file_sha256"]):
            raise RuntimeError("Frozen roster source changed during validation")
        if old.get("source_sha256") != requested["source_sha256"]:
            _report_cohort_reuse("outer roster", audit)
        return output
    output.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as td:
        td=Path(td); ph=td/"phenotype.tsv"
        _rds_export(allrds,ph,r_bin,group_col)
        d=pd.read_csv(ph,sep="\t",dtype=str)
        if d.eid.isna().any() or d.eid.duplicated().any() or d.eid.str.strip().eq("").any(): raise ValueError("Invalid/duplicate eid in all.rds")
        if group_file:
            g=_read_group_file(group_file,r_bin)
            if not {"eid","group"}<=set(g): raise ValueError("Group file requires eid,group")
            if g.eid.isna().any() or g.eid.duplicated().any() or g.group.isna().any(): raise ValueError("Invalid group file")
            if "group" in d:
                supplied=d.eid.map(g.set_index("eid").group)
                if not d.group.eq(supplied).all(): raise ValueError("Conflicting family definitions in file and phenotype column")
                d=d.drop(columns="group")
            d=d.merge(g[["eid","group"]],on="eid",how="left",validate="one_to_one")
            if d.group.isna().any(): raise ValueError("Group file does not cover all phenotype IDs")
        elif "group" not in d:
            d["group"]=d.eid
        if d.group.isna().any() or d.group.astype(str).str.strip().eq("").any(): raise ValueError("Incomplete group mapping")
        groups=sorted(d.group.astype(str).unique(),key=lambda x:(stable_hash(x,seed),x))
        if len(groups)<2: raise ValueError("At least two independent groups are required")
        ntest=max(1,min(len(groups)-1,round(len(groups)*test_fraction)))
        test=set(groups[:ntest])
        d["role"]=d.group.astype(str).map(lambda g:"test" if g in test else "training")
        if d.groupby("group").role.nunique().max()!=1: raise AssertionError("Family crosses outer roles")
        outtmp=td/"outer.tsv"; d.sort_values("eid")[["eid","role"]].to_csv(outtmp,sep="\t",index=False); os.replace(outtmp,output)
    record={**requested,"N":int(len(d)),"groups":int(d.group.nunique()),
            "test_N":int((d.role=="test").sum()),"training_N":int((d.role=="training").sum()),
            "test_groups":int(len(test)),"roster_sha256":sha(output),
            "group_definition":group_col or ("external eid,group mapping" if group_file else "individual ID; family mapping unavailable"),
            "grouping_unit":"family" if group_file or group_col else "individual_unverified",
            "grouping_source":GROUPING_SOURCE if kin else (group_col or ("supplied eid,group mapping" if group_file else "individual IDs; kinship unverified")),
            "family_disjoint_outer_split":bool(group_file or group_col),
            "independent_family_support_verified":bool(group_file or group_col),
            "test_eid_hash":eid_hash(d.loc[d.role=="test","eid"]),
            "rule":"sort groups by SHA256(seed:group); exact prespecified group count assigned to test; outcome/omics blind"}
    tmp=Path(str(meta)+".tmp");tmp.write_text(json.dumps(record,indent=2),encoding="utf-8");os.replace(tmp,meta)
    return output


def _assert_outer_groups(roster, groups):
    d = pd.read_csv(roster, sep="\t", dtype=str)
    _validate_ids(d.eid, "outer roster", unique=True)
    _validate_ids(groups.eid, "group map", unique=True)
    if groups.group.isna().any() or groups.group.astype(str).str.strip().eq("").any():
        raise ValueError("Incomplete group mapping")
    if set(d.eid) - set(groups.eid) or set(d.role) != {"training", "test"}:
        raise ValueError("Invalid/incomplete outer roster")
    d = d.merge(groups[["eid", "group"]], on="eid", validate="one_to_one")
    if not d.groupby("group").role.nunique().eq(1).all():
        raise ValueError("Kinship component crosses outer roles")
