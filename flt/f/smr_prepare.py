"""Prepare each GWAS once, with a locked, source-keyed cache shared by pairs."""

# Smr prepare
import fcntl
import hashlib
import json
import os
from pathlib import Path
import subprocess
from gwas_files import resolve_gwas


def main():
    env = dict(os.environ)
    code = Path(env["FLT_CODE"])
    script = code / "s4_1_reform_smr.R"
    cache = Path(env["FLT_CACHE"]) / "smr-formatted"
    destination = Path(env["FLT_SMR_INPUT"])
    for group, trait in (("flt", env["FLT_PAIR_FLT"]), ("brain", env["FLT_PAIR_BRAIN"])):
        key_env = "FLT_EXPOSURE_COMMON" if group == "flt" else "FLT_OUTCOME_COMMON"
        root = Path(env.get(key_env, str(Path(env["FLT_GWAS"]) / ("main" if group == "brain" else group) / "common")))
        source = resolve_gwas(root, trait)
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
                argv = ["bash", str(code / "r_runtime.sh")]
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


# Collect same-tissue, same-probe SMR evidence and retain all tested probes.
import csv
import math
import sys

FIELDS = ("Tissue", "Gene_id", "Gene", "probeID")
EFFECT_FIELDS = ("topSNP","topSNP_chr","topSNP_bp","A1","A2","Freq","b_GWAS","se_GWAS","b_eQTL","se_eQTL","b_SMR","se_SMR","p_SMR","p_HEIDI","nsnp_HEIDI","p_Bonferroni")


def pvalue(text):
    try:
        value = float(text)
    except (ValueError, TypeError):
        return None
    return value if math.isfinite(value) and 0 <= value <= 1 else None


def read_results(path):
    with path.open() as source:
        header = source.readline().split()
        missing = {"probeID", "Gene", "p_SMR", "p_HEIDI"} - set(header)
        if missing:
            raise ValueError(f"{path}: missing {', '.join(sorted(missing))}")
        rows = [dict(zip(header, line.split(), strict=True)) for line in source if line.strip()]
    if len({row["probeID"] for row in rows}) != len(rows):
        raise ValueError(f"{path}: repeated probe ID")
    n = sum(pvalue(r["p_SMR"]) is not None for r in rows)
    for row in rows:
        p = pvalue(row["p_SMR"])
        row["p_Bonferroni"] = min(p * n, 1) if p is not None else None
        row["n_tested_SMR"] = n
        row["p_SMR"] = p
        row["p_HEIDI"] = pvalue(row["p_HEIDI"])
    return rows


def publish(path, fields, rows):
    temp = path.with_suffix(".part")
    with temp.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(path)


def collect(run, dest):
    TRAITS = (os.environ["FLT_PAIR_FLT"], os.environ["FLT_PAIR_BRAIN"])
    tissues = (run / "tissues.txt").read_text().split()
    if not tissues or len(set(tissues)) != len(tissues) or set(tissues) - {"eQTLGen", "Whole_Blood", "BrainMeta_Cortex"}:
        raise ValueError("No valid completed SMR tissues")
    matched = []
    tests = []
    for tissue in tissues:
        candidates = []
        for trait in TRAITS:
            rows = read_results(run / f"{tissue}-{trait}.smr")
            tests.extend(dict(r, Tissue=tissue, Trait=trait) for r in rows)
            candidates.append({row["probeID"]: row for row in rows
                               if row["p_SMR"] is not None and row["p_SMR"] < .05
                               and row["p_HEIDI"] is not None and row["p_HEIDI"] > .05})
        for probe in sorted(candidates[0].keys() & candidates[1].keys()):
            a, b = [x[probe] for x in candidates]
            if a["Gene"] != b["Gene"]:
                raise ValueError(f"Inconsistent gene annotation at {probe}")
            row = dict(Tissue=tissue, Gene_id=probe.split(".")[0], Gene=a["Gene"], probeID=probe)
            for trait, fields in zip(TRAITS, [a, b]):
                row.update({f"{name}_{trait}": fields.get(name)
                            for name in EFFECT_FIELDS})
            row["both_bonferroni_pass"] = all(x["p_Bonferroni"] < .05 for x in (a, b))
            matched.append(row)
    all_fields = list(dict.fromkeys(["Tissue", "Trait", "probeID", "Gene", "p_SMR", "p_HEIDI",
                                     "p_Bonferroni", "n_tested_SMR"] + [k for row in tests for k in row]))
    publish(dest / "probe-tests.tsv", all_fields, tests)
    fields = list(FIELDS) + [f"{key}_{trait}" for trait in TRAITS
                            for key in EFFECT_FIELDS] + ["both_bonferroni_pass"]
    publish(dest / "matched.tsv", fields, matched)
    (dest / "tissues.txt").write_text("\n".join(tissues) + "\n")


# Compare selected pairs with SMR receipts, tissue status, probe tests and adjusted hits.
import argparse
from collections import Counter

def read(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter="\t")

def save(path, fields, rows):
    stage = path.with_suffix(".part")
    with stage.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    stage.replace(path)

def audit(run, out):
    out.mkdir(parents=True, exist_ok=True)
    selected = {(r["outcome"], r["food"]) for r in read(run/"screen/pairs.tsv")
                if any(r.get(k,"").upper() in ("TRUE","1") for k in ("genetic_selected","sweet_planned"))}
    decisions, panels, hits, issues = {}, [], [], []
    for q in sorted((run/"followup").glob("*/pair-smr*.json")):
        info = json.loads(q.read_text())
        for d in info["pairs"]:
            key = (info["outcome"], d["food"])
            if key in decisions: raise ValueError(f"Duplicate receipt for {key}")
            decisions[key] = d["status"]
    rows = []
    for y, food in sorted(selected | set(decisions)):
        base = run/"followup"/y/food/"04smr"
        status = decisions.get((y,food),"missing_receipt")
        record = dict(outcome=y,food=food,status=status)
        if status == "missing_receipt" or (y,food) not in selected:
            issues.append((y, food, "Receipt/selection mismatch"))
        panel_file = base/"panel-status.tsv"
        complete_panels = []
        panel_data = list(read(panel_file)) if panel_file.is_file() else []
        for p in panel_data: panels.append(dict(**record,**p))
        for tissue in sorted({p["Tissue"] for p in panel_data}):
            passed = {p["Trait"] for p in panel_data if p["Tissue"] == tissue and p["Status"]=="completed"}
            if {food,y} <= passed: complete_panels.append(tissue)
        if status in ("complete","partial_SMR_frequency_QC"):
            if not all((base/f).is_file() for f in ("probe-tests.tsv","matched.tsv","tissues.txt")):
                issues.append((y,food,"Missing fitted output"))
            else:
                listed = (base/"tissues.txt").read_text().split()
                if panel_data and set(listed)!=set(complete_panels):
                    issues.append((y, food, "Completed panels disagree with tissues.txt"))
                complete_panels = listed
                for row in read(base/"matched.tsv"):
                    if row["both_bonferroni_pass"].lower() in ("true","1","1.0"):
                        hits.append(dict(**record, **row))
        if status == "skipped_SMR_allele_frequency_QC_failed" and (not (base/"qc-failed.json").is_file() or complete_panels):
            issues.append((y, food, "Inconsistent frequency-QC receipt"))
        rows.append(dict(**record,complete_panels=",".join(complete_panels),panel_ledger="present" if panel_data else "unavailable"))
    save(out/"pairs.tsv",["outcome","food","status","complete_panels","panel_ledger"],rows)
    save(out/"panels.tsv",["outcome","food","status","Tissue","Trait","Status"],panels)
    save(out/"strict_hits.tsv",list(dict.fromkeys(["outcome","food","status","Tissue","probeID","Gene"]+[k for r in hits for k in r])),hits)
    save(out/"issues.tsv",["outcome","food","issue"],[dict(outcome=y,food=f,issue=i) for y,f,i in issues])
    counts=Counter((r["outcome"],r["status"]) for r in rows)
    for y in sorted({r["outcome"] for r in read(run/"screen/pairs.tsv")}):
        print(y, "selected",sum(yy==y for yy,_ in selected),dict((s,n) for (yy,s),n in counts.items() if yy==y),sep="\t")
    print(f"{len(hits)} dual-corrected matches; {len(issues)} file or receipt discrepancies.")
    return int(bool(issues))


if __name__ == "__main__":
    import sys
    if sys.argv[1:2] == ["collect-smr"]:
        del sys.argv[1]
        collect(*map(Path, sys.argv[1:]))
    elif sys.argv[1:2] == ["smr-audit"]:
        del sys.argv[1]
        p=argparse.ArgumentParser(description='Compare selected pairs with SMR receipts, tissue status, probe tests and adjusted hits.')
        group=p.add_mutually_exclusive_group(required=True)
        group.add_argument("--run-dir",type=Path)
        group.add_argument("--project",type=Path,help="Use the completed run of this FLT output root")
        p.add_argument("--panel",default="available")
        p.add_argument("--out",type=Path,required=True)
        a=p.parse_args()
        if a.project:
            root=a.project/"main"
            from provenance import verify
            if verify(root,complete=True)["panel"] != a.panel: p.error("Current panel differs")
            a.run_dir=root
        raise SystemExit(audit(a.run_dir,a.out))
    else:
        main()
