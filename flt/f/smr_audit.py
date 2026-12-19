"""Compare selected pairs with SMR receipts, tissue status, probe tests and adjusted hits."""
import argparse
import csv
import json
from collections import Counter
from pathlib import Path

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
    p=argparse.ArgumentParser(description=__doc__)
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
