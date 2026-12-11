"""Publish one trait's completed C1 comparisons and the native C2–C5 workbook index."""
import argparse
import json
import os
from pathlib import Path
import tempfile

import pandas as pd

from paper_evidence import audit, extract


def publish(root, trait, layers):
    root=Path(root).resolve()
    out=root/"paper"/trait
    out.mkdir(exist_ok=True,parents=True)
    tables={"endpoint":[], "performance":[], "contrasts":[], "modules":[]}
    for layer in layers:
        scope=root/trait/layer/"main/icd_ref_masked"
        receipt=scope/"qc/dx.json"
        if not receipt.is_file():
            raise FileNotFoundError(f"Missing completed masked-ICD scope {trait}/{layer}: {receipt}")
        meta=json.loads(receipt.read_text())
        if meta.get("rule")!="ICD10_REF_mask_v1":
            raise ValueError(f"Unexpected endpoint in {receipt}")
        tables["endpoint"].append(pd.DataFrame([{k:v for k,v in meta.items() if k!="phenotype_file"}]).assign(layer=layer))
        module = scope / "c1_correlate"
        native = module / "qc/C1_FINAL_INDEX.json"
        index = native if native.is_file() else scope / "qc/c1.json"
        status = json.loads(index.read_text()) if index.is_file() else {}
        matches = status.get("endpoint_sha256") == meta["endpoint_sha256"]
        for key in ("performance", "contrasts"):
            directory = module / "qc/evaluation"
            public = scope / ("c1.tsv" if key == "performance" else "c1.contrasts.tsv")
            path = directory / (key + ".tsv")
            if not ((directory / "COMPLETE.json").is_file() and path.is_file()):
                path = public
            reason = status.get("status", "missing C1 receipt")
            if not matches:
                reason = "missing or mismatched C1 endpoint hash"
            elif status.get("evaluation") and status.get("methods"):
                reason = "aggregate missing"
                if path.is_file():
                    try:
                        frame = pd.read_csv(path, sep="\t")
                    except pd.errors.EmptyDataError:
                        frame = pd.DataFrame()
                    tables[key].append(frame.assign(layer=layer))
                    audit(tables, layer, key, "available" if len(frame) else "empty", len(frame))
                    continue
                else:
                    book = module / "evaluation.xlsx"
                    if book.is_file():
                        with pd.ExcelFile(book) as excel:
                            if key in excel.sheet_names:
                                frame = excel.parse(key)
                                tables[key].append(frame.assign(layer=layer))
                                audit(tables, layer, key, "available" if len(frame) else "empty", len(frame))
                                continue
            audit(tables, layer, key, reason, 0)
        extract(scope, layer, tables)
        phase=scope/"logs/analysis.status.json"
        steps=json.loads(phase.read_text()).get("steps",[]) if phase.exists() else []
        for name in ("c1_correlate","c2_cause","c3_coloc","c4_connect","c5_cellulation"):
            ids=[s for s in steps if s["key"].split(".",2)[-1].startswith(name if name!="c1_correlate" else "c1.")]
            state=", ".join(dict.fromkeys(s["status"] for s in ids)) or "no stage receipt"
            files=sorted(p for p in (scope/name).glob("*.xlsx") if not p.name.startswith("~"))
            for book in files or [None]:
                tables["modules"].append(pd.DataFrame([dict(layer=layer,module=name,stage_status=state,
                    prediction_status=status.get("status","") if name=="c1_correlate" else "",
                    workbook=os.path.relpath(book,out) if book else "")]))
    with tempfile.TemporaryDirectory(dir=out) as td:
        path=Path(td)/"mechanism_summary.xlsx"
        with pd.ExcelWriter(path,engine="openpyxl") as book:
            for name,frames in tables.items():
                (pd.concat(frames,ignore_index=True) if frames else pd.DataFrame()).to_excel(book,sheet_name=name,index=False)
        os.replace(path,out/path.name)
    print(out/"mechanism_summary.xlsx")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path);p.add_argument("trait");p.add_argument("layers")
    a=p.parse_args();publish(a.root,a.trait,a.layers.split(","))
