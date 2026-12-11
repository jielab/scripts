"""Bind paper jobs to the preceding analysis and collect aggregate BWAS workbooks."""
import json
import os
from pathlib import Path
import sys
import tempfile

from cad_bwas import published_book, scope


def binding_path(root, trait, layers):
    return root / trait / "qc/bwas" / (scope(layers) + ".json")


def load_inputs(root, traits, layers, mode, dry_run):
    inputs, pending = [], set()
    for trait in traits:
        pointer = binding_path(root, trait, layers)
        if not pointer.is_file():
            inputs.append(dict(trait=trait, book=str(published_book(root,trait,layers))))
            continue
        row = json.loads(pointer.read_text())
        inputs.append(row)
        if dry_run: continue
        plan = Path(row["plan"])
        journal = plan.parent / "submission.json"
        receipts = json.loads(journal.read_text()) if journal.exists() else {}
        for key in row["parents"]:
            state = read_state(row, key)
            if state == "DONE": continue
            if state == "EXIT":
                raise ValueError(f"{key} failed in {plan.parent}. Check its log before publishing.")
            job_id = str(receipts.get("jobs", {}).get(key, {}).get("job_id", ""))
            if mode != "hpc" or not job_id.isdigit() or receipts.get("plan_sha256") != row["plan_sha256"]:
                raise ValueError(f"{key} has not completed and has no usable LSF receipt. See {plan.parent}.")
            pending.add(job_id)
    return inputs, sorted(pending)


def read_state(row, key):
    state = Path(row["plan"]).parent / "status" / (key + ".json")
    if not state.is_file(): return None
    record = json.loads(state.read_text())
    if record.get("plan_sha256") != row["plan_sha256"]:
        raise ValueError(f"Analysis receipt does not match {row['plan']}: {key}")
    return record.get("status")


def check(inputs):
    for row in inputs:
        for key in row.get("parents", []):
            if read_state(row,key) != "DONE":
                raise RuntimeError(f"Required analysis {key} did not complete successfully: {row['plan']}")
        if not Path(row["book"]).is_file():
            raise FileNotFoundError(f"Missing {row['book']}. Run yy.sh run for {row['trait']}.")


def publish(root, inputs, layers, full):
    import pandas as pd
    check(inputs)
    outputs = {}
    for row in inputs:
        trait = row["trait"]
        with pd.ExcelFile(row["book"]) as book:
            tables = {s:book.parse(s) for s in ("methods","assays","source_counts","panel_summary","cohort_flow","priority_markers")}
            if set(tables["assays"].layer)!=set(layers):
                raise ValueError(f"Assay scope mismatch in {row['book']}")
            methods = tables["methods"].set_index("item").detail
            if methods.get("Trait","cvd_cad") != trait:
                raise ValueError(f"Trait mismatch in {row['book']}")
            # The first CAD release stored the two paired comparisons in the long contrasts sheet.
            if "priority_sensitivity" in book.sheet_names:
                for s in ("priority_sensitivity","increment_after_srd","random_after_srd","unstable_markers"):
                    if s in book.sheet_names: tables[s]=book.parse(s)
            else:
                ct=book.parse("contrasts").dropna(subset=["priority"])
                tables["priority_sensitivity"]=ct.query('model!="basic" and contrast=="C-A"')
                tables["increment_after_srd"]=ct.query('model=="basic" and contrast=="C-B"')
            for name,table in tables.items():
                table=table.drop(columns=["trait"],errors="ignore")
                table.insert(0,"trait",trait)
                outputs.setdefault(name,[]).append(table)
    dest=root/"paper/bwas"
    if not full or set(layers)!={"prot","met","bbc"}:
        dest=dest/("_".join(r["trait"] for r in inputs)+"_"+scope(layers))
    dest.mkdir(parents=True,exist_ok=True)
    from file_lock import file_lock
    with file_lock(dest/"publish.lock"), tempfile.TemporaryDirectory(dir=dest) as temp:
        temp=Path(temp)
        with pd.ExcelWriter(temp/"YY_BWAS.xlsx",engine="openpyxl") as excel:
            for k,frames in outputs.items():
                pd.concat(frames,ignore_index=True).to_excel(excel,sheet_name=k,index=False,freeze_panes=(1,2))
        priority=pd.concat(outputs["priority_markers"],ignore_index=True)
        cad=priority.loc[priority.trait.eq("cvd_cad")]
        if not cad.empty:
            plot_cad(cad, temp/"CAD_BWAS_priority.pdf")
        for f in temp.iterdir(): os.replace(f,dest/f.name)
    print(f"Published {dest/'YY_BWAS.xlsx'}",flush=True)


def plot_cad(cad, target):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    cad=cad.reset_index(drop=True)
    fig,ax=plt.subplots(figsize=(8,2.5+.5*len(cad)),layout="constrained")
    yp=np.arange(len(cad))
    for arm,offset,label,color in (("A",-.18,"Hospital only","#414961"),("B",0,"+ Baseline self-report","#c47825"),("C",.18,"+ GP / coronary procedures","#0f746e")):
        x=cad["HR_"+arm];lo=cad["HR_low_"+arm];hi=cad["HR_high_"+arm]
        ok=(x>0)&(lo>0)&(hi>=x)&(lo<=x)
        ax.errorbar(x[ok],(yp+offset)[ok],xerr=[(x-lo)[ok],(hi-x)[ok]],fmt="o",ms=4,lw=1.1,color=color,label=label)
    ax.axvline(1,color="#90969b",lw=.8,ls="--")
    names={"Clinical_LDL_C":"Clinical LDL-C", "LDL_C":"LDL-C", "bb_LDL":"LDL-C", "APOB":"apoB", "ApoB":"apoB", "bb_APOB":"apoB"}
    assays={"prot":"proteomics", "met":"NMR", "bbc":"routine chemistry"}
    ax.set_yticks(yp,[f"{names.get(r.marker,r.marker)} ({assays.get(r.layer,r.layer)})" for r in cad.itertuples()])
    ax.invert_yaxis()
    ax.set_xscale("log");ax.set_xlabel("Incident hospital-recorded CAD, hazard ratio per baseline SD (95% CI)")
    from matplotlib.ticker import ScalarFormatter,NullFormatter
    ax.xaxis.set_major_formatter(ScalarFormatter());ax.xaxis.set_minor_formatter(NullFormatter())
    vals=cad[[f"HR_{edge}_{a}" for a in "ABC" for edge in ("low","high")]].to_numpy(dtype=float)
    vals=vals[np.isfinite(vals)&(vals>0)]
    if len(vals):
        from matplotlib.ticker import MaxNLocator
        ticks=MaxNLocator(nbins=6).tick_values(min(vals.min(),1),max(vals.max(),1))
        ax.set_xticks(ticks[ticks>0])
    ax.legend(frameon=False,loc="lower center",bbox_to_anchor=(.5,1.01),ncol=3,fontsize=8)
    fig.savefig(target);plt.close(fig)


if __name__=="__main__":
    inputs=json.loads(sys.argv[2])
    if sys.argv[1]=="check": check(inputs)
    elif sys.argv[1]=="publish": publish(Path(sys.argv[3]),inputs,sys.argv[4].split(","),sys.argv[5]=="full")
    else: raise SystemExit("Expected check or publish")
