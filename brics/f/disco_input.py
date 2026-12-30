"""Read-only interface to a completed, externally run DiscoDivas comparator."""
import json
from pathlib import Path
from core2 import stamp
from output_layout import disco_home

HYBRID={"comparator.check","block.glmnet.disco","block.glmnet.constant","blocknet.disco",
        "blocknet.disco.global","block.stack"}


EXPORTS=("model.json","model.joblib","predictions.tsv.gz","weights.tsv.gz","weights.json","channel_slopes.tsv")


def inputs(base,t):
    home=disco_home(base,t)
    return [home/name for name in (*EXPORTS,"oof_folds.tsv.gz","state/disco.json","state/cohort.json",
            "state/csx.score.json","state/csx.json","cohort/participants.tsv.gz","cohort/"+t+".development.tsv.gz")]


def status(base,t,discovery):
    """Only inspect existing files. In particular do not create directories or locks."""
    home=disco_home(base,t)
    def result(code,reason):return dict(status=code,reason=reason)
    if not (home/"state/disco.json").is_file():
        return result("missing","No independent DiscoDivas export")
    try:
        previous=None
        for k in ("cohort","csx.score","csx","disco"):
            path=home/"state"/(k+".json")
            doc=json.loads(path.read_text())
            if doc.get("method")!=k or doc.get("trait")!=t:raise ValueError(f"Wrong receipt {path}")
            if doc["inputs"]["settings"]["discovery"]!=discovery:
                return result("mismatch","Different CSx weight release")
            if doc["inputs"]["parents"]!=([stamp(previous)] if previous else []):
                return result("stale",f"Changed parent of {k}")
            if not doc["outputs"] or any(not Path(r["path"]).resolve().is_relative_to(home.resolve()) or
                    stamp(r["path"])!=r for r in doc["outputs"]):
                return result("stale",f"Changed independent {k} output")
            previous=path
        meta=json.loads((home/"model.json").read_text())
        if stamp(home/"model.json") not in doc["outputs"]:raise ValueError("Untracked model")
        if meta["status"]=="unavailable":return result("unavailable",meta.get("reason","Insufficient anchors"))
        if meta["status"]!="complete" or any(stamp(home/name) not in doc["outputs"] for name in EXPORTS):
            raise ValueError("Incomplete model or predictions")
        return result("complete","")
    except (OSError,KeyError,TypeError,ValueError) as exc:
        return result("stale",str(exc))


def checked_result(root,t,discovery):
    s=status(root,t,discovery)
    if s["status"]!="complete":return s
    receipt=root/t/"state/comparator.check.json"
    if not receipt.exists():
        return dict(status="not_evaluated",reason="BRiCS was fitted without this independent comparator")
    sources=json.loads(receipt.read_text())["inputs"]["sources"]
    if sources!=[stamp(p) for p in inputs(root,t)]:
        raise ValueError(f"{t}: independent DiscoDivas export changed after BRiCS fitting. Rerun brics.sh run.")
    return s


def validate(cfg,root,t):
    """Verify that independent training folds and labelled development subjects agree. Never load TEST outcomes."""
    import numpy as np
    import pandas as pd
    home=root/t
    source=disco_home(root,t)
    s=status(root,t,cfg["discovery"])
    if s["status"]!="complete":raise ValueError(f"{t}: external comparator unavailable: {s['reason']}")
    def read_receipt(folder,k):
        return json.loads((folder/"state"/(k+".json")).read_text())["inputs"]
    old=read_receipt(source,"csx.score")
    new=read_receipt(home,"csx.score")
    if old["sources"]!=new["sources"]:
        raise ValueError(f"{t}: genotype or posterior inputs differ. Run the independent comparator with the same inputs first.")
    for key in ("benchmark","cohort","scoring","chromosomes"):
        if old["settings"].get(key)!=new["settings"].get(key):
            raise ValueError(f"{t}: settings differ between DiscoDivas and BRiCS ({key})")
    for name in ("participants.tsv.gz",t+".development.tsv.gz"):
        def read(folder):
            a=pd.read_csv(folder/"cohort"/name,sep="\t",dtype={"id":str,"group_id":str})
            if a.id.isna().any() or a.id.duplicated().any():raise ValueError(f"{t}: invalid participant IDs")
            return a.set_index("id").sort_index().sort_index(axis=1)
        a,b=read(home),read(source)
        if not a.equals(b):raise ValueError(f"{t}: independent DiscoDivas and BRiCS differ in {name}. No mixing of releases.")
        if name=="participants.tsv.gz":
            roster=a.index;test=a.index[a.role.eq("test")]
        elif np.isfinite(b.reindex(test).y.to_numpy(float)).any():
            raise ValueError("TEST labels found in development data")
    pred=pd.read_csv(source/"predictions.tsv.gz",sep="\t",dtype={"id":str},
                     usecols=["id","disco.prediction","disco.genetic_score"]).set_index("id",verify_integrity=True)
    if len(pred)!=len(roster) or not np.isfinite(pred.reindex(roster).to_numpy(float)).all():
        raise ValueError(f"{t}: invalid or incomplete DiscoDivas predictions")
    # Check both paired CSx inputs and the independent out-of-fold decomposition.
    from benchmark2 import raw_columns
    base=pd.read_csv(home/"baseline.predictions.tsv.gz",sep="\t",dtype={"id":str},
                     usecols=lambda k:k=="id" or k.endswith(".raw_score")).set_index("id",verify_integrity=True)
    folds=pd.read_csv(home/"oof_folds.tsv.gz",sep="\t",dtype={"id":str,"group_id":str}).set_index("id",verify_integrity=True).sort_index()
    held=pd.read_csv(source/"oof_folds.tsv.gz",sep="\t",dtype={"id":str,"group_id":str}).set_index("id",verify_integrity=True).sort_index()
    if not folds.equals(held) or not folds.index.equals(roster) or not base.index.sort_values().equals(roster):
        raise ValueError(f"{t}: different participant or OOF allocations")
    if (folds.groupby("group_id").oof_fold.nunique()>1).any():
        raise ValueError(f"{t}: families cross OOF folds")
    cols=raw_columns(base)
    w=pd.read_csv(source/"weights.tsv.gz",sep="\t",dtype={"id":str}).set_index("id",verify_integrity=True).reindex(base.index)
    slopes=w[["slope_"+c.split(".")[1] for c in cols]].to_numpy(float)
    calc=(base[cols].to_numpy(float)*slopes).sum(axis=1)+w.pc_offset.to_numpy(float)
    if not np.allclose(calc,pred.reindex(base.index)["disco.genetic_score"],rtol=3e-4,atol=3e-4):
        raise ValueError(f"{t}: external gate weights do not recover paired genetic scores")
