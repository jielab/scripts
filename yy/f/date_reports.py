"""Render aggregate LE8 diagnosis-date reports or refresh an existing result tree."""
import argparse
import fcntl
import json
import os
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from aod_report import pack_json, render, validate_summary

HERE = Path(__file__).resolve().parent
PROFILE_COLUMNS = ("excl.any.b+1_state", "any_first_days", "any_followup_days",
                   "ref_days", "any_first_source", "ref_source_code")


def clinical_profile(frame):
    """Use the same personal observation window as ref_any.concordance."""
    import numpy as np
    import pandas as pd
    from aod import pair_metrics

    valid = frame.loc[frame["excl.any.b+1_state"].ne("invalid_followup")]
    anyday = valid.any_first_days.where(valid.any_first_days.le(valid.any_followup_days))
    refday = valid.ref_days
    seen = anyday.notna() | refday.notna()
    def offsets(series):
        return [int(x) if pd.notna(x) else None for x in series[seen]]
    pair = pair_metrics(offsets(anyday), offsets(refday), [0]*int(seen.sum()), daily=True)
    pair.update(a="any", b="ref", neither=int((~seen).sum()))
    delta = (anyday-refday)[seen]
    groups = np.select(
        [anyday[seen].isna(), refday[seen].isna(), delta.eq(0), delta.lt(-30),
         delta.lt(-1), delta.eq(-1), delta.eq(1), delta.le(30)],
        ["ref_only","any_only","same","lt_m30","m30_m2","m1","p1","p2_p30"],
        default="gt_p30")
    attribution = pd.DataFrame({
        "group": groups,
        "any_source": valid.loc[seen, "any_first_source"].fillna("").replace("", "unknown"),
        "ref_code": valid.loc[seen, "ref_source_code"].astype("string").fillna("").replace("", "unknown")
                    .str.replace(r"^([0-9]+)\.0$", r"\1", regex=True)})
    rows = attribution.groupby(["group","any_source","ref_code"], observed=True).size().reset_index(name="N")
    return {"pair":pair, "sources":rows.to_dict("records")}


def records(table):
    # pandas serializes missing values as JSON null and converts its numeric types.
    return json.loads(table.to_json(orient="records"))


def srd_audit(summary, path=None, provenance=None):
    """Localize short REF leads and compare monthly SRD anchors with REF."""
    pairs = summary["consistency"]["pairs"]
    pair = next(p for p in pairs if (p["a"], p["b"]) == ("any","ref"))
    by_source = {p["a"]:p for p in pairs if p["b"] == "srd"}
    if not {"any","ref"} <= by_source.keys():
        return None
    a, r = by_source["any"], by_source["ref"]
    total = next(s["n"] for s in summary["consistency"]["sources"] if s["id"] == "srd")
    short = pair["histogram"][5]["n"]
    out = dict(srd_total=total, any_equal=a["same_day"], ref_equal=r["same_day"], short=short,
               method=summary["consistency"].get("srd_date_method"),
               any_calendar=summary["consistency"].get("srd_calendar_agreement"))
    # With R <= A <= S, {R=S} is nested inside {A=S}. If every R<A is
    # within 30 days, the difference counts exactly the short leads at A=S.
    if (a["both"] == r["both"] == total and a["b_earlier"] == 0 and
            pair["a_earlier"] == 0 and pair["b_earlier"] == short):
        out["short_at_srd"] = a["same_day"] - r["same_day"]
    if path is None or not Path(path).is_file():
        return out
    import pandas as pd
    columns = ["eid","fod_any","fod_ref","fod_srd"]
    d = pd.read_csv(path, sep="\t", usecols=columns, dtype={"eid":str})
    if provenance is not None:
        d = d.merge(provenance[["eid","any_first_source","ref_source_code"]], on="eid", how="left", validate="one_to_one")
    anyday, ref, srd = (pd.to_datetime(d[field], errors="raise") for field in columns[1:])
    delta = (anyday-ref).dt.days
    lead = delta.between(1, 30)
    at_srd = anyday.eq(srd)
    if (int(lead.sum()),int(at_srd.sum()),int(ref.eq(srd).sum())) != (short,out["any_equal"],out["ref_equal"]):
        raise ValueError("AOD source dates disagree with the aggregate SRD comparison")
    out["short_at_srd"] = int((lead & at_srd).sum())
    if provenance is None:
        return out
    codes = d.ref_source_code.astype("string").fillna("").str.replace(r"^([0-9]+)\.0$",r"\1",regex=True)
    known = ~codes.isin(["","unknown"])
    ref_srd = codes.str.fullmatch(r"5[01](;5[01])*")
    any_srd = d.any_first_source.astype("string").fillna("").str.split("|", regex=False).map(lambda v: "self_report" in v)
    out["ref_sources"] = [{"code":str(code or "unknown"), "N":int(n)} for code,n in codes[lead].value_counts().items()]
    out["ref_source_known"] = int((lead & known).sum())
    # This archived-data comparison measures SRD itself. The overall ANY trial
    # above uses the actual competing source dates from the full AOD run.
    subset = at_srd & any_srd & ref_srd & delta.notna()
    selected_ref = ref[subset]
    first = srd[subset].dt.to_period("M").dt.to_timestamp()
    matched = delta[subset].eq(0)
    trials = []
    for day in (15, 1):
        candidate = first + pd.Timedelta(days=day-1)
        new_match = candidate.eq(selected_ref)
        trials.append({"day":day, "gained":int((~matched & new_match).sum()),
                       "lost":int((matched & ~new_match).sum())})
    out["calendar"] = {"N":int(subset.sum()), "before":int(matched.sum()), "trials":trials}
    return out


def date_payload(summary, *, counts=None, cross=None, evidence=None, measures=None, inputs=None, profile=None, srd=None):
    c = summary["consistency"]
    return {"trait":summary["trait"], "demo":bool(summary.get("demo")),
            "settings":summary.get("settings",{}), "reference":c.get("reference",{}),
            "srd":srd if srd is not None else srd_audit(summary),
            "audit":next(p for p in c["pairs"] if (p["a"],p["b"]) == ("any","ref")),
            "counts":counts or [], "cross":cross or [], "evidence":evidence or [],
            "measures":measures or [], "inputs":inputs or [], "clinical":profile}


def render_date(payload, output):
    template = (HERE/"date_check.html").read_text(encoding="utf-8")
    widget = (HERE/"date_pair.html").read_text(encoding="utf-8")
    document = template.replace("__PAIR_WIDGET__", widget).replace("__DATE_JSON__", pack_json(payload))
    Path(output).write_text(document, encoding="utf-8")


def read_course(path):
    text = Path(path).read_text(encoding="utf-8")
    match = re.search(r'<script id="aod-data" type="application/json">(.*?)</script>', text, re.S)
    if not match:
        raise ValueError(f"Missing aggregate AOD summary in {path}")
    summary = json.loads(match[1])
    validate_summary(summary)
    return summary


def restore_audit_days(summary, path):
    """Existing AOD exports contain the two cleaned FODs for every evidence record."""
    import pandas as pd
    from aod import ordinal, pair_metrics

    pair = next(p for p in summary["consistency"]["pairs"] if (p["a"], p["b"]) == ("any", "ref"))
    if "days" in pair or not path.is_file():
        return
    frame = pd.read_csv(path, sep="\t", usecols=["fod_any","fod_ref"], keep_default_na=False)
    result = pair_metrics([ordinal(x) for x in frame.fod_any], [ordinal(x) for x in frame.fod_ref],
                          [None]*len(frame), daily=True)
    for key in ("both","a_only","b_only","neither","same_day","histogram"):
        if result[key] != pair[key]:
            raise ValueError(f"{path} disagrees with the AOD report on {key}")
    pair["days"] = result["days"]


def read_aggregates(main, name, trait, optional=False):
    import pandas as pd
    path = main/name
    if optional and not path.is_file():
        return []
    table = pd.read_csv(path, sep="\t", keep_default_na=False)
    if "trait" in table and not table.trait.eq(trait).all():
        raise ValueError(f"Trait mismatch in {path}")
    return records(table.drop(columns=["endpoint_sha256"], errors="ignore"))


def refresh(root, trait):
    import pandas as pd
    if not re.fullmatch(r"[A-Za-z0-9_]+", trait):
        raise ValueError(f"Invalid trait name {trait!r}")
    directory = root/trait/"aod"
    report_dir = root/"date-check"
    report_dir.mkdir(parents=True, exist_ok=True)
    main = directory/"main"
    name = trait+".aod_course.html"
    (directory/"logs").mkdir(exist_ok=True)
    with (directory/"logs"/"publish.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        candidates = [(p, read_course(p)) for p in (report_dir/name, main/name) if p.is_file()]
        if not candidates:
            raise FileNotFoundError(f"No completed AOD report for {trait}")
        course, summary = max(candidates, key=lambda item: item[1].get("generated_at", ""))
        if summary["trait"] != trait:
            raise ValueError(f"Trait mismatch in {course}")
        restore_audit_days(summary, directory/"tmp"/"aod.tsv.gz")
        counts = read_aggregates(main, "dx_counts.tsv", trait)
        cross = read_aggregates(main, "dx_transitions.tsv", trait)
        evidence = read_aggregates(main, "excl.any.b+1_sources.tsv", trait)
        measures = read_aggregates(main, "ref_any.tsv", trait, optional=True)
        inputs = read_aggregates(main, "ref_any_inputs.tsv", trait, optional=True)
        profile = None
        frame = None
        snapshot = directory/"tmp"/"phenotypes_LOCAL_ONLY.tsv.gz"
        if snapshot.is_file():
            frame = pd.read_csv(snapshot, sep="\t", usecols=("eid", *PROFILE_COLUMNS), dtype={"eid":str,"ref_source_code":"string"})
            if len(frame) != counts[0]["cohort_N"]:
                raise ValueError(f"Cohort size mismatch between {snapshot} and dx_counts.tsv")
            profile = clinical_profile(frame)
            pair = profile["pair"]
            computed = {"both":pair["both"], "neither":pair["neither"], "any_only":pair["a_only"],
                        "ref_only":pair["b_only"], "same_day":pair["same_day"]}
            for row in measures:
                if row["measure"] in computed and computed[row["measure"]] != row["N"]:
                    raise ValueError(f"Snapshot disagrees with ref_any.tsv for {trait}: {row['measure']}")
        srd = srd_audit(summary, directory/"tmp"/"aod.tsv.gz", frame)
        payload = date_payload(summary, counts=counts, cross=cross, evidence=evidence,
                               measures=measures, inputs=inputs, profile=profile, srd=srd)
        with TemporaryDirectory(dir=main) as stage:
            checks = trait+".date_check.html"
            render_date(payload, Path(stage)/checks)
            render(summary, Path(stage)/name)
            for filename in (checks,name):
                os.replace(Path(stage)/filename, report_dir/filename)
    print(f"{trait}: {report_dir/checks}  {report_dir/name}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--analysis-root", type=Path, required=True, help="The existing analysis/le8 directory")
    parser.add_argument("--Y", required=True, help="Comma-separated trait names")
    args = parser.parse_args()
    for trait in dict.fromkeys(args.Y.split(",")):
        refresh(args.analysis_root, trait.strip())


if __name__ == "__main__":
    main()
