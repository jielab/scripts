"""Build baseline endpoints from the cohort, enriched with linked AOD evidence."""
import fcntl
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile

import numpy as np
import pandas as pd

DEFINITIONS = ("icd", "any", "ref", "excl.icd.b+1", "excl.ref.b+1", "excl.any.b+1")

BASE_ENDPOINTS = ("icd", "ref", "any", "excl.icd.b+1", "excl.ref.b+1")
SPECIAL = ("1900-01-01", "1901-01-01", "1902-02-02", "1903-03-03", "1909-09-09", "2037-07-07")



# Paired date evidence on a common personal follow-up window; public counts only.
def concordance(d, trait):
    cohort=d.loc[~d["excl.any.b+1_state"].eq("invalid_followup")]
    ref=cohort.ref_days
    anyday=cohort.any_first_days.where(cohort.any_first_days.le(cohort.any_followup_days))
    paired=anyday.notna() & ref.notna()
    delta=(anyday-ref)[paired]
    rows=[]
    def add(measure,n,den):
        rows.append(dict(trait=trait,measure=measure,N=int(n),denominator=int(den),
                         percent=100*n/den if den else np.nan))
    for label,mask in (("both",paired),("any_only",anyday.notna() & ref.isna()),
                       ("ref_only",ref.notna() & anyday.isna()),("neither",anyday.isna() & ref.isna())):
        add(label,mask.sum(),len(cohort))
    for label,mask in (("same_day",delta.eq(0)),("within_30_days",delta.abs().le(30)),
                       ("within_365_days",delta.abs().le(365)),("any_earlier",delta.lt(0)),("ref_earlier",delta.gt(0)),
                       ("any_pre_ref_post",anyday.le(0)&ref.gt(0)),("ref_pre_any_post",ref.le(0)&anyday.gt(0))):
        add(label,mask.sum(),paired.sum())
    icd=cohort.icd_days
    old=ref.le(0) & icd.gt(0)
    for start,end,tag in [(1,90,"1_90d"),(91,365,"91_365d"),(366,730,"year2"),
                          (731,1825,"years3_5"),(1826,np.inf,"after_year5")]:
        add("baseline_REF_to_first_postbaseline_ICD_"+tag,(old & icd.between(start,end)).sum(),old.sum())
    for label,mask,column in (
        ("any_earlier_first_source",paired & anyday.lt(ref),"any_first_source"),
        ("any_only_first_source",anyday.notna() & ref.isna(),"any_first_source"),
        ("ref_earlier_UKB_source",paired & ref.lt(anyday),"ref_source_code"),
        ("ref_only_UKB_source",ref.notna() & anyday.isna(),"ref_source_code"),
        ("baseline_REF_incident_ICD_UKB_source",ref.le(0) & icd.gt(0),"ref_source_code")):
        sources=cohort.loc[mask,column].fillna("").replace("","unknown")
        for source,n in sources.value_counts().items():
            add(label+"_"+str(source),n,int(mask.sum()))
    if "saved_ref_days" in cohort:
        saved=cohort.saved_ref_days
        for label,mask in (("saved_REF_only",saved.notna() & ref.isna()),
                           ("validated_REF_only",saved.isna() & ref.notna()),
                           ("saved_and_validated_REF_date_differs",saved.notna() & ref.notna() & saved.ne(ref))):
            add(label,mask.sum(),(saved.notna()|ref.notna()).sum())
    return pd.DataFrame(rows)


def source_audit(work,trait):
    from aod import read_meta
    meta=read_meta(work/"metadata.tsv")
    keys=["reference_input_mode","reference_fields_expected","reference_fields_missing",
          "raw_gp2_available","raw_gp3_available","raw_icd9_available","raw_icd10_available",
          "source_inputs","death_date_and_cause_fields","official_maps_available","first_occurrence_maps_version","as_of","audit_limitations"]
    return pd.DataFrame([dict(trait=trait,field=k,value=json.dumps(meta.get(k),ensure_ascii=False)) for k in keys])


def frame_hash(frame):
    return hashlib.sha256(pd.util.hash_pandas_object(frame,index=False).to_numpy().tobytes()).hexdigest()


def union_endpoint(c, patients, trait, baseline, birth, censor, valid, source_offsets=None):
    cols = {"icd10":("official_icd10",), "icd9":("official_icd9",),
            "gp":("official_gp2","official_gp3"), "self_report":("official_srd",),
            "death":("official_death",)}
    required = {key for keys in cols.values() for key in keys} | {"any","ref"}
    missing = required.difference(patients.columns)
    if missing:
        raise ValueError("Independent AOD columns missing: "+", ".join(sorted(missing)))
    idx = c.index
    first = pd.Series(pd.NaT,index=idx,dtype="datetime64[ns]")
    early_first = first.copy()
    latest_source_first = first.copy()
    near_before = first.copy()
    first_sources = pd.Series("",index=idx)
    early_sources = first_sources.copy()
    unresolved = pd.Series(False,index=idx)
    cutoff = baseline + pd.Timedelta(days=365)
    has_source = False
    for name, fields in cols.items():
        values = [patients[k] for k in fields if k in patients]
        earliest = pd.Series(pd.NaT,index=idx,dtype="datetime64[ns]")
        early = earliest.copy()
        bad = pd.Series(False,index=idx)
        for value in values:
            dt = pd.to_datetime(value,errors="coerce")
            invalid = dt.isin(pd.to_datetime(SPECIAL)) | dt.lt(birth) | (value.notna() & dt.isna())
            bad |= invalid
            dt = dt.mask(invalid)
            has_source |= bool(dt.notna().any())
            earliest = earliest.mask(dt.notna() & (earliest.isna() | dt.lt(earliest)),dt)
            before = dt.between(baseline-pd.Timedelta(days=365),baseline) & dt.le(censor)
            near_before = near_before.mask(before & (near_before.isna() | dt.gt(near_before)),dt)
            hit = dt.gt(baseline) & dt.le(cutoff) & dt.le(censor)
            early = early.mask(hit & (early.isna() | dt.lt(early)),dt)
        for key in fields:
            marker="undated_"+key
            if marker in patients:
                bad |= patients[marker].eq(True)
        if source_offsets is not None:
            label="srd" if name=="self_report" else name
            source_offsets["src_"+label+"_days"]=(earliest.where(valid & earliest.le(censor))-baseline).dt.days
            if name=="icd10":source_offsets["src_icd10_undated"]=bad
            if name=="gp":
                # A locally matched dated primary-care record. REF and composite/cached GP never confirm raw GP.
                fields=[k for k in ("computed_gp2","computed_gp3") if k in patients]
                direct=pd.concat([pd.to_datetime(patients[k],errors="coerce") for k in fields],axis=1) if fields else pd.DataFrame(index=idx)
                for k in direct:
                    dt=direct[k]
                    direct[k]=dt.mask(dt.isin(pd.to_datetime(SPECIAL)) | dt.lt(birth) | dt.gt(censor))
                gp=direct.min(axis=1) if fields else pd.Series(pd.NaT,index=idx,dtype="datetime64[ns]")
                source_offsets["src_raw_gp_days"]=(gp.where(valid)-baseline).dt.days
        unresolved |= bad
        # Source disagreement for the fixed 10-year study uses evidence through its horizon.
        seen = earliest.notna() & earliest.le(censor) & earliest.le(baseline+pd.Timedelta(days=3652.5))
        latest_source_first = latest_source_first.mask(seen & (latest_source_first.isna() | earliest.gt(latest_source_first)),earliest)
        earlier = earliest.notna() & (first.isna() | earliest.lt(first))
        tied = earliest.notna() & earliest.eq(first)
        first_sources.loc[earlier] = name
        first_sources.loc[tied] += "|"+name
        first = first.mask(earlier,earliest)
        hit = early.notna()
        early_sources.loc[hit] = (early_sources.loc[hit]+"|"+name).str.strip("|")
        early_first = early_first.mask(hit & (early_first.isna() | early.lt(early_first)),early)
    reported=pd.to_datetime(patients["any"],errors="coerce")
    if ((first.notna() | reported.notna()) & ~first.eq(reported)).any():
        raise ValueError("AOD any differs from the six independently mapped component dates")
    if source_offsets is not None:
        for label,field in (("ref","ref"),("procedure","computed_opcs4")):
            dt=pd.to_datetime(patients.get(field,pd.Series(pd.NaT,index=idx)),errors="coerce")
            if label=="procedure" and "procedure_context_date" in patients:
                context=pd.to_datetime(patients.procedure_context_date,errors="coerce")
                dt=pd.concat([dt,context],axis=1).min(axis=1)
            source_offsets["src_"+label+"_days"]=(dt.where(valid & dt.le(censor))-baseline).dt.days
    pre = first.le(baseline)
    eligible_first = first.gt(baseline) & first.le(censor)
    in_window = eligible_first & first.le(cutoff)
    state = pd.Series(np.select([~valid,np.full(len(c),not has_source),pre,in_window,unresolved,
                                censor.le(cutoff),eligible_first],
                     ["invalid_followup","unavailable","prevalent","excluded_year1","uncertain",
                      "short_followup","incident"],default="control"),index=idx)
    clean = state.isin(["incident","control"])
    date = first.where(state.isin(["incident","prevalent"]))
    # Retain valid post-censor source dates for auditing only. Never use those
    # dates as model inputs or put a post-censor diagnosis on an incident case.
    audit = pd.DataFrame({"excl.any.b+1":date,"excl.any.b+1_state":state,"excl.any.b+1_t2e":((first.where(state.eq("incident"),censor)-baseline).dt.days/365.25).where(clean),
        "excl.any.b+1_Yt2e":state.eq("incident").astype(float).where(clean),"any_first":first,"any_first_source":first_sources,
        "any_early_sources":early_sources,"any_prior":pre,"any_undated":unresolved,
        "any_early_days":(early_first-baseline).dt.days,"any_first_days":(first-baseline).dt.days,
        "any_followup_days":(censor-baseline).dt.days},index=idx)
    audit["source_first_span_days"]=(latest_source_first-first).dt.days
    audit["any_near_before_days"]=(near_before-baseline).dt.days
    return audit


def baseline_history(snapshot, source, years):
    """Membership of source.b-x, from day -365*x through day -1."""
    if source not in ("icd","ref") or not isinstance(years,int) or years<1:
        raise ValueError("Use source icd or ref and a positive integer number of years")
    state=snapshot[source+"_state"]
    known=~state.isin(["uncertain","unavailable","invalid_followup"])
    return snapshot[source+"_days"].between(-365*years,-1).where(known).rename(f"{source}.b-{years}")


def derive(cohort, patients, trait, cutoff):
    for df in (cohort, patients):
        if df.eid.isna().any() or df.eid.duplicated().any():
            raise ValueError("Missing or duplicate participant ID")
    c = cohort.set_index("eid")
    if len(patients) and not patients.eid.isin(c.index).any():
        raise ValueError("AOD and phenotype cohort have no participant IDs in common")
    p = patients.set_index("eid").reindex(c.index)
    def dates(frame, col):
        return pd.to_datetime(frame.get(col, pd.Series(pd.NaT, index=c.index)), errors="coerce")
    baseline, birth = dates(c, "date_attend"), dates(c, "birth_date")
    censor = pd.concat([dates(c, "date_death"), dates(c, "date_lost"),
                        pd.Series(pd.Timestamp(cutoff), index=c.index)], axis=1).min(axis=1)
    valid = baseline.notna() & censor.ge(baseline) & (birth.isna() | baseline.ge(birth))
    def clean(frame, col):
        raw = dates(frame, col)
        invalid = raw.isin(pd.to_datetime(SPECIAL)) | raw.lt(birth)
        return raw.mask(invalid), invalid
    out = pd.DataFrame(index=c.index)
    summary, cross = [], []
    missing = pd.Series(False, index=c.index)
    case_dates, unknown, available = {}, {}, {}
    for key, source in (("icd", "icd10"), ("ref", "ref")):
        field = f"fod_{source}_{trait}"
        case_dates[key], bad = clean(c, field)
        count = pd.to_numeric(c.get(f"cnt_{source}_{trait}", pd.Series(0, index=c.index)), errors="coerce")
        unknown[key] = bad | c.get("invalid_" + field, missing) | (count.gt(0) & case_dates[key].isna())
        available[key] = field in c and case_dates[key].notna().any()
    source_offsets={}
    union=union_endpoint(c,p,trait,baseline,birth,censor,valid,source_offsets)
    case_dates["any"]=union.any_first
    unknown["any"]=union.any_undated & union.any_first.isna()
    available["any"]=bool(union.any_first.notna().any())
    # The reference comparison uses the AOD-validated UKB reference. Preserve the saved value for QC.
    saved_ref=case_dates["ref"]
    case_dates["ref"]=pd.to_datetime(p["ref"],errors="coerce")
    unknown["ref"]=case_dates["ref"].isna() & (unknown["ref"] | p.get("ref_status",pd.Series("",index=p.index)).isin(["undated_cache_evidence","special_or_invalid_date"]))
    available["ref"]=bool(case_dates["ref"].notna().any())
    for key in BASE_ENDPOINTS:
        src = key.split(".")[1] if key.startswith("excl.") else key
        d = case_dates[src]
        early = d.gt(baseline) & d.le(baseline + pd.Timedelta(days=365)) & d.le(censor)
        excluded = early if key.startswith("excl.") else missing
        state = np.select([np.full(len(c), not available[src]), ~valid, unknown[src], excluded,
                           d.le(baseline), d.gt(baseline) & d.le(censor)],
                          ["unavailable", "invalid_followup", "uncertain", "excluded_year1", "prevalent", "incident"],
                          default="control")
        state = pd.Series(state, index=c.index)
        yin = state.isin(["incident", "control"])
        out[key] = d.where(yin | state.eq("prevalent"))
        out[key + "_state"] = state
        out[key + "_Yt2e"] = state.eq("incident").astype(float).where(yin)
        out[key + "_t2e"] = ((d.where(state.eq("incident"), censor) - baseline).dt.days / 365.25).where(yin)
        counts = state.value_counts()
        row = dict(trait=trait, dx=key, cohort_N=len(c), after_censor=int((valid & d.gt(censor)).sum()),
                   same_day=int((state.eq("prevalent") & d.eq(baseline)).sum()))
        for name in ("control", "incident", "prevalent", "excluded_year1", "uncertain", "invalid_followup", "unavailable"):
            row[name] = int(counts.get(name, 0))
        summary.append(row)
    base_endpoint_hash = frame_hash(out.reset_index())
    summary = [dict(row, endpoint_sha256=base_endpoint_hash) for row in summary]
    out = out.join(union)
    states = union["excl.any.b+1_state"].value_counts()
    summary.append(dict(trait=trait, dx="excl.any.b+1", cohort_N=len(c),
        after_censor=int((valid & union.any_first.gt(censor)).sum()),
        same_day=int((union["excl.any.b+1_state"].eq("prevalent") & union.any_first.eq(baseline)).sum()),
        **{state:int(states.get(state,0)) for state in ("control","incident","prevalent","excluded_year1",
            "uncertain","short_followup","invalid_followup","unavailable")},
        endpoint_sha256=frame_hash(union.drop(columns=["source_first_span_days","any_near_before_days"]).reset_index())))
    for label in ("icd", "ref"):
        days = (case_dates[label]-baseline).dt.days
        out[label+".b+1"] = (days.between(1,365) & days.le(out.any_followup_days)).where(valid & available[label] & ~unknown[label])
    out["any.source.b+1"] = out.any_early_days.between(1,365)
    out["any.b+1"] = (out.any_first_days.between(1,365) & out.any_first_days.le(out.any_followup_days)).where(valid & available["any"] & ~unknown["any"])
    if source_offsets:out=out.join(pd.DataFrame(source_offsets,index=c.index))
    # Recorded offsets for the paired timing study. Post-censor records are audit-only.
    for key in ("icd","ref"):
        dt = case_dates[key]
        out[key+"_days"] = (dt.where(valid & dt.le(censor)) - baseline).dt.days
        out[key+".b-1"] = baseline_history(out,key,1)
    out["ref_source_code"]=p.get("ref_source",pd.Series("",index=p.index)).astype("string").fillna("").str.replace(r"^([0-9]+)\.0$",r"\1",regex=True)
    out["saved_ref_days"]=(saved_ref.where(valid & saved_ref.le(censor))-baseline).dt.days
    for col in ("age","sex","center","drug.lipid","baseline_lipid_i0","bmi","sbp","dbp","bb_TC","bb_HDL","bb_HBA1C","diet.pts","pa.pts","smoke.pts","sleep.pts"):
        if col in c:
            out[col] = c[col]
    for i, k in enumerate(DEFINITIONS):
        for j in DEFINITIONS[i+1:]:
            tab = out.groupby([k+"_state", j+"_state"], observed=True).size()
            cross.extend(dict(trait=trait, dx_a=k, dx_b=j, state_a=a, state_b=b, N=int(n))
                         for (a,b),n in tab.items())
    return out.reset_index(), pd.DataFrame(summary), pd.DataFrame(cross)


def main(work, directory, snapshot, trait):
    from date_reports import clinical_profile, date_payload, records, render_date, srd_audit

    work, directory = Path(work), Path(directory)
    report_dir = directory.parents[1]/"date-check" if directory.name == "aod" and directory.parent.name == trait else directory/"main"
    report = report_dir/(trait+".date_check.html")
    snapshot = None if str(snapshot) == "-" else Path(snapshot)
    datasets = [pd.read_csv(work / name, sep="\t", dtype={"eid": str}, low_memory=False)
                for name in ("cohort.tsv.gz", "patients.tsv.gz")]
    from ehj_tables import date_tables, rx_offsets
    data, counts, cross = derive(*datasets, trait, (work/"followup.txt").read_text().strip())
    cohort=datasets[0]
    phe=(work/"phenotype_root.txt").read_text().strip()
    offsets,rx_source=rx_offsets(cohort,phe,directory.parents[1]/"tmp/gp_rx_cache")
    for col in offsets:
        data[col]=offsets[col].where(offsets[col].le(data.any_followup_days)).to_numpy()
    for col in ("baseline_bp_i0","baseline_dm_i0"):
        data[col]=cohort[col].values
    counts["short_followup"] = counts["short_followup"].fillna(0).astype(int)
    hs = data.groupby(["excl.any.b+1_state","any_prior","any_undated","any_first_source","any_early_sources"],
                      dropna=False).size().reset_index(name="N")
    inputs, measures = source_audit(work, trait), concordance(data, trait)
    summary = json.loads((work/"summary.json").read_text(encoding="utf-8"))
    payload = date_payload(summary, srd=srd_audit(summary, work/"aod.tsv.gz", data),
                           counts=records(counts.drop(columns="endpoint_sha256")), cross=records(cross),
                           evidence=records(hs), measures=records(measures), inputs=records(inputs),
                           profile=clinical_profile(data))
    with tempfile.TemporaryDirectory(dir=directory) as stage:
        stage = Path(stage)
        render_date(payload, stage/"date_check.html")
        report.parent.mkdir(parents=True, exist_ok=True)
        if snapshot is None:
            os.replace(stage/"date_check.html", report)
            return
        snapshot.parent.mkdir(parents=True, exist_ok=True)
        f = stage/"phenotypes_LOCAL_ONLY.tsv.gz"
        data.to_csv(f, sep="\t", index=False, date_format="%Y-%m-%d", compression="gzip")
        fingerprint = hashlib.sha256(pd.util.hash_pandas_object(data, index=False).to_numpy().tobytes()).hexdigest()
        with pd.ExcelWriter(stage/"diagnosis_sources.xlsx",engine="openpyxl") as book:
            for key,frame in date_tables(data).items():
                frame.to_excel(book,sheet_name=key,index=False)
            pd.DataFrame([dict(trait=trait,rx=rx_source,snapshot_sha256=fingerprint)]).to_excel(book,sheet_name="provenance",index=False)
        counts.to_csv(stage/"dx_counts.tsv", sep="\t", index=False)
        cross.to_csv(stage/"dx_transitions.tsv", sep="\t", index=False)
        hs.to_csv(stage/"excl.any.b+1_sources.tsv",sep="\t",index=False)
        discordant=data.loc[data.icd_state.eq("incident") & data.ref_state.eq("prevalent")]
        audit=discordant.groupby(["excl.icd.b+1_state","excl.any.b+1_state"],dropna=False).size().reset_index(name="N")
        audit["source_N"]=len(discordant)
        audit["pct_of_discordant"]=100*audit.N/max(1,len(discordant))
        audit.assign(trait=trait,dx="excl.any.b+1").to_csv(stage/"excl.any.b+1_discordance.tsv",sep="\t",index=False)
        inputs.to_csv(stage/"ref_any_inputs.tsv",sep="\t",index=False)
        measures.to_csv(stage/"ref_any.tsv",sep="\t",index=False)
        # Each scheduled batch reads a frozen hard link, even during another preparation.
        f.chmod(0o600)
        with (snapshot.parent/"prepare.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            manifest = snapshot.parent/"manifest.json"
            metadata = {"endpoint_sha256":fingerprint, "counts":counts.to_dict("records")}
            if manifest.is_file() and json.loads(manifest.read_text())["endpoint_sha256"] != fingerprint:
                raise ValueError("Inputs changed during this batch; start a fresh plan.")
            if not manifest.is_file():
                temp_manifest = stage/"manifest.new"
                temp_manifest.write_text(json.dumps(metadata))
                os.replace(temp_manifest, manifest)
            if not snapshot.is_file():
                os.link(f, snapshot)
            (stage/"dx_manifest.json").write_text(json.dumps(metadata))
        # Publish only the canonical results/runtime paths.
        for path in stage.iterdir():
            bucket={"phenotypes_LOCAL_ONLY.tsv.gz":"tmp",
                    "dx_manifest.json":"qc"}.get(path.name,"main")
            dest=report if path.name == "date_check.html" else directory/bucket/path.name
            dest.parent.mkdir(parents=True,exist_ok=True)
            os.replace(path,dest)


if __name__ == "__main__":
    main(*sys.argv[1:])
