"""Paired date evidence on a common personal follow-up window; public counts only."""
import json
import numpy as np
import pandas as pd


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
    if "clinical_icd_days" in cohort:
        old=cohort.clinical_icd_days
        for label,mask in (("clinical_ICD_only",old.notna() & icd.isna()),
                           ("aligned_ICD_only",old.isna() & icd.notna()),
                           ("clinical_pre_aligned_post",old.le(0) & icd.gt(0)),
                           ("aligned_pre_clinical_post",icd.le(0) & old.gt(0))):
            add(label,mask.sum(),(old.notna()|icd.notna()).sum())
    return pd.DataFrame(rows)


def source_audit(work,trait):
    from aod import read_meta
    meta=read_meta(work/"metadata.tsv")
    keys=["reference_input_mode","reference_fields_expected","reference_fields_missing",
          "raw_gp2_available","raw_gp3_available","raw_icd9_available","raw_icd10_available",
          "source_inputs","death_date_and_cause_fields","official_maps_available","first_occurrence_maps_version","as_of","audit_limitations"]
    return pd.DataFrame([dict(trait=trait,field=k,value=json.dumps(meta.get(k),ensure_ascii=False)) for k in keys])

