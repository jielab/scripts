"""Freeze one ICD-10 endpoint, using official REF evidence to mask discordant controls."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import gzip
import tempfile

import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
RULE="ICD10_REF_mask_v1"


def classify(data, trait, cutoff):
    d=data.reset_index(drop=True)
    if d.eid.isna().any() or d.eid.astype(str).str.strip().eq("").any() or d.eid.duplicated().any():
        raise ValueError("Expected one row per participant with a valid eid")
    def dates(key):
        return pd.to_datetime(d[key],format="%Y-%m-%d",errors="coerce")
    def invalid(key):
        return d[key].notna() & dates(key).isna() | d.get("invalid_"+key,False)
    start,birth=dates("date_attend"),dates("birth_date")
    end=pd.concat([dates("date_death"),dates("date_lost"),pd.Series(pd.Timestamp(cutoff),index=d.index)],axis=1).min(axis=1)
    valid=start.notna() & ((birth<=start) | birth.isna()) & (start<=end)
    for key in ("birth_date","date_death","date_lost"):
        valid &= ~invalid(key)
    def evidence(source):
        f=f"fod_{source}_{trait}"
        dt=dates(f)
        count=pd.to_numeric(d[f"cnt_{source}_{trait}"],errors="coerce")
        bad=invalid(f) | (dt<birth)
        # Missing date plus zero count is a documented negative. Missing both is unknown.
        unresolved=bad | (dt.isna() & (count.isna() | count.ne(0)))
        return dt, unresolved, dt.notna() & ~bad & dt.le(end)
    icd,icd_unknown,icd_pos=evidence("icd10")
    _,ref_unknown,ref_pos=evidence("ref")
    ref_undated=ref_unknown & pd.to_numeric(d[f"cnt_ref_{trait}"],errors="coerce").gt(0)
    state=pd.Series(np.select([~valid,icd_unknown,icd_pos & icd.le(start),icd_pos,ref_pos,ref_undated,ref_unknown],
        ["invalid_followup","uncertain_icd","prevalent","incident","ref_only","ref_only_undated","uncertain_ref"],default="control"),index=d.index)
    risk=state.isin(["incident","control"])
    out=pd.DataFrame({"eid":d.eid.astype(str),"icd":icd.where(state.isin(["prevalent","incident"])),
                      "icd_state":state,"icd_Yt2e":state.eq("incident").astype(float).where(risk),
                      "icd_t2e":((icd.where(state.eq("incident"),end)-start).dt.days/365.25).where(risk)})
    return out


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--Y",required=True); p.add_argument("--ygb-phe",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True);p.add_argument("--r-bin",required=True)
    a=p.parse_args()
    os.umask(0o077)
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=a.output.parent) as td:
        work=Path(td)
        subprocess.run([a.r_bin,str(HERE/"icd_fields.R"),str(a.ygb_phe/"Rdata/all.rds"),a.Y,td,str(HERE.parents[1]/"0f")],check=True)
        cutoff=(work/"followup.txt").read_text().strip()
        frame=classify(pd.read_csv(work/"fields.tsv",sep="\t",dtype={"eid":str},low_memory=False),a.Y,cutoff)
        raw=work/"endpoint.tsv"
        frame.to_csv(raw,index=False,sep="\t",date_format="%Y-%m-%d")
        h=hashlib.sha256((RULE+"\n"+a.Y+"\n"+cutoff+"\n").encode())
        with raw.open("rb") as src,gzip.open(work/"endpoint.gz","wb") as dest:
            for block in iter(lambda:src.read(1<<20),b""):
                h.update(block);dest.write(block)
        counts=frame.icd_state.value_counts().to_dict()
        available=sum(counts.get(k,0) for k in ("incident","prevalent","control"))
        summary=dict(trait=a.Y,dx="icd",rule=RULE,followup_end=cutoff,cohort_N=len(frame),
                     unavailable=len(frame)-available,endpoint_sha256=h.hexdigest(),**counts)
        (work/"manifest.json").write_text(json.dumps(dict(counts=[summary]),indent=2)+"\n")
        os.replace(work/"endpoint.gz",a.output)
        os.replace(work/"manifest.json",a.output.with_name("manifest.json"))
        print(json.dumps(summary),flush=True)

if __name__=="__main__":
    main()
