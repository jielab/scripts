"""Source-specific timing, treatment context and joint baseline discordance."""
from pathlib import Path
import hashlib
import os
import tempfile

import numpy as np
import pandas as pd

from file_lock import file_lock

SOURCES = {"SRD":"src_srd_days","GP":"src_gp_days","Lipid Rx":"src_lipid_rx_days",
           "ICD-10":"icd_days","UKB REF":"ref_days","Mapped FOD":"any_first_days"}
INTERVALS = ("< -5 y","-5 to -1 y","-365 to -1 d","Day 0","1 to 90 d","91 to 365 d","1 to 5 y","> 5 y")


def rx_offsets(cohort, phe, cache):
    """Read UKB raw prescribing once across traits. BNF 2.12 is treatment context."""
    paths = [Path(phe)/"rap/raw"/(s+ext) for s in ("gp_scripts","gp_script") for ext in (".tsv.gz",".tsv")]
    src = next((p for p in paths if p.is_file()), None)
    missing = pd.DataFrame(index=cohort.index, columns=["src_lipid_rx_days","src_any_rx_days"], dtype=float)
    if src is None:
        return missing, "raw GP prescribing unavailable"
    from dx_dates import SPECIAL
    ident = cohort.eid.astype(str)
    birth = pd.Series(pd.to_datetime(cohort.birth_date,errors="coerce").values,index=ident)
    sig = hashlib.sha256((str(src.resolve())+str((src.stat().st_size,src.stat().st_mtime_ns))+"bnf-v2").encode()
                         +pd.util.hash_pandas_object(birth,index=True).values.tobytes()).hexdigest()[:24]
    cache=Path(cache); cache.mkdir(parents=True,exist_ok=True)
    path=cache/(sig+".tsv.gz")
    with file_lock(cache/(sig+".lock")):
        if not path.is_file():
            cols=pd.read_csv(src,sep="\t",nrows=0).columns
            if not {"eid","bnf_code","issue_date"}<=set(cols):
                raise ValueError(f"Expected eid, bnf_code and issue_date in {src}")
            earliest=None
            for chunk in pd.read_csv(src,sep="\t",dtype=str,usecols=["eid","bnf_code","issue_date"],chunksize=600000):
                chunk=chunk[chunk.eid.isin(birth.index)].copy()
                dates=chunk.issue_date.str.strip()
                iso=pd.to_datetime(dates,format="%Y-%m-%d",errors="coerce")
                dates=iso.fillna(pd.to_datetime(dates,format="%d/%m/%Y",errors="coerce"))
                dates=dates.mask(dates.isin(pd.to_datetime(SPECIAL)) | dates.lt(chunk.eid.map(birth)))
                bnf=chunk.bnf_code.fillna("").str.strip()
                lipid=bnf.str.match(r"^(0212|0?2\.12(?:\.|$))")
                part=pd.DataFrame(dict(eid=chunk.eid,any_rx=dates,lipid_rx=dates.where(lipid))).groupby("eid").min()
                earliest=part if earliest is None else pd.concat([earliest,part]).groupby(level=0).min()
            if earliest is None:
                earliest=pd.DataFrame(columns=["any_rx","lipid_rx"],index=pd.Index([],name="eid"))
            with tempfile.NamedTemporaryFile(dir=cache,suffix=".gz",delete=False) as f:
                tmp=Path(f.name)
            try:
                earliest.to_csv(tmp,sep="\t",compression="gzip"); os.replace(tmp,path)
            finally:
                tmp.unlink(missing_ok=True)
    rx=pd.read_csv(path,sep="\t",dtype={"eid":str}).set_index("eid")
    baseline=pd.to_datetime(cohort.date_attend,errors="coerce")
    for k in ("lipid_rx","any_rx"):
        missing["src_"+k+"_days"]=(pd.to_datetime(ident.map(rx[k]),errors="coerce")-baseline).dt.days
    return missing,"raw GP scripts; BNF 2.12 lipid-regulating drugs"


def date_tables(d):
    valid=d.any_followup_days.ge(0) & ~d.icd_state.eq("invalid_followup")
    d=d[valid].copy()
    times={k:d[v].where(d[v].le(d.any_followup_days)) for k,v in SOURCES.items()}
    rows=[]; pairs=[]; history=[]; treatment=[]
    incident=d.icd_state.eq("incident")
    early=incident & d.icd_days.between(1,365); prior=d.ref_state.eq("prevalent")
    populations={"All":pd.Series(True,index=d.index),"First-year ICD":early,
                 "ICD incident / REF prevalent":incident & prior}
    for pop,mask in populations.items():
        for k,s in times.items():
            a=s[mask]
            bins=pd.cut(a,[-np.inf,-1827,-366,-1,0,90,365,1826,np.inf],labels=INTERVALS)
            for level,n in bins.value_counts(sort=False).items():
                rows.append(dict(population=pop,source=k,interval=str(level),N=int(n),dated=int(a.count()),eligible=len(a)))
            for l,t in times.items():
                if k==l:continue
                v=a-t[mask]; both=v.notna(); n=int(both.sum())
                pairs.append(dict(population=pop,source=k,other=l,eligible=len(a),both=n,
                    only_source=int((a.notna() & t[mask].isna()).sum()),median_days=v.median() if n else np.nan,
                    q25=v.quantile(.25) if n else np.nan,q75=v.quantile(.75) if n else np.nan,
                    same_day=int(v.eq(0).sum()),pre_vs_post=int((a.le(0) & t[mask].gt(0)).sum())))
        for field in ("baseline_lipid_i0","baseline_bp_i0","baseline_dm_i0"):
            for val,lab in ((0,"nonuser"),(1,"user"),(-1,"unknown")):
                status=d[field].fillna(-1)
                treatment.append(dict(population=pop,field=field,response=lab,N=int((mask & status.eq(val)).sum()),eligible=int(mask.sum())))
    for key,mask in (("Days 1–365",early),("After day 365",incident & d.icd_days.gt(365))):
        for state,n in d.loc[mask,"ref_state"].value_counts().items():
            history.append(dict(ICD_period=key,REF_state=state,N=int(n),ICD_incident=int(mask.sum())))
    # Recurrent, observed joint patterns in the first ICD year, each shared by at least five people.
    # Keep eligibility counts for rare combinations without exporting individual calendars.
    dt=pd.DataFrame({k:pd.cut(t[early],[-np.inf,-1827,-366,-1,0,90,365,1826,np.inf],
                              labels=INTERVALS).astype("string").fillna("Undated") for k,t in times.items()})
    patterns=dt.value_counts().rename("N").reset_index()
    patterns=patterns[patterns.N>=5].copy()
    patterns["REF_history"]=np.where(patterns["UKB REF"].isin(INTERVALS[:4]),"On/before baseline","Other or undated")
    return {"source_patterns":patterns,"source_intervals":pd.DataFrame(rows),"pairwise_dates":pd.DataFrame(pairs),
            "baseline_discordance":pd.DataFrame(history),"baseline_treatment":pd.DataFrame(treatment)}
