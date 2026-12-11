"""Convert a UKB baseline/repeat RAP table to visit-labelled values for the CAD analysis."""
import argparse
from pathlib import Path
import re
import os
import tempfile
import numpy as np
import pandas as pd


def field_map(cols):
    out={}
    for col in cols:
        m=re.fullmatch(r"(?:participant\.)?p?(\d+)_i([01])(?:_a0)?",col)
        if m:
            key=m.group(1),int(m.group(2))
            if key in out:raise ValueError(f"Two input columns for {key}")
            out[key]=col
    return out


def load(a):
    cols=pd.read_csv(a.wide,sep="\t",nrows=0).columns
    ids=next((c for c in ["eid","participant.eid"] if c in cols),None)
    if not ids:raise ValueError("Wide table requires eid")
    fields=field_map(cols)
    mappings=[]
    selected=set(a.markers.split(",")) if a.markers else None
    for source,name in pd.read_csv(a.map,sep="\t",dtype=str,header=None,usecols=[0,1]).itertuples(index=False,name=None):
        if selected and name not in selected:continue
        if a.map.stem.lower()=="bbc" and (not str(name).startswith(("bb_","bc_")) or re.search(r"^bb_(UACR|UALB|UCRE|UK|UNA)($|_)|urine|urinary|assessed|_flag|_date",str(name),re.I)):continue
        parts=[re.sub(r"^p","",f.strip()) for f in str(source).split("/")]
        available=len(parts) in (1,2) and all((f,i) in fields for f in parts for i in (0,1))
        if available:mappings.append((name,parts))
    if not mappings:raise ValueError("No mapped marker has observations columns at both visits")
    if len({x[0] for x in mappings})!=len(mappings):raise ValueError("Duplicate mapped marker names")
    days_path=a.visits or a.wide
    vcols=pd.read_csv(days_path,sep="\t",nrows=0).columns
    di=next((c for c in ["eid","participant.eid"] if c in vcols),None)
    df=field_map(vcols)
    if not di or any(("53",i) not in df for i in (0,1)):raise ValueError("Provide repeat and baseline dates as p53_i0 and p53_i1 using --visits")
    b,r=[df["53",i] for i in (0,1)]
    times=pd.read_csv(days_path,sep="\t",usecols=[di,b,r],dtype={di:str}).set_index(di,verify_integrity=True)
    days=(pd.to_datetime(times[r],errors="raise")-pd.to_datetime(times[b],errors="raise")).dt.days.dropna()
    days=days[days.gt(0)]
    cases=pd.read_csv(a.analysis_root/"cvd_cad/aod/tmp/phenotypes_LOCAL_ONLY.tsv.gz",sep="\t",dtype={"eid":str},usecols=["eid","icd_state","icd_days","any_followup_days"])
    c=cases[cases.icd_state.eq("incident") & cases.icd_days.gt(0) & cases.icd_days.le(cases.any_followup_days)].set_index("eid",verify_integrity=True)
    days=days[days.lt(c.icd_days.reindex(days.index))]
    usecols={fields[f,i] for _,parts in mappings for f in parts for i in (0,1)}|{ids}
    a.out.parent.mkdir(exist_ok=True,parents=True)
    with tempfile.NamedTemporaryFile(dir=a.out.parent,delete=False) as fp:tmp=Path(fp.name)
    try:
        with tmp.open("w") as fp:
            fp.write("eid\tmarker\tvisit_days\tvalue\n")
            seen=set()
            for x in pd.read_csv(a.wide,sep="\t",usecols=list(usecols),dtype={ids:str},chunksize=1200,low_memory=False):
                x=x[x[ids].isin(days.index)].set_index(ids,verify_integrity=True)
                if seen.intersection(x.index):raise ValueError("Duplicated ID in the repeat export")
                seen.update(x.index)
                if x.empty:continue
                for name,parts in mappings:
                    vals=[]
                    for i in (0,1):
                        v=pd.to_numeric(x[fields[parts[0],i]],errors="coerce")
                        if len(parts)==2:
                            denom=pd.to_numeric(x[fields[parts[1],i]],errors="coerce")
                            v=v.where(v.ge(0))/denom.where(denom.gt(0))
                        vals.append(v)
                    keep=np.isfinite(vals[0])&np.isfinite(vals[1])
                    if not keep.any():continue
                    for i,v in enumerate(vals):
                        v=v[keep]
                        pd.DataFrame(dict(eid=v.index,marker=a.prefix+name,visit_days=days.loc[v.index].values if i else 0,value=v.values)).to_csv(fp,index=False,header=False,sep="\t")
        os.replace(tmp,a.out)
    finally:tmp.unlink(missing_ok=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--wide",type=Path,required=True,help="Tab-delimited RAP table with p<FIELD>_i0 and p<FIELD>_i1 measurements")
    p.add_argument("--map",type=Path,required=True,help="common/met.lst or common/bbc.lst")
    p.add_argument("--analysis-root",type=Path,required=True)
    p.add_argument("--visits",type=Path,help="Optional separate table containing eid,p53_i0,p53_i1")
    p.add_argument("--prefix",default="",help="Use met/ for NMR")
    p.add_argument("--markers",help="Optional comma-separated source-map marker names")
    p.add_argument("--out",type=Path,required=True)
    load(p.parse_args())
