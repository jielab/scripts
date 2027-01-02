"""First dated IDP visit, pre-visit state and incident risk from that date only."""
import datetime as dt
from contextlib import closing
import json,re,sqlite3
from pathlib import Path
import numpy as np
import pandas as pd
from dynamics import code_filter

# YGB field IDs. Avoid derived distensibility (includes cuff pressure), indexed
# quantities and pooling different cardiac segmentation protocols by default.
IDP={'22407':'VAT','22408':'ASAT','22409':'thigh_muscle','25009':'brain_norm',
     '25010':'brain_volume','25781':'WMH','24100':'LV_EDV','24101':'LV_ESV',
     '24102':'LV_SV','24103':'LV_EF','24105':'LV_mass','24106':'RV_EDV','24107':'RV_ESV',
     '24108':'RV_SV','24109':'RV_EF','24110':'LA_max','24111':'LA_min','24112':'LA_SV',
     '24113':'LA_EF','24114':'RA_max','24115':'RA_min','24116':'RA_SV','24117':'RA_EF',
     '24118':'ascending_aorta_max','24119':'ascending_aorta_min',
     '24121':'descending_aorta_max','24122':'descending_aorta_min'}
def image_map(path):
    allowed={'p'+k:v for k,v in IDP.items()}
    allowed.update({v:v for v in IDP.values()})
    if path:
        tab=pd.read_csv(path,sep='\t',dtype=str)
        if not {'field','label'}<=set(tab) or tab[['field','label']].isna().any().any() or tab.field.duplicated().any():
            raise ValueError('IDP map must contain unique field and label TSV columns')
        allowed={}
        for a,b in zip(tab.field,tab.label):
            if not re.fullmatch(r'[A-Za-z0-9_.-]+',a) or not re.fullmatch(r'[A-Za-z0-9_.-]+',b) or re.search(
              r'(?i)(disease|date|diagnos|ICD|batch|death|^p(4080|4079|24120|24123|53|31|21003)$|SBP|DBP|distensibility|^BP$|pressure|event|outcome)',a+' '+b) or a in ('p4080','p4079','p24120','p24123','p53','p31','p21003'):
                raise ValueError('Unsafe IDP map entry: '+a)
            allowed[a]=b
    return allowed

def days(s):
    return pd.to_datetime(s,errors='coerce').to_numpy(dtype='datetime64[D]').astype('int64')

def extract(d,good,o,tables):
    root=Path(o.flux_root)
    path=root/'cohort.sqlite'
    audit=dict(base_n=len(d),assayed_n=int(good.sum()),horizon=o.image_years)
    tables['scan_flow'].append(audit)
    if not path.is_file():
        audit['status']='missing_flux_database'
        return None
    y=o.endpoint['trait']
    allowed=image_map(o.idp_map)
    epoch=dt.date(1970,1,1)
    end=(dt.date.fromisoformat(str(o.study_end)[:10])-epoch).days
    mapping={str(v):j for j,v in enumerate(d.eid)}
    base=days(d.date_attend)
    first={}
    counts={}
    with closing(sqlite3.connect(path.resolve().as_uri()+'?mode=ro',uri=True)) as db:
        query="""SELECT o.eid,o.day,o.values_json,p.baseline_day,p.exit_day,p.death_day
        FROM observations o JOIN participants p ON o.eid=p.eid WHERE o.modality='img'
        AND o.day>p.baseline_day AND o.day<p.exit_day AND
        (p.death_day IS NULL OR o.day<p.death_day) ORDER BY o.eid,o.day"""
        for eid,day,payload,b,exitday,death in db.execute(query):
            i=mapping.get(str(eid))
            if i is None or i in first or base[i]!=b or not good[i]:continue
            v={}
            for key,value in json.loads(payload).items():
                key=key.removeprefix('img:')
                counts[key]=counts.get(key,0)+1
                if key not in allowed:continue
                try:f=float(value)
                except (TypeError,ValueError):continue
                if not np.isfinite(f) or (key.removeprefix('p') in IDP and f<0):continue
                label=allowed[key]
                if label in v:raise ValueError('Duplicate IDP mapping: '+label)
                v[label]=f
            if v:first[i]=(day,v,exitday,death)
        tables['scan_dictionary'] += [dict(field=k,label=allowed.get(k,''),records_seen=v,allowed=k in allowed)
                                      for k,v in sorted(counts.items())]
        audit['dated_usable']=len(first)
        if not first:
            audit['status']='no_aligned_postbaseline_IDPs'
            return None
        idx=np.asarray(sorted(first))
        date=np.array([first[i][0] for i in idx],int)
        gap=(date-base[idx])/365.25
        im=pd.DataFrame([first[i][1] for i in idx]).sort_index(axis=1)
        risk=d.iloc[idx].copy().reset_index(drop=True)
        prior=(risk.time.to_numpy()<=gap+1.e-8)
        if o.history=='linked':
            for src in ['ref','icd9','gp','srd']:
                k='fod_'+src+'_'+y
                if k in risk:
                    v=pd.to_datetime(risk[k],errors='coerce')
                    prior|=v.notna().to_numpy()&(days(v)<=date)
        # All pre-landmark target codes exclude the participant. No post-scan
        # clinical evidence enters the history or index selection.
        blocked=code_filter(o.endpoint['icd10'],y)
        H=np.zeros((len(idx),10),np.float32)
        ids={str(v):j for j,v in enumerate(risk.eid)}
        for eid,day,code in db.execute('SELECT eid,day,code FROM events WHERE day<=?',(int(date.max()),)):
            j=ids.get(str(eid))
            if j is None or day>date[j]:continue
            code=str(code).upper()[:3]
            if code in blocked:prior[j]=True;continue
            if day>=date[j] or not re.fullmatch('[A-Z][0-9]{2}',code):continue
            k={'I':0,'E':1,'N':2,'J':3}.get(code[0],4)
            H[j,k]+=np.exp((day-date[j])/(3*365.25))
            H[j,k+5]+=np.exp((day-date[j])/182.625)
    enough=(end-date)>=int(np.ceil(365.25*o.image_years))
    keep=~prior&enough
    audit.update(prior_or_stopped=int(prior.sum()),late_scan=int((~enough&~prior).sum()),eligible=int(keep.sum()))
    if not keep.any():
        audit['status']='no_supported_landmark'
        return None
    # Event times are days from the clinical recruitment origin. Recompute all
    # horizon flags; never reuse baseline case status or censoring weights.
    risk['time']=risk.time-gap
    risk['age']=risk.age+gap
    risk['elapsed']=gap
    risk['case']=(risk.event.eq(1)&risk.time.le(o.image_years)).astype(int)
    risk['competing']=risk.died&risk.time.le(o.image_years)&(o.death=='competing')
    risk['control']=risk.time.ge(o.image_years)&risk.case.eq(0)|risk.competing
    audit.update(status='ok',events=int(risk.case[keep].sum()),median_gap=float(np.median(gap[keep])),
                 fields=im.shape[1],first_day=str(epoch+dt.timedelta(days=int(date[keep].min()))),
                 last_day=str(epoch+dt.timedelta(days=int(date[keep].max()))))
    return (idx[keep],risk.loc[keep].reset_index(drop=True),im.loc[keep].reset_index(drop=True),np.log1p(H[keep]))
