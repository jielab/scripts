"""Are high measured values hidden by otherwise favourable LE8 means?
No disease outcomes enter the percentile definitions or reference selection.
"""
import numpy as np
import pandas as pd
from tails import ratio,ci,div,summary,supported,twins,NAN

def measures(d,fit):
    raw={}
    for k,c,unit in [('BMI','bmi','kg/m2'),('LDL','bb_LDL','mmol/L'),('SBP','sbp','mmHg'),('DBP','dbp','mmHg'),
                     ('nonHDL','nonhdl','mg/dL'),('HbA1c','hba1c_ngsp','%')]:
        x=d[c].to_numpy(float) if c in d else np.full(len(d),np.nan)
        raw[k]=(x,np.isfinite(x)&(x>0),c,unit)
    # Freeze empirical mid-ranks among paired FIT measurements. A union of two
    # marginal upper fifth-percent tails generally covers more than five percent.
    ok=raw['SBP'][1]&raw['DBP'][1]
    ranks=[]
    for k in ['SBP','DBP']:
        x=raw[k][0];a=np.sort(x[fit&ok])
        if a.size>=100:
            ranks.append((np.searchsorted(a,x,'left')+np.searchsorted(a,x,'right'))*.5/len(a))
    raw['BP']=(np.maximum(*ranks) if ranks else np.full(len(d),NAN),ok,'max(SBP,DBP FIT mid-ranks)','fraction')
    return raw

def flags(d,fit):
    raw=measures(d,fit)
    for pct in (95,99):
        valid={};hit={}
        for k,(x,ok,source,unit) in raw.items():
            m=fit&ok&np.isfinite(x)
            c=float(np.quantile(x[m],pct/100)) if m.sum()>=100 else NAN
            valid[k]=ok&np.isfinite(c)
            hit[k]=valid[k]&(x>=c)
            yield k,pct,valid[k],hit[k],dict(source=source,unit=unit,threshold=c,n_fit_valid=m.sum(),
                    fit_tail_n=int((fit&hit[k]).sum()),test_missing=int((d.role.eq('test').to_numpy()&~ok).sum()))
        keys=['BMI','LDL','BP']
        good=np.logical_and.reduce([valid[k] for k in keys])
        count=np.sum([hit[k] for k in keys],axis=0)
        for n,k in [(1,'Any_of_3'),(2,'At_least_2')]:
            flag=good&(count>=n)
            yield k,pct,good,flag,dict(source='BMI, LDL, BP',unit='count',threshold=n,n_fit_valid=(fit&good).sum(),
                      fit_tail_n=int((fit&flag).sum()),test_missing=int((d.role.eq('test').to_numpy()&~good).sum()))

def ratios(r,key,u,pu,v,pv,g,ok):
    value=div(u,v)
    r[key]=value
    if ok and u>0 and v>0:
        se=np.linalg.norm(np.bincount(g,weights=pu/u-pv/v))
        r[key+'_lo'],r[key+'_hi']=value*np.exp(np.array([-1,1])*1.96*se)

def analyze(d,u,pred,adj,out,seed,horizon):
    test=d.role.eq('test').to_numpy(); fit=d.role.eq('fit').to_numpy()
    from cohort import SCORES
    le=d[[k+'.pts' for k in SCORES]].mean(axis=1).to_numpy()
    y=d.case.to_numpy(float)[test]; w=d.w.to_numpy(float)[test]
    g=pd.factorize(d.group[test])[0]
    age=d.age.to_numpy()[test];pg=u['own'][test]
    keys=[d.sex.to_numpy()[test],age//5,np.digitize(pg,[-1,0,1]),np.round(8*le[test],6)]
    pop,pp=ratio(y,w)
    rows=[];matches=[]
    for k,pct,valid,hit,meta in flags(d,fit):
        el=valid[test];a=hit[test]
        marginal,pm=ratio(y,w*el)
        for cut_scope,cut in [('fit',le[fit].mean()),('test_descriptive',le[test].mean())]:
            above=le[test]>=cut
            h=a&above
            ref=el&~a&above
            v,ph=ratio(y,w*h);b,pb=ratio(y,w*ref)
            ok=supported(y[h],w[h],g[h])
            good=ok and supported(y[ref],w[ref],g[ref])
            r=dict(measure=k,percentile=pct,mean_source=cut_scope,LE8_mean=cut,horizon=horizon,**meta,
                   test_n=len(y),test_cases=int(y.sum()),population_risk=pop,eligible_n=int(el.sum()),eligible_risk=marginal,
                   tail_n=int(a.sum()),tail_cases=int(y[a].sum()),tail_share=div(a.sum(),el.sum()),tail_risk=ratio(y,w*a)[0],
                   below_mean_n=int((a&~above).sum()),below_mean_risk=ratio(y,w*(a&~above))[0],
                   peer_n=int(ref.sum()),peer_cases=int(y[ref].sum()),peer_risk=b,
                   **summary(y[h],w[h],g[h]),coverage=h.mean(),recall=div((w*y*h).sum(),(w*y).sum()),p=NAN,
                   status='ok' if good else ('missing_or_insufficient_input' if not el.any() else 'descriptive_sparse'))
            frac,pf=ratio(above,a.astype(float))
            ci(r,'share_at_or_above_mean',frac,pf,g,a.sum()>=30 and len(np.unique(g[a]))>=20,True)
            ci(r,'risk',v,ph,g,ok,True)
            ratios(r,'vs_population',v,ph,pop,pp,g,ok)
            ratios(r,'vs_eligible',v,ph,marginal,pm,g,ok)
            ratios(r,'vs_peer',v,ph,b,pb,g,good)
            ci(r,'risk_difference',v-b,ph-pb,g,good)
            if cut_scope!='fit':r['p']=NAN
            for model,name in [('M1','equal'),('M2','adj_equal'),('M3','adj_equal_pgs'),('M6',adj)]:
                expected,pe=ratio(pred[name],w*h)
                r['predicted_'+model]=expected
                ratios(r,'OE_'+model,v,ph,expected,pe,g,ok)
            rows.append(r)
            if cut_scope=='fit':
                result=twins(y,w,g,h,ref,keys,age,pg,le[test],seed)
                for prefix in ['diff_','mean_abs_gap_']:result[prefix+'LE8']=result.pop(prefix+'other7_mean',NAN)
                matches.append(dict(measure=k,percentile=pct,LE8_mean=cut,horizon=horizon,**result))
    pd.DataFrame(rows).to_csv(out/'tail_masked.csv',index=False)
    pd.DataFrame(matches).to_csv(out/'tail_masked_pairs.csv',index=False)
