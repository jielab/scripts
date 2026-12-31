"""Fixed and fit-defined tails. No test-driven choice of a cutoff or a matching rule.
All probabilities use the existing horizon and censoring weights. Full-cohort
counts for fixed rules are descriptive only. Never write row IDs or pair IDs.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binomtest, norm
from scipy.special import expit, logit
from metrics import platt
from cohort import SCORES
from predict import logistic, curve

ZERO=[k+'_zero' for k in SCORES]
RAW={'bmi':('bmi',1),'bb_LDL':('nonhdl',1),'sbp':('bp',1),'dbp':('bp',1),'hba1c_ngsp':('hba1c',1),
     'nonhdl':('nonhdl',1),'pa_mins':('pa',-1),'sleep_short':('sleep',-1),'sleep_long':('sleep',1)}
TARGET=ZERO+['any_zero','two_zero','three_zero','BMI_BP_zero','mean_lt50','mean_lt50_highPGS','LE8_p01','LE8_p05']+[k+'_tail01' for k in RAW]+[k+'_tail05' for k in ['bmi','bb_LDL','sbp','dbp','nonhdl','hba1c_ngsp']]
NAN=float('nan')

def focus(key):
    if key in ZERO:return key[:-5]
    if '_tail' in key:return RAW[key.split('_tail')[0]][0]
    return None

def rules(d,u):
    fit=d.role.eq('fit').to_numpy()
    points=d[[k+'.pts' for k in SCORES]].to_numpy(float)
    total=points.sum(axis=1)
    z=u['zero']
    a=np.ones(len(d),bool)
    q=np.quantile(u['own'][fit],.8)
    specs=[('any_zero',a,z>=1,1),('two_zero',a,z>=2,2),('three_zero',a,z>=3,3),
           ('BMI_BP_zero',a,(points[:,4]==0)&(points[:,7]==0),0),('mean_lt50',a,total<400,50),
           ('mean_lt50_highPGS',a,(total<400)&(u['own']>=q),q)]
    specs += [(k+'_zero',a,points[:,j]==0,0) for j,k in enumerate(SCORES)]
    # Preserve all ties. A discrete bottom percentile can flag far more than 1%.
    for level in (1,5):
        for field,v in list(zip(SCORES,points.T))+[('LE8',total/8)]:
            cut=np.quantile(v[fit],level/100)
            specs.append((field+'_p%02d'%level,a,v<=cut,cut))
        for key,(comp,direction) in RAW.items():
            field='sleep_duration' if key.startswith('sleep_') else key
            raw=d[field].to_numpy(float) if field in d else np.full(len(d),NAN)
            valid=np.isfinite(raw)&((raw>=0) if field=='pa_mins' else (raw>0))
            if field=='sleep_duration':valid &= raw<=24
            cut=np.quantile(raw[fit&valid],1-level/100 if direction==1 else level/100) if (fit&valid).sum()>=100 else NAN
            specs.append((key+'_tail%02d'%level,valid&np.isfinite(cut),direction*raw>=direction*cut,cut))
    return {key:(ok,ok&yes,t) for key,ok,yes,t in specs},points,total

def div(a,b):
    return a/b if b>0 else NAN

def summary(y,w,g):
    return dict(n=len(w),events=int(y.sum()),controls=int(((y==0)&(w>0)).sum()),
                censored=int((w==0).sum()),families=len(np.unique(g)))

def supported(y,w,g):
    return (len(y)>=30 and len(np.unique(g))>=20 and
            all(len(np.unique(g[(y==v)&(w>0)]))>=5 for v in [0,1]))

def ratio(x,w):
    den=w.sum()
    if not den:return NAN,np.zeros_like(w,dtype=float)
    r=(x*w).sum()/den
    return r,w*(x-r)/den

def ci(row,key,point,phi,group,ok,prob=False):
    row[key]=point
    if not ok or not np.isfinite(point):return
    psi=np.bincount(group,weights=phi)
    se=np.linalg.norm(psi)
    if not np.isfinite(se) or se<=0:return
    if prob:
        if not 0<point<1:return
        lo,hi=expit(logit(point)+np.array([-1,1])*1.96*se/(point*(1-point)))
    else:
        lo,hi=point-1.96*se,point+1.96*se
    row[key+'_lo']=lo
    row[key+'_hi']=hi
    if key in ('risk_difference','ppv_difference','brier_gain'):
        row['p']=2*norm.sf(abs(point/se))

def rate(y,w,g,h):
    r=summary(y[h],w[h],g[h])
    a,pa=ratio(y,w*h)
    b,pb=ratio(y,w*(~h))
    base,_=ratio(y,w)
    recall,pr=ratio(h,w*y)
    good=supported(y[h],w[h],g[h])
    both=good and supported(y[~h],w[~h],g[~h])
    r.update(status='ok' if both else ('empty' if not h.any() else 'descriptive_sparse'),
             eligible_n=len(y),eligible_events=int(y.sum()),coverage=div(h.sum(),len(y)),
             base_risk=base,lift=div(a,base),other_risk=b,RR=div(a,b),p=NAN,
             specificity=div(w[(~h)&(y==0)].sum(),w[y==0].sum()),
             observed_event_fraction=div(r['events'],r['n']),events_missed=int(y[~h].sum()))
    ci(r,'PPV',a,pa,g,good,True)
    ci(r,'recall',recall,pr,g,good,True)
    ci(r,'risk_difference',a-b,pa-pb,g,both)
    return r

def topk(score,k):
    # Fractional ties represent random selection at the boundary in expectation.
    if not 0<k<len(score):return np.full(len(score),float(k>0))
    level=np.partition(score,len(score)-k)[len(score)-k]
    z=(score>level).astype(float)
    z[score==level]=(k-z.sum())/(score==level).sum()
    return z

def budget(y,w,g,h,s):
    a,pa=ratio(y,w*h)
    b,pb=ratio(y,w*s)
    k=h.sum()
    r=dict(alerts=int(k),N=len(h),PPV_rule=a,PPV_model=b,
           overlap=(s*h).sum(),recall_model=div((y*w*s).sum(),(y*w).sum()),
           recall_rule=div((y*w*h).sum(),(y*w).sum()),p=NAN)
    # Keep the test-set budget fixed. CI conditional on the two realized selections.
    ok=0<k<len(h) and supported(y[h],w[h],g[h]) and supported(y[s>0],w[s>0],g[s>0])
    r['status']='ok' if ok else 'descriptive_sparse'
    ci(r,'ppv_difference',a-b,pa-pb,g,ok)
    for threshold in (.05,.10,.20):
        vec=w*(y-(1-y)*threshold/(1-threshold))
        r['net_per1000_rule_minus_model_at_'+str(round(100*threshold))]=1000*div(np.sum((h-s)*vec),w.sum())
    return r

def pair_indices(arm,ref,keys,age,pgs,g,seed):
    """1:1 coarsened exact matches. No outcomes used or reused families within a comparison."""
    if (arm&ref).any():raise ValueError('Overlapping arms')
    rng=np.random.default_rng(seed)
    if not arm.any() or not ref.any():return np.array([],int),np.array([],int)
    ids=np.zeros(len(g),int)
    valid=arm|ref
    ids[valid]=pd.MultiIndex.from_arrays([v[valid] for v in keys]).factorize()[0]
    pools={}
    for i in np.flatnonzero(ref):pools.setdefault(ids[i],[]).append(i)
    used=set()
    left=[];right=[]
    for i in rng.permutation(np.flatnonzero(arm)):
        if g[i] in used:continue
        c=pools.get(ids[i],[])
        j=min((j for j in c if g[j] not in used and g[j]!=g[i]),
              key=lambda j:abs(age[i]-age[j])/5+abs(pgs[i]-pgs[j]),default=None)
        if j is None:continue
        left.append(i);right.append(j)
        used.update((g[i],g[j]))
    return np.array(left,int),np.array(right,int)

def twins(y,w,g,h,ref,keys,age,pgs,rest,seed):
    l,r=pair_indices(h,ref,keys,age,pgs,g,seed)
    keep=(w[l]>0)&(w[r]>0)
    a=y[l[keep]];b=y[r[keep]]
    only1=int(((a==1)&(b==0)).sum());only0=int(((a==0)&(b==1)).sum())
    v=dict(flagged=int(h.sum()),pool=int(ref.sum()),pairs=len(l),unmatched=int(h.sum()-len(l)),
           retention=div(len(l),h.sum()),known_pairs=len(a),both=int((a*b).sum()),
           flag_only=only1,reference_only=only0,neither=int(((1-a)*(1-b)).sum()),
           exact_p=binomtest(only1,only1+only0).pvalue if only1+only0 else NAN,
           p=NAN,status='no_pairs' if not len(l) else 'descriptive_sparse')
    for name,x in [('age',age),('PGS',pgs),('other7_mean',rest)]:
        if len(l):
            v['mean_abs_gap_'+name]=np.abs(x[l]-x[r]).mean()
            v['diff_'+name]=(x[l]-x[r]).mean()
    u,pu=ratio(y[l],w[l]);z,pz=ratio(y[r],w[r])
    ok=all(supported(y[k],w[k],g[k]) for k in (l,r)) and only1+only0>=10
    v.update(flag_risk=u,reference_risk=z)
    ci(v,'risk_difference',u-z,pu-pz,np.arange(len(l)),ok)
    if ok and np.isfinite(v['p']):v['status']='ok'
    return v

def clinical(d,u,pred,adj,out,seed):
    specs,points,total=rules(d,u)
    test=d.role.eq('test').to_numpy()
    g=pd.factorize(d.group)[0]
    y=d.case.to_numpy(float);w=d.w.to_numpy(float)
    ages=d.age.to_numpy();pg=u['own'];sex=d.sex.to_numpy()

    strata=[sex,ages//5,np.digitize(pg,[-1,0,1])]
    rows=[];ranks=[];pairs=[];grad=[]
    for key,(ok,h,t) in specs.items():
        for scope,m in [('test',test&ok),('full_descriptive',ok)]:
            if scope!='test' and key not in ZERO+['any_zero','two_zero','three_zero','BMI_BP_zero','mean_lt50']:continue
            rec=rate(y[m],w[m],g[m],h[m])
            if scope!='test':rec['p']=NAN
            rec.update(rule=key,cutoff=t,scope=scope,missing=int((~ok&(test if scope=='test' else True)).sum()))
            if not ok.any():rec['status']='missing_input'
            rows.append(rec)
        if key not in TARGET:continue
        m=test&ok
        for name,score in [('M3',pred['adj_equal_pgs']),('M6',pred[adj])]:
            sel=topk(score[ok[test]],int((m&h).sum()))
            result=budget(y[m],w[m],g[m],h[m],sel)
            ranks.append(dict(rule=key,model=name,**result))
        field=focus(key)
        rest=(total-points[:,SCORES.index(field)])/7 if field else total/8
        if field:
            for binname,cell in [('below60',rest<60),('60_to_lt80',(rest>=60)&(rest<80)),('80_plus',rest>=80)]:
                q=m&h
                rec=rate(y[q],w[q],g[q],cell[q])
                rec.pop('p',None)
                grad.append(dict(rule=key,other_seven=binname,**rec))
        if not field and key not in ('any_zero','two_zero','three_zero','BMI_BP_zero'):continue
        ref=m&~h
        if key in ('two_zero','three_zero'):ref &= u['zero']==0
        if key=='BMI_BP_zero':ref &= (u['x'][:,4]!=1)&(u['x'][:,7]!=1)
        designs=[('demographic_PGS',ref,strata),('same_total',ref,strata+[np.round(total,6)])]
        if field:
            designs+=[('other7_band',ref,strata+[rest//5]),
                      ('exact7',ref,strata+[d[k+'.pts'].to_numpy() for k in SCORES if k!=field])]
            if '_tail' in key:
                designs.append(('same_score_category',ref,strata+[points[:,SCORES.index(field)],rest//5]))
        for design,pool,keys in designs:
            rec=twins(y,w,g,m&h,pool,keys,ages,pg,rest,seed)
            if not field:
                for tag in ['diff_','mean_abs_gap_']:rec[tag+'LE8_mean']=rec.pop(tag+'other7_mean',NAN)
            pairs.append(dict(rule=key,match=design,**rec))
    for name,v in [('rates',rows),('budget',ranks),('twins',pairs),('other7',grad)]:
        pd.DataFrame(v).to_csv(out/('tail_'+name+'.csv'),index=False)

def fit_probs(X,y,w,fit,cal,test):
    if min((y[fit]* (w[fit]>0)).sum(),((1-y[fit])*(w[fit]>0)).sum())<30:return None
    if min((y[cal]*(w[cal]>0)).sum(),((1-y[cal])*(w[cal]>0)).sum())<10:return None
    z=np.zeros(len(y))
    z[cal|test]=logistic(X,y,w,fit,cal|test,C=.05)
    ic,sl=platt(y[cal],w[cal],z[cal])
    if not np.isfinite([ic,sl]).all() or sl<=0:return None
    return expit(ic+sl*np.clip(z,-25,25))

def compare(y,w,g,h,p,q):
    r=summary(y[h],w[h],g[h])
    r.update(status='no_training_support' if p is None or q is None else 'descriptive_sparse',p=NAN)
    if p is None or q is None or not r['n'] or w[h].sum()==0:return r
    y,w,g,p,q=(x[h] for x in [y,w,g,p,q])
    gain,phi=ratio((p-y)**2-(q-y)**2,w)
    ok=supported(y,w,g)
    r.update(observed=ratio(y,w)[0],pred_base=ratio(p,w)[0],pred_new=ratio(q,w)[0],
             Brier_base=ratio((p-y)**2,w)[0],Brier_new=ratio((q-y)**2,w)[0],status='ok' if ok else 'descriptive_sparse')
    ci(r,'brier_gain',gain,phi,g,ok)
    for a in (.05,.10,.20):
        v=(q>=a).astype(float)-(p>=a)
        r['gain_net_per1000_at_'+str(round(100*a))]=1000*ratio(v*(y-(1-y)*a/(1-a)),w)[0]
    return r

def incremental(d,u,out,assays):
    """Secondary sufficiency checks. YS features do not enter M1-M6.
    Discovery <300 is excluded from supervised outcome fits for assay checks.
    Only paired comparisons on identical participants are interpretable.
    """
    specs,points,total=rules(d,u)
    rows=[];code=d.role_code.to_numpy()
    w0=d.w.to_numpy(float);y0=d.case.to_numpy(float)
    g0=pd.factorize(d.group)[0]
    sets={'clinical':(np.arange(len(d)),None),**assays}
    if {'prot','met'}<=set(assays):
        (p,px),(m,mx)=assays['prot'],assays['met']
        ix,i,j=np.intersect1d(p,m,assume_unique=True,return_indices=True)
        sets['both']=(ix,np.c_[px[i],mx[j]])
    for layer,(ix,assay) in sets.items():
        c=code[ix];f=(c<600)&(c>=(0 if assay is None else 300));cal=(c>=700)&(c<800);t=c>=800
        y,w,g=y0[ix],w0[ix],g0[ix]
        context=np.c_[u['c'][ix],u['own'][ix]]
        full=np.c_[context,curve(u['x'][ix])]
        designs={'profile':full}
        if assay is None:
            designs.update({k:np.c_[context,curve(u['x'][ix,j:j+1])] for j,k in enumerate(SCORES)})
            designs['count']=np.c_[context,u['zero'][ix],u['zero'][ix]>=2]
        else:
            designs['profile_YS']=np.c_[full,assay]
        predictions={}
        for name,X in designs.items():
            try:predictions[name]=fit_probs(X,y,w,f,cal,t)
            except ValueError as ex:
                if 'converge' not in str(ex):raise
                predictions[name]=None
        for rule in TARGET:
            mask=specs[rule][1][ix]&t
            comparisons=[('profile','profile_YS')]
            if assay is None:
                has=specs[rule][1][ix]&f
                predictions['rule_only']=None
                if supported(y[has],w[has],g[has]):
                    predictions['rule_only']=np.full(len(ix),ratio(y[has],w[has])[0])
                comparisons=[('rule_only','profile')]
                if focus(rule):
                    comparisons += [('rule_only',focus(rule)),(focus(rule),'profile')]
                elif rule in ('any_zero','two_zero','three_zero','BMI_BP_zero'):
                    comparisons += [('count','profile')]
            for left,right in comparisons:
                rows.append(dict(rule=rule,layer=layer,base=left,added=right,n_fit=f.sum(),n_cal=cal.sum(),n_fit_flag=int((specs[rule][1][ix]&f).sum()),
                     **compare(y,w,g,mask,predictions[left],predictions[right])))
    pd.DataFrame(rows).to_csv(out/'tail_increment.csv',index=False)
