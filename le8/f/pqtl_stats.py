"""Parallel marginal models and two-stage stability selection for Fig. 2–6."""
import subprocess
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import norm, t, fisher_exact
from metrics import bh
from cohort import rcmd

R=Path(__file__).with_name("pqtl.R")

def std(a):
    a=np.asarray(a,float)
    s=np.nanstd(a,axis=0,ddof=1)
    return (a-np.nanmean(a,axis=0))/np.where(s>1e-12,s,np.nan)

def covariates(d,pc=False):
    fields=['age','sex']
    if pc: fields.extend(k for k in ('PC'+str(i) for i in range(1,11)) if k in d)
    x=d[fields].to_numpy(float)
    x=x[:,np.nanstd(x,axis=0)>1e-10]
    return np.column_stack([np.ones(len(d)),std(x)])

def fit(y,x,c,binary):
    """Last coefficient, conventional SE, Wald statistic, p, casewise influence contribution."""
    if len(y)<=len(c[0])+2 or np.ptp(x)<1e-12 or np.ptp(y)<1e-12:return None
    a=np.column_stack((c,x))
    try:
        if binary:
            b=np.zeros(a.shape[1]); b[0]=np.log(y.mean()/(1-y.mean()))
            for _ in range(40):
                mu=expit(a@b)
                H=(a.T*(mu*(1-mu)))@a
                step=np.linalg.solve(H,a.T@(y-mu))
                b+=step
                if abs(step).max()<1e-8:break
            else:return None
            V=np.linalg.inv(H);e=y-mu
            se=np.sqrt(V[-1,-1])
        else:
            V=np.linalg.inv(a.T@a)
            b=V@(a.T@y);e=y-a@b
            se=np.sqrt(V[-1,-1]*(e@e)/(len(y)-len(b)))
        if not (se>0 and np.isfinite(se)):return None
        z=b[-1]/se
        p=2*(norm.sf(abs(z)) if binary else t.sf(abs(z),len(y)-len(b)))
        return b[-1],se,z,p,e*(a@V[-1])
    except np.linalg.LinAlgError:return None

def compare_models(d,y,binary,x,endpoint,k):
    ok=np.isfinite(y)
    for v in x.values():ok &=np.isfinite(v)
    a=np.asarray(y)[ok]
    row=dict(endpoint=endpoint,protein=k,n=len(a),cases=int(a.sum()) if binary else np.nan,
             family='logistic' if binary else 'linear',status='ok')
    c=covariates(d.iloc[np.flatnonzero(ok)]) if len(a)>10 else None
    res={}
    for key,u in x.items():
        q=fit(a,np.asarray(u)[ok],c,binary) if c is not None else None
        if q is None:
            row['status']='not_estimable'
            q=[np.nan]*5
        res[key]=q
        for h,v in zip(['beta','se','z','p'],q[:4]):row[h+'_'+key]=v
    if 'adjusted' in x:
        left,right=res['raw'],res['adjusted']
        delta=right[0]-left[0]
        se=np.hypot(left[1],right[1])
        paired=np.linalg.norm(right[4]-left[4]) if np.isfinite(se) else np.nan
        row.update(delta_beta=delta,se_diff=se,z_diff=delta/se if se>0 else np.nan,
          p_diff=2*norm.sf(abs(delta/se)) if se>0 else np.nan,
          se_paired=paired,p_paired=2*norm.sf(abs(delta/paired)) if paired>1e-12 else np.nan,
          R_raw_over_adjusted_sq=(left[2]/right[2])**2 if abs(right[2])>1e-12 else np.nan)
    return row

def finish(rows):
    v=pd.DataFrame(rows)
    if v.empty:return v
    for h in ['raw','adjusted','pPGS','diff','paired']:
        if 'p_'+h in v:v['q_'+h]=bh(v['p_'+h])
    v['selected']=(v.q_raw<.05)|(v.q_adjusted<.05)
    v['stronger']=(v.p_diff<.05)&(v.z_adjusted.abs()>v.z_raw.abs())
    v['abs_z_diff']=abs(v.z_diff)
    if 'z_pPGS' in v:v['abs_z_pPGS']=abs(v.z_pPGS)
    return v

def enrichment(v):
    if v.empty:return pd.DataFrame()
    sig=v[v.selected]
    rows=[]
    for key in ['endpoint','protein']:
        for val,g in sig.groupby(key):
            a=int(g.stronger.sum());b=len(g)-a
            c=int(sig.stronger.sum())-a
            odds,p=fisher_exact([[a,b],[c,len(sig)-len(g)-c]],alternative='greater')
            rows.append(dict(axis=key,name=val,improved=a,selected=len(g),odds=odds,p=p))
    e=pd.DataFrame(rows)
    if len(e):e['q']=e.groupby('axis').p.transform(bh)
    return e

def bridge(d,m,g,cores=1):
    """YGB endpoint score vs each measured protein. Partial correlation with complete pairs."""
    from concurrent.futures import ThreadPoolExecutor
    def evaluate(item):
        trait,s=item
        rows=[]
        ok=np.isfinite(s)
        pc=[k for k in ['PC'+str(i) for i in range(1,11)] if k in d]
        if pc:ok &=np.isfinite(d[pc].to_numpy(float)).all(1)
        if ok.sum()<20:return rows
        c=covariates(d[ok],True)
        a=std(s[ok])
        # Protein-level missingness differs. Refit both residuals on the same observed IDs.
        for name,v in m.items():
            y=v.to_numpy()[ok]
            use=np.isfinite(y)
            A=c[use]
            if len(A)<20:continue
            b=np.column_stack([a[use],std(y[use])])
            e,_,rank,_=np.linalg.lstsq(A,b,rcond=None)
            u,w=(b-A@e).T
            df=len(A)-rank-1
            if df<=0 or min(u@u,w@w)<1e-10:continue
            beta=(u@w)/(u@u);r2=min(1.,(u@w)**2/((u@u)*(w@w)))
            se=np.sqrt(max(0,(w@w)*(1-r2)/df/(u@u)))
            rows.append(dict(trait=trait,protein=name,n=len(A),beta=beta,se=se,PCs=len(pc),partial_R2=r2,
                p=2*t.sf(abs(beta/se),df) if se else 0))
        return rows
    with ThreadPoolExecutor(max_workers=min(cores,12)) as pool:
        x=pd.DataFrame([row for block in pool.map(evaluate,g.items()) for row in block])
    if len(x):
        x['q_all']=bh(x.p);x['q_trait']=x.groupby('trait').p.transform(bh)
    return x

def python_lasso(x,y,i,o):
    """Portable sensitivity analysis, intentionally distinct from R stabs."""
    import sklearn
    penalty={'l1_ratio':1.0} if tuple(map(int,sklearn.__version__.split('.')[:2])) >= (1,8) else {'penalty':'l1'}
    from sklearn.model_selection import train_test_split,StratifiedKFold
    from sklearn.linear_model import LogisticRegression,LogisticRegressionCV
    from sklearn.metrics import roc_auc_score
    from scipy.stats import rankdata
    keep,test=train_test_split(np.arange(len(y)),test_size=.30,random_state=o.seed,stratify=y)
    rows=[];coefs={};influences=[]
    for arm,V in x.items():
        X=V.to_numpy()
        p=X.shape[1];rng=np.random.default_rng(o.seed+i)
        freq=np.zeros(p);w=np.zeros(p)
        record=dict(arm=arm,train_n=len(keep),test_n=len(test),test_cases=int(sum(y[test])),
            auc=np.nan,lo=np.nan,hi=np.nan,ece=np.nan,status='no_stable',p_paired=np.nan)
        for _ in range(o.B):
            subset=rng.choice(keep,len(keep)//2,replace=False)
            if len(np.unique(y[subset]))<2:continue
            model=LogisticRegression(**penalty,solver='liblinear',C=.1,max_iter=500,random_state=o.seed)
            v=abs(model.fit(X[subset],y[subset]).coef_[0])
            ids=np.argsort(-v)[:max(1,int(np.sqrt(.6*p)))]
            freq[ids]+=v[ids]>0
        freq/=o.B;stable=np.where(freq>=.6)[0]
        if len(stable):
            alg=LogisticRegression(C=1e8,max_iter=500) if len(stable)==1 else LogisticRegressionCV(
                Cs=10,cv=StratifiedKFold(5,shuffle=True,random_state=o.seed),**penalty,solver='liblinear',
                scoring='roc_auc' if o.cv=='auc' else 'neg_log_loss',max_iter=500,random_state=o.seed)
            w[stable]=alg.fit(X[keep][:,stable],y[keep]).coef_[0]
            record['status']='all_zero'
        if np.any(w):
            score=(X@w)[:,None]
            risk=LogisticRegression(C=1e8,max_iter=500).fit(score[keep],y[keep]).predict_proba(score[test])[:,1]
            event=y[test]
            n1=int(event.sum());n0=len(test)-n1
            values=[risk[event==1],risk[event==0]]
            r=rankdata(np.concatenate(values))
            inf=[(r[:n1]-rankdata(values[0]))/n0,1-(r[n1:]-rankdata(values[1]))/n1]
            influences.append(inf)
            se=np.sqrt(sum(np.var(z,ddof=1)/len(z) for z in inf))
            auc=roc_auc_score(event,risk)
            ece=np.abs(np.bincount(np.maximum(0,np.ceil(risk*15).astype(int)-1),weights=risk-event)).sum()/len(test)
            record.update(auc=auc,lo=max(0,auc-1.96*se),hi=min(1,auc+1.96*se),ece=ece,status='ok')
        coefs[arm+'_prob']=freq;coefs[arm+'_weight']=w
        rows.append(record)
    if len(influences)==2:
        se=np.sqrt(sum(np.var(a-b,ddof=1)/len(a) for a,b in zip(*influences)))
        if se>0:
            for row in rows:row['p_paired']=norm.sf((rows[1]['auc']-rows[0]['auc'])/se)
    return pd.DataFrame(rows),pd.DataFrame(dict(protein=V.columns,**coefs))

def lasso(d,y,panel,i,o,tmp):
    ok=np.isfinite(y)
    X={a:panel[a].loc[ok] for a in ('raw','adjusted')}
    y=np.asarray(y)[ok].astype(int)
    if min(np.bincount(y,minlength=2))<20 or X['raw'].shape[1]<2:
        return dict(status='insufficient_cases_or_features'),pd.DataFrame()
    if o.engine=='R':
        w=pd.concat([v.add_prefix(a+'.') for a,v in X.items()],axis=1)
        w.insert(0,'Y',y)
        w.to_csv(tmp/'train.tsv',sep='\t',index=False)
        subprocess.run(rcmd()+[str(R),'lasso',str(tmp/'train.tsv'),str(tmp/'auc.tsv'),
                       str(o.seed),str(i),str(o.B),o.cv],check=True)
        v=pd.read_csv(tmp/'auc.tsv',sep='\t')
        b=pd.read_csv(tmp/'auc.tsv.coef',sep='\t')
    else:v,b=python_lasso(X,y,i,o)
    u=v.set_index('arm')
    z=dict(status='/'.join(v.status),train_n=v.train_n.iloc[0],test_n=v.test_n.iloc[0],test_cases=v.test_cases.iloc[0],
           p_paired=v.p_paired.iloc[0],engine=o.engine,cv=o.cv)
    for a in X:
        for k in ['auc','lo','hi','ece']:z[k+'_'+a]=u.loc[a,k]
    z['delta_auc']=z['auc_adjusted']-z['auc_raw']
    se=np.hypot(*(u.hi-u.lo))/3.92
    z['z_diff']=z['delta_auc']/se if se>0 else np.nan
    z['p_one_sided']=norm.sf(z['z_diff'])
    a=b.raw_weight.ne(0);h=b.adjusted_weight.ne(0)
    z.update(raw_only=sum(a&~h),shared=sum(a&h),adjusted_only=sum(h&~a))
    return z,b
