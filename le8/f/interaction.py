"""Prespecified split-sample score screens. All hypotheses retained, including failed fits."""
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import chi2,norm
from metrics import bh,standardize
from cohort import SCORES
from predict import logistic

def catalog(d,u):
    train=d.role.eq('fit').to_numpy()
    x={k:u['z'][:,i].astype(float) for i,k in enumerate(SCORES)}
    x['G']=u['own'].astype(float)
    for name in ('alcohol_now','alcohol_former','alcohol_dose'):
        if name in u['alc']:x[name]=u['a'][:,u['alc'].index(name)]
    if 'smoke.c' in d:
        a=d['smoke.c'].astype(str).str.lower().str.strip()
        x['current_smoke']=a.map({'2':1.,'2.0':1.,'current':1.,'never':0.,'0':0.,'0.0':0.,
                                 'previous':0.,'former':0.,'1':0.,'1.0':0.}).to_numpy()
    for col,key,func in [('bmi','obese',lambda a:a>=30),('sleep_duration','short_sleep',lambda a:a<7),
                         ('sleep_duration','long_sleep',lambda a:a>=9)]:
        if col in d:
            v=d[col].to_numpy(float)
            ok=np.isfinite(v)&(v>0)&(v<=(24 if col=='sleep_duration' else 120))
            x[key]=np.where(ok,func(v).astype(float),np.nan)
    extra=[]; support={}
    for k in ['current_smoke','obese','short_sleep','long_sleep']:
        if k not in x: continue
        m=np.isfinite(x[k])
        if not m[train].any():del x[k];continue
        support[k]=m
        x[k]=standardize(np.where(m,x[k],x[k][train&m].mean()),train)
        extra.extend([x[k],~m])
    if 'alcohol_missing' in d:
        for key in ['alcohol_now','alcohol_dose','alcohol_former']:
            support[key]=d.alcohol_missing.eq(0).to_numpy()
    if 'alcohol_dose' in d:
        support['alcohol_dose']=np.isfinite(d.alcohol_dose)&support.get('alcohol_dose',True)
    base=np.column_stack([u['c'],u['principal']]+extra)
    pairs=list(combinations(SCORES,2))+[(k,'G') for k in SCORES]
    focus=[('current_smoke','obese'),('sleep','alcohol_now'),('sleep','alcohol_former'),
           ('sleep','alcohol_dose'),('short_sleep','alcohol_now'),('long_sleep','alcohol_now'),
           ('short_sleep','alcohol_dose'),('long_sleep','alcohol_dose')]
    def product(a,b):
        if a not in x or b not in x:return np.zeros(len(d))
        term=x[a]*x[b]
        return np.where(support.get(a,True)&support.get(b,True),term,0.)
    # All three-way terms are tested against a joint null with ALL constituent
    # two-way products, including all special definitions and their G products.
    controls=list(dict.fromkeys(pairs+focus+[(k,'G') for i in focus for k in i]))
    lower=np.column_stack([product(*i) for i in controls])
    tasks=[[],[]]
    def task(stage,key,kind,terms,ok=True):
        tasks[stage].append((key,kind,terms,ok))
    for a,b in pairs+focus:
        key=a+'*'+b
        ok=a in x and b in x
        term=product(a,b)
        kind='GxLE8' if b=='G' else ('targeted' if (a,b) in focus else 'LE8xLE8')
        task(0,key,kind,[term],ok)
        if b!='G':
            task(1,key+'*G','targeted_G' if (a,b) in focus else 'LE8xLE8xG',[term*x['G']],ok)
        else:
            # Hinge terms centered at training means. Include main hinges in BOTH nulls.
            h=np.maximum(x[a],0)
            extra.append(h)
            tasks[0].append((key+'[joint]','GxLE8_tensor',
                             [term,x[a]*np.maximum(x['G'],0),h*x['G'],h*np.maximum(x['G'],0)],ok))
    base=np.column_stack([base]+extra[-8:])
    return base,lower,tasks

def residualize(X,W,Z):
    wxt=X.T*W
    return Z-X@(np.linalg.pinv(wxt@X,rcond=1e-9)@(wxt@Z))

def test_block(d,mask,base,tasks,stage):
    w=d.w.to_numpy(float)[mask]
    y=d.case.to_numpy(float)[mask]
    fam=pd.factorize(d.group[mask])[0]
    X=base[mask].astype(float)
    X=X[:,X.std(0)>1e-7]
    X=np.column_stack([np.ones(len(w)),X])
    domain=np.ones(len(w),bool)
    meta=dict(n=len(w),events=int(y.sum()),families=int(fam.max()+1),order=2+stage)
    result={}
    Z=np.column_stack([term[mask] for _,_,tt,_ in tasks for term in tt])
    enough=min(y.sum(),np.sum((y==0)&(w>0)))>=max(40,X.shape[1]//2)
    for scale in ['logit','absolute']:
        status='ok' if enough else 'sparse'
        if enough:
            if scale=='logit':
                try:
                    # Full-rank basis for collinear spline and indicator columns.
                    # No outcomes enter this reparameterization.
                    A=X[:,1:]-X[:,1:].mean(0)
                    values,vectors=np.linalg.eigh(A.T@A/len(X))
                    keep=values>1e-9*max(1.,values.max())
                    if not keep.any():raise ValueError("Null design has no variation")
                    basis=A@(vectors[:,keep]/np.sqrt(values[keep]))
                    mu=expit(logistic(basis,y,w,domain,domain,C=1000.))
                    del A,basis
                    W=w*mu*(1-mu)
                except ValueError as exc:
                    if 'converge' not in str(exc):raise
                    status='nonconvergence'
            else:
                W=w
                mu=y-residualize(X,w,y)
            if status=='ok':
                projected=residualize(X,W,Z)
                e=w*(y-mu)
        first=0
        for label,kind,tt,available in tasks:
            ix=slice(first,first+len(tt));first+=len(tt)
            rec=dict(**meta,scale=scale,term=label,family=kind,status=status if available else 'missing_input',
                     p=np.nan,df=0,beta=np.nan,se=np.nan,lower=np.nan,upper=np.nan,
                     effective_families=np.nan,coef=None)
            result[scale,label]=rec
            if rec['status']!='ok':continue
            z=projected[:,ix]
            info=(z.T*W)@z
            if np.min(np.diag(info))<1e-7 and len(tt)==1:
                rec['status']='no_variation';continue
            infl=np.column_stack([np.bincount(fam,weights=t*e) for t in z.T])
            cov=infl.T@infl
            eig,V=np.linalg.eigh(cov)
            use=eig>max(1e-10,eig.max()*1e-8)
            if not use.any():rec['status']='rank_zero';continue
            norm2=np.square(infl@V[:,use]/np.sqrt(eig[use])).sum(1)
            neff=norm2.sum()**2/(norm2@norm2)
            rec['effective_families']=neff
            if neff<15:rec['status']='concentrated_score';continue
            U=infl.sum(0)
            stat=((U@V[:,use])**2/eig[use]).sum()
            coef=np.linalg.pinv(info,rcond=1e-8)@U
            rec.update(p=chi2.sf(stat,int(use.sum())),df=int(use.sum()),coef=coef)
            if len(tt)==1:
                beta=coef[0]
                se=np.sqrt(cov[0,0])/info[0,0]
                if scale=='absolute':
                    resid=e-w*z[:,0]*beta
                    se=np.linalg.norm(np.bincount(fam,weights=resid*z[:,0]))/info[0,0]
                rec.update(beta=beta,se=se,lower=beta-1.96*se,upper=beta+1.96*se)
            # Validation projection onto a discovery-frozen tensor direction.
            rec['U']=U
            rec['V']=cov
    return result

def combine(df):
    v=df.copy()
    for k in ['fit_p','test_p','p_replicate']:
        v[k]=pd.to_numeric(v[k],errors='coerce')
        target={'fit_p':'fit_q','test_p':'test_q','p_replicate':'replicate_q'}[k]
        v[target]=bh(v[k].fillna(1))
    v['replicated']=(v.replicate_q<.05)&v.fit_p.lt(.05)&v.test_p.lt(.05)
    return v

def run(d,u,out):
    base,lower,tasks=catalog(d,u)
    rows=[]
    for stage in (0,1):
        X=base if stage==0 else np.column_stack([base,lower])
        fit,test=[test_block(d,d.role.eq(key).to_numpy(),X,tasks[stage],stage) for key in ('fit','test')]
        for k,b in test.items():
            a=fit[k]
            row={k:v for k,v in b.items() if k not in ('U','V','coef','p','status')}
            row.update(fit_status=a['status'],test_status=b['status'],fit_events=a['events'],
                fit_beta=a['beta'],fit_p=a['p'],test_p=b['p'],direction_p=np.nan,p_replicate=1.)
            if a['status']==b['status']=='ok':
                v=a['coef'];var=v@b['V']@v;num=v@b['U']
                if var>1e-20:
                    pdirection=norm.sf(num/np.sqrt(var))
                    row.update(direction_p=pdirection,p_replicate=max(a['p'],b['p'],min(1,2*pdirection)))
            rows.append(row)
    combine(pd.DataFrame(rows)).to_csv(out/'interaction_screen.csv',index=False)


def risk_check(d,u,pnull,out):
    """Does heterogeneity exceed predictions of a frozen additive logit model?
    Pooled contrasts use all four IPCW cells, with ratio-estimator cluster SE."""
    train=d.role.eq('fit').to_numpy();test=d.role.eq('test').to_numpy()
    sub=d.loc[test]; w=sub.w.to_numpy();y=sub.case.to_numpy()
    groups=pd.factorize(sub.group)[0]
    g=u['own'];lo,hi=np.quantile(g[train],[.2,.8])
    cells=[]
    for key,a in zip(SCORES+['mean'],list(u['x'].T)+[u['mean']]):
        b=a[test]
        v=g[test]
        rec=dict(component=key,lower_G=lo,upper_G=hi,p=np.nan,status='insufficient_support')
        diff=np.zeros(2);ifn=np.zeros(len(w));valid=hi>lo
        for i,ex in enumerate((b<=.2,b>.5)):
            for j,gen in enumerate((v<=lo,v>=hi)):
                mask=ex&gen&(w>0)
                sw=w[mask].sum()
                rec[f'n{i}{j}']=mask.sum()
                if y[mask].sum()<10 or (1-y[mask]).sum()<10:
                    valid=False;continue
                sign=1 if i==j else -1
                actual,model=(np.average(t[mask],weights=w[mask]) for t in [y,pnull])
                rec[f'risk{i}{j}']=actual;rec[f'null{i}{j}']=model
                diff+=sign*np.array([actual,model])
                ifn[mask]+=sign*w[mask]*(y[mask]-pnull[mask]-actual+model)/sw
        if valid:
            se=np.linalg.norm(np.bincount(groups,weights=ifn));b0=diff[0]-diff[1]
            if se>0:rec.update(status='ok',observed=diff[0],additive_logit=diff[1],
                  excess=b0,se=se,lower=b0-1.96*se,upper=b0+1.96*se,p=2*norm.sf(abs(b0/se)))
        cells.append(rec)
    pd.DataFrame(cells).to_csv(out/'interaction_excess.csv',index=False)
