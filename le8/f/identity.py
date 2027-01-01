"""Out-of-family molecular assignment. No endpoint field is read during pairing."""
import numpy as np
import pandas as pd
from scipy.stats import binomtest
from cohort import SCORES
from predict import curve
from deep import moment
from metrics import standardize

def pairs(d,u,idx,seed,lock=()):
    """Disjoint pairs. Outcome, blood values and component differences are hidden."""
    n=len(idx)
    s=d.iloc[idx]
    g=u['own'][idx]
    perm=np.random.default_rng(seed).permutation(n)
    a=pd.DataFrame(dict(i=np.arange(n),group=s.group.to_numpy(),sex=s.sex.to_numpy(),
        age=np.floor(s.age.to_numpy()/5),liability=np.digitize(g,[-1,0,1]),
        total=np.round(800*(1-u['mean'][idx]),6))).iloc[perm].drop_duplicates('group')
    keys=['total','sex','age','liability']
    for col in lock:
        name="component_"+str(col)
        a[name]=np.round(u["x"][idx[a.i.to_numpy()],col],7)
        keys.append(name)
    a=a.sort_values(keys,kind='stable')
    block=a.groupby(keys,sort=False)
    a=a[block.cumcount()<2*(block.i.transform('size')//2)]
    return a.i.to_numpy().reshape(-1,2).T

def wins(pred,observed,ij):
    i,j=ij
    # Twice this inner product is the swapped minus actual squared distance.
    contrast=np.sum((pred[i]-pred[j])*(observed[i]-observed[j]),axis=1)
    return .5+.5*np.sign(np.where(abs(contrast)<1e-9,0,contrast))

def testwins(x,null=.5):
    z=x-null
    n=len(x)
    if n<20:return dict(n_pairs=n,status='sparse',estimate=np.mean(x) if n else np.nan)
    t=np.count_nonzero(z)
    p=binomtest(int((z>0).sum()),t).pvalue if t else 1.
    se=x.std(ddof=1)/np.sqrt(n)
    return dict(n_pairs=n,status='ok',estimate=x.mean(),ties=n-t,wins=int((z>0).sum()),
        losses=int((z<0).sum()),se=se,lower=x.mean()-1.96*se,upper=x.mean()+1.96*se,p=p)

def regress(X,Y,tr):
    a=X[tr].astype(float)
    return np.linalg.pinv(a.T@a,rcond=1e-8)@(a.T@Y[tr])

def decode(u,idx,train,Y,behaviour=False):
    x=u['x'][idx]
    base=np.column_stack([np.ones(len(idx)),u['c'][idx],u['own'][idx],curve(x.mean(1))])
    if behaviour:
        base=np.column_stack([base,curve(x[:,4:])])
        x=x[:,:4]
    # Remove predictable effects of nuisance variables from the target.
    # At assignment time the predictor receives ONLY the profile terms.
    z=Y-base@regress(base,Y,train)
    sd=z[train].std(0)
    z=z/np.maximum(1e-7,sd)
    X=curve(x).astype(float)
    X-=X[train].mean(0)
    return z,X@regress(X,z,train),sd

def inspect(d,u,idx,panels,scope,seed,report):
    tr=d.role_code.to_numpy()[idx]<300
    te=d.role_code.to_numpy()[idx]>=800
    if min(tr.sum(),te.sum())<50:return {}
    test=idx[te]
    ij=pairs(d,u,test,seed)
    i,j=test[ij]
    design=dict(scope=scope,n_test=len(test),n_pairs=len(i))
    if len(i):
        design.update(mean_abs_age_gap=abs(d.age.to_numpy()[i]-d.age.to_numpy()[j]).mean(),
          mean_abs_pgs_gap=abs(u['own'][i]-u['own'][j]).mean(),
          identical_profiles=np.all(u['x'][i]==u['x'][j],axis=1).sum())
    report['design'].append(design)
    out={}
    A=np.column_stack([np.ones(len(idx)),u['c'][idx],u['own'][idx],curve(u['x'][idx])])
    for sensitivity in (False,True):
        contrast='behaviour_given_physiology' if sensitivity else 'composition'
        result={}
        # Joint tasks use only the intersection and identical pairs.
        for name,values in panels.items():
            z,f,_=decode(u,idx,tr,values,sensitivity)
            if not sensitivity:
                # Disease residual checks use full profile residuals (including C and G).
                v=values-A@regress(A,values,tr)
                out[name]=standardize(v,tr).astype('float32')
            result[name]=wins(f[te],z[te],ij)
            r=testwins(result[name])
            if len(i):r.update(lower=max(0,r.get('lower',np.nan)) if len(i)>=20 else np.nan,
                               upper=min(1,r.get('upper',np.nan)) if len(i)>=20 else np.nan)
            report['assignment'].append(dict(scope=scope,panel=name,task=contrast,**r))
        for a,b in [('YS','NS'),('YS','YS_blind'),('YS','YSP'),('fixed_clean','fixed_raw'),
                    ('fixed_protected','fixed_raw'),('high_clean','high_raw'),('rebuilt_clean','rebuilt_raw'),
                    ('both','prot'),('both','met'),('both','both_NS'),('both_clean','both_raw')]:
            if a not in result or b not in result:continue
            delta=result[a]-result[b]
            r=testwins(delta,0)
            # Delta can be half a win. Use an influence test of the MEAN, not
            # the sign-test p-value of discordant pairs with unequal magnitudes.
            if len(i)>=20:
                from scipy.stats import norm
                r['p']=2*norm.sf(abs(delta.mean()/r['se'])) if r['se']>0 else (1. if not np.any(delta) else np.nan)
            report['comparison'].append(dict(scope=scope,task=contrast,panel=a,reference=b,**r))
    return out

def axes(d,u,idx,prot,met,label,report,distal):
    # SVD of covariance of profile-predicted modules, learned before unblinding.
    train=d.role_code.to_numpy()[idx]<300
    test=d.role_code.to_numpy()[idx]>=800
    if min(train.sum(),test.sum())<50:return {}
    P,F,psd=decode(u,idx,train,prot)
    M,G,msd=decode(u,idx,train,met)
    left,s,right=np.linalg.svd(F[train].T@G[train]/train.sum(),full_matrices=False)
    g=d.group.to_numpy()[idx[test]]
    bank={}
    for k in range(min(3,len(s))):
        if s[k]<1e-7:continue
        a,b=left[:,k],right[k]
        orient=1 if a[abs(a).argmax()]>=0 else -1
        a=a*orient;b=b*orient
        p,m,f,h=P@a,M@b,F@a,G@b
        # Both cross-predictions and positive observed covariation must hold.
        values=np.column_stack([p*m,f*m,p*h,(p-f)*(m-h)])[test]
        z,se,pval=moment(values,g)
        rec=dict(panel=label,axis=k+1,n_test=test.sum(),singular_value=s[k],
            observed=z[0],profile_to_met=z[1],profile_to_prot=z[2],remaining=z[3],
            observed_se=se[0],p_observed=pval[0],p_met=pval[1],p_prot=pval[2],
            p=max(pval[:3]) if min(z[:3])>0 and np.isfinite(pval[:3]).all() else 1.)
        report['axes'].append(rec)
        for layer,v in [('prot',a),('met',b)]:
            for j,w in enumerate(v):
                report['loadings'].append(dict(panel=label,axis=k+1,platform=layer,component=j+1,weight=w,module_residual_sd=max(1e-7,(psd if layer=="prot" else msd)[j])))
        for j,key in enumerate(SCORES):
            r=np.corrcoef(u['x'][idx[train],j],(f+h)[train])[0,1] if u['x'][idx[train],j].std()>0 else np.nan
            report['pillars'].append(dict(panel=label,axis=k+1,pillar=key,discovery_r_deficit=r))
        # The LE8-only estimate and the measured residual have different nulls.
        # Condition the former on the mean score and clinical/genetic covariates.
        B=np.column_stack([np.ones(len(idx)),u['c'][idx],u['own'][idx],curve(u['mean'][idx])])
        pred=((f+h)/2)[:,None]
        distal[label+'_axis'+str(k+1)+'_distal']=standardize(pred-B@regress(B,pred,train),train)
        bank[label+'_axis'+str(k+1)]=((p+m)/2)[:,None]
    return bank

def finish(d,u,store,out,seed):
    report={k:[] for k in ['design','assignment','comparison','axes','loadings','pillars']}
    innovations={}
    for layer,(idx,panels) in store.items():
        val=inspect(d,u,idx,panels,layer,seed,report)
        innovations[layer]=(idx,val)
    if 'prot' in store and 'met' in store:
        (ip,P),(im,M)=store['prot'],store['met']
        idx,a,b=np.intersect1d(ip,im,return_indices=True)
        if len(idx):
            p,m=P['YS'][a],M['YS'][b]
            panels=dict(prot=p,met=m,both=np.column_stack([p,m]),
                both_NS=np.column_stack([P['NS'][a],M['NS'][b]]))
            for key in ('fixed_raw','fixed_clean'):
                if key in P:panels['both_'+key[6:]]=np.column_stack([P[key][a],m])
            distal={}
            for key in ('YS','NS','fixed_raw','fixed_clean'):
                if key not in P:continue
                panels.update(axes(d,u,idx,P[key][a],M['NS' if key=='NS' else 'YS'][b],key,report,distal))
            vals=inspect(d,u,idx,panels,'joint',seed,report)
            innovations['joint']=(idx,{**{k:v for k,v in vals.items() if '_axis' in k},**distal})
    for key,rows in report.items():
        if rows:pd.DataFrame(rows).to_csv(out/('proxy_'+key+'.csv'),index=False)
    return innovations
