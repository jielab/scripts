"""Transfer the molecularly supported directions of LE8, never individual assays.

Discovery learns an 8-to-module map conditional on the total, C and G. Independent
families learn outcome weights for two directions. Test uses LE8 alone for ordering.
"""
import numpy as np
import pandas as pd
from scipy.stats import norm
from sklearn.linear_model import LogisticRegression
from predict import curve
from identity import regress,pairs
from cohort import SCORES

def basis(x,base,z):
    # Remove the entire mean-score direction. Retain the same rank across panels.
    mask=np.ones(len(x),bool)
    X=x-base@regress(base,x,mask)
    Z=z-base@regress(base,z,mask)
    Z=Z/np.maximum(Z.std(0),1e-8)
    B=np.linalg.pinv(X,rcond=1e-7)@Z
    _,s,V=np.linalg.svd(X@B,full_matrices=False)
    if len(s)<2 or s[1]<1e-6:return None
    W=B@V[:2].T
    return W-W.mean(0)

def contrast(i,j,score,y,w,save=None):
    n=len(i)
    if n<40:return dict(status='few_pairs',pairs=n)
    delta=score[i]-score[j]
    a=np.where(delta>=0,i,j);b=np.where(delta>=0,j,i)
    tie=abs(delta)<1e-9
    def risk(a,b):
        wt=np.where(tie,(w[a]+w[b])/2,w[a])
        ev=np.where(tie,(w[a]*y[a]+w[b]*y[b])/2,w[a]*y[a])
        if not wt.sum():return np.nan,None
        r=ev.sum()/wt.sum()
        return r,(ev-wt*r)/wt.mean()
    h,hif=risk(a,b);l,lif=risk(b,a)
    row=dict(pairs=n,events=int((y[i]+y[j]).sum()),ties=tie.sum(),risk_high=h,risk_low=l)
    if hif is None or lif is None or min(h,l)<=0 or row['events']<20:
        return dict(row,status='sparse')
    rd=h-l;rr=h/l
    if save is not None:save.append((rd,hif-lif))
    se=(hif-lif).std(ddof=1)/np.sqrt(n)
    sl=(hif/h-lif/l).std(ddof=1)/np.sqrt(n)
    return dict(row,status='ok',RD=rd,RR=rr,RD_lower=rd-1.96*se,RD_upper=rd+1.96*se,
            RR_lower=rr*np.exp(-1.96*sl),RR_upper=rr*np.exp(1.96*sl),
            p=2*norm.sf(abs(rd)/se) if se>0 else 1.,effect_filter=rd>=.10 and rr>=1.5)

def run(d,u,store,out,seed,covered=None):
    if not store:return
    code=d.role_code.to_numpy()
    fit=(code>=300)&(code<600)
    y=d.case.to_numpy();w=d.w.to_numpy()
    if min(y[fit].sum(),(w[fit]>0).sum()-y[fit].sum())<50:return
    x=u['x'].astype(float)
    common=np.column_stack([u['c'],u['own'],curve(u['mean'])])
    # The no-assay test also excludes relatives of all assayed participants.
    panels={};weights=[];stats=[]
    for layer,(rows,bank) in store.items():
        tr=rows[code[rows]<300]
        base=np.column_stack([np.ones(len(tr)),common[tr]])
        for key,z in bank.items():
            if key not in ('YS','NS','YS_blind','YSP','fixed_clean','fixed_raw','rebuilt_clean','rebuilt_raw'):continue
            V=basis(x[tr],base,z[code[rows]<300].astype(float))
            if V is not None:panels[layer+'_'+key]=V
    if 'prot_YS' in panels and 'met_YS' in panels:
        panels['joint_YS']=np.column_stack([panels['prot_YS'],panels['met_YS']])
    # A two-direction clinical-only PCA is the same-rank non-omics benchmark.
    learn=x[code<300]
    if len(learn)<20:return
    centered=learn-learn.mean(1,keepdims=True)
    panels['clinical_PC']=np.linalg.eigh(np.cov(centered,rowvar=False))[1][:,-2:]
    panels['unrestricted']=np.eye(8)-np.ones((8,8))/8.
    test={'all':code>=800}
    if 'prot' in store:
        taken=d.group.isin(d.group.iloc[store['prot'][0] if covered is None else covered]).to_numpy()
        test['outside_proteomics']=(code>=800)&~taken
    ix={k:np.flatnonzero(v) for k,v in test.items()}
    twin={k:ids[pairs(d,u,ids,seed)] for k,ids in ix.items() if len(ids)>=100}
    tr=np.flatnonzero(fit)
    fi,fj=tr[pairs(d,u,tr,seed)]
    influence={}
    for key,V in panels.items():
        design=np.column_stack([common[fit],x[fit]@V])
        sd=design.std(0);sd[sd<1e-8]=1.
        clf=LogisticRegression(C=.1,max_iter=1000,tol=1e-6)
        clf.fit((design-design.mean(0))/sd,y[fit],sample_weight=w[fit])
        if clf.n_iter_.max()>=1000:
            stats.append(dict(panel=key,status='nonconvergence'));continue
        coefficient=V@(clf.coef_[0]/sd)[-V.shape[1]:]
        coefficient-=coefficient.mean()
        order=x@coefficient
        for j,k in enumerate(SCORES):
            weights.append(dict(panel=key,pillar=k,logit_per_10_point_deficit=coefficient[j]/10,
                       n_weight_fit=int(fit.sum()),rank=int(np.linalg.matrix_rank(V))))
        cut=np.quantile(abs(order[fi]-order[fj]),.75) if len(fi)>=100 else None
        for name,(i,j) in twin.items():
            for stratum in ('all_pairs','large_gap'):
                keep=np.ones(len(i),bool)
                if stratum=='large_gap':
                    if cut is None or cut<1e-8:continue
                    keep=abs(order[i]-order[j])>=cut
                track=[] if stratum=='all_pairs' else None
                stats.append(dict(panel=key,sample=name,stratum=stratum,
                    min_gap=0. if stratum=='all_pairs' else cut,**contrast(i[keep],j[keep],order,y,w,track)))
                if track:influence[name,key]=track[0]
    # Large-gap subsets are panel-specific and cannot be compared this way.
    contrasts=[]
    for sample in twin:
        for a,b in [('prot_YS','clinical_PC'),('met_YS','clinical_PC'),('prot_YS','prot_NS'),
                    ('met_YS','met_NS'),('prot_YS','prot_YS_blind'),('met_YS','met_YS_blind'),
                    ('prot_fixed_clean','prot_fixed_raw'),('prot_rebuilt_clean','prot_rebuilt_raw'),
                    ('joint_YS','unrestricted'),('prot_YS','unrestricted')]:
            if (sample,a) not in influence or (sample,b) not in influence:continue
            left,x1=influence[sample,a]
            right,x2=influence[sample,b]
            diff=left-right
            se=np.std(x1-x2,ddof=1)/np.sqrt(len(x1))
            contrasts.append(dict(sample=sample,panel=a,reference=b,pairs=len(x1),RD=left,reference_RD=right,
                   delta_RD=diff,se=se,lower=diff-1.96*se,upper=diff+1.96*se,
                   p=2*norm.sf(abs(diff/se)) if se>0 else 1.))
    if contrasts:pd.DataFrame(contrasts).to_csv(out/'proxy_advantage.csv',index=False)
    if stats:pd.DataFrame(stats).to_csv(out/'proxy_transfer.csv',index=False)
    if weights:pd.DataFrame(weights).to_csv(out/'proxy_weights.csv',index=False)
