"""Six comparable predictions and an explicit, training-only genetic projection."""
import numpy as np
import pandas as pd
from cohort import SCORES
from sklearn.metrics import roc_curve

LABELS=['Mean','Mean + C','Mean + C + G','Residual mean + C','New + G','New + C + G']

def project(u,fit,out):
    # Same slope as multiple regression of each deficit on covariates and own PGS.
    # Keep covariate signal, remove only the attributable linear PGS term.
    x=u['x'];g=u['own'].astype(float)
    design=np.column_stack([np.ones(len(g)),u['c'],g]).astype(float)
    b=np.linalg.lstsq(design[fit],x[fit],rcond=1e-9)[0]
    gc=g-design[:,:-1]@np.linalg.lstsq(design[fit,:-1],g[fit],rcond=1e-9)[0]
    if np.std(gc[fit])<1e-8:raise ValueError('PGS collinear with covariates')
    clean=x-g[:,None]*b[-1]
    v=x-design[:,:-1]@np.linalg.lstsq(design[fit,:-1],x[fit],rcond=1e-9)[0]
    tab=[]
    for j,k in enumerate(SCORES+['mean']):
        y=v[:,j] if j<8 else v.mean(1)
        coef=b[-1,j] if j<8 else b[-1].mean()
        err=y-gc*coef
        den=y[fit]@y[fit]
        tab.append(dict(component=k,pgs=u['names'][8],fit_n=fit.sum(),beta_deficit=coef,
             fit_partial_R2=1-err[fit]@err[fit]/den if den>1e-12 else np.nan,
             residual_score_moment=gc[fit]@err[fit]/fit.sum()))
    pd.DataFrame(tab).to_csv(out/'mean_projection.csv',index=False)
    return clean.mean(1)

def design(main,adj):
    return ['equal','adj_equal','adj_equal_pgs','adj_minus_pgs',main,adj]

def comparisons(keys):
    return [(keys[i-1],keys[j-1]) for i,j in [(2,1),(3,2),(4,2),(4,3),(5,1),(6,1),(6,2),(6,3),(6,4),(6,5)]]

def exports(out,keys,test,scores,pred,continuous):
    mode='continuous' if continuous else 'risk'
    measure='R2' if continuous else 'AUC'
    t=pd.read_csv(out/(mode+'_test.csv')).set_index('model').loc[keys].reset_index()
    codes=['M'+str(i+1) for i in range(6)]
    t.insert(0,'id',codes);t.insert(1,'label',LABELS)
    t.insert(2,'measure',measure)
    t.to_csv(out/'six_models.csv',index=False)
    c=pd.read_csv(out/(mode+'_contrasts.csv'))
    lookup=dict(zip(keys,codes))
    cp=set(comparisons(keys))
    c=c.loc[[(i,j) in cp for i,j in zip(c.model,c.reference)]].copy()
    c['id']=c.model.map(lookup);c['versus']=c.reference.map(lookup)
    c['measure']=measure
    c.to_csv(out/'six_contrasts.csv',index=False)
    if continuous:return
    grid=np.linspace(0,1,201);rows=[]
    for k,code in zip(keys,codes):
        a,b,_=roc_curve(test.case,pred[k],sample_weight=test.w)
        # Upper empirical staircase at each fixed FPR, never export individual thresholds.
        ix=np.maximum(np.searchsorted(a,grid,side='right')-1,0)
        rows.append(pd.DataFrame(dict(id=code,model=k,FPR=grid,TPR=b[ix],AUC=scores[k])))
    pd.concat(rows).to_csv(out/'six_ROC.csv',index=False)

