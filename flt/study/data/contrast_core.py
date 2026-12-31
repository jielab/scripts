"""Independent reconstruction of the 24 D33 rows and two post hoc paired comparisons.
Uses the archived genetic and sampling covariances, without rerunning the source GWAS.
"""
import numpy as np
import pandas as pd
from scipy.stats import norm

ORDERS = {'education':['G738','G855','edu'],
          'component':['G738','G855','Cog','NonCog'],
          'items':['G741','G740','G858','G857','edu']}
PRIMARY = ['coffee_tea_rg','common_NonCog_minus_Cog','common_preference_minus_general_EA']
PAIRS = ['preference_minus_general_across_drinks','sweetened_minus_unsweetened_across_drinks']

def holm(p):
    p=np.array(p,dtype=float)
    if not np.isfinite(p).all() or np.any((p>1)|(p<0)):
        raise ValueError("Invalid P values")
    idx=p.argsort()
    return np.minimum(1,np.maximum.accumulate(p[idx]*np.arange(len(p),0,-1)))[idx.argsort()]

def stats(s, model):
    sd=np.sqrt(s.diagonal())
    r=s/np.outer(sd,sd)
    d={}
    if model in ('education','component'):
        a,b=-r[0],-r[1]  # release is with minus without, orient toward without
        c=r[0,1]
        pooled=(a+b)/np.sqrt(2+2*c)
        if model=='education':
            d=dict(coffee_EA=a[2],tea_EA=b[2],coffee_tea_rg=c,
                   common_EA=pooled[2],difference_in_EA_correlations=a[2]-b[2])
        else:
            for lab,w in [('coffee',a),('tea',b),('common',pooled)]:
                d[lab+'_Cog']=w[2]
                d[lab+'_NonCog']=w[3]
                d[lab+'_NonCog_minus_Cog']=w[3]-w[2]
    elif model=='items':
        cross={}
        for sig,kind in [(-1,'preference'),(1,'general_liking')]:
            # Each rating is genetically standardised. Standardise each drink score
            # before combining drinks. Re-estimate both denominators at every step.
            dc=np.sqrt(2+2*sig*r[0,1])
            dt=np.sqrt(2+2*sig*r[2,3])
            coffee=(r[0,4]+sig*r[1,4])/dc
            tea=(r[2,4]+sig*r[3,4])/dt
            cross[sig]=(r[0,2]+r[1,3]+sig*(r[1,2]+r[0,3]))/(dc*dt)
            combined=(coffee+tea)/np.sqrt(2+2*cross[sig])
            for lab,x in [('coffee',coffee),('tea',tea),('common',combined)]:
                d[lab+'_'+kind+'_EA']=x
        for lab in ['coffee','tea','common']:
            d[lab+'_preference_minus_general_EA']=d[lab+'_preference_EA']-d[lab+'_general_liking_EA']
        d['cross_drink_item_preference_rg']=cross[-1]
        # Additional, post hoc descriptive estimates and two paired difference tests
        d['cross_drink_item_general_rg']=cross[1]
        d[PAIRS[0]]=cross[-1]-cross[1]
        d['cross_drink_sweetened_rg']=r[1,3]
        d['cross_drink_unsweetened_rg']=r[0,2]
        d[PAIRS[1]]=r[1,3]-r[0,2]
    else:
        raise ValueError(model)
    return d

def check_matrix(m,k):
    if m.shape!=(k,k) or not np.isfinite(m).all() or not np.allclose(m,m.T,rtol=1e-9,atol=1e-14):
        raise ValueError('Malformed covariance matrix')
    ev=np.linalg.eigvalsh(m)
    if ev.min() < -1e-8*max(1e-30,abs(ev).max()):
        raise ValueError('Indefinite covariance matrix')

def estimate(s,v,model):
    k=len(s)
    vech=[(i,j) for j in range(k) for i in range(j,k)]
    check_matrix(s,k)
    check_matrix(v,len(vech))
    if (np.diag(s)<=0).any() or np.linalg.eigvalsh(s/np.sqrt(np.outer(s.diagonal(),s.diagonal()))).min()<1e-6:
        raise ValueError('Invalid genetic variances or nearly singular matrix')
    if any(s[i,i]<4*np.sqrt(v[h,h]) for h,(i,j) in enumerate(vech) if i==j):
        raise ValueError('Low heritability precision')
    q=stats(s,model)
    def y(mat):return np.array(list(stats(mat,model).values()))
    # Five-point symmetric finite differences, independent of the original complex step.
    def jac(size):
        g=[]
        for i,j in vech:
            h=size*np.sqrt(s[i,i]*s[j,j])
            dx=np.zeros_like(s)
            dx[i,j]=dx[j,i]=h
            g.append((y(s-2*dx)-8*y(s-dx)+8*y(s+dx)-y(s+2*dx))/(12*h))
        return np.array(g).T
    g=jac(1e-4)
    np.testing.assert_allclose(g,jac(5e-5),rtol=2e-7,atol=5e-9)
    se=np.sqrt((g@v@g.T).diagonal())
    if not (np.isfinite(se)&(se>0)).all():
        raise ValueError('Non-positive or missing SE')
    e=np.array(list(q.values()))
    return pd.DataFrame(dict(model=model,contrast=list(q),estimate=e,se=se,lower=e-1.96*se,
                             upper=e+1.96*se,p=2*norm.sf(np.abs(e/se)))).set_index('contrast')
