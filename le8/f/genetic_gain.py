"""Decompose changes in correlation with a frozen clinical error, without post hoc sign selection."""
import numpy as np
import pandas as pd
from scipy.stats import norm

def decompose(raw,clean,Y,w,group):
    # Same measured people, centring and IPCW weights in all terms.
    use=(w>0)&np.isfinite(raw+clean+Y+w)
    if use.sum()<100:return dict(status='few_measured',n=int(use.sum()))
    a,b,y=raw[use],clean[use],Y[use]
    wt=w[use]/w[use].mean()
    def demean(x):return x-np.mean(wt*x)
    a,b,y=map(demean,(a,b,y))
    sa,sb,sy=[np.sqrt(np.mean(wt*x*x)) for x in (a,b,y)]
    if min(sa,sb,sy)<1e-7:return dict(status='constant')
    a0=a/sa;b0=b/sb;y0=y/sy
    before=np.mean(wt*a0*y0)
    after=np.mean(wt*b0*y0)
    scale=before*(sa/sb-1.)
    genetic=-np.mean(wt*(a-b)*y0)/sb
    delta=after-before
    if not np.isclose(delta,scale+genetic,atol=1e-10):raise ArithmeticError('covariance decomposition failed')
    # Delta method for paired Pearson correlations under fixed fitted transformations.
    def ic(z,r):return wt*(z*y0-.5*r*(z*z+y0*y0))
    g=pd.factorize(group[use])[0]
    influence=np.bincount(g,weights=ic(b0,after)-ic(a0,before))
    se=np.linalg.norm(influence)/use.sum()
    return dict(status='ok',n=int(use.sum()),families=len(influence),raw_r=before,adjusted_r=after,
          scaling_term=scale,subtracted_signal=genetic,delta_signed=delta,
          abs_change=abs(after)-abs(before),sd_ratio=sa/sb,se=se,lower=delta-1.96*se,
          upper=delta+1.96*se,p=2*norm.sf(abs(delta)/se) if se>1e-11 else 1.)

def compute(entries,raw,clean,obs,names,selected,scores,test,sub,expected,out):
    if expected is None:return
    held=sub.loc[test]
    if held.case.sum()<30:return
    e=held.case.to_numpy()-expected
    w=held.w.to_numpy();groups=held.group.to_numpy()
    table=[]
    for j,r in enumerate(entries):
        k=r['protein'];ix=selected[r['feature']]
        use=obs[test,ix]&np.isfinite(scores[k][test])
        rec=decompose(raw[test,j].astype(float),clean[test,j].astype(float),e,w*use,groups)
        table.append(dict(protein=k,source=r['source'],screen_change=r['change'],
                     discovery_R2=r['discovery_R2'],high_genetic=r['high_genetic'],**rec))
    pd.DataFrame(table).to_csv(out/'stress_genetic_gain.csv',index=False)
