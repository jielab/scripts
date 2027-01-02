"""Perturb held-out families and check weighted paired AUC algebra."""
import numpy as np
import pandas as pd
from types import SimpleNamespace
from smoke import SCORES,auc
from validation import influence,partition,roles,fold_predictions
from proxy_seek import eligibility,clinical,DOMAINS,SETS

def check():
    gen=np.random.default_rng(419)
    n=3000
    y=gen.binomial(1,.35,n)
    w=gen.choice([0,1,1,1.05,1.6],n)
    z=gen.integers(0,40,n)/40
    score,phi=influence(y,w,z)
    assert np.isclose(score,auc(y,w,z)) and abs(phi.sum())<1e-10
    for i in range(12):
        ww=w.copy();ww[i]*=1.0001
        assert np.isclose((auc(y,ww,z)-score)/.0001,phi[i],atol=1e-8)
    g=pd.Series(np.arange(n)//3)
    s=partition(g,2026)
    assert np.all(sum(roles(s,k)=='test' for k in range(10))==1)
    assert np.all(s[::3]==s[2::3])
    for m in ['Clinical_LDL_C','Total_C2BHB','Glu2SM','Citrate2Glu','Glu','Non_HDL_C']:
        assert eligibility(m,'met')!='candidate'
    assert eligibility('GlycA','met')=='candidate'
    d=pd.DataFrame(dict(group=g,age=gen.integers(40,70,n),sex=gen.integers(2,size=n),
                        event=y,case=y,competing=False,control=1-y,time=np.where(y,6.,12.)))
    d['Y.pgs']=gen.normal(size=n)
    d['role']=roles(s,0)
    X=gen.normal(size=(n,16))
    names=np.array(['bb_VITD','met.GlycA','bb_APOA','met.Citrate','bb_GGT']+['bc_z'+str(i) for i in range(11)])
    for j,k in enumerate(SCORES):d[k+'.pts']=np.clip(50+X[:,j]*14+gen.normal(size=n)*5,0,100)
    o=SimpleNamespace(seed=2026,stack_folds=3,inner_folds=3,max_markers=8,screen=16)
    def run():
        q=d[[v+'.pts' for v in SETS['nicotine']]].to_numpy()
        u=clinical(d,['age','sex'],'Y',10)
        return next(fold_predictions(d,u,'standard',X,q,names,o))
    test=d.role.eq('test')
    first=run()
    d.loc[test,'event']=0;d.loc[test,'case']=0;d.loc[test,'control']=1;d.loc[test,'time']=12
    second=run()
    for k in first[1]:np.testing.assert_allclose(first[1][k],second[1][k])
    assert first[5]==second[5]
    d.loc[test,'pa.pts']=0
    third=run()
    assert third[5]==first[5]
    np.testing.assert_allclose(third[1]['replace_pa'],first[1]['replace_pa'])
    assert not np.allclose(third[1]['nicotine_questionnaire'],first[1]['nicotine_questionnaire'])
    print('PASS AUC influence, relatives, held-out outcome and held-out PA perturbations')
if __name__=='__main__':check()
