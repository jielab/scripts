"""Hand-checked risk, censoring, non-reuse and held-out cutoff tests."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'f'))
import numpy as np,pandas as pd
from cohort import SCORES
from tails import rate,topk,pair_indices,twins,rules,compare,fit_probs
y=np.array([1,0,0,1,0,0.])
w=np.array([2,1,0,1,1,1.])
g=np.arange(6)
r=rate(y,w,g,np.arange(6)<3)
assert r['n']==3 and r['censored']==1 and r['events']==1
assert np.allclose([r['PPV'],r['recall'],r['base_risk'],r['coverage']],[2/3,2/3,.5,.5])
assert np.isnan(rate(y,w,g,y>1)['PPV'])
assert np.allclose(topk(np.array([.1,.4,.7,.4]),2),[0,.5,1,.5])
a=np.arange(6)<3
l,h=pair_indices(a,~a,[np.zeros(6)],g,g,np.array([1,1,2,1,3,4]),7)
assert len(l)==2 and len(set(np.array([1,1,2,1,3,4])[np.r_[l,h]]))==4
pairs=twins(y,w,g,a,~a,[g%3],g,g,g,12)
assert pairs['pairs']==3 and pairs['known_pairs']==2 and pairs['both']==pairs['neither']==1
d=pd.DataFrame({'bmi':np.r_[np.linspace(20,40,100),43,44,np.nan],'role':['fit']*100+['test']*3})
for k in SCORES:d[k+'.pts']=80
u=dict(x=np.full((103,8),.2),zero=np.zeros(103),own=np.arange(103,dtype=float))
spec=rules(d,u)[0]
assert spec['bmi_tail01'][1].sum()==3 and spec['diet_p01'][1].sum()==103
assert spec['bmi_tail01'][0].sum()==102 and spec['bmi_tail01'][1][101]
assert np.isclose(spec['bmi_tail01'][2],39.8)
rng=np.random.default_rng(1)
x=rng.normal(size=(1000,2))
z=(x[:,0]+rng.normal(size=1000)>0).astype(float)
f=np.arange(1000)<600;t=np.arange(1000)>=800;c=~(t|f)
p=fit_probs(x,z,np.ones(1000),f,c,t);z[t]=1-z[t]
assert p is not None and np.array_equal(p,fit_probs(x,z,np.ones(1000),f,c,t))
assert compare(y,w,g,a,y+.1,y)['brier_gain']>0
print('PASS weighted PPV, recall, preserved ties, fit-only percentile, unique families, paired counts, ties and test leakage')
import masked
d["bb_LDL"]=d.bmi/10;d["sbp"]=d.bmi*4;d["dbp"]=d.bmi*2
def select(d):
    return {k:(v,a,z) for k,p,v,a,z in masked.flags(d,d.role.eq('fit').to_numpy()) if p==95}
s=select(d)
assert s['LDL'][2]['threshold']==3.9 and s['LDL'][1].sum()==7
assert s['BP'][1].sum()==7 and s['At_least_2'][1].sum()==7
assert not s['BP'][0][-1]
d.loc[100:101,'bb_LDL']=12.
assert select(d)['LDL'][2]['threshold']==s['LDL'][2]['threshold']
m=select(d.drop(columns='bb_LDL'))
assert m['BMI'][0].sum()==102 and not m['LDL'][0].any() and not m['Any_of_3'][0].any()
print('PASS measured LDL, joint BP, missingness, multiple flags and FIT-only P95')
