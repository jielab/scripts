"""Numerical audits that do not read any cohort file."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'f'))
import pandas as pd,numpy as np
from longitudinal import cox_score
from genetic_gain import decompose
from identity import pairs
from scipy.optimize import minimize
rng=np.random.default_rng(72546)
n=620
x=rng.normal(size=(n,3));z=rng.normal(size=n);g=np.arange(n)//2
time=np.ceil(rng.exponential(np.exp(-x[:,0]*.4-z*.6))*10)
events=(time<=16).astype(float);time=np.minimum(time,16)
b,se,p,info=cox_score(time,events,x,z[:,None],g)[0]
# Independent O(n^2) construction of Breslow risk sets and sandwich.
sets=[(np.flatnonzero(time>=t),np.flatnonzero((time==t)&(events==1))) for t in np.unique(time[events==1])]
def nll(a):
 eta=x@a
 return sum(len(k)*np.log(np.exp(eta[r]).sum())-eta[k].sum() for r,k in sets)
a=minimize(nll,np.zeros(3),tol=1e-10).x
V=np.c_[x,z];I=np.zeros((4,4));psi=np.zeros_like(V)
for r,k in sets:
 w=np.exp(x[r]@a);w/=w.sum()
 d=V-w@V[r]
 I+=len(k)*d[r].T@(w[:,None]*d[r])
 psi[k]+=d[k];psi[r]-=len(k)*w[:,None]*d[r]
j=np.linalg.inv(I)
np.testing.assert_allclose([b,se,info],[(j@psi.sum(0))[-1],np.linalg.norm(np.bincount(g,weights=psi@j[:,-1])),1/j[-1,-1]],rtol=1e-5)
assert p<1e-7 and b>0
raw=z+x[:,1];clean=z
res=decompose(raw,clean,events,rng.uniform(.7,2,n),g)
assert np.isclose(res['adjusted_r']-res['raw_r'],res['scaling_term']+res['subtracted_signal'])
assert decompose(z,z,events,np.ones(n),g)['p']==1.
d=pd.DataFrame(dict(group=g,sex=1,age=50))
u=dict(x=rng.integers(0,2,size=(n,8)),mean=np.zeros(n),own=np.zeros(n))
ij=pairs(d,u,np.arange(n),1,[2,5])
assert np.all(u['x'][ij[0]][:,[2,5]]==u['x'][ij[1]][:,[2,5]])
assert np.unique(g[ij]).size==ij.size
print('PASS Cox score, ties, family sandwich, genetic decomposition, exact locks')
