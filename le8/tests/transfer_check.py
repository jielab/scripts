import numpy as np,pandas as pd,sys,tempfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'f'))
from transfer import run
from scipy.special import expit
rng=np.random.default_rng(18)
n=50000
# Split by family. A random subset of entire families contributes the proteome.
x=rng.choice([0,.2,.8,1],(n,8),replace=True)
g=rng.normal(size=n); age=rng.integers(40,70,n); sex=rng.binomial(1,.5,n)
c=np.c_[(age-55)/10,sex,rng.normal(size=n)]
u=dict(x=x,mean=x.mean(1),own=g,c=c)
z=x[:,0]-x[:,5]
d=pd.DataFrame(dict(role_code=np.repeat(rng.integers(1000,size=n//2),2),group=np.arange(n)//2,case=rng.binomial(1,expit(-2+1.9*z+.3*g)),age=age,sex=sex,w=1.))
a=np.flatnonzero(d.group%3==0)
m=np.column_stack([z,x[:,3]-x[:,4]])+rng.normal(size=(n,2))*.2
store=dict(prot=(a,dict(YS=m[a],NS=rng.normal(size=(len(a),2)))),met=(np.arange(n),dict(YS=m,NS=rng.normal(size=(n,2)))))
with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp)
    run(d,u,store,root,119)
    t=pd.read_csv(root/'proxy_transfer.csv')
    r=t[(t['sample']=='outside_proteomics')&t.panel.eq('prot_YS')&t.stratum.eq('all_pairs')].iloc[0]
    assert r.RR>1.5 and r.RD>.1 and r.p<.01
    print('PASS planted synthetic risk gradient and protein-unassayed transport',flush=True)
    b=pd.read_csv(root/'proxy_advantage.csv')
    assert b.delta_RD.notna().any()
    before=(root/'proxy_weights.csv').read_bytes()
    d.loc[d.role_code>=800,'case']=0
    run(d,u,store,root,119)
    assert (root/'proxy_weights.csv').read_bytes()==before
    print('PASS transfer coefficients unchanged after held-out outcome perturbation')
