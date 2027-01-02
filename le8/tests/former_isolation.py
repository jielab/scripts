"""Invariance of objective input tensors to outcome and questionnaire changes on test families."""
from smoke import root,SCORES
from types import SimpleNamespace
from collections import defaultdict
import tempfile
from pathlib import Path
from threadpoolctl import threadpool_limits
import numpy as np,pandas as pd
from validation import partition,roles
from former import onefold

def run():
    r=np.random.default_rng(92)
    n=1250;u=r.normal(size=(n,8))
    d=pd.DataFrame(dict(age=r.uniform(44,70,n),sex=r.integers(2,size=n),tdi=r.normal(size=n),group=np.arange(n)//2,
                        time=6.,event=0,competing=False,elapsed=3.,bmi=27+u[:,4],bb_LDL=3+u[:,5]/5,nonhdl=115+u[:,5],
                        hba1c_ngsp=5+u[:,6]*.2,sbp=120+u[:,7]*4,dbp=82+u[:,7]*2))
    d['cvd_cad.pgs']=r.normal(size=n);d['role']=roles(partition(d.group,87),0)
    d['case']=r.integers(2,size=n);d['control']=d.case.eq(0);d['event']=d.case;d.loc[d.case.eq(1),'time']=3.
    for i,k in enumerate(SCORES):d[k+'.pts']=np.clip(60+u[:,i]*13,0,100)
    names=np.array(['met.x'+str(i) for i in range(16)])
    x=np.column_stack([u,r.normal(size=(n,8))]);im=pd.DataFrame(dict(thigh=u[:,1],lv=u[:,7]))
    opt=SimpleNamespace(seed=122,endpoint=dict(trait='cvd_cad'),cores=1,former_device='cuda',epochs=1,
                        patience=1,former_batch=1024,screen=10,max_markers=8,inner_folds=3,stack_folds=3)
    def fit(tmp):
        from accelerator import begin
        import shutil
        if hasattr(opt,'gpu_stage'):shutil.rmtree(opt.gpu_stage)
        begin(opt,Path(tmp))
        onefold(d,['age','sex','tdi'],opt,Path(tmp),defaultdict(list),
                       dict(cohort='scan',years=5.,fold=1),x,names,im)
        tensors={}
        for path in (opt.gpu_stage/'input'/'scan.01').glob('*.npz'):
            with np.load(path) as z:
                tensors[path.stem]=np.column_stack([z[k] for k in z.files]) if path.stem!='common' else z['y']
        return tensors
    with tempfile.TemporaryDirectory() as tmp,threadpool_limits(limits=1):
        a=fit(tmp);te=d.role.eq('test')
        d.loc[te,'case']=1-d.case[te];d.loc[te,'control']=d.case[te].eq(0)
        b=fit(tmp)
        for k in a:np.testing.assert_allclose(a[k],b[k],atol=1e-6)
        for k in SCORES[:4]:d.loc[te,k+'.pts']=0
        d.loc[te,['bp.pts','sbp','dbp']]=[5,200,110]
        c=fit(tmp)
        np.testing.assert_allclose(a['T_noBP'],c['T_noBP'],atol=1.e-6)
        assert not np.allclose(a['T_score'],c['T_score'])
        print('PASS all exported tensors independent of test outcomes. T_noBP ignores held-out answers and measured BP.')
if __name__=='__main__':run()
