"""Held-out perturbations and exact reconstruction on synthetic observations."""
from types import SimpleNamespace
import numpy as np
import pandas as pd
from smoke import split_groups
from proxy_seek import panel_masks, eligibility, proxy_seek,DOMAINS,questionnaire

def test():
    mask=panel_masks(['bb_LPA','bb_TG','met.Total_P','met.GlycA','bb_VITD'])['without_lipoproteins']
    assert mask.tolist()==[False,False,False,True,True]
    rng=np.random.default_rng(173)
    n=1800
    x=rng.normal(size=(n,27))
    Y=np.clip(50+x[:,:5]*20+rng.normal(size=(n,5)),0,100)
    x[rng.uniform(size=x.shape)<.05]=np.nan
    names=np.array(['bc_f'+str(j) if j<13 else 'met.m'+str(j) for j in range(x.shape[1])])
    group=pd.Series(np.arange(n)//2)
    fit=np.arange(n)<1200
    o=SimpleNamespace(seed=2026,outer_folds=5,inner_folds=3,screen=18,max_markers=8)
    def run():return proxy_seek(x,Y,group,fit,names,o)
    z,b,t,_=run()
    assert t.markers.max()<=8 and len(t)==5*5*4
    assert np.corrcoef(z['combined'][~fit,0],Y[~fit,0])[0,1]>.85
    # Exact recreation using exported weights, prior to averaging folds.
    w=b[(b.domain=='sleep')&(b.panel=='combined')]
    all_pred=[]
    for i,fold in w.groupby('fold'):
        j=pd.Index(names).get_indexer(fold.marker)
        m=np.nan_to_num((x[:,j]-fold.center.to_numpy())/fold.scale.to_numpy())
        all_pred.append(np.clip(fold.intercept.iloc[0]+m@fold.coefficient.to_numpy(),0,100))
    assert np.allclose(np.mean(all_pred,axis=0)[~fit],z['combined'][~fit,0])
    Y[~fit]=0
    zz,bb,tt,_=run()
    assert all(np.allclose(z[tag],zz[tag]) for tag in z) and bb.equals(b) and tt.equals(t)
    x[~fit]=1e4
    zz,bb,tt,_=run()
    assert bb.equals(b) and tt.equals(t) and all(np.allclose(z[tag][fit],zz[tag][fit]) for tag in z)
    hold=(split_groups(group,o.seed+127)%o.outer_folds==0)&fit
    Y[hold]=100
    zz,bb,tt,_=run()
    assert all(np.allclose(z[tag][hold],zz[tag][hold]) for tag in z)
    for col in ('bb_HBA1C','bb_HDL','bb_GLU','bb_LDL','bb_TC','bb_UCRE','bc_test_i1','bb_plate','bc_abc_flag','age'):
        assert eligibility(col,'bbc')!='candidate',col
    assert all(eligibility(k,'met')!='candidate' for k in ['glucose','met.glucose','eid','date','p30780','batch','outcome','case','PGS'])
    assert eligibility('bc_WBC','bbc')==eligibility('bb_CRP','bbc')=='candidate'
    d=pd.DataFrame(dict(sex=[0,1,0,1,0],alcohol_dose=[7.,7.,np.nan,np.nan,99.],
                  alcohol_missing=[0,0,0,0,1],alcohol_now=[1,1,1,0,0]))
    for k in DOMAINS:d[k+'.pts']=0.
    assert np.allclose(questionnaire(d)[:,3],[80.,100.,np.nan,100.,np.nan],equal_nan=True)
    print('PASS nested family isolation, held-out labels and markers, reconstruction, exclusions, alcohol coding')
if __name__=='__main__':test()
