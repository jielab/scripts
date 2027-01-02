"""Synthetic integration test of both YGB score layouts, held-out swaps and Flux timing."""
from pathlib import Path
import json,sqlite3,tempfile
import numpy as np
import pandas as pd
from smoke import write_data,call
from identity import pairs,wins
from dynamics import histories
from projection import project

def inputs(data,root):
    a=pd.read_csv(data/'all.tsv',sep='\t')
    x=pd.read_csv(data/'prot.raw.tsv',sep='\t')
    rng=np.random.default_rng(654)
    for j,name in enumerate(x.columns[1:]):
        k=name.upper()
        dest=root/'scores'/k/'pgs/cojo';dest.mkdir(parents=True,exist_ok=True)
        g=x[name].fillna(0)*(.45 if j%2 else .10)+rng.normal(size=len(x))
        pd.DataFrame({'#IID':x.eid,k+'.ALLELE_CT':22,k+'.SCORE_SUM':g}).sample(frac=1,random_state=j).to_csv(
            dest/(k+'.cojo.pgs.gz'),index=False,sep='\t')
    dbdir=root/'flux_demo/main/data';dbdir.mkdir(parents=True,exist_ok=True)
    (dbdir/'meta.json').write_text(json.dumps({'event_source_mode':'dated_long_events'}))
    day=int(np.datetime64('2010-01-01','D').astype(int))
    with sqlite3.connect(dbdir/'cohort.sqlite') as db:
        db.executescript('DROP TABLE IF EXISTS participants; DROP TABLE IF EXISTS events; CREATE TABLE participants(eid TEXT PRIMARY KEY,baseline_day INTEGER,exit_day INTEGER,death_day INTEGER); CREATE TABLE events(eid TEXT,day INTEGER,code TEXT);')
        db.executemany('INSERT INTO participants VALUES (?,?,?,NULL)',[(v,day,day+5050) for v in a.eid])
        db.executemany('INSERT INTO events VALUES (?,?,?)',[(v,day+t,k) for i,v in enumerate(a.eid)
            for t,k in [(-500,'I21'),(-400,'DEATH'),(0,'E10'),(10,'N15'),(1826,'J20'),(5010,'K45')]])
        db.executemany('INSERT INTO events VALUES (?,?,?)',[(v,day+t,'I10') for i,v in enumerate(a.eid)
            for t in [-750,-100,110,1700] if rng.random()<.35])
    masks,state,meta=histories(dbdir,a,[0,2,5],'cvd_cad','I20|I21|I22|I23|I24|I25')
    assert masks[0].all() and (state[0][:,0,0]<=2).all()
    assert not state[0][:,1:].any() and np.all(state[2][:,2,0]==1)
    assert not state[5][:,3:].any() and (state[0][:,0,3]<=1).all()
    print('PASS target, same-day, death and future exclusions, blackout')

def guards():
    rng=np.random.default_rng(87);n=1600
    d=pd.DataFrame(dict(age=50,sex=0,group=np.arange(n)//2))
    u=dict(mean=np.repeat([.1,.3],n//2),own=rng.normal(size=n))
    ij=pairs(d,u,np.arange(n),1)
    assert len(np.unique(d.group.to_numpy()[ij]))==ij.size and (u['mean'][ij[0]]==u['mean'][ij[1]]).all()
    x=rng.normal(size=(n,4))
    assert np.all(wins(x,x,ij)==1) and np.all(wins(x,-x,ij)==0) and np.all(wins(x*0,x,ij)==.5)
    assert abs(wins(x,rng.normal(size=x.shape),ij).mean()-.5)<.10
    g=rng.normal(size=n)
    desc=np.arange(n)<800
    y=1.4*g+rng.normal(size=n)
    args=(g,np.ones(n,bool),desc,~desc,np.c_[np.ones(n),u['own']])
    z,r=project(y,*args)
    y[~desc]*=-5
    zz,rr=project(y,*args)
    assert r['discovery_R2']>.5 and r['discovery_R2']==rr['discovery_R2']
    assert np.allclose(z[desc],zz[desc]) and abs(np.corrcoef(g[desc],z[desc,1])[0,1])<1e-6
    print('PASS family disjointness, exact totals, exchange, null, test perturbation')

def workflow(root):
    write_data(root)
    inputs(root/'data',root)
    opts=['--analysis-root',root/'out','--traits','cvd_cad','--submit','local','--cores',1]
    print(call('fit_risk_models','--former','off',*opts,'--data',root/'data','--dir-pgs',root/'gwas/main/common',
             '--biom','prot,met','--flux','required','--flux-root',root/'flux_demo','--cojo-root',root/'scores',
             '--iterations',8,'--trees',6,'--modules',3,'--budget',8,'--bootstrap',22))
    call('paper',*opts)
    p=root/'out/paper'
    get=lambda k:pd.read_csv(p/(k+'.csv'))
    assert {'fixed_raw','fixed_clean','fixed_protected','rebuilt_clean','both'}<=set(get('proxy_assignment').panel)
    assert {'count','frozen','dual','blackout'}<=set(get('flux_prediction').model)
    assert not get('flux_molecular').empty and not get('proxy_axes').empty
    chain=get('proxy_chain')
    assert chain.status.eq('ok').any()
    complete=chain[chain.status=='ok']
    assert np.allclose(complete.p,complete[['p_alignment','distal_p','residual_p']].max(axis=1))
    assert complete.start_year.eq(0).all() and complete.end_year.eq(10).all()
    assert (p/'Proxy.xlsx').is_file()
    assert (p/'Evidence.xlsx').is_file()
    assert (get('analysis_coverage').stress_tube>0).all()
    ab=get('course_ablation')
    assert len(ab)==10 and (ab.components==7).sum()==8 and ab.status.eq('ok').all()
    assert np.allclose((ab.gain.iloc[0]-ab.gain)[1:],ab.attenuation[1:])
    assert 'hba1c_ngsp' in ab.clinical_values.iloc[-1]
    draws=get('stress_random')
    assert set(draws.target)=={'tube','owner_adjusted'}
    for t,k in [('tube','stress_tube'),('owner_adjusted','stress_strata')]:
        v=get(k).query("task=='composition' and panel=='YS' and match=='total'")
        for row in v.itertuples():
            assert np.allclose(draws[(draws.platform==row.platform)&(draws.target==t)].observed,row.estimate)
    assert {'YS','NS'} <= set(get('stress_tube').panel)
    assert {'prot','met','both'} <= set(get('stress_joint_tube').panel)
    for name in ['course_cox','stress_random','stress_genetic_gain']:
        assert not get(name).empty,name
    assert not list((root/'out').rglob('*.lock'))
    for f in p.glob('*.csv'):assert 'eid' not in pd.read_csv(f,nrows=0).columns
    print('PASS molecular scoring, history updating, aggregation and no ID output')
if __name__=='__main__':
    guards()
    with tempfile.TemporaryDirectory() as tmp:workflow(Path(tmp))
