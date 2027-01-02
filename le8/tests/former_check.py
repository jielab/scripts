"""Synthetic image timing and outcome leakage regression test, no project data."""
from smoke import write_data,root
import sqlite3,json,datetime as dt,sys
from pathlib import Path
import numpy as np,pandas as pd
from collections import defaultdict
from types import SimpleNamespace
from landmark import extract,days
from former import zscale
from validation import partition,roles

def make(folder,n=1800):
    write_data(folder,n)
    base=folder/'analysis/2.flux/main/data';base.mkdir(parents=True)
    (base/'meta.json').write_text(json.dumps({'event_source_mode':'dated_long_events'}))
    d=pd.read_csv(folder/'data/all.tsv',sep='\t')
    db=sqlite3.connect(base/'cohort.sqlite')
    db.executescript('''CREATE TABLE participants(eid TEXT PRIMARY KEY,baseline_day INTEGER,exit_day INTEGER,death_day INTEGER);
     CREATE TABLE observations(eid TEXT,day INTEGER,modality TEXT,values_json TEXT);
     CREATE TABLE events(eid TEXT,day INTEGER,code TEXT);''')
    day=lambda v:(dt.date.fromisoformat(v)-dt.date(1970,1,1)).days
    b=day('2010-01-01');v=day('2013-06-01')
    rng=np.random.default_rng(234)
    for j,row in d.iterrows():
        i=row.eid
        db.execute('INSERT INTO participants VALUES(?,?,?,?)',(i,b,day('2023-04-01'),None))
        if j%17==0:db.execute('INSERT INTO events VALUES(?,?,?)',(i,v,'I21'))
        db.execute('INSERT INTO events VALUES(?,?,?)',(i,v-90,'E11'))
        db.execute('INSERT INTO events VALUES(?,?,?)',(i,v+100,'N13'))
        x=dict(p22409=10+row['pa.pts']/10+rng.normal(),p24105=row.sbp+rng.normal(),
               p22407=row.bmi+rng.normal(),p24120=row.sbp,p4080=row.sbp)
        for t,a in [(v,x),(v+180,dict(p22409=10000)),(b,dict(p22409=99999))]:
            db.execute('INSERT INTO observations VALUES(?,?,?,?)',(i,t,'img',json.dumps(a)))
    db.commit();db.close()
    opt=SimpleNamespace(study_end='2023-04-01',image_years=5.,flux_root=base,history='linked',death='competing',
                      endpoint=dict(trait='cvd_cad',icd10='synthetic'),idp_map=None)
    d['time']=10.;d['event']=0;d['died']=False
    d.loc[1,'time']=2.;d.loc[2,'time']=5.;d.loc[2,'event']=1
    t=defaultdict(list)
    ix,sub,im,h=extract(d,np.ones(len(d),bool),opt,t)
    assert 0 not in ix and 1 not in ix and sub.loc[ix==2,'case'].sum()==1
    assert np.isfinite(im.to_numpy()).all() and im.thigh_muscle.max()<50
    assert h[:,2].sum()==0 and h[:,1].min()>0 and len(im.columns)==3
    assert 'p4080' not in im and 'p24120' not in im
    a=partition(d.group,73)
    assert sum((roles(a,k)=='test').astype(int) for k in range(10)).min()==1
    u=np.arange(40.)[:,None];fit=u[:,0]<30
    r=zscale(u,fit);u[~fit]=1e6;assert np.allclose(r[fit],zscale(u,fit)[fit])
    print('PASS dated scans, prior diagnosis, pre-index state, distinct families and training-only scaling')
if __name__=='__main__':
    if len(sys.argv)>1:make(Path(sys.argv[1]))
    else:
        import tempfile
        with tempfile.TemporaryDirectory() as v:make(Path(v))
