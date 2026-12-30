"""Small deterministic checks of endpoint timing, family leakage and score contracts."""
import sys, tempfile, json
from types import SimpleNamespace
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/"f"))
from cohort import classify, split_groups, load_pgs
from metrics import censoring, auc
from predict import derive, designs
from cohort import SCORES


def run():
    a=pd.DataFrame(dict(date_attend=["2010-01-01"]*9,birth_date="1956-02-01",
        date_death=[None,None,"2015-01-01","2014-01-01"]+[None]*5,date_lost=None,
        fod_icd10_Y=["2006-01-01","2010-01-01","2015-01-01","2015-01-01",None,None,None,"1900-01-01",None],
        cnt_icd10_Y=[1,1,1,1,0,0,1,1,0],cnt_ref_Y=[0,0,0,0,1,1,0,0,0],
        fod_ref_Y=[None]*4+["2008-06-01","2011-01-01",None,None,None]))
    e,s=classify(a,"Y","2023-04-01")
    assert e.state.tolist()==["prevalent","prevalent","incident","death_first","prevalent","followed",
                             "uncertain","uncertain","followed"]
    assert classify(a,"Y","2023-04-01","icd")[0].state.iloc[4]=="followed"
    assert classify(a.drop(columns=["cnt_ref_Y","fod_ref_Y"]),"Y","2023-04-01")[1]=="icd10"
    d=pd.DataFrame(dict(role="fit",time=[1.,2.,3.,12.],event=[0,0,1,0],
                   case=[0,0,1,0],competing=[False,True,False,False],control=[False,True,False,True]))
    assert np.allclose(censoring(d,10.),[0,4/3,4/3,4/3])
    g=pd.Series(["aa","aa","zz","xy","xy","hh"])
    assert np.array_equal(split_groups(g,2026),split_groups(g.iloc[::-1],2026)[::-1])
    assert split_groups(g,2026)[0]==split_groups(g,2026)[1]
    y=np.array([1,0,0,1,1,0]); w=np.array([1.,2.,1.,0.,4.,2.]); z=np.array([.1,.1,.5,.6,.7,.3])
    assert np.isclose(auc(y,w,z),roc_auc_score(y,z,sample_weight=w))
    with tempfile.TemporaryDirectory() as tmp:
        tmp=Path(tmp); f=tmp/"Y/pgs/csx/Y.csx.pgs"
        f.parent.mkdir(parents=True)
        v=pd.DataFrame({"#IID":["007","004","015"],"Y.ALLELE_CT":[90,80,0],"Y.SCORE_SUM":[.2,.4,0.]})
        def score():
            v.to_csv(f,sep="\t",index=False)
            o=SimpleNamespace(pgs_dir=tmp,pgs_format="csx",pgs_files={f.name:[f.stat().st_size,f.stat().st_mtime_ns]})
            d=pd.DataFrame({"eid":["004","007","015"],"Y.pgs":[99.,99.,99.]})
            load_pgs(d,o,tmp,"Y")
            return d["Y.pgs"].values
        assert np.allclose(score(),[.4,.2,np.nan],equal_nan=True)
        gz=f.with_suffix(".pgs.gz")
        v.to_csv(gz,sep="\t",index=False)
        try: score()
        except ValueError as exc: assert "Two individual scores" in str(exc)
        else: raise AssertionError("Ambiguous individual scores accepted")
        f.unlink()
        f=gz
        assert np.allclose(score(),[.4,.2,np.nan],equal_nan=True)
        v.loc[1,"#IID"]="007"
        try: score()
        except ValueError: pass
        else: raise AssertionError("duplicate PGS IDs accepted")
    rng=np.random.default_rng(964)
    n=200
    d=pd.DataFrame({"age":rng.normal(size=n),"sex":rng.integers(0,2,n),
                  "Y.pgs":rng.normal(size=n),"role":["fit"]*120+["test"]*80})
    scores=[v+".pts" for v in SCORES]
    d[scores]=rng.choice([0.,50.,100.],size=(n,len(scores)))
    d.loc[0,scores]=100.; d.loc[0,["bmi.pts","bp.pts"]]=0.
    d.loc[1,scores]=75.
    def make():
        u=derive(d,["age","sex"],scores,["Y.pgs"],"Y")
        return dict(designs(u,np.ones(8)/8))
    before=make()
    assert before["equal"][0,0]==before["equal"][1,0]==.25
    assert np.allclose(before["fail_two"][:2,-1],[1.,.25])
    assert np.allclose(before["graded_penalty"][:2,-1],[.65,.25])
    d.loc[120:,"Y.pgs"]+=100
    d.loc[120:,scores]=0
    d["alcohol_now"]=rng.normal(size=n)
    d["bmi"]=rng.normal(size=n)
    after=make()
    assert all(np.allclose(v[:120],after[k][:120]) for k,v in before.items())
    print("PASS timing, IPCW, ties, families, own-PGS mapping, fail rules, training isolation")

if __name__=="__main__": run()
