"""A deterministic small cohort with a known interaction. No real UKB records."""
import tempfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
from models import DRINKS, prepare, adjust, fit, baseline, run_layer, bh

def main():
    rng = np.random.default_rng(20261210)
    n = 480; eid = np.arange(n).astype(str); e = rng.integers(0,2,n)
    d = pd.DataFrame(dict(eid=eid,edu=np.where(e,"high","middle"),age=rng.normal(56,4,n),
        sex=rng.choice(["F","M"],n),inc=rng.choice(["low","high"],n),center=rng.integers(1,4,n),
        scan_site=rng.integers(1,3,n),tdi=rng.normal(size=n)))
    for drink,(u,s) in DRINKS.items():
        d[u]=rng.integers(1,10,n);d[s]=rng.integers(1,10,n)
    d.loc[2,"p20643"]=-121
    a=prepare(d.set_index("eid"))
    assert pd.isna(a.iloc[2].coffee)
    y=np.nan_to_num(a.coffee.to_numpy())*(1+.8*e)+e+rng.normal(size=n)
    cov=adjust(a,"prot")
    m,v,status=fit(a,cov,"coffee",y)
    assert status=="ok" and m["n"]==n-1 and v[3,2]>0
    for strict in (False,True):
        meta,res,_=fit(a,cov,"coffee",y,strict=strict)
        b=a.coffee.notna() & (a.coffee.ne(0) if strict else True)
        x=(a.coffee[b]>0).astype(float) if strict else a.coffee[b]/a.coffee[b].std()
        ee=a.degree[b]
        X=np.column_stack((np.ones(b.sum()),ee,x,ee*x,cov[b])); yy=y[b];yy=(yy-yy.mean())/yy.std(ddof=1)
        coef=np.linalg.lstsq(X,yy,rcond=None)[0]; inv=np.linalg.inv(X.T@X)
        score=X*(yy-X@coef)[:,None];V=inv@score.T@score@inv*b.sum()/(b.sum()-X.shape[1])
        L=np.zeros(X.shape[1]);L[1:4]=[1,1 if strict else 2,1]
        assert np.allclose(res[-1,:2],[L@coef,np.sqrt(L@V@L)],rtol=1e-8)
    assert np.allclose(bh([.01,np.nan,.2])[[0,2]],[.03,.3])
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp);o=p/"out";o.mkdir();d.to_csv(p/"cohort.tsv",sep="\t",index=False)
        pd.DataFrame(dict(eid=eid,icv=rng.normal(1500,80,n))).to_csv(p/"icv.tsv",sep="\t",index=False)
        for name in ("img","prot","met"):
            pd.DataFrame(dict(eid=eid)).to_csv(p/f"{name}.ids.tsv",sep="\t",index=False)
            pd.DataFrame(dict(field=["a","b"],label=["first","second"],family=["Volume139","ThicknessDK"] if name=="img" else [name,name])).to_csv(p/f"{name}.fields.tsv",sep="\t",index=False)
            np.array([y,y*0+np.nan],dtype="<f8").tofile(p/f"{name}.bin")
            run_layer(p,o,name);g=pd.read_csv(o/f"{name}.csv");assert (g[g.field=="b"].status!="ok").all() and len(g)==24
            serial = (o/f"{name}.csv").read_bytes()
            run_layer(p,o,name,workers=2)
            assert serial == (o/f"{name}.csv").read_bytes(), name
        pd.DataFrame(dict(eid=eid,enroll=rng.integers(1,4,n),coffee_dose=e,tea_dose=e,**{"w.p26127":abs(y)})).to_csv(p/"webq.tsv",sep="\t",index=False)
        run_layer(p,o,"webq");baseline(p,o)
        gr=pd.read_csv(o/"groups.csv");assert gr[gr.drink=="coffee"].n.sum()==n-1
        assert len(pd.read_csv(o/"webq.csv"))==36
        # Same assay, three different target phenotypes. Confusing Y with degree
        # would make both case contrasts point in the same direction.
        targets=pd.DataFrame({"eid":eid,"anxiety":e,"mdd":1-e,"bmi":rng.normal(25,3,n)})
        targets.to_csv(p/"outcomes.tsv",sep="\t",index=False)
        pd.DataFrame({"outcome":["anxiety","mdd","bmi"],"scale":["binary","binary","continuous"],
                      "status":["measured"]*3}).to_csv(p/"manifest.tsv",sep="\t",index=False)
        effect={}
        for target in targets.columns[1:]:
            run_layer(p,o,"prot",target)
            g=pd.read_csv(o/"prot.csv")
            assert set(g.outcome)=={target}
            if target=="bmi":assert "trait_plus1sd_unsweet_vs_mean_sweet" in set(g.term)
            effect[target]=g.query("field=='a' and drink=='coffee' and term=='interaction'").beta.iloc[0]
        assert np.isclose(effect["anxiety"],-effect["mdd"]) and np.isfinite(effect["bmi"])
    print("PASS: coding, ties, missingness, all four layers, full covariance for both joint contrasts and BH")
if __name__=="__main__":main()
