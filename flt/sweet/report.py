"""Aggregate-only manuscript fill sheet. Full tables retain null/failed tests."""
import sys
from pathlib import Path
import pandas as pd
if __name__=="__main__":
    root=Path(sys.argv[1]); out=root/"tables"; results=[]
    for layer in ["img","prot","met","webq"]:
        x=pd.read_csv(out/f"{layer}.csv")
        for (term,drink),g in x.groupby(["term","drink"],sort=False):
            ok=g[g.status.eq("ok")];sig=ok[ok.q<.05]
            results.append(dict(layer=layer,drink=drink,term=term,planned=len(g),estimable=len(ok),q05=len(sig),
                n_min=ok.n.min(),n_max=ok.n.max()))
    pd.DataFrame(results).to_csv(out/"fill_counts.csv",index=False)
    joint_terms=[term for term in x.term.unique() if "_unsweet_vs_" in term]
    if len(joint_terms)!=1:raise ValueError("Expected a single strict group comparison")
    for term in [joint_terms[0],"interaction"]:
        pieces=[]
        for k in ["img","prot","met","webq"]:
            x=pd.read_csv(out/f"{k}.csv");x=x[(x.term==term)&(x.status=="ok")]
            a=x[x.drink=="coffee"].merge(x[x.drink=="tea"],on="field",suffixes=("_coffee","_tea"),validate="one_to_one")
            a["layer"]=k;a["both_q05_concordant"]=(a.q_coffee<.05)&(a.q_tea<.05)&(a.beta_coffee*a.beta_tea>0)
            pieces.append(a)
        pd.concat(pieces,ignore_index=True).to_csv(out/f"compare_{term}.csv",index=False)
    print("Manuscript counts and concordance tables written.")
