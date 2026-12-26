"""Candidate-gene over-representation and clustering on the local MSigDB release."""
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import squareform
from scipy.stats import hypergeom,false_discovery_control


def run():
    native = Path(os.environ["FLT_NATIVE"])
    out = Path(os.environ["FLT_OUT"])/"03annotation/enrichment"
    candidates = set(pd.read_csv(out/"candidate_gene_evidence.csv").ensembl)
    universe = set(pd.read_csv(Path(os.environ["FLT_REFERENCE_CACHE"])/"genes.tsv",sep="\t").GENE)
    query = sorted(candidates & universe)
    sets = {}
    for line in (native/"magma/sets.txt").read_text().splitlines():
        name,*ids = line.split()
        sets[name] = set(ids) & universe
    rows = []
    for name,ids in sets.items():
        hits = len(ids.intersection(query))
        fold = (hits/len(query))/(len(ids)/len(universe)) if query else np.nan
        rows.append((name,len(universe),len(query),len(ids),hits,fold,hypergeom.sf(hits-1,len(universe),len(ids),len(query))))
    tab = pd.DataFrame(rows,columns=["Description","background_N","query_N","genes_in_set","#GeneInGOAndHitList","Enrichment","P"])
    tab["q"] = false_discovery_control(tab.P)
    tab["Log(q-value)"] = np.log10(tab.q.clip(lower=1e-300))
    sig = tab[(tab.P<.01)&(tab.q<.05)&(tab["#GeneInGOAndHitList"]>=3)&(tab.Enrichment>1.5)].sort_values(["q","P","Description"]).copy()
    if len(sig)>1:
        membership=np.array([[g in sets[term] for g in query] for term in sig.Description],dtype=float)
        size=membership.sum(axis=1)
        agreement = 1-(size[:,None]+size-2*membership@membership.T)/len(query)
        frac=size/len(query)
        chance=frac[:,None]*frac+(1-frac[:,None])*(1-frac)
        kappa=np.divide(agreement-chance,1-chance,out=np.ones_like(chance),where=chance<1)
        dist=np.clip(1-kappa,0,2);np.fill_diagonal(dist,0)
        sig["cluster"]=fcluster(linkage(squareform(dist,checks=False),method="average"),.7,criterion="distance")
    else:
        sig["cluster"]=np.arange(1,len(sig)+1)
    tab.merge(sig[["Description","cluster"]],how="left").sort_values(["q","P"]).to_csv(out/"all-terms.csv",index=False)
    sig.drop_duplicates("cluster").to_csv(out/"representatives.csv",index=False)


if __name__=="__main__":
    run()
