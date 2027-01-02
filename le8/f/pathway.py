"""Reactome over-representation with on-platform and screened backgrounds."""
import gzip
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from metrics import bh

def gmt(file):
    op=gzip.open if str(file).endswith('.gz') else open
    sets=[]
    with op(file,'rt') as f:
        for line in f:
            row=line.rstrip().split('\t')
            if len(row)<3:continue
            name,identifier=row[:2]
            if identifier.startswith('R-') and not identifier.startswith('R-HSA-'):continue
            sets.append((identifier,name,set(k.strip().upper() for k in row[2:] if k.strip())))
    if not sets:raise ValueError("No human pathway gene sets")
    return sets

def symbol(v):
    # Do not turn a composite or multi-target assay into multiple independent hits.
    return str(v).removeprefix('prot.').upper()

def ora(sets,pool,members):
    available=set(pool.feature.map(symbol))
    eligible=set(pool.loc[pool.eligible.astype(str).str.lower()=='true','feature'].map(symbol))
    mapped=set().union(*(v[2] for v in sets))
    ys=members[members.panel.eq('YS')].copy()
    ys['symbol']=ys.feature.map(symbol)
    ys['in_GMT']=ys.symbol.isin(mapped)
    rows=[]
    for kind,univ in [('assayed',available),('eligible',eligible)]:
        if not set(ys.symbol)<=univ:raise ValueError("YS members outside measured protein background")
        terms=[(i,k,g&univ) for i,k,g in sets if 5<=len(g&univ)<=300]
        for group,tab in ys.groupby('module'):
            genes=set(tab.symbol)
            for code,key,v in terms:
                hits=genes&v
                rows.append(dict(background=kind,module=group,term=code,pathway=key,N=len(univ),
                    K=len(v),n=len(genes),k=len(hits),overlap='|'.join(sorted(hits))))
    data=pd.DataFrame(rows)
    if len(data):
        data['p']=hypergeom.sf(data.k-1,data.N,data.K,data.n)
        data['fold']=data.k*data.N/(data.K*data.n)
        data['q']=bh(data.p)
    return data,ys[['module','feature','symbol','in_GMT','loading']]

def concordance(df):
    if df.empty:return df
    key=['Y','module','term','pathway']
    cols=['k','overlap','N','K','n','fold','p','q_across_requested']
    a,b=[df.loc[df.background.eq(k),key+cols] for k in ['assayed','eligible']]
    ans=a.merge(b,on=key,validate='one_to_one',suffixes=('_all','_eligible'))
    return ans[(pd.to_numeric(ans.k_all)>=2)&(pd.to_numeric(ans.k_eligible)>=2)].assign(
        max_q=lambda u:u[['q_across_requested_all','q_across_requested_eligible']].astype(float).max(axis=1)
    ).sort_values(['max_q','p_all'])

def prior():
    """Recompute ORA for archived cohorts, using the marker_pool from each fitted trait."""
    import argparse
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--gmt',type=Path,default=Path(__file__).resolve().parents[1]/'ref/ReactomePathways.gmt.gz')
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    archived_edges(a.root,a.out,a.gmt)
    sets=gmt(a.gmt);tables=[];coverage=[]
    for f in sorted((a.root/'fit_risk_models').glob('*/prot/module_members.csv')):
        y=f.parents[1].name
        v,h=ora(sets,pd.read_csv(f.with_name('marker_pool.csv')),pd.read_csv(f))
        tables.append(v.assign(Y=y));coverage.append(h.assign(Y=y))
    if not tables:raise ValueError('Need fit_risk_models/Y/prot/module_members.csv and marker_pool.csv')
    z=pd.concat(tables,ignore_index=True)
    if z.empty:raise ValueError('No pathways with 5 to 300 assayed members')
    z['q_across_requested']=bh(z.p)
    z.to_csv(a.out/'YS_pathway.csv.gz',index=False)
    concordance(z).to_csv(a.out/'pathway_agreement.csv',index=False)
    pd.concat(coverage).to_csv(a.out/'pathway_mapping.csv',index=False)


def pillar_ora(sets,names,labels,edges):
    """Test the entire discovery signature rather than just the top 50 markers.
    Only zero-hit rows (P=1) may be compressed. Preserve full denominators.
    """
    allgenes={symbol(k) for k in names}
    terms=[(i,n,g&allgenes) for i,n,g in sets if 5<=len(g&allgenes)<=300]
    hits=[];n_tests=len(terms)*len(labels)
    for lab in labels:
        e=edges[edges.pillar.eq(lab)]
        selected={symbol(k) for k in e.feature}
        for key,name,genes in terms:
            both=genes&selected
            if not both:continue
            hits.append(dict(pillar=lab,term=key,pathway=name,N=len(allgenes),K=len(genes),n=len(selected),
                k=len(both),overlap='|'.join(sorted(both)),tests=n_tests))
    df=pd.DataFrame(hits)
    if len(df):
        df['p']=hypergeom.sf(df.k-1,df.N,df.K,df.n)
        df['fold']=df.k*df.N/(df.n*df.K)
        df['q']=padded(df.p,n_tests)
    return df,pd.DataFrame([dict(terms=len(terms),pillars=len(labels),total=n_tests,represented=len(df))])

def padded(p,n):
    if int(n)<len(p):raise ValueError('Inconsistent hypothesis count')
    return bh(np.r_[np.asarray(p,float),np.ones(int(n)-len(p))])[:len(p)]

def archived_edges(root,dest,gmtfile):
    sets=gmt(gmtfile)
    raw=[];counts=[]
    for f in sorted((root/'fit_risk_models').glob('*/prot/pillar_edges.csv')):
        y=f.parents[1].name
        edges=pd.read_csv(f)
        labels=pd.read_csv(f.with_name('pillar_recovery.csv')).pillar.unique()
        names=pd.read_csv(f.with_name('marker_pool.csv')).feature
        x,n=pillar_ora(sets,names,labels,edges)
        raw.append(x.assign(Y=y));counts.append(n.assign(Y=y))
    if not counts:return
    a=pd.concat(raw,ignore_index=True);z=pd.concat(counts)
    z.to_csv(dest/'pillar_tests.csv',index=False)
    if len(a):
        a['global_q']=padded(a.p,z.total.sum())
        a.sort_values('p').to_csv(dest/'pillar_pathways.csv.gz',index=False)

if __name__=='__main__':prior()


# - ReactomePathways.gmt.gz contains the GMT member of the [Reactome download](https://reactome.org/download/current/ReactomePathways.gmt.zip), recompressed with gzip without changing its contents. Archive member dated 2026-12-11, 2,888 records. Credit to the Reactome Consortium. [Data access](https://reactome.org/download-data) and [licence](https://reactome.org/about/license). See also [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
# - NG2026_ST1.tsv contains protein symbols, platform labels and the published R² numbers from Supplementary Table 1 of [Fusco et al., Nature Genetics (2026)](https://doi.org/10.1038/s41588-026-02822-5). This small reference table is used for descriptive comparison only. No genotype weights or participant data are included.
