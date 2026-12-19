#!/usr/bin/env python3
"""Compare observed wins with allele-identity preferences learned on other chromosomes."""
from argparse import ArgumentParser
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
from anchor_audit import read_shards

def fitted(data, keys):
    cell = data.groupby(['chrom',*keys],as_index=False)[['n','winner_first','closer_first','wins']].sum()
    total = cell.groupby(keys)[['n','winner_first']].transform('sum')
    external = total.n - cell.n
    # Pure hold-out estimate. Unseen cells have no externally learned probability.
    valid = external.gt(0)
    c=cell[valid]
    p=(total.winner_first[valid]-c.winner_first)/external[valid]
    expected = p*c.closer_first+(1-p)*(c.n-c.closer_first)
    n=c.n.sum()
    return [n,c.wins.sum()/n,expected.sum()/n,(c.wins.sum()-expected.sum())/n] if n else [0,np.nan,np.nan,np.nan]

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    chroms=[f'chr{i}' for i in range(1,23)]
    models={'context_change':['context','anchor'],
            'context_change_MAF':['context','anchor','MAF_bin'],
            'context_change_MAF_AN':['context','anchor','MAF_bin','AN_bin']}
    rows=[]
    for pop in ['ALL','AFR']:
        data=read_shards(a.root/pop,'choice',chroms)
        for score,g in data.groupby('score'):
            for name,keys in models.items():
                n,obs,null,excess=fitted(g,keys)
                # Refit all training rates and reevaluate overlap in each deletion.
                deleted=np.array([fitted(g[g.chrom.ne(c)],keys)[3] for c in chroms])
                width=t.ppf(.975,21)*np.sqrt(21*deleted.var())
                rows.append([pop,score,name,g.n.sum(),n,obs,null,excess,excess-width,excess+width])
    a.out.parent.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(rows,columns=['population','score','strata','total','supported','observed','expected','excess','ci_low','ci_high']).to_csv(a.out,sep='\t',index=False,na_rep='NA')
if __name__=='__main__':
    main()
