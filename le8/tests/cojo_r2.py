"""Exercise the user's exact per-protein format. All data are artificial."""
from pathlib import Path
import json,sys,subprocess,tempfile
import pandas as pd
import numpy as np
from scipy.stats import linregress
from openpyxl import load_workbook
from smoke import root,write_data

def run(b):
    D=b/'data';write_data(b,1400)
    d=pd.read_csv(D/'all.tsv',sep='\t')
    d['genetic_sex']=d.sex
    ids=['TESTX','TESTY','TESTZ']+['A'+str(i).zfill(6) for i in range(3,len(d))]
    d['eid']=ids
    d=d[['eid','age','sex','ethnic.c','genetic_sex']]
    d['ethnic.c']='White'
    d.to_csv(D/'all.tsv',index=False,sep='\t')
    p=b/'gwas/prot/common';rng=np.random.default_rng(156)
    x=pd.DataFrame({'eid':ids})
    x['ABO']=rng.normal(size=len(d));x['ABO2']=x.ABO+.01*rng.normal(size=len(d))
    x['SKIP']=rng.normal(size=len(d));x['NOSCORE']=0.1*x.SKIP
    x.loc[18,'ABO']=np.nan
    x.to_csv(D/'prot.raw.tsv',index=False,sep='\t')
    for k in ['ABO','ABO2','SKIP']:
        q=p/k/'pgs/cojo';q.mkdir(parents=True)
        v=x[k].fillna(0)+(.55 if k=='ABO' else .8 if k=='ABO2' else 8)*rng.normal(size=len(d))
        if k=='ABO':
            v.iloc[:3]=[-6.18,.17,-26.3]
            g=v.copy()
        z=pd.DataFrame({'#IID':ids,k+'.ALLELE_CT':276,k+'.SCORE_SUM':v})
        z.iloc[20,1]=0
        z.sample(frac=1,random_state=5).to_csv(q/(k+'.cojo.pgs.gz'),index=False,sep='\t')
    # A COJO-only R2 job must ignore optional external weights even when present.
    (b/'inputs').mkdir()
    (b/'inputs/weights.tsv').write_text('unused\n')
    cmd=[str(root/'1.pQTL.sh'),'r2','--primary','cojo','--submit','local','--data',str(D),'--engine','python',
        '--inputs',str(b/'inputs'),'--cojo-root',str(p),'--min-measured','2','--cores','2','--analysis-root',str(b/'result')]
    out=b/'result/1.pQTL'
    for arguments,pre in [(['--protein','ABO'],'Subset_'),([],'')]:
        subprocess.run(cmd+arguments,check=True)
        info=json.loads((out/(pre+'R2.json')).read_text())
        assert info['primary_source']=='COJO' and info['options']['primary']=='cojo'
        v=pd.read_csv(out/(pre+'R2.tsv.gz'),sep='\t').set_index('protein')
        ok=x.ABO.notna()&(x.index!=20)
        fit=linregress(g[ok],x.ABO[ok])
        assert v.loc['ABO','n']==ok.sum()
        assert abs(v.loc['ABO','R2']-fit.rvalue**2)<1e-10 and abs(v.loc['ABO','se']-fit.stderr)<1e-10
        assert v.loc['ABO','reason']=='selected'
        assert (out/(pre+'R2.pdf')).exists()
        w=load_workbook(out/(pre+'R2.xlsx'),read_only=True)
        assert 'Selected' in w and 'COJO_files' in w
    assert v.loc['ABO2','reason']=='correlated' and v.loc['SKIP','reason']=='low_R2'
    print('PASS COJO discovery, ABO linear R2/SE, unobserved protein, zero allele count, no Y, pruning and flat output')
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as d:run(Path(d))
