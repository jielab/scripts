"""Run with no YGB access, including shuffled string IDs, null/sparse tests and two score sources."""
from pathlib import Path
import tempfile,os,subprocess,sys,json
import numpy as np,pandas as pd
from openpyxl import load_workbook
from smoke import write_data,root,DEFAULT_TRAITS
from pqtl_score import weights,ad_hits
from pqtl_stats import fit

def main(b):
    b.mkdir(parents=True,exist_ok=True)
    write_data(b,1400)
    D=b/'data'
    d=pd.read_csv(D/'all.tsv',sep='\t')
    n=len(d);rng=np.random.default_rng(0)
    d['genetic_sex']=d.sex
    for k in ['1239','6146','1538','680']:d['p'+k+'_i0']=rng.choice([0,1,2,3,-7],n)
    names=['CCL15','MAN2B2','P3','P4','P5','P6','F1','F2']
    g=pd.DataFrame(rng.normal(size=(n,len(names))),columns=names)
    x=g*.8+rng.normal(size=g.shape)*.6
    for k in DEFAULT_TRAITS+['ckd']:
        if k in ('edu','height'):continue
        d[k+'.t2e']=10.
        d[k+'.Yt2e']=((x.CCL15-.8*g.CCL15)*2+rng.normal(size=n)>1.4).astype(int)
        d.loc[0,k+'.t2e']=.3;d.loc[1,k+'.t2e']=np.nan
    d.to_csv(D/'all.tsv',index=False,sep='\t')
    def write(z,path):
        z=z.copy();z.insert(0,'eid',d.eid)
        z.sample(frac=1,random_state=2).to_csv(D/(path+'.tsv'),index=False,sep='\t')
    write(x,'prot.raw')
    write(g[names[:6]].assign(**{'CCL15@soma':rng.normal(size=n)}),'OmicsPred')
    write(g[names[6:]+['CCL15']],'FinnGen')
    write(g[['MAN2B2']]+rng.normal(size=(n,1))*.3,'ADfiltered')
    write(d[['bmi','smoke.c','tdi']],'exposures')
    f=b/'hm.tsv'
    f.write_text('#HmPOS_build=GRCh38\nrsID\thm_chr\thm_pos\teffect_allele\tother_allele\teffect_weight\nrs1\t1\t30\tC\tA\t-0.5\n')
    assert list(weights(f))==[(1,30,'C','A',-.5,'rs1')]
    f.write_text('SNP P\nrs1 9e-6\nrs2 1e-5\n')
    assert ad_hits(f,{1:'rs1',2:'rs2'})==({1},{1,2})
    a=np.arange(12);z=fit(a*2+np.sin(a),a,np.ones((len(a),1)),False)
    assert abs(z[0]-np.polyfit(a,a*2+np.sin(a),1)[0])<1e-9
    cmd=[str(root/'1.pQTL.sh'),'run','--primary','OmicsPred','--data',str(D),'--inputs',str(D),'--analysis-root',str(b/'out'),
          '--engine','python','--min-measured','4','--cores','1','--impute','median','--B','5','--submit','local']
    env=dict(os.environ,DIR_GWAS=str(b/'gwas'),DIR_PGS=str(b/'unused'))
    subprocess.run(cmd,check=True,env=env)
    out=b/'out/1.pQTL'
    r=json.loads((out/'run.json').read_text())
    assert r['primary']==6 and r['independent']==2
    wb=load_workbook(out/'Fig2-6.xlsx',read_only=True)
    for k,n in [('Fig2_All_pairs',96),('Fig2_Quantitative_controls',12),('Fig6_All_pairs',32),('Fig3_Examples',7),
                ('Fig4_Triangle',6),('Fig5_Performance',16),('Trait_PGS_protein',18*8)]:
        v=list(wb[k].values)
        assert len(v)==n+1,(k,len(v))
        assert 'eid' not in v[0]
    assert len(list(out.glob('Fig?.pdf')))==5 and len(list(out.glob('Fig?.xlsx')))==5
    print('PASS synthetic pQTL Fig2–6 with all 18 endpoints and both external score matrices')
if __name__=='__main__':
    if len(sys.argv)>1:main(Path(sys.argv[1]).resolve())
    else:
        with tempfile.TemporaryDirectory() as b:main(Path(b))
