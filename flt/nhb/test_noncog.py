"""Run with python nhb/test_noncog.py --source /path/to/paper/main.
Ephemeral synthetic data only. Does not require PLINK 2 or R. No test outputs retained.
"""
import os,sys,argparse,tempfile,subprocess,shutil
from pathlib import Path
import pandas as pd
import numpy as np
import people,loci,joint

def unit():
    rng=np.random.default_rng(23)
    x=rng.normal(size=(6,10))
    s=(x@x.T)*.01;v=np.eye(21)*1e-8
    r,k=joint.infer(s,v);assert k=='ok'
    grad=[]
    for i,j in [(i,j) for j in range(6) for i in range(j,6)]:
        z=np.zeros((6,6));z[i,j]=z[j,i]=1e-7
        grad.append((np.array(list(joint.contrasts(s+z).values()))-np.array(list(joint.contrasts(s-z).values())))/2e-7)
    assert np.allclose(r.se,np.sqrt(np.diag(np.array(grad).T@v@np.array(grad))),rtol=1e-6)
    z=people.holm(pd.DataFrame({'p':[.03,.001,np.nan,.9]}))
    assert np.allclose(z.p_holm.iloc[[0,1,3]],[.09,.004,1])
    n=420
    d=pd.DataFrame(rng.normal(size=(n,15)),columns=people.PC+['age','age2','sex','x','y'])
    d['center']=rng.integers(0,4,n);d['gen_batch']=rng.integers(-3,3,n)
    b=people.fit(d,'y','x',snp=True)
    Z=pd.get_dummies(d.drop(columns=['x','y']),columns=['center','gen_batch'],drop_first=True,dtype=float)
    X=np.column_stack([d.x,np.ones(n),Z]);y=d.y.to_numpy()/d.y.std()
    f=np.linalg.pinv(X);est=f@y;se=np.linalg.norm(f[0]*(y-X@est))*np.sqrt(n/(n-X.shape[1]))
    assert np.allclose([b['beta'],b['se']],[est[0],se],rtol=1.e-8)
    d.x=np.tile([0,1,2],n//3)
    b=people.genotype_test(d,'x','y')
    X=np.column_stack([d.x.eq(1),d.x.eq(2),np.ones(n),Z])
    f=np.linalg.pinv(X);est=f@y;U=f*(y-X@est);cov=U@U.T*n/(n-X.shape[1])
    assert np.allclose([b['beta_het'],b['beta_alt_alt'],b['covariance']],[est[0],est[1],cov[0,1]],rtol=1e-7)
def smoke(path,src):
    rng=np.random.default_rng(987);n=1000
    d=pd.DataFrame({'eid':['YGBTEST%05d'%i for i in range(n)],'age':rng.integers(42,71,n),'sex':rng.integers(0,2,n),
        'center':rng.integers(1,4,n),'edu':rng.choice(['1|2','-7','2','4'],n),'ethnic.c':'White','gen_batch':rng.integers(-4,5,n)})
    for c in people.PC:d[c]=rng.normal(size=n)
    d.to_csv(path/'cohort.tsv',sep='\t',index=False)
    f=pd.DataFrame({'eid':d.eid})
    for k in people.FIELDS:f['p'+k+'_i0']=rng.integers(1,8,n)
    f['p22021_i0']=0;f['p22006_i0']=1
    f.loc[0,'p20643_i0']=-121
    f.to_csv(path/'fields.tsv.gz',sep='\t',index=False)
    anchors=[(k,v[0]) for k,v in loci.ANCHORS.items()]
    allids=anchors+[('rs100'+str(j),'14') for j in range(8)]
    for j,t in enumerate(loci.TRAITS):
        t={'Cog':'eduYcog','NonCog':'eduNcog'}.get(t,t)
        g=path/t/'gwas';g.mkdir(parents=True)
        rows=[[k,ch,100+i,'A','T',.6,.1,1e-15 if i==j+5 else .4] for i,(k,ch) in enumerate(allids)]
        pd.DataFrame(rows,columns=loci.COLS).to_csv(g/(t+'.gz'),sep='\t',index=False)
    for ch in set(v for k,v in allids):
        base=path/('chr'+ch)
        base.with_suffix('.psam').touch();base.with_suffix('.pgen').touch()
        base.with_suffix('.pvar').write_text(''.join(f'{c}\t{100+i}\t{k}\tA\tT\t.\t.\tINFO=0.9\n' for i,(k,c) in enumerate(allids) if c==ch))
    binary=path/'mock'
    binary.write_text('#!'+sys.executable+'\n'+'''
import sys,random
rng=random.Random(2871)
args=sys.argv
keys=open(args[args.index('--extract')+1]).read().split()
with open(args[args.index('--out')+1]+'.raw','w') as f:
 print('FID IID PAT MAT SEX PHENOTYPE',*(k+'_A' for k in keys),file=f)
 for i in range(1000):
    print(0,'YGBTEST%05d'%i,0,0,1,-9,*(rng.choice([0,1,2]) for k in keys),file=f)
''')
    binary.chmod(0o700)
    cmd=[sys.executable,Path(__file__).with_name('run.py'),'--source',src,'--dir-output',path,'--submit','local',
        '--joint-items','off','--cohort',path/'cohort.tsv','--fields',path/'fields.tsv.gz','--plink2',binary,
        '--edu',path,'--food',path,'--geno',path,'--dpi','80','--cores','2']
    subprocess.run(cmd,check=True)
    p=path/'paper/noncog'
    for name,nrows in [('variants',130),('behaviour',56),('leads',8),('variant_qc',13),('odor_genotypes',2)]:
        x=pd.read_csv(p/(name+'.csv'));assert len(x)==nrows,name
        if 'status' in x:assert x.status.eq('ok').all(),name
    assert not any(b'YGBTEST' in i.read_bytes() for i in p.rglob('*') if i.is_file())
    assert not list((path/'tmp').iterdir())
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path);a=p.parse_args()
    unit()
    if a.source:
        with tempfile.TemporaryDirectory() as t:smoke(Path(t),a.source.resolve())
    print('Tests passed')
