"""Synthetic positive controls and held-out leakage checks. No YGB inputs."""
import numpy as np,pandas as pd
import sys,os,tempfile
from pathlib import Path
from types import SimpleNamespace
from scipy.special import expit
from smoke import write_data,call,root
import interaction,six
from predict import derive,SCORES

def components(base,d,g):
    for j,k in enumerate(SCORES):
        where=base/k/'pgs/csx'
        where.mkdir(parents=True,exist_ok=True)
        suffix='.csx.pgs.gz' if j%2 else '.csx.pgs'
        pd.DataFrame({'#IID':d.eid,k+'.ALLELE_CT':100,k+'.SCORE_SUM':g[:,j]}).sample(
            frac=1,random_state=22).to_csv(where/(k+suffix),sep='\t',index=False)


def test(folder):
    rng=np.random.default_rng(455)
    n=22000
    x=rng.uniform(0,1,size=(n,8))
    z=rng.normal(size=n)
    z=z+.3*(x[:,4]-.5)
    d=pd.DataFrame(dict(group=np.arange(n)//2,w=1.,role=np.where(np.arange(n)<n*.6,'fit','test'),
                         age=rng.normal(size=n),sex=rng.integers(0,2,n)))
    d['test.pgs']=z
    names=[k+'.pts' for k in SCORES];d[names]=100*(1-x)
    d['case']=rng.binomial(1,expit(-1.+1.3*z*(x[:,2]-.5)*(x[:,4]-.5)*12))
    u=derive(d,['age','sex'],names,['test.pgs'],'test')
    interaction.run(d,u,folder)
    b=pd.read_csv(folder/'interaction_screen.csv')
    v=b[(b.term=='smoke*bmi*G')&(b.scale=='logit')].iloc[0]
    assert v.replicated and v.beta>0 and v.fit_beta>0,v
    assert len(b)==176
    fit=d.role.eq('fit').values
    d['eid']=['A%07d'%j for j in range(n)]
    opt=SimpleNamespace(pgs_dir=folder/'mock',pgs_format='csx',component_pgs=None)
    g=x+rng.normal(size=x.shape)*.15+np.arange(8)
    components(opt.pgs_dir,d,g)
    opt.m4_inputs=six.inputs(opt,{'test'})
    val=six.project(d,fit,folder,opt)
    audit=pd.read_csv(folder/'mean_projection.csv')
    assert audit.residual_score_moment.abs().max()<1e-9 and list(audit.component)==list(audit.pgs)==SCORES
    ref=np.zeros(n)
    for j in range(8):
        slope=np.polyfit(g[fit,j],x[fit,j],1)[0]
        ref+=(x[:,j]-slope*(g[:,j]-g[fit,j].mean()))/8
    np.testing.assert_allclose(val,ref,atol=1e-10)
    d['test.pgs']*=100
    np.testing.assert_allclose(six.project(d,fit,folder,opt),val)
    g[~fit,2]+=20
    components(opt.pgs_dir,d,g)
    opt.m4_inputs=six.inputs(opt,{'test'})
    changed=six.project(d,fit,folder,opt)
    np.testing.assert_allclose(val[fit],changed[fit])
    assert not np.allclose(val[~fit],changed[~fit])
    opt.component_pgs=folder/'paths.tsv'
    paths=[Path(opt.m4_inputs[k]['path']).relative_to(folder) for k in SCORES]
    pd.DataFrame(dict(component=SCORES,path=paths)).to_csv(opt.component_pgs,sep='\t',index=False)
    opt.m4_inputs=six.inputs(opt,{'test'})
    np.testing.assert_allclose(changed,six.project(d,fit,folder,opt))
    # A disguised endpoint PGS must not be substituted even with an explicit map.
    opt.component_pgs=folder/'wrong.tsv'
    pd.DataFrame(dict(component=SCORES,trait=['test']+SCORES[1:])).to_csv(opt.component_pgs,sep='\t',index=False)
    opt.m4_inputs=six.inputs(opt,{'test'})
    assert six.project(d,fit,folder,opt) is None
    print('PASS directional three-way interaction and eight fit-only projections')
    write_data(folder,n=4500)
    D=folder/'data'
    cohort=pd.read_csv(D/'all.tsv',sep='\t')
    components(folder/'gwas/main/common',cohort,rng.normal(size=(len(cohort),8)))
    prot=pd.read_csv(D/'prot.raw.tsv',sep='\t')
    features=['LAMP3','CXCL17','WFDC2']+['T'+str(j) for j in range(33)]
    prot.columns=['eid']+features
    smoke=1-pd.read_csv(D/'all.tsv',sep='\t')['smoke.pts']/100
    for k in features[:6]:prot[k]=smoke*4+rng.normal(size=len(prot))
    prot.to_csv(D/'prot.raw.tsv',sep='\t',index=False)
    q=folder/'gwas/prot/common'
    for k in features:
        f=q/k/'pgs/cojo';f.mkdir(parents=True)
        pd.DataFrame({'#IID':prot.eid,k+'.ALLELE_CT':28,k+'.SCORE_SUM':prot[k]+rng.normal(size=len(prot))}).to_csv(
        f/(k+'.cojo.pgs.gz'),sep='\t',index=False)
    gmt=folder/'test.gmt'
    gmt.write_text('Synthetic set\tTEST\t'+'\t'.join(features[:6])+'\n')
    dest=folder/'analysis'
    mapping=folder/'components.tsv'
    pd.DataFrame(dict(component=SCORES,trait=SCORES)).to_csv(mapping,sep='\t',index=False)
    opt=['--submit','local','--traits','cvd_cad','--analysis-root',dest,'--cores',1]
    call('run',*opt,'--component-pgs',mapping,'--data',D,'--dir-pgs',folder/'gwas/main/common','--cojo-root',q,
         '--iterations',6,'--trees',4,'--bootstrap',22,'--pathways',gmt)
    call('paper',*opt)
    out=dest/'paper';a=pd.read_csv(out/'protein_adjustment.csv')
    assert a.status.eq('ok').all() and set(features[:3])<=set(a.feature)
    assert a.fit_R2.gt(.1).all()
    six_table=pd.read_csv(out/'six_models.csv')
    assert len(six_table)==6 and six_table.AUC.notna().all()
    assert pd.read_csv(out/'mean_projection.csv').status.eq('ok').all()
    assert len(pd.read_csv(out/'six_contrasts.csv'))==10
    assert len(pd.read_csv(out/'pathway_validation.csv'))>0
    assert pd.read_csv(out/'module_ablations.csv').p.min()<.05
    assert (out/'Fig5.pdf').is_file() and (out/'Fig6.pdf').is_file()
    assert not list(dest.rglob('*.lock'))
    print('PASS real cojo reader, held-out protein adjustment, pathway tests and exports')

if __name__=='__main__':
    if len(sys.argv)>1:
        dest=Path(sys.argv[1]).resolve();dest.mkdir(exist_ok=True)
        test(dest)
    else:
        with tempfile.TemporaryDirectory() as d:test(Path(d))

