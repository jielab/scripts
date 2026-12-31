"""Invoked from the education job. Everything is tied to the current FLT_RUN_ID."""
import os, sys, subprocess, shutil, json
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import norm, false_discovery_control
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'sweet'))
from item_contrasts import common_inputs
from data.contrast_core import holm
foods={'G741':'Unsweetened coffee','G740':'Sweetened coffee','G738':'Coffee difference',
       'G858':'Unsweetened tea','G857':'Sweetened tea','G855':'Tea difference'}
targets={'edu':'EA','eduYcog':'CogEA','eduNcog':'NonCogEA'}
ids=list(foods)+['edu','Cog','NonCog']

def condition(folder):
    s=pd.read_csv(folder/'S.csv',index_col=0)
    v=pd.read_csv(folder/'V.csv',header=None).values
    if list(s.index)!=ids or list(s)!=ids or v.shape!=(45,45) or not np.allclose(v,v.T):
        raise ValueError('Wrong trait order or sampling covariance in the conditional fit')
    s=s.values
    def fun(s):
        a=s/np.sqrt(np.outer(np.diag(s),np.diag(s)))
        out=[a[:6,6]]
        for i in [7,8]:
            out.append((a[:6,6]-a[:6,i]*a[6,i])/np.sqrt((1-a[:6,i]**2)*(1-a[6,i]**2)))
        return np.array(out).T.ravel()
    g=[]
    for j in range(9):
        for i in range(j,9):
            a=s.astype(complex)
            a[i,j]+=1e-20j
            a[j,i]=a[i,j]
            g.append(np.imag(fun(a))/1e-20)
    y=fun(s)
    se=np.sqrt(np.diag(np.array(g).T@v@np.array(g)))
    if not np.isfinite(y+se).all() or (se<=0).any() or (abs(y)>1).any():raise ValueError('Unstable conditional correlations')
    return pd.DataFrame(dict(Preference=np.repeat(list(foods.values()),3),Adjustment=['Unadjusted','CogEA','NonCogEA']*6,
        Correlation=y,SE=se,**{'Lower 95% CI':y-1.96*se,'Upper 95% CI':y+1.96*se,'P':2*norm.sf(abs(y/se))}))

def run(script,*args,env=None):
    if not isinstance(script,Path):script=here.parent/'f'/script
    launcher={'.R':['bash',str(here.parent/'f/r_runtime.sh'),'--vanilla'],'.py':[sys.executable],'.sh':['bash']}[script.suffix]
    subprocess.run([*launcher,str(script),*map(str,args)],env=env,check=True)

def main():
    env=dict(os.environ)
    root=Path(env['FLT_OUT'])/'nhb'
    root.mkdir(exist_ok=True)
    group=env['FLT_STUDY_GRID']
    if group not in [*targets,'joint']:raise ValueError(group)
    record=root/('run-'+group+'.json')
    record.unlink(missing_ok=True)
    work=Path(env['FLT_TMP'])/'nhb'
    work.mkdir(exist_ok=True)
    if group=='joint':
        z=work/'conditional'
        common_inputs(work.parent/'ldsc',z,ids)
        run(here.parent/'sweet/joint_items.R',z,env.get('FLT_LDSC_REF') or Path(env['FLT_LDREF'])/'ldsc/hm3','conditional')
        condition(z).to_csv(root/'X15.csv',index=False)
        for n in ['S.csv','V.csv','session.txt','trait_manifest.csv']:shutil.copyfile(z/n,root/('conditional_'+n))
        run('s2_1_uvmr.R',env=dict(env,FLT_PHASE='article-mr'))
        run(here/'anchors.R',root/'X24.csv')
        record.write_text(json.dumps({'generation':env['FLT_RUN_ID'],'smr':{},'run_hdl':env.get('FLT_RUN_HDL')}))
        return
    statuses={}
    for y in [group]:
        for food in foods:
            name=y+'__'+food
            dest=root/name
            tmp=work/name
            pref=food+'-'+y+'_PLACOplus'
            for d in (dest,tmp,tmp/'smr-input'):d.mkdir(exist_ok=True)
            e=dict(env,FLT_OUT=str(dest),FLT_PAPER=str(dest),FLT_TMP=str(tmp),FLT_NATIVE=str(dest/'native'),
                FLT_PAIR_FLT=food,FLT_PAIR_BRAIN=y,FLT_PLACO_PREFIX=pref,FLT_PLACO_DIR=str(dest/'03placo'),
                FLT_FOOD_LABEL=foods[food],FLT_OUTCOME_LABEL=targets[y],FLT_FAST_PLUS='1',FLT_PLACO_METHOD='PLACO+',
                FLT_SMR_INPUT=str(tmp/'smr-input'),FLT_OUTCOME_TYPE='continuous',TMPDIR=str(tmp))
            def job(file,*args):run(file,*args,env=e)
            # Reuse only a fully completed pair of the same active generation on resume.
            done=dest/'nhb-complete.json'
            if done.is_file():
                saved=json.loads(done.read_text())
                if saved.get('generation')==env['FLT_RUN_ID'] and saved.get('pair')==name:
                    if 'smr' in saved:statuses[name]=saved['smr']
                    print('Reusing completed pair',name,flush=True)
                    continue
            def stamp(**meta):
                f=done.with_suffix('.partial')
                f.write_text(json.dumps(dict(generation=env['FLT_RUN_ID'],pair=name,**meta)))
                f.replace(done)
            print('NHB',name,'MRlap',flush=True)
            job('education_overlap.R')
            if food not in ('G741','G858'):
                stamp()
                continue
            print('NHB',name,'PLACO+, LD, mapping, MAGMA and Catalog',flush=True)
            job('s3_2_placo.R')
            job('native_annotation.py','native-loci')
            job('native_annotation.py')
            job('phewas_reference.py')
            job('s3_3_placo_phewas.R')
            status='unavailable'
            if e.get('FLT_SMR_TISSUES') and shutil.which(e.get('FLT_SMR','smr')):
                job('smr_prepare.py')
                try:job('s4_2_flt_smr.sh')
                except subprocess.CalledProcessError as ex:
                    if ex.returncode!=42:raise
                    status='frequency_qc_failed'
                else:status=' '.join((dest/'04smr/tissues.txt').read_text().split())
            statuses[name]=status
            stamp(smr=status)
    record.write_text(json.dumps(dict(generation=env['FLT_RUN_ID'],smr=statuses,run_hdl=env.get('FLT_RUN_HDL')),indent=2))
if __name__=='__main__':main()
