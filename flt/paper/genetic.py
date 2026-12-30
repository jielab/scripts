"""Marginal genetic correlations and comparisons computed from completed LDSC fits."""
from pathlib import Path
import subprocess
import numpy as np
import pandas as pd
from scipy.stats import norm
from bounds import holm
from item_contrasts import joint_tests

HERE = Path(__file__).resolve().parents[1]
TRAITS = {
    'education': ['G738','G855','edu'],
    'component': ['G738','G855','Cog','NonCog'],
    'items': ['G741','G740','G858','G857','edu'],
}
FOCUS = {
    'education': 'coffee_tea_rg',
    'component': 'common_NonCog_minus_Cog',
    'items': 'common_preference_minus_general_EA',
}

def quantities(S, model):
    """All correlations are marginal. Re-standardise each trait at every evaluation."""
    sd = np.sqrt(np.diag(S))
    R = S / np.outer(sd, sd)
    vectors = np.eye(len(S), dtype=R.dtype)
    result = {}

    def standard(x):
        return x / np.sqrt(x @ R @ x)

    def corr(x, y):
        return standard(x) @ R @ standard(y)

    if model == 'items':
        u, s, v, t, e = vectors
        dc, dt = standard(u-s), standard(v-t)
        bc, bt = standard(u+s), standard(v+t)
        for name, d, b in [('coffee',dc,bc),('tea',dt,bt),('common',dc+dt,bc+bt)]:
            result[name+'_preference_EA'] = corr(d,e)
            result[name+'_general_liking_EA'] = corr(b,e)
            result[name+'_preference_minus_general_EA'] = corr(d,e) - corr(b,e)
        result['cross_drink_item_preference_rg'] = corr(dc,dt)
    else:
        # Released G738 and G855 are sweetened minus unsweetened.
        c, t = -vectors[0], -vectors[1]
        if model == 'education':
            e = vectors[2]
            result['coffee_EA'] = corr(c,e)
            result['tea_EA'] = corr(t,e)
            result['coffee_tea_rg'] = corr(c,t)
            result['common_EA'] = corr(c+t,e)
            result['difference_in_EA_correlations'] = corr(c,e) - corr(t,e)
        elif model == 'component':
            g, n = vectors[2:]
            for name, d in [('coffee',c),('tea',t),('common',c+t)]:
                result[name+'_Cog'] = corr(d,g)
                result[name+'_NonCog'] = corr(d,n)
                result[name+'_NonCog_minus_Cog'] = corr(d,n) - corr(d,g)
        else:
            raise ValueError(model)
    return result

def inference(S,V,model):
    k=len(TRAITS[model])
    tri=[(a,b) for b in range(k) for a in range(b,k)]
    if S.shape!=(k,k) or V.shape!=(len(tri),len(tri)):
        raise ValueError('Unexpected LDSC matrix dimensions')
    for matrix in [S,V]:
        if not np.isfinite(matrix).all() or not np.allclose(matrix,matrix.T):
            raise ValueError('Nonfinite or asymmetric covariance')
    eig=np.linalg.eigvalsh(V)
    if eig.min() < -1e-8*max(1e-30,abs(eig).max()):
        raise ValueError('Invalid LDSC sampling covariance')
    se2=np.array([V[j,j] for j,(a,b) in enumerate(tri) if a==b])
    if np.any(se2<=0) or np.any(np.diag(S)<4*np.sqrt(se2)):
        return pd.DataFrame([dict(model=model,status='insufficient_h2_precision')])
    sd=np.sqrt(np.diag(S))
    if np.linalg.eigvalsh(S/np.outer(sd,sd)).min()<1e-6:
        # No forced positive-definite projection and no inferential claim.
        return pd.DataFrame([dict(model=model,status='nonpositive_or_singular_genetic_matrix')])
    values=quantities(S,model)
    jac=[]
    for a,b in tri:
        z=S.astype(complex)
        z[a,b]+=1e-20j
        z[b,a]=z[a,b]
        jac.append(np.imag(list(quantities(z,model).values()))/1e-20)
    rows=[]
    for (key,b),g in zip(values.items(),np.array(jac).T):
        variance=g@V@g
        if not np.isfinite(variance) or variance<=0:
            rows.append(dict(model=model,contrast=key,status='invalid_variance'))
            continue
        se=np.sqrt(variance)
        rows.append(dict(model=model,contrast=key,estimate=b,se=se,lower=b-1.96*se,
                         upper=b+1.96*se,p=2*norm.sf(abs(b)/se),status='ok'))
    return pd.DataFrame(rows)

def locations(sw):
    g = sw/'genetics'
    return {'education':g, 'component':g/'education', 'items':g/'preparation_items'}

def availability(sw):
    status={}
    for model, folder in locations(sw).items():
        if (folder/'S.csv').is_file() and (folder/'V.csv').is_file():
            status[model]='matrices'
        elif model!='items' and (folder/'ldsc_sampling.rds').is_file() and (folder/'trait_manifest.csv').is_file():
            status[model]='saved_fit'
        elif (folder/'S.csv').exists() or (folder/'V.csv').exists():
            raise ValueError('Incomplete covariance files at '+str(folder))
        else:
            status[model]='unavailable'
    return status

def validate_model(model, sw, S, V, result):
    if model=='items':
        prev=pd.read_csv(sw/'tables/item_joint_contrasts.csv').set_index('contrast')
        current=joint_tests(S,V).set_index('contrast')
        expected=prev.loc[current.index,['estimate','se']]
        actual=current[['estimate','se']]
    else:
        current=result.set_index('contrast')
        if model=='education':
            prev=pd.read_csv(sw/'genetics/target_rg.csv').set_index('drink')
            names=['coffee_EA','tea_EA','difference_in_EA_correlations']
            expected=prev.loc[['coffee','tea','coffee_minus_tea'],['estimate','se']]
        else:
            prev=pd.read_csv(sw/'genetics/joint_rg.csv')
            prev=prev[prev.drink.isin(['coffee','tea']) & prev.contrast.isin(['Cog','NonCog','NonCog_minus_Cog'])]
            names=(prev.drink+'_'+prev.contrast).tolist()
            if len(names)!=6 or len(set(names))!=6:
                raise ValueError('Expected six original component estimates')
            expected=prev[['estimate','se']]
        actual=current.loc[names,['estimate','se']]
    if not np.allclose(expected,actual,rtol=1e-5,atol=1e-7):
        raise ValueError('Saved covariance does not reproduce published '+model+' estimates and SEs')

def genetic(sw, dest, mode):
    if mode=='off':
        return {m:'not_requested' for m in TRAITS}
    status=availability(sw)
    missing=[m for m in status if status[m]=='unavailable']
    if mode=='required' and missing:
        raise FileNotFoundError('Missing marginal LDSC fit(s): '+', '.join(missing))
    matrices=dest/'Covariance'
    convert=[m for m in status if status[m]=='saved_fit']
    if convert:
        subprocess.run(['bash',str(HERE/'f/r_runtime.sh'),'--vanilla',str(HERE/'paper/component.R'),
                        str(sw/'genetics'),str(matrices),','.join(convert)],check=True)
    rows=[]
    for model,original in locations(sw).items():
        if model in missing:
            continue
        folder=matrices/model
        if status[model]=='matrices':
            folder.mkdir(parents=True,exist_ok=True)
            for name in ['S.csv','V.csv']:
                (folder/name).write_bytes((original/name).read_bytes())
        s=pd.read_csv(folder/'S.csv',index_col=0)
        if list(s.index)!=TRAITS[model] or list(s.columns)!=TRAITS[model]:
            raise ValueError('Unexpected LDSC trait order for '+model)
        S=s.to_numpy(float)
        V=pd.read_csv(folder/'V.csv',header=None).to_numpy(float)
        r=inference(S,V,model)
        if r.status.eq('ok').all():
            validate_model(model,sw,S,V,r)
        status[model]=','.join(sorted(set(r.status)))
        rows.append(r)
    if rows:
        res=pd.concat(rows,ignore_index=True)
        if 'contrast' in res:
            res['focus_test']=res.contrast.eq(res.model.map(FOCUS))
            res['p_holm_focus']=np.nan
            if 'p' in res:
                ix=list(res.index[res.focus_test & res.p.notna()])
                vals=list(res.loc[ix,'p'])+[1.]*(len(FOCUS)-len(ix))
                res.loc[ix,'p_holm_focus']=holm(vals)[:len(ix)]
                res['p_holm_all']=holm(res.p.fillna(1).to_numpy())
                res.loc[res.p.isna(),'p_holm_all']=np.nan
        res.to_csv(dest/'D33_joint_genetics.csv',index=False)
    return status
