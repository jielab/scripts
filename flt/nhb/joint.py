"""Post hoc six-trait comparison. Re-estimate all weights under each perturbation."""
import sys,shutil
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import norm
from people import holm
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'sweet'))
from item_contrasts import common_inputs
IDS=['G741','G740','G858','G857','Cog','NonCog']
def contrasts(S):
    s=np.sqrt(np.diag(S))
    R=S/np.outer(s,s)
    u,c,t,b,g,n=np.eye(6,dtype=R.dtype)
    std=lambda x:x/np.sqrt(x@R@x)
    coffee=std(u-c);tea=std(t-b)
    overall=std(std(u+c)+std(t+b))
    preference=std(coffee+tea)
    # Report NonCog minus Cog on the original scales, including for sweet items.
    vals={k:(R[j,5]-R[j,4]).item() for j,k in enumerate(IDS[:4])}
    # Orient both components toward no added sugar. Liking U minus disliking S
    # is a sum of the two signed gaps. A significant gap for U alone is not
    # evidence of asymmetry between the two preparations.
    vals.update(coffee_asymmetry=vals['G741']+vals['G740'],
                tea_asymmetry=vals['G858']+vals['G857'],
                preference=preference@R@(n-g),overall=overall@R@(n-g),
                specificity=(preference-overall)@R@(n-g))
    return vals

def infer(S,V):
    if S.shape!=(6,6) or V.shape!=(21,21):raise ValueError('Invalid six-trait fit')
    for a in (S,V):
        if not np.isfinite(a).all() or not np.allclose(a,a.T):raise ValueError('Asymmetric or non-finite fit')
    if np.linalg.eigvalsh(V).min() < -1e-8*np.abs(V).max():raise ValueError('Indefinite sampling covariance')
    pairs=[(i,j) for j in range(6) for i in range(j,6)]
    if any(V[k,k]<=0 or S[i,i]<4*np.sqrt(V[k,k]) for k,(i,j) in enumerate(pairs) if i==j):
        return None,'weak_heritability'
    if np.linalg.eigvalsh(S/np.sqrt(np.outer(np.diag(S),np.diag(S)))).min()<1e-6:
        return None,'nonpositive_genetic_matrix'
    v=contrasts(S);values=np.array(list(v.values()))
    jac=[]
    for i,j in pairs:
        y=S.astype(complex);y[i,j]+=1e-20j;y[j,i]=y[i,j]
        jac.append(np.imag(list(contrasts(y).values()))/1e-20)
    variances=np.diag(np.array(jac).T@V@np.array(jac))
    if np.min(variances)<=0:return None,'zero_variance'
    se=np.sqrt(variances)
    d=pd.DataFrame(dict(contrast=list(v),estimate=values,se=se,lower=values-1.959964*se,
                        upper=values+1.959964*se,p=2*norm.sf(np.abs(values/se))))
    return holm(d),'ok'

def six(a,work,out,run_r,paths):
    if a.joint_items=='off':return 'off'
    folder=work/'joint';folder.mkdir()
    ld=a.ld
    if not ld or not ld.is_dir():
        if a.joint_items=='required':raise FileNotFoundError('Specify --ld for European LDSC reference')
        return 'missing_ld_reference'
    cache=work/'hm3';cache.mkdir()
    missing=[]
    for k in IDS:
        name=('flt-' if k.startswith('G') else 'edu-')+k+'-ldsc.sumstats.gz'
        src=a.dir_output/'tmp/ldsc'/name
        if src.is_file() and not a.remunge:(cache/name).symlink_to(src.resolve())
        else:missing.append(dict(id=k,path=paths[k],out=cache/name))
    if missing:
        if not (ld/'w_hm3.snplist').is_file() or any(not r['path'].is_file() for r in missing):
            if a.joint_items=='required':raise FileNotFoundError('Missing HM3 cache and remunging inputs')
            return 'missing_hm3_inputs'
        pd.DataFrame(missing).to_csv(cache/'todo.tsv',sep='\t',index=False)
        run_r('munge.R',cache/'todo.tsv',ld)
    common_inputs(cache,folder,IDS)
    run_r('../sweet/joint_items.R',folder,ld,'six')
    S=pd.read_csv(folder/'S.csv',index_col=0)
    if list(S.index)!=IDS or list(S.columns)!=IDS:raise ValueError('Trait order changed')
    V=pd.read_csv(folder/'V.csv',header=None)
    for n in ['S.csv','V.csv','session.txt']:shutil.copyfile(folder/n,out/('six_'+n))
    manifest=pd.read_csv(folder/'trait_manifest.csv')[['trait','n_input','n_eligible','n_common','max_chisq']]
    manifest['source']=['remunged' if any(r['id']==k for r in missing) else 'cache' for k in IDS]
    manifest.to_csv(out/'six_panel.csv',index=False)
    res,status=infer(S.values,V.values)
    if res is not None:res.to_csv(out/'six_tests.csv',index=False)
    elif a.joint_items=='required':raise ValueError(status)
    return status
