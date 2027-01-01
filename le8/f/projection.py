"""Molecule-specific germline projection before supervised clustering.

COJO is an internal sensitivity analysis. Splitting outcomes cannot de-overlap
a GWAS. No disease label is used to choose proteins, panels or their signs.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from pathway import symbol
from deep import score_sources, moment
from metrics import standardize
from predict import curve
from c4_connect import screen, cluster

REF = Path(__file__).resolve().parents[1]/'ref/NG2026_ST1.tsv'

def score_panel(opts,y,sub,names,ys):
    # Scanning the entire local collection once for CAD avoids forcing 16
    # simultaneous jobs to reread thousands of large score files.
    ref=set(pd.read_csv(REF,sep='\t').protein.str.upper())
    all_tokens=set(map(symbol,names))
    full=opts.pgs_panel=='all' or (opts.pgs_panel=='auto' and y=='cvd_cad')
    tokens=all_tokens if full else all_tokens & (ref|set(map(symbol,ys))|{'LAMP3','CXCL17','WFDC2'})
    ids=pd.Index(sub.eid.astype(str))
    if opts.protein_source=='cojo':
        from pqtl_r2 import cojo
        mat,_=cojo(opts.cojo_root,pd.DataFrame(index=ids,columns=sorted(tokens),dtype='float32'),
                   opts.cores,tokens)
        scores={} if mat is None else {k:mat[k].to_numpy() for k in mat}
    else:
        scores=score_sources(opts,sorted(tokens),ids)
    return tokens,scores,ref,'all' if full else 'compact'

def project(y,g,obs,disc,test,D):
    """Three versions share exactly the same observed cells and raw scale."""
    ok=obs & np.isfinite(g)
    a,b=ok&disc,ok&test
    rec=dict(n_discovery=int(a.sum()),n_test=int(b.sum()),coverage=a.sum()/max(1,disc.sum()))
    if a.sum()<100 or rec['coverage']<.75 or min(np.std(y[a]),np.std(g[a]))<1e-8:
        return None,dict(rec,status='insufficient_discovery')
    x=(g-g[a].mean())/g[a].std()
    t=y-y[a].mean()
    beta=np.mean(x[a]*t[a])
    # Preserve the part of the score aligned with ancestry, clinical covariates
    # and disease liability. This is a sensitivity check, not a second GWAS.
    db=D[a]
    res=x-D@(np.linalg.pinv(db.T@db,rcond=1e-8)@(db.T@x[a]))
    br=np.dot(res[a],t[a])/max(1e-10,res[a]@res[a])
    if np.std(res[a])<1e-6:br=0.
    v=np.stack([t,t-beta*x,t-br*res],axis=1)/np.std(t[a])
    v[~ok]=0.  # discovery mean in every arm
    if np.std(v[a,1])<1e-6:return None,dict(rec,status='near_deterministic')
    rec.update(status='ok',slope_per_sd=beta,discovery_R2=beta**2/np.var(t[a]),
               disease_score_r=np.corrcoef(x[a],D[a,-1])[0,1] if D[a,-1].std()>1e-8 else np.nan)
    if b.sum()>=20 and t[b]@t[b]>0:
        rec.update(test_predictive_R2=1-np.sum(v[b,1]**2)/np.sum(v[b,0]**2),
                   test_squared_r=np.corrcoef(x[b],t[b])[0,1]**2 if min(x[b].std(),t[b].std())>1e-8 else np.nan)
    return v.astype('float32'),rec

def paired_modules(opts,sub,idx,u,x,names,obs,disc,test,p,labels,h1,h2,basic,
                   tokens,scores,ref,scope,out,expected):
    """Two distinct questions: fixed-basis subtraction and de novo reassembly."""
    D=np.column_stack([basic,u['own'][idx]])
    meta=[]; ok=[]; data=[]
    for j,n in enumerate(names):
        k=symbol(n)
        if k not in tokens:continue
        row=dict(feature=n,protein=k,NG_reference=k in ref,scope=scope,source=opts.protein_source,
                 overlap_possible=opts.protein_source=='cojo',status='missing_pgs')
        meta.append(row)
        if k not in scores:continue
        v,r=project(x[:,j].astype(float),scores[k],obs[:,j],disc,test,D)
        row.update(r)
        if v is not None:
            ok.append(row); data.append(v)
    if not meta:meta=[dict(status='no_candidates',scope=scope)]
    def save():pd.DataFrame(meta).to_csv(out/'proxy_genetics.csv',index=False)
    if not data:save();return {},[]
    raw,clean,protected=[np.column_stack([a[:,i] for a in data]) for i in range(3)]
    del data
    nn=np.array([r['feature'] for r in ok])
    full=np.column_stack([basic,u['principal'][idx]]).astype(float)
    def rank(arr):
        a,b,q=screen(arr,p,labels,basic,full,h1,h2)
        strength=np.minimum(abs(a),abs(b))*((a*b>0)&(q<.05))
        return (a+b).T*.5,strength.max(0),q.min(0)
    R,r,qr=rank(raw)
    C,c,qc=rank(clean)
    for j,row in enumerate(ok):
        row.update(raw_q=qr[j],clean_q=qc[j],raw_strength=r[j],clean_strength=c[j],
                   change=('retained' if c[j] else 'lost') if r[j] else ('gained' if c[j] else 'neither'),
                   high_genetic=row['discovery_R2']>=.20)
    # Do not use these held-out contrasts to reorder the discovery panels.
    if expected is not None and sub.loc[test,'case'].sum()>=20:
        e=sub.loc[test,'w'].to_numpy()*(sub.loc[test,'case'].to_numpy()-expected)
        grp=sub.loc[test,'group'].to_numpy()
        for start in range(0,len(ok),128):
            cut=slice(start,start+128)
            mats=[]
            for arr in (raw,clean):
                a=arr[:,cut].astype(float)
                z=a-full@(np.linalg.pinv(full[disc].T@full[disc],rcond=1e-8)@(full[disc].T@a[disc]))
                mats.append(standardize(z,disc)[test]*e[:,None])
            # Protein abundance gives the sign. No post hoc flipping based on Y.
            b,se,pv=moment(mats[1]-mats[0],grp)
            for j,row in enumerate(ok[cut]):
                row.update(raw_moment=mats[0][:,j].mean(),clean_moment=mats[1][:,j].mean(),
                           delta_signed=b[j],se=se[j],p=pv[j])
    save()
    if getattr(opts,'extended',False):
        import genetic_gain
        genetic_gain.compute(ok,raw,clean,obs,names,{v:j for j,v in enumerate(names)},scores,
                             test,sub,expected,out)
    members=[];panels={}
    def freeze(mode,arr,ranker,signature,limit):
        selected=np.argsort(-ranker,kind='stable')[:limit]
        if len(selected)<opts.modules:return
        try:
            mod,mem=cluster(arr,selected,ranker>0,'YS',None,signature,disc,opts.modules,opts.seed,nn)
        except ValueError as exc:
            if str(exc)=='Degenerate proxy group':return
            raise
        W=np.zeros((len(nn),opts.modules))
        lut={v:i for i,v in enumerate(nn)}
        for item in mem:
            z=int(item['module'].split('_')[-1])-1
            W[lut[item['feature']],z]=item['loading']
            members.append(dict(item,panel=mode,module=mode+'_'+str(z+1)))
        panels[mode]=mod
        if mode in ('fixed_raw','high_raw'):
            for key,a in [('fixed_clean',clean),('fixed_protected',protected)]:
                v=a@W
                if mode=='high_raw' and key=='fixed_protected':continue
                panels[key.replace('fixed','high') if mode=='high_raw' else key]=v-v[disc].mean(0)
    # Same raw-PC weights for all three matched arms. Same budget for
    # re-selection, where both membership and loadings are allowed to change.
    freeze('fixed_raw',raw,r,R,min(opts.budget,int((r>0).sum())))
    cap=min(opts.budget,int((r>0).sum()),int((c>0).sum()))
    high=r*np.array([row['high_genetic'] for row in ok])
    freeze('high_raw',raw,high,R,min(opts.budget,int((high>0).sum())))
    freeze('rebuilt_raw',raw,r,R,cap)
    freeze('rebuilt_clean',clean,c,C,cap)
    if members:pd.DataFrame(members).to_csv(out/'proxy_members.csv',index=False)
    return panels,members
