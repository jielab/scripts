"""Molecular validation on held-out families. Downstream of both locked predictions."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm
from metrics import bh, robust_scores, standardize
from predict import curve
from cohort import SCORES
from pathway import gmt, symbol, ora, pillar_ora

def calc(x,train,y):
    beta=np.linalg.lstsq(x[train],y[train],rcond=1e-8)[0]
    return x@beta

def moment(a,g):
    """Mean and cluster influence SE. Axis zero is always person."""
    if a.ndim==1:a=a[:,None]
    b=a.mean(0)
    se=robust_scores(a-b,np.ones(len(a)),g)/len(a)
    p=2*norm.sf(abs(b/np.where(se>1e-12,se,np.nan)))
    return b,se,p

def scalar(a,g):
    return tuple(float(t[0]) for t in moment(np.asarray(a),g))

def write(rows,out,k):
    a=pd.DataFrame(rows)
    if len(a):
        if 'p' in a:a['q']=bh(a.p)
        a.to_csv(out/(k+'.csv'),index=False)

def score_sources(opts,tokens,ids):
    if opts.protein_source=='off':return {}
    if opts.protein_source=='cojo':
        from pqtl_r2 import paths,read_one
        ff=paths(opts.cojo_root,set(tokens))
        return {k:read_one((k,file),ids)[1] for k,file in ff.items()}
    from pqtl import load_modules,readwide
    load_modules()
    z=readwide(opts.protein_scores).reindex(ids)
    if z.columns.str.upper().duplicated().any():raise ValueError('Duplicate protein score name')
    z.columns=z.columns.str.upper()
    return {k:z[k].to_numpy(float) for k in tokens if k in z}

def molecular_check(layer,sub,rows,u,x,names,measured,train,test,labels,p,members,modules,
                    modnames,expected,opts,out,shared_scores=None):
    ix={k:j for j,k in enumerate(names)}
    held=sub.loc[test]
    group=held.group.to_numpy()
    n=int(test.sum())
    basic=np.column_stack([np.ones(len(rows)),u['c'][rows]]).astype(float)
    geno=np.column_stack([basic,u['own'][rows]])
    z=u['x'][rows]
    design=np.column_stack([basic,u['principal'][rows]])
    ready=expected is not None and held.case.sum()>=20 and held.control.sum()>=20
    if ready:ry=held.w.to_numpy()*(held.case.to_numpy()-expected)
    ys=members[members.panel.eq('YS')].copy()
    if ys.empty:return
    # Component ablations rederive the design without any excluded component or
    # total, count, interactions or penalty proxy for it. Same molecular targets.
    targets=[m for m in modnames if m in set(ys.module)]
    vals=modules[:,[modnames.index(m) for m in targets]]
    opts_x={'C_G':geno,'behaviour_G':np.column_stack([geno,curve(z[:,:4])]),
            'mean_G':np.column_stack([geno,curve(z.mean(1))]),
            'full':np.column_stack([geno,curve(z)])}
    for j,k in enumerate(SCORES):
        opts_x['without_'+k]=np.column_stack([geno,curve(np.delete(z,j,axis=1))])
    pred={k:calc(v,train,vals)[test] for k,v in opts_x.items()}
    target=vals[test]
    noise=(target-vals[train].mean(0))**2
    den=noise.mean(0)
    ab=[]
    for left,right in [('behaviour_G','C_G')]+[('full',k) for k in opts_x if k!='full']:
        d=(target-pred[right])**2-(target-pred[left])**2
        delta=d.mean(0)/np.maximum(den,1e-12)
        _,se,_=moment((d-noise*delta)/np.maximum(den,1e-12),group)
        pv=2*norm.sf(abs(delta/np.where(se>1e-12,se,np.nan)))
        for j,key in enumerate(targets):
            ab.append(dict(module=key,model=left,reference=right,n=n,delta_R2=delta[j],
                lower=delta[j]-1.96*se[j],upper=delta[j]+1.96*se[j],p=pv[j]))
    write(ab,out,'module_ablations')
    if layer!='prot':return
    sets=gmt(opts.pathways)
    pool=pd.read_csv(out/'marker_pool.csv')
    edges=pd.read_csv(out/'pillar_edges.csv')
    path,mapping=ora(sets,pool,ys)
    if len(path):path.to_csv(out/'YS_pathway.csv',index=False)
    mapping.to_csv(out/'pathway_mapping.csv',index=False)
    tab,counts=pillar_ora(sets,names,labels,edges)
    counts.to_csv(out/'pillar_tests.csv',index=False)
    if len(tab):tab.to_csv(out/'pillar_pathways.csv',index=False)
    if not ready:return
    # Scores for up to three pathways per pillar. Only discovery P values, signs
    # and weights enter this step. Test the full score, not each ORA hit again.
    valid=[]
    if len(tab):
        cand=tab[(tab.k>=3)&(tab.p<.05)].sort_values(['p','term']).groupby('pillar').head(3)
        for line in cand.itertuples():
            ee=edges[(edges.pillar==line.pillar)&edges.feature.map(symbol).isin(line.overlap.split('|'))]
            weights=(ee.r1+ee.r2).to_numpy()/2
            if np.linalg.norm(weights)<1e-10:continue
            score=x[:,[ix[k] for k in ee.feature]]@weights
            m=standardize(score-calc(basic,train,score),train)[test]
            inn=standardize(score-calc(design,train,score),train)[test]
            a,_,pa=scalar(m*p[test,list(labels).index(line.pillar)],group)
            b,se,pb=scalar(inn*ry,group)
            valid.append(dict(term=line.term,pathway=line.pathway,pillar=line.pillar,features=line.overlap,
                n=n,alignment=a,alignment_p=pa,covariance=b,se=se,residual_p=pb,
                p=max(pa,pb) if a>0 and np.isfinite(pa+pb) else 1.,causal_identified=False))
    write(valid,out,'pathway_validation')
    # Retain the three named proteins as explicit candidates even if their
    # module membership changes. Do not silently promote them to YS members.
    bygene={symbol(k):k for k in names}
    candidates=list(dict.fromkeys(list(ys.feature)+[bygene[k] for k in ['LAMP3','CXCL17','WFDC2'] if k in bygene]))
    cols=[ix[k] for k in candidates]
    expr=x[:,cols].astype(float)
    innovation=expr-calc(design,train,expr)
    r=standardize(innovation,train)[test]
    b,se,pv=moment(r*ry[:,None],group)
    exp_adj=standardize(expr-calc(basic,train,expr),train)[test]
    markers=[]
    byfeature=ys.set_index('feature')
    # Test alignment for each main pillar, not just the one with the largest association.
    aligns=[]
    for idx,lab in enumerate(labels):
        if lab not in SCORES and not lab.endswith('.pgs'):continue
        v,ve,vp=moment(exp_adj*p[test,idx,None],group)
        for j,k in enumerate(candidates):
            aligns.append(dict(feature=k,pillar=lab,n=n,alignment=v[j],alignment_se=ve[j],alignment_p=vp[j],
                residual_p=pv[j],p=np.maximum(vp[j],pv[j]),causal_identified=False))
    write(aligns,out,'protein_alignment')
    # Fixed-weight leave-one-out influence, with the same denominator for all
    # members to allow exact reconstruction of the unscaled module moment.
    for j,k in enumerate(candidates):
        entry=dict(feature=k,n=n,covariance=b[j],se=se[j],p=pv[j],module='fixed_candidate')
        if k in byfeature.index:
            row=byfeature.loc[k]
            mod=modules[:,modnames.index(row.module)]
            inn=mod-calc(design,train,mod)
            scale=inn[train].std()
            part=innovation[test,j]*row.loading
            if scale>1e-9:
                full_m=np.mean(inn[test]*ry)/scale
                drop_m=np.mean((inn[test]-part)*ry)/scale
                entry.update(module=row.module,loading=row.loading,full_module_cov=full_m,
                        minus_marker_cov=drop_m,contribution=full_m-drop_m)
        markers.append(entry)
    write(markers,out,'marker_residual')
    adjust=[];tokens=[symbol(k) for k in candidates]
    scores=shared_scores if shared_scores is not None else score_sources(opts,tokens,pd.Index(sub.eid.astype(str)))
    for j,(token,k) in enumerate(zip(tokens,candidates)):
        rec=dict(feature=k,source=opts.protein_source,status='missing_score',p=np.nan,
            discovery_overlap_possible=opts.protein_source=='cojo')
        adjust.append(rec)
        if token not in scores:continue
        a=scores[token]
        seen=measured[:,cols[j]]&np.isfinite(a)
        tr=train&seen;te=test&seen
        y=expr[:,j]
        rec.update(n_fit=int(tr.sum()),n_test=int(te.sum()))
        if tr.sum()<100 or te.sum()<100 or sub.loc[te,'case'].sum()<20 or sub.loc[te,'control'].sum()<20 or a[tr].std()<1e-10 or y[tr].std()<1e-10:
            rec['status']='sparse_or_constant';continue
        # pPGS projection on observed markers, fit in discovery only.
        slope=np.cov(a[tr],y[tr],ddof=0)[0,1]/a[tr].var()
        raw=y-y[tr].mean();clean=raw-slope*(a-a[tr].mean())
        if clean[tr].std()<1e-10 or raw[te]@raw[te]<1e-10:
            rec['status']='degenerate';continue
        values=np.column_stack([raw,clean,a])
        innovation0=values-calc(design,tr,values)
        if (innovation0[tr].std(0)<1e-10).any():
            rec['status']='degenerate';continue
        standardized=standardize(innovation0,tr)[te]
        psi=standardized*ry[seen[test],None]
        delta=psi[:,1]-psi[:,0]
        h=sub.loc[te,'group'].to_numpy()
        co,_,ps=moment(psi,h)
        diff,sd,pa=scalar(delta,h)
        rec.update(status='ok',slope=slope,fit_R2=np.corrcoef(y[tr],a[tr])[0,1]**2,
                held_R2=1-clean[te]@clean[te]/(raw[te]@raw[te]),raw=co[0],adjusted=co[1],
                pPGS=co[2],raw_p=ps[0],adjusted_p=ps[1],pPGS_p=ps[2],delta=diff,
                delta_se=sd,p=pa,stronger_abs_cov=abs(co[1])>abs(co[0]))
    write(adjust,out,'protein_adjustment')

