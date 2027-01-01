"""Cross-fitted questionnaire proxies. Selection has no access to incident endpoints or PGS.
Family folds share sufficient statistics, not fitted transforms, selected markers or targets.
"""
import re
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import enet_path
from threadpoolctl import threadpool_limits
from cohort import find_file,load_biom,tsv,num,SCORES,split_groups
from predict import fit_risk,features,paired,curve
from deep import scalar

DOMAINS=['sleep','diet','pa','alcohol','smoke']
SETS={'alcohol':['sleep','diet','pa','alcohol'],'nicotine':['sleep','diet','pa','smoke']}
# Penalty expressed as a fraction of the training-fold maximum.
GRID=[(1.,.20),(1.,.065),(.5,.02),(.5,.005)]
def eligibility(name,layer):
    v=name.lower()
    if layer=='bbc' and not v.startswith(('bb_','bc_')):return 'outside_BBC'
    if re.search(r'(^|[. _:-])(date|plate|well|centre|center|visit|batch|phase|qc|assessed|flag|category|sex|age|outcome|status|incident|eid|case|death|target|pgs|pts|time|t2e|followup|missing|disease|event|sample|index|repeat|id)([. _:-]|$)|_i[1-9]|below_lod|interval_uncertain|^p\d+|^bb_u(acr|alb|cre|k$|na$)',v):
        return 'metadata_repeat_or_urine'
    s=re.sub('^(bb_|bc_|met[._])','',v)
    if (re.search(r'hba1|glycat|glucos|glucose|^glc($|[._])|^glu($|[._])|non.?hdl|^blood.?pressure|^body.?mass|alcohol|nicotin|smok|diet|sleep|physical.activity|(^|_)(t2dm|cvd|icd|chd|srd|cad|ygt)(_|$)',s)
        or re.match(r'^(tc|chol|cholesterol|total.?c|total.?cholesterol|hdl|ldl|hdl.?c|ldl.?c|bmi|sbp|dbp|bp|hba|hba1c)([._ -]?i0)?$',s)):
        return 'direct_overlap'
    return 'candidate'

def measured(d,root,tmp,out):
    """Prefer the raw YGB matrices. Filter columns before row QC; never combine visits."""
    source=[];arrays=[];names=[];audit=[];enough=np.ones(len(d),bool)
    for layer in ['bbc','met']:
        file=find_file(root,layer+'.raw') or find_file(root,layer)
        if file:
            stage=tmp/('proxy_'+layer);stage.mkdir()
            rows,x,cols,_=load_biom(root,layer,d,stage,proxy=True)
            src=file.name
        elif layer=='bbc':
            fallback=tmp/'fallback.tsv'
            table=tsv(fallback).set_index('eid').reindex(d.eid) if fallback.is_file() else d
            cols=[c for c in table if c.startswith(('bb_','bc_'))]
            x=table[cols].apply(num).to_numpy(dtype='float32')
            rows=np.arange(len(d));src='all_baseline'
        else:
            source.append(dict(layer=layer,source='missing',usable=0));continue
        keep=[]
        for j,k in enumerate(cols):
            reason=eligibility(k,layer)
            if reason=='candidate':keep.append(j)
            audit.append(dict(layer=layer,source=src,feature=k,decision=reason))
        if not keep:
            source.append(dict(layer=layer,source=src,usable=0));continue
        sub=x[:,keep].copy()
        del x
        sub[~np.isfinite(sub)|(sub<0)]=np.nan
        # Row completeness defined a priori, separately for blood biochemistry and cells.
        f=np.array([cols[j] for j in keep]);present=np.ones(len(rows),bool)
        for tag in (['bb_','bc_'] if layer=='bbc' else ['']):
            mask=np.array([k.lower().startswith(tag) for k in f])
            if not mask.any():
                present[:]=False;continue
            present &= np.isfinite(sub[:,mask]).mean(1)>=.7
        tmp_ok=np.zeros(len(d),bool);tmp_ok[rows]=present
        enough &=tmp_ok
        source.append(dict(layer=layer,source=src,usable=len(f),present=int(present.sum()),
                           raw=('.raw.' in src),status='ok' if present.any() else 'insufficient_rows_or_missing_block'))
        aligned=np.full((len(d),len(f)),np.nan,dtype=np.float32)
        aligned[rows]=np.log1p(sub)
        names.extend([('met.' if layer=='met' else '')+k for k in f])
        arrays.append(aligned)
    pd.DataFrame(source).to_csv(out/'biom_inputs.csv',index=False)
    if audit:pd.DataFrame(audit).to_csv(out/'biom_inventory.csv',index=False)
    if len(arrays)<2 or not enough.any():return None
    if len(set(names))!=len(names):raise ValueError('Duplicate marker names')
    return enough,np.column_stack(arrays),np.array(names)

def questionnaire(d):
    # Standard LE8 uses nicotine. Alcohol uses the existing YGB definition in the alternate panel.
    al=np.full(len(d),np.nan)
    if 'alcohol.pts' in d:
        al=num(d['alcohol.pts']).to_numpy(float,copy=True)
        al[(al<0)|(al>100)]=np.nan
    if 'alcohol_now' in d:
        known=d.alcohol_missing.eq(0).to_numpy()
        current=d.alcohol_now.eq(1).to_numpy()
        al[known&~current]=100
        al[~known]=np.nan
        if 'alcohol_dose' in d:
            dose=d.alcohol_dose.to_numpy()
            ix=current&known
            sex_scale=np.where(d.sex.to_numpy()==0,7.,14.)
            al[ix]=np.array([100,80,50,20,0])[np.digitize(dose[ix]/sex_scale[ix],[1,2,3,4])]
            al[ix&(~np.isfinite(dose)|(dose<0))]=np.nan
    return np.column_stack([al if k=='alcohol' else d[k+'.pts'].to_numpy(float) for k in DOMAINS])

def gram(x,y,idx):
    # [intercept, log1p with missing set to zero, observed flags, questionnaire scores].
    # Only the discovery labels are included. Batches keep temporary storage bounded.
    p=1+2*x.shape[1]+y.shape[1]
    q=np.zeros((p,p))
    for start in range(0,len(idx),8192):
        ii=idx[start:start+8192]
        v=x[ii].astype(float)
        a=np.column_stack([np.ones(len(ii)),np.nan_to_num(v),np.isfinite(v),y[ii]])
        q+=a.T@a
    return q

def standard(q,p):
    """Fold-specific observed means, SD after mean imputation and eligible columns."""
    n=q[0,0];cols=np.arange(1,p+1)
    count=q[0,cols+p];mu=q[0,cols]/np.maximum(count,1)
    sd=np.sqrt(np.maximum(0,(q[cols,cols]-mu*mu*count)/n))
    ok=(count>=.8*n)&(sd>1e-6)
    sd[~ok]=1.
    return mu,sd,ok

def candidate(q,p,j,mask,limit,cap):
    """Training-only univariate screen followed by LASSO or elastic net and a bounded panel."""
    n=q[0,0];mu,sd,ok=standard(q,p)
    label=1+2*p+j;av=q[0,label]/n
    cross=(q[1:p+1,label]-mu*q[p+1:2*p+1,label])/(n*sd)
    s=np.flatnonzero(ok&mask)
    s=s[np.argsort(-np.abs(cross[s]),kind='stable')[:limit]]
    if not len(s) or abs(cross[s[0]])<1e-10:return [(av,[],[],[],[])]*len(GRID)
    z=s+1;m=mu[s]
    raw=q[np.ix_(z,z)]
    r=q[np.ix_(z,z+p)]
    G=(raw-r*m[None,:]-r.T*m[:,None]+q[np.ix_(z+p,z+p)]*np.outer(m,m))/(n*np.outer(sd[s],sd[s]))
    G=(G+G.T)/2
    # A pseudo-design with the exact normal equations. Ridge floor only for roundoff.
    A=np.linalg.cholesky(G+1e-8*np.eye(len(s))).T
    target=np.linalg.solve(A.T,cross[s])
    results=[]
    for l1,frac in GRID:
        alpha=abs(cross[s[0]])*frac/l1
        _,path,gap=enet_path(A,target,alphas=[alpha/len(s)],l1_ratio=l1,tol=1e-7,max_iter=20000)
        b=path[:,0]
        if not np.isfinite(b).all():raise ArithmeticError('proxy fit failed')
        order=np.argsort(-abs(b),kind='stable')[:cap];order=order[abs(b[order])>1e-9]
        k=s[order]
        results.append((av,k,b[order],mu[k],sd[k]))
    return results

def as_vector(model,p,j):
    av,k,b,m,s=model
    v=np.zeros(1+2*p+len(DOMAINS))
    v[0]=av;v[1+2*p+j]=-1
    if len(k):
        v[1+k]=b/s;v[1+p+k]=-m*b/s
    return v

def apply(x,t,model):
    av,k,b,m,s=model
    if not len(k):return np.full(len(t),av)
    z=x[np.ix_(t,k)]
    return np.clip(av+np.nan_to_num((z-m)/s)@b,0,100)

def proxy_seek(x,Y,group,fit,names,o):
    """Group-split outer OOF, three inner folds, fixed average on unseen families."""
    p=len(names)
    # The grouping hash is independent of questionnaire, outcome and biomarker values.
    outer=split_groups(group,o.seed+127)%o.outer_folds
    inner=split_groups(group,o.seed+409)%o.inner_folds
    g={}
    for a in range(o.outer_folds):
        for b in range(o.inner_folds):
            idx=np.flatnonzero(fit&(outer==a)&(inner==b))
            if len(idx)<5:raise ValueError('Too few proxy training families per fold')
            g[a,b]=gram(x,Y,idx)
    is_met=np.array([s.startswith('met.') for s in names])
    lip=np.array([bool(re.search(r'LDL|HDL|VLDL|IDL|Apo[AB]|cholest|^bb_TG$|^met\.(TG|remnant|total.?c)',s,re.I)) for s in names])
    panels=dict(combined=np.ones(p,bool),routine=~is_met,nmr_only=is_met,without_lipoproteins=~lip)
    scores={k:np.zeros_like(Y,float) for k in panels};coeff=[];tuning=[];coverage=[]
    for a in range(o.outer_folds):
        pieces=[sum(g[h,b] for h in range(o.outer_folds) if h!=a) for b in range(o.inner_folds)]
        tr=sum(pieces);hold=np.flatnonzero(fit&(outer==a));other=np.flatnonzero(~fit)
        mu,sd,ok=standard(tr,p)
        coverage.extend(dict(fold=a+1,marker=k,passed=ok[i],measured=tr[0,1+p+i]/tr[0,0]) for i,k in enumerate(names))
        for tag,mask in panels.items():
            for j,key in enumerate(DOMAINS):
                loss=np.zeros(len(GRID))
                for r,val in enumerate(pieces):
                    # Inner validation labels are used for the loss only, never the screen.
                    ms=candidate(tr-val,p,j,mask,o.screen,o.max_markers)
                    for i,model in enumerate(ms):
                        v=as_vector(model,p,j)
                        loss[i]+=v@val@v
                best=int(np.argmin(loss))
                result=candidate(tr,p,j,mask,o.screen,o.max_markers)[best]
                av,ix,b,center,scale=result
                tuning.append(dict(panel=tag,domain=key,fold=a+1,training=int(tr[0,0]),held=len(hold),
                                   intercept=av,l1_ratio=GRID[best][0],lambda_fraction=GRID[best][1],
                                   inner_MSE=loss[best]/tr[0,0],markers=len(ix)))
                for i,coef,m,s in zip(ix,b,center,scale):
                    coeff.append(dict(panel=tag,domain=key,fold=a+1,marker=names[i],
                                      center=m,scale=s,coefficient=coef,intercept=av))
                scores[tag][hold,j]=apply(x,hold,result)
                scores[tag][other,j]+=apply(x,other,result)/o.outer_folds
    return scores,pd.DataFrame(coeff),pd.DataFrame(tuning),pd.DataFrame(coverage)

def diagnostics(d,Y,est,u):
    tr=d.role.eq('fit').to_numpy();te=d.role.eq('test').to_numpy()
    B=np.column_stack([np.ones(len(d)),u['c'],curve(u['x'][:,4:])])
    group=d.group.to_numpy()[te]
    base=B@np.linalg.lstsq(B[tr],Y[tr],rcond=1e-8)[0]
    out=[];matrix=[]
    for tag,E in est.items():
        for j,k in enumerate(DOMAINS):
            z=E[te,j];y=Y[te,j]
            err=(y-z)**2;null=(y-Y[tr,j].mean())**2
            A=np.column_stack([B,E[:,j]])
            aug=A[te]@np.linalg.lstsq(A[tr],Y[tr,j],rcond=1e-8)[0]
            loss0=(y-base[te,j])**2
            loss1=(y-aug)**2
            gain,se,p=scalar(loss0-loss1,group)
            out.append(dict(panel=tag,domain=k,n=len(y),R2=1-err.mean()/null.mean() if null.mean()>0 else np.nan,
                        MAE=abs(y-z).mean(),spearman=spearmanr(z,y).statistic if min(z.std(),y.std())>0 else np.nan,
                        conditional_R2=1-loss1.mean()/loss0.mean() if loss0.mean()>0 else np.nan,
                        partial_loss_gain=gain,se=se,p=p))
            for i,actual in enumerate(DOMAINS):
                w=Y[te,i]
                matrix.append(dict(panel=tag,domain=k,target=actual,
                                r=np.corrcoef(w,z)[0,1] if min(w.std(),z.std())>1e-10 else np.nan))
    return out,matrix

def run(d,u,o,out,tmp):
    def state(status,**info):
        pd.DataFrame([dict(status=status,n_clinical=len(d),**info)]).to_csv(out/'biom_status.csv',index=False)
        return status
    assayed=measured(d,o.data,tmp,out)
    if assayed is None:return state('missing_bbc_or_met')
    good,X,names=assayed
    Y=questionnaire(d)
    keep=good&np.isfinite(Y).all(axis=1)
    sub=d.loc[keep].reset_index(drop=True)
    audit=dict(n_assayed=int(good.sum()),n_common=int(keep.sum()),missing_alcohol=int((~np.isfinite(Y[:,3])).sum()))
    fit=sub.role.eq('fit').to_numpy();test=sub.role.eq('test').to_numpy()
    counts=sub.groupby('role')[['case','control']].sum().min(axis=1)
    if fit.sum()<max(200,20*o.outer_folds*o.inner_folds) or any(counts.get(k,0)<v for k,v in
                  [('test',10),('fit',40),('tune',10),('calibrate',10)]):
        return state('sparse_or_missing_targets',**audit)
    local={k:u[k][keep] for k in ['c','own','x']}
    Y=Y[keep];X=X[keep];del assayed
    print('proxy_seek',o.endpoint['trait'],X.shape,'nested family folds',o.outer_folds,o.inner_folds,flush=True)
    with threadpool_limits(limits=min(6,o.cores)):
        est,b,t,cov=proxy_seek(X,Y,sub.group,fit,names,o)
        del X
        if len(b):
            b.to_csv(out/'biom_weights.csv',index=False)
            stable=b.groupby(['panel','domain','marker']).coefficient.agg(
                folds='size',mean_when_selected='mean',positive=lambda z:(z>0).sum()).reset_index()
            stable['frequency']=stable.folds/o.outer_folds
            stable['mean_including_zero']=stable.mean_when_selected*stable.frequency
            stable['direction_agreement']=np.maximum(stable.positive,stable.folds-stable.positive)/stable.folds
            stable.to_csv(out/'biom_stability.csv',index=False)
            top=stable.assign(strength=stable.mean_including_zero.abs()).sort_values(
                ['panel','domain','frequency','strength','marker'],ascending=[True,True,False,False,True])
            top['rank']=top.groupby(['panel','domain']).cumcount()+1
            top[top['rank']<=5].to_csv(out/'biom_signature.csv',index=False)
        t.to_csv(out/'biom_tuning.csv',index=False)
        cov.to_csv(out/'biom_qc.csv',index=False)
        recovery,specific=diagnostics(sub,Y,est,local)
        pd.DataFrame(recovery).to_csv(out/'biom_recovery.csv',index=False)
        pd.DataFrame(specific).to_csv(out/'biom_specificity.csv',index=False)
        # Inference is conditional on fitted transformations. Each arm is refit and
        # calibrated on the same overlap cohort, including questionnaire comparators.
        perf=[];comp=[];coefs=[];single=[]
        bio=local['x'][:,4:]
        controls=local['c'];cn=list(u['basic_names'])+['age_above_mean','age_squared','age*sex']
        for genetic in (False,True):
            g=local['own'] if genetic else None
            scores={};pairs=[]
            def assess(key,x,domains):
                matrix,terms=features(controls,x,domains,g,True,cn)
                prob,meta,params=fit_risk(sub,matrix)
                scores[key]=prob[test]
                coefs.extend(dict(PGS=genetic,arm=key,term=term,center=mu,sd=sd,coefficient=b,**meta)
                        for term,mu,sd,b in zip(terms,*params))
            assess('physiology',bio,SCORES[4:])
            for version,keys in SETS.items():
                js=[DOMAINS.index(k) for k in keys]
                for tag,A in [('questionnaire',Y),*est.items()]:
                    arm=version+'_'+tag
                    z=np.column_stack([1-A[:,js]/100,bio])
                    assess(arm,z,keys+SCORES[4:])
                ref=version+'_questionnaire';new=version+'_combined'
                pairs.extend([(new,ref),(new,'physiology'),(new,version+'_routine'),(new,version+'_nmr_only'),
                              (version+'_without_lipoproteins',ref)])
            # Compare the proposed alcohol proxy design against standard questionnaire LE8 too.
            pairs.extend([('alcohol_combined','nicotine_questionnaire'),
                          ('alcohol_questionnaire','nicotine_questionnaire')])
            # Change one input per ablation. Keep sampling, outcome modelling and
            # all remaining questionnaire answers fixed. These are secondary tests.
            keys=SETS['alcohol']
            js=[DOMAINS.index(k) for k in keys]
            single_pairs=[]
            for j,k in enumerate(keys):
                arm='replace_'+k
                q=Y[:,js].copy()
                q[:,j]=est['combined'][:,js[j]]
                assess(arm,np.column_stack([1-q/100,bio]),keys+SCORES[4:])
                single_pairs.append((arm,'alcohol_questionnaire'))
            rows,tests=paired(sub.loc[test],scores,pairs+single_pairs,o.bootstrap,o.seed)
            single.extend(dict(PGS=genetic,domain=r['model'][8:],**r) for r in tests if r['model'].startswith('replace_'))
            tests=[r for r in tests if not r['model'].startswith('replace_')]
            perf.extend(dict(PGS=genetic,**r) for r in rows)
            comp.extend(dict(PGS=genetic,**r) for r in tests)
        for name,rows in [('performance',perf),('contrasts',comp),('replace_one',single),('coefficients',coefs)]:
            pd.DataFrame(rows).to_csv(out/('biom_'+name+'.csv'),index=False)
    return state('ok' if t[t.panel=='combined'].markers.gt(0).all() else 'partial_constant_proxies',
                 **audit,n_test=int(test.sum()),test_cases=int(sub.loc[test,'case'].sum()))
