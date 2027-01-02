"""Cross-fitted questionnaire proxies. Selection has no access to incident endpoints or PGS.
Family folds share sufficient statistics, not fitted transforms, selected markers or targets.
"""
import re
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import enet_path
from threadpoolctl import threadpool_limits
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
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
    # Ratios and repeated chemistry equivalents encode overlapping clinical inputs.
    # Preserve the amino acids Gln, Gly, glycoprotein acetyls (GlycA) and fatty acids.
    if re.search(r'(^|2|[._ ])(glu|glc|glucose|total_c|non_hdl_c|clinical_ldl_c|hba1c)(2|$|[. ])',s):
        return 'direct_overlap_or_ratio'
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
            stage=tmp/('proxy_'+layer);stage.mkdir(exist_ok=True)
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
        al[known&current]=np.nan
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

def standard(q,p,min_fraction=.8):
    """Fold-specific observed means, SD after mean imputation and eligible columns."""
    n=q[0,0];cols=np.arange(1,p+1)
    count=q[0,cols+p];mu=q[0,cols]/np.maximum(count,1)
    sd=np.sqrt(np.maximum(0,(q[cols,cols]-mu*mu*count)/n))
    ok=(count>=min_fraction*n)&(sd>1e-6)
    sd[~ok]=1.
    return mu,sd,ok

def candidate(q,p,j,mask,limit,cap,min_fraction=.8):
    """Training-only univariate screen followed by LASSO or elastic net and a bounded panel."""
    n=q[0,0];mu,sd,ok=standard(q,p,min_fraction)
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

def as_vector(model,p,j,n_domains=len(DOMAINS)):
    av,k,b,m,s=model
    v=np.zeros(1+2*p+n_domains)
    v[0]=av;v[1+2*p+j]=-1
    if len(k):
        v[1+k]=b/s;v[1+p+k]=-m*b/s
    return v

def apply(x,t,model):
    av,k,b,m,s=model
    if not len(k):return np.full(len(t),av)
    z=x[np.ix_(t,k)]
    return np.clip(av+np.nan_to_num((z-m)/s)@b,0,100)

def proxy_seek(x,Y,group,fit,names,o,domains=DOMAINS,panels=None,record_qc=True):
    """Group-split outer OOF, three inner folds, fixed average on unseen families."""
    p=len(names)
    min_fraction=.5 if all(k.startswith('img.') for k in names) else .8
    # The grouping hash is independent of questionnaire, outcome and biomarker values.
    outer=split_groups(group,o.seed+127)%o.outer_folds
    inner=split_groups(group,o.seed+409)%o.inner_folds
    if panels is None:panels=panel_masks(names)
    if Y.shape[1]!=len(domains) or not np.isfinite(Y[fit]).all():raise ValueError('Invalid proxy targets')
    scores={k:np.zeros_like(Y,float) for k in panels}
    # A clinical/Former fold owns its own budget. Do not multiply its workers
    # by another pool inside the outcome-specific proxy search.
    ncores=getattr(o,'cores',1)
    workers=min(getattr(o,'fold_jobs',1) or 1,ncores,o.outer_folds) if record_qc else 1
    other=np.flatnonzero(~fit)
    def get_gram(key):
        a,b=key
        idx=np.flatnonzero(fit&(outer==a)&(inner==b))
        if len(idx)<5:raise ValueError('Too few proxy training families per fold')
        return key,gram(x,Y,idx)

    def train(a):
        coeff=[];tuning=[];coverage=[];models={}
        pieces=[sum(g[h,b] for h in range(o.outer_folds) if h!=a) for b in range(o.inner_folds)]
        tr=sum(pieces);hold=np.flatnonzero(fit&(outer==a))
        mu,sd,ok=standard(tr,p,min_fraction)
        if record_qc:coverage.extend(dict(fold=a+1,marker=k,passed=ok[i],measured=tr[0,1+p+i]/tr[0,0]) for i,k in enumerate(names))
        for tag,mask in panels.items():
            for j,key in enumerate(domains):
                if targeted(tag) and key!=targeted(tag):continue
                loss=np.zeros(len(GRID))
                for r,val in enumerate(pieces):
                    # Inner validation labels are used for the loss only, never the screen.
                    ms=candidate(tr-val,p,j,mask,o.screen,o.max_markers,min_fraction)
                    for i,model in enumerate(ms):
                        v=as_vector(model,p,j,len(domains))
                        loss[i]+=v@val@v
                if not np.isfinite(loss).all():raise ArithmeticError('invalid proxy loss')
                best=int(np.argmin(loss))
                result=candidate(tr,p,j,mask,o.screen,o.max_markers,min_fraction)[best]
                av,ix,b,center,scale=result
                tuning.append(dict(panel=tag,domain=key,fold=a+1,training=int(tr[0,0]),held=len(hold),
                                   intercept=av,l1_ratio=GRID[best][0],lambda_fraction=GRID[best][1],
                                   inner_MSE=loss[best]/tr[0,0],markers=len(ix)))
                for i,coef,m,s in zip(ix,b,center,scale):
                    coeff.append(dict(panel=tag,domain=key,fold=a+1,marker=names[i],
                                      center=m,scale=s,coefficient=coef,intercept=av))
                models[tag,j]=result
        return hold,models,coeff,tuning,coverage

    def predict_column(key):
        # One writer per output column. Preserve the original fold summation
        # order for averages on tune/calibration/test families.
        tag,j=key
        column=scores[tag][:,j]
        for hold,models,_,_,_ in trained:
            column[hold]=apply(x,hold,models[key])
            column[other]+=apply(x,other,models[key])/o.outer_folds

    limits=threadpool_limits(limits=min(6,ncores//workers)) if workers>1 else nullcontext()
    with limits, (ThreadPoolExecutor(max_workers=workers) if workers>1 else nullcontext()) as pool:
        dispatch=pool.map if pool is not None else map
        cells=((a,b) for a in range(o.outer_folds) for b in range(o.inner_folds))
        g=dict(dispatch(get_gram,cells))
        trained=list(dispatch(train,range(o.outer_folds)))
        list(dispatch(predict_column,trained[0][1]))
    coeff=[];tuning=[];coverage=[]
    for _,_,b,t,c in trained:
        coeff.extend(b);tuning.extend(t);coverage.extend(c)
    return scores,pd.DataFrame(coeff),pd.DataFrame(tuning),pd.DataFrame(coverage)

def diagnostics(d,Y,est,u,domains=DOMAINS):
    tr=d.role.eq('fit').to_numpy();te=d.role.eq('test').to_numpy()
    B=np.column_stack([np.ones(len(d)),u['c'],curve(u['x'][:,4:])])
    group=d.group.to_numpy()[te]
    base=B@np.linalg.lstsq(B[tr],Y[tr],rcond=1e-8)[0]
    out=[];matrix=[]
    for tag,E in est.items():
        for j,k in enumerate(domains):
            if targeted(tag) and k!=targeted(tag):continue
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
            for i,actual in enumerate(domains):
                w=Y[te,i]
                matrix.append(dict(panel=tag,domain=k,target=actual,
                                r=np.corrcoef(w,z)[0,1] if min(w.std(),z.std())>1e-10 else np.nan))
    return out,matrix

PA_ANCHORS=('bb_VITD','met.GlycA','met.Citrate','bb_APOA','bb_GGT')
# Hypothesis-generating probes fixed from the earlier YGB run. Do not call these external validation.
CANDIDATES={
    'sleep':('met.LA.pct','met.GlycA','bb_CYS','bb_IGF1','bb_ALP'),
    'diet':('met.Omega_3.pct','bb_CRE','met.SFA.pct','met.DHA.pct','bb_TES'),
    'pa':('bb_VITD','met.GlycA','bb_APOA','bb_CRP','bb_GGT'),
    'alcohol':('met.Citrate','bb_UA','met.LA2PC','met.S_HDL_PL','met.M_HDL_CE'),
    'smoke':('met.Citrate','bc_MSCV','bc_WBC','met.Omega_3.pct','bc_LYMPH')}
def targeted(tag):
    if tag.startswith('pa_'):return 'pa'
    if tag.startswith('probe_'):return tag.split('_')[1]
    return None

def panel_masks(names,focus=False,small=False):
    n=np.asarray(names)
    met=np.array([s.startswith('met.') for s in n])
    lip=np.array([bool(re.search(r'LDL|HDL|VLDL|IDL|Apo[AB]|cholest|^bb_(TG|LPA)$|remnant|total_(TG|C|CE|FC|L|P)|TG2|2TG',s,re.I)) for s in n])
    base=dict(combined=np.ones(len(n),bool),routine=~met,nmr_only=met,without_lipoproteins=~lip)
    if focus:
        # Post hoc probes motivated by the previous CAD run. No labels from new test folds.
        found=np.isin(n,PA_ANCHORS)
        if found.sum()==len(PA_ANCHORS):base['pa_fixed5']=found
        if (n=='bb_VITD').any():base['pa_no_VITD']=n!='bb_VITD'
        if not small:
            for target,items in CANDIDATES.items():
                if np.isin(n,items).sum()==len(items):base['probe_'+target+'_five']=np.isin(n,items)
                for marker in items:
                    if target=='pa' and marker in PA_ANCHORS:continue
                    if marker in n:base['probe_'+target+'_'+marker]=(n==marker)
            if np.isin(n,['bb_VITD','met.GlycA']).sum()==2:
                base['probe_pa_two']=np.isin(n,['bb_VITD','met.GlycA'])
            for marker in PA_ANCHORS:
                if marker in n:base['pa_only_'+marker]=n==marker
            if np.isin(n,['met.GlycA','bb_CRP']).any():
                base['pa_no_inflammation']=~np.isin(n,['met.GlycA','bb_CRP'])
            base['pa_no_both']=~np.isin(n,['met.GlycA','bb_CRP','bb_VITD'])
    return {k:v for k,v in base.items() if v.any()}

def supported(d):
    counts=d.groupby('role')[['case','control']].sum().min(axis=1)
    return all(counts.get(k,0)>=v for k,v in [('test',10),('fit',40),('tune',10),('calibrate',10)])

def domains_for(cohort):
    return SETS['nicotine'] if cohort=='standard' else DOMAINS

def write_tables(out,prefix,items):
    for name,v in items.items():
        t=v if isinstance(v,pd.DataFrame) else pd.DataFrame(v)
        if not t.empty:t.to_csv(out/(prefix+'_'+name+'.csv'),index=False)

def signatures(b,folds):
    if b.empty:return {}
    stable=b.groupby(['panel','domain','marker']).coefficient.agg(
        folds='size',mean_when_selected='mean',positive=lambda z:(z>0).sum()).reset_index()
    stable['frequency']=stable.folds/folds
    stable['mean_including_zero']=stable.mean_when_selected*stable.frequency
    stable['direction_agreement']=np.maximum(stable.positive,stable.folds-stable.positive)/stable.folds
    top=stable.assign(strength=stable.mean_including_zero.abs()).sort_values(
        ['panel','domain','frequency','strength','marker'],ascending=[True,True,False,False,True])
    top['rank']=top.groupby(['panel','domain']).cumcount()+1
    return dict(weights=b,stability=stable,signature=top[top['rank']<=5])

def clinical(d,names,y,horizon):
    """Relearn all scaling and IPCW on each cohort's own fitting families."""
    from metrics import censoring,standardize
    fit=d.role.eq('fit').to_numpy()
    c=standardize(d[names].to_numpy(float),fit)
    own=standardize(d[[y+'.pgs']].to_numpy(float),fit)[:,0]
    c=np.column_stack([c,np.maximum(c[:,0],0),c[:,0]**2,c[:,0]*c[:,1]])
    d['w']=censoring(d,horizon)
    x=1-d[[k+'.pts' for k in SCORES]].to_numpy(float)/100
    return dict(c=c,x=x,own=own,basic_names=names)

def assay_arms(d,u,Y,est,domains,version,genetic,extended=False,cv=False):
    """Frozen model pairs. No endpoint information is used in marker learning.
    Assessment of an added proxy retains the original answer, conditional on other terms.
    """
    js=[domains.index(k) for k in SETS[version]]
    keys=SETS[version]+SCORES[4:]
    obs=1-Y[:,js]/100
    profile=np.column_stack([obs,u['x'][:,4:]])
    base=version+'_questionnaire'
    covnames=list(u['basic_names'])+['age_above_mean','age_squared','age*sex']
    g=u['own'] if genetic else None
    mask=d.role.eq('test').to_numpy()
    scores={};pairs=[];terms=[];fits=[]
    def assess(key,z,cols,extra=None):
        matrix,labels=features(u['c'],z,cols,g,True,covnames)
        if extra:
            matrix=np.column_stack([matrix,*extra.values()])
            labels.extend(extra)
        pr,meta,params=fit_risk(d,matrix)
        fits.append(dict(arm=key,**meta))
        scores[key]=pr[mask]
        if not cv:
            terms.extend(dict(arm=key,term=t,center=m,sd=s,coefficient=b,**meta)
                    for t,m,s,b in zip(labels,*params))
    assess(base,profile,keys)
    full=version+'_combined'
    assess('physiology',profile[:,4:],keys[4:])
    for tag,A in est.items():
        if targeted(tag):continue
        if cv and tag=='nmr_only':continue
        arm=version+'_'+tag
        assess(arm,np.column_stack([1-A[:,js]/100,profile[:,4:]]),keys)
        pairs.append((arm,base,'joint'))
        if tag!='combined':pairs.append((full,arm,'assay'))
    pairs.append((full,'physiology','assay'))
    # Essential subgroup and one-at-a-time contrasts.
    proxy=1-est['combined'][:,js]/100
    for j,k in enumerate(keys[:4]):
        arm='replace_'+k
        z=profile.copy();z[:,j]=proxy[:,j]
        assess(arm,z,keys)
        pairs.append((arm,base,'one'))
    if extended:
        # Separate the predictive contribution of measured PA from that of the assay.
        j=keys.index('pa')
        assess('omit_pa',np.delete(profile,j,axis=1),[k for k in keys if k!='pa'])
        pairs.extend([(base,'omit_pa','PA'),('replace_pa','omit_pa','PA')])
        assess('retain_and_add_pa',profile,keys,{'added_pa_proxy':proxy[:,j]})
        pairs.extend([('retain_and_add_pa',base,'PA'),('retain_and_add_pa','replace_pa','PA')])
        for tag,A in est.items():
            if tag.startswith('probe_') or tag.startswith('pa_only_'):
                key=targeted(tag)
                if key not in keys[:4]:continue
                ix=keys.index(key)
                z=profile.copy();z[:,ix]=1-A[:,js[ix]]/100
                arm='replace_'+tag
                assess(arm,z,keys)
                pairs.append((arm,base,'probes'))
                continue
            if tag in ('combined','nmr_only') or (cv and tag=='routine' and not genetic):continue
            arm='replace_pa_'+tag
            z=profile.copy();z[:,j]=1-A[:,js[j]]/100
            assess(arm,z,keys)
            pairs.extend([(arm,base,'PA'),('replace_pa',arm,'PA')])
        if not cv:
            from predict import raw_fields
            raw=raw_fields(d,d.role.eq('fit').to_numpy(),['bmi','sbp','dbp','nonhdl','hba1c_ngsp'])
            if raw:
                z=profile.copy();z[:,j]=proxy[:,j]
                assess('raw_questionnaire',profile,keys,raw)
                assess('raw_replace_pa',z,keys,raw)
                pairs.append(('raw_replace_pa','raw_questionnaire','PA'))
    return scores,pairs,terms,fits

def holdout(d,u,X,Y,names,o,out,cohort,focus):
    from time import perf_counter
    start=perf_counter()
    prefix='standard' if cohort=='standard' else 'biom'
    fit=d.role.eq('fit').to_numpy();test=d.role.eq('test').to_numpy()
    domains=domains_for(cohort)
    panels=panel_masks(names,focus=focus)
    with threadpool_limits(limits=min(6,o.cores)):
        est,b,t,cov=proxy_seek(X,Y,d.group,fit,names,o,domains,panels)
        tables=signatures(b,o.outer_folds)
        recovery,specific=diagnostics(d,Y,est,u,domains)
        tables.update(tuning=t,qc=cov,recovery=recovery,specificity=specific)
        seek_seconds=perf_counter()-start
        perf=[];comp=[];single=[];coefs=[];pa=[];fitted=[];probes=[]
        for genetic in (False,True):
            version='nicotine' if cohort=='standard' else 'alcohol'
            scores,pairs,terms,fits=assay_arms(d,u,Y,est,domains,version,genetic,focus)
            if cohort=='common':
                # Matched nicotine comparison on the alcohol-eligible sample. Keep names distinct.
                extra,extra_pairs,t2,f2=assay_arms(d,u,Y,est,domains,'nicotine',genetic)
                use=[k for k in extra if k.startswith('nicotine_')]
                scores.update({k:extra[k] for k in use})
                terms+=[v for v in t2 if v['arm'] in use]
                fits+=f2
                pairs+=[r for r in extra_pairs if r[2]!='one']
                pairs.extend([('alcohol_combined','nicotine_questionnaire','bridge'),
                              ('alcohol_questionnaire','nicotine_questionnaire','bridge')])
            rows,tests=paired(d.loc[test],scores,[(a,b) for a,b,_ in pairs],o.bootstrap,o.seed)
            perf.extend(dict(PGS=genetic,**r) for r in rows)
            coefs.extend(dict(PGS=genetic,**r) for r in terms)
            fitted.extend(dict(PGS=genetic,**r) for r in fits)
            for (_,_,kind),r in zip(pairs,tests):
                row=dict(PGS=genetic,contrast_type=kind,**r)
                if kind=='one':single.append(dict(domain=r['model'][8:],**row))
                elif kind=='probes':
                    tag=r['model'][8:]
                    keys=np.asarray(names)[panels[tag]]
                    perfrow=next(f for f in recovery if f['panel']==tag)
                    actual=t[t.panel.eq(tag)]
                    valid=len(actual)==o.outer_folds and actual.markers.gt(0).all()
                    # A constant reconstruction is equivalent to omitting this item.
                    # Retain negative results and flag unestimable probes separately.
                    if not valid:
                        for field in ('gain','lower','upper','p','loss_reduction'):
                            row[field]=np.nan
                    probes.append(dict(domain=targeted(tag),candidate='|'.join(keys),n_candidate=len(keys),
                        nonempty_folds=int(actual.markers.gt(0).sum()),folds=len(actual),
                        proxy_R2=perfrow['R2'],conditional_R2=perfrow['conditional_R2'],
                        estimable=bool(valid),**row))
                elif kind=='PA':pa.append(row)
                else:comp.append(row)
        tables.update(performance=perf,contrasts=comp,replace_one=single,coefficients=coefs,pa=pa,probes=probes,
            runtime=[dict(n=len(d),n_fit=int(fit.sum()),n_test=int(test.sum()),n_features=len(names),
                outer=o.outer_folds,inner=o.inner_folds,outer_proxy_fits=len(t),grid_points=len(GRID),
                risk_fits=len(fitted),calibration_fallbacks=sum(v['calibration']=='identity_fallback' for v in fitted),
                seek_seconds=seek_seconds,total_seconds=perf_counter()-start)])
        write_tables(out,prefix,tables)
    return 'ok' if t[t.panel=='combined'].markers.gt(0).all() else 'partial_constant_proxies'

def run(d,u,o,out,tmp,loaded=None):
    """Alcohol dose is required only for the alcohol study, never for standard LE8."""
    from cvd import CVD
    from validation import run as validate
    y=o.endpoint['trait']
    focus=y in CVD
    raw=loaded if loaded is not None else measured(d,o.data,tmp,out)
    if raw is None:
        write_tables(out,'biom',dict(status=[dict(status='missing_bbc_or_met',n_clinical=len(d))]))
        return 'missing_bbc_or_met'
    good,X,names=raw
    del raw
    answers=questionnaire(d)
    reason=np.full(len(d),'dose_or_status_unknown',dtype=object)
    reason[np.isfinite(answers[:,3])]='observed'
    if 'alcohol_now' in d:
        reason[d.alcohol_now.eq(1).to_numpy()&~np.isfinite(answers[:,3])]='current_unknown_dose'
        reason[d.alcohol_missing.eq(1).to_numpy()]='unknown_status'
    selection=[]
    for g in np.unique(reason):
        h=(reason==g)&good
        if h.any():
            q=d.loc[h]
            selection.append(dict(dose_status=g,n=len(q),test=q.role.eq('test').sum(),cases=q.case.sum(),
                mean_age=q.age.mean(),female=q.sex.eq(0).mean(),LE8_mean=100*(1-u['x'][h].mean()),
                crude_case_fraction=q.case.mean()))
    write_tables(out,'biom',dict(selection=selection))
    result={}
    for cohort,prefix in [('standard','standard'),('common','biom')]:
        # Standard includes sleep, diet, PA and smoking, without requiring drinking.
        js=[DOMAINS.index(k) for k in domains_for(cohort)]
        keep=good&np.isfinite(answers[:,js]).all(1)
        sub=d.loc[keep].reset_index(drop=True)
        fit=sub.role.eq('fit').to_numpy();test=sub.role.eq('test').to_numpy()
        row=dict(cohort=cohort,n_clinical=len(d),n_assayed=int(good.sum()),n_common=len(sub),
                 missing_alcohol=int((~np.isfinite(answers[:,3])).sum()),n_test=int(test.sum()),
                 test_cases=int(sub.loc[test,'case'].sum()),cv='not_requested')
        enough=fit.sum()>=max(200,20*o.outer_folds*o.inner_folds)
        row['status']='sparse_or_missing_targets'
        if enough and supported(sub):
            target=answers[keep][:,js]
            Z=X[keep]
            print('proxy_seek',y,cohort,Z.shape,'family folds',o.outer_folds,o.inner_folds,flush=True)
            v=clinical(sub,u['basic_names'],y,o.horizon)
            row['status']=holdout(sub,v,Z,target,names,o,out,cohort,focus)
            if o.cv_folds and focus:
                row['cv']=validate(sub,u['basic_names'],o,out,cohort,Z,target,names)
            del Z,v
        result[cohort]=row['status']
        write_tables(out,prefix,dict(status=[row]))
    print('[proxy status]',result,flush=True)
    return 'ok' if all(v=='ok' for v in result.values()) else 'partial_'+','.join(k for k,v in result.items() if v!='ok')
