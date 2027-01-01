"""Disease follow-up independent of plasma discovery. No change to the locked clinical predictors."""
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import norm
from scipy.spatial import cKDTree
from threadpoolctl import threadpool_limits
from predict import curve,logistic
from identity import regress,pairs
from metrics import standardize
from deep import moment

def cox_score(time,event,X,Z,groups):
    """Marginal efficient-score tests conditional on a common nuisance Cox model.
    Breslow ties. Null martingale scores are aggregated by family. No Efron approximation.
    Returns the score, sandwich SE of the one-step coefficient, P and information.
    """
    order=np.argsort(-np.asarray(time,float),kind='stable')
    times=np.asarray(time,float)[order]
    e=np.asarray(event,float)[order]
    family=pd.factorize(np.asarray(groups)[order])[0]
    A=np.asarray(X,float)[order]
    B=np.asarray(Z,float)[order]
    if not (np.isfinite(A).all() and np.isfinite(B).all() and np.isfinite(times).all()):
        raise ValueError('non-finite survival input')
    ok=A.std(0)>1e-7
    A=A[:,ok]
    A=(A-A.mean(0))/np.maximum(A.std(0),1e-8)
    if A.shape[1]:
        # Retain a numerically independent nuisance space.
        eig,V=np.linalg.eigh(A.T@A/len(A))
        sel=eig>1e-7
        A=A@(V[:,sel]/np.sqrt(eig[sel]))
    end=np.r_[times[1:]!=times[:-1],True]
    j=np.cumsum(end)-end.astype(int)
    ne=np.bincount(j,weights=e)
    def risks(b):
        eta=A@b;eta-=eta.max()
        r=np.exp(eta)
        denom=np.maximum(r.cumsum()[end],1e-90)
        return eta,r,denom
    def loss(b):
        eta,r,denom=risks(b)
        H=np.cumsum((ne/denom)[::-1])[::-1][j]
        return ((ne@np.log(denom)-e@eta)/e.sum(),A.T@(H*r-e)/e.sum())
    b=np.zeros(A.shape[1])
    if len(b):
        fit=minimize(loss,b,jac=True,method='L-BFGS-B',options=dict(maxiter=250,ftol=1e-11,gtol=1e-7))
        if not np.isfinite(fit.fun) or np.max(abs(fit.jac))>1e-4:raise ArithmeticError('unstable_nuisance')
        b=fit.x
    _,r,den=risks(b)
    step=ne/den
    H=np.cumsum(step[::-1])[::-1][j]
    def block(M):
        avg=np.cumsum(r[:,None]*M,axis=0)[end]/den[:,None]
        integral=np.cumsum((avg*step[:,None])[::-1],axis=0)[::-1][j]
        psi=e[:,None]*(M-avg[j])-r[:,None]*(M*H[:,None]-integral)
        return avg,psi
    M,px=block(A)
    info=A.T@((r*H)[:,None]*A)-M.T@(ne[:,None]*M)
    inv=np.linalg.pinv(info,rcond=1e-8)
    results=[]
    for k in range(0,B.shape[1],16):
        T=B[:,k:k+16]
        N,pz=block(T)
        cross=A.T@((r*H)[:,None]*T)-M.T@(ne[:,None]*N)
        proj=inv@cross
        diag=(r*H)@(T*T)-ne@(N*N)-np.sum(proj*cross,axis=0)
        phi=pz-px@proj
        for i,inf in enumerate(diag):
            per_group=np.bincount(family,weights=phi[:,i])
            val=per_group.sum();sd=np.linalg.norm(per_group)
            if sd<1e-9 or inf<1e-7:
                results.append((np.nan,np.nan,np.nan,inf));continue
            results.append((val/inf,sd/inf,2*norm.sf(abs(val/sd)),inf))
    return np.array(results)

def survival(d,u,innovations,o):
    results=[]
    fields,continuous=continuous_block(d,d.role.eq('fit').to_numpy())
    for layer,(rows,bank) in innovations.items():
        keys=[key for key in bank if key in ('YS','NS','high_raw','high_clean','fixed_raw','fixed_clean')
              or ('_axis' in key and key.startswith(('YS_','NS_','fixed_raw_','fixed_clean_')))]
        if not keys:continue
        labels=[(k,j+1) for k in keys for j in range(bank[k].shape[1])]
        events=d.event.to_numpy()[rows]
        time=d.time.to_numpy()[rows];roles=d.role_code.to_numpy()[rows]
        for start,end in dict.fromkeys([(o.lag,None),(o.lag,o.horizon),(max(o.lag,2.),o.horizon),
                                        (max(o.lag,5.),o.horizon)]):
            if end is not None and start>=end:continue
            test=(roles>=800)&(time>start)
            stop=np.inf if end is None else end
            event=events[test]*(time[test]<=stop)
            i=rows[test]
            meta=dict(scope=layer,landmark=start,end='full' if end is None else end,
                      n=len(i),events=int(event.sum()),person_years=np.sum(np.minimum(time[test],stop)-start))
            if event.sum()<40 or len(i)<120:
                results.append(dict(meta,status='sparse'));continue
            common=np.column_stack([u['c'][i],u['own'][i]])
            adjustments=[('mean',curve(u['mean'][i])),('profile',curve(u['x'][i]))]
            if fields and layer=='joint':
                adjustments.extend([(name+'_values',np.column_stack([v,continuous[i]])) for name,v in adjustments])
            for kind,exposure in adjustments:
                X=np.column_stack([common,exposure])
                meta['clinical_values']=fields if kind.endswith('_values') else ''
                targets=[(key,k) for key,k in labels if key.endswith('_distal')==kind.startswith('mean')]
                if not targets:continue
                Z=np.column_stack([bank[key][test,k-1] for key,k in targets])
                if event.sum()<max(40,2*np.linalg.matrix_rank(X)):
                    results.append(dict(meta,status='few_events_for_covariates',adjust=kind));continue
                try:
                    vals=cox_score(np.minimum(time[test],stop)-start,event,X,Z,d.group.to_numpy()[i])
                except ArithmeticError as exc:
                    results.append(dict(meta,status=str(exc),adjust=kind));continue
                for (key,k),(b,se,p,info) in zip(targets,vals):
                    results.append(dict(meta,adjust=kind,panel=key,component=k,information=info,
                        score_step=b,se=se,p=p,status='ok' if np.isfinite(p) else 'uninformative'))
    return results

def discordant(d,u,store,o):
    """One representative per family, outcome-blind pairing, then case discordance.
    """
    report=[];reruns=[]
    y=d.case.to_numpy();w=d.w.to_numpy()
    for layer,(rows,bank) in store.items():
        code=d.role_code.to_numpy()[rows]
        disc=code<300;orient=(code>=300)&(code<600);test=code>=800
        gt=rows[test];train=rows[orient]
        if min(y[train].sum(),(w[train]>0).sum()-y[train].sum())<30:continue
        x=u['x'][rows];B=np.column_stack([np.ones(len(rows)),u['c'][rows],u['own'][rows],curve(x.mean(1))])
        A=np.column_stack([B,curve(x)])
        Z={}
        nulls={}
        for key in ('YS','NS','YS_blind','fixed_clean','fixed_raw'):
            if key not in bank:continue
            z=bank[key].astype(float)
            resid=standardize(z-B@regress(B,z,disc),disc)
            fit=A@regress(A,resid,disc)
            # A composition-only estimate must not include age, PCs or G at assignment.
            H=curve(x).astype(float);H-=H[disc].mean(0)
            distal=H@regress(H,resid,disc)
            for mode,v in [('observed',resid),('explained',distal),('innovation',resid-fit)]:
                # Same nuisance model for orientation as in the question, fitted separately.
                design=B if mode!='innovation' else A
                yc=y[train];wc=w[train]
                if id(design) not in nulls:nulls[id(design)]=expit(logistic(design,y[rows],w[rows],orient,orient))
                null=nulls[id(design)]
                vector=v[orient].T@(wc*(yc-null))
                Z[key+'_'+mode]=v[test]@(vector/max(1e-9,np.linalg.norm(vector)))
        if not Z:continue
        # Pair seeding never uses outcomes. Only concordance conditions on discordance.
        for repeat in range(o.pair_repeats):
            i,j=pairs(d,u,gt,o.seed+repeat)
            valid=(y[gt[i]]!=y[gt[j]])&(w[gt[i]]*w[gt[j]]>0)
            i,j=i[valid],j[valid]
            if not len(i):continue
            W=w[gt[i]]*w[gt[j]]
            for name,z in Z.items():
                sign=(z[i]-z[j])*(y[gt[i]]-y[gt[j]])
                wins=.5+.5*np.sign(np.where(abs(sign)<1e-9,0.,sign))
                acc=np.average(wins,weights=W)
                reruns.append(dict(scope=layer,marker=name,repeat=repeat+1,pairs=len(i),accuracy=acc))
                if repeat:continue
                row=dict(scope=layer,marker=name,pairs=len(i),ties=int((wins==.5).sum()),accuracy=acc)
                if len(i)<40:row.update(status='sparse')
                else:
                    se=(W*(wins-acc)/W.mean()).std(ddof=1)/np.sqrt(len(W))
                    row.update(status='ok',se=se,lower=acc-1.96*se,upper=acc+1.96*se,
                               p=2*norm.sf(abs(acc-.5)/se) if se>0 else 1.)
                report.append(row)
    return report,reruns

def donor_check(d,u,store,o):
    """Can the molecular neighbourhood identify where a fixed clinical model errs?
    Fits, donors and recipients are drawn from disjoint family partitions.
    """
    code=d.role_code.to_numpy();y=d.case.to_numpy();w=d.w.to_numpy()
    fit=(code>=300)&(code<600)
    if y[fit].sum()<50:return []
    X=np.column_stack([u['c'],u['own'],curve(u['x'])])
    risk=expit(logistic(X,y,w,fit,np.ones(len(d),bool)))
    loss=(y-risk)**2
    ans=[]
    for scope,(rows,panels) in store.items():
        c=code[rows];don=(c>=600)&(c<800)&(w[rows]>0);te=(c>=800)&(w[rows]>0)
        # Keep a single observation per donor family.
        dd=np.flatnonzero(don);dd=dd[~d.group.iloc[rows[dd]].duplicated().to_numpy()]
        tt=np.flatnonzero(te)
        if len(dd)<100 or len(tt)<100 or y[rows[tt]].sum()<30:continue
        eta=np.log(np.maximum(1e-8,risk[rows])/np.maximum(1e-8,1-risk[rows]))
        main=standardize(eta,c<300)[:,None]
        donor=rows[dd];held=rows[tt]
        global_avg=np.average(loss[donor],weights=w[donor])
        errors={}
        for name in ['risk','clinical','YS','NS','YS_blind','fixed_raw','fixed_clean']:
            if name=='risk':features=main
            elif name=='clinical':features=np.column_stack([main,u['x'][rows]/np.sqrt(8)])
            elif name in panels:
                mod=standardize(panels[name],c<300)
                features=np.column_stack([main,mod/np.sqrt(mod.shape[1])])
            else:continue
            tree=cKDTree(features[dd])
            _,nbr=tree.query(features[tt],k=32,workers=min(4,o.cores))
            D=donor[nbr];weight=w[D]
            forecast=((weight*loss[D]).sum(1)+10*global_avg)/(weight.sum(1)+10)
            errors[name]=(loss[held]-forecast)**2
        for key in errors:
            for ref in ('risk','clinical','NS'):
                if key==ref or key=='risk' or ref not in errors:continue
                delta=errors[ref]-errors[key]
                a=np.average(delta,weights=w[held])
                _,se,_=moment(w[held]*(delta-a)/w[held].mean(),d.group.to_numpy()[held])
                ans.append(dict(scope=scope,panel=key,reference=ref,n=len(held),donor_families=len(dd),
                          mean_error=np.average(errors[key],weights=w[held]),improvement=a,se=se[0],
                          p=2*norm.sf(abs(a/se[0])) if se[0]>0 else 1.))
    return ans

def run(d,u,store,innovations,o,out):
    with threadpool_limits(limits=min(3,o.cores)):
        surv=survival(d,u,innovations,o)
        pairs0,rep=discordant(d,u,store,o)
        donor=donor_check(d,u,store,o)
    for key,data in [('cox',surv),('discordant',pairs0),('repeats',rep),('donor',donor)]:
        if data:pd.DataFrame(data).to_csv(out/('course_'+key+'.csv'),index=False)

def continuous_block(d,train):
    """Model variation still present within the four LE8 physiological point scores."""
    cols=[];names=[]
    for k in ('bmi','nonhdl','hba1c_ngsp','sbp','dbp'):
        if k not in d:continue
        a=d[k].to_numpy(dtype=float)
        good=np.isfinite(a)
        if (good&train).sum()<100:continue
        low,mid,high=np.quantile(a[train&good],[.005,.5,.995])
        if high<=low:continue
        x=(np.clip(np.where(good,a,mid),low,high)-low)/(high-low)
        cols.append(curve(x))
        if (~good&train).any():cols.append((~good).astype(float))
        names.append(k)
    return ('|'.join(names),np.column_stack(cols) if cols else np.zeros((len(d),0)))

def ablations(d,u,out,cores):
    """No retained total when omitting a component. Otherwise it would be recoverable.
    These prespecified spline refits never compete for the M4 winner.
    """
    from metrics import auc
    from dynamics import fit_state
    from cohort import SCORES
    from deep import scalar
    test=d.role.eq('test').to_numpy()
    w=d.w.to_numpy()
    y=d.case.to_numpy()[test];wg=w[test];g=d.group.to_numpy()[test]
    common=np.column_stack([u['c'],u['own']])
    rawname,V=continuous_block(d,d.role.eq('fit').to_numpy())
    data=[];base=None
    with threadpool_limits(limits=min(4,cores)):
        for j,key in enumerate(['all']+SCORES+['raw_adjusted']):
            x=u['x'] if key in ('all','raw_adjusted') else np.delete(u['x'],j-1,axis=1)
            C=common if key!='raw_adjusted' else np.column_stack([common,V])
            row=dict(analysis='condition_on_values' if key=='raw_adjusted' else 'drop_and_recompute',
                     omit='none' if key in ('all','raw_adjusted') else key,components=x.shape[1],
                     clinical_values=rawname if key=='raw_adjusted' else '',n=len(y),events=int(y.sum()))
            if key=='raw_adjusted' and not rawname:
                data.append(dict(row,status='missing_measurements'));continue
            try:
                p,q=[fit_state(d,np.column_stack([C,curve(t)]),w) for t in (x.mean(1),x)]
            except ValueError as exc:
                if 'did not converge' not in str(exc) and 'calibration_failed' not in str(exc):raise
                data.append(dict(row,status='fit_failed'));continue
            loss=wg*((y-p)**2-(y-q)**2)
            gain,se,p0=scalar(loss,g)
            if key=='all':base=loss
            row.update(status='ok',auc_mean=auc(y,wg,p),auc_profile=auc(y,wg,q),
                       gain=gain,se=se,p=p0,lower=gain-1.96*se,upper=gain+1.96*se)
            row['delta_auc']=row['auc_profile']-row['auc_mean']
            if base is not None and key!='all':
                delta,se,p1=scalar(base-loss,g)
                row.update(attenuation=delta,attenuation_se=se,attenuation_p=p1,
                           attenuation_low=delta-1.96*se,attenuation_high=delta+1.96*se)
            data.append(row)
    pd.DataFrame(data).to_csv(out/'course_ablation.csv',index=False)
