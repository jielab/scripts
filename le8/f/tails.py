"""Fixed and fit-defined tails. No test-driven choice of a cutoff or a matching rule.
All probabilities use the existing horizon and censoring weights. Full-cohort
counts for fixed rules are descriptive only. Never write row IDs or pair IDs.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binomtest, norm
from scipy.special import expit, logit
from metrics import platt
from cohort import SCORES
from predict import logistic, curve

ZERO=[k+'_zero' for k in SCORES]
RAW={'bmi':('bmi',1),'bb_LDL':('nonhdl',1),'sbp':('bp',1),'dbp':('bp',1),'hba1c_ngsp':('hba1c',1),
     'nonhdl':('nonhdl',1),'pa_mins':('pa',-1),'sleep_short':('sleep',-1),'sleep_long':('sleep',1)}
TARGET=ZERO+['any_zero','two_zero','three_zero','BMI_BP_zero','mean_lt50','mean_lt50_highPGS','LE8_p01','LE8_p05']+[k+'_tail01' for k in RAW]+[k+'_tail05' for k in ['bmi','bb_LDL','sbp','dbp','nonhdl','hba1c_ngsp']]
NAN=float('nan')

def focus(key):
    if key in ZERO:return key[:-5]
    if '_tail' in key:return RAW[key.split('_tail')[0]][0]
    return None

def rules(d,u):
    fit=d.role.eq('fit').to_numpy()
    points=d[[k+'.pts' for k in SCORES]].to_numpy(float)
    total=points.sum(axis=1)
    z=u['zero']
    a=np.ones(len(d),bool)
    q=np.quantile(u['own'][fit],.8)
    specs=[('any_zero',a,z>=1,1),('two_zero',a,z>=2,2),('three_zero',a,z>=3,3),
           ('BMI_BP_zero',a,(points[:,4]==0)&(points[:,7]==0),0),('mean_lt50',a,total<400,50),
           ('mean_lt50_highPGS',a,(total<400)&(u['own']>=q),q)]
    specs += [(k+'_zero',a,points[:,j]==0,0) for j,k in enumerate(SCORES)]
    # Preserve all ties. A discrete bottom percentile can flag far more than 1%.
    for level in (1,5):
        for field,v in list(zip(SCORES,points.T))+[('LE8',total/8)]:
            cut=np.quantile(v[fit],level/100)
            specs.append((field+'_p%02d'%level,a,v<=cut,cut))
        for key,(comp,direction) in RAW.items():
            field='sleep_duration' if key.startswith('sleep_') else key
            raw=d[field].to_numpy(float) if field in d else np.full(len(d),NAN)
            valid=np.isfinite(raw)&((raw>=0) if field=='pa_mins' else (raw>0))
            if field=='sleep_duration':valid &= raw<=24
            cut=np.quantile(raw[fit&valid],1-level/100 if direction==1 else level/100) if (fit&valid).sum()>=100 else NAN
            specs.append((key+'_tail%02d'%level,valid&np.isfinite(cut),direction*raw>=direction*cut,cut))
    return {key:(ok,ok&yes,t) for key,ok,yes,t in specs},points,total

def div(a,b):
    return a/b if b>0 else NAN

def summary(y,w,g):
    return dict(n=len(w),events=int(y.sum()),controls=int(((y==0)&(w>0)).sum()),
                censored=int((w==0).sum()),families=len(np.unique(g)))

def supported(y,w,g):
    return (len(y)>=30 and len(np.unique(g))>=20 and
            all(len(np.unique(g[(y==v)&(w>0)]))>=5 for v in [0,1]))

def ratio(x,w):
    den=w.sum()
    if not den:return NAN,np.zeros_like(w,dtype=float)
    r=(x*w).sum()/den
    return r,w*(x-r)/den

def ci(row,key,point,phi,group,ok,prob=False):
    row[key]=point
    if not ok or not np.isfinite(point):return
    psi=np.bincount(group,weights=phi)
    se=np.linalg.norm(psi)
    if not np.isfinite(se) or se<=0:return
    if prob:
        if not 0<point<1:return
        lo,hi=expit(logit(point)+np.array([-1,1])*1.96*se/(point*(1-point)))
    else:
        lo,hi=point-1.96*se,point+1.96*se
    row[key+'_lo']=lo
    row[key+'_hi']=hi
    if key in ('risk_difference','ppv_difference','brier_gain'):
        row['p']=2*norm.sf(abs(point/se))

def rate(y,w,g,h):
    r=summary(y[h],w[h],g[h])
    a,pa=ratio(y,w*h)
    b,pb=ratio(y,w*(~h))
    base,_=ratio(y,w)
    recall,pr=ratio(h,w*y)
    good=supported(y[h],w[h],g[h])
    both=good and supported(y[~h],w[~h],g[~h])
    r.update(status='ok' if both else ('empty' if not h.any() else 'descriptive_sparse'),
             eligible_n=len(y),eligible_events=int(y.sum()),coverage=div(h.sum(),len(y)),
             base_risk=base,lift=div(a,base),other_risk=b,RR=div(a,b),p=NAN,
             specificity=div(w[(~h)&(y==0)].sum(),w[y==0].sum()),
             observed_event_fraction=div(r['events'],r['n']),events_missed=int(y[~h].sum()))
    ci(r,'PPV',a,pa,g,good,True)
    ci(r,'recall',recall,pr,g,good,True)
    ci(r,'risk_difference',a-b,pa-pb,g,both)
    return r

def topk(score,k):
    # Fractional ties represent random selection at the boundary in expectation.
    if not 0<k<len(score):return np.full(len(score),float(k>0))
    level=np.partition(score,len(score)-k)[len(score)-k]
    z=(score>level).astype(float)
    z[score==level]=(k-z.sum())/(score==level).sum()
    return z

def budget(y,w,g,h,s):
    a,pa=ratio(y,w*h)
    b,pb=ratio(y,w*s)
    k=h.sum()
    r=dict(alerts=int(k),N=len(h),PPV_rule=a,PPV_model=b,
           overlap=(s*h).sum(),recall_model=div((y*w*s).sum(),(y*w).sum()),
           recall_rule=div((y*w*h).sum(),(y*w).sum()),p=NAN)
    # Keep the test-set budget fixed. CI conditional on the two realized selections.
    ok=0<k<len(h) and supported(y[h],w[h],g[h]) and supported(y[s>0],w[s>0],g[s>0])
    r['status']='ok' if ok else 'descriptive_sparse'
    ci(r,'ppv_difference',a-b,pa-pb,g,ok)
    for threshold in (.05,.10,.20):
        vec=w*(y-(1-y)*threshold/(1-threshold))
        r['net_per1000_rule_minus_model_at_'+str(round(100*threshold))]=1000*div(np.sum((h-s)*vec),w.sum())
    return r

def pair_indices(arm,ref,keys,age,pgs,g,seed):
    """1:1 coarsened exact matches. No outcomes used or reused families within a comparison."""
    if (arm&ref).any():raise ValueError('Overlapping arms')
    rng=np.random.default_rng(seed)
    if not arm.any() or not ref.any():return np.array([],int),np.array([],int)
    ids=np.zeros(len(g),int)
    valid=arm|ref
    ids[valid]=pd.MultiIndex.from_arrays([v[valid] for v in keys]).factorize()[0]
    pools={}
    for i in np.flatnonzero(ref):pools.setdefault(ids[i],[]).append(i)
    used=set()
    left=[];right=[]
    for i in rng.permutation(np.flatnonzero(arm)):
        if g[i] in used:continue
        c=pools.get(ids[i],[])
        j=min((j for j in c if g[j] not in used and g[j]!=g[i]),
              key=lambda j:abs(age[i]-age[j])/5+abs(pgs[i]-pgs[j]),default=None)
        if j is None:continue
        left.append(i);right.append(j)
        used.update((g[i],g[j]))
    return np.array(left,int),np.array(right,int)

def twins(y,w,g,h,ref,keys,age,pgs,rest,seed):
    l,r=pair_indices(h,ref,keys,age,pgs,g,seed)
    keep=(w[l]>0)&(w[r]>0)
    a=y[l[keep]];b=y[r[keep]]
    only1=int(((a==1)&(b==0)).sum());only0=int(((a==0)&(b==1)).sum())
    v=dict(flagged=int(h.sum()),pool=int(ref.sum()),pairs=len(l),unmatched=int(h.sum()-len(l)),
           retention=div(len(l),h.sum()),known_pairs=len(a),both=int((a*b).sum()),
           flag_only=only1,reference_only=only0,neither=int(((1-a)*(1-b)).sum()),
           exact_p=binomtest(only1,only1+only0).pvalue if only1+only0 else NAN,
           p=NAN,status='no_pairs' if not len(l) else 'descriptive_sparse')
    for name,x in [('age',age),('PGS',pgs),('other7_mean',rest)]:
        if len(l):
            v['mean_abs_gap_'+name]=np.abs(x[l]-x[r]).mean()
            v['diff_'+name]=(x[l]-x[r]).mean()
    u,pu=ratio(y[l],w[l]);z,pz=ratio(y[r],w[r])
    ok=all(supported(y[k],w[k],g[k]) for k in (l,r)) and only1+only0>=10
    v.update(flag_risk=u,reference_risk=z)
    ci(v,'risk_difference',u-z,pu-pz,np.arange(len(l)),ok)
    if ok and np.isfinite(v['p']):v['status']='ok'
    return v

def fit_probs(X,y,w,fit,cal,test):
    if min((y[fit]* (w[fit]>0)).sum(),((1-y[fit])*(w[fit]>0)).sum())<30:return None
    if min((y[cal]*(w[cal]>0)).sum(),((1-y[cal])*(w[cal]>0)).sum())<10:return None
    z=np.zeros(len(y))
    z[cal|test]=logistic(X,y,w,fit,cal|test,C=.05)
    ic,sl=platt(y[cal],w[cal],z[cal])
    if not np.isfinite([ic,sl]).all() or sl<=0:return None
    return expit(ic+sl*np.clip(z,-25,25))

def compare(y,w,g,h,p,q):
    r=summary(y[h],w[h],g[h])
    r.update(status='no_training_support' if p is None or q is None else 'descriptive_sparse',p=NAN)
    if p is None or q is None or not r['n'] or w[h].sum()==0:return r
    y,w,g,p,q=(x[h] for x in [y,w,g,p,q])
    gain,phi=ratio((p-y)**2-(q-y)**2,w)
    ok=supported(y,w,g)
    r.update(observed=ratio(y,w)[0],pred_base=ratio(p,w)[0],pred_new=ratio(q,w)[0],
             Brier_base=ratio((p-y)**2,w)[0],Brier_new=ratio((q-y)**2,w)[0],status='ok' if ok else 'descriptive_sparse')
    ci(r,'brier_gain',gain,phi,g,ok)
    for a in (.05,.10,.20):
        v=(q>=a).astype(float)-(p>=a)
        r['gain_net_per1000_at_'+str(round(100*a))]=1000*ratio(v*(y-(1-y)*a/(1-a)),w)[0]
    return r


def evaluate_tails(d,u,pred,offset,o,out):
    """Tail flags are deterministic. An override is a screen, not a probability of one."""
    from masked import flags,analyze
    from scipy.optimize import minimize
    analyze(d,u,pred,out,o.seed,o.horizon)
    fit=d.role.eq('fit').to_numpy();te=d.role.eq('test').to_numpy()
    y=d.case.to_numpy(float);w=d.w.to_numpy(float)
    G=pd.factorize(d.group[te])[0];y0=y[te];w0=w[te]
    age=d.age.to_numpy()[te];sex=d.sex.to_numpy()[te];pg=u['own'][te]
    total=d[[v+'.pts' for v in SCORES]].sum(axis=1).to_numpy()
    mean_cut=total[fit].mean()/8
    over=total[te]/8>=mean_cut
    keys=[sex,age//5,np.digitize(pg,[-1,0,1]),np.round(total[te],6)]
    allflags={(k,p):(ok,h,meta) for k,p,ok,h,meta in flags(d,fit)}
    data=[];matched=[];summary0=[];budget0=[];repeats=[];within=[];modelinfo=[];contrasts=[]
    for pct in [95,99,0]:
        if pct:
            core=['BMI','LDL','BP']
            raw=[allflags[k,pct] for k in core]
            ok=np.logical_and.reduce([a[0] for a in raw]);H=np.column_stack([a[1] for a in raw])
            ruleset={k:allflags[k,pct] for k in core+['Any_of_3','At_least_2','HbA1c','nonHDL','SBP','DBP']}
        else:
            H=u['x']>=1;ok=np.ones(len(d),bool)
            ruleset={v:(ok,H[:,j],dict(threshold=0)) for j,v in enumerate(SCORES)}
            ruleset.update(any_zero=(ok,H.any(1),{}),two_zero=(ok,H.sum(1)>=2,{}))
        counts=H.sum(1)
        offset_logit=logit(np.clip(offset,.000001,.999999))
        tr=fit&ok&(w>0)&(counts>0)
        # Conditional extra log-odds. Nonnegative coefficient, zero gain allowed.
        Z=np.column_stack([H,counts>=2]).astype(float)
        adjusted=None
        if tr.sum()>=100 and y[tr].sum()>=10:
            A=Z[tr];W=w[tr];Y=y[tr];B=offset_logit[tr]
            def fn(beta):
                z=B+A@beta
                return W@(np.logaddexp(0,z)-Y*z)+5*(beta@beta),A.T@(W*(expit(z)-Y))+10*beta
            fit0=minimize(fn,np.zeros(Z.shape[1]),jac=True,bounds=[(0,None)]*Z.shape[1],method='L-BFGS-B')
            if fit0.success:
                adjusted=expit(offset_logit[te]+Z[te]@fit0.x)
                for k,b in zip((core if pct else SCORES)+['multiple'],fit0.x):
                    modelinfo.append(dict(percentile=pct,component=k,log_odds_penalty=b,n_training_tail=int(tr.sum())))
        for key,(valid,hit,meta) in ruleset.items():
            valid0=valid[te];hit0=hit[te]&valid0
            base=dict(rule=key,percentile=pct,**meta)
            group=G[valid0];a=hit0[valid0]
            if not valid0.any():
                summary0.append(dict(base,status='no_input'));continue
            stats=rate(y0[valid0],w0[valid0],group,a)
            summary0.append(dict(base,**stats))
            if not a.any() or a.all():continue
            comparators={k:pred[k] for k in ['M1','M4']}
            if adjusted is not None and key in ('Any_of_3','At_least_2','any_zero','two_zero'):
                comparators['penalty']=adjusted
            for ref,z in comparators.items():
                sel=topk(z[valid0],a.sum())
                budget0.append(dict(base,reference=ref,**budget(y0[valid0],w0[valid0],group,a,sel)))
            if key in ['SBP','DBP']:continue
            for scope,subset in [('same_total',valid0),('masked',valid0&over)]:
                test=hit0&subset;ref=subset&~hit0
                reps=o.pair_repeats if key in ('Any_of_3','At_least_2','any_zero','two_zero') else 1
                for b in range(reps):
                    L,R=pair_indices(test,ref,keys,age,pg,G,o.seed+b)
                    if b==0:
                        rr=twins(y0,w0,G,test,ref,keys,age,pg,total[te]/8,o.seed)
                        for tag in ['diff_','mean_abs_gap_']:
                            rr[tag+'LE8']=rr.pop(tag+'other7_mean',NAN)
                        p1,f1=ratio(y0[L],w0[L]);p0,f0=ratio(y0[R],w0[R])
                        value=div(p1,p0)
                        ci(rr,'RR',value,(f1/p1-f0/p0)*value if min(p1,p0)>0 else f1*0,np.arange(len(L)),
                           rr['status']=='ok' and min(p1,p0)>0)
                        if rr['status']=='ok' and min(p1,p0)>0:
                            rr['RR_lo'],rr['RR_hi']=value*np.exp(np.array([-1,1])*1.96*np.linalg.norm(f1/p1-f0/p0))
                        rr['effect_gate']=bool(rr['status']=='ok' and rr['risk_difference']>=.10 and np.isfinite(value) and value>=1.5)
                        matched.append(dict(base,scope=scope,LE8_mean_fit=mean_cut,**rr))
                    if reps>1:
                        p1,_=ratio(y0[L],w0[L]);p0,_=ratio(y0[R],w0[R])
                        repeats.append(dict(base,scope=scope,draw=b+1,pairs=len(L),RD=p1-p0,RR=div(p1,p0)))
                    if b or not len(L):continue
                    discord=(y0[L]!=y0[R])&(w0[L]*w0[R]>0)
                    l,r=L[discord],R[discord]
                    if len(l):
                        methods={**pred,'veto':hit0.astype(float)}
                        if adjusted is not None and key not in ('HbA1c','nonHDL') and np.all(ok[te][np.r_[L,R]]):methods['penalty']=adjusted
                        concordance={}
                        # Each discordant pair is one independent unit. Higher is better.
                        pw=w0[l]*w0[r]
                        for name,z in methods.items():
                            result=.5+.5*np.sign((z[l]-z[r])*(y0[l]-y0[r]))
                            concordance[name]=result
                            data.append(dict(base,scope=scope,ranking=name,discordant=len(l),
                                correct=int((result==1).sum()),ties=int((result==.5).sum()),
                                accuracy=np.average(result,weights=pw)))
                        for rule in ('penalty','veto'):
                            if rule not in concordance:continue
                            for comp in ('M1','M4'):
                                diff=concordance[rule]-concordance[comp]
                                gain,phi=ratio(diff,pw)
                                result=dict(base,scope=scope,ranking=rule,reference=comp,discordant=len(l),
                                    better=int((diff>0).sum()),worse=int((diff<0).sum()),same=int((diff==0).sum()),
                                    effective_pairs=pw.sum()**2/(pw@pw),p=NAN)
                                ci(result,'gain',gain,phi,np.arange(len(l)),result['effective_pairs']>=30)
                                if 'gain_lo' in result:
                                    result['p']=2*norm.sf(abs(gain/np.linalg.norm(phi)))
                                contrasts.append(result)
            if key not in ('Any_of_3','At_least_2','any_zero','two_zero'):continue
            m=hit0
            for name,z in list(pred.items())+[('penalty',adjusted)]:
                if z is None:continue
                v=compare(y0,w0,G,m,pred['M4'],z)
                within.append(dict(base,ranking=name,**v))
            within.append(dict(base,ranking='veto',status='constant_in_flagged_set',n=m.sum(),
                               events=int(y0[m].sum()),observed=stats.get('PPV')))
    for k,rows in [('rates',summary0),('matches',matched),('budget',budget0),('ranking',data),('contrasts',contrasts),
                   ('repeats',repeats),('performance',within),('penalties',modelinfo)]:
        if rows:pd.DataFrame(rows).to_csv(out/('tail_'+k+'.csv'),index=False)

def follow_up(d,u,pred,offset,o,out):
    """Post hoc checks motivated by the earlier YGB release. Keep separate from primary tails."""
    from metrics import censoring
    from masked import flags
    from scipy.optimize import minimize_scalar
    tr=d.role.eq('fit').to_numpy()
    te=d.role.eq('test').to_numpy()
    point=d[[v+'.pts' for v in SCORES]].to_numpy()
    age=d.age.to_numpy()[te]; sex=d.sex.to_numpy()[te];pg=u['own'][te]
    g=pd.factorize(d.group[te])[0];y=d.case.to_numpy(float)[te]
    total=np.round(point[te].sum(1),6)
    keys=[sex,age//5,np.digitize(pg,[-1,0,1])]
    tests=[]; comparisons=[]; budgets=[]
    rules=[('SBP',p,ok,h,meta['threshold']) for k,p,ok,h,meta in flags(d,tr) if k=='SBP']
    zero=point[:,[4,7]]==0
    rules.append(('BMI_BP_both_zero',0,zero.all(1)|~zero.any(1),zero.all(1),0))
    for rule,pct,ok,hit,cut in rules:
        if not ok[tr].any() or not hit[tr].any():continue
        base=dict(rule=rule,percentile=pct,threshold=cut,post_hoc=True)
        # Can a flag, or a continuous excess above the same cut, improve M4?
        w=d.w.to_numpy(float);z=logit(np.clip(offset,1e-7,1-1e-7))
        fit=tr&hit&ok&(w>0); m=hit[te]&ok[te]
        if m.any() and fit.sum()>=100 and d.case.to_numpy()[fit].sum()>=10:
            terms={'binary_increment':hit.astype(float)}
            if rule=='SBP':
                terms['continuous_excess']=np.maximum(d.sbp.to_numpy()-cut,0)/10.
            choices={'M4':pred['M4']}
            for term,x in terms.items():
                def objective(b):
                    a=z[fit]+b*x[fit]
                    return w[fit]@(np.logaddexp(0,a)-a*d.case.to_numpy()[fit])+5*b*b
                opt=minimize_scalar(objective,method='bounded',bounds=(0.,10.))
                if not opt.success:continue
                b=opt.x if objective(opt.x)<objective(0) else 0.
                pr=expit(z[te]+b*x[te])
                choices[term]=pr
                comparisons.append(dict(base,term=term,coefficient=b,**compare(y,w[te],g,m,pred['M4'],pr)))
            for name,score in choices.items():
                v=ok[te];selection=topk(score[v],int(m.sum()))
                budgets.append(dict(base,competitor=name,**budget(y[v],w[te][v],g[v],m[v],selection)))
        # Rebuild pairs among survivors and refit the censoring distribution after a landmark.
        for lag in [o.lag]+([2.] if o.lag<2<o.horizon else []):
            at=d.time.to_numpy()>lag
            if not (at&tr).any():continue
            ww=np.zeros(len(d))
            ww[at]=censoring(d.loc[at],o.horizon)
            arm=(hit&at&ok)[te];ref=(~hit&at&ok)[te]
            schemes={'same_total':[total]}
            if rule=='SBP':
                other=[point[te,i] for i in range(8) if i!=7]
                schemes.update(same_total_same_BP_score=[total,point[te,7]],
                               same_other_seven=other,identical_eight_scores=other+[point[te,7]])
            for tag,extra in schemes.items():
                a=twins(y,ww[te],g,arm,ref,keys+extra,age,pg,total/8,o.seed)
                for prefix in ('mean_abs_gap_','diff_'):a[prefix+'LE8']=a.pop(prefix+'other7_mean',NAN)
                a['RR']=div(a['flag_risk'],a['reference_risk'])
                tests.append(dict(base,match=tag,start_year=lag,end_year=o.horizon,**a))
    for name,rows in [('followup',tests),('followup_penalty',comparisons),('followup_budget',budgets)]:
        if rows:pd.DataFrame(rows).to_csv(out/('tail_'+name+'.csv'),index=False)
