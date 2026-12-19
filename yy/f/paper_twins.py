"""Risk-standardized dose response to a count of distinct reference families."""
import numpy as np
import pandas as pd

from c1_protocol import stable_hash
from timing_study import compare


def density_gradient(rows,y,w,group,cal,target,seed,reps):
    count=rows.post_count
    complete=rows.post_complete
    gate=count.loc[cal[complete.loc[cal].to_numpy()]]
    if gate.empty:return pd.DataFrame(),pd.DataFrame()
    edges=np.unique(np.quantile(gate,[.25,.5,.75],method="higher"))
    # Keep tied integer counts together. Incomplete measurement has its own group.
    lev=np.searchsorted(edges,count.loc[target],side="left")
    labels=[("≤ "+str(int(edges[0])) if j==0 else
            "> "+str(int(edges[-1])) if j==len(edges) else
            str(int(edges[j-1])+1)+"–"+str(int(edges[j]))) for j in range(len(edges)+1)]
    lev[~complete.loc[target].to_numpy()]=-1
    risk=rows.loc[target,"post_bin"].to_numpy(int)
    weight=w[target];event=y[target];p=rows.loc[target,"molecular_risk"].to_numpy()
    loss=(event-p)**2
    facts=[]; contrasts=[]
    for j in np.unique(lev):
        ix=lev==j; known=ix & (weight>0)
        def mean(value,m):return np.average(value[m],weights=weight[m]) if m.any() else np.nan
        facts.append(dict(level=int(j),count_range="Incomplete" if j<0 else labels[j],eligible=int(ix.sum()),
                          known=int(known.sum()),cases=int(event[known].sum()),coverage=ix.mean(),
                          median_count=np.median(count.loc[target].to_numpy()[ix]),
                          Brier=mean(loss,known),case_Brier=mean(loss,known & (event==1)),
                          noncase_Brier=mean(loss,known & (event==0)),expected_Brier=mean(rows.loc[target,"expected_loss"].to_numpy(),known),
                          observed_risk=mean(event,known),mean_risk=mean(p,known)))
    levels=[r["level"] for r in facts if r["level"]>=0]
    if len(levels)<2:return pd.DataFrame(facts),pd.DataFrame()
    lo,hi=min(levels),max(levels)
    shared=[b for b in np.unique(risk) if all(np.sum((lev==j)&(risk==b)&(weight>0))>=5 for j in (lo,hi))]
    take=np.isin(lev,[lo,hi]) & np.isin(risk,shared) & (weight>0)
    if not take.any():return pd.DataFrame(facts),pd.DataFrame()
    # Pooled stratum weights are fixed. Re-estimate both stratum means in every family draw.
    b=np.searchsorted(shared,risk[take]);k=len(shared)
    target_mass=np.bincount(b,weights=weight[take],minlength=k); target_mass/=target_mass.sum()
    pair=b+k*(lev[take]==hi); base=weight[take];err=loss[take]
    _,g=np.unique(group[target][take],return_inverse=True);nf=g.max()+1
    def est(mult):
        weights=base*mult[g];den=np.bincount(pair,weights=weights,minlength=2*k)
        if any(den<=0):return np.nan
        values=(np.bincount(pair,weights=weights*err,minlength=2*k)/den).reshape(2,k)
        return (values[1]-values[0])@target_mass
    rng=np.random.default_rng(seed);draws=np.array([est(np.bincount(rng.integers(nf,size=nf),minlength=nf)) for _ in range(reps)])
    draws=draws[np.isfinite(draws)]
    ci=np.quantile(draws,[.025,.975]) if len(draws)>=max(20,.8*reps) else [np.nan]*2
    contrasts.append(dict(high=labels[hi],low=labels[lo],risk_strata=k,known_N=int(take.sum()),families=nf,
                 high_cases=int(event[take & (lev==hi)].sum()),low_cases=int(event[take & (lev==lo)].sum()),
                 difference=est(np.ones(nf)),lower=ci[0],upper=ci[1],valid_bootstraps=len(draws)))
    return pd.DataFrame(facts),pd.DataFrame(contrasts)


def individual_models(d,scores,axes,sex,complete,bank,cal,target,y,w,pm,cores,seed,reps):
    from c1_twin_policy import neighbors
    f=np.r_[cal,target];mu=np.average(y[bank],weights=w[bank])
    # Reference outcomes give a local event rate with a 20-effective-family prior.
    _,used,_,_,corr=neighbors(axes,sex,complete,bank,f,w,y-mu,cores,len(f))
    local=np.where(used>0,mu+corr,pm[f]);change=local-pm[f]
    delta=change[:len(cal)]
    den=np.dot(w[cal],delta**2)
    alpha=float(np.clip(np.dot(w[cal]*delta,y[cal]-pm[cal])/den,0,1)) if den else 0.
    scores["neighbor_risk"]=local
    scores["blended_risk"]=np.clip(pm[f]+alpha*change,0,1)
    # Estimate expected Brier excess after molecular-risk stratification.
    # A separate calibration half can shrink this signal exactly to zero.
    radius=scores.post_distance16.to_numpy()
    a=np.column_stack([np.log1p(scores.post_count),np.log1p(scores.post_ESS),
                       np.where(np.isfinite(radius),1/(1+radius),0),scores.post_donor_correction,
                       scores.post_complete.astype(float)])
    training=np.array([stable_hash(g,seed+441)%2==0 for g in d.group.iloc[cal]]) & (w[cal]>0)
    check=~training & (w[cal]>0)
    baseline=scores.risk_only_loss.to_numpy()
    scores["support_expected_loss"]=baseline
    scale=0.; beta=np.zeros(a.shape[1]);mean=np.zeros_like(beta);sd=np.ones_like(beta)
    if min(training.sum(),check.sum())>=20:
        weights=w[cal][training];x=a[:len(cal)][training]
        mean=np.average(x,axis=0,weights=weights);sd=np.sqrt(np.average((x-mean)**2,axis=0,weights=weights));sd[sd<1.e-8]=1.
        z=np.clip((a-mean)/sd,-6,6);x=z[:len(cal)][training]
        residual=(y[cal]-pm[cal])**2-baseline[:len(cal)]
        beta=np.linalg.solve(x.T@(weights[:,None]*x)+np.eye(len(sd))*.1*weights.sum(),x.T@(weights*residual[training]))
        effect=z@beta;v=effect[:len(cal)][check];wc=w[cal][check];den=np.dot(wc,v**2)
        scale=float(np.clip(np.dot(wc*v,residual[check])/den,0,1)) if den else 0.
        scores["support_expected_loss"]=np.clip(baseline+scale*effect,0,1)
    gradient,gradient_ci=density_gradient(scores,y,w,d.group.to_numpy(),cal,target,seed,reps)
    models=[];known=w[target]>0
    if min(np.sum((y[target]==v)&known) for v in (0,1))>=5:
        for name in ("neighbor_risk","blended_risk"):
            rows=compare(y[target][known],w[target][known],d.group.iloc[target[known]],pm[target][known],
                         scores.loc[target[known],name].to_numpy(),reps,"held-out ten-year prediction","molecular model",name,seed)
            models.extend(rows)
    coeff=pd.DataFrame(dict(feature=["log1p family count","log1p effective families","inverse radius","donor loss correction","complete geometry"],
                            coefficient=beta,center=mean,scale=sd,support_shrinkage=scale,neighbor_mix=alpha,donor_prior_event_rate=mu))
    return {"density_gradient":gradient,"density_contrast":gradient_ci,"neighbor_models":pd.DataFrame(models),"support_model":coeff}
