"""Family-held-out evaluation of training exclusions, error stratification and assay allocation.

Fit families train two risk models. One person per reference family supplies geometry
and honest, paired model losses. A third set of families determines shrinkage and
deployment thresholds. Test outcomes enter only evaluation of frozen predictions.
"""

# C1 twin policy
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from sklearn.exceptions import ConvergenceWarning

from c1_protocol import stable_hash
from timing_study import compare, fitted, frozen_scale

BEHAVIORS = ("diet.pts", "pa.pts", "smoke.pts", "sleep.pts")
NEIGHBORS = 64
PRIOR = 20.
BUDGETS = (.25, .50, .75)


def neighbors(axes, sex, valid, bank, query, w, signal, cores, density_only_from):
    """Count all families inside the calipers and average up to 64 known donor residuals.
    One coordinate unit is one caliper. Censored families count toward density only.
    """
    count = np.zeros(len(query), int)
    donors = np.zeros(len(query), int)
    effective = np.zeros(len(query))
    correction = np.zeros(len(query))
    distance = np.full(len(query), np.nan)
    for code in (0, 1):
        ref = bank[valid[bank] & (sex[bank] == code)]
        target = np.flatnonzero(valid[query] & (sex[query] == code))
        if not len(ref) or not len(target):
            continue
        tree = cKDTree(axes[ref])
        k = min(NEIGHBORS, len(ref))
        for start in range(0, len(target), 2048):
            at = target[start:start+2048]
            # Training outlier comparisons need only the 16th-family distance.
            only_radius = at[at >= density_only_from]
            if len(only_radius) and k >= 16:
                distance[only_radius] = tree.query(axes[query[only_radius]],k=16,p=np.inf,workers=cores)[0][:,-1]
            at = at[at < density_only_from]
            if not len(at):
                continue
            z = axes[query[at]]
            count[at] = tree.query_ball_point(z, 1., p=np.inf, workers=cores, return_length=True)
            dist, j = tree.query(z, k=np.arange(1, k+1), p=np.inf, workers=cores)
            if k >= 16:
                distance[at] = dist[:, 15]
            ids = ref[j]
            weights = w[ids] * (dist <= 1.)
            mass = weights.sum(axis=1)
            ss = np.square(weights).sum(axis=1)
            ess = np.divide(mass**2, ss, out=np.zeros(len(at)), where=ss > 0)
            mean = np.divide((weights*signal[ids]).sum(axis=1), mass,
                             out=np.zeros(len(at)), where=mass > 0)
            correction[at] = ess/(ess+PRIOR)*mean
            donors[at] = (weights > 0).sum(axis=1)
            effective[at] = ess
    return count, donors, effective, distance, correction


def clinical_counts(axes, sex, bank, query, cores):
    """Clinical-only ablation using exactly the same reference families as the omics rule."""
    count = np.zeros(len(query),int)
    for code in (0,1):
        ids = bank[sex[bank]==code]
        at = np.flatnonzero(sex[query]==code)
        if len(ids) and len(at):
            tree=cKDTree(axes[ids])
            for start in range(0,len(at),4096):
                loc=at[start:start+4096]
                count[loc]=tree.query_ball_point(axes[query[loc]],1.,p=np.inf,return_length=True,workers=cores)
    return count


def risk_reference(risk, bank, w, values):
    edges = np.unique(np.quantile(risk[bank], np.arange(1, 10)/10))
    bins = np.searchsorted(edges, risk, side="right")
    n = len(edges)+1
    mass = np.bincount(bins[bank], weights=w[bank], minlength=n)
    sums = np.bincount(bins[bank], weights=w[bank]*values[bank], minlength=n)
    prior = np.average(values[bank], weights=w[bank])
    mean = (sums+PRIOR*prior)/(mass+PRIOR)
    return bins, mean[bins]


def top_budget(score, tie, coverage, strata=None):
    """Identical subgroup quotas in each stratum, including ties and censored people."""
    strata = np.zeros(len(score), int) if strata is None else strata
    take = np.zeros(len(score), bool)
    for level in np.unique(strata):
        ids = np.flatnonzero(strata == level)
        order = np.lexsort((tie[ids], -score[ids]))
        take[ids[order[:int(np.floor(coverage*len(ids)))]]] = True
    return take


def family_losses(y, w, groups, p, keep, q, reference, reps, seed):
    """Compare two fixed policies, including overlapping or identical selections."""
    _, fam = np.unique(groups, return_inverse=True)
    nf = int(fam.max()+1)
    def blocks(pred, mask):
        prob = np.clip(np.asarray(pred, float), 1e-8, 1-1e-8)
        loss = (pred-y)**2
        weight = w*mask
        def sums(a):
            return np.bincount(fam, weights=a, minlength=nf)
        return np.column_stack([sums(weight), sums(weight*loss),
            sums(weight*np.where(y == 1, -np.log(prob), -np.log1p(-prob))),
            sums(weight*y), sums(weight*y*loss), sums(weight*(1-y)*loss)])
    block = np.column_stack([blocks(p, keep), blocks(q, reference)])
    block = block[(block[:,0]+block[:,6]) > 0]
    def values(v):
        total, squared, logloss, cases, case_loss, control_loss = v
        den = np.asarray([total,total,cases,total-cases])
        return np.divide([squared,logloss,case_loss,control_loss], den,
                         out=np.full(4,np.nan), where=den>0)
    a,b = block.sum(axis=0).reshape(2,6)
    av,bv = values(a),values(b)
    rng = np.random.default_rng(seed)
    draws = np.full((reps,4), np.nan)
    if len(block)>1:
        for j in range(reps):
            freq = np.bincount(rng.integers(len(block),size=len(block)),minlength=len(block))
            a,b = (np.einsum("i,ij->j",freq,block)).reshape(2,6)
            draws[j] = values(a)-values(b)
    result = []
    for j,metric in enumerate(("Brier","LogLoss","case_Brier","control_Brier")):
        good = draws[:,j][np.isfinite(draws[:,j])]
        lo,hi = np.quantile(good,[.025,.975]) if len(good)>=max(20,.8*reps) else (np.nan,np.nan)
        result.append(dict(metric=metric, value=av[j], reference_value=bv[j],
                           difference=av[j]-bv[j], lower=lo, upper=hi, valid_bootstraps=len(good)))
    return result


def evaluate_policies(rows, y, w, groups, reps, seed):
    tie = rows.tie.to_numpy()
    pc, pm = rows.clinical_risk.to_numpy(), rows.molecular_risk.to_numpy()
    all_rows = np.ones(len(rows), bool)
    out = []
    def record(task, label, control, budget, p, a, q, b, selected, compared, standardization):
        known = w>0
        info = dict(task=task, policy=label, comparator=control, budget=budget,
                    standardization=standardization, eligible_N=len(rows), known_N=int(known.sum()),
                    cases=int(y[known].sum()), selected_N=int(selected.sum()),
                    selected_known_N=int((selected & known).sum()), selected_cases=int(y[selected & known].sum()),
                    reference_selected_N=int(compared.sum()), reference_cases=int(y[compared & known].sum()),
                    overlap_N=int((selected & compared).sum()))
        out.extend(dict(info, **r) for r in family_losses(y,w,groups,p,a,q,b,reps,seed))
    for budget in BUDGETS:
        # Post-assay: hold predicted molecular-risk composition constant. Everyone has a risk.
        bins = rows.post_bin.to_numpy()
        control = top_budget(-rows.risk_only_loss.to_numpy(),tie,budget,bins)
        random = top_budget(np.zeros(len(pm)),tie,budget,bins)
        for name,score in (("family_count",rows.post_count), ("local_expected_loss",-rows.expected_loss),("support_expected_loss",-rows.support_expected_loss)):
            # Missing coordinates fall back to risk-only for expected loss; report count=0 for unsupported.
            sel = top_budget(np.asarray(score),tie,budget,bins)
            for cname,ref in (("risk_only",control),("random_within_risk",random)):
                record("post_assay_error",name,cname,budget,pm,sel,pm,ref,sel,ref,"molecular-risk decile quotas")
        # Both count scores use identical, fully measured reference and test families/people.
        complete=np.flatnonzero(rows.post_complete.to_numpy())
        if len(complete):
            local_strata=bins[complete]
            sel,ref=np.zeros(len(rows),bool),np.zeros(len(rows),bool)
            sel[complete]=top_budget(rows.post_count.to_numpy()[complete],tie[complete],budget,local_strata)
            ref[complete]=top_budget(rows.clinical_count_same_bank.to_numpy()[complete],tie[complete],budget,local_strata)
            record("post_assay_geometry","clinical_LE8_omics_count","clinical_LE8_count",budget,
                   pm,sel,pm,ref,sel,ref,"complete coordinates, molecular-risk decile quotas")
            for row in out[-4:]:
                row.update(eligible_N=len(complete),known_N=int((w[complete]>0).sum()),
                           cases=int(y[complete][w[complete]>0].sum()))
        # Pre-assay: who should receive the molecular model at a fixed assay budget?
        sel = top_budget(rows.expected_gain.to_numpy(),tie,budget)
        for cname,ref in (("highest_clinical_risk",top_budget(pc,tie,budget)),
                          ("risk_bin_gain",top_budget(rows.risk_bin_gain.to_numpy(),tie,budget)),
                          ("random",top_budget(np.zeros(len(pc)),tie,budget))):
            record("pre_assay_allocation","local_expected_gain",cname,budget,
                   np.where(sel,pm,pc),all_rows,np.where(ref,pm,pc),all_rows,sel,ref,"all eligible")
    record("assay_benchmark","omics_for_all","clinical_for_all",1.,
           pm,all_rows,pc,all_rows,all_rows,np.zeros(len(rows),bool),"all eligible")
    return pd.DataFrame(out)


def twin_policy(d, clin_x, full_x, geo, sex, valid, ref, gate, fit, test, broad, y, w,
                folder, cores, seed, reps, n_assay_axes):
    """Primary policy comparison uses 50% coverage; 25% and 75% describe sensitivity."""
    def skip(reason):
        return {"policy_status": pd.DataFrame([dict(status=reason)])}
    if any(c not in d for c in BEHAVIORS):
        return skip("missing baseline LE8 behavior columns")
    beh = d[list(BEHAVIORS)].apply(pd.to_numeric,errors="coerce").to_numpy(float)
    beh[(beh<0)|(beh>100)] = np.nan
    build = fit & broad & (w>0)
    bank = ref[broad[ref]]
    gate_ids = np.flatnonzero(gate & broad)
    gate_family = d.group.iloc[gate_ids]
    tune_flag = gate_family.map({g: stable_hash(g,seed+6571)%2==0 for g in gate_family.unique()}).to_numpy()
    tune = gate_ids[tune_flag & (w[gate_ids]>0)]
    cal = gate_ids[~tune_flag]
    target = np.flatnonzero(test & broad)
    def enough(ids):
        return min(np.sum((w[ids]>0)&(y[ids]==c)) for c in (0,1))>=10
    if not len(target) or not all(enough(ids) for ids in (build,bank,tune,cal)):
        return skip("insufficient fitting, donor or calibration events/controls")
    if n_assay_axes < 1 or n_assay_axes >= geo.shape[1]:
        return skip("insufficient molecular matching axes")
    z,kept = frozen_scale(beh,build)
    if len(kept)!=len(BEHAVIORS):
        return skip("insufficient variation in baseline LE8 behaviors")
    xclin = np.column_stack([clin_x,z])
    xfull = np.column_stack([full_x,z])
    all_rows = np.arange(len(d))
    try:
        pc = fitted(xclin,build,y,w,all_rows).astype(float)
    except ConvergenceWarning:
        return skip("policy risk model did not converge")

    # Independent development families select regularization and the molecular increment.
    # Weight zero returns the clinical predictor exactly. The reference bank and test stay closed.
    candidates = []
    best = np.inf
    pm = pc.copy()
    scale, mix = 100., 0.
    for strength in (1.,10.,100.):
        try:
            raw = fitted(xfull,build,y,w,all_rows,penalty_scale=strength).astype(float)
        except ConvergenceWarning:
            candidates.append(dict(penalty_scale=strength,status="nonconvergence"))
            continue
        change = raw[tune]-pc[tune]
        denom = np.dot(w[tune],change**2)
        weight = np.clip(np.dot(w[tune]*change,y[tune]-pc[tune])/denom,0.,1.) if denom>0 else 0.
        loss = np.average((pc[tune]+weight*change-y[tune])**2,weights=w[tune])
        candidates.append(dict(penalty_scale=strength,molecular_weight=weight,tune_Brier=loss,
                               tune_known_N=len(tune),tune_cases=int(y[tune].sum()),status="estimated"))
        if loss < best:
            best,scale,mix = loss,strength,weight
            pm = pc+mix*(raw-pc)
    if not np.isfinite(best):
        return skip("no converged molecular risk candidate")
    for row in candidates:
        row["selected"] = row["status"]=="estimated" and row["penalty_scale"]==scale
    # Distances use fixed age and biomarker calipers and 35-point behavior calipers.
    # The pre-assay policy can be scored without the person's molecular measurements.
    pre_geo = np.column_stack([geo[:,:-n_assay_axes],beh/35.])
    post_geo = np.column_stack([pre_geo,geo[:,-n_assay_axes:]])
    pre_valid = np.isfinite(pre_geo).all(axis=1) & np.isfinite(sex)
    post_valid = pre_valid & valid
    tie = np.fromiter((stable_hash(i,seed+5309) for i in d.eid),dtype=np.uint64,count=len(d))
    future = np.r_[cal,target]
    scores = pd.DataFrame(index=future)
    scores["tie"],scores["clinical_risk"],scores["molecular_risk"] = tie[future],pc[future],pm[future]
    scores["pre_complete"],scores["post_complete"] = pre_valid[future],post_valid[future]
    fits = []
    # Only donor outcomes generate reference losses. Calibration outcomes choose one bounded shrinkage.
    for label,risk,axes,complete in (("pre",pc,pre_geo,pre_valid),("post",pm,post_geo,post_valid)):
        obs = np.zeros(len(d))
        known_bank = bank[w[bank]>0]
        kk = np.r_[known_bank,cal[w[cal]>0]]
        mol_loss = (pm[kk]-y[kk])**2
        obs[kk] = (pc[kk]-y[kk])**2-mol_loss if label=="pre" else mol_loss-pm[kk]*(1-pm[kk])
        bins,base = risk_reference(risk,bank,w,obs)
        query = future if label=="pre" else np.r_[future,np.flatnonzero(build & complete)]
        cnt,n,ess,radius,corr = neighbors(axes,sex,complete,bank,query,w,obs-base,cores,len(future))
        k = len(future)
        if label=="post":
            training_ids = query[k:]
            training_radius = radius[k:]
        cnt,n,ess,corr = cnt[:k],n[:k],ess[:k],corr[:k]
        v = w[cal]>0
        resid = obs[cal][v]-base[cal][v]
        local = corr[:len(cal)][v]
        denom = np.dot(w[cal][v],local**2)
        alpha = np.clip(np.dot(w[cal][v]*local,resid)/denom,0,1) if denom>0 else 0.
        predicted = base[future]+alpha*corr
        scores[label+"_bin"] = bins[future]
        scores[label+"_alpha"] = alpha
        scores[label+"_donor_correction"] = corr
        scores[label+"_distance16"] = radius[:k]
        scores[label+"_count"],scores[label+"_used"],scores[label+"_ESS"] = cnt,n,ess
        if label=="pre":
            scores["risk_bin_gain"] = base[future]
            scores["expected_gain"] = predicted
        else:
            scores["risk_only_loss"] = np.clip(pm[future]*(1-pm[future])+base[future],0,1)
            scores["expected_loss"] = np.clip(pm[future]*(1-pm[future])+predicted,0,1)
        fits.append(dict(task=label,shrinkage=alpha,build_N=int(build.sum()),bank_N=len(bank),
                         bank_cases=int(y[known_bank].sum()),bank_complete=int(complete[bank].sum()),
                         calibration_N=len(cal),calibration_known_N=int(v.sum()),test_N=len(target),
                         test_complete=int(complete[target].sum()),test_with_donor=int((n[len(cal):]>0).sum()),
                         test_median_families=float(np.median(cnt[len(cal):])),status="estimated"))
    common=target[post_valid[target]]
    scores["clinical_count_same_bank"]=np.nan
    if len(common):
        shared=bank[post_valid[bank]]
        scores.loc[common,"clinical_count_same_bank"]=clinical_counts(pre_geo,sex,shared,common,cores)
    individual=individual_models(d,scores,post_geo,sex,post_valid,bank,cal,target,y,w,pm,cores,seed,reps)
    # Free-standing thresholds for a single future person. Batch quota tests are reported separately.
    limits=[]
    for column,ascending in (("expected_gain",False),("expected_loss",True),("support_expected_loss",True),("risk_only_loss",True),("post_count",False)):
        for budget in BUDGETS:
            development=scores.loc[cal,column].to_numpy()
            key=development if ascending else -development
            ranked=np.lexsort((tie[cal],key))
            k=int(np.floor(len(cal)*budget))
            if k==0:continue
            boundary=ranked[k-1]
            threshold=key[boundary]
            test_key=scores.loc[target,column].to_numpy()
            if not ascending:test_key=-test_key
            passed=(test_key<threshold)|((test_key==threshold)&(tie[target]<=tie[cal[boundary]]))
            scores.loc[target,column+"_accept_"+str(int(100*budget))]=passed
            known = passed & (w[target]>0)
            people = target[known]
            routed = np.where(passed,pm[target],pc[target]) if column=="expected_gain" else pm[target]
            evaluated = (w[target]>0) if column=="expected_gain" else known
            def error(mask):
                return np.average((routed[mask]-y[target][mask])**2,weights=w[target][mask]) if mask.any() else np.nan
            limits.append(dict(accepted_known_N=len(people),accepted_cases=int(y[people].sum()),
                               evaluation_population="all" if column=="expected_gain" else "accepted",
                               observed_Brier=error(evaluated),case_Brier=error(evaluated & (y[target]==1)),
                               control_Brier=error(evaluated & (y[target]==0)),score=column,target_coverage=budget,cutoff=float(development[boundary]),
                               tie_cut=str(tie[cal[boundary]]),test_coverage=passed.mean(),test_accepted=int(passed.sum())))
    scores.loc[target].assign(eid=d.eid.to_numpy()[target]).to_csv(
        folder/"policy.tsv.gz",sep="\t",index=False,compression="gzip",float_format="%.17g")
    val = evaluate_policies(scores.loc[target],y[target],w[target],d.group.to_numpy()[target],reps,seed)

    # Independently fit the outlier, size-matched random, and first-year exclusions.
    known = target[w[target]>0]
    result = []
    trim = training_ids[np.isfinite(training_radius)]
    k = len(trim)//20
    arms = {}
    if k:
        radius = training_radius[np.isfinite(training_radius)]
        order = np.lexsort((tie[trim],-radius))
        arms["sparse_5pct"] = trim[order[:k]]
        arms["random_same_N"] = trim[np.argsort(tie[trim],kind="stable")[:k]]
    early = d.icd_state.eq("incident").to_numpy() & d.icd_days.between(1,365).to_numpy()
    if (build & early).any():
        arms["omit_ICD_days_1_365"] = np.flatnonzero(build & early)
    labels = {"full":pm[known]}
    ntrain = {"full":int(build.sum())}
    ecount = {"full":int(y[build].sum())}
    for tag,drop in arms.items():
        mask=build.copy(); mask[drop]=False
        if not enough(mask) or not len(known):continue
        try:
            baseline=fitted(xclin,mask,y,w,known).astype(float)
            molecular=fitted(xfull,mask,y,w,known,penalty_scale=scale) if mix>0 else baseline
            labels[tag]=baseline+mix*(molecular-baseline)
        except ConvergenceWarning:
            fits.append(dict(task=tag,status="pruned model did not converge"));continue
        ntrain[tag],ecount[tag]=int(mask.sum()),int(y[mask].sum())
    for tag,ref_name in (("sparse_5pct","full"),("sparse_5pct","random_same_N"),("omit_ICD_days_1_365","full")):
        if tag not in labels or ref_name not in labels:continue
        sets={"all_at_risk":np.ones(len(known),bool)}
        if tag=="omit_ICD_days_1_365":
            sets["event_free_at_day365"]=d.icd_t2e.to_numpy()[known]>(365/365.25)
        for name,use in sets.items():
            ids=known[use]
            if min(np.sum(y[ids]==c) for c in (0,1))<5:continue
            res=compare(y[ids],w[ids],d.group.to_numpy()[ids],labels[ref_name][use],labels[tag][use],
                        reps,"training_exclusion",ref_name,tag,seed=seed)
            result.extend(dict(row,test_set=name,train_N=ntrain[tag],reference_train_N=ntrain[ref_name],
                               train_cases=ecount[tag],reference_train_cases=ecount[ref_name],
                               full_train_N=ntrain["full"],removed_N=ntrain["full"]-ntrain[tag],
                               complete_with_radius=len(trim)) for row in res)
    return {**individual,"policy_tuning":pd.DataFrame(candidates),"policy_status":pd.DataFrame(fits),"policy_thresholds":pd.DataFrame(limits),
            "policy_value":val,"policy_pruning":pd.DataFrame(result)}


# Risk-standardized dose response to a count of distinct reference families.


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
