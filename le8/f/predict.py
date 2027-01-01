"""Distal risk models. This module has no molecular data input."""

# Predict
from itertools import combinations
import json
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from metrics import auc, fmt, platt, standardize
from cohort import SCORES


def joined(*xs):
    return np.column_stack(xs).astype(np.float32, copy=False)


def curve(x):
    # Basis expansions retain continuous inputs and allow changes in slope.
    return joined(x, *[np.maximum(x - k, 0) for k in (0.2, 0.5, 0.8)])


def raw_fields(d, fit, cols):
    out = {}
    for k in cols:
        if k not in d:
            continue
        a = d[k].to_numpy(float)
        good = np.isfinite(a)
        if good[fit].sum() < 50 or np.std(a[good & fit]) <= 1e-10:
            continue
        out[k] = np.where(good, a, np.median(a[good & fit]))
        if not good[fit].all():
            out[k + "_missing"] = (~good).astype(float)
    return out


def derive(d, basic, scores, pgs, y):
    fit = d.role.eq("fit").to_numpy()
    basicx = d[basic].to_numpy(float)
    c = standardize(basicx, fit)
    c = joined(c, np.maximum(c[:, 0], 0), c[:, 0] ** 2, c[:, 0] * c[:, 1])
    x = 1.0 - d[scores].to_numpy(float) / 100.0
    g = standardize(d[pgs].to_numpy(float), fit)
    if np.any(np.std(g[fit], axis=0) < 1e-8):
        raise ValueError("PGS has no training variation")
    own = g[:, pgs.index(y + ".pgs")]
    alc = raw_fields(d, fit, ["alcohol_now", "alcohol_former", "alcohol_missing", "alcohol_dose"])
    a = np.column_stack(list(alc.values())) if alc else np.empty((len(d), 0))
    a = standardize(a, fit) if a.shape[1] else a
    main = joined(x, g, a)
    z = standardize(main, fit).astype("float32")
    names = SCORES + pgs + list(alc)
    labels = []
    paircols = []
    for j, k in combinations(range(len(names)), 2):
        if k < 8:
            kind = "LE8_by_LE8"
        elif k < 8 + len(pgs):
            kind = "LE8_by_PGS" if j < 8 else "PGS_by_PGS"
        elif j == 3 and names[k] in ("alcohol_now", "alcohol_former", "alcohol_dose"):
            kind = "sleep_by_alcohol"
        else:
            continue
        val = z[:, j] * z[:, k]
        if np.std(val[fit]) < 1e-7:
            continue
        labels.append((kind, names[j], names[k]))
        paircols.append(val)
    if not paircols:
        raise ValueError("No estimable product term. Check component variation")
    pairs = joined(*paircols)
    principal = joined(
        curve(x), g, np.maximum(g, 0), np.maximum(-g - 1.0, 0), np.maximum(g - 1.0, 0), a
    )
    raw = raw_fields(d, fit, ["bmi", "sbp", "hba1c_ngsp", "nonhdl"])
    raw_array = joined(*raw.values()) if raw else np.empty((len(d), 0))
    richer = raw_fields(d, fit, ["sleep_duration", "pa_mins", "dbp"])
    rich = joined(raw_array, *richer.values()) if richer else raw_array
    # Derived features use badness = 1 - health score / 100.
    worst = x.max(1)
    mean = x.mean(1)
    zero = (x == 1.0).sum(1)
    poor = (x >= 0.8).sum(1)
    stats = joined(
        worst,
        np.partition(x, 6, axis=1)[:, 6],
        zero,
        poor,
        (zero >= 1),
        (zero >= 2),
        np.std(x, axis=1),
        np.square(x).mean(1),
        np.maximum(x - 0.8, 0).sum(1),
        x[:, 4] * x[:, 7],
    )
    return dict(
        c=c,
        basic_names=basic,
        rich=rich,
        rich_names=list(raw) + list(richer),
        x=x,
        g=g,
        own=own,
        mean=mean,
        zero=zero,
        poor=poor,
        worst=worst,
        stats=stats,
        a=a,
        alc=list(alc),
        labels=labels,
        pairs=pairs,
        principal=principal,
        z=z,
        names=names,
    )


def logistic(x, y, w, train, evaluate, C=0.1):
    mu = x[train].mean(0, dtype=float)
    sd = x[train].std(0, dtype=float)
    sd = np.where(sd > 1e-8, sd, 1.0)
    model = LogisticRegression(C=C, solver="lbfgs", max_iter=1500, tol=1e-7)
    model.fit((x[train] - mu) / sd, y[train], sample_weight=w[train])
    if model.n_iter_.max() >= 1500:
        # Retry the same penalty at a less stringent tolerance on a collinear null.
        model.set_params(tol=1e-6,max_iter=3000,warm_start=True)
        model.fit((x[train]-mu)/sd,y[train],sample_weight=w[train])
        if model.n_iter_.max()>=3000:
            raise ValueError("Logistic regression did not converge")
    return model.decision_function((x[evaluate] - mu) / sd)


# Four fixed designs. Only shrinkage, never the identity of the model, is tuned.
from sklearn.linear_model import Ridge
from scipy.stats import norm
from sklearn.metrics import roc_curve
from metrics import baseline_row, ranks, score
from threadpoolctl import threadpool_limits

LABELS={'M1':'Mean + C','M2':'Mean + C + PGS','M3':'Profile + C','M4':'Profile + C + PGS'}
CONTRASTS=[('M3','M1'),('M4','M2'),('M2','M1'),('M4','M3')]

def features(c,x,names,g=None,profile=True,cn=None):
    """Covariates and the PGS main effect are identical across the paired contrasts."""
    cols=[c]
    labels=list(cn or ['C'+str(i) for i in range(c.shape[1])])
    if g is not None:
        cols.append(g);labels.append('PGS')
    if profile:
        cols.append(curve(x))
        labels.extend(k+s for s in ('','_above_0.2','_above_0.5','_above_0.8') for k in names)
        for i,j in combinations(range(x.shape[1]),2):
            cols.append(x[:,i]*x[:,j]);labels.append(names[i]+'*'+names[j])
        if g is not None:
            for i,k in enumerate(names):
                cols.append(g*x[:,i]);labels.append(k+'*PGS')
            if 'smoke' in names and 'bmi' in names:
                cols.append(g*x[:,names.index('smoke')]*x[:,names.index('bmi')]);labels.append('smoke*bmi*PGS')
    else:
        cols.append(x.mean(1));labels.append('LE8_mean_deficit')
    X=np.column_stack(cols)
    assert len(labels)==X.shape[1]
    return X,labels

def fit_risk(d,X,continuous=False,grid=(.001,.01,.1)):
    """Select L2 strength on tuning families, calibrate only on calibration families."""
    fit,tune,cal=[d.role.eq(k).to_numpy() for k in ('fit','tune','calibrate')]
    y=d['target' if continuous else 'case'].to_numpy(float)
    w=np.ones(len(d)) if continuous else d.w.to_numpy(float)
    fit &= w>0
    mean=X[fit].mean(0,dtype=float);sd=X[fit].std(0,dtype=float)
    sd[sd<1e-7]=1.
    X=(X-mean)/sd
    train=np.ascontiguousarray(X[fit])
    trials=[]
    for k in grid:
        model=Ridge(alpha=1/k) if continuous else LogisticRegression(C=k,max_iter=1200,tol=1e-7)
        model.fit(train,y[fit],sample_weight=w[fit])
        if not continuous and model.n_iter_[0]>=model.max_iter:continue
        b=model.coef_.ravel()
        z=X@b+float(np.ravel(model.intercept_)[0])
        loss=np.average((y[tune]-(z[tune] if continuous else expit(z[tune])))**2,weights=w[tune])
        trials.append((loss,k,z,b,float(np.ravel(model.intercept_)[0])))
    if not trials:raise ValueError('no converged regularization fit')
    loss,k,z,b,intercept=min(trials,key=lambda v:v[0])
    a,s=(0.,1.) if continuous else platt(y[cal],w[cal],z[cal])
    ok=np.isfinite([a,s]).all() and s>0
    if not ok:a,s=0.,1.
    pred=z if continuous else expit(a+s*np.clip(z,-25,25))
    params=dict(chosen_C=k,tune_MSE=loss,cal_offset=a,cal_scale=s,intercept=intercept,
                calibration='continuous' if continuous else ('fitted' if ok else 'identity_fallback'))
    return pred,params,(mean,sd,b)

def paired(d,models,contrasts,nboot,seed,continuous=False):
    """Cluster bootstrap with identical resamples. Fitted models and censoring held fixed."""
    from sklearn.metrics import average_precision_score
    g=pd.factorize(d.group)[0];n=g.max()+1
    y=d['target' if continuous else 'case'].to_numpy(float)
    w=np.ones(len(y)) if continuous else d.w.to_numpy(float)
    name='R2' if continuous else 'AUC'
    summaries=[];diff=[];draw={};r={};point={}
    for k,p in models.items():
        if continuous:
            point[k]=1-np.mean((y-p)**2)/np.var(y)
            row=dict(RMSE=np.sqrt(np.mean((y-p)**2)),MAE=np.mean(abs(y-p)))
        else:
            r[k]=ranks(p);point[k]=score(r[k],y,w)
            row=baseline_row(y,w,p)
            row['events']=int(y.sum())
        row.update(model=k,N=len(y),families=n,measure=name)
        row[name]=point[k];summaries.append(row)
        draw[k]=np.empty(nboot)
    gen=np.random.default_rng(seed)
    for i in range(nboot):
        m=np.bincount(gen.integers(n,size=n),minlength=n)[g]
        if continuous:ss=np.sum(m*(y-np.average(y,weights=m))**2)
        for k,p in models.items():
            draw[k][i]=(1-np.sum(m*(y-p)**2)/ss if ss>0 else np.nan) if continuous else score(r[k],y,w,m)
    def interval(v):
        v=v[np.isfinite(v)]
        if len(v)<max(20,nboot*.8):return dict(lower=np.nan,upper=np.nan,valid=len(v))
        return dict(lower=np.quantile(v,.025),upper=np.quantile(v,.975),valid=len(v))
    for row in summaries:row.update(interval(draw[row['model']]))
    for a,b in contrasts:
        delta=point[a]-point[b];v=draw[a]-draw[b];se=np.nanstd(v,ddof=1)
        ci=interval(v)
        test=2*norm.sf(abs(delta/se)) if se>1e-12 and np.isfinite(ci['lower']) else (1. if delta==0 else np.nan)
        ld=w*((y-models[b])**2-(y-models[a])**2)
        diff.append(dict(model=a,reference=b,measure=name,N=len(d),gain=delta,p=test,
                         loss_reduction=ld.mean(),**ci))
    return summaries,diff

def run_four(d,u,o,out,continuous):
    test=d.role.eq('test').to_numpy();v=d.loc[test]
    c=u['c'];names=list(u['basic_names'])+['age_above_mean','age_squared','age*sex']
    train_offset=None;pred={};terms=[];roc=[];calib=[];decision=[];blocks=[]
    with threadpool_limits(limits=min(o.cores,5)):
        for key in LABELS:
            X,cols=features(c,u['x'],SCORES,u['own'] if key in ('M2','M4') else None,key in ('M3','M4'),names)
            frozen,params,coef=fit_risk(d,X,continuous,grid=(.001,.01,.1))
            pred[key]=frozen[test]
            if key=="M4":train_offset=frozen
            if not continuous and key in ('M3','M4'):
                # Fixed order, matched changes only. No winner selection on test AUC.
                with_g=key=='M4'
                labels=['mean','separate_linear','nonlinear','component_products']
                if with_g:labels+=['PGS_products']
                increments={labels[0]:pred['M2' if with_g else 'M1'],labels[-1]:pred[key]}
                start=c.shape[1]+int(with_g)
                for stage,stop in zip(labels[1:-1],[8,32,60]):
                    pr,_,_=fit_risk(d,X[:,:start+stop])
                    increments[stage]=pr[test]
                _,diff=paired(v,increments,list(zip(labels[1:],labels[:-1])),o.bootstrap,o.seed)
                assert np.isclose(sum(r['gain'] for r in diff),auc(v.case.to_numpy(),v.w.to_numpy(),pred[key])-auc(v.case.to_numpy(),v.w.to_numpy(),increments['mean']))
                blocks.extend(dict(ending_model=key,PGS=with_g,**r) for r in diff)
            terms.extend(dict(model=key,term=t,center=m,sd=s,coefficient=b,**params)
                         for t,m,s,b in zip(cols,*coef))
            if not continuous:
                p=pred[key];y=v.case.to_numpy();w=v.w.to_numpy()
                x,z,_=roc_curve(y,p,sample_weight=w)
                for fp in np.linspace(0,1,201):
                    roc.append(dict(model=key,FPR=fp,TPR=np.interp(fp,x,z)))
                for j,idx in enumerate(np.array_split(np.argsort(p),10)):
                    calib.append(dict(model=key,decile=j+1,n=len(idx),mean=p[idx].mean(),
                                      risk=np.average(y[idx],weights=w[idx]) if w[idx].sum()>0 else np.nan))
                for t in [.01,.025,.05,.075,.1,.15,.2]:
                    value=w*(y-(1-y)*t/(1-t))
                    decision.append(dict(model=key,threshold=t,net=value[p>=t].sum()/len(y),all_alert=value.mean()))
    results,tests=paired(v,pred,CONTRASTS,o.bootstrap,o.seed,continuous)
    for row in results:row['definition']=LABELS[row['model']]
    for name,rows in [('four_blocks',blocks),('four_models',results),('four_contrasts',tests),('four_coefficients',terms),
                      ('four_ROC',roc),('four_calibration',calib),('four_decision',decision)]:
        if rows:pd.DataFrame(rows).to_csv(out/(name+'.csv'),index=False)
    return pred,train_offset
