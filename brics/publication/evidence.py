"""Cross-check refits against the matched primary comparison before drawing any figures."""
from pathlib import Path
import numpy as np
import pandas as pd
from graphic import report

ARMS={'intact':'All','drop_top1':'Drop 1','drop_top10':'Drop 10','only_top10':'Keep 10'}



# Exact finite-sample decomposition of predictive R-squared. No new fit on test data.
def decompose(perf):
    records=[]
    for (t,g),v in perf[perf.trait!='t2dm'].groupby(['trait','ancestry'],sort=False):
        d=v.set_index('method')
        for a,b,lbl in [('single.global','single.regional','EUR'),('universal.global.auto','universal.auto','META')]:
            if a not in d.index or b not in d.index:continue
            x,y=d.loc[a],d.loc[b]
            def loss(z):
                return z.mean_prediction_minus_outcome**2/z.outcome_variance,(z.prediction_to_outcome_sd_ratio-z.correlation)**2
            u,v0=loss(x);w,v1=loss(y)
            delta=y.r2-x.r2
            assoc=y.correlation**2-x.correlation**2
            if not np.isclose(delta,assoc+(u-w)+(v0-v1),atol=1e-8,rtol=1e-6):
                raise ValueError(f'{t}/{g}/{lbl}: predicted R² identity failed')
            records.append(dict(trait=t,ancestry=g,source=lbl,n=int(x.n_evaluable),r2_global=x.r2,r2_regional=y.r2,
                delta_r2=delta,mean_error_global=x.mean_prediction_minus_outcome,mean_error_regional=y.mean_prediction_minus_outcome,
                corr2_global=x.correlation**2,corr2_regional=y.correlation**2,delta_corr2=assoc,mean_gain=u-w,scale_gain=v0-v1))
    return pd.DataFrame(records)


def folder(root,t,draft):
    a=root/'paper'/t/'locus_ablation' if draft else root/'locus_ablation'/t
    return a/'train_ranked'

def refits(root,t,draft):
    h=folder(root,t,draft)
    a=pd.read_csv(h/'performance.tsv',sep='\t')
    b=pd.read_csv(h/'paired_contrasts.tsv',sep='\t')
    if set(a.trait)!= {t} or set(b.trait)!={t}:raise ValueError('Mismatched trait')
    metric='auroc' if t=='t2dm' else 'r2'
    records=[]
    for g,z in a.groupby('ancestry',sort=False):
        z=z.set_index('model',verify_integrity=True)
        pairs=b[b.ancestry==g].set_index(['scenario','contrast'],verify_integrity=True)
        orig=z.loc['intact.regional',metric]-z.loc['intact.global',metric]
        l0=z.loc['intact.global','primary_loss']-z.loc['intact.regional','primary_loss']
        for arm in ARMS:
            r=z.loc[arm+'.regional'];s=z.loc[arm+'.global'];q=pairs.loc[(arm,'regional_minus_global'),:]
            diff=r[metric]-s[metric]; improve=s.primary_loss-r.primary_loss
            if not (r.n_evaluable==s.n_evaluable==q.n_evaluable==z.loc['intact.global','n_evaluable']
                    and np.isclose(improve,-q.difference,atol=1e-10,rtol=1e-8)):
                raise ValueError('Mismatched ablation test sample or loss')
            records.append(dict(trait=t,ancestry=g,scenario=arm,n_evaluable=int(q.n_evaluable),metric=metric,
              global_value=s[metric],regional_value=r[metric],gain=diff,retention=diff/orig if orig else np.nan,
              loss=q.loss,loss_reduction=improve,low=-q.ci_high,high=-q.ci_low,loss_fraction=improve/l0 if l0 else np.nan,
              draws=int(q.valid_draws)))
    return pd.DataFrame(records)

def diagnostics(root,traits,draft,src):
    keys=['stability','pairs','thresholds']+([] if draft else ['ensemble'])
    for key in keys:
        tab=pd.read_csv(root/'observed'/(key+'.csv')) if draft else pd.concat(
                [pd.read_csv(report(root,t,'map.'+key+'.tsv'),sep='\t') for t in traits],ignore_index=True)
        if set(tab.trait)!=set(traits) or {'id','IID','FID','group_id'}.intersection(tab.columns):
            raise ValueError('Aggregate diagnostics schema')
        tab.to_csv(src/('map.'+key+'.csv'),index=False)
    if draft:
        pd.read_csv(root/'observed/bounds.csv').to_csv(src/'ensemble_bounds.csv',index=False)
