"""Exact finite-sample decomposition of predictive R-squared. No new fit on test data."""
import pandas as pd
import numpy as np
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
