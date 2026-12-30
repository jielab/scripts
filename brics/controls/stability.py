"""Aggregate, outcome-free diagnostics of sensitivity to the map. Rows never leave memory."""
import itertools
import numpy as np
import pandas as pd
from scipy.stats import rankdata
def stability(trait,p,labels,scope='all_roster',fractions=(.01,.05,.10)):
    p=np.asarray(p,float)
    if p.ndim!=2 or p.shape[1]<2 or p.shape[1]!=len(labels) or not np.isfinite(p).all():raise ValueError("Incomplete paired map predictions")
    n,k=p.shape
    if trait=='t2dm' and (p.min()<0 or p.max()>1):raise ValueError("Invalid diabetes probabilities")
    avg=p.mean(1);V=p.var(1);spread=np.ptp(p,axis=1)
    ranks=np.column_stack([rankdata(x,method='average') for x in p.T])
    rspan=100*np.ptp(ranks,axis=1)/n
    P=np.corrcoef(p,rowvar=False);R=np.corrcoef(ranks,rowvar=False)
    common=dict(trait=trait,scope=scope,n=n,maps=k)
    pairs=[];cuts=[];rows=[]
    for i,j in itertools.combinations(range(k),2):
        d=p[:,i]-p[:,j]
        pairs.append(dict(**common,a=str(labels[i]),b=str(labels[j]),pearson=P[i,j],spearman=R[i,j],
                mae=np.abs(d).mean(),rms=np.sqrt((d**2).mean()),shift=d.mean(),p95_abs=np.quantile(abs(d),.95)))
    rows.append(dict(**common,mean_V=V.mean(),prediction_sd=avg.std(),mean_corr=np.mean([q['pearson'] for q in pairs]),
              min_corr=min(q['pearson'] for q in pairs),q50_spread=np.median(spread),q95_spread=np.quantile(spread,.95),
              q99_spread=np.quantile(spread,.99),rank_q50=np.median(rspan),rank_q95=np.quantile(rspan,.95),rank_q99=np.quantile(rspan,.99)))
    for f in fractions:
        count=int(np.ceil(n*f))
        limits=np.partition(p,n-count,axis=0)[n-count]
        flags=p>=limits
        sizes=flags.sum(0);freq=flags.sum(1)
        both=int(sum(freq==k));anyn=int(sum(freq>0))
        overlaps=[np.logical_and(flags[:,i],flags[:,j]).sum()/min(sizes[i],sizes[j]) for i,j in itertools.combinations(range(k),2)]
        cuts.append(dict(**common,upper_fraction=f,target_n=count,size_min=sizes.min(),size_max=sizes.max(),in_every_map=both,
               in_any_map=anyn,in_some_only=anyn-both,intersection_over_union=both/anyn,stable_fraction_of_avg_set=both/sizes.mean(),
               mean_pairwise_overlap=np.mean(overlaps),minimum_threshold=limits.min(),maximum_threshold=limits.max()))
    return [pd.DataFrame(q) for q in [rows,pairs,cuts]]
def ensemble_bounds(trait,p,n_test,mean_single_loss,native_loss,variance=None):
    """For any subset of size n, E[(y-pbar)^2] = mean individual-map MSE - mean V.
    Return extremal bounds from sorted V, not confidence intervals or an observed ensemble estimate.
    """
    vv=np.sort(np.var(np.asarray(p,float),axis=1,ddof=0))
    if not 0<n_test<=len(vv) or not np.isfinite(vv).all():raise ValueError('Bad roster')
    lo,hi=vv[:n_test].mean(),vv[-n_test:].mean()
    a=max(0.,mean_single_loss-hi);b=mean_single_loss-lo
    if b<0:raise ValueError('Map means or roster are inconsistent')
    return dict(trait=trait,n_test=n_test,all_roster=len(vv),mean_single_loss=mean_single_loss,consensus_loss=native_loss,
                lower_variance=lo,upper_variance=hi,lower_loss=a,upper_loss=b,lower_ensemble_r2=1-b/variance if variance else None,
                upper_ensemble_r2=1-a/variance if variance else None,
                lower_improvement_over_consensus=native_loss-b,upper_improvement_over_consensus=native_loss-a)


def evaluate_means(trait, y, predictions, consensus, families, binary, stratum='ALL'):
    """No fitted pooling weights. Positive gain consistently means better prediction."""
    from predictability import auc_influence, cluster_ci
    y=np.asarray(y,float)
    n=len(y)
    if not n: return []
    result=[]
    for name,p in [('contiguous_mean',predictions),('consensus_plus_contiguous_mean',np.column_stack([consensus,predictions]))]:
        avg=p.mean(1)
        baseline=(consensus-y)**2
        pooled=(avg-y)**2
        v=p.var(1).mean()
        mean_loss=((p-y[:,None])**2).mean()
        np.testing.assert_allclose(mean_loss-pooled.mean(),v,atol=1e-12,rtol=1e-9)
        delta=baseline-pooled
        gain=delta.mean()
        influence=(delta-gain)/n
        def add(metric,a,b,g,inf):
            low,high=cluster_ci(g,inf,families)
            result.append(dict(trait=trait,stratum=stratum,scope='test_evaluable',model=name,n=n,
                               n_maps=p.shape[1],n_families=len(set(families)),metric=metric,consensus=a,ensemble=b,
                               gain=g,low=low,high=high,mean_map_squared_loss=mean_loss,mean_between_map_variance=v))
        add('Brier' if binary else 'MSE',baseline.mean(),pooled.mean(),gain,influence)
        if binary:
            if 0 < y.sum() < n:
                a,ia=auc_influence(y==1,consensus)
                b,ib=auc_influence(y==1,avg)
                add('AUROC',a,b,b-a,ib-ia)
        else:
            sq=(y-y.mean())**2
            var=sq.mean()
            if var>0:
                add('predictive_R2',1-baseline.mean()/var,1-pooled.mean()/var,gain/var,
                    influence/var-gain*(sq-var)/(n*var**2))
    return result


def audit_maps(home, paths, seeds, out, binary):
    from core2 import aligned, atomic_table, read_table
    from predictability import read_people, read_labels, strata
    trait=home.name
    people=read_people(home)
    p=np.column_stack([aligned(read_table(path/'predictions.tsv.gz'),people.id)['control.regional'].to_numpy(float)
                       for path in paths])
    if len(paths)<2: raise ValueError('Use at least two control maps for stability analyses')
    tab=stability(trait,p,seeds)
    test=people.role.eq('test').to_numpy()
    test_people=people.loc[test].reset_index(drop=True)
    pt=p[test]
    # Outcome-free diagnostics among TEST participants include those without labels.
    subset=stability(trait,pt,seeds,'test_roster')
    consensus=aligned(read_table(home/'single.stack/predictions.tsv.gz'),test_people.id)['single.regional.prediction'].to_numpy(float)
    if not np.isfinite(consensus).all() or (binary and ((consensus<0)|(consensus>1)).any()):
        raise ValueError('Invalid consensus predictions')
    y=read_labels(home,trait,test_people,test=True)
    use=np.isfinite(y)
    if np.isinf(y).any() or not use.any() or (binary and not np.isin(y[use],[0,1]).all()):
        raise ValueError('Invalid or empty TEST outcomes')
    scored=stability(trait,pt[use],seeds,'test_evaluable')
    for key,a,b,c in zip(['stability','pairs','thresholds'],tab,subset,scored):
        atomic_table(pd.concat([a,b,c],ignore_index=True),out/('map.'+key+'.tsv'))
    rows=[]
    for name,mask in strata(test_people,binary,y):
        # Case-only and control-only strata give Brier comparisons, without an AUROC.
        ix=mask&use
        rows.extend(evaluate_means(trait,y[ix],pt[ix],consensus[ix],test_people.group_id.to_numpy()[ix],binary,name))
    atomic_table(pd.DataFrame(rows),out/'map.ensemble.tsv')
