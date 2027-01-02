"""Rotating family holdouts. Separate from the historical single-split benchmark."""
import copy
from time import perf_counter
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from scipy.stats import norm
from cohort import SCORES,split_groups
from metrics import baseline_row
from predict import features,fit_risk,CONTRASTS
from proxy_seek import (clinical,domains_for,proxy_seek,panel_masks,assay_arms,
                        supported,diagnostics,write_tables)

def partition(groups,seed):
    # Keep the same tests for every cohort, outcome and design.
    return split_groups(groups,seed+733)%10

def roles(split,fold):
    slot=(split-fold)%10
    return np.select([slot==0,slot==1,slot==2],['test','calibrate','tune'],default='fit')

def influence(y,w,p):
    """IPCW Mann-Whitney AUC, mid-rank ties. Influence of one row's weight multiplier."""
    r=np.unique(p,return_inverse=True)[1]
    a=np.bincount(r,weights=w*y);b=np.bincount(r,weights=w*(1-y))
    n1,n0=a.sum(),b.sum()
    if not (n1>0 and n0>0):raise ValueError("No effective events or controls")
    case=(b.cumsum()-.5*b)/n0
    ctrl=(n1-a.cumsum()+.5*a)/n1
    auc=case@a/n1
    return auc,w*(y*(case[r]-auc)/n1+(1-y)*(ctrl[r]-auc)/n0)

def contrast(Y,W,family,scores,pairs):
    # Paired fixed-prediction inference conditional on refits and the censoring model.
    groups=pd.factorize(family)[0]
    pred={k:influence(Y,W,p) for k,p in scores.items()}
    for a,b,tag in pairs:
        ap,x=pred[a];bp,z=pred[b];delta=ap-bp
        se=np.linalg.norm(np.bincount(groups,weights=x-z))
        gain=W*((Y-scores[b])**2-(Y-scores[a])**2)
        se_loss=np.linalg.norm(np.bincount(groups,weights=(gain-gain.mean())/len(gain)))
        yield dict(model=a,reference=b,contrast_type=tag,AUC=ap,reference_AUC=bp,
          gain=delta,se=se,lower=delta-1.96*se,upper=delta+1.96*se,
          p=2*norm.sf(abs(delta/se)) if se>1e-12 else (1. if delta==0 else np.nan),
          brier_gain=gain.mean(),brier_lo=gain.mean()-1.96*se_loss,brier_hi=gain.mean()+1.96*se_loss)

def fold_predictions(d,u,cohort,X,Y,names,o):
    test=d.role.eq('test').to_numpy()
    if cohort=='clinical':
        scores={};details=[]
        for k in ('M1','M2','M3','M4'):
            matrix,_=features(u['c'],u['x'],SCORES,u['own'] if k in ('M2','M4') else None,k in ('M3','M4'))
            z,meta,_=fit_risk(d,matrix)
            scores[k]=z[test];details.append(dict(arm=k,**meta))
        yield 'clinical',scores,[(a,b,'clinical') for a,b in CONTRASTS],details,[],[],[]
        return
    domains=domains_for(cohort)
    version='nicotine' if cohort=='standard' else 'alcohol'
    opt=copy.copy(o)
    # This is an additional layer INSIDE each clinical training split.
    opt.outer_folds=o.stack_folds
    fit=d.role.eq('fit').to_numpy()
    panels=panel_masks(names,focus=True,small=True)
    est,weights,tuning,_=proxy_seek(X,Y,d.group,fit,names,opt,domains,panels,False)
    recovery,_=diagnostics(d,Y,est,u,domains)
    for genetic in (False,True):
        scores,pairs,_,fits=assay_arms(d,u,Y,est,domains,version,genetic,True,True)
        yield ('with_PGS' if genetic else 'without_PGS'),scores,pairs,fits,(
            recovery if not genetic else []),([] if genetic else weights.to_dict('records')),(
            [] if genetic else tuning.to_dict('records'))

def _neural_pool():
    # These workers only prepare folds. train_transformer owns the CUDA context.
    import os
    os.environ['CUDA_VISIBLE_DEVICES']=''

def run_folds(worker,inputs,o,tmp,label,neural=False):
    """Independent processes per outer fold. No nested pools, no shared RNG.
    loky spawns fresh interpreters. Large arrays are mapped copy-on-write in
    the current private job directory and removed after the parallel block.
    """
    count=getattr(o,'fold_jobs',1) or 1
    count=min(count,o.cores,10)
    settings=copy.copy(o)
    settings.cores=min(6,o.cores//count)
    settings.fold_jobs=1
    print('[CV]',label,'workers',count,'threads/worker',settings.cores,flush=True)
    if count==1:
        return [worker(k,settings,*inputs) for k in range(10)]
    from joblib import Parallel,delayed,parallel_backend
    from tempfile import TemporaryDirectory
    with TemporaryDirectory(dir=tmp,prefix='cv-') as spool:
        with parallel_backend('loky',inner_max_num_threads=settings.cores,
                              initializer=_neural_pool if neural else None):
            return Parallel(n_jobs=count,batch_size=1,pre_dispatch=count,
                            temp_folder=spool,max_nbytes='1M',mmap_mode='c')(
                delayed(worker)(k,settings,*inputs) for k in range(10))

def _validation_fold(k,o,frame,base_names,cohort,X,Y,names,split):
    tick=perf_counter()
    data=frame.copy(deep=False)
    data['role']=roles(split,k)
    ix=split==k
    row=dict(fold=k+1,n_test=ix.sum(),events=int(data.loc[ix,'case'].sum()),
             families=data.loc[ix,'group'].nunique(),n_fit=(data.role=='fit').sum(),
             n_tune=(data.role=='tune').sum(),n_calibrate=(data.role=='calibrate').sum(),
             threads=o.cores)
    if not supported(data):
        return k,dict(row,status='sparse_fold',seconds=perf_counter()-tick),None,None
    with threadpool_limits(limits=o.cores):
        u=clinical(data,base_names,o.endpoint['trait'],o.horizon)
        weights=data.w.to_numpy()[ix]
        values=list(fold_predictions(data,u,cohort,X,Y,names,o))
    return k,dict(row,status='ok',seconds=perf_counter()-tick,
                  risk_arms=sum(len(item[1]) for item in values)),weights,values

def run(data,base_names,o,out,cohort='clinical',X=None,Y=None,names=None):
    """Every participant must be predicted once or no pooled prediction is issued."""
    endpoint=o.endpoint['trait']
    split=partition(data.group,o.seed)
    if pd.Series(split).groupby(data.group.to_numpy()).nunique().max()!=1:raise AssertionError('family crossing')
    prefix='cv'+cohort
    seen=np.zeros(len(split),int);W=np.zeros(len(split))
    disease=data.case.to_numpy(float);family=data.group.to_numpy()
    log=[];folds=[];panel={};comparisons={};details=[];recovery=[];paths=[];markers=[]
    memory_cols=list(dict.fromkeys(['role','time','event','case','control','competing','group',
                     endpoint+'.pgs']+base_names+[s+'.pts' for s in SCORES]))
    data=data[memory_cols].copy()
    start=perf_counter()
    inputs=(data,base_names,cohort,X,Y,names,split)
    parts=run_folds(_validation_fold,inputs,o,out,endpoint+' '+prefix)
    for k,row,fold_weights,values in parts:
        log.append(row)
        if values is None:continue
        ix=split==k
        W[ix]=fold_weights
        for mode,scores,pairs,meta,rec,weights,tuning in values:
            if mode in comparisons and comparisons[mode]!=pairs:raise AssertionError('design drift')
            comparisons[mode]=pairs
            bank=panel.setdefault(mode,{})
            for arm,z in scores.items():
                if len(z)!=ix.sum() or not np.isfinite(z).all():raise ValueError('Invalid fold predictions')
                bank.setdefault(arm,np.full(len(ix),np.nan))[ix]=z
            desc={key:v for key,v in row.items() if key not in ('status','seconds','risk_arms','threads')}
            for r in contrast(disease[ix],W[ix],family[ix],scores,pairs):
                folds.append(dict(mode=mode,**desc,**r))
            details.extend(dict(mode=mode,fold=k+1,**r) for r in meta)
            recovery.extend(dict(fold=k+1,**r) for r in rec)
            markers.extend(dict(test_fold=k+1,**r) for r in weights)
            paths.extend(dict(test_fold=k+1,**r) for r in tuning)
        seen[ix]+=1
        print(f'[validation] {endpoint} {cohort} {k+1}/10 test={ix.sum()} events={row["events"]} {row["seconds"]:.1f}s',flush=True)
    del parts
    tables=dict(folds=log,paired=folds,training=details,recovery=recovery,tuning=paths)
    if markers:
        m=pd.DataFrame(markers)
        t=m.groupby(['panel','domain','marker']).coefficient.agg(selected='size',mean_weight='mean',
              positive=lambda x:sum(x>0)).reset_index()
        t['frequency']=t.selected/(o.stack_folds*10)
        t['mean_including_zero']=t.frequency*t.mean_weight
        t['direction_agreement']=np.maximum(t.positive,t.selected-t.positive)/t.selected
        tables['stability']=t
    ready=bool(np.all(seen==1))
    tables['coverage']=[dict(cohort=cohort,n=len(data),n_once=int((seen==1).sum()),n_repeated=int((seen>1).sum()),
                           completed=sum(t['status']=='ok' for t in log),status='complete' if ready else 'incomplete',
                           seconds=perf_counter()-start)]
    if ready:
        perf=[];tests=[];df=pd.DataFrame(folds)
        for mode,scores in panel.items():
            for arm,p in scores.items():
                if not np.isfinite(p).all():raise ValueError('Incomplete prediction vector')
                perf.append(dict(mode=mode,model=arm,n=len(p),events=int(disease.sum()),
                                **baseline_row(disease,W,p)))
            for r in contrast(disease,W,family,scores,comparisons[mode]):
                part=df[(df.model==r['model'])&(df.reference==r['reference'])&(df['mode']==mode)]
                assert len(part)==10
                tests.append(dict(mode=mode,n=len(data),events=int(disease.sum()),positive_folds=int((part.gain>0).sum()),
                    mean_fold_gain=part.gain.mean(),min_fold_gain=part.gain.min(),max_fold_gain=part.gain.max(),**r))
        tables.update(performance=perf,contrasts=tests)
    write_tables(out,prefix,tables)
    return 'complete' if ready else 'incomplete'
