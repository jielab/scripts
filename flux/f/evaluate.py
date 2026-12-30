"""Endpoint-wise disk-backed evaluation and matched-prefix tabular baselines."""
from __future__ import annotations

# Evaluate
import json
from pathlib import Path
import numpy as np
import pandas as pd
from common import digest, file_digest, log, outdir, worker_cores
from joblib import Parallel, delayed, parallel_config
from data import CohortDataset, load_meta
from metrics import CensoringKM, calibration_bins, evaluate_endpoint, macro_average, censor_for
from train import extract_states, risk_cache, state_cache_key
from scipy.optimize import minimize
from scipy.special import expit, logit
from metrics import ipcw_weights


# Validation-only probability calibration and held-out top-risk enrichment.
def calibration_slope(p, y, weight):
    x = logit(np.clip(p, 1e-7, 1-1e-7))
    use = np.isfinite(x) & (weight > 0)
    x,y,w = x[use], y[use].astype(float), weight[use]
    if y.sum() < 10 or len(y)-y.sum() < 10 or np.ptp(x) == 0:
        return None
    w = w/w.sum()
    def objective(par):
        eta = par[0] + par[1]*x
        d = w*(expit(eta)-y)
        return w@(np.logaddexp(0,eta)-y*eta), np.array([d.sum(),d@x])
    fit = minimize(objective,[0.,1.],jac=True,method='L-BFGS-B')
    return fit.x if fit.success and np.isfinite(fit.x).all() else None


def profiles(cfg):
    folder = outdir(cfg,'main')
    meta = load_meta(cfg)
    train, _ = risk_cache(cfg,'train')
    valid, _ = risk_cache(cfg,'validation')
    test, _ = risk_cache(cfg,'test')
    vpred = np.load(folder/'flux.validation.npy',mmap_mode='r')
    tpred = np.load(folder/'flux.test.npy',mmap_mode='r')
    horizon = float(cfg['readout']['horizon_years'])
    rows, groups = [], []
    for j,name in enumerate(meta['endpoint_names']):
        def data(a):
            t=a['event_time'][:,j]
            c=censor_for(a,name,meta)
            m=a['risk_mask'][:,j] & (c>0)
            return m, np.minimum(t,c)[m], (t<=c)[m], t[m]<=horizon
        mt, time, event, _ = data(train)
        if not len(time):
            continue
        km=CensoringKM.fit(time,event)
        mv,tv,ev,_ = data(valid)
        mv_cases,_,vw,vs=ipcw_weights(tv,ev,horizon,km,weight_cap=cfg['evaluation']['weight_cap'])
        m,t,e,y = data(test)
        p=np.asarray(tpred[:,j])[m]
        if not len(p) or not np.isfinite(p).all():
            continue
        cases,_,w,ts=ipcw_weights(t,e,horizon,km,weight_cap=cfg['evaluation']['weight_cap'])
        par=calibration_slope(vpred[:,j][mv],mv_cases,vw) if vs['status']=='ok' else None
        row=dict(endpoint=name,n=len(p),validation_cases=int(mv_cases.sum()),status='insufficient_support')
        if par is not None and ts['status']=='ok':
            new=expit(par[0]+par[1]*logit(np.clip(p,1e-7,1-1e-7)))
            row.update(status='ok',intercept=par[0],slope=par[1],
                       raw_ipcw_brier=np.mean(w*(cases-p)**2), calibrated_ipcw_brier=np.mean(w*(cases-new)**2))
        rows.append(row)
        # Stable eid order breaks score ties; observed incidence is recorded-event incidence.
        order=np.argsort(-p,kind='stable')
        for frac in (0.01,0.1):
            k=int(np.ceil(frac*len(p)))
            a,b=y[order[:k]],y[order[k:]]
            other=b.mean() if len(b) else np.nan
            groups.append(dict(endpoint=name,top_fraction=frac,n=len(p),cases=int(y.sum()),top_n=k,
                top_cases=int(a.sum()),top_incidence=a.mean(),overall_incidence=y.mean(),remaining_incidence=other,
                risk_ratio=a.mean()/other if other>0 else np.nan,case_capture=a.sum()/y.sum() if y.any() else np.nan))
    pd.DataFrame(rows,columns=['endpoint','n','validation_cases','status','intercept','slope','raw_ipcw_brier','calibrated_ipcw_brier']).to_csv(folder/'flux.validation_calibration.tsv',sep='\t',index=False)
    pd.DataFrame(groups,columns=['endpoint','top_fraction','n','cases','top_n','top_cases','top_incidence','overall_incidence','remaining_incidence','risk_ratio','case_capture']).to_csv(folder/'flux.enrichment.tsv',sep='\t',index=False)


def score_matrix(cfg, model_name, predictions, *, probability_horizon=None, split='test',
                 horizons=None, suffix=None):
    """Never builds a people x endpoints long table or fits censoring on test."""
    training, tm = risk_cache(cfg,'train'); testing, em = risk_cache(cfg,split)
    meta = load_meta(cfg); names=tm['endpoint_names']
    if names != em['endpoint_names'] or names != meta['endpoint_names']:
        raise ValueError('Endpoint order differs between training, evaluation cache and prepared metadata')
    if tm['key'] != em['key'] or tm['key'] != state_cache_key(cfg):
        raise ValueError('Risk cache is stale for the current world model/landmark settings. Run readout first.')
    if predictions.shape != testing['event_time'].shape: raise ValueError('Prediction matrix and risk set do not align')
    rows=[]; bins=[]
    horizons = horizons or cfg['evaluation']['horizons']
    def score_one(j, name):
        rows=[]; bins=[]
        tr_event=np.asarray(training['event_time'][:,j]); tr_censor=censor_for(training,name,meta)
        tr_mask=np.asarray(training['risk_mask'][:,j])&(tr_censor>0)
        ref_time=np.minimum(tr_event,tr_censor)[tr_mask]
        ref_event=(tr_event<=tr_censor)[tr_mask]
        te_event=np.asarray(testing['event_time'][:,j]); te_censor=censor_for(testing,name,meta)
        mask=np.asarray(testing['risk_mask'][:,j]); scores=np.asarray(predictions[:,j])
        cached_c_index=None
        for h in horizons:
            result=evaluate_endpoint(te_event,te_censor,scores,horizon_years=float(h),
                ref_time=ref_time,ref_event=ref_event,risk_mask=mask,
                probabilities=scores if probability_horizon is not None else None,
                probability_horizon_years=probability_horizon,
                weight_cap=cfg['evaluation']['weight_cap'],compute_c_index=cached_c_index is None)
            if cached_c_index is None: cached_c_index=result['harrell_c_index']
            else: result['harrell_c_index']=cached_c_index
            result.update(model=model_name,endpoint=name,split=split)
            rows.append(result)
            if probability_horizon is not None and np.isclose(float(h),probability_horizon):
                good=mask&np.isfinite(scores)&(te_event>0)&(te_censor>0)
                try: reference=CensoringKM.fit(ref_time,ref_event)
                except ValueError: reference=None
                for item in calibration_bins(scores[good],np.minimum(te_event,te_censor)[good],
                    (te_event<=te_censor)[good],horizon_years=float(h),reference=reference,
                    weight_cap=cfg['evaluation']['weight_cap']):
                    bins.append(dict(model=model_name,endpoint=name,split=split,horizon_years=h,**item))
        return rows, bins
    workers=min(worker_cores(cfg['resources']['cores']), max(1,len(names)))
    with parallel_config(backend='loky', inner_max_num_threads=1):
        results=Parallel(n_jobs=workers, return_as='generator', pre_dispatch=workers)(
            delayed(score_one)(j,name) for j,name in enumerate(names))
        for j,(endpoint_rows,endpoint_bins) in enumerate(results):
            rows.extend(endpoint_rows); bins.extend(endpoint_bins)
            if (j+1)%100==0: log(f'Evaluated {model_name}: {j+1}/{len(names)} endpoints')
    frame=pd.DataFrame(rows); folder=outdir(cfg,'main'); filename=suffix or model_name
    frame.to_csv(folder/f'{filename}.metrics.tsv',sep='\t',index=False)
    pd.DataFrame(bins).to_csv(folder/f'{filename}.calibration.tsv',sep='\t',index=False)
    macro_average(frame).to_csv(folder/f'{filename}.macro.tsv',sep='\t',index=False)
    group='readout' if model_name=='flux' else 'rollout' if model_name=='rollout' else 'baseline'
    provenance=dict(risk_key=tm['key'],endpoint_names=names,model=model_name,config=cfg[group],
                    seed=cfg['seed'],evaluation=cfg['evaluation'])
    if model_name=='flux': provenance['readout_sha256']=file_digest(Path(cfg['paths']['out'])/'main/models/readout.pt')
    (folder/f'{filename}.provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    return frame


def evaluate(cfg):
    folder=outdir(cfg,'main')
    description=json.loads((folder/'flux.prediction.json').read_text())
    _,manifest=risk_cache(cfg,'test')
    if (description.get('states_key') != manifest['key'] or
        description['endpoint_names'] != manifest['endpoint_names'] or
        description.get('readout_sha256') != file_digest(Path(cfg['paths']['out'])/'main/models/readout.pt')):
        raise ValueError('Saved prediction provenance differs from the current risk/readout cache. Run readout again.')
    predictions=np.load(folder/'flux.test.npy',mmap_mode='r')
    result=score_matrix(cfg,'flux',predictions,probability_horizon=description['horizon_years'])
    profiles(cfg)
    log('Five-year recorded-label metrics and censoring-aware metrics saved separately in main/flux.metrics.tsv')
    return result


def _prefix_feature_indices(meta, maximum):
    # Selection uses only training observation counts, never outcome association.
    ranked=sorted(range(len(meta['features'])), key=lambda i:(-meta['numeric_scaler'][meta['features'][i]]['n'],meta['features'][i]))
    return sorted(ranked[:int(maximum)])


def prefix_features(cfg,split,*,replace=False):
    meta=load_meta(cfg); indices=_prefix_feature_indices(meta,cfg['baseline']['max_numeric_features'])
    dataset=CohortDataset(cfg,split,mode='risk',horizon_years=cfg['readout']['horizon_years'])
    risk,manifest=risk_cache(cfg,split)
    folder=outdir(cfg,f'main/data/risk_{split}')
    key=digest(dict(states_key=manifest['key'],indices=indices))
    schema=folder/'baseline.json'; output=folder/'baseline.npy'
    if output.exists() and schema.exists() and not replace:
        if json.loads(schema.read_text())['key']==key: return np.load(output,mmap_mode='r')
    vocab=meta['vocab']; c=len(meta['context_features']); v=len(vocab); f=len(indices)
    width=3+2*c+v+2*f
    matrix=np.lib.format.open_memmap(output,mode='w+',dtype='float32',shape=(len(dataset),width))
    for i in range(len(dataset)):
        item=dataset[i]
        if item['eid'] != str(risk['eid'][i]): raise ValueError('Baseline and world-model risk rows do not align')
        tokens=item['tokens']; ages=item['times']
        clinical=(tokens>=3)
        counts=np.bincount(tokens[clinical],minlength=v).astype('float32')
        last_gap=float(item['query_age']-ages[clinical][-1]) if clinical.any() else np.nan
        last_values=np.full(f,np.nan,dtype='float32'); observed=np.zeros(f,dtype='float32')
        for k,j in enumerate(indices):
            positions=np.flatnonzero(item['numeric_mask_flat'][:,j])
            if len(positions):
                last_values[k]=item['numeric_flat'][positions[-1],j]; observed[k]=1
        x=np.r_[item['query_age'],last_gap,np.log1p(clinical.sum()),item['context'],item['context_mask'],
                np.log1p(counts),last_values,observed]
        matrix[i]=x
        if (i+1)%10000==0: log(f'Baseline prefix {split}: {i+1:,}/{len(dataset):,}')
    matrix.flush()
    columns=['age','time_since_last_diagnosis','log1p_diagnosis_count']
    columns+=meta['context_features']+['available:'+x for x in meta['context_features']]
    columns+=['log1p_count:'+x for x in vocab]
    columns+=[meta['features'][j] for j in indices]+['available:'+meta['features'][j] for j in indices]
    schema.write_text(json.dumps(dict(key=key,columns=columns,numeric_selection='training observation count',
        note='Independent matched-prefix representation; not the paper authors 213-dimensional comparator features.'),indent=2)+'\n')
    return matrix


def run_baselines(cfg,device='auto',*,replace=False):
    from baseline import fit_predict_baselines
    # Uses the exact rows/landmarks already frozen for HealthFlux.
    extract_states(cfg,device,replace=False)
    split_arrays={s:risk_cache(cfg,s)[0] for s in ('train','validation','test')}
    matrices={s:prefix_features(cfg,s,replace=replace) for s in split_arrays}
    meta=load_meta(cfg); names=meta['endpoint_names']; h=float(cfg['readout']['horizon_years'])
    train=split_arrays['train']; valid=split_arrays['validation']
    bc=cfg['baseline']; modeldir=outdir(cfg,'main/models/baseline')
    # Byte labels are much smaller than float outcome matrices at YGB scale.
    labels={s:(a['event_time']<=h).astype('uint8') for s,a in split_arrays.items() if s!='test'}
    survival={}
    if 'cox' in bc['methods']:
        for s in ('train','validation'):
            a=split_arrays[s]
            time=np.empty_like(a['event_time']); status=np.zeros(a['event_time'].shape,dtype=bool)
            for j,name in enumerate(names):
                censor=censor_for(a,name,meta)
                time[:,j]=np.minimum(a['event_time'][:,j],censor)
                status[:,j]=a['event_time'][:,j]<=censor
            survival[s]=(time,status)
    log(f'Fitting endpoint-specific baselines: {", ".join(bc["methods"])}')
    result=fit_predict_baselines(matrices['train'],labels['train'],train['risk_mask'],
        matrices['validation'],labels['validation'],valid['risk_mask'],matrices['test'],
        methods=bc['methods'],seed=int(cfg['seed']),endpoint_names=names,
        survival_train=survival.get('train'),survival_val=survival.get('validation'),
        horizon_years=h,min_cases=int(bc['min_cases']),max_iter=int(bc['max_iter']),
        n_jobs=worker_cores(cfg['resources']['cores']),
        output_dir=modeldir,options={**bc.get('options', {}), 'endpoint_workers': bc.get('endpoint_workers', 2)})
    pd.DataFrame(result['status']).to_csv(outdir(cfg,'main')/'baseline.status.tsv',sep='\t',index=False)
    for method,values in result['predictions'].items():
        score_matrix(cfg,method,values['test'],probability_horizon=h)
    return result


# Event/time sampling with state feedback, no observed post-landmark inputs.
import torch
from torch.nn import functional as F
from common import atomic_checkpoint, seed_all, to_device, torch_load
from train import load_world, make_loader


@torch.no_grad()
def calibrate_generation(cfg,model,device,*,replace=False):
    """Validation-only temperature and empirical log-interval residuals."""
    path=outdir(cfg,'main/models')/'generation.pt'; rc=cfg['rollout']
    key=digest(dict(world=file_digest(Path(cfg['paths']['out'])/'main/models/flux.pt'),
        batches=rc['calibration_batches'],events=rc['max_calibration_events']))
    if path.exists() and not replace:
        result=torch_load(path)
        if result['key']==key: return result
    dataset=CohortDataset(cfg,'validation',mode='pretrain',max_nodes=cfg['data']['max_nodes'],compact_numeric=True)
    loader=make_loader(dataset,cfg['train']['batch_size'],cfg['train']['workers'])
    logits=[]; labels=[]; residuals=[]; count=0; cap=int(rc['max_calibration_events'])
    for i,batch in enumerate(loader):
        if rc['calibration_batches'] and i>=int(rc['calibration_batches']): break
        b=to_device(batch,device); result=model(b,sample=False)
        mask=result['label_mask']; remaining=cap-count
        if not mask.any(): continue
        x=result['logits'][mask][:remaining].float().cpu()
        y=b['next_event'][mask][:remaining].cpu()
        residual=(torch.log1p(b['next_dt'][mask])-result['time_prediction'][mask])[:remaining].float().cpu()
        logits.append(x); labels.append(y); residuals.append(residual); count+=len(y)
        if count>=cap: break
    if not count: raise ValueError('No validation next-event labels for generation calibration')
    x=torch.cat(logits); y=torch.cat(labels); residual=torch.cat(residuals).numpy()
    x[:,0]=-1e9; x[:,2]=-1e9
    grid=[0.5,0.75,1.0,1.5,2.0,3.0]
    losses=[float(F.cross_entropy(x/t,y)) for t in grid]
    temperature=grid[int(np.argmin(losses))]
    result=dict(key=key,temperature=temperature,time_residuals=residual,validation_n=count,
        temperature_grid=grid,validation_ce=losses,
        note='Independent validation grid and empirical residual scheme; not official calibration parameters.')
    atomic_checkpoint(result,path)
    log(f'Generation calibration: validation n={count:,}; temperature={temperature}')
    return result


def _repeat_state(state,particles):
    return {k:v.repeat_interleave(particles,dim=0) for k,v in state.items()}


def _remove_horizon_evaluation(folder, horizon):
    """Remove only this rollout horizon's stale aggregate evaluation files."""
    prefix = f'rollout.{horizon:g}y'
    for suffix in ('metrics.tsv', 'macro.tsv', 'calibration.tsv', 'provenance.json'):
        (Path(folder) / f'{prefix}.{suffix}').unlink(missing_ok=True)


@torch.no_grad()
def rollout(cfg,requested_device='auto',*,replace=False):
    model,meta,device=load_world(cfg,requested_device)
    seed_all(int(cfg['seed'])); rc=cfg['rollout']
    calibration=calibrate_generation(cfg,model,device,replace=replace)
    risk,manifest=risk_cache(cfg,'test')
    dataset=CohortDataset(cfg,'test',mode='risk',horizon_years=cfg['readout']['horizon_years'],compact_numeric=True)
    from train import state_cache_key
    if manifest['key'] != state_cache_key(cfg):
        raise ValueError('Rollout needs the test risk cache from the current world model')
    names=dataset.endpoint_names; particles=int(rc['particles']); horizons=sorted(float(x) for x in rc['horizons'])
    if particles<1 or not horizons or not np.isfinite(horizons).all() or min(horizons)<=0 or (rc['max_events'] is not None and int(rc['max_events'])<1):
        raise ValueError('rollout particles, horizons and max_events must be positive and finite')
    if len({f'{h:g}' for h in horizons}) != len(horizons):
        raise ValueError('rollout horizons must be unique at output-filename precision')
    if names != manifest['endpoint_names']: raise ValueError('Rollout endpoint order differs from saved risk rows')
    maximum=max(horizons); folder=outdir(cfg,'main')
    matrices={h:np.lib.format.open_memmap(folder/f'rollout.{h:g}y.test.npy',mode='w+',
        dtype='float32',shape=(len(dataset),len(names))) for h in horizons}
    # One vocabulary token may belong to several explicitly grouped endpoints.
    mapping=np.zeros((len(meta['vocab']),len(names)),bool)
    for v,code in enumerate(meta['vocab']):
        for j,name in enumerate(names):
            mapping[v,j]=any(code==prefix if prefix=='DEATH' else code.startswith(prefix[:3])
                             for prefix in meta['endpoints'][name])
    # The endpoint probabilities at each event time remain continuous even for
    # diseases rarely drawn in eight trajectories. Aggregate mutually exclusive
    # token probabilities for grouped endpoints.
    token_idx, end_idx = np.nonzero(mapping)
    token_idx=torch.as_tensor(token_idx,device=device)
    end_idx=torch.as_tensor(end_idx,device=device)
    boundaries=torch.tensor(horizons,device=device)
    
    supported=torch.as_tensor(mapping.any(axis=0),device=device)
    unsupported_endpoints=[name for j,name in enumerate(names) if not mapping[:,j].any()]
    horizon_status={f'{h:g}':dict(horizon_years=h,completed_trajectories=0,
        incomplete_trajectories=0,completed_participants=0,affected_participants=0,
        status='pending',performance_reported=False) for h in horizons}
    for matrix in matrices.values(): matrix[:]=np.nan
    death_token=meta['vocab'].index('DEATH')
    residual=torch.as_tensor(calibration['time_residuals'],device=device)
    offset=0; truncated=dead=0; simulated_events=0; unknown_events=0
    loader=make_loader(dataset,rc['batch_size'],cfg['train']['workers'])
    minimum=float(rc['min_interval_days'])/365.25
    if not np.isfinite(minimum) or minimum<=0: raise ValueError('min_interval_days must be positive and finite')
    for batch in loader:
        n=len(batch['eid'])
        if batch['eid']!=list(risk['eid'][offset:offset+n]): raise ValueError('Rollout risk-set rows differ from saved readout rows')
        initial=model.encode_history(to_device(batch,device),sample=False,chunk_size=cfg['readout']['history_chunk_size'])
        state=_repeat_state(initial,particles)
        total=n*particles
        elapsed=torch.zeros(total,device=device)
        active=torch.ones(total,dtype=torch.bool,device=device)
        log_survival=torch.zeros((len(horizons),total,len(names)),device=device)
        particle_ids=torch.arange(total,device=device)
        event_steps=0
        while active.any() and (rc['max_events'] is None or event_steps < rc['max_events']):
            event_steps+=1
            logits,predicted=model.predict_next(state)
            logits=logits.float()/float(calibration['temperature']); logits[:,0]=-1e9; logits[:,2]=-1e9
            prob=torch.softmax(logits,dim=-1)
            token=torch.multinomial(prob,1).squeeze(-1)
            noise=residual[torch.randint(len(residual),(total,),device=device)]
            interval=torch.expm1((predicted+noise).clamp(min=float(np.log1p(minimum)),max=float(np.log1p(maximum+1))))
            arrives=active&(elapsed+interval<=maximum)
            jump=torch.where(arrives,interval,torch.zeros_like(interval))
            state=model.advance_state(state,jump,sample=True)
            elapsed=elapsed+jump
            emitted=torch.where(arrives,token,torch.zeros_like(token))
            state=model.observe_event(state,emitted,sample=True)
            # At each arrival multiply conditional survival by (1 - p_endpoint).
            # The sampled token/time updates the subsequent trajectory and death stops it.
            p=torch.zeros((total,len(names)),device=device)
            p.index_add_(1,end_idx,prob.index_select(1,token_idx))
            bucket=torch.searchsorted(boundaries,elapsed[arrives])
            log_survival[bucket,particle_ids[arrives]] += torch.log1p(-p[arrives].clamp(0,1))
            died=arrives&(token==death_token)
            dead+=int(died.sum()); simulated_events+=int(arrives.sum())
            unknown_events+=int((arrives&(token==1)).sum())
            active=arrives&~died
        truncated+=int((active&(elapsed<maximum)).sum())
        cumulative=-torch.expm1(log_survival.cumsum(dim=0))
        for k,(h,matrix) in enumerate(matrices.items()):
            complete=((~active)|(elapsed>=h)).reshape(n,particles)
            good=complete.all(dim=1)
            scores=cumulative[k].reshape(n,particles,-1).mean(dim=1)
            scores[~good]=float('nan')
            scores[:,~supported]=float('nan')
            matrix[offset:offset+n]=scores.cpu().numpy()
            summary=horizon_status[f'{h:g}']
            summary['completed_trajectories']+=int(complete.sum())
            summary['incomplete_trajectories']+=int((~complete).sum())
            summary['completed_participants']+=int(good.sum())
            summary['affected_participants']+=int((~good).sum())
        offset+=n
        if offset%1000<n: log(f'Rollout: {offset:,}/{len(dataset):,}; {particles} particles each')
    if offset!=len(dataset): raise ValueError('Rollout loader did not cover every saved risk row')
    for value in matrices.values(): value.flush()
    for summary in horizon_status.values():
        if summary['incomplete_trajectories']:
            summary['status']='insufficient_simulation_budget'
        elif len(unsupported_endpoints)==len(names):
            summary['status']='no_supported_endpoints'
        else:
            summary['status']='complete'
    info=dict(particles=particles,horizons=horizons,max_events=rc['max_events'],
        trajectories=len(dataset)*particles,truncated_trajectories=truncated,
        absorbing_deaths=dead,simulated_events=simulated_events,unknown_events=unknown_events,
        horizon_status=horizon_status,unsupported_endpoints=unsupported_endpoints,
        supported_endpoint_count=len(names)-len(unsupported_endpoints),
        unsupported_endpoint_reason='No generatable vocabulary token maps to this endpoint.',
        truncation_policy='Incomplete person/horizon scores are NaN; cohort performance is withheld whenever any trajectory is incomplete at that horizon. Completed shorter horizons remain eligible.',
        calibration_validation_n=calibration['validation_n'],temperature=calibration['temperature'],
        no_observed_post_landmark_input=True,risk_key=manifest["key"],config=rc,
        score_definition="Mean across particles of 1 minus product of (1 minus conditional endpoint probability) at generated arrivals through horizon; death is absorbing.",
        interpretation='Particle-average conditional-incidence ranking scores; not calibrated lifetime or treatment-effect probabilities.')
    (folder/'rollout.json').write_text(json.dumps(info,indent=2)+'\n')
    for h,matrix in matrices.items():
        summary=horizon_status[f'{h:g}']
        if summary['status']!='complete':
            _remove_horizon_evaluation(folder,h)
            log(f'Rollout {h:g}y performance withheld: {summary["status"]}; '
                f'{summary["incomplete_trajectories"]} incomplete trajectories, '
                f'{summary["affected_participants"]} affected participants.')
            continue
        # Deliberately supply no probability horizon: these are ranking scores.
        score_matrix(cfg,'rollout',matrix,horizons=[h],suffix=f'rollout.{h:g}y')
        summary['performance_reported']=True
    (folder/'rollout.json').write_text(json.dumps(info,indent=2)+'\n')
    if truncated: log(f'Rollout limit reached in {truncated}/{len(dataset)*particles} trajectories; increase max_events to resolve unsupported horizons.')
    log('Rollout complete; generated events feed back into the state, death is absorbing.')
