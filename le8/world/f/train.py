"""World-model fitting, complete-prefix state extraction and frozen risk readout."""
from __future__ import annotations

# Train
import functools
import itertools
from datetime import timedelta
import json
import math
import os
from pathlib import Path
import random
import time

import numpy as np
import torch
from torch import nn
from torch.nn import functional as F
from torch.utils.data import DataLoader
from common import (atomic_checkpoint, choose_device, digest, file_digest, log,
                    outdir, seed_all, to_device, torch_load)
from data import CohortDataset, collate_batch, load_meta
from model import FluxModel, RiskHead


def model_spec(cfg, meta):
    return dict(model_cfg=cfg['model'], n_tokens=len(meta['vocab']),
                context_dim=len(meta['context_features']),
                modality_dims={k: len(v) for k, v in meta['modalities'].items()})


def data_signature(meta):
    return digest({k: meta.get(k) for k in ('schema_version','vocab','features','numeric_scaler',
        'feature_modalities','modalities','context_features','context_scaler','endpoints',
        'split_counts','sources','admin_end','seed','normalization_clip','event_source_mode',
        'same_day_order')})


def resume_contract(cfg):
    """Settings that affect the saved minibatch cursor or optimization trajectory.

    epochs/max_steps/patience may be increased to continue a run. Changing the
    actual training algorithm requires a new run rather than reusing its RNG
    state and optimizer under different semantics.
    """
    keys = ('batch_size','accumulation_steps','learning_rate','weight_decay',
            'gradient_clip','validate_every','validation_batches','workers','ehr_initialization')
    return dict(seed=cfg['seed'], max_nodes=cfg['data']['max_nodes'],
                cores=cfg['resources']['cores'], train={k: cfg['train'][k] for k in keys},
                schedule={k:cfg['train'].get(k,v) for k,v in
                          (('warmup_steps',0),('schedule_steps',0),('final_lr_ratio',1.0))})


def scheduled_learning_rate(tc, optimizer_step):
    """Absolute-step warmup/cosine schedule, independent of a resumed run's stop."""
    base=float(tc['learning_rate']); warmup=int(tc.get('warmup_steps',0))
    total=int(tc.get('schedule_steps',0)); ratio=float(tc.get('final_lr_ratio',1.0))
    if warmup<0 or total<0 or not 0<=ratio<=1 or (total and total<=warmup):
        raise ValueError('Invalid warmup/cosine schedule: schedule_steps must exceed warmup_steps, final_lr_ratio in [0,1]')
    if warmup and optimizer_step<=warmup: return base*optimizer_step/warmup
    if not total: return base
    progress=min(1.,max(0.,(optimizer_step-warmup)/(total-warmup)))
    return base*(ratio+(1-ratio)*0.5*(1+math.cos(math.pi*progress)))


class RemainingBatches:
    """Skip index lists rather than loading data for already checkpointed batches."""
    def __init__(self, batches, skip):
        self.batches = batches
        self.skip = skip

    def __iter__(self):
        return itertools.islice(self.batches, self.skip, None)

    def __len__(self):
        return max(0, len(self.batches) - self.skip)


def make_loader(dataset, batch_size, workers=0, shuffle=False, sampler=None, seed=2026, skip_batches=0, prefetch_factor=2):
    generator = torch.Generator().manual_seed(seed)
    if sampler is None:
        sampler = (torch.utils.data.RandomSampler(dataset, generator=generator) if shuffle
                   else torch.utils.data.SequentialSampler(dataset))
    batches = torch.utils.data.BatchSampler(sampler, int(batch_size), drop_last=False)
    if skip_batches:
        if skip_batches > len(batches):
            raise ValueError("Checkpoint cursor exceeds the current epoch")
        batches = RemainingBatches(batches, skip_batches)
    options = dict(prefetch_factor=int(prefetch_factor), multiprocessing_context="spawn") if int(workers) else {}
    return DataLoader(dataset, batch_sampler=batches, num_workers=int(workers), persistent_workers=False,
        pin_memory=torch.cuda.is_available(), collate_fn=functools.partial(collate_batch, meta=dataset.meta),
        generator=generator, **options)


def rng_state():
    return dict(python=random.getstate(), numpy=np.random.get_state(), torch=torch.get_rng_state(),
                cuda=torch.cuda.get_rng_state_all() if torch.cuda.is_available() else None)


def restore_rng(value):
    random.setstate(value['python']); np.random.set_state(value['numpy']); torch.set_rng_state(value['torch'])
    if value.get('cuda') is not None and torch.cuda.is_available(): torch.cuda.set_rng_state_all(value['cuda'])


@torch.no_grad()
def validation_loss(model, loader, device, max_batches, *, distributed=False):
    was_training = model.training
    model.eval()
    names = ('event_sum', 'time_sum', 'kl_balanced_sum', 'event_count', 'kl_count')
    packed = torch.zeros(len(names), dtype=torch.float64, device=device)
    try:
        for index, batch in enumerate(loader):
            if max_batches and index >= max_batches: break
            result = model(to_device(batch, device), sample=False, return_sequence=False)
            packed += torch.stack([result[key].double() for key in names])
    finally:
        model.train(was_training)
    if distributed:
        import torch.distributed as dist
        dist.all_reduce(packed,op=dist.ReduceOp.SUM)
    totals = dict(zip(names, packed.cpu().tolist()))
    if totals['event_count'] == 0:
        raise ValueError('No next-event targets in validation. Check event dates, vocabulary and cohort size.')
    cfg = model.model_cfg
    loss = (totals['event_sum'] + cfg['time_weight']*totals['time_sum'])/totals['event_count']
    loss += cfg['kl_weight']*totals['kl_balanced_sum']/max(totals['kl_count'],1)
    if not math.isfinite(loss): raise RuntimeError('Non-finite world-model validation loss')
    return loss


def train_world(cfg, requested_device='auto', *, resume=False, replace=False):
    if resume and replace: raise ValueError('--resume and --replace cannot be combined for training')
    device = choose_device(requested_device)
    if device.type!='cuda':raise RuntimeError('HealthFlux training requires CUDA')
    torch.set_num_threads(int(cfg['resources']['cores']))
    world = int(os.getenv('WORLD_SIZE','1')); rank = int(os.getenv('RANK','0'))
    distributed = world > 1
    if distributed:
        import torch.distributed as dist
        local_rank = int(os.environ['LOCAL_RANK'])
        torch.cuda.set_device(local_rank); device = torch.device('cuda',local_rank)
        dist.init_process_group('nccl',timeout=timedelta(minutes=60))
    seed_all(int(cfg['seed']) + rank)
    meta = load_meta(cfg); signature = data_signature(meta)
    spec = model_spec(cfg, meta)
    folder = outdir(cfg, 'main/models'); best_file = folder/'flux.pt'; last_file = folder/'flux.last.pt'
    done = folder/'training.complete.json'
    if replace and rank == 0:
        done.unlink(missing_ok=True)
    if distributed: dist.barrier()
    if not replace and not resume and not done.exists() and last_file.exists():
        raise ValueError('An interrupted fit exists. To continue this fit use train --resume, or train --replace to refit.')
    if done.exists() and best_file.exists() and not replace and not resume:
        saved = torch_load(best_file)
        if saved['data_signature'] != signature or saved['spec'] != spec:
            raise ValueError('Existing world model uses different data/model settings. Use a different --dir-out or --replace.')
        previous=resume_contract(saved['config'])
        # CPU thread count does not invalidate reuse of an already fitted model.
        current=resume_contract(cfg); previous.pop('cores',None); current.pop('cores',None)
        budgets=('max_steps','epochs','patience')
        if previous!=current or any(saved['config']['train'][k]!=cfg['train'][k] for k in budgets):
            raise ValueError('Training settings changed. Use --resume for a compatible longer run, or a new --dir-out / --replace for a different experiment.')
        if rank == 0: log('Reusing model/flux.pt; --resume continues training, --replace retrains.')
        if distributed: dist.destroy_process_group()
        return
    base = FluxModel(**spec).to(device)
    tc = cfg['train']
    method=tc.get('ehr_initialization','local_transition')
    if method not in ('local_transition','random'):
        raise ValueError('train.ehr_initialization must be local_transition or random')
    if not resume and method=='local_transition' and rank==0:
        initialize_embeddings(base,cfg,meta)
    scheduled_learning_rate(tc,1)
    optimizer = torch.optim.AdamW(base.parameters(), lr=float(tc['learning_rate']), weight_decay=float(tc['weight_decay']))
    start_epoch = start_batch = step = 0
    best = float('inf'); stale = 0
    if resume:
        saved = torch_load(last_file)
        if saved['data_signature'] != signature or saved['spec'] != spec:
            raise ValueError('Cannot resume with different input schema or model configuration')
        if saved['world_size'] != world:
            raise ValueError('Exact resume requires the original GPU count; use --replace to retrain at another count')
        if saved['resume_contract'] != resume_contract(cfg):
            raise ValueError('Cannot exactly resume with changed seed, windows, minibatches or optimizer settings; use --replace or a new output directory')
        base.load_state_dict(saved['model']); optimizer.load_state_dict(saved['optimizer'])
        # Optimizer.load_state_dict places moments and the Adam step counter
        # according to the selected implementation (including CPU step tensors).
        start_epoch, start_batch, step = saved['epoch'], saved['next_batch'], saved['step']
        best, stale = saved['best'], saved['stale']
        restore_rng(saved['rng'][rank])
        if rank == 0: log(f'Resumed optimizer step {step}, epoch {start_epoch}, next minibatch {start_batch}.')
    from model import enable
    if not distributed: enable(base)
    wrapped = torch.nn.parallel.DistributedDataParallel(base, device_ids=[device.index], find_unused_parameters=True) if distributed else base
    train = CohortDataset(cfg, 'train', mode='pretrain', max_nodes=cfg['data']['max_nodes'], compact_numeric=True)
    validation = CohortDataset(cfg, 'validation', mode='pretrain', max_nodes=cfg['data']['max_nodes'], compact_numeric=True)
    if not len(train) or not len(validation): raise ValueError('Training or validation cohort is empty')
    sampler = torch.utils.data.distributed.DistributedSampler(train, num_replicas=world, rank=rank, seed=int(cfg['seed'])) if distributed else None
    validation_limit=len(validation)
    if int(tc['validation_batches']):
        validation_limit=min(validation_limit,int(tc['validation_batches'])*int(tc['batch_size']))
    # Non-padding shards: every selected validation person is counted exactly once.
    valid_loader = make_loader(validation,tc['batch_size'],tc['workers'],
        sampler=range(rank,validation_limit,world),seed=int(cfg['seed']),
        prefetch_factor=tc.get('prefetch_factor',2))
    max_steps = int(tc['max_steps']); accumulation = int(tc['accumulation_steps'])
    if max_steps < 1 or accumulation < 1: raise ValueError('max_steps and accumulation_steps must be positive')
    if min(int(tc['validate_every']), int(tc['epochs']), int(tc['patience'])) < 1:
        raise ValueError('validate_every, epochs and patience must be positive')
    if rank == 0:
        log(f'World model: {len(train):,} train participants; {sum(p.numel() for p in base.parameters()):,} parameters; {device}; effective batch {int(tc["batch_size"])*accumulation*world}')
        log('Recurrent state, attained age and RK4 integration use float32 to preserve small time increments.')
    history = outdir(cfg,'logs/main')/'train.tsv'
    if rank == 0 and (replace or not history.exists()): history.write_text('step\tepoch\ttrain_loss\tvalidation_loss\tseconds\n')
    tick = time.time(); stop = step >= max_steps or stale >= int(tc['patience']); recent = []
    timed_step, interval_start = step, time.perf_counter()
    loader_wait = 0.0
    group_losses = []
    for epoch in range(start_epoch, int(tc['epochs'])):
        if stop: break
        train.set_epoch(epoch)
        if sampler is not None: sampler.set_epoch(epoch)
        loader = make_loader(train, tc['batch_size'], tc['workers'], shuffle=True, sampler=sampler,
                             seed=int(cfg['seed'])+epoch, skip_batches=start_batch,
                             prefetch_factor=tc.get('prefetch_factor',2))
        epoch_batches = start_batch + len(loader)
        optimizer.zero_grad(set_to_none=True); base.train()
        batches = iter(loader)
        for batch_index in range(start_batch, epoch_batches):
            load_start = time.perf_counter()
            batch = next(batches)
            loader_wait += time.perf_counter() - load_start
            batch = to_device(batch, device)
            result = wrapped(batch, sample=True, return_sequence=False)
            loss = result['loss']
            # The last partial group is normalized by its actual microbatch count.
            group_start = (batch_index//accumulation)*accumulation
            group_size = min(accumulation, epoch_batches-group_start)
            (loss/group_size).backward()
            group_losses.append(loss.detach())
            update = (batch_index+1)%accumulation == 0 or batch_index+1 == epoch_batches
            if not update: continue
            losses = torch.stack(group_losses).cpu().tolist()
            if not all(map(math.isfinite, losses)):
                raise RuntimeError(f'Non-finite world-model loss at optimizer step {step}')
            recent.extend(losses)
            group_losses.clear()
            current_lr=scheduled_learning_rate(tc,step+1)
            for group in optimizer.param_groups: group['lr']=current_lr
            nn.utils.clip_grad_norm_(base.parameters(), float(tc['gradient_clip']))
            optimizer.step(); optimizer.zero_grad(set_to_none=True); step += 1
            validate = (step%int(tc['validate_every']) == 0 or step >= max_steps or
                        (epoch+1==int(tc['epochs']) and batch_index+1==epoch_batches))
            if rank == 0 and (validate or step % 10 == 0):
                if device.type == 'cuda': torch.cuda.synchronize(device)
                now = time.perf_counter()
                log(f'train timing through step {step}: {(now-interval_start)/(step-timed_step):.2f} s/update over {step-timed_step} updates (training only); host wait for DataLoader={loader_wait/(step-timed_step):.2f} s/update')
                loader_wait = 0.0
                timed_step, interval_start = step, now
            if validate:
                validate_start = time.perf_counter()
                if distributed: dist.barrier()
                val = validation_loss(base,valid_loader,device,0,distributed=distributed)
                validation_seconds = time.perf_counter() - validate_start
                improved = val < best
                best, stale = (val,0) if improved else (best,stale+1)
                states = [None]*world
                if distributed: dist.all_gather_object(states, rng_state())
                else: states[0] = rng_state()
                saved = dict(model=base.state_dict(), optimizer=optimizer.state_dict(), spec=spec,
                    data_signature=signature, step=step, epoch=epoch, next_batch=batch_index+1,
                    best=best, stale=stale, rng=states, world_size=world, config=cfg,
                    resume_contract=resume_contract(cfg))
                if rank == 0:
                    atomic_checkpoint(saved, last_file)
                    if improved: atomic_checkpoint(saved, best_file)
                    average = float(np.mean(recent))
                    with history.open('a') as handle: handle.write(f'{step}\t{epoch}\t{average:.8g}\t{val:.8g}\t{time.time()-tick:.2f}\n')
                    log(f'train step {step}/{max_steps}; loss={average:.4f}; validation={val:.4f}; best={best:.4f}; validation_seconds={validation_seconds:.1f}')
                recent = []
                if distributed: dist.barrier()
                interval_start = time.perf_counter()
            stop = step >= max_steps or stale >= int(tc['patience'])
            if stop: break
        start_batch = 0
    if not best_file.exists(): raise RuntimeError('No checkpoint produced; increase train.epochs or inspect next-event targets')
    if rank == 0:
        from submission_io import atomic_json
        atomic_json(done,dict(step=step, best_validation_loss=best))
    if distributed: dist.destroy_process_group()


def load_world(cfg, requested_device='auto'):
    device = choose_device(requested_device)
    torch.set_num_threads(int(cfg['resources']['cores']))
    folder = Path(cfg['paths']['out'])/'main/models'
    if not (folder/'training.complete.json').exists():
        raise ValueError('World model training is incomplete. Run train to finish it.')
    saved = torch_load(folder/'flux.pt')
    meta = load_meta(cfg)
    if saved['data_signature'] != data_signature(meta): raise ValueError('World-model checkpoint does not match the prepared data')
    model = FluxModel(**saved['spec']).to(device)
    model.load_state_dict(saved['model']); model.eval()
    from model import enable
    enable(model)
    return model, meta, device


def risk_cache(cfg, split):
    folder = Path(cfg['paths']['out'])/'main/data'/f'risk_{split}'
    manifest = json.loads((folder/'index.json').read_text())
    arrays = {name: np.load(folder/f'{name}.npy', mmap_mode='r') for name in manifest['arrays']}
    return arrays, manifest


def state_cache_key(cfg):
    return digest(dict(model=file_digest(Path(cfg['paths']['out'])/'main/models/flux.pt'),
        data=cfg['data'], horizon=cfg['readout']['horizon_years']))


@torch.no_grad()
def extract_states(cfg, requested_device='auto', *, replace=False):
    model, meta, device = load_world(cfg, requested_device)
    key = state_cache_key(cfg)
    for split in ('train','validation','test'):
        folder = outdir(cfg, f'main/data/risk_{split}')
        if (folder/'index.json').exists() and not replace:
            previous = json.loads((folder/'index.json').read_text())
            if previous['key'] == key: continue
        dataset = CohortDataset(cfg,split,mode='risk',horizon_years=cfg['readout']['horizon_years'],compact_numeric=True)
        n, d = len(dataset), len(dataset.endpoint_names)
        if not n: raise ValueError(f'No eligible {split} risk landmarks; inspect min_clinical_days and landmark settings')
        (folder/'index.json').unlink(missing_ok=True)
        shapes = {'features':((n,model.state_dim),'float32'), 'event_time':((n,d),'float32'),
                  'risk_mask':((n,d),'bool'), 'exit_time':((n,),'float32'), 'death_time':((n,),'float32'),
                  'landmark_day':((n,),'int32'), 'eid':((n,),'U32')}
        arrays = {name: np.lib.format.open_memmap(folder/f'{name}.npy',mode='w+',dtype=dtype,shape=shape)
                  for name,(shape,dtype) in shapes.items()}
        loader = make_loader(dataset,cfg['readout']['state_batch_size'],cfg['train']['workers'])
        offset = 0
        for batch in loader:
            count = len(batch['eid'])
            state = model.encode_history(to_device(batch,device),sample=False,
                                         chunk_size=cfg['readout']['history_chunk_size'])
            arrays['features'][offset:offset+count] = model.state_features(state).cpu().numpy()
            arrays['eid'][offset:offset+count] = batch['eid']
            for source,target in (('event_times','event_time'),('risk_mask','risk_mask'),('exit_time','exit_time'),
                                 ('death_time','death_time'),('landmark_day','landmark_day')):
                arrays[target][offset:offset+count] = batch[source].numpy()
            offset += count
            if offset%10000 < count: log(f'Frozen states {split}: {offset:,}/{n:,}')
        for value in arrays.values(): value.flush()
        manifest = dict(key=key,n=n,endpoint_names=dataset.endpoint_names,arrays=list(arrays),
                        horizon_years=cfg['readout']['horizon_years'],complete_history=True)
        (folder/'index.json').write_text(json.dumps(manifest,indent=2)+'\n')
        log(f'Frozen states {split}: {n:,}; every observation at/before each landmark included')


def _state_moments(array, block=8192):
    total = np.zeros(array.shape[1],np.float64); squares = total.copy(); n = len(array)
    for i in range(0,n,block):
        x = np.asarray(array[i:i+block],dtype=np.float64)
        total += x.sum(0); squares += np.square(x).sum(0)
    mean = total/max(n,1)
    std = np.sqrt(np.maximum(squares/max(n,1)-mean**2,1e-8))
    return mean.astype('float32'), std.astype('float32')


def _outcome_counts(arrays, horizon):
    d = arrays['event_time'].shape[1]
    cases = np.zeros(d,np.int64); counts=cases.copy()
    for i in range(0,len(arrays['features']),8192):
        mask = arrays['risk_mask'][i:i+8192]
        cases += ((arrays['event_time'][i:i+8192] <= horizon)&mask).sum(0)
        counts += mask.sum(0)
    return cases, counts


def fit_readout(cfg, requested_device='auto', *, replace=False):
    device = choose_device(requested_device)
    if device.type!='cuda':raise RuntimeError('HealthFlux readout training requires CUDA')
    extract_states(cfg,requested_device,replace=replace)
    seed_all(int(cfg['seed']))
    train, tm = risk_cache(cfg,'train'); valid, vm = risk_cache(cfg,'validation')
    rc = cfg['readout']; horizon=float(rc['horizon_years'])
    if min(int(rc[k]) for k in ('batch_size','epochs','patience','min_cases')) < 1:
        raise ValueError('Readout batch_size, epochs, patience and min_cases must be positive')
    if not math.isfinite(horizon) or horizon <= 0 or float(rc['positive_weight_cap']) < 1:
        raise ValueError('Readout horizon must be positive and positive_weight_cap must be at least 1')
    key = digest(dict(states=tm['key'],readout=rc,seed=cfg['seed'])); target = outdir(cfg,'main/models')/'readout.pt'
    if target.exists() and target.with_suffix('.complete').is_file() and not replace:
        saved = torch_load(target)
        if saved.get('key') != key: raise ValueError('Readout configuration changed. Use --replace or a new output directory.')
        log('Reusing main/models/readout.pt')
    else:
        target.with_suffix('.complete').unlink(missing_ok=True)
        mean,std = _state_moments(train['features'])
        positive,total = _outcome_counts(train,horizon)
        eligible = (positive >= int(rc['min_cases'])) & (total-positive >= int(rc['min_cases']))
        if not eligible.any(): raise ValueError('No endpoints have enough training cases and controls for the risk readout')
        ratio=np.clip((total-positive)/np.maximum(positive,1),1,float(rc['positive_weight_cap']))
        d = len(positive)
        head=RiskHead(len(mean),d,hidden_dim=rc['hidden_dims'],dropout=rc['dropout']).to(device)
        prevalence=np.clip(positive/np.maximum(total,1),1e-5,1-1e-5)
        with torch.no_grad(): head.net[-1].bias.copy_(torch.as_tensor(np.log(prevalence/(1-prevalence)),dtype=torch.float32,device=device))
        optimizer=torch.optim.AdamW(head.parameters(),lr=float(rc['learning_rate']),weight_decay=float(rc['weight_decay']))
        pos_weight=torch.as_tensor(ratio,dtype=torch.float32,device=device)
        active=torch.as_tensor(eligible,device=device)
        rng=np.random.default_rng(int(cfg['seed'])); batch_size=int(rc['batch_size'])
        best=float('inf'); stale=0
        history=outdir(cfg,'logs/main')/'readout.tsv'; history.write_text('epoch\ttrain_loss\tvalidation_loss\n')

        def batches(arrays,indices,training):
            loss_sums=torch.zeros(d,dtype=torch.float64,device=device)
            counts_sum=torch.zeros(d,dtype=torch.long,device=device)
            for start in range(0,len(indices),batch_size):
                ix=indices[start:start+batch_size]
                x=torch.as_tensor((arrays['features'][ix]-mean)/std,device=device)
                y=torch.as_tensor((arrays['event_time'][ix]<=horizon).astype('float32'),device=device)
                mask=torch.as_tensor(np.array(arrays['risk_mask'][ix]),device=device)&active
                logits=head(x)
                loss_element=F.binary_cross_entropy_with_logits(logits,y,pos_weight=pos_weight,reduction='none')
                # Endpoint-balanced mean: each supported endpoint has equal weight.
                counts=mask.sum(0); support=counts>0
                if not bool(support.any()): continue
                loss=((loss_element*mask).sum(0)[support]/counts[support]).mean()
                if not bool(torch.isfinite(loss)):
                    raise RuntimeError('Non-finite readout loss; inspect cached features and normalization')
                if training:
                    optimizer.zero_grad(set_to_none=True); loss.backward()
                    nn.utils.clip_grad_norm_(head.parameters(),1.0); optimizer.step()
                loss_sums+=(loss_element.detach()*mask).sum(0).to(torch.float64)
                counts_sum+=counts
            supported=counts_sum>0
            if not bool(supported.any()):
                raise ValueError('No eligible readout labels in this split after training-endpoint filtering')
            # Aggregate once across people: validation must not depend on where
            # batches happened to divide an endpoint's eligible participants.
            return float((loss_sums[supported]/counts_sum[supported]).mean())

        for epoch in range(int(rc['epochs'])):
            head.train(); train_loss=batches(train,rng.permutation(len(train['features'])),True)
            head.eval()
            with torch.no_grad(): val_loss=batches(valid,np.arange(len(valid['features'])),False)
            with history.open('a') as handle: handle.write(f'{epoch}\t{train_loss:.8g}\t{val_loss:.8g}\n')
            log(f'readout epoch {epoch+1}; train={train_loss:.4f}; validation={val_loss:.4f}; endpoints={eligible.sum()}/{d}')
            if val_loss<best:
                best=val_loss; stale=0
                saved=dict(model=head.state_dict(),state_mean=mean,state_std=std,eligible=eligible,
                    config=rc,endpoint_names=tm['endpoint_names'],key=key,states_key=tm['key'],positive_weight=ratio,
                    epoch=epoch,validation_loss=val_loss,horizon_years=horizon,
                    estimand='recorded_incidence',
                    label_policy='No recorded endpoint event within horizon is a control; short follow-up is retained')
                atomic_checkpoint(saved,target)
            else: stale+=1
            if stale>=int(rc['patience']): break
        saved=torch_load(target)
        target.with_suffix('.complete').write_text(key+'\n')
    head=RiskHead(len(saved['state_mean']),len(saved['endpoint_names']),hidden_dim=saved['config']['hidden_dims'],dropout=saved['config']['dropout']).to(device)
    head.load_state_dict(saved['model']); head.eval()
    folder=outdir(cfg,'main')
    for split in ('validation','test'):
        arrays,manifest=risk_cache(cfg,split)
        pred=np.lib.format.open_memmap(folder/f'flux.{split}.npy',mode='w+',dtype='float32',
                                      shape=arrays['event_time'].shape)
        with torch.no_grad():
            for start in range(0,len(pred),int(rc['batch_size'])):
                x=(arrays['features'][start:start+int(rc['batch_size'])]-saved['state_mean'])/saved['state_std']
                prob=torch.sigmoid(head(torch.as_tensor(x,device=device))).cpu().numpy()
                prob[:,~saved['eligible']]=np.nan
                pred[start:start+len(prob)]=prob
        pred.flush()
    (folder/'flux.prediction.json').write_text(json.dumps(dict(endpoint_names=saved['endpoint_names'],
        states_key=saved['states_key'],readout_key=saved['key'],readout_sha256=file_digest(target),
        horizon_years=horizon,score_kind='weighted_bce_probability',eligible=saved['eligible'].tolist(),
        note='Positive-weighted BCE outputs are not assumed calibrated. Brier/calibration are reported without post-hoc correction.'),indent=2)+'\n')


# Local EHR initialization and held-out next-event / interval evaluation.
import sqlite3

import pandas as pd


def initialize_embeddings(base,cfg,meta):
    """Factor training-only adjacent-day transition probabilities for EHR initialization."""
    from sklearn.utils.extmath import randomized_svd
    token={name:i for i,name in enumerate(meta['vocab'])}
    counts=np.zeros((len(token),len(token)),np.float64)
    db=outdir(cfg,'main/data')/'cohort.sqlite'
    transitions=0
    with sqlite3.connect(f'file:{db}?mode=ro',uri=True) as conn:
        rows=conn.execute("""SELECT p.eid,e.day,e.code FROM participants p
            JOIN events e ON e.eid=p.eid WHERE p.split='train' ORDER BY p.eid,e.day,e.code""")
        for _,person in itertools.groupby(rows,key=lambda r:r[0]):
            previous=[token['<START>']]
            for _,day in itertools.groupby(person,key=lambda r:r[1]):
                current=sorted({token.get(r[2],token['<UNK>']) for r in day})
                counts[np.ix_(previous,current)] += 1.0/(len(previous)*len(current))
                previous=current
                transitions+=1
    source=counts.sum(axis=1)
    target=counts.sum(axis=0)
    if transitions==0:
        raise ValueError('No training clinical events for EHR initialization')
    # Truncated SVD of the positive pointwise mutual information matrix.
    lift=np.divide(counts*counts.sum(),source[:,None]*target[None,:],
                   out=np.zeros_like(counts),where=(source[:,None]*target[None,:])>0)
    width=min(len(token),base.embedding_dim)
    left,sv,right=randomized_svd(np.log(np.maximum(lift,1)),n_components=width,random_state=int(cfg['seed']))
    # A terminal token can have only incoming events. Include its context embedding.
    emb=(left+right.T)*np.sqrt(sv)
    norms=np.linalg.norm(emb,axis=1)
    used=(norms>1e-8) & ((source+target)>0)
    used[0]=False
    emb[used] *= np.sqrt(width)/norms[used,None]
    indices=np.flatnonzero(used)
    with torch.no_grad():
        base.token_embedding.weight[indices,:width]=torch.as_tensor(emb[used],device=base.device,dtype=base.dtype)
    log(f'EHR initialization: {transitions:,} training clinical days, {len(indices)} token embeddings')


@torch.inference_mode()
def heldout_dynamics(cfg,device):
    from data import CohortDataset
    model,meta,dev=load_world(cfg,device)
    ds=CohortDataset(cfg,'test',mode='pretrain',max_nodes=cfg['data']['max_nodes'],compact_numeric=True)
    loader=make_loader(ds,cfg['readout']['state_batch_size'],cfg['train']['workers'])
    totals=np.zeros((3,3))
    for batch in loader:
        b=to_device(batch,dev)
        out=model(b,sample=False)
        m=out['label_mask']
        if not m.any(): continue
        logits=out['logits'][m].clone()
        logits[:,[0,2]]=torch.finfo(logits.dtype).min
        ce=F.cross_entropy(logits,b['next_event'][m],reduction='none')
        actual=b['next_dt'][m]
        error=(torch.expm1(out['time_prediction'][m])-actual).abs()*365.25
        masks=[torch.ones_like(actual,dtype=torch.bool),actual<1,actual>=5]
        for i,mask in enumerate(masks):
            totals[i]+=np.array([int(mask.sum()),float(ce[mask].sum()),float(error[mask].sum())])
    rows=[dict(gap=tag,targets=int(n),next_event_ce=ce/n if n else np.nan,
               timing_mae_days=mae/n if n else np.nan) for tag,(n,ce,mae) in zip(['all','under_1y','at_least_5y'],totals)]
    pd.DataFrame(rows).to_csv(outdir(cfg,'main')/'next_event.tsv',sep='\t',index=False)
