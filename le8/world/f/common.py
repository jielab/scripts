"""Small shared runtime utilities. No data or GPU access on import."""
from __future__ import annotations

# Common
import copy
import hashlib
import json
import math
import os
from pathlib import Path
import random
import time

OUTPUT_FORMAT = 2
ROOT = Path(__file__).resolve().parents[1]
import sys
sys.path.append(str(ROOT.parents[1] / "0f"))
from ygb_followup import resolve_followup, validate_record
from workflow_cpu import core_budget, worker_cores
from workflow_paths import resolved_table


def merge(left, right):
    result = copy.deepcopy(left)
    for key, value in right.items():
        if isinstance(value, dict) and isinstance(result.get(key), dict):
            result[key] = merge(result[key], value)
        else:
            result[key] = copy.deepcopy(value)
    return result


def load_config(path=None, *, overrides=None):
    import yaml
    fu = resolve_followup()
    with open(ROOT / 'config/flux.yml') as handle:
        cfg = yaml.safe_load(handle)
    validate_record(cfg, "data", "admin_end", fu)
    if path and Path(path).resolve() != (ROOT / 'config/flux.yml').resolve():
        with open(path) as handle:
            supplied = yaml.safe_load(handle) or {}
        validate_record(supplied, "data", "admin_end", fu)
        cfg = merge(cfg, supplied)
    if overrides is not None:
        if not isinstance(overrides, dict):
            raise ValueError('Configuration overrides must be a YAML mapping')
        validate_record(overrides, "data", "admin_end", fu)
        cfg = merge(cfg, overrides)
    for key, value in resolved_table().items():
        os.environ.setdefault(key, value)
    os.environ.setdefault('FLUX_GPU_QUEUE', '2v100-32-e5')

    def expand(value):
        if isinstance(value, dict): return {k: expand(v) for k, v in value.items()}
        if isinstance(value, list): return [expand(v) for v in value]
        if isinstance(value, str): return os.path.expandvars(os.path.expanduser(value))
        return value
    cfg = expand(cfg)
    workers = cfg.setdefault('train', {}).setdefault('workers', 4)
    if isinstance(workers, bool) or not isinstance(workers, int) or workers < 0:
        raise ValueError('train.workers must be a nonnegative integer')
    prefetch = cfg['train'].setdefault('prefetch_factor', 2)
    if isinstance(prefetch, bool) or not isinstance(prefetch, int) or prefetch < 1:
        raise ValueError('train.prefetch_factor must be a positive integer')
    cfg['resources'].setdefault('cores', core_budget())
    cfg["data"]["admin_end"] = fu["date"]
    cfg["followup_provenance"] = fu
    for key in ('ygb', 'out'):
        cfg['paths'][key] = str(Path(cfg['paths'][key]).resolve())
    return cfg


def validate_resources(resources):
    for key in ('cores', 'gpus'):
        try:
            value = float(resources[key])
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError(f'resources.{key} must be a positive finite number') from exc
        if not math.isfinite(value) or value <= 0:
            raise ValueError(f'resources.{key} must be a positive finite number')
        if key in ('cores', 'gpus') and not value.is_integer():
            raise ValueError(f'resources.{key} must be a positive integer')
        resources[key] = int(value) if key in ('cores', 'gpus') else value


def save_config(cfg, path):
    import yaml
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    from tempfile import NamedTemporaryFile
    with NamedTemporaryFile('w', dir=path.parent, delete=False) as stream:
        yaml.safe_dump(cfg,stream,sort_keys=False)
    Path(stream.name).replace(path)


def log(message):
    print(time.strftime('[%Y-%m-%d %H:%M:%S]'), message, flush=True)


def outdir(cfg, sub=''):
    p = Path(cfg['paths']['out']) / sub
    p.mkdir(parents=True, exist_ok=True)
    return p


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, default=str).encode()).hexdigest()


# Shared helper; keep the existing project API and checksum format.
import sys as _digest_sys
from pathlib import Path as _DigestPath
_digest_sys.path.append(str(_DigestPath(__file__).resolve().parents[3] / '0f'))
from file_digest import sha256_file as _shared_sha256_file

def file_digest(path):
    return _shared_sha256_file(path)


def seed_all(seed):
    import numpy as np
    import torch
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available(): torch.cuda.manual_seed_all(seed)


def choose_device(requested):
    import torch
    if requested == 'gpu' and not torch.cuda.is_available():
        raise RuntimeError('GPU explicitly requested but CUDA is unavailable in this allocation. Check the wheel, driver and LSF GPU request.')
    return torch.device('cuda' if requested != 'cpu' and torch.cuda.is_available() else 'cpu')


def to_device(value, device):
    import torch
    if isinstance(value, torch.Tensor): return value.to(device, non_blocking=True)
    if isinstance(value, dict): return {k: to_device(v, device) for k, v in value.items()}
    return value


def torch_load(path, device='cpu'):
    # Only load checkpoints created in this trusted local workflow.
    import torch
    return torch.load(path, map_location=device, weights_only=False)


def atomic_checkpoint(value, path):
    import torch
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + '.tmp')
    torch.save(value, tmp)
    tmp.replace(path)


# LSF command files with stable names and the repository's ID-based dependencies.
import re
import shlex

from lsf_submit import submit_graph
from submission_io import atomic_json
from workflow_lock import file_lock

def receipt_lock(path):
    # All LSF nodes use a stable inode outside the analysis directory.
    key = digest(str(Path(path).resolve()))
    root = Path(path).resolve().parents[1]
    anchor=next((p.parent for p in (root,*root.parents) if p.name=='le8'), root.parent)
    folder = Path(os.getenv('LE8_LOCK_DIR', str(anchor/'.locks')))
    folder.mkdir(mode=0o700, parents=True, exist_ok=True)
    return file_lock(folder/('flux-'+key), wait=False)


STAGES = ('prepare', 'train', 'readout', 'evaluate', 'baseline', 'dynamics', 'blackout', 'rollout')
PARENTS = {'train': ['prepare'], 'readout': ['train'], 'evaluate': ['readout'],
           'baseline': ['readout'], 'evaluate-baseline': ['readout'], 'dynamics': ['train'], 'blackout': ['readout'], 'rollout': ['readout'],
           'ablate': ['train']}
GPU = {'dynamics', 'train', 'readout', 'blackout', 'rollout', 'ablate', 'demo'}


def selected(args):
    if args.stage != 'run':
        return [args.stage]
    stages = list(STAGES)
    if not args.no_ablation:
        stages.append('ablate')
    return stages


def require_fresh_run(cfg):
    root = Path(cfg['paths']['out'])
    # A --plan-only invocation may already have created command files and log directories.
    occupied = any((root / name).exists() for name in ('main', 'ablation', 'paper/main', 'jobs/analysis.yml'))
    if occupied or any((root / 'jobs').glob('*.json')):
        raise ValueError(f'Analysis outputs already exist in {root}. Start ./2.flux.sh run in a fresh analysis directory.')


def plan(cfg, args, mode):
    stages = selected(args)
    # One CPU allocation for the two endpoint-scoring passes. Keep the heavy
    # GPU analyses independent; neither CPU scoring pass gates them.
    cpu_pair = args.stage == 'run' and 'evaluate' in stages and 'baseline' in stages
    if cpu_pair:
        stages = ['evaluate-baseline' if s == 'evaluate' else s for s in stages if s != 'baseline']
    tasks = []
    for stage in stages:
        gpu = stage in GPU and args.device != 'cpu'
        r = cfg['resources']
        cores = min(r['gpu_cores'], r['cores']) if gpu else r['cores']
        queue = str(r['gpu_queue'] if gpu else r['cpu_queue'])
        memory_gib = None
        if stage == 'prepare':
            cores = min(cores, int(r.get('prepare_cores', 8)))
            queue = str(r.get('prepare_queue', queue))
            memory_gib = int(r.get('prepare_memory_gib', 32))
            if cores < 1 or memory_gib < 1:
                raise ValueError('prepare cores and memory must be positive')
        if queue == 'auto':
            queue = os.environ.get('HPC_CPU_QUEUE', '33')
        if not re.fullmatch(r'[\w.-]+', queue):
            raise ValueError('Invalid queue name')
        prefix = 'paper/' if stage == 'paper' else ''
        logs = outdir(cfg, prefix + 'logs')
        jobs = outdir(cfg, prefix + 'jobs')
        name = 'le8.flux.' + stage
        device = ('gpu' if gpu else 'cpu') if mode == 'hpc' else args.device
        command = [sys.executable, str(ROOT/'f/flux.py'), stage, '--worker',
                   '--device', device, '--machine', 'local', '--cores', str(cores),
                   '--settings-json', json.dumps(cfg, separators=(',', ':'))]
        if args.replace:
            command.append('--replace')
        if args.resume and stage == 'train':
            command.append('--resume')
        lines = ['#!/usr/bin/env bash', f'#BSUB -J {name}', f'#BSUB -q {queue}', f'#BSUB -n {cores}',
                 '#BSUB -R "span[hosts=1]"', f'#BSUB -o "{logs}/{stage}.%J.out"',
                 f'#BSUB -e "{logs}/{stage}.%J.err"']
        if memory_gib is not None:
            lines[4] = f'#BSUB -R "span[hosts=1] rusage[mem={memory_gib}GB/host]"'
        if gpu:
            n = r['gpus'] if stage in ('train','ablate','demo') else 1
            lines.append(f'#BSUB -gpu "num={n}"')
        threads = 1 if stage == 'prepare' else cores
        lines += ['set -euo pipefail', 'cd ' + shlex.quote(str(ROOT)),
                  f'export WORKFLOW_CORES={cores} OMP_NUM_THREADS={threads} MKL_NUM_THREADS={threads} OPENBLAS_NUM_THREADS={threads} NUMEXPR_NUM_THREADS={threads}',
                  'export PYTHONDONTWRITEBYTECODE=1', 'exec ' + shlex.join(command)]
        path = jobs / (stage + '.cmd')
        tmp = path.with_suffix('.tmp')
        tmp.write_text('\n'.join(lines) + '\n')
        tmp.replace(path)
        parents = [s for s in PARENTS.get(stage, []) if s in stages]
        tasks.append(dict(key=stage,path=path,depends=[(s,'done') for s in parents]))
        print(f'{name}: {path}  after {", ".join(parents) or "—"}', flush=True)
    return tasks


def schedule(cfg, args, mode):
    directory = outdir(cfg, 'paper/jobs' if args.stage == 'paper' else 'jobs')
    receipt = directory / (args.stage + '.json')
    # The shell scripts get read by bsub at submission. The resolved scientific
    # config is inside each script, so later plan-only calls cannot change it.
    with receipt_lock(outdir(cfg,'jobs') / 'dispatch.json'):
        saved = json.loads(receipt.read_text()) if receipt.is_file() else {}
        if any(row.get('output_format') != OUTPUT_FORMAT for row in saved.values()):
            raise ValueError(f'{receipt} belongs to a different flux release. Use a fresh analysis directory.')
        if args.stage == 'run' and not saved:
            require_fresh_run(cfg)
        tasks = plan(cfg, args, mode)
        if args.plan_only:
            return
        # Recover a partially acknowledged chain before starting a new submission.
        import hashlib
        for task in tasks:
            task['sha256'] = hashlib.sha256(task['path'].read_bytes()).hexdigest()
        confirmed = {k: row for k, row in saved.items() if row.get('status') == 'submitted'}
        if args.stage == 'run':
            planned = {task['key']: task['sha256'] for task in tasks}
            if any(k not in planned or planned[k] != row.get('command_sha256') for k,row in saved.items()):
                raise ValueError('A different analysis was submitted in this directory. Use a fresh analysis directory.')
            if len(confirmed) == len(tasks):
                print('Analysis already submitted. See ' + str(receipt))
                return
        elif confirmed:
            import subprocess
            ids = [row['job_id'] for row in confirmed.values()]
            check = subprocess.run(['bjobs','-a','-noheader','-o','stat', *map(str,ids)],
                                   text=True, capture_output=True)
            if set(check.stdout.split()) & {'PEND','RUN','WAIT','PSUSP','USUSP','SSUSP','UNKWN','ZOMBI'}:
                print('This workflow already has active jobs. See ' + str(receipt))
                return
            if check.returncode and 'not found' not in check.stderr.lower():
                raise RuntimeError('Cannot verify previous job status: ' + check.stderr)
            saved = {}
        def persist(key, row):
            saved[key] = dict(row, output_format=OUTPUT_FORMAT)
            atomic_json(receipt, saved)
        os.environ.pop('WORKFLOW_JOB_NAME', None)  # Keep the distinct per-stage LSF names.
        submit_graph(tasks, saved, persist=persist, receipt=receipt)
