#!/usr/bin/env bash
# Optional LSF launcher for the LE8-Former release. No changes to shared 0f/.
set -euo pipefail
umask 077
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
case ${1:-help} in
  help|-h|--help)
    cat <<'HELP'
  bash le8.v100.sh check [--flux-root DIR]   Read-only Flux input and benchmark check
  bash le8.v100.sh run --plan-only           Inspect resources without submitting
  bash le8.v100.sh run                       All traits. Only CVD neural jobs use GPUs
  bash le8.v100.sh run --traits cvd_cad,cvd_afib,stroke_i
  bash le8.paper.sh run                      After completion, select the same traits
Pass normal le8.sh run options except --submit, --queue, --cores, --former-device.
Defaults: one V100 and 8 CPUs per CVD job, queue 2v100-32-e5. Other jobs: 24 CPUs, queue 38.
LE8_TORCH_PYTHON overrides /work/sph-huangj/.conda/envs/ai/bin/python for PyTorch only.
HELP
    exit 0 ;;
  __gpu)
    # On the allocated host, test the real network and a backward pass before cohort work.
    shift
    export LE8_TORCH_PYTHON=${1:?missing torch interpreter}
    shift
    export PYTHONDONTWRITEBYTECODE=1
    "$LE8_TORCH_PYTHON" - "$here/f" <<'GPU'
import sys
sys.path.insert(0,sys.argv[1])
from former_net import LE8Former,torch
if not torch.cuda.is_available():
    sys.exit('No CUDA device in the allocation. Check LSF GPU assignment and the ai environment.')
print('[LE8-Former] GPU:',torch.cuda.get_device_name(0),'torch:',torch.__version__,
      'CUDA:',torch.version.cuda,'Python:',sys.executable,flush=True)
net=LE8Former([1]*8,2,True,2,2,1).cuda()
def x(p):
    return torch.ones(4,p,device="cuda")
z=net(x(8),x(2),x(1),x(2),x(2),x(1),x(1))
z.sum().backward()
torch.cuda.synchronize()
if not torch.isfinite(z).all().item():
    sys.exit('CUDA preflight failed: non-finite LE8-Former output')
print('[LE8-Former] CUDA forward and backward OK',flush=True)
GPU
    exec bash "$here/le8.sh" "$@" ;;
  run|check) ;;
  *) echo 'Use check, run or --help.' >&2; exit 2 ;;
esac
[[ -f "$here/f/former_net.py" && -f "$here/le8.sh" ]] || {
  echo 'Install this launcher beside le8.sh from the LE8-Former release.' >&2; exit 2; }
export PYTHONDONTWRITEBYTECODE=1
exec "${LE8_PYTHON:-python3}" - "$here" "$@" <<'PY'
import json,os,sys,shlex,shutil,sqlite3,subprocess,csv
from pathlib import Path
from contextlib import closing
root=Path(sys.argv[1])
action=sys.argv[2]
args=sys.argv[3:]
preview='--plan-only' in args
args=[s for s in args if s!='--plan-only']
for s in args:
    if s.split('=',1)[0] in {'--submit','--queue','--cores','--former-device','--_worker','--help','-h'}:
        sys.exit('Launcher controls scheduling. See bash le8.v100.sh --help')
if action=='check' and preview:
    sys.exit('Use check alone, or run --plan-only')
# Use one identical scientific configuration on every worker, including CPU-only traits.
# Only the three CVD analyses call former.run. Mixed former_device receipts cannot be pooled.
common=['run','--submit','hpc','--former-device','cuda',*args]
entry=['bash',str(root/'le8.sh')]
plan=json.loads(subprocess.check_output(entry+common+['--plan-only'],text=True))
flux=Path(plan['flux_root'])
def check_flux():
    data=flux if (flux/'cohort.sqlite').is_file() else flux/'main/data'
    base=data.parents[1] if data.parts[-2:]==('main','data') else flux
    path=data/'cohort.sqlite'
    print('[Flux] checking',path,flush=True)
    for f in [path,data/'meta.json']:
        if not f.is_file() or not f.stat().st_size:
            sys.exit('Missing or empty: '+str(f))
    mode=json.loads((data/'meta.json').read_text()).get('event_source_mode')
    if mode not in ('hospital_episode_records','dated_long_events'):
        sys.exit('Event history unavailable. event_source_mode='+str(mode))
    with closing(sqlite3.connect(path.resolve().as_uri()+'?mode=ro',uri=True)) as db:
        db.execute('PRAGMA query_only=ON')
        if db.execute('SELECT eid,day,code FROM events WHERE day IS NOT NULL LIMIT 1').fetchone() is None:
            sys.exit('Missing dated events')
        q="""SELECT o.values_json FROM observations o JOIN participants p ON p.eid=o.eid
         WHERE o.modality='img' AND o.day>p.baseline_day AND o.day<p.exit_day
         AND (p.death_day IS NULL OR o.day<p.death_day) LIMIT 32"""
        sample=db.execute(q).fetchall()
        if not sample or not any(json.loads(s[0]) for s in sample):
            sys.exit('No post-baseline imaging detected in the scan check. Inspect dates and image import.')
    print('[OK] Dated events and post-baseline imaging found. Source:',mode)
    print('     This does not establish IDP eligibility, participant alignment or follow-up.')
    for rel,keys in [('main/flux.metrics.tsv',{'endpoint','horizon_years','recorded_auroc','ipcw_auroc'}),
                     ('paper/main/ablations.tsv',{'variant','mean_delta','lower','upper','endpoints'})]:
        f=base/rel
        ok=False
        if f.is_file():
            with f.open() as h:
                rows=csv.reader(h,delimiter='\t')
                ok=keys.issubset(next(rows,[])) and bool(next(rows,[]))
        print('[OK]' if ok else '[WARN] optional benchmark missing or incompatible:',rel)
if action=='check':
    check_flux()
    sys.exit(0)
cvd={'cvd_cad','cvd_afib','stroke_i'}
gpu=set(plan['jobs']) & cvd if plan['former']!='off' and not plan['check_only'] else set()
ai=os.environ.get('LE8_TORCH_PYTHON','/work/sph-huangj/.conda/envs/ai/bin/python')
logs=Path(plan['analysis_root'])/'logs'
print('Flux:',flux,'\nLogs:',logs,'\nTorch:',ai,flush=True)
if not preview:
    if not shutil.which('bsub'):
        sys.exit('bsub not found. Submit from the LSF login host.')
    if gpu and not (Path(ai).is_absolute() and os.access(ai,os.X_OK) and Path(ai).is_file()):
        sys.exit('Set LE8_TORCH_PYTHON to the absolute path of the GPU Python. Tried '+ai)
    if gpu and plan['former']!='clinical' and plan['imaging']!='off':
        missing=[f for f in ('cohort.sqlite','meta.json') if not (flux/f).is_file()]
        if missing:
            msg='Missing Flux inputs: '+', '.join(missing)+'. Check --flux-root.'
            if plan['imaging']=='required':
                sys.exit(msg)
            print('WARNING:',msg,'Auto mode can skip analyses.',file=sys.stderr)
    sys.path.insert(0,str(root/'f'))
    from score_paths import score_file
    scores=[score_file(plan['pgs_dir'],y,plan['pgs_format']) for y in plan['jobs']]
    bad=[str(p) for p in scores if not p.is_file() or not p.stat().st_size]
    if bad:
        sys.exit('Missing/empty PGS files:\n'+'\n'.join(bad))
    logs.mkdir(parents=True,exist_ok=True)
for y in plan['jobs']:
    use=y in gpu
    queue,n=('2v100-32-e5','8') if use else ('38','24')
    prefix=['bash',str(root/'le8.v100.sh'),'__gpu',ai] if use else entry
    worker=prefix+common+['--queue',queue,'--cores',n,'--_worker',y]
    log=str(logs/(y+'.%J'))
    cmd=['bsub','-q',queue,'-n',n,'-R','span[hosts=1]','-J','le8.'+y,'-o',log+'.out','-e',log+'.err']
    if use:
        cmd+=['-gpu','num=1']
    cmd+=[' '.join(shlex.quote(v) for v in worker)]
    print(y,'queue='+queue,'cores='+n,'GPU='+str(int(use)),flush=True)
    if not preview:
        subprocess.run(cmd,check=True)
if preview:
    print('Plan only. No jobs submitted.')
PY
