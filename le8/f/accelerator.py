"""Manage cross-validation inputs, trained parameters and held-out predictions."""
from pathlib import Path
from types import SimpleNamespace
import hashlib,json,os,re,shutil,subprocess,sys,tempfile,time

CVD=('cvd_cad','cvd_afib','stroke_i')
TRAINER=Path(__file__).with_name('former_net.py')
FORMAT='le8-former.cuda.v1'

def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()

def trainer_id():
    # Only the stage names and paths changed in this build. Preserve checkpoint
    # identity for exactly this pair of source revisions. Future edits get a new ID.
    current=digest(TRAINER)
    if current=='dceedb09dbd59b5b3559b73687847f6b64ecaf26c99ba15d428c584350db3598':
        return 'cc5b3d0c0c1db0a02abe59467bc694d428dbfc8441b00bc2e2bc40f120f420ac'
    return current

def files(folder):
    return {p.name:digest(p) for p in sorted(folder.iterdir()) if p.is_file()}

def write_json(path,obj):
    path.write_text(json.dumps(obj,sort_keys=True,default=lambda x:x.item(),indent=2))

def key(value):
    return hashlib.sha256(json.dumps(value,sort_keys=True,separators=(',',':'),default=str).encode()).hexdigest()

def begin(o,tmp):
    o.gpu_stage=tmp/'portable'
    for name in ('input','private'):(o.gpu_stage/name).mkdir(parents=True)

def stage_cohort(d,ids,parts,meta,o,t):
    import numpy as np
    import pandas as pd
    from cohort import SCORES
    key=meta['cohort']
    if len(parts)!=10 or any(p[3] is None for p in parts):
        for j,row,local,result in parts:
            t['folds'].append(row)
            shutil.rmtree(o.gpu_stage/'input'/('%s.%02d'%(key,j+1)),ignore_errors=True)
        reason=next((row['status'] for _,row,_,r in parts if r is None),'incomplete')
        t['coverage'].append(dict(meta,n=len(d),events=int(d.case.sum()),once=0,repeated=0,status=reason))
        return reason
    # Keep truth, family memberships, linear controls and matching variables private.
    dest=o.gpu_stage/'private'
    local_cols=['case','age','sex']+[v+'.pts' for v in SCORES]
    np.savez_compressed(dest/(key+'.npz'),ids=ids,group=pd.factorize(d.group)[0],
                        **{k:d[k].to_numpy(float) for k in local_cols})
    catalog=[]
    for j,row,tables,result in parts:
        for name,rows in tables.items():t[name].extend(rows)
        fold='%s.%02d'%(key,j+1)
        scores,pairs,strata,g,weights,both=result
        np.savez_compressed(dest/(fold+'.npz'),strata=strata,g=g,**scores)
        settings=json.loads((o.gpu_stage/'input'/fold/'settings.json').read_text())
        catalog.append(dict(row=row,pairs=pairs,has_both=bool(both),controls=list(scores),designs=settings['designs']))
    write_json(dest/(key+'.json'),dict(meta=meta,catalog=catalog))
    return 'prepared'

def finish(o,y,out,status):
    stage=o.gpu_stage
    del o.gpu_stage
    for name in ('private','input'):(stage/name).rename(out/name)
    inputs=out/'input'
    folds={p.name:files(p) for p in sorted(inputs.iterdir()) if p.is_dir()}
    if not folds:raise ValueError('No complete ten-fold cohort for '+y+' '+status)
    models={k:[v['name'] for v in json.loads((inputs/k/'settings.json').read_text())['designs']] for k in folds}
    m=dict(format=FORMAT,trait=y,trainer=trainer_id(),folds=folds,models=models)
    m['key']=key(m)
    write_json(inputs/'manifest.json',m)
    o.model_key=m['key']
    o.private_files=files(out/'private')
    o.former_status=json.loads(status)
    print('[prepare_cv_folds]',y,len(folds),'training folds',m['key'][:16],flush=True)

def load_manifest(root,y):
    if y not in CVD:raise ValueError('Invalid CVD trait: '+y)
    path=root/'prepare_cv_folds'/y/'input'/'manifest.json'
    if not path.is_file():raise FileNotFoundError('Complete prepare_cv_folds or sync its input directory first: '+str(path))
    m=json.loads(path.read_text())
    raw={k:v for k,v in m.items() if k!='key'}
    if (m['key']!=key(raw) or m['format']!=FORMAT or m['trainer']!=trainer_id()
            or m['trait']!=y or not m['folds'] or set(m['models'])!=set(m['folds'])):
        raise ValueError('Incompatible fold manifest or training code: '+str(path))
    for name in m['folds']:
        if not re.fullmatch(r'(clinical|scan|blood)\.(0[1-9]|10)',name):
            raise ValueError('Invalid fold name')
    for cohort in {name.split('.')[0] for name in m['folds']}:
        if sum(k.startswith(cohort+'.') for k in m['folds'])!=10:raise ValueError('Incomplete cross-validation cohort')
    return m

def identity(m,fold):
    return dict(format=FORMAT,trait=m['trait'],key=m['key'],fold=fold,
                trainer=m['trainer'],designs=m['models'][fold],device='cuda')

def checkpoint(base,ident):
    return base/ident['trait']/ident['key']/ident['fold']

def ready(folder,ident):
    try:
        r=json.loads((folder/'complete.json').read_text())
        pt=folder/'weights.pt'
        return (r['identity']==ident and r['models']==ident['designs'] and pt.stat().st_size>0
                and r['weights']==digest(pt))
    except (OSError,KeyError,ValueError,TypeError):
        return False

def missing(base,m):
    return [f for f in m['folds'] if not ready(checkpoint(base,identity(m,f)),identity(m,f))]

def record_completed(root,y,base,m):
    gaps=missing(base,m)
    if gaps:raise RuntimeError('Incomplete train_transformer: '+str(gaps))
    run=root/'train_transformer.GPU'
    run.mkdir(parents=True,exist_ok=True)
    record=dict(trait=y,model_key=m['key'],folds=len(m['folds']),model_root=str(base),
                models=sum(len(v) for v in m['models'].values()),status='complete')
    with tempfile.NamedTemporaryFile(mode='w',dir=run,delete=False) as f:
        json.dump(record,f,indent=2)
    Path(f.name).replace(run/(y+'.json'))

def torch_worker(stage,o,traits,output=None,expected=None):
    py=os.environ.get('LE8_TORCH_PYTHON') or sys.executable
    budget=o.gpu_cores if stage=='train_transformer' else min(o.cores,8)
    cmd=[py,str(TRAINER),stage,'--root',str(o.analysis_root),'--model-root',str(o.model_root),
         '--traits',','.join(traits),'--cores',str(budget)]
    if output is not None:cmd.extend(['--output',str(output)])
    if expected is not None:cmd.extend(['--expected',expected])
    env=dict(os.environ,OMP_NUM_THREADS=str(budget),MKL_NUM_THREADS=str(budget),
             OPENBLAS_NUM_THREADS='1',PYTHONUNBUFFERED='1')
    prefix=Path(py).parent.parent
    if Path(py).is_absolute() and (prefix/'conda-meta').is_dir():
        env['PYTHONNOUSERSITE']='1'
        env['LD_LIBRARY_PATH']=str(prefix/'lib')+(':'+env['LD_LIBRARY_PATH'] if env.get('LD_LIBRARY_PATH') else '')
    if stage=='infer':
        env['CUDA_VISIBLE_DEVICES']=''
        subprocess.run(cmd,env=env,check=True)
        return
    runtime=o.analysis_root/'train_transformer.GPU'
    runtime.mkdir(exist_ok=True,parents=True)
    logfile=runtime/('train_transformer.'+time.strftime('%Y%m%d-%H%M%S')+'.'+str(os.getpid())+'.log')
    print('[train_transformer] runtime:',logfile,'models:',o.model_root,flush=True)
    with logfile.open('w') as stream:
        print('Python',py,'\nTraits',','.join(traits),'\nModel root',o.model_root,file=stream,flush=True)
        with subprocess.Popen(cmd,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True) as proc:
            for line in proc.stdout:
                stream.write(line)
                stream.flush()
                print(line,end='',flush=True)
            if proc.wait():raise SystemExit('train_transformer failed. See '+str(logfile))


def train(o,traits):
    pending=[]
    for y in traits:
        m=load_manifest(o.analysis_root,y)
        gaps=missing(o.model_root,m)
        if gaps:
            print('[train_transformer]',y,len(gaps),'folds pending',flush=True)
            pending.append(y)
        else:
            print('[train_transformer] reused',y,m['key'][:16],flush=True)
            record_completed(o.analysis_root,y,o.model_root,m)
    if pending:torch_worker('train_transformer',o,pending)

def collect(o,y,options):
    root=o.analysis_root
    m=load_manifest(root,y)
    stage=root/'prepare_cv_folds'/y
    r=json.loads((stage/'run.json').read_text())
    prep=r['options']
    if prep['pipeline_key']!=options['pipeline_key'] or m['key']!=prep['model_key']:
        raise ValueError('fit_risk_models / prepare_cv_folds inputs differ. Rebuild the affected trait: '+y)
    gaps=missing(o.model_root,m)
    if gaps:
        raise FileNotFoundError(f'{y}: {len(gaps)} missing/damaged train_transformer checkpoints. Check {o.model_root} or run train_transformer.')
    if files(stage/'private')!=prep['private_files']:
        raise ValueError('Changed held-out records for '+y)
    dest=root/'evaluate_predictions'/y
    dest.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest,prefix='.inference-') as tmp:
        target=Path(tmp)
        torch_worker('infer',o,[y],target,m['key'])
        frames=evaluate(root,y,options,m,target,stage/'private')
    return frames,prep['former_status'],m['key']

def evaluate(root,y,options,m,target,private):
    import numpy as np
    import pandas as pd
    from collections import defaultdict
    from former import pool,evaluate_logits
    from validation import roles
    device='cuda'
    tables=defaultdict(list)
    visited=set()
    for key in ('clinical','scan','blood'):
        index=private/(key+'.json')
        if not index.is_file():continue
        info=json.loads(index.read_text())
        meta=info['meta']
        with np.load(private/(key+'.npz'),allow_pickle=False) as z:
            ids=z['ids']
            d=pd.DataFrame({k:z[k] for k in z.files if k!='ids'})
        parts=[]
        if len(info['catalog'])!=10:raise ValueError('Incomplete local fold inventory')
        for j,entry in enumerate(info['catalog']):
            row=entry['row']
            fold='%s.%02d'%(key,j+1)
            if row['fold']!=j+1 or row['cohort']!=key:raise ValueError('Unexpected fold: '+fold)
            visited.add(fold)
            role=roles(ids,j)
            ix={k:np.flatnonzero(role==k) for k in ('calibrate','test')}
            with np.load(private/(fold+'.weights.npz'),allow_pickle=False) as z:w=z['w']
            with np.load(private/(fold+'.npz'),allow_pickle=False) as z:
                scores={k:z[k] for k in entry['controls']}
                st,g=z['strata'],z['g']
            local=defaultdict(list)
            scores.update(evaluate_logits(target/fold,ix,d.case.to_numpy(float),w,
                                         dict(meta,fold=j+1),local,entry['designs']))
            if any(r['device']!=device for r in local['training']):raise ValueError('Device mismatch')
            row.update(device=device,prep_seconds=row['seconds'],
                       seconds=sum(r['seconds'] for r in local['training']),threads=local['training'][0]['threads'])
            parts.append((j,row,local,(scores,list(map(tuple,entry['pairs'])),st,g,w[ix['test']],entry['has_both'])))
        if pool(d,SimpleNamespace(seed=options['seed']),tables,meta,ids,parts)!='complete':
            raise ValueError('Incomplete held-out predictions: '+key)
    if visited!=set(m['folds']):raise ValueError('Missing private evaluation data for '+y)
    result=root/'evaluate_predictions'/y/m['key']
    result.mkdir(parents=True,exist_ok=True)
    frames={}
    for label,records in tables.items():
        if not records:continue
        filename='former_'+label+'.csv'
        table=pd.DataFrame(records)
        table.to_csv(result/filename,index=False)
        frames[filename]=table
    write_json(result/'assessment.json',dict(trait=y,model_key=m['key'],device=device,folds=len(visited)))
    return frames

