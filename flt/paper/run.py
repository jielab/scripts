"""Publish focused FLT results from the active, completed panel. No access to paper-OLD."""
from pathlib import Path
import argparse, datetime, fcntl, hashlib, json, os, shutil, shlex, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

HERE=Path(__file__).resolve().parent
SHARED=Path(os.environ.get('FLT_SHARED',HERE.parents[1]/'0f')).resolve()
sys.path[:0]=[str(HERE.parent/'sweet'),str(HERE.parent/'f'),str(SHARED)]

def load(path):
    return json.loads(path.read_text())

def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as handle:
        for b in iter(lambda:handle.read(1024**2),b''):h.update(b)
    return h.hexdigest()

def args():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['run','review','tables'])
    parser.add_argument('--dir-output',type=Path,default=Path(os.getenv('FLT_PROJECT',str(Path(os.getenv('ANALYSIS_ROOT','.'))/'flt'))))
    parser.add_argument('--queue',default='38')
    parser.add_argument('--panel')
    parser.add_argument('--paper-Y',choices=['edu'],default='edu')
    parser.add_argument('--cores','--jobs-N',type=int,default=6)
    parser.add_argument('--submit',choices=['auto','local','hpc'],default='auto')
    parser.add_argument('--adjustments',choices=['none'],default='none')
    parser.add_argument('--joint-gwas',choices=['off','auto','required'],default='auto')
    parser.add_argument('--exact-ratings',choices=['off','auto','required'],default='off')
    parser.add_argument('--plan-only','--dry-run',action='store_true')
    parser.add_argument('--check-inputs',action='store_true')
    parser.add_argument('--worker',help=argparse.SUPPRESS)
    parser.add_argument("--geno",type=Path)
    parser.add_argument("--dpi",type=int,default=420)
    parser.add_argument("--svg",action="store_true")
    a=parser.parse_args()
    if a.action=="run":
        if a.joint_gwas=="off":parser.error("The NHB run requires joint LDSC")
        a.joint_gwas="required"
    if a.geno:a.geno=a.geno.expanduser().resolve()
    if not 90<=a.dpi<=900:parser.error("Use 90–900 dpi")
    if a.cores<1:parser.error('Use positive --cores')
    a.dir_output=a.dir_output.expanduser().resolve()
    return a

def dependency(root,meta):
    if (root/'complete.json').is_file():return []
    plan=Path(meta['plan'])
    job=load(plan)
    if Path(job['env']['FLT_OUT']).resolve()!=root or job['env'].get('FLT_RUN_ID')!=meta['run']:
        raise ValueError('Completion plan refers to a different run')
    key=next((n for n,v in job['jobs'].items() if n=='flt-complete' or 'flt-complete' in v.get('tasks',{})),None)
    receipt=load(plan.parent/'submission.json').get(key,{})
    if receipt.get('status')!='submitted' or not str(receipt.get('job_id','')).isdigit():
        raise RuntimeError('No confirmed completion job. Check flt.sh status.')
    return ['-w','done('+str(int(receipt['job_id']))+')']

def submit(a,root,meta,paper):
    from lsf_submit import submit_attempt,require_submitted
    from submission_io import atomic_json
    dep=dependency(root,meta)
    (paper/'jobs').mkdir(parents=True,exist_ok=True)
    log=Path(tempfile.mkdtemp(prefix='edu-',dir=paper/'jobs'))
    receipt=log/'submission.json'
    opts=['bsub','-J','flt-paper-edu','-q',a.queue,'-n',str(a.cores),'-R','span[hosts=1]',
          '-oo',str(log/'%J.out'),'-eo',str(log/'%J.err'),*dep]
    cmd=[sys.executable,str(Path(__file__).resolve()),a.action,'--dir-output',str(a.dir_output),
         '--worker',meta['run'],'--panel',meta['panel'],'--cores',str(a.cores),
         '--adjustments','none','--exact-ratings',a.exact_ratings,'--joint-gwas',a.joint_gwas]
    cmd.extend(['--dpi',str(a.dpi)])
    if a.svg:cmd.append('--svg')
    if a.geno:cmd.extend(['--geno',str(a.geno)])
    if a.check_inputs:cmd.append('--check-inputs')
    body='#!/bin/bash\nset -euo pipefail\ncd '+shlex.quote(str(a.dir_output))+'\nexec '+shlex.join(cmd)+'\n'
    result=submit_attempt(opts,script=body,persist=lambda row:atomic_json(receipt,dict(row,generation=meta['run'])))
    print('[SUBMITTED] flt-paper-edu',require_submitted(result,receipt),'|',log)

def verify_inputs(root,meta):
    from provenance import verify
    info=verify(root,complete=True)
    if info['generation']!=meta['run'] or info['panel']!=meta['panel'] or 'edu' not in info['outcomes']:
        raise ValueError('An active integrated run containing edu is required')
    sw=root/'sweet/edu'
    sweet=load(sw/'provenance.json')
    if sweet.get('run')!=root.name or sweet.get('outcome')!='edu' or sweet.get('status')!='measured' or not (sw/'COMPLETE').is_file():
        raise ValueError('Incomplete or unrelated sweet/edu results')
    return info,sw

def publish(stage,paper,metadata):
    # Replace only managed names. Keep the preceding edition recoverable, including original workbooks.
    target=paper/'main'
    if target.is_symlink():raise ValueError('Refusing a linked paper/main directory')
    target.mkdir(exist_ok=True)
    files={p.name:dict(bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(stage.iterdir())}
    if any(v['bytes']==0 or v['bytes']>=95_000_000 for v in files.values()):
        raise ValueError('Unexpected empty or oversized publication file')
    marker='FLT_manifest.json'
    metadata['files']=files
    (stage/marker).write_text(json.dumps(metadata,ensure_ascii=False,indent=2)+'\n')
    oldnames=set(files)|{marker,'FLT_Graphical_Abstract.pdf','FLT_Graphical_Abstract.png'}
    existing=[target/n for n in sorted(oldnames) if (target/n).exists()]
    if any(p.is_symlink() or not p.is_file() for p in existing):
        raise ValueError('Unexpected publication destination')
    backup=paper/'previous'
    backup.mkdir(exist_ok=True)
    prev=Path(tempfile.mkdtemp(prefix='edu-',dir=backup)) if existing else None
    moved=[]
    added=[]
    try:
        for p in existing:
            p.rename(prev/p.name)
            moved.append(p)
        for name in [*files,marker]:
            (stage/name).replace(target/name)
            added.append(name)
    except BaseException:
        for n in added:(target/n).unlink(missing_ok=True)
        for p in moved:(prev/p.name).replace(p)
        raise
    print('[COMPLETE]',target)
    for name,row in files.items():print(' ',name,row['bytes'],'bytes')

def run(a,root,meta,paper,work):
    import collect,export,sensitivity,genetic
    from graphic import draw
    receipt=sha(root/'complete.json')
    info,sw=verify_inputs(root,meta)
    tables=collect.ingest(root,meta['panel'],a.cores,info)
    stage=work/'release'
    dest=work/'Source_Data'
    dest.mkdir()
    stage.mkdir()
    collect.derive(tables,sw,dest)
    export.summarize(dest)
    export.paired(dest)
    print("[GWAS] Marginal correlations. No covariate GWAS or MVMR estimates used.")
    if a.check_inputs:
        print('[CHECKED]',root,'outcomes',info['outcomes'],'matrices',genetic.availability(sw))
        return
    # A single CPU budget for R, WebQ and all archive workers. No nested BLAS pools.
    with ThreadPoolExecutor(max_workers=min(a.cores,4)) as pool:
        joint=pool.submit(genetic.genetic,sw,dest,a.joint_gwas)
        webq=pool.submit(sensitivity.exact,a.dir_output,dest,a.exact_ratings)
        tar=pool.submit(export.archive_sweet,sw,stage)
        main=pool.submit(export.table1,dest,stage,sw)
        status=dict(gwas_adjustments=[],mvmr_used=False,joint=joint.result(),exact_ratings=webq.result())
        tar.result()
        main.result()
    print('[ANALYSES]',json.dumps(status))
    # Do not duplicate large source estimates in Excel.
    shutil.copyfile(HERE/'DATA.md',dest/'README.md')
    (dest/'status.json').write_text(json.dumps(status,indent=2)+'\n')
    combined=None
    if status['joint']=={'education':'ok','component':'ok','items':'ok'}:
        from contrast_audit import analyse
        combined=analyse(dest,dest)
        print('[D35] Two exploratory paired contrasts written to Source_Data.zip')
    with ThreadPoolExecutor(max_workers=min(a.cores,3)) as pool:
        tasks=[pool.submit(export.supplement,dest,stage),pool.submit(export.zipped,dest,stage/'Source_Data.zip')]
        if a.action=='review':
            if combined is None:
                tasks.append(pool.submit(draw,dest,stage))
            else:
                from highlights import draw as draw_joint
                tasks.append(pool.submit(draw_joint,*combined,stage))
        for task in tasks:task.result()
    if load(root/'active.json')['run']!=meta['run'] or sha(root/'complete.json')!=receipt:
        raise RuntimeError('Run changed during publication, previous output retained')
    metadata=dict(action=a.action,generation=meta['run'],panel=meta['panel'],outcomes=info['outcomes'],
        receipt_sha256=receipt,created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        code={str(p.relative_to(HERE.parent)):sha(p) for p in [*sorted(HERE.iterdir()),HERE.parent/'flt.paper.sh',HERE.parent/'flt.sh'] if p.suffix in ('.py','.R','.sh')},
        analysis_status=status)
    publish(stage,paper,metadata)

def main():
    a=args()
    root=a.dir_output/'main'
    paper=a.dir_output/'paper'
    hpc=(a.submit=='hpc' or (a.submit=='auto' and os.getenv('submit','local')=='hpc'))
    if a.plan_only:
        print('FLT',a.action,'source',root,'destination',paper/'main','workers',a.cores,
              'mode','hpc' if hpc else 'local','joint-gwas',a.joint_gwas,'exact-ratings',a.exact_ratings)
        if a.action=='run':print('NHB 5 + 7. Refit six-trait model, YGB years, behaviour and genotypes. Read current main/nhb only. Output paper/nhb.')
        print('GWAS adjustments = none. Verify → marginal LDSC contrasts / optional ratings / transfer → workbooks and graphic → publish')
        return
    meta=load(root/'active.json')
    if a.panel and a.panel!=meta['panel']:raise ValueError('Current panel differs')
    if a.worker and a.worker!=meta['run']:raise ValueError('Stale publication job')
    if not a.worker and hpc:
        return submit(a,root,meta,paper)
    if not a.worker and (os.getenv('LSF_ENVDIR') or os.getenv('LSF_SERVERDIR') or shutil.which('bsub')):
        raise ValueError('Use --submit hpc on this cluster')
    if paper.is_symlink():raise ValueError('Unexpected linked paper directory')
    paper.mkdir(parents=True,exist_ok=True)
    with (paper/'.flt-paper.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        with tempfile.TemporaryDirectory(prefix='.review-',dir=paper) as tmp:
            os.environ.update(MPLCONFIGDIR=tmp,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
            run(a,root,meta,paper,Path(tmp))
            if a.action=='run' and not a.check_inputs:
                import subprocess
                cmd=[sys.executable,str(HERE.parent/'study/publish.py'),'--dir-output',str(a.dir_output),'--dpi',str(a.dpi),'--cores',str(a.cores),'--generation',meta['run']]
                if a.geno:cmd.extend(['--geno',str(a.geno)])
                if a.svg:cmd.append('--svg')
                subprocess.run(cmd,check=True)

if __name__=='__main__':
    main()
