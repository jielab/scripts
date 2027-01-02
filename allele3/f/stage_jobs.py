"""Small LSF graphs for panel preparation and independent paper controls."""
import argparse
import json
import os
from pathlib import Path
import re
import shlex
import sys
import tempfile
import time

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'0f'))
from lsf_submit import submit_graph
from submission_io import atomic_json
from submit_jobs import wait_lsf


def session_dir(root):
    jobs=Path(root)/'jobs'
    jobs.mkdir(parents=True,exist_ok=True)
    return Path(tempfile.mkdtemp(dir=jobs,prefix=time.strftime('%Y%m%d-%H%M%S-')))


def launch(session, jobs, queue, wait, terminal, logdir):
    """Record confirmed IDs before scheduling children. Never wait inside the bsub loop."""
    if not re.fullmatch(r'[\w.-]+',queue):raise ValueError('Invalid queue')
    if os.getenv('LSB_JOBID'):raise RuntimeError('Submit from the LSF login host')
    logdir.mkdir(parents=True,exist_ok=True)
    keys={'PATH','PYTHONDONTWRITEBYTECODE','WORKFLOW_NEEDS_R','DIR_GEN','DIR_DATA','DIR_WORK',
          'DIR_FILES','DIR_ANNOT','DIR_SOFTWARE','ANALYSIS_ROOT','SCRIPTS_ROOT','MPLBACKEND',
          'OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','CXX'}
    keys.update(k for k in os.environ if k.startswith(('ALLELE_','PCA3D_')) and re.fullmatch(r'\w+',k))
    shell=['#!/usr/bin/env bash','set -euo pipefail',': "${LSB_JOBID:?LSF allocation required}"',
           'cd -- '+shlex.quote(os.getcwd())]
    shell+=['export '+k+'='+shlex.quote(os.environ[k]) for k in sorted(keys) if k in os.environ]
    receipt=session/'submitted.json'
    records={}
    def persist(key,row):
        records[key]=dict(row,lsf_name=by_id[key]['name'])
        atomic_json(receipt,records)
    by_id={j['key']:j for j in jobs}
    tasks=[]
    for job in jobs:
        key=job['key']
        path=session/(key+'.cmd')
        success=shlex.quote(str(session/(key+'.success')))
        cmd=shell+['rm -f -- '+success,shlex.join(job['argv']),'echo "$LSB_JOBID" > '+success]
        path.write_text('\n'.join(cmd)+'\n')
        argv=['bsub','-J',job['name'],'-q',queue,'-n',str(job['slots']),'-R','span[hosts=1]',
              '-oo',str(logdir/(key+'.%J.out')),'-eo',str(logdir/(key+'.%J.err'))]
        tasks.append(dict(key=key,path=path,argv=argv,depends=[(p,'ended') for p in job['parents']]))
    os.environ.pop('WORKFLOW_JOB_NAME',None)
    print('Jobs and receipts',session,flush=True)
    result=submit_graph(tasks,{},persist=persist,receipt=receipt)
    print('Submitted',len(jobs),'jobs. Logs',logdir,flush=True)
    if wait=='TRUE':
        ids={key:str(result[key]['job_id']) for key in terminal}
        states=wait_lsf(list(ids.values()))
        failed=[]
        for key,job_id in ids.items():
            mark=session/(key+'.success')
            if states.get(job_id)!='DONE' or not mark.is_file() or mark.read_text().strip()!=job_id:
                failed.append(key+' ('+job_id+')')
        if failed:raise RuntimeError('Failed or incomplete: '+', '.join(failed)+'. Inspect '+str(logdir))


def replication():
    p=argparse.ArgumentParser()
    p.add_argument('action',choices=['run','reich','willerslev','sds'])
    p.add_argument('output',type=Path)
    p.add_argument('queue')
    p.add_argument('slots',type=int)
    p.add_argument('wait')
    p.add_argument('preview',type=int)
    p.add_argument('opts',nargs=argparse.REMAINDER)
    a=p.parse_args()
    parts=['reich','willerslev','sds'] if a.action=='run' else [a.action]
    jobs=[]
    for part in parts:
        cmd=[sys.executable,'-u',str(Path(__file__).with_name('replicate.py')),part,'--out',str(a.output),*a.opts]
        jobs.append(dict(key=part,name='allele3.rep',slots=a.slots,parents=[],argv=cmd))
    plan=dict(output=str(a.output),queue=a.queue,job_count=len(jobs),jobs=jobs)
    if a.preview:
        print(json.dumps(plan,indent=2))
        return
    session=session_dir(a.output)
    atomic_json(session/'plan.json',plan)
    launch(session,jobs,a.queue,a.wait,parts,a.output/'logs')


if __name__=='__main__':replication()
