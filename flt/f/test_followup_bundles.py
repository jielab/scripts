import importlib.util,json,os,tempfile,subprocess
from pathlib import Path
p=Path(__file__).resolve().with_name('workflow.py')
import sys
sys.path.insert(0,str(p.parent))
spec=importlib.util.spec_from_file_location('candidate',p); w=importlib.util.module_from_spec(spec); spec.loader.exec_module(w)
import csv
os.environ['FLT_DESIGN']='integrated'
registry=list(csv.DictReader((w.CONFIG/'panels.tsv').open(),delimiter='\t'))
original=w.graph('flt.sh','run',registry,20,None)
for j in original.values(): j['slots']=j['cores']
old={'jobs':original,'env':{'FLT_PYTHON':sys.executable}}
jobs=w.bundle_followups(old['jobs'])
assert len(jobs)==len(original)-5*len(registry),len(jobs)
assert sum('tasks' in j for j in jobs.values())==len(registry)
assert sum(len(j.get('tasks',{})) or 1 for j in jobs.values())==len(original)
for name,job in jobs.items():
 for dep in job['deps']: assert list(jobs).index(dep)<list(jobs).index(name)
 for task in job.get('task_order',[]):
  for dep in job['tasks'][task]['deps']:
   if dep in job['tasks']: assert job['task_order'].index(dep)<job['task_order'].index(task)
assert list(w.topological_jobs(json.loads(json.dumps(jobs,sort_keys=True))))[-1]=='flt-complete'
with tempfile.TemporaryDirectory() as t:
 root=Path(t); env=dict(old['env'])
 for key in ('FLT_TMP','FLT_OUT','FLT_QC','FLT_REPORTS','FLT_PREP','FLT_COHORT','FLT_SMR_INPUT'): env[key]=str(root/key)
 qc=root/'qc';qc.mkdir()
 plan=root/'plan.json';w.atomic_json(plan,dict(env=env,jobs=jobs,qc=str(qc)))
 bundle=next(n for n,j in jobs.items() if 'tasks' in j); job=jobs[bundle]
 for dep in job['deps']: w.atomic_json(root/(dep+'.status.json'),{'status':'done'})
 seen=[]; fail=['pair-annotation']
 def stage(stage,env):
  seen.append(stage)
  if stage in fail: raise RuntimeError('injected failure')
 w.run_stage=stage
 def child(argv,**kwargs):
  before=dict(os.environ)
  try:
   try: w.worker(argv[-2],argv[-1])
   except Exception as e: raise subprocess.CalledProcessError(1,argv) from e
  finally: os.environ.clear();os.environ.update(before)
 from unittest.mock import patch
 with patch.object(w.subprocess,"run",child):
  try: w.worker(str(plan),bundle)
  except subprocess.CalledProcessError: pass
  else: raise AssertionError('failure not propagated')
  assert json.loads((root/(bundle+'.status.json')).read_text())['status']=='failed'
  assert 'pair-coloc' not in seen
  fail.clear();w.worker(str(plan),bundle)
  assert seen.count('pair-placo')==1 and seen.count('pair-annotation')==2
  assert json.loads((root/(bundle+'.status.json')).read_text())['status']=='done'
  assert len(list((root/'task-logs').glob('*.out')))==6
print(f'PASS: {len(original)} tasks -> {len(jobs)} jobs; dependency order; failure propagation; successful task reuse; separate logs')
