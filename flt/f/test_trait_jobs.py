"""Check the default LSF layout, dependency preservation and intra-job CPU limits."""

# Test trait jobs
import json
import os
import tempfile
from pathlib import Path
from subprocess import CompletedProcess
import threading
import unittest
from unittest.mock import patch

import workflow
from gwas_inputs import table
from run_paths import group_jobs, run_group

TRAITS = ("anxiety", "bald0", "bmi", "edu", "mdd")


class TraitJobTests(unittest.TestCase):
    def test_twenty_core_ldsc_concurrency(self):
        raw, _ = self.plans(cores=20)
        fits = {k: v for k, v in raw.items() if v["stage"] == "ldsc-pairs"}
        self.assertGreaterEqual(len(fits), 4)
        self.assertEqual({v["cores"] for v in fits.values()}, {5})
        barrier = threading.Barrier(4, timeout=5)
        first = set(list(fits)[:4])
        def run(name, _):
            if name in first:
                barrier.wait()
            return 0
        self.assertEqual(run_group(dict(tasks=fits, task_order=list(fits), cores=20), run), 0)

    def test_parallel_screen(self):
        raw, _ = self.plans(cores=40)
        jobs = workflow.parallel_screen(raw, 40)
        groups = workflow.separate_brainmeta(group_jobs(jobs, 40, None))
        self.assertEqual(groups["flt-brainmeta"]["slots"], 1)
        self.assertEqual(groups["flt-pooled-screen"]["deps"], [])
        self.assertEqual(jobs["flt-ldsc-input-1"]["deps"], ["flt-references"])
        self.assertEqual(jobs["flt-uvmr-instruments-1"]["deps"], ["flt-references"])
        self.assertEqual(jobs["flt-cox"]["deps"], ["flt-prepare"])
        for trait in TRAITS:
            self.assertEqual(set(groups["flt-followup-"+trait]["deps"]),
                             {"flt-brainmeta", "flt-pooled-screen"})

    def plans(self, design="integrated", shards=3, cores=16, node_slots=None):
        registry = [r for r in table(workflow.CONFIG/"panels.tsv") if r["id"] in TRAITS]
        with patch.dict(os.environ, {"FLT_DESIGN":design, "FLT_CONFIG":str(workflow.CONFIG),
                "FLT_FOLLOWUP_SHARDS":str(shards), "FLT_TRAITS":"","FLT_GWAS_COV":"income,physical_activity"}):
            raw = workflow.graph("flt.sh", "run", registry, cores, node_slots)
        for job in raw.values():
            if job["slots"] is None:
                job["slots"] = job["cores"]
        return raw, workflow.topological_jobs(group_jobs(raw, cores, node_slots))

    def test_all_tasks_and_prerequisites_survive_grouping(self):
        for design, shards, cores, slots in [("integrated",3,40,None), ("integrated",3,20,None), ("integrated",3,32,None), ("gwas",1,2,None),
                                             ("integrated",6,8,40), ("integrated",1,1,None)]:
            with self.subTest(design=design, shards=shards, cores=cores, slots=slots):
                original, grouped = self.plans(design, shards, cores, slots)
                owners = {}
                for n, j in grouped.items():
                    self.assertLessEqual(j["cores"],cores)
                    for t, row in j.get("tasks",{n:j}).items():
                        self.assertNotIn(t,owners)
                        owners[t] = n
                        self.assertEqual(row["env"],original[t]["env"])
                        if t != n:
                            self.assertEqual(row,original[t])
                            self.assertGreaterEqual(j["slots"],row["slots"])
                self.assertEqual(set(owners),set(original))
                for n, t in original.items():
                    for dep in t["deps"]:
                        if owners[dep] != owners[n]:
                            self.assertIn(owners[dep], grouped[owners[n]]["deps"])
                self.assertEqual(list(grouped)[-1], "flt-finish")
        raw, groups = self.plans(cores=40)
        self.assertEqual(len(groups),7)
        self.assertEqual(groups["flt-pooled-screen"]["slots"],40)
        self.assertEqual(groups["flt-finish"]["slots"],1)
        for y in TRAITS:
            self.assertIn("flt-ldsc-pairs-" + y, groups["flt-pooled-screen"]["tasks"])
            self.assertEqual(groups["flt-followup-" + y]["slots"],40)
            followup = groups["flt-followup-" + y]["tasks"]
            for layer in ("img","prot","met","webq"):
                self.assertIn(f"flt-sweet-fit-{y}-{layer}",followup)
            for i in range(1,4):
                self.assertIn(f"flt-pair-smr-{y}-s{i}", followup)

    def test_active_v8_tasks_are_recognised_under_the_new_job_names(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            old = root / "run"
            old.mkdir()
            (old/"plan.json").write_text(json.dumps({"jobs":{"flt-prepare":{}}}))
            (old/"submission.json").write_text(json.dumps({"flt-prepare":{"status":"submitted","job_id":"123"}}))
            new = {"flt-pooled-screen":{"tasks":{"flt-prepare":{}}}}
            query = CompletedProcess([],0,"123 RUN\n","")
            with patch.object(workflow.subprocess, "run", return_value=query):
                with self.assertRaisesRegex(RuntimeError,"flt-prepare"):
                    workflow.reject_active_jobs(root/"run-2/plan.json", new)
            (old/"flt-prepare.status.json").write_text(json.dumps({"status":"done"}))
            workflow.reject_active_jobs(root/"run-2/plan.json", new)

    def test_ready_tasks_overlap_within_cpu_budget_and_failure_blocks_descendants(self):
        def job(deps, cores):
            return dict(deps=deps, cores=cores, slots=cores)
        tasks = dict(first=job([],2), second=job([],2), combined=job(["first","second"],4),
                     failed=job(["combined"],1), blocked=job(["failed"],1))
        bundle = dict(tasks=tasks, task_order=list(tasks), cores=4)
        simultaneous = threading.Barrier(2,timeout=5)
        lock = threading.Lock()
        active = 0
        seen = set()
        def run(n, _):
            nonlocal active
            with lock:
                self.assertTrue(set(tasks[n]["deps"]) <= seen)
                active += tasks[n]["cores"]
                self.assertLessEqual(active,4)
            if n in {"first","second"}:
                simultaneous.wait()
            with lock:
                seen.add(n)
                active -= tasks[n]["cores"]
            return int(n=="failed")
        self.assertEqual(run_group(bundle,run),1)
        self.assertEqual(seen,{"first","second","combined","failed"})


import time


class AdmissionTests(unittest.TestCase):
 def test_full_gwas_tasks_do_not_overlap(self):
  tasks={n:dict(stage='pair-'+n,cores=2,deps=[]) for n in ['placo','overlap','smr','coloc']}
  job=dict(tasks=tasks,task_order=list(tasks),cores=20)
  active=0;seen=[];lock=threading.Lock()
  def run(n,_):
   nonlocal active
   with lock:active+=1;self.assertEqual(active,1)
   time.sleep(.01)
   with lock:active-=1;seen.append(n)
   return 0
  self.assertEqual(run_group(job,run),0);self.assertEqual(set(seen),set(tasks))


# Dependency-preserving serial consolidation and resumable worker checks.
import copy
import subprocess
import sys

import workflow as w


def serial_job(stage, deps=(), cores=1):
    return dict(stage=stage, deps=list(deps), cores=cores, slots=cores, env={})


class SerialJobTests(unittest.TestCase):
    def test_join_and_parallel_branches(self):
        graph = dict(left=serial_job("left"), right=serial_job("right"),
                     collect=serial_job("collect", ["left", "right"], 2),
                     fit=serial_job("fit", ["collect"], 4),
                     finish=serial_job("finish", ["collect", "fit"]))
        compact = w.bundle_serial(graph)
        self.assertEqual(len(compact), 3)
        self.assertEqual(compact["left"]["deps"], [])
        self.assertEqual(compact["right"]["deps"], [])
        serial = next(j for j in compact.values() if "tasks" in j)
        self.assertEqual(serial["task_order"], ["collect", "fit", "finish"])
        self.assertEqual(set(serial["deps"]), {"left", "right"})
        self.assertEqual(serial["cores"], 4)

    def test_fanout_is_not_serialized(self):
        graph = dict(root=serial_job("root"), first=serial_job("first", ["root"]), second=serial_job("second", ["root"]))
        self.assertEqual(len(w.bundle_serial(graph)), 3)

    def test_existing_bundle_flattening_and_failure_recovery(self):
        original = dict(a=serial_job("a"), b=serial_job("b", ["a"]))
        graph = dict(ab=dict(stage="serial", deps=[], cores=1, slots=1, env={},
                            tasks=original, task_order=["a", "b"]), c=serial_job("c", ["ab"]))
        jobs = w.bundle_serial(copy.deepcopy(graph))
        self.assertEqual(len(jobs), 1)
        bundle, definition = next(iter(jobs.items()))
        self.assertEqual(definition["task_order"], ["a", "b", "c"])
        self.assertEqual(definition["tasks"]["c"]["deps"], ["b"])
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp); qc = root/"qc"; qc.mkdir()
            env = dict(FLT_PYTHON=sys.executable)
            for key in ("FLT_TMP", "FLT_OUT", "FLT_QC", "FLT_REPORTS", "FLT_PREP", "FLT_COHORT", "FLT_SMR_INPUT"):
                env[key] = str(root/key)
            plan = root/"plan.json"
            w.atomic_json(plan, dict(jobs=jobs, env=env, qc=str(qc)))
            seen = []; failing = [True]
            def execute(stage, env):
                seen.append(stage)
                if stage == "b" and failing[0]: raise RuntimeError("injected failure")
            def child(argv, **kwargs):
                with patch.dict(os.environ, {}, clear=False):
                    try: w.worker(argv[-2], argv[-1])
                    except Exception as exc: raise subprocess.CalledProcessError(1, argv) from exc
            with patch.object(w, "run_stage", execute), patch.object(w.subprocess, "run", child), patch.dict(os.environ, {}, clear=False):
                with self.assertRaises(subprocess.CalledProcessError): w.worker(str(plan), bundle)
                self.assertEqual(seen, ["a", "b"])
                failing[0] = False
                w.worker(str(plan), bundle)
            self.assertEqual(seen, ["a", "b", "b", "c"])
            self.assertEqual(json.loads((root/(bundle+".status.json")).read_text())["status"], "done")

    def test_prepare_runs_references_then_cache(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        base=Path(tmp.name)
        (base/"design").mkdir()
        for name in ("gwas-inputs.tsv","cohort-flow.csv"):
            (base/name).write_text("fixture")
        env = dict(FLT_REPORTS=str(base), FLT_OUT=str(base), FLT_DESIGN="integrated")
        calls = []
        with patch("publication_python.inspect", return_value={}), patch("publication_python.interpreter", return_value=sys.executable), \
             patch("check_ready.gwas_audit", side_effect=lambda *a: calls.append("audit")), \
             patch.object(w, "invoke", side_effect=lambda script, *a: calls.append(script)), \
             patch("prepare_cache.prepare", side_effect=lambda *a: calls.append("cache")):
            w.run_stage("prepare", env)
            self.assertEqual(calls, ["audit", "annotation_refs.py", "cache"])
            calls.clear(); w.run_stage("prepare", dict(env, FLT_DESIGN="gwas"))
            self.assertEqual(calls, ["audit", "annotation_refs.py"])


# Test followup bundles
import importlib.util
p=Path(__file__).resolve().with_name('workflow.py')
sys.path.insert(0,str(p.parent))
spec=importlib.util.spec_from_file_location('candidate',p); test_workflow=importlib.util.module_from_spec(spec); spec.loader.exec_module(test_workflow)
import csv
os.environ['FLT_DESIGN']='integrated'
registry=list(csv.DictReader((test_workflow.CONFIG/'panels.tsv').open(),delimiter='\t'))
original=test_workflow.graph('flt.sh','run',registry,20,None)
for j in original.values(): j['slots']=j['cores']
old={'jobs':original,'env':{'FLT_PYTHON':sys.executable}}
jobs=test_workflow.bundle_followups(old['jobs'])
assert len(jobs)==len(original)-5*len(registry),len(jobs)
assert sum('tasks' in j for j in jobs.values())==len(registry)
assert sum(len(j.get('tasks',{})) or 1 for j in jobs.values())==len(original)
for name,job in jobs.items():
 for dep in job['deps']: assert list(jobs).index(dep)<list(jobs).index(name)
 for task in job.get('task_order',[]):
  for dep in job['tasks'][task]['deps']:
   if dep in job['tasks']: assert job['task_order'].index(dep)<job['task_order'].index(task)
assert list(test_workflow.topological_jobs(json.loads(json.dumps(jobs,sort_keys=True))))[-1]=='flt-complete'
with tempfile.TemporaryDirectory() as t:
 root=Path(t); env=dict(old['env'])
 for key in ('FLT_TMP','FLT_OUT','FLT_QC','FLT_REPORTS','FLT_PREP','FLT_COHORT','FLT_SMR_INPUT'): env[key]=str(root/key)
 qc=root/'qc';qc.mkdir()
 plan=root/'plan.json';test_workflow.atomic_json(plan,dict(env=env,jobs=jobs,qc=str(qc)))
 bundle=next(n for n,j in jobs.items() if 'tasks' in j); job=jobs[bundle]
 for dep in job['deps']: test_workflow.atomic_json(root/(dep+'.status.json'),{'status':'done'})
 seen=[]; fail=['pair-annotation']
 def stage(stage,env):
  seen.append(stage)
  if stage in fail: raise RuntimeError('injected failure')
 test_workflow.run_stage=stage
 def child(argv,**kwargs):
  before=dict(os.environ)
  try:
   try: test_workflow.worker(argv[-2],argv[-1])
   except Exception as e: raise subprocess.CalledProcessError(1,argv) from e
  finally: os.environ.clear();os.environ.update(before)
 from unittest.mock import patch
 with patch.object(test_workflow.subprocess,"run",child):
  try: test_workflow.worker(str(plan),bundle)
  except subprocess.CalledProcessError: pass
  else: raise AssertionError('failure not propagated')
  assert json.loads((root/(bundle+'.status.json')).read_text())['status']=='failed'
  assert 'pair-coloc' not in seen
  fail.clear();test_workflow.worker(str(plan),bundle)
  assert seen.count('pair-placo')==1 and seen.count('pair-annotation')==2
  assert json.loads((root/(bundle+'.status.json')).read_text())['status']=='done'
  assert len(list((root/'task-logs').glob('*.out')))==6
print(f'PASS: {len(original)} tasks -> {len(jobs)} jobs; dependency order; failure propagation; successful task reuse; separate logs')


# Five-target graph, unconditional beverage selection and exact paper run binding.
from types import SimpleNamespace

from followup import run as followup
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"article"))
from paper_run import select_run

TARGETS=["anxiety","bald0","bmi","edu","mdd"]

class SweetRunTest(unittest.TestCase):
    def test_every_y_depends_on_its_own_four_layers(self):
        reg=[r for r in table(workflow.CONFIG/"panels.tsv") if r["id"] in TARGETS]
        with patch.dict(os.environ, {"FLT_DESIGN":"integrated","FLT_CONFIG":str(workflow.CONFIG),"FLT_TRAITS":""}):
            jobs=workflow.graph("flt.sh","run",reg,12,None)
        ancestors={}
        for n,row in workflow.topological_jobs(jobs).items():
            ancestors[n]=set(row["deps"]).union(*(ancestors[d] for d in row["deps"]))
        for y in TARGETS:
            targets={f"flt-sweet-fit-{y}-{k}" for k in ("img","prot","met","webq")}
            for job in targets:self.assertIn("flt-sweet-export",ancestors[job])
            self.assertEqual(set(jobs[f"flt-sweet-collect-{y}"]["deps"]),targets|{f"flt-sweet-genetics-{y}"})
            self.assertIn(f"flt-sweet-collect-{y}",ancestors["flt-complete"])

    def test_negative_screen_still_runs_sweet_pair(self):
        with tempfile.TemporaryDirectory() as temp:
            base=Path(temp);(base/"screen").mkdir()
            (base/"screen/pairs.tsv").write_text("food\toutcome\tgenetic_selected\tsweet_planned\tfield\tfood_label\nG738\tbald0\tFALSE\tTRUE\tcoffee_diff\tcoffee\nG855\tbald0\tFALSE\tTRUE\ttea_diff\ttea\nother\tbald0\tFALSE\tFALSE\tu\tu\n")
            env=dict(FLT_OUT=str(base),FLT_TMP=str(base/"tmp"),FLT_CONFIG=str(workflow.CONFIG),FLT_OUTCOME="bald0")
            ran=[]
            followup("pair-placo",env,lambda script,e:ran.append((e["FLT_PAIR_BRAIN"],e["FLT_PAIR_FLT"])))
            self.assertEqual(sorted(ran),[("bald0","G738"),("bald0","G855")])

    def test_lsf_waits_for_new_run_even_with_old_completion(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);base=root/"main";base.mkdir(parents=True)
            current=base
            (base/"completed.json").write_text('{"run":"run-001"}')
            plan=root/"plan.json";plan.write_text(json.dumps({"env":{"FLT_OUT":str(current)},"jobs":{"flt-complete":{}}}))
            (base/"active.json").write_text(json.dumps({"run":"latest","panel":"available","plan":str(plan)}))
            (root/"submission.json").write_text('{"flt-complete":{"status":"submitted","job_id":"7312"}}')
            shim=root/"bsub"
            shim.write_text("#!/bin/sh\ncat > \"$TEST_LSF_BODY\"\nprintf 'Job <8877> is submitted.\\n'\n")
            shim.chmod(0o755)
            args=SimpleNamespace(dir_output=root,output_dir=root/"paper",panel="available",paper_Y="edu",jobs=3)
            with patch.dict(os.environ,dict(submit="hpc",PATH=str(root)+os.pathsep+os.environ["PATH"],TEST_LSF_BODY=str(root/"body"))):
                self.assertIsNone(select_run(args,["each,nhb","--paper-Y","edu"]))
            receipt=json.loads(next((root/"paper/jobs").glob("*/submission.json")).read_text())
            self.assertEqual(receipt["status"],"submitted");self.assertIn("done(7312)",receipt["argv"])
            self.assertIn("--run-dir "+str(current),(root/"body").read_text())
            self.assertNotIn("run-001",(root/"body").read_text())


if __name__ == "__main__":
    unittest.main()
