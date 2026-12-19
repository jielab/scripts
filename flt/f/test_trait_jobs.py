"""Check the default LSF layout, dependency preservation and intra-job CPU limits."""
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
from trait_jobs import group_jobs, run_group

TRAITS = ("anxiety", "bald0", "bmi", "edu", "mdd")


class TraitJobTests(unittest.TestCase):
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
