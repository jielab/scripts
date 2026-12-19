"""Dependency-preserving serial consolidation and resumable worker checks."""
import copy
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import workflow as w


def job(stage, deps=(), cores=1):
    return dict(stage=stage, deps=list(deps), cores=cores, slots=cores, env={})


class SerialJobTests(unittest.TestCase):
    def test_join_and_parallel_branches(self):
        graph = dict(left=job("left"), right=job("right"),
                     collect=job("collect", ["left", "right"], 2),
                     fit=job("fit", ["collect"], 4),
                     finish=job("finish", ["collect", "fit"]))
        compact = w.bundle_serial(graph)
        self.assertEqual(len(compact), 3)
        self.assertEqual(compact["left"]["deps"], [])
        self.assertEqual(compact["right"]["deps"], [])
        serial = next(j for j in compact.values() if "tasks" in j)
        self.assertEqual(serial["task_order"], ["collect", "fit", "finish"])
        self.assertEqual(set(serial["deps"]), {"left", "right"})
        self.assertEqual(serial["cores"], 4)

    def test_fanout_is_not_serialized(self):
        graph = dict(root=job("root"), first=job("first", ["root"]), second=job("second", ["root"]))
        self.assertEqual(len(w.bundle_serial(graph)), 3)

    def test_existing_bundle_flattening_and_failure_recovery(self):
        original = dict(a=job("a"), b=job("b", ["a"]))
        graph = dict(ab=dict(stage="serial", deps=[], cores=1, slots=1, env={},
                            tasks=original, task_order=["a", "b"]), c=job("c", ["ab"]))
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
        with patch("resources.inspect", return_value={}), patch("publication_python.interpreter", return_value=sys.executable), \
             patch("check_ready.gwas_audit", side_effect=lambda *a: calls.append("audit")), \
             patch.object(w, "invoke", side_effect=lambda script, *a: calls.append(script)), \
             patch("prepare_cache.prepare", side_effect=lambda *a: calls.append("cache")):
            w.run_stage("prepare", env)
            self.assertEqual(calls, ["audit", "annotation_refs.py", "cache"])
            calls.clear(); w.run_stage("prepare", dict(env, FLT_DESIGN="gwas"))
            self.assertEqual(calls, ["audit", "annotation_refs.py"])


if __name__ == "__main__": unittest.main()
