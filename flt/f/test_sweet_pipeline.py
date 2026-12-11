"""Five-target graph, unconditional beverage selection and exact paper run binding."""
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import workflow
from followup import run as followup
from gwas_inputs import table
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
            root=Path(temp);base=root/"main/results/available";base.mkdir(parents=True)
            current=base/"run-002";current.mkdir()
            (base/"completed.json").write_text('{"run":"run-001"}')
            plan=root/"plan.json";plan.write_text(json.dumps({"env":{"FLT_OUT":str(current)},"jobs":{"flt-complete":{}}}))
            (base/"active.json").write_text(json.dumps({"run":current.name,"plan":str(plan)}))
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

if __name__=="__main__":unittest.main()
