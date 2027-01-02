"""Offline LSF rehearsal. Jobs are captured and executed locally on synthetic data."""
import gzip
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from test_three import ENTRY, fake

BSUB="""#!/usr/bin/env python3
import sys, json, os
from pathlib import Path
root=Path(os.environ["CAPTURE_DIR"])
i=400000+len(list(root.glob("*.json")))
(root/(str(i)+".json")).write_text(json.dumps(sys.argv[1:]))
(root/(str(i)+".cmd")).write_text(sys.stdin.read())
print("Job <"+str(i)+"> is submitted to queue <38>.")
"""


def second(t):
    for name,pop in [("gnomad","NFE"),("allofus","EUR")]:
        d=t/"3.allele3_scan"/name
        m=d/"metadata/manifest.json"
        a=json.loads(m.read_text())
        a["shards"].append({"chrom":"chr2","file":"chr2.tsv.gz"})
        m.write_text(json.dumps(a))
        with gzip.open(d/"shards/chr1.tsv.gz","rt") as src,gzip.open(d/"shards/chr2.tsv.gz","wt") as dst:
            dst.write(src.read().replace("chr1\t","chr2\t"))
    with gzip.open(t/"atlas/chr1.vcf.bgz","rt") as src,gzip.open(t/"atlas/chr2.vcf.bgz","wt") as dst:
        dst.write(src.read().replace("chr1\t","chr2\t"))
    # A previous chromosome is a valid negative control for annotation coverage.


class Dispatcher(unittest.TestCase):
    def setUp(self):
        self.work=tempfile.TemporaryDirectory()
        self.addCleanup(self.work.cleanup)
        d=Path(self.work.name)
        self.t=d/"analysis"/"allele3"
        self.rec=d/"records"
        self.rec.mkdir()
        exe=d/"bsub"
        exe.write_text(BSUB)
        exe.chmod(0o755)
        self.env=dict(os.environ,PATH=str(d)+":"+os.environ["PATH"],CAPTURE_DIR=str(self.rec),
              PYTHON_BIN=sys.executable,SHARED_PYTHON=sys.executable,ALLELE_PYTHON=sys.executable,
              DIR_WORK=str(d),ANALYSIS_ROOT=str(d/"analysis"),ALLELE_ANALYSIS_ROOT=str(self.t),
              DIR_ANNOT=str(d/"data/annot"),ALLELE_ATLAS_DIR=str(d/"data/annot/allele3/38/atlas"),ALLELE_IBDMIX_ROOT=str(d/"absent"),
              ALLELE_ARCHAIC_CACHE=str(d/"absent"),ALLELE_ERV_JOINED=str(d/"absent"),
              ALLELE_LOW_MAPPABILITY_BED=str(d/"absent"),ALLELE_REPEAT_MASK_BED=str(d/"absent"),
              PYTHONDONTWRITEBYTECODE="1",SUBMIT_WAIT="FALSE",ALLELE_JOB_QUEUE="38")
        for k in ("LSB_JOBID","LSB_DJOB_NUMPROC","ALLELE_BATCH_WORKER"):
            self.env.pop(k,None)

    def submit(self,script,*args):
        return subprocess.run(["bash",ENTRY/script,"run","--submit","hpc",*args],
                              env=self.env,check=True,capture_output=True,text=True).stdout

    def call(self,k,ok=True):
        i=str(400000+k)
        p=subprocess.run(["bash",self.rec/(i+".cmd")],env=dict(self.env,LSB_JOBID=i),
                          text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        if (p.returncode==0)!=ok:self.fail(p.stdout)
        return p.stdout

    def jobs(self):
        return [json.loads(f.read_text()) for f in sorted(self.rec.glob("*.json"))]

    def test_full_plan(self):
        self.submit("0.replicate.sh")
        self.submit("allele3.sh")
        self.submit("allele3.paper.sh")
        jobs=self.jobs()
        self.assertEqual([j[j.index("-J")+1] for j in jobs],
            ["allele3.rep"]*3+["allele3.prepare"]+["allele3.chr"+str(i) for i in range(1,23)]+
            ["allele3.merge","allele3.paper"])
        self.assertTrue(all(j[j.index("-q")+1]=="38" for j in jobs))
        self.assertIn(str(self.t/"0.replicate"),(self.rec/"400000.cmd").read_text())
        for i,module in enumerate(("reich","willerslev","sds")):
            self.assertNotIn("-w",jobs[i])
            self.assertIn("replicate.py "+module+" --out",(self.rec/(str(400000+i)+".cmd")).read_text())
        for j in jobs[4:26]:self.assertEqual(j[j.index("-w")+1],"ended(400003)")
        merge=jobs[26]
        self.assertEqual(re.findall(r"\d+",merge[merge.index("-w")+1]),[str(400004+k) for k in range(22)])

    def test_wait_requires_receipt(self):
        probe=self.rec.parent/"bjobs"
        probe.write_text('#!/bin/bash\necho "${!#} DONE"\n')
        probe.chmod(0o755)
        with self.assertRaises(subprocess.CalledProcessError) as error:
            self.submit("allele3.sh","--chr","1","--wait","TRUE")
        self.assertIn("Incomplete chromosome graph",error.exception.stderr)
        self.assertEqual(len(self.jobs()),3)

    def test_cold_and_resume(self):
        store=Path(self.env["DIR_ANNOT"])/"allele3/38"
        fake(store)
        second(store)
        self.t.mkdir(parents=True,exist_ok=True)
        (self.t/"throwaway").touch()
        shutil.rmtree(self.t)
        self.assertFalse(self.t.exists())
        args=["--chr","1,2","--ancient","off"]
        self.submit("allele3.sh",*args)
        self.assertEqual(len(self.jobs()),4)
        self.assertIn("Prepared 2",self.call(0))
        dest=self.t/"main/three/subsets/chr1_chr2/results"
        part=dest.parent/"cache/chr1/opportunity.tsv"
        self.assertIn("No successful scan",self.call(3,ok=False))
        self.assertFalse(dest.exists())
        with ThreadPoolExecutor(2) as pool:
            self.assertTrue(all("Scanning" in text for text in pool.map(self.call,[1,2])))
        self.assertIn("Published",self.call(3))
        main=(dest/"Main_Results.tsv").read_bytes()
        self.submit("allele3.paper.sh","--results",dest,"--out",self.t/"subset_paper")
        self.call(4)
        self.assertTrue((self.t/"subset_paper/Figures/Fig3_Context.pdf").is_file())
        original=part.stat().st_mtime_ns
        part2=part.parent.parent/"chr2"/part.name
        part2.write_text("changed\n")
        self.assertIn("receipt or shard changed",self.call(3,ok=False))
        self.assertEqual((dest/"Main_Results.tsv").read_bytes(),main)
        self.submit("allele3.sh",*args)
        self.call(5)
        self.assertIn("Reusing chr1",self.call(6))
        self.assertIn("Scanning chr2",self.call(7))
        self.call(8)
        self.assertEqual((dest/"Main_Results.tsv").read_bytes(),main)
        self.assertEqual(part.stat().st_mtime_ns,original)
        self.assertIn("different submission",self.call(3,ok=False))


if __name__=="__main__":unittest.main()
