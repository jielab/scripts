"""Exercise durability, reuse, partial tissue failure and unexpected non-QC errors."""
import csv
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

class SMRPanelTests(unittest.TestCase):
    def test_partial_all_failed_and_retry(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            code = Path(__file__).resolve().parent
            binary = d/"smr"
            binary.write_text("""#!/usr/bin/env python3
import os, pathlib, sys
a=sys.argv
ref=pathlib.Path(a[a.index('--beqtl-summary')+1])
g=pathlib.Path(a[a.index('--gwas-summary')+1])
out=pathlib.Path(a[a.index('--out')+1]+'.smr')
with open(os.environ['CALLS'],'a') as f: print(ref.name,g.name,file=f)
rule=pathlib.Path(str(ref)+'.esi').read_text().strip()
if rule=='broken': sys.exit(11)
if g.stem=='G738' and rule=='fail':
    print('ERROR: the analysis stopped because more than 5% of the SNPs were removed by the allele frequency difference check')
    sys.exit(0)
out.write_text('probeID Gene p_SMR p_HEIDI\\np1 GENE .001 .20\\n')
""")
            binary.chmod(0o755)
            for name in ("blood","cortex"):
                for ext in ("epi","besd","esi"):(d/f"{name}.{ext}").write_text("fail" if name=="blood" else "ok")
            for ext in ("bed","bim","fam"):(d/f"ld.{ext}").write_text("ld")
            for trait in ("G738","edu"):(d/f"{trait}.ma").write_text(trait)
            env=dict(os.environ, FLT_SMR=str(binary), FLT_CODE=str(code), FLT_OUT=str(d/"out"),
                 FLT_TMP=str(d/"tmp"), FLT_CACHE=str(d/"cache"), FLT_SMR_TISSUES="eQTLGen BrainMeta_Cortex",
                 FLT_EQTLGEN=str(d/"blood"), FLT_BRAINMETA=str(d/"cortex"), FLT_PAIR_FLT="G738",
                 FLT_PAIR_BRAIN="edu", FLT_MR_LD_PREFIX=str(d/"ld"), FLT_SMR_INPUT=str(d),
                 WORKFLOW_CORES="1",FLT_PYTHON=sys.executable,CALLS=str(d/"calls"))
            def run():return subprocess.run(["bash",str(code/"s4_2_flt_smr.sh")],env=env,capture_output=True)
            result=run()
            self.assertEqual(result.returncode,0,result.stderr)
            root=d/"out/04smr"
            self.assertEqual((root/"tissues.txt").read_text().split(),["BrainMeta_Cortex"])
            with (root/"matched.tsv").open() as f: self.assertEqual(list(csv.DictReader(f,delimiter="\t"))[0]["both_bonferroni_pass"],"True")
            self.assertIn("eQTLGen\tG738\tfrequency_QC_failed",(root/"panel-status.tsv").read_text())
            self.assertEqual(run().returncode,0)
            self.assertEqual(len((d/"calls").read_text().splitlines()),4)
            (d/"cortex.esi").write_text("fail")
            self.assertEqual(run().returncode,42)
            (d/"cortex.esi").write_text("broken")
            self.assertNotIn(run().returncode,[0,42])

if __name__ == "__main__": unittest.main()
