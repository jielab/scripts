"""Regression test: both bare run commands return after bsub, with separate submissions."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ENTRY = Path(__file__).resolve().parents[2]


class TestLsfSubmission(unittest.TestCase):
    def test_main_and_paper_submit_without_foreground_wait(self):
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            tools = root/'bin'
            tools.mkdir()
            log = root/'bsub.json'
            log.write_text('[]')
            bsub = tools/'bsub'
            bsub.write_text(f'#!{sys.executable}\n' + """import json, os, sys
from pathlib import Path
log = Path(os.environ['TEST_BSUB_LOG'])
calls = json.loads(log.read_text())
calls.append(sys.argv[1:])
log.write_text(json.dumps(calls))
sys.stdin.buffer.read()
print(f'Job <{100 + len(calls)}> is submitted.')
""")
            bsub.chmod(0o755)
            for cmd in ('bjobs','bwait'):
                stub = tools/cmd
                stub.write_text('#!/bin/sh\nexit 99\n')
                stub.chmod(0o755)
            for relative in ('.conda/envs/py311/bin/python3','.conda/envs/allele3-evolution/bin/python'):
                path = root/relative
                path.parent.mkdir(parents=True)
                path.symlink_to(sys.executable)
            # This test submits jobs to a stub and never starts R.
            rbin = root/'.conda/envs/R4.5.3/bin'
            rbin.mkdir(parents=True)
            for name in ('R', 'Rscript'):
                (rbin/name).symlink_to(tools/'bwait')
            mask = root/'data/gen/1hgp/38/genomicSuperDups.bed'
            mask.parent.mkdir(parents=True)
            mask.write_text('chr1\t0\t1\n')
            project = root/'analysis'
            env = dict(PATH=str(tools)+':'+os.environ['PATH'], HOME=str(root),
                       HPC_ROOT=str(root), DIR_WORK=str(root), ALLELE_ANALYSIS_ROOT=str(project),
                       TEST_BSUB_LOG=str(log), SUBMIT_WAIT='TRUE', PYTHONDONTWRITEBYTECODE='1')
            for script in ('allele3.sh','allele3.paper.sh'):
                result = subprocess.run([str(ENTRY/script),'run'], env=env, text=True,
                                        capture_output=True, timeout=45)
                self.assertEqual(result.returncode, 0, result.stderr+result.stdout)
                self.assertNotIn('Waiting for', result.stdout)

            state = json.loads((project/'jobs/run/submission.json').read_text())
            self.assertIn('study_inventory', state['jobs'])
            calls = json.loads(log.read_text())
            self.assertNotIn('-K', calls[-1])
            self.assertNotIn('-w', calls[-1])
            self.assertEqual(calls[-1][calls[-1].index('-J')+1], 'allele3.paper')
            self.assertTrue(all('allele3.paper' not in args for args in calls[:-1]))
            self.assertEqual(len(calls), len(state['jobs'])+1)


if __name__ == '__main__':
    unittest.main()
