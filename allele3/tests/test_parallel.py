"""Exercise frozen LSF scripts with isolated, synthetic PLINK, FASTA and liftover fixtures."""
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import test_dispatch as dispatch

PLINK="""#!/usr/bin/env python3
import sys
from pathlib import Path
def arg(k):return sys.argv[sys.argv.index(k)+1]
p=arg('--out')
c=arg('--chr')
d=Path(arg('--pfile')+'.pvar')
rows=d.read_text().splitlines()
Path(p+'.pvar').write_text('\\n'.join(x for x in rows if x.startswith('#') or x.split()[0]==c)+'\\n')
for s in ('.psam','.pgen','.log'):Path(p+s).write_text('simulation '+c)
"""

FASTA="""class FastaFile:
    references=['chr1','chr2','chrX','chrM']
    def __init__(self,p):pass
    def __enter__(self):return self
    def __exit__(self,*exc):pass
    def get_reference_length(self,c):return 1000
    def fetch(self,c,start,end):return 'A'*(end-start)
"""


class Parallel(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.d=d=Path(tmp.name)
        self.rec=d/'records'
        self.rec.mkdir()
        for name,body in [('bsub',dispatch.BSUB),('plink2',PLINK),('liftOver','#!/bin/bash\ncp "$2" "$4"\ntouch "$5"\n')]:
            (d/name).write_text(body)
            (d/name).chmod(0o755)
        (d/'pysam.py').write_text(FASTA)
        self.env=dict(os.environ,PATH=str(d)+':'+os.environ['PATH'],PYTHONPATH=str(d),
            PYTHONDONTWRITEBYTECODE='1',DIR_WORK=str(d),DIR_GEN=str(d/'gen'),DIR_FILES=str(d/'files'),
            DIR_DATA=str(d/'data'),DIR_ANNOT=str(d/'data/annot'),ANALYSIS_ROOT=str(d/'analysis'),
            ALLELE_ANALYSIS_ROOT=str(d/'analysis/allele3'),ALLELE_JOB_QUEUE='38',
            PYTHON_BIN=sys.executable,ALLELE_PYTHON=sys.executable,SHARED_PYTHON=sys.executable,
            CAPTURE_DIR=str(self.rec),SUBMIT_WAIT='FALSE')
        for k in ('LSB_JOBID','LSB_DJOB_NUMPROC','ALLELE_BATCH_WORKER','ALLELE3_DEFER_HERV'):self.env.pop(k,None)
        self.src=d/'gen/ancient/37'
        self.out=d/'gen/ancient/38'
        self.src.mkdir(parents=True)
        for f in ['ancient.pgen','ancient.psam','chain','fa','fa.fai']:(self.src/f).write_text('synthetic')
        (self.src/'ancient.pvar').write_text('##reference=GRCh37\n#CHROM\tPOS\tID\tREF\tALT\n'
                '1\t19\ta\tA\tG\n2\t21\tb\tA\tT\n1\t27\tc\tG\tC\n')

    def cli(self,script,*args):
        p=subprocess.run(['bash',dispatch.ENTRY/script,*args,'--submit','hpc'],env=self.env,
                text=True,capture_output=True)
        if p.returncode:self.fail(p.stderr+p.stdout)
        return p.stdout

    def ancient(self,*args):
        return self.cli('0.split_ancient.sh','run','--chain',self.src/'chain','--fasta',self.src/'fa',*args)

    call=dispatch.Dispatcher.call
    jobs=dispatch.Dispatcher.jobs

    def test_panel(self):
        self.ancient('--chromosomes','1,2')
        jobs=self.jobs()
        self.assertEqual([j[j.index('-J')+1] for j in jobs],
            ['allele3.ancient.split.'+k for k in ('prepare','chr1','chr2','merge')])
        self.assertEqual(jobs[3][jobs[3].index('-w')+1],'ended(400001) && ended(400002)')
        self.call(0)
        self.assertTrue((self.out/'ancient.prepare.inprogress').exists())
        self.assertIn('Unsuccessful prerequisite',self.call(3,ok=False))
        with ThreadPoolExecutor(2) as pool:list(pool.map(self.call,[1,2]))
        self.assertIn('COMPLETE',self.call(3))
        self.assertFalse((self.out/'ancient.prepare.inprogress').exists())
        rows=(self.out/'ancient.pvar').read_text().splitlines()
        self.assertEqual(rows[0],'##reference=GRCh38')
        self.assertEqual([r.split()[2] for r in rows[2:]],['a','b','c'])
        self.assertEqual([r.split()[1] for r in rows[2:]],['19','21','-1'])
        self.assertTrue((self.out/'ancient.prepare.json').is_file())
        self.assertEqual((self.out/'ancient.pgen').read_bytes(),(self.src/'ancient.pgen').read_bytes())

    def test_auto_and_optional_contigs(self):
        plan=json.loads(self.ancient('--plan-only'))
        self.assertEqual(plan['job_count'],27)
        self.assertEqual([j['key'] for j in plan['jobs'][-4:]],['chrX','chrY','chrM','merge'])
        self.assertFalse(self.jobs())
        self.ancient()
        self.call(0)
        self.assertIn('SKIP absent contig',self.call(23))
        self.assertFalse((self.out/'pfile/chrX.pvar').exists())
        (self.src/'ancient.psam').write_text('changed source')
        self.assertIn('Inputs changed',self.call(1,ok=False))
        self.assertFalse((self.out/'ancient.prepare.json').exists())

    def test_scans(self):
        for co in ('gnomad','allofus'):
            d=self.d/'data/annot'/co/'38/sites'
            d.mkdir(parents=True)
            for c in range(1,23):(d/f'chr{c}.vcf.bgz').write_text('planning fixture only')
        def plan(*args):
            s=self.cli('3.allele3_scan.sh',*args,'--plan-only')
            return json.loads(s[s.index('{'):])['plan']['jobs']
        auto=plan('run')
        separate=plan('run','--scans-only')
        later=plan('highlights')
        self.assertEqual([j['id'] for j in auto[:-1]],[j['id'] for j in separate])
        self.assertEqual(len(separate),70)
        self.assertEqual([j['id'] for j in later],['scan_highlights'])
        self.assertEqual(auto[-1]['lsf_name'],later[0]['lsf_name'])
        self.assertEqual(auto[-1]['argv'],later[0]['argv'])
        data=self.d/'data/annot/allele3/38'
        command=later[0]['argv']
        for flag,rel in [('--herv-input-dir','2.herv_scan'),('--out','3.allele3_scan/herv_highlights'),
                         ('--gnomad','3.allele3_scan/gnomad'),('--allofus','3.allele3_scan/allofus')]:
            self.assertEqual(Path(command[command.index(flag)+1]),data/rel)
        for job in separate:
            argv=job['argv']
            spec=json.loads(argv[argv.index('--spec')+1])
            self.assertTrue(Path(spec['out']).is_relative_to(data/'3.allele3_scan'))
        self.assertTrue(all('.run' not in j['lsf_name'] for j in auto+later))
        self.assertFalse(self.jobs())


if __name__=='__main__':unittest.main()
