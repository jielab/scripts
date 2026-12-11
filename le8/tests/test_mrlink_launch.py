"""Regressions for allocated attempt roots and PLINK chromosome aliases."""
import argparse,csv,importlib.util,json,os,subprocess,sys,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
F=Path(__file__).resolve().parents[1]/'f'
sys.path.insert(0,str(F))
spec=importlib.util.spec_from_file_location('mrlink_parallel',F/'c2.parallel.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
class MRLaunchTests(unittest.TestCase):
 def files(self,prefix,extensions):
  prefix.parent.mkdir(parents=True,exist_ok=True)
  for ext in extensions:Path(str(prefix)+'.'+ext).write_text('fixture\n')
 def test_reference_aliases_and_population(self):
  with tempfile.TemporaryDirectory() as tmp:
   root=Path(tmp)/'pfile'
   self.files(root/'chrX',('pgen','psam','pvar.zst'))
   for chrom in ('23','X','chrX'):
    prefix,kind,keep,files=m.resolve_reference(root,'EUR',chrom)
    self.assertEqual((prefix,kind,keep),(root/'chrX','pfile',True));self.assertEqual(len(files),3)
   self.files(root.parent/'bfile/EUR/chr23',('bed','bim','fam'))
   prefix,kind,keep,files=m.resolve_reference(root,'EUR','X')
   self.assertEqual((prefix,kind,keep),(root.parent/'bfile/EUR/chr23','bfile',False))
   with self.assertRaisesRegex(ValueError,'No complete reference'):m.resolve_reference(root,'EUR','22')
   rows=[{'region':'23:100-200'}]
   with patch.dict(os.environ,{'MRLINK2_REF_BED':''}):
    actual=m.reference_identity_files(rows,['--reference-pfile-dir',str(root),'--reference-pop','EUR'])
   self.assertTrue(set(map(str,files))<=set(actual))
 def test_planned_worker_runs_reuses_and_retries_in_private_output(self):
  with tempfile.TemporaryDirectory() as tmp:
   root=Path(tmp);source=root/'gwas.tsv';source.write_text('fixture')
   jobs=root/'jobs.tsv';jobs.write_text('omics\ttrait\texposure\toutcome\tregion\nprotein\tTEST\t'+str(source)+'\t'+str(source)+'\t1:1-100\n')
   script=root/'worker.sh';script.write_text('''#!/usr/bin/env bash
set -eu
while (( $# )); do
 case "$1" in --outdir) out="$2";shift 2;; *) shift;; esac
done
printf 'omics\\ttrait\\tstatus\\tout_prefix\\tmessage\\nprotein\\tTEST\\tno_estimate\\t\\tfixture terminal result\\n' > "$out/mrlink2.status.tsv"
''')
   a=argparse.Namespace(jobs=jobs,worker_script=script,cache_root=root/'cache',identity_file=[str(source)],cad_gwas=str(source),eigh_backend='cpu',hash_mode='stat',inner_threads=1,job_memory_gib=1,ld_workspace_multiplier=8,job_base_gib=1)
   with patch.object(m,'batch_region_inputs',return_value={}),patch.dict(os.environ,{'LE8_REPLACE':'FALSE'}):
    task=m.build_tasks(a,[])[0]
    request=Path(task['argv'][task['argv'].index('--task')+1]);meta=json.loads(request.read_text());out=Path(meta['worker_outdir'])
    self.assertTrue(request.parent.is_dir());self.assertFalse(out.exists());self.assertEqual(out.parent,request.parent)
    run=subprocess.run(task['argv'],capture_output=True,text=True);self.assertEqual(run.returncode,0,run.stderr)
    run=subprocess.run(task['argv'],capture_output=True,text=True);self.assertEqual(run.returncode,0,run.stderr);self.assertIn('Reused validated checkpoint',run.stdout)
    reused=m.build_tasks(a,[])[0];self.assertEqual(reused['argv'],task['argv'])
    Path(task['outputs'][0]['path']).unlink()
    retried=m.build_tasks(a,[])[0];self.assertNotEqual(retried['argv'],task['argv'])
    run=subprocess.run(retried['argv'],capture_output=True,text=True);self.assertEqual(run.returncode,0,run.stderr)
    self.assertTrue(out.is_dir())
if __name__=='__main__':unittest.main()
