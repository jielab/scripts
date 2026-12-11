import unittest,threading,time
from trait_jobs import run_group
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
if __name__=='__main__':unittest.main()
