# Regression: source-sharded reduction must equal the merged input estimator.
import csv,gzip,tempfile,unittest,os
from pathlib import Path
from unittest.mock import patch
from primary_counts import summarize,workers_for
class PrimaryTests(unittest.TestCase):
 def test_shards_equal_merged(self):
  with tempfile.TemporaryDirectory() as tmp, patch.dict(os.environ,{'ALLELE_ALLOCATED_CORES':'2'}):
   root=Path(tmp);gp=[];ep=[];allg=[];alle=[]
   def write(name,rows):
    p=root/name
    with gzip.open(p,'wt') as f:
     w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
    return p
   for i in range(1,4):
    r=dict(chrom=str(i),context='AAA',af_bin='a',an_bin='n',sensitivity='strict',population_mode='all',threshold='5',n_sites=str(100+i),n_multi=str(i))
    g=[r];e=[dict(r,label='family:ERV1',block_id='b'+str(i))]
    gp.append(write('g'+str(i)+'.gz',g));ep.append(write('e'+str(i)+'.gz',e));allg+=g;alle+=e
   summarize(gp,ep,root/'shards');summarize([write('g.gz',allg)],[write('e.gz',alle)],root/'merged')
   self.assertEqual((root/'shards/enrichment_summary.tsv').read_text(),(root/'merged/enrichment_summary.tsv').read_text())
   self.assertEqual(workers_for(24),2)
if __name__=='__main__':unittest.main()
