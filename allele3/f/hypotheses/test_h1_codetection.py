"""Exercise dual detections, chromosome denominators, and AF reclassification."""
import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd
from h1_codetection import BANDS, CHRS, benchmark, composition_full
from h1_threshold import read_cases

HERE=Path(__file__).resolve().parent


class DualDetection(unittest.TestCase):
    def test_independence_bound_unknown_margins(self):
        rows=pd.DataFrame([dict(MAF_bin=BANDS[0],impact='high',tested=17,extra_one=7,extra_two=2)])
        got=benchmark(rows,'test').iloc[0]
        self.assertAlmostEqual(got.max_expected_both_under_null,30/17)
        # Feasible candidate margins range from 2+9 to 9+2.
        for u in range(2,10):
            self.assertLessEqual(u*(11-u)/17,got.max_expected_both_under_null)

    def test_identical_all_chromosomes(self):
        rows=[]
        for chrom in CHRS:
            for b in (BANDS[0],BANDS[-1]):
                for impact in ('lower','high'):
                    rows.append(dict(chrom=chrom,context='ACC',anchor='T',AN_bin=15,impact=impact,
                        MAF_bin=b,tested=100,extra_one=8,extra_two=2 if b==BANDS[0] else 8))
        ratios=composition_full(pd.DataFrame(rows))
        np.testing.assert_allclose(ratios.ratio,2.5)
        np.testing.assert_allclose(ratios.ci_low,ratios.ci_high)

    def test_higher_cutoff_retains_denominator(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            cross=root/'cross'/'ALL'
            (cross/'shards').mkdir(parents=True)
            ao=root/'summary'/'allofus'
            (ao/'qc').mkdir(parents=True)
            (ao/'shards').mkdir()
            cases=[]; counts=[]; meta=[]
            for c in CHRS:
                shard=cross/'shards'/c
                shard.mkdir()
                tab=[]
                for i, b in enumerate(BANDS):
                    tab.append(dict(chrom=c,context='ACC',anchor='T',AN_bin=15,MAF_bin=b,
                        impact='lower',tested=20,extra_one=0,extra_two=1))
                    cases.append(dict(chrom=c,pos=i+1,ref='G',anchor='A',context='ACC',AN_bin=15,
                        band=b,extra_count=2,bases='C,T',anchor_AF=.2,population='ALL'))
                counts+=tab
                pd.DataFrame(tab).to_csv(shard/'counts.tsv',index=False,sep='\t')
                path=ao/'shards'/f'{c}.tsv.gz'
                meta.append(dict(chrom=c,file=path.name))
                with gzip.open(path,'wt') as h:
                    h.write('chrom\tpos\tpopulation\tref\talts\talt_afs\tcount_mode\tflags\tref_evidence\n')
                    for pos in range(1,7):
                        h.write(f'{c}\t{pos}\tALL\tG\tA,C,T\t0.2,0.0002,0.0008\tAF_only\t.\tunknown\n')
            (ao/'qc'/'manifest.json').write_text(json.dumps(dict(status='complete',build='GRCh38',target='allofus',
                populations=['ALL'],shards=meta)))
            (cross/'settings.json').write_text(json.dumps(dict(population='ALL',chromosomes=CHRS,min_peer_AF=.0001)))
            rates=pd.DataFrame(counts).groupby(['MAF_bin','impact'])[['tested','extra_one','extra_two']].sum()
            rates.to_csv(cross/'rates.tsv',sep='\t')
            panel=root/'cases.tsv'
            pd.DataFrame(cases).to_csv(panel,sep='\t',index=False)
            cmd=[sys.executable,str(HERE/'h1_threshold.py'),'--cross-root',str(cross.parent),
                '--summary-root',str(ao.parent),'--population','ALL','--panel',str(panel),
                '--workers','2','--out',str(root/'out')]
            subprocess.run(cmd,check=True,capture_output=True,text=True)
            got=pd.read_table(root/'out'/'threshold_rates.tsv').groupby('extra_AF_cutoff')[
                ['tested','extra_one','extra_two']].sum()
            np.testing.assert_array_equal(got.values,[[2640,0,132],[2640,132,0],[2640,0,0]])
            audit=pd.read_table(root/'out'/'case_audit.tsv')
            self.assertEqual(len(audit),132)
            self.assertEqual(set(audit.anchor),{'T'})
            cases[0]['bases']='A,T'
            with self.assertRaisesRegex(ValueError,'baseline base identities'):
                read_cases(('chr1','ALL',ao/'shards/chr1.tsv.gz',pd.DataFrame(cases[:6]),.0001))


if __name__=='__main__':
    unittest.main()
