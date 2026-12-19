"""Real BGZF/tabix genotype fixture covering split records, QC and callability."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import pandas as pd
import pysam
from h1_joint_gt import conflicting_build


class JointGenotypes(unittest.TestCase):
    def test_conflicting_ref_header(self):
        header=pysam.VariantHeader()
        header.add_line('##reference=file:///references/hs37d5.fa')
        header.add_line('##contig=<ID=1,length=248956422>')
        self.assertTrue(conflicting_build(header,'1'))

    def test_indexed_query(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            text=root/'joint.vcf'
            head=['##fileformat=VCFv4.2','##contig=<ID=1,length=248956422>',
                '##contig=<ID=3,length=198022430>','##FILTER=<ID=BAD,Description="Failed">',
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
                '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">',
                '##FORMAT=<ID=FT,Number=1,Type=String,Description="Filter">',
                '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4']
            def rec(pos, ref='A', alt='T,C,G', gt=('0/1','2/3','0|1','2|3'),fil='PASS',fmt='GT',chrom='1'):
                return '\t'.join(map(str,(chrom,pos,'.',ref,alt,'.',fil,'.',fmt,*gt)))
            lines=[rec(1),rec(2,alt='T',gt=('0/1',)*4),rec(2,alt='G',gt=('0/1',)*4),
                rec(3,gt=('./.','0/.','./2','.')), rec(4,ref='C',alt='A,T,G'),
                rec(5,fil='BAD'),rec(6,alt='T,G'),rec(7,gt=('0/1','0/0','0/0','./.')),
                rec(8,gt=('0/1:PASS','2/3:BAD','./.:PASS','./.:PASS'),fmt='GT:FT'),
                rec(11,ref='AA',alt='A',gt=('0/1',)*4),rec(15,chrom='3')]
            text.write_text('\n'.join(head+lines)+'\n')
            vcf=root/'joint.vcf.gz'
            pysam.tabix_compress(str(text),str(vcf))
            pysam.tabix_index(str(vcf),preset='vcf')
            cases=[('chr1',i) for i in [1,2,3,4,5,6,7,8,10,12]]+[('chr2',15),('chr3',15)]
            path=root/'panel.tsv'
            data=[dict(population=pop,chrom=c,pos=i,ref='A',anchor='T',extra_count=2,bases='C,G',band='40_50')
                  for pop in ('ALL','AFR') for c,i in cases]
            pd.DataFrame(data).to_csv(path,sep='\t',index=False)
            out=root/'out'
            cmd=[sys.executable,str(Path(__file__).with_name('h1_joint_gt.py')),'--panels',str(path),
                '--vcf-pattern',str(vcf),'--out',str(out)]
            subprocess.run(cmd,check=True,capture_output=True,text=True)
            tab=pd.read_table(out/'gt_sites.tsv').query("population=='ALL'").set_index(['chrom','pos'])
            expected=['four_bases_in_joint_GT','split_records','no_eligible_called_genotypes','reference_mismatch',
                      'site_filter_not_PASS','incomplete_ALT_set','fewer_than_four_in_called_GT',
                      'fewer_than_four_in_called_GT','no_record_at_position','overlap_only',
                      'contig_absent','GRCh38_contig_length_unverified']
            self.assertEqual([tab.at[c,'status'] for c in cases],expected)
            self.assertEqual(tab.loc[('chr1',1),['AN','AC_A','AC_T','AC_C','AC_G','each_AC_ge2']].tolist(),
                             [8,2,2,2,2,1])
            self.assertEqual(tab.at[('chr1',8),'AN'],2)
            self.assertEqual(json.loads((out/'settings.json').read_text())['unique_candidates'],12)
            summary=pd.read_table(out/'gt_summary.tsv')
            self.assertEqual(int(summary.query("population=='union'").candidate_sites.sum()),12)
            # Passing a stricter call-rate threshold retains the audit counts.
            out2=root/'rerun'
            subprocess.run(cmd[:-1]+[str(out2),'--min-call-rate','.95'],check=True,capture_output=True,text=True)
            t2=pd.read_table(out2/'gt_sites.tsv').query("pos==7")
            self.assertTrue(t2.status.eq('insufficient_callability').all())


if __name__=='__main__':
    unittest.main()
