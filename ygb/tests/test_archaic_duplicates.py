"""Synthetic VCF regression tests for repeated source rows. No HPC data required."""
import csv
import gzip
import json
from pathlib import Path
import unittest
from urllib.parse import unquote

import pysam
from pysam import bcftools

import test_archaic_panel as fixture


def replace_source(t, chrom, index, rows):
    """Rows are POS, REF, ALT, GT, FILTER, GQ, QUAL, DP [,FT]."""
    src = t.raw37/fixture.SAMPLES[index]/fixture.FILENAMES[index].format(chrom)
    with gzip.open(src, 'wt') as out:
        out.write('##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tOne\n')
        for (p, ref, alt, gt, filt, gq, qual, dp, *ft) in rows:
            fields = [gt, str(dp), str(gq), *(ft or ['.'])]
            print(chrom,p,'.',ref,alt,qual,filt,'.;RM','GT:DP:GQ:FT',':'.join(fields),sep='\t',file=out)
    Path(str(src)+'.tbi').unlink(missing_ok=True)


def read_table(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt') as f:
        return list(csv.DictReader(f,delimiter='\t'))


class TestDuplicateVCF(unittest.TestCase):
    def setUp(self):
        self.t = fixture.PanelTest()
        self.addCleanup(self.t.doCleanups)
        self.t.setUp()
        self.qc = self.t.r/'0.split_archaic/qc/37'

    def test_ambiguous_ref_site(self):
        t = self.t
        with pysam.BGZFile(str(t.fa[37]), 'wb') as out:
            out.write(b'>3\nACGTATCACTATGACAAMRRNA\n')
        pysam.faidx(str(t.fa[37]))
        replace_source(t,'3',0,[
            (17,'A','C','0/1','.',30,40,10),
            (17,'AM','A','0/1','.',30,40,10),
            (18,'M','C','0/1','.',30,40,10),
            (19,'R','A','0/1','.',30,40,10),
            (20,'R','A','0/1','.',30,40,10),
            (21,'N','T','0/1','.',30,40,10),
            (22,'A','G','0/1','.',30,40,10)])
        replace_source(t,'3',1,[(18,'M','C','0/1','.',30,40,10)])
        probe = t.call(37,'--chr','3',action='check')
        self.assertIn('PROBE_AMBIGUOUS_REF 3',probe.stdout)
        t.call(37,'--chr','3')
        with pysam.VariantFile(str(t.in37/'chr3.vcf.gz')) as v:
            self.assertEqual([r.pos for r in v.fetch('3',16)], [22])
        log = read_table(self.qc/'chr3.ambiguous_ref.tsv.gz')
        self.assertEqual([r['REF'] for r in log],['A','AM','M','M','R','R','N'])
        self.assertEqual(log[0]['REASON'],'SAME_POSITION')
        self.assertEqual(log[3]['SOURCE'],'Altai.2013')
        qc = json.loads((self.qc/'chr3.json').read_text())['qc']
        self.assertEqual(qc['ambiguous_ref']['3'],dict(sites=5,ambiguous_rows=6,skipped_rows=7))

    def test_61350(self):
        t = self.t
        with pysam.BGZFile(str(t.fa[37]), 'wb') as out:
            out.write(b'>1\nACGTATCACTATGACA'+b'T'*(61350-16)+b'\n')
        pysam.faidx(str(t.fa[37]))
        replace_source(t, '1', 1, [
            (61350,'T','.','0/0','.',99,318.89,105),
            (61350,'T','.','0/0','.',99,159.41,102)])
        probe = t.call(37,'--chr','1',action='check')
        self.assertIn('PROBE_DUPLICATES 1', probe.stdout)
        t.call(37,'--chr','1')
        with pysam.VariantFile(str(t.in37/'chr1.vcf.gz')) as v:
            r, = list(v.fetch('1',61349,61350))
            self.assertEqual(r.ref,'T')
            self.assertIsNone(r.alts)
            s = r.samples['Altai.2013']
            self.assertEqual((s['GT'],s['DP'],s['GQ'],s['SP']),((0,0),105,99,1))
            self.assertEqual(r.samples['Altai']['SP'],0)
        details = read_table(self.qc/'chr1.duplicates.tsv.gz')
        self.assertEqual([(r['QUAL'],r['ACTION']) for r in details],
                         [('318.89','KEEP'),('159.41','DROP_DUPLICATE')])
        total = read_table(self.qc/'chr1.duplicates.summary.tsv')[0]
        self.assertEqual([total[x] for x in ('duplicate_groups','duplicate_rows','collapsed_rows',
                                             'gt_agree','gt_conflicts')],['1','2','1','1','0'])

    def test_conflicts_distinct_raw_and_lift(self):
        t = self.t
        replace_source(t, '22', 1, [
            (1,'A','.','0/0','LowQual',99,980,80),
            (1,'A','.','0/0','.',97,990,90),
            (1,'A','.','0/0','PASS',18,6,32),
            (1,'A','.','0/0','PASS',19,5,10),
            (1,'A','.','0/0','PASS',99,970,77,'LowQual'),
            (2,'C','T','0/1','PASS',90,50,12),
            (2,'C','G','1/1','PASS',50,30,24),
            (2,'C','T','1/0','PASS',90,50,13),
            (3,'G','C','0/1','PASS',99,60,89),
            (3,'G','C','1/1','LowQual',1,3,6),
            (3,'G','C','0/1','PASS',87,50,80),
            (4,'T','.','./.','.',30,60,60),
            (4,'T','.','./.','.',60,45,40),
            (5,'A','.','./.','PASS',99,6,77),
            (5,'A','.','0/0','.',30,60,24),
            (6,'T','C','1|0','PASS',20,55,14),
            (6,'T','C','0|1','PASS',50,98,28),
            (7,'C','A','1','PASS',50,90,8),
            (7,'C','A','0','PASS',95,99,1),
            (8,'A','C,G','1|2','PASS',71.1,90,26),
            (8,'A','G,C','2|1','PASS',71.3,80,32),
            (9,'C','CT','1/1','PASS',40,50,16),
            (9,'CT','C','0/1','PASS',99,90,30),
            (10,'T','G','0/.','PASS',80,50,12),
            (10,'T','G','1/1','PASS',50,30,24),
            (11,'A','G','1/.','PASS',80,50,12),
            (11,'A','G','0/1','PASS',50,30,24)])
        t.call(37,'--chr','22','--keep-raw','TRUE')
        t.call(38,'--chr','22')
        with pysam.VariantFile(str(t.in37/'chr22.vcf.gz')) as v:
            rows=list(v.fetch())
            def samples(p):
                return [r.samples[1] for r in rows if r.pos==p and r.samples[1]['SP']==1]
            self.assertEqual(samples(1)[0]['DP'],10)
            self.assertEqual([r.alts for r in rows if r.pos==2],[('T',),('G',)])
            self.assertEqual([(s['GT'],s['DP']) for s in samples(2)],[((1,0),13),((1,1),24)])
            self.assertEqual(samples(8)[0]['GT'],(1,2))
            self.assertTrue(samples(8)[0].phased)
            self.assertEqual(samples(8)[0]['DP'],32)
            self.assertEqual(len(samples(9)),2)
            self.assertEqual(samples(4)[0]['DP'],40)
            self.assertEqual(samples(5)[0]['GT'],(0,0))
            self.assertEqual(samples(11)[0]['GT'],(0,1))
            self.assertEqual(len(unquote(samples(3)[0]['SRC']).splitlines()),3)
            for p in (3,6,7,10):
                s,=samples(p)
                self.assertEqual(s['GT'],(None,) if p==7 else (None,None))
                self.assertEqual((s['FT'],s['DP'],s['GQ'],s['SP']),('DUP_CONFLICT',None,None,1))
            self.assertEqual(next(r for r in rows if r.pos==3).samples[0]['GT'],(0,1))
        with pysam.VariantFile(str(t.out38/'chr22.vcf.gz')) as v:
            # REF changes at this site. Missing remains missing.
            r,=list(v.fetch('chr22',3,4))
            self.assertEqual(r.samples[1]['GT'],(None,None))
            self.assertEqual(r.samples[1]['FT'],'DUP_CONFLICT')
            self.assertEqual(r.samples[0]['GT'],(1,0))
        for b,root in [(37,t.in37),(38,t.out38)]:
            bcftools.norm('-c','e','-f',str(t.fa[b]),'-Ov',str(root/'chr22.vcf.gz'))
        q = json.loads((self.qc/'chr22.json').read_text())['qc']['duplicates']['22']['Altai.2013']
        self.assertEqual((q['repeated_sample_sites'],q['duplicate_groups'],q['different_alt_sites'],
                          q['different_ref_sites'],q['gt_conflicts'],q['gt_agree'],q['all_missing']),
                         (11,10,1,1,4,5,1))
        self.assertEqual(q['duplicate_rows'],24)
        self.assertEqual(q['collapsed_rows'],14)
        details=read_table(self.qc/'chr22.duplicates.tsv.gz')
        self.assertEqual(len(details),27)
        self.assertEqual(sum(r['ACTION']=='MASK_CONFLICT' for r in details),9)
        self.assertEqual(sum(r['ACTION']=='KEEP_DISTINCT' for r in details),3)

    def test_full_summary_and_partition(self):
        t = self.t
        replace_source(t,'X',3,[
            (60000,'A','G','1/0','.',80,80,12),
            (60000,'A','G','0/1','.',83,40,14),
            (60001,'A','G','1/1','PASS',40,40,30),
            (60001,'A','G','0/1','PASS',55,32,36)])
        t.call(37)
        qc = json.loads((self.qc/'archaic.json').read_text())['qc']
        self.assertEqual(qc['ambiguous_ref_total'],dict(sites=0,ambiguous_rows=0,skipped_rows=0))
        q = read_table(self.qc/'duplicates.summary.tsv')
        self.assertEqual(len(q),24*9)
        totals = {r['PART']:r for r in q if r['SAMPLE']=='TOTAL'}
        self.assertEqual(sum(int(r['duplicate_groups']) for r in totals.values()),2)
        self.assertEqual(totals['X']['gt_agree'],'1')
        self.assertEqual(totals['XY']['gt_conflicts'],'1')
        self.assertEqual(totals['X']['gt_conflicts'],'0')
        for k,p in [('X',60000),('XY',60001)]:
            details=read_table(self.qc/f'chr{k}.duplicates.tsv.gz')
            self.assertEqual([r['POS'] for r in details],[str(p)]*2)
            self.assertEqual({r['SAMPLE'] for r in details},{'Denisova.2013'})
        with pysam.VariantFile(str(t.in37.parent/'archaic.vcf.gz')) as v:
            a,b = list(v.fetch('X',59999,60001))
            self.assertEqual(a.samples[3]['DP'],14)
            self.assertEqual(b.samples[3]['FT'],'DUP_CONFLICT')
        xy=self.qc/'chrXY.duplicates.tsv.gz'
        old=xy.stat().st_mtime_ns
        (self.qc/'chrX.duplicates.tsv.gz').unlink()
        t.call(37,'--chr','X,XY')
        self.assertTrue((self.qc/'chrX.duplicates.tsv.gz').exists())
        self.assertEqual(xy.stat().st_mtime_ns,old)


if __name__=='__main__':
    unittest.main()
