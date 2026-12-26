"""Run with PYTHONPATH=allele3/f:allele3/f/hypotheses python -m unittest discover -s allele3/f/hypotheses."""

# Test hypotheses
import gzip
import json
from pathlib import Path
import sqlite3
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

from dose import run_one
from signed import fit
from panel import draw
from predict import export, LENGTH
from shared import BANDS, CHRS, reference
from signed import estimates

SCRIPTS=Path(__file__).resolve().parent


class TestAnalysis(unittest.TestCase):
    def test_common_support_and_interaction(self):
        rows=[]
        for c in CHRS[:3]:
            for j,b in enumerate(BANDS):
                for i,impact in enumerate(['lower','high']):
                    rows.append([c,'ACA','G',16,b,impact,1000,10+j*(1+i),j])
        rows.append(['chr1','GCG','T',16,BANDS[0],'high',9,9,0])
        x=pd.DataFrame(rows,columns='chrom context anchor AN_bin MAF_bin impact tested extra_one extra_two'.split())
        support,eff=run_one(x,BANDS,True,'ALL','dose')
        e=pd.DataFrame(eff)
        q=e.query("band=='40_50' and measure=='interaction_RD_vs_first'").set_index('endpoint')
        self.assertAlmostEqual(q.loc['any','estimate'],500.)
        self.assertAlmostEqual(q.loc['exactly_one','estimate']+q.loc['both','estimate'],q.loc['any','estimate'])
        self.assertEqual(support[1]['tested'],3000)
        self.assertEqual(support[1]['before_support'],3009)
        _,empty=run_one(x[x.MAF_bin==BANDS[0]],BANDS,True,'ALL','dose')
        self.assertTrue(pd.DataFrame(empty).estimate.isna().all())

    def test_full_dose_command(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            for pop in ('ALL','AFR'):
                d=root/pop
                frames=[]
                for c in CHRS:
                    shard=d/'shards'/c;shard.mkdir(parents=True)
                    x=pd.DataFrame([[c,'CCC','T',13,b,i,100,1,0 if i=='high' else j] for j,b in enumerate(BANDS) for i in ('lower','high')],
                                   columns='chrom context anchor AN_bin MAF_bin impact tested extra_one extra_two'.split())
                    x.to_csv(shard/'counts.tsv',sep='\t',index=False);frames.append(x)
                pd.concat(frames).groupby(['MAF_bin','impact'])[['tested','extra_one','extra_two']].sum().to_csv(d/'rates.tsv',sep='\t')
                (d/'settings.json').write_text(json.dumps(dict(chromosomes=CHRS,population=pop)))
            subprocess.run([sys.executable,str(SCRIPTS/'dose.py'),'--cross-root',str(root),'--out',str(root/'result')],check=True)
            e=pd.read_table(root/'result/effects.tsv')
            z=e.query("population=='ALL' and band=='40_50' and design=='dose' and endpoint=='any' and impact=='all' and measure=='RD_vs_first'").iloc[0]
            self.assertAlmostEqual(z.estimate,2500)
            self.assertAlmostEqual(z.ci_low,z.ci_high)
            missing=e.query("endpoint=='both' and measure=='RR_vs_first' and impact=='high'")
            self.assertTrue(missing.estimate.isna().all())

    def test_matching_and_separation(self):
        def row(i,event):
            return ('chr1',i,'C','A','ACA',14,'01_05',event,'.',0,.02,'anchor')
        rows=[(('ACA','A',14,'01_05'),row(i,int(i<4))) for i in range(1,30)]
        a,_=draw(lambda:iter(rows),2,91)
        b,_=draw(lambda:iter(reversed(rows)),2,91)
        self.assertEqual(a,b);self.assertEqual(len(a),9)
        self.assertEqual(len({r[1] for r in a}),9)
        self.assertAlmostEqual(fit([('chr1',np.array([1.,0.])),('chr2',np.array([0.,1.]))]),0)
        self.assertTrue(np.isnan(fit([('chr1',np.array([0.,1.]))])))
        self.assertTrue(np.isnan(fit([('chr1',np.array([0.,0.]))])))

    def test_null_uses_other_chromosomes(self):
        frame=pd.DataFrame(dict(chrom=['chr1','chr2'],context='ACA',anchor_base='T',first=[1.,0.],
                           w=[1.,1.],advantage=[1.,1.],rival_advantage=[-1.,-1.],win=[1.,1.]))
        metrics,n=estimates(frame)
        self.assertEqual(n,2);self.assertAlmostEqual(metrics['excess_advantage_over_context_null'],2.)
        self.assertEqual(estimates(frame.iloc[:1])[1],0)

    def test_real_entry_points_on_small_sites(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td)
            def run(cmd,*args):
                from integrated_modules import hypothesis_entry
                module, flags = hypothesis_entry(cmd)
                subprocess.run([sys.executable,str(SCRIPTS/(module+'.py')),*flags,*map(str,args)],check=True,text=True)
            fa=root/'ref.fa';seq='C'*20000
            offsets=[]
            with fa.open('w') as h:
                for c in CHRS[:3]:
                    h.write('>'+c+'\n');offsets.append(h.tell());h.write(seq+'\n')
            Path(str(fa)+'.fai').write_text(''.join(f'{c}\t20000\t{o}\t20000\t20001\n' for c,o in zip(CHRS,offsets)))
            cross=root/'cross'; store=root/'step3'
            positions=list(range(8998,9006))
            cats=[0,1,0,2,0,1,0,2]
            band=['01_05']*4+['40_50']*4
            for pop in ['ALL','AFR']:
                dest=cross/pop;dest.mkdir(parents=True)
                cfg=dict(population=pop,chromosomes=CHRS[:3],min_gnomad_AN=10000,min_peer_AF=.0001,masks=[],
                         fasta=str(fa),summary_root=str(store))
                (dest/'settings.json').write_text(json.dumps(cfg))
                pd.DataFrame([[b,12,3,3] for b in [BANDS[0],BANDS[-1]]],
                             columns=['MAF_bin','tested','extra_one','extra_two']).to_csv(dest/'rates.tsv',sep='\t',index=False)
                pd.DataFrame([[c,positions[1],'C','T','A','G',pop,1,1] for c in CHRS[:3]],
                             columns='chrom pos ref anchor extra rival population eligible_on_chrom sampled_on_chrom'.split()
                            ).to_csv(dest/'profile_targets.tsv',sep='\t',index=False)
            for target in ['gnomad','allofus']:
                base=store/target
                (base/'qc').mkdir(parents=True);(base/'shards').mkdir()
                shards=[]
                for c in CHRS[:3]:
                    path=base/'shards'/(c+'.tsv.gz')
                    shards.append(dict(chrom=c,file='shards/'+path.name))
                    with gzip.open(path,'wt') as f:
                        f.write('chrom\tpos\tpopulation\tref\talts\talt_afs\tref_evidence\tcount_mode\tflags\tAN\talt_acs\tref_ac\n')
                        for pos,y,b in zip(positions,cats,band):
                            a=200 if b==BANDS[0] else 5500
                            for pop in ['ALL','AFR']:
                                extra='T,A,G' if y==2 else 'T,A' if y else 'T'
                                info=[c,pos,pop,'C','T','0.02','observed','joint_VCF_record','.',10000,a,10000-a] if target=='gnomad' else [
                                      c,pos,pop,'C',extra,','.join(['0.2']+['0.001']*y),'unknown','AF_only','.','.','.','.']
                                f.write('\t'.join(map(str,info))+'\n')
                (base/'qc/manifest.json').write_text(json.dumps(dict(target=target,build='GRCh38',status='complete',
                                                                     populations=['ALL','AFR'],shards=shards)))
            run('panel','--cross-root',cross,'--population','ALL','--out',root/'panel')
            panel=pd.read_table(root/'panel/matched_panel.tsv')
            self.assertEqual(len(panel),24);self.assertEqual(set(panel.minor_role),{'ref','anchor'})
            self.assertEqual(panel.duplicated(['chrom','pos']).sum(),0)
            class Track:
                metadata=pd.DataFrame({'name':['lung']})
            def predict(seq):
                t=Track();base=seq[LENGTH//2];t.values=np.broadcast_to(float('CGAT'.index(base)),(LENGTH,1))
                return t
            profile_dir=root/'m';profile_dir.mkdir()
            with reference(fa) as ref,sqlite3.connect(':memory:') as cache:
                export(panel,ref,'TEST',predict,cache,profile_dir)
                second=root/'cache_reuse';second.mkdir()
                def fail(seq):
                    raise AssertionError('Cache miss')
                export(panel,ref,'TEST',fail,cache,second)
                self.assertEqual((second/'profiles.tsv').read_bytes(),(profile_dir/'profiles.tsv').read_bytes())
            args=['--profiles',profile_dir/'profiles.tsv','--feature-schema',profile_dir/'features.tsv']
            run('signed','--cross-root',cross,'--fasta',fa,*args,'--out',root/'signed')
            e=pd.read_table(root/'signed/signed_estimates.tsv')
            self.assertTrue(e.complete.eq(3).all());self.assertTrue(e.query("metric=='extra_anchor_advantage'").estimate.gt(0).all())
            run('matched','--panel',root/'panel/matched_panel.tsv',*args,'--out',root/'matched')
            b=pd.read_table(root/'matched/both_extra.tsv');self.assertTrue(b.complete.eq(6).all())
            orient=pd.read_table(root/'matched/orientation.tsv')
            ot=orient.query("outcome=='clean_single' and metric=='minor_advantage'").set_index('minor_role')
            self.assertAlmostEqual(ot.loc['ref','estimate'],-ot.loc['anchor','estimate'])


# Real BGZF/tabix genotype fixture covering split records, QC and callability.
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


# Exercise dual detections, chromosome denominators, and AF reclassification.
from h1_codetection import benchmark, composition_full
from h1_codetection import read_cases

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
            cmd=[sys.executable,str(HERE/'h1_codetection.py'),'h1-threshold','--cross-root',str(cross.parent),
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


# Targeted regression checks for the paired H2 analyses.
from collections import defaultdict
import csv
from tempfile import TemporaryDirectory


from predict import summarize as summarize_chemistry

from functional_choice import CodingIndex, CODE, COMP
from functional_choice import add, analyze, canonical, estimates as choice_estimates, rank_candidates, scalar_scores


class Fasta:
    def __init__(self, seq):
        self.seq=seq

    def _read(self, chrom, start, end):
        return self.seq[start:end]

    def context(self, chrom, pos):
        return self.seq[pos-2:pos+1]


class FunctionalChoice(unittest.TestCase):
    def test_context_canonicalization_and_ranked_assignments(self):
        self.assertEqual(canonical("ACG","C","T","G","A",.5),canonical("CGT","G","A","C","T",.5))
        base=dict(ref="A", ranked_alts="C,G", ranked_afs=".5,.1", n_observed_alt=2,
                  n_ranked_alt=2,n_qualified_alt=2,unreported_alt="T",unreported_evidence="not_reported")
        self.assertEqual(rank_candidates(base)[1][1:4],("C","G","T"))
        self.assertEqual(rank_candidates(dict(base,ranked_afs=".1,.1"))[0],"AF_tie")
        self.assertEqual(rank_candidates(dict(base,unreported_evidence="reported_missing"))[0],"uncertain_rival")
        three=dict(base,ranked_alts="C,G,T",ranked_afs=".5,.1,.01",n_observed_alt=3,n_ranked_alt=3,n_qualified_alt=3)
        self.assertEqual(rank_candidates(three)[1][1:4],("C","T","G"))
        self.assertEqual(scalar_scores(dict(prediction_alts="T,G,C",prediction_scores="2,10,0"),"A","C","T","G"),(-.2,-1.))
        self.assertEqual(scalar_scores(dict(prediction_alts="C,T,G",prediction_scores="2,2,2"),"A","C","T","G"),(0.,0.))

    def test_chemical_class_affinity(self):
        # Complementary C>A / G>T changes are pooled. A transition anchor
        # provides no information on which of the pair the extra resembles.
        frame=pd.DataFrame([
            ["chr1","C","A","G",1,1], ["chr2","G","T","C",1,1],
            ["chr3","C","A","T",2,1], ["chr4","A","G","C",1,1]],
            columns=["chrom","ref","anchor","extra","eligible_on_chrom","sampled_on_chrom"])
        rows,audit=summarize_chemistry(frame,"ALL")
        for row in rows[:2]:
            self.assertEqual(row["sites"],3)
            self.assertEqual(row["share_anchor_class_sites"],2)
            self.assertAlmostEqual(row["share_anchor_class"],.5)
        self.assertEqual(audit["sampled_transition_anchors"],1)

    def test_unadjusted_bias_removed_by_context_null(self):
        cells=defaultdict(dict)
        for c in ("chr1","chr2","chr3","chr4"):
            for selected in (True,True,True,False):
                add(cells,"RAW","two_observed_ALT",("ACT","G",1),c,selected,
                    0. if selected else -1.,-1. if selected else 0.)
        frame=choice_estimates(cells).set_index("metric")
        self.assertEqual(frame.loc["selected_minus_alternative","estimate"],.5)
        value=frame.loc["excess_selected_score_over_context_null"]
        self.assertEqual((value.estimate,value.sites,value.ci_low,value.ci_high),(0.,16,0.,0.))
        cells=defaultdict(dict)
        for c in ("chr1","chr2","chr3"):
            add(cells,"RAW","two_observed_ALT",("ACT","G",1),c,True,0.,-1.)
        value=choice_estimates(cells).set_index("metric").loc["excess_selected_score_over_context_null"]
        self.assertTrue(np.isnan(value.estimate))
        self.assertEqual(value.sites,0)

    def test_spliced_and_negative_strand_codons(self):
        self.assertEqual((CODE["ATG"], CODE["GGA"], CODE["TGA"]),("M","G","*"))
        seq="AGCAAGTAAAACGCCT"
        with TemporaryDirectory() as d:
            p=Path(d)/"mane.gtf"
            with p.open("w") as f:
                for tx,st,pieces in [("tx1","+",[(2,3,0),(6,6,1)]),("tx2","-",[(12,14,0)])]:
                    for l,r,phase in pieces:
                        f.write(f'chr1\tt\tCDS\t{l}\t{r}\t.\t{st}\t{phase}\tgene_id "g"; transcript_id "{tx}"; tag "MANE_Select";\n')
            index=CodingIndex(p,Fasta(seq))
            status,aa=index.consequences("chr1",3,"C")
            self.assertEqual(status,"complete")
            self.assertEqual((aa["C"],aa["G"]),("A","G"))
            status,aa=index.consequences("chr1",13,"G")
            self.assertEqual(status,"complete")
            minus=seq[11:14].translate(COMP)[::-1]
            self.assertEqual(aa["G"],CODE[minus])
            self.assertEqual(aa["A"],CODE[minus[0]+"T"+minus[2]])
            self.assertEqual(index.consequences("chr1",8,"A")[0],"no_unique_MANE_CDS")

    def test_stream_rejects_duplicate_rows(self):
        row=dict(chrom="chr1",pos=3,ref="C",population="ALL",ranked_alts="A,T",ranked_afs=".4,.01",
                 n_observed_alt=2,n_ranked_alt=2,n_qualified_alt=2,unreported_alt="G",unreported_evidence="not_reported",
                 prediction_alts="A,G,T",prediction_scores="0,5,1",scale="RAW")
        with TemporaryDirectory() as d:
            p=Path(d)/"geometry.tsv.gz"
            def table(scales):
                with gzip.open(p,"wt") as f:
                    w=csv.DictWriter(f,fieldnames=row,delimiter="\t")
                    w.writeheader()
                    for s in scales:
                        w.writerow(dict(row,scale=s))
            table(["RAW","PHRED","SPLICE"])
            results,coverage,pop=analyze(p,Fasta("ACCAT"))
            self.assertEqual((len(results),coverage["all","site","eligible"],pop),(9,1,"ALL"))
            table(["RAW","RAW","PHRED","SPLICE"])
            with self.assertRaisesRegex(ValueError,"one row per geometry scale"):
                analyze(p,Fasta("ACCAT"))


if __name__ == "__main__":
    unittest.main()
