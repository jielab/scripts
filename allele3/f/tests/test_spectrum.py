"""Small deterministic fixtures. All records and phenotypes are artificial."""
import sys,os,unittest,gzip,tempfile,json,subprocess
from pathlib import Path
from unittest.mock import patch
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE))
import spectrum as sp
import chronology as ct
from spectrum_graphic import counts

class Spectrum(unittest.TestCase):
    def setUp(self):
        temp=tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup);self.p=Path(temp.name)
    def test_multiplicity(self):
        t=pd.DataFrame(dict(population=['ALL'],target=['gnomad'],threshold=[1],sites_with_qualified_alt=[10],multi_alt_sites=[4],alt_qualified_total=[16]))
        self.assertEqual(counts(t).R3.iloc[0],2)
        with self.assertRaises(ValueError):counts(t.assign(alt_qualified_total=19))
    def test_merged_inputs(self):
        for target in ['gnomad','allofus']:
            r=self.p/target
            (r/'shards').mkdir(parents=True);(r/'metadata').mkdir()
            entries=[]
            for c in ['chr1','chr2','chr3']:
                fn=c+'.tsv.gz';entries.append(dict(chrom=c,file=fn))
                with gzip.open(r/'shards'/fn,'wt') as out:
                    out.write('chrom\tpos\tref\tpopulation\talts\talt_afs\talt_acs\talt_ans\n')
                    for pop in ['AFR','ALL']:
                        out.write(f'{c}\t1\tA\t{pop}\tC,G,T\t0.2,0.4,0.1\t20,40,10\t100,100,100\n')
                    out.write(f'{c}\t2\tT\tALL\tG,C\t0.2,0.2\t20,20\t100,100\n')
                    out.write(f'{c}\t3\tT\tALL\tG\t0.2\t20\t100\n')
                    out.write(f'{c}\t5\tT\tALL\tG\t0.2\t20\t100\n')
                with gzip.open(self.p/(c+'.vcf.bgz'),'wt') as out:
                    out.write('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
                    out.write(f'{c}\t1\t.\tA\tT,C,G\t.\tPASS\tAG_AVI_PHRED=4,8,12\n')
                    out.write(f'{c}\t2\t.\tT\tG,C\t.\tPASS\tAG_AVI_PHRED=4,.\n')
                    out.write(f'{c}\t5\t.\tA\tG\t.\tPASS\tAG_AVI_PHRED=9\n')
            (r/'metadata/manifest.json').write_text(json.dumps(dict(status='complete',target=target,populations=['ALL'],build='GRCh38',shards=entries)))
        stage=self.p/'stage';stage.mkdir()
        with patch.object(sp,'CHRS',['chr1','chr2','chr3']),patch.dict(os.environ,ALLELE_ATLAS_DIR=str(self.p),ALLELE_SUMMARY_STORE=str(self.p)):
            paths=sp.modern(self.p,stage,2)
        af=pd.read_table(stage/'af_avi.tsv')
        self.assertEqual(af.scored.sum(),18);self.assertEqual(af.reported.sum(),24)
        self.assertEqual(set(af[af['rank']==3].mean_PHRED),{4})
        self.assertEqual(set(af[af['rank']==2].mean_PHRED),{8})
        self.assertTrue(all(t['primary_alt']=='G' for t in sp.targets(paths)))
        self.assertEqual(next(w for w in sp.targets(paths) if w['pos']==1)['avi_by_base']['T'],4.)
        q=pd.read_table(stage/'spectrum_qc.tsv')
        self.assertEqual(q[q.metric=='gnomad_AF_tie_excluded'].value.sum(),3)
        self.assertEqual(q[q.metric=='gnomad_atlas_ref_conflict'].value.sum(),3)
    def test_standardized_effect_on_common_support(self):
        x=pd.DataFrame([dict(scope='autosomes',cohort='gnomad',chrom=str(c),substitution='AC',
            rank=r,bin=1,scored=8,sum=8*(r+c)) for r in (1,2,3) for c in (1,2,3)])
        z=pd.DataFrame(sp.standardized(x))
        self.assertEqual(z[z.bin=='all'].estimate.tolist(),[1,2])
        self.assertEqual(set(z.matched_weight),{24})
    def test_real_pgen_io_and_temporal_model(self):
        import pgenlib
        n=300
        pr=str(self.p/'fixture')
        subjects=[dict(sample_id=str(i),cohort='ancient',age_scope='primary_ancient',include='1',unrelated='1',
                       age_bp=500+1000*(i%10),time_bin=i%10,region='C',data_source='lab',data_types='shotgun') for i in range(n)]
        rng=np.random.default_rng(271)
        coords={str(i):rng.normal(size=3).tolist() for i in range(n)}
        pvar=Path(pr+'.pvar');hq=self.p/'high'
        sites=[];rows=['#CHROM\tPOS\tID\tREF\tALT\n']
        with pgenlib.PgenWriter(os.fsencode(pr+'.pgen'),n,variant_ct=6) as pg:
            for i in range(6):
                c=str(i//2+1);j=i%2
                rows.append(f'{c}\t{i+1}\tv{i}\tA\tC\n')
                sites.append(dict(chrom=c,chrom37=c,pos=i+1,pos37=i+1,ref='A',ref37='A',strand37to38='+',
                         mapping_status='mapped',site_id=str(i),alts='G,C' if j else 'C',_counts={'G':(40,100),'C':(20,100)},
                         primary_alt='G' if j else 'C',secondary_alt='C' if j else None,locus_n_alt_ac5=1+j,partition='1'))
                prob=.2 if not j else .65-.05*(np.arange(n)%10)
                pg.append_biallelic(rng.binomial(2,prob,size=n).astype(np.int8))
        pvar.write_text('##reference=GRCh38\n'+''.join(rows));hq.write_text(''.join(rows))
        chosen,audit=ct.allele_catalog_contrasts(sites,ct.index_panel(sites,pvar,hq))
        self.assertEqual(len(chosen),6)
        self.assertEqual(sp.panel_analysis(self.p,chosen,pr,subjects,coords,self.p),'estimated')
        fit=pd.read_table(self.p/'age_models.tsv').set_index('contrast')
        self.assertGreater(fit.loc['ALT2_minus_ALT1_AF_matched','estimate'],.02)
        self.assertNotIn('ALT2_minus_ALT1_same_site',fit.index)
        self.assertNotIn('included_sample_ids',fit.columns)
        self.assertEqual(pd.read_table(self.p/'epoch_rank.tsv').shape[0],60)
        root=self.p/'herv_enrichment';root.mkdir()
        x=rng.normal(size=n)
        pd.DataFrame([dict(sample_id=s['sample_id'],family='ERV1',partition='tail',role='secondary',membership_scope='nonoverlap_main',
                           formal_model_eligible=1,n_fixed_pairs=3,case_mean=x[i]+.01*s['time_bin'],control_mean=.5*x[i],
                           paired_difference=.5*x[i]+.01*s['time_bin']) for i,s in enumerate(subjects)]).to_csv(root/'time.joint_person_statistics.tsv.gz',sep='\t',index=False)
        people,_=ct.joint_sample_cells(subjects,None)
        self.assertEqual(sp.decomposition(self.p,self.p,people,coords),'complete')
        self.assertEqual(len(pd.read_table(self.p/'erv1_arms.tsv')),9)
if __name__=='__main__':unittest.main()
