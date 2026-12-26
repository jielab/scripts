"""Small deterministic fixtures. All records and phenotypes are artificial."""

# Test spectrum
import sys,os,unittest,gzip,tempfile,json,subprocess
from pathlib import Path
from unittest.mock import patch
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE))
import spectrum as sp
import chronology as ct
from spectrum_figures import counts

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


# Synthetic fixtures exercising the compiled scanner, rank identities, temporal contrasts and split operators.
HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE))
import rank_analysis as ra
from allele_measurement import stats_linear_model

CH=['chr1','chr2','chr3','chr4']
def fixture(root,opposite=False):
    for co in ra.COHORTS:
        d=root/co;(d/'shards').mkdir(parents=True);(d/'metadata').mkdir()
        manifest={'status':'complete','populations':['ALL'],'target':co,'build':'GRCh38',
                  'shards':[{'chrom':c,'file':c+'.tsv.gz'} for c in CH]}
        (d/'metadata'/'manifest.json').write_text(json.dumps(manifest))
    for j,ch in enumerate(CH):
        sites=[]
        def add(g,a,ph,sp='.,.,.',an=None):
            sites.append((g,a,ph,sp,an))
        for n in range(3):
            add({'C':10},{'C':10},[8,2,3])
            add({'C':10,'G':5},{'C':10,'G':5},[6,4,2],'0.5,0.1,.')
            add({'G':40,'C':10},{'G':40,'C':10},[4+j*.1,7,1],'0.1,0.6,.')
        # K3, identical focal base at all ranks
        add({'C':25,'G':10,'T':9},{'C':25,'G':10,'T':9},[7,4,1])
        add({'G':50,'C':25,'T':7},{'G':50,'C':25,'T':7},[6,3,1])
        add({'G':50,'T':40,'C':25},{'G':50,'T':40,'C':25},[5,4,1])
        # The lower frequency alternative has more copies. Do not admit this site to the time panel.
        add({'G':4,'T':6},{'G':400,'T':6},[4,1,2],an={'G':10,'T':1000})
        # A tie in the second cohort must not create a false negative in cross-report rates.
        add({'G':100},{'G':100,'C':100},[3,5,9])
        # Two opposite frequency orderings of the same bases. An 8-unit
        # difference between C and G is unrelated to rank and must cancel.
        if opposite:
            for i in range(4):
                add({'C':110,'G':100},{'C':110,'G':100},[10,2,3],'0.04,0.02,.')
            add({'C':100,'G':110},{'C':100,'G':110},[10,2,3],'0.04,0.02,.')
        # Reciprocal anchors, two candidate choices and two sides of the balance peak.
        for af in [20,350,470,660,960]:
            for i in range(16):
                al={'T':af};other={'T':af}
                if i<12:other['C' if i<8 else 'G']=1
                if i==12:other.update({'C':2,'G':1})
                add(al,other,[4,11,4+j*.1])
                add(other,al,[4,11,4+j*.1])
        for co,ci in zip(ra.COHORTS,[0,1]):
            with gzip.open(root/co/'shards'/(ch+'.tsv.gz'),'wt') as f:
                f.write('chrom\tpos\tref\tpopulation\talts\talt_afs\talt_acs\talt_ans\n')
                for i,row in enumerate(sites,2):
                    a=row[ci];an=row[4] if not ci and row[4] else {k:1000 for k in a}
                    cols=[ch,str(i),'A','ALL',','.join(a),','.join(str(a[k]/an[k]) for k in a),
                          ','.join(str(v) for v in a.values()),','.join(str(an[k]) for k in a)]
                    f.write('\t'.join(cols)+'\n')
        with gzip.open(root/(ch+'.vcf.bgz'),'wt') as out:
            out.write('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
            for i,row in enumerate([({}, {},[0,0,0],'.,.,.',None)]+sites+[({}, {},[0,0,0],'.,.,.',None)],1):
                out.write(f'{ch}\t{i}\t.\tA\tT,C,G\t.\tPASS\tAG_AVI_PHRED='+','.join(str(row[2][k]) for k in [2,0,1])+
                          ';AG_SPLICE='+','.join(row[3].split(',')[k] for k in [2,0,1])+'\n')

def people():
    n=480;rng=np.random.default_rng(46)
    a=[dict(sample_id=str(i),cohort='ancient',age_scope='primary_ancient',include='1',unrelated='1',
                       age_bp=500+1000*(i%10),time_bin=i%10,region='CE'[(i//10)%2],data_source='lab',
                       data_types='shotgun',target_coverage=rng.uniform(1,6)) for i in range(n)]
    ss=ct.joint_sample_cells(a,None)[0]
    coords={str(i):rng.normal(size=10).tolist() for i in range(n)}
    return ss,coords

def ancient_fixture(stage):
    ss,coords=people();n=len(ss)
    names=[];extras=[];matrix=[]
    times=np.array([s['age_bp']/1000 for s in ss])
    rng=np.random.default_rng(982)
    # The second ranks contain opposed changes. Average slope near zero, positive slope product.
    for j,ch in enumerate(CH):
        for i in range(24):
            for r in (1,2):
                names.append((r,ch,1,2,.08))
                extras.append(('AC','GAT',f'{ch}-{i}-{r}'))
                b=(.021+.0007*j)*(-1)**i if r==2 else 0.
                matrix.append(.27-b*times+rng.normal(0,.01,n))
    ra.temporal(stage,ss,coords,names,matrix,extras)
    cap=ra.Capture()
    for j,ch in enumerate(CH):
        for i in range(20):
            sid=ch+':'+str(i)
            v=[dict(role=role,chrom=ch,site_id=sid,locus_n_alt_ac5=2,modern_af=af,ref='A',allele=base,
                    panel_status='assayed_pass' if i<cut else 'not_represented_in_panel')
               for role,base,af,cut in [('primary','CG'[i%2],.105,15+j),('secondary','GC'[i%2],.10,4+j)]]
            cap.add(v,{sid:'GAT'})
    cap.finish(stage)

class RankStudy(unittest.TestCase):
    def setUp(self):
        u=tempfile.TemporaryDirectory();self.addCleanup(u.cleanup);self.root=Path(u.name)
        self.stage=self.root/'stage';self.stage.mkdir()
    def test_real_stream(self):
        fixture(self.root)
        with patch.object(sp,'CHRS',CH),patch.dict(os.environ,ALLELE_ATLAS_DIR=str(self.root),ALLELE_SUMMARY_STORE=str(self.root)):
            paths=sp.modern(self.root,self.stage,3)
        q=pd.read_table(self.stage/'spectrum_qc.tsv')
        self.assertEqual(q[q.metric=='excluded_AC5_discordant_AN'].value.sum(),4)
        self.assertTrue(all(min(u for u,v in t['_counts'].values())>=5 for t in sp.targets(paths)))
        self.assertTrue(all(t['context']=='AAA' for t in sp.targets(paths)))
        e=pd.read_table(self.stage/'rank_effects.tsv')
        h=e.query("cohort=='gnomad' and variant=='all' and design=='three_arm' and measure=='PHRED'").set_index('contrast')
        self.assertAlmostEqual(h.loc['site','estimate'],-2.)
        self.assertAlmostEqual(h.loc['rank','estimate'],-1.85)
        self.assertAlmostEqual(h.loc['total','estimate'],-3.85)
        x=e.query("cohort=='gnomad' and variant=='all' and design=='k2'").set_index('measure')
        self.assertAlmostEqual(x.loc['splice_abs','estimate'],-.4)
        self.assertAlmostEqual(x.loc['PHRED_minus_unused','estimate'],-.85)
        self.assertEqual(x.loc['PHRED','weight'],12)
        self.assertEqual(e.query("design=='k3' and variant=='all' and measure=='PHRED'").shape[0],6)
        ah=pd.read_table(self.stage/'anchor_curve.tsv')
        self.assertTrue((ah.one+ah.both==ah.any_extra).all())
        self.assertEqual(ah.query("source=='gnomad' and band==5 and cutoff==0").iloc[0].one,48)
        trans=pd.read_table(self.stage/'choice_transfer.tsv')
        self.assertGreaterEqual(len(trans),4)
        self.assertTrue(np.allclose(trans.estimate,0,atol=1e-10))
        peak=pd.read_table(self.stage/'balance_effects.tsv')
        self.assertTrue((peak[peak.comparison.str.startswith('peak_')].estimate==0).all())
    def test_paired(self):
        fixture(self.root,True)
        with patch.object(sp,'CHRS',CH),patch.dict(os.environ,ALLELE_ATLAS_DIR=str(self.root),ALLELE_SUMMARY_STORE=str(self.root)):
            sp.modern(self.root,self.stage,3)
        same=pd.read_table(self.stage/'same_site.tsv')
        eq=same.query("measure=='PHRED' and variant=='all' and ratio_bin=='0.8_to_1'")
        self.assertEqual(len(eq),2)
        self.assertTrue((eq.contributing_sites==20).all())
        self.assertTrue((eq.weight==8).all())
        self.assertTrue(np.allclose(eq.estimate,0))
        self.assertTrue(np.allclose(eq.delta_order_0,-8))
    def test_counterfactual(self):
        # All sites match in preference, with the less common candidate receiving a greater benefit.
        a=pd.DataFrame([dict(chrom=ch,anchor='C',context='CAT',band=3,one=40,pick=30,diff=8.,selected=12.) for ch in CH])
        r=ra.calibration(a)
        self.assertEqual(r['n'],160);self.assertAlmostEqual(r['direct'],.3)
        self.assertAlmostEqual(r['expected'],.10);self.assertAlmostEqual(r['estimate'],.20)
        self.assertIsNone(ra.calibration(a.assign(pick=40)))
    def test_no_overlap_or_invalid_precision(self):
        self.assertIsNone(ra.jk(1,[1,2])['ci_low'])
        self.assertIsNone(ra.jk(1,[1,1,1])['p'])
        self.assertEqual(ra.combine([],['cohort']),[])
        self.assertIsNone(ra.block({},[],np.array([]),np.array([])))
    def test_split_identity(self):
        s,co=people();z,n=ra.split_operators(s,co,4)
        self.assertEqual(len(n),4)
        self.assertTrue((z[:,0]*z[:,1]==0).all())
        x=np.array([-v['age_bp']/1000 for v in s])
        self.assertTrue(np.allclose(z@x,1))
        self.assertTrue(np.allclose(z.sum(axis=2),0,atol=1e-12))
        op=np.zeros(len(s));a=stats_linear_model(s,x+np.sin(np.arange(len(s))),pcs=co,slope_operator=op)
        self.assertAlmostEqual(op@(x+np.sin(np.arange(len(s)))),a['estimate'])
    def test_ancient(self):
        ancient_fixture(self.stage)
        m=pd.read_table(self.stage/'age_magnitude.tsv')
        self.assertTrue((m.estimate>4).all())
        z=pd.read_table(self.stage/'age_pairs.tsv')
        self.assertEqual(set(z.pairs),{96})
        self.assertEqual(z.shape[0],9)
        self.assertFalse('included_sample_ids' in z)
        self.assertTrue((z[z.arm=='difference'].estimate.abs()<1e-4).all())
        c=pd.read_table(self.stage/'age_capture.tsv')
        self.assertEqual(len(c),2)
        self.assertTrue((c.estimate<0).all())
        self.assertEqual(set(c.weight),{80})


# Deterministic truth and failure scenarios for the ancient switch study.
HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE))
import turnover as tv
import pgenlib

def gen_people():
    people=[];coords={};rng=np.random.default_rng(22)
    for reg in 'CE':
        for ii in range(100):
            pc=rng.normal(size=10).tolist()
            for age in (6500,3500,1500):
                i=str(len(people));coords[i]=pc
                people.append(dict(sample_id=i,region=reg,cohort='ancient',age_bp=age,include='1',formal=True,
                    unrelated='1',data_source='lab',data_types='shotgun',age_scope='primary_ancient'))
    for ii in range(60):
        i=str(len(people));coords[i]=rng.normal(size=10).tolist()
        people.append(dict(sample_id=i,region='C',cohort='modern',age_bp=0,include='1',formal=True,
                           unrelated='1',age_scope='modern'))
    return people,coords

def full(root):
    stage=root/'stage';stage.mkdir(exist_ok=True)
    people,coords=gen_people()
    for g in ('gnomad','allofus'):
        p=root/g;(p/'shards').mkdir(parents=True);(p/'metadata').mkdir()
        manifest={'status':'complete','populations':['ALL','AFR','NFE' if g=='gnomad' else 'EUR'],'target':g,'build':'GRCh38',
                  'shards':[{'chrom':'chr1','file':'chr1.tsv.gz'}]}
        (p/'metadata'/'manifest.json').write_text(json.dumps(manifest))
        with gzip.open(p/'shards/chr1.tsv.gz','wt') as f:
            f.write('chrom\tpos\tref\tpopulation\talts\talt_afs\talt_acs\talt_ans\tflags\n')
            for i in range(1,43):
                for pop in ['ALL','AFR','NFE' if g=='gnomad' else 'EUR']:
                    x,y=300,60
                    if pop=='AFR' and i<=20:x,y=y,x
                    if i==1 and pop!='ALL' and g=='allofus':x,y=y,x
                    alts='C,G'
                    if g=='allofus':alts='G,C';x,y=y,x
                    flags='filtered_record_at_site' if i==42 else '.'
                    f.write(f'chr1\t{i}\tA\t{pop}\t{alts}\t{x/1000},{y/1000}\t{x},{y}\t1000,1000\t{flags}\n')
    pf=root/'ancient'
    pvar=pf.with_suffix('.pvar');hq=root/'HQ.tsv'
    rows=['#CHROM\tPOS\tID\tREF\tALT\n']
    age=np.array([s['age_bp'] for s in people]);n=len(age)
    with pgenlib.PgenWriter(os.fsencode(str(pf)+'.pgen'),n,variant_ct=10) as w:
        for i in [1,2,3,4,42]:
            for b in 'CG':
                rows.append(f'1\t{i}\tv{i}{b}\tA\t{b}\n')
                values=(age<5000) if i in (1,2) else np.ones(n,bool)
                y=(values if b=='C' else ~values).astype(np.int8)
                if i==4:y[0]=2
                if i==1:y[2]=-9
                w.append_biallelic(y)
    pvar.write_text('##reference=GRCh38\n'+''.join(rows));hq.write_text(''.join(rows))
    with patch.object(tv,'CHRS',['chr1']),patch.dict(os.environ,ALLELE_SUMMARY_STORE=str(root)):
        paths,flow=tv.scan(root,stage,pvar,1)
    mapped=list(tv.targets(paths))
    for t in mapped:t.update(mapping_status='mapped',chrom37=t['chrom'],ref37=t['ref'],pos37=t['pos'],strand37to38='+')
    pairs=tv.plans(mapped,ct.index_panel(mapped,pvar,hq),flow)
    tv.analyse(stage,people,coords,pairs,tv.draw_pgen(pf,n,pairs),flow)
    return stage

def integrated(root):
    import spectrum as sp,pca,pysam
    full(root)
    people,coords=gen_people()
    for i,s in enumerate(people[:600]):
        age=(i//3)%10
        s['age_bp']=500+1000*age
        # Keep temporal periods variable within both areas.
        s['target_coverage']=float(2+np.sin(i*.213)+i/600)
    pd.DataFrame(people).to_csv(root/'meta.tsv',sep='\t',index=False)
    pd.DataFrame({'#IID':[s['sample_id'] for s in people]}).to_csv(root/'ancient.psam',sep='\t',index=False)
    fa=root/'test.fa';fa.write_text('>chr1\n'+'A'*128+'\n')
    pysam.faidx(str(fa))
    chain=root/'test.chain';chain.write_text('chain 1 chr1 128 + 0 128 chr1 128 + 0 128 1\n128\n\n')
    for name in ['gnomad','allofus']:
        with gzip.open(root/name/'shards/chr1.tsv.gz','at') as f:
            f.write('chr1\t43\tA\tALL\tC,G\t0.060,0.300\t60,300\t1000,1000\t.\n')
            f.write('chr1\t44\tA\tALL\tC\t0.060\t60\t1000\t.\n')
            f.write('chr1\t45\tA\tALL\tC,G\t0.060,0.030\t60,30\t1000,1000\t.\n')
    with gzip.open(root/'chr1.vcf.bgz','wt') as out:
        out.write('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
        for pos in range(1,47):out.write(f'chr1\t{pos}\t.\tA\tC,G,T\t.\tPASS\tAG_AVI_PHRED=5,4,3\n')
    ev=dict(ALLELE_METADATA=str(root/'meta.tsv'),PCA3D_PGEN_PREFIX=str(root/'ancient'),
          ALLELE_ATLAS_DIR=str(root),ALLELE_SUMMARY_STORE=str(root),PCA3D_HQ_VARIANTS=str(root/'HQ.tsv'),
          ALLELE_FASTA=str(fa),ALLELE_FASTA37=str(fa),ALLELE_CHAIN38TO37=str(chain),ALLELE_CHAIN37TO38=str(chain),
          ALLELE_COORDINATES=str(root/'meta.tsv'),PCA3D_REUSE_BASIS=str(root))
    # Trusted score receipt is supplied only in this synthetic fixture.
    with patch.object(pca,'frame_read_scores',return_value=(coords,[],{})),patch.object(pca,'frame_current_identity',return_value=dict(metadata_verification='verified')),patch.dict(os.environ,ev),patch.object(sp,'CHRS',['chr1']),patch.object(tv,'CHRS',['chr1']):
        sp.run(root,1)
    return root/'spectrum'

class Turnover(unittest.TestCase):
    def setUp(self):
        d=tempfile.TemporaryDirectory();self.addCleanup(d.cleanup);self.root=Path(d.name)
    def test_combined_pipeline(self):
        import hashlib
        p=integrated(self.root)
        r=json.loads((p/'workflow.json').read_text())
        self.assertEqual(r['age'],'estimated')
        for k in tv.OUTPUTS:
            path=p/(k+'.tsv')
            self.assertEqual(r['hashes'][path.name],hashlib.sha256(path.read_bytes()).hexdigest())
        a=pd.read_table(p/'turnover_displacement.tsv')
        self.assertEqual(set(a.contrast),{'early_to_recent','5ka_exploratory'})
        self.assertTrue(np.allclose(a.within_PC1+a.composition_PC1,a.observed_PC1))
        z=pd.read_table(p/'turnover_amplitude.tsv')
        self.assertTrue(np.allclose(z.corrected_ms_pp2,z.raw_ms_pp2-z.sampling_variance_pp2))
    def test_real_io(self):
        p=full(self.root)
        pop=pd.read_table(p/'turnover_modern.tsv').query("peer=='AFR' and fold==2 and cut==0.001").iloc[0]
        self.assertEqual((pop.shared,pop.same,pop.opposite),(41,19,1))
        e=pd.read_table(p/'turnover_exclusions.tsv')
        self.assertEqual(set(e.pos),{1,4})
        self.assertEqual(e.incompatible.sum(),1)
        self.assertEqual(e.missing.sum(),1)
        z=pd.read_table(p/'turnover_loci.tsv').set_index('pos')
        self.assertEqual(set(z.index),{2,3})
        self.assertTrue(z.loc[2,'strict_follow_up'])
        self.assertFalse(z.loc[3,'corrected_switch'])
        self.assertAlmostEqual(z.loc[2,'swing_pp'],100)
        self.assertEqual(z.loc[2,'PC10_balance_ok'],1)
        self.assertEqual(z.loc[2,'coding'],tv.SPLIT)
        self.assertTrue(z.loc[2,'shotgun_switch_sign'])
        self.assertNotIn('coverage_ge1_early_pp',z)
        ss=pd.read_table(p/'turnover_summary.tsv').query("panel=='primary' and margin_pp==5").iloc[0]
        self.assertEqual(ss.n_holm,1);self.assertEqual(ss.n_holm_family,3)
        self.assertFalse(any('sample_id' in (f.read_text().splitlines()[0]) for f in p.glob('*.tsv')))
    def test_multiplicity(self):
        self.assertTrue(np.allclose(tv.holm([.008,.009,.002],5),[.032,.032,.01]))
        self.assertEqual(tv.holm([],0).size,0)
    def test_ancestry_composition(self):
        people,coords=gen_people()
        # One region is sampled more often early, the other more often recently.
        sub=[s for s in people if (s['cohort']=='ancient' and not ((s['age_bp']==6500 and s['region']=='E'
             or s['age_bp']==1500 and s['region']=='C') and int(s['sample_id'])%4!=0))]
        d=tv.design(sub,coords,self.root)
        a=np.array([s['region']=='E' for s in sub],int)
        v,_=tv.estimates([np.stack([a,1-a])],[dict(chrom='chr1',pos=7,ref='T',ALT1='A',ALT2='G')],d)
        self.assertGreater(v.swing_raw_pp.iloc[0],50)
        self.assertAlmostEqual(v.swing_pp.iloc[0],0)
        self.assertEqual(v.intersection_p.iloc[0],1)
    def test_temporal_slices(self):
        self.assertEqual([tv.period(x) for x in (0,1999,2000,4999,5000,7999,8000,10000)],
                         ['recent','recent','middle','middle','early','early','oldest','oldest'])
        g={('C','shotgun'):{'early':np.arange(100),'recent':np.arange(100,200)}}
        x=np.zeros((1,200));x[0,:100]=.5;x[0,100:]=-.5
        for w,sign in [('early',1),('recent',-1)]:
            self.assertLess(tv.evidence(x,g,tv.groups_weights(g),w,sign)[0],.00001)
            self.assertEqual(tv.evidence(np.zeros_like(x),g,tv.groups_weights(g),w,sign)[0],1)
    def test_no_supported_groups(self):
        p,c=gen_people()
        tv.analyse(self.root,p[:9],c,[],[],[])
        x=pd.read_table(self.root/'turnover_summary.tsv')
        self.assertEqual(x.status.iloc[0],'not_estimable')
    def test_distinct_quantities(self):
        q=np.array([[-1.,0],[1.,0]])
        a=tv.geometry(q,q/4)
        self.assertEqual(a['centroid_distance'],0)
        self.assertEqual(a['rms_between'],2)
        self.assertEqual(a['median_person_distance'],1)
    def test_repairing_expectation(self):
        rows=[dict(chrom=str(k),cell='AFR_ACG_common',fold=2,cut=.001,gnomad=i,allofus=j,n=20)
              for k in range(5) for i in (-1,0,1) for j in (-1,0,1)]
        blocks,z=tv.compare_modern(pd.DataFrame(rows))
        self.assertEqual(z[0]['excess_pp'],0)
        self.assertEqual(z[0]['direction_pct'],50)


if __name__ == "__main__":
    unittest.main()
