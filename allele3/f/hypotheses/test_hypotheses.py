"""Run with PYTHONPATH=allele3/f:allele3/f/hypotheses python -m unittest discover -s allele3/f/hypotheses."""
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
from matched import fit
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
                subprocess.run([sys.executable,str(SCRIPTS/(cmd+'.py')),*map(str,args)],check=True,text=True)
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


if __name__=='__main__':
    unittest.main()
