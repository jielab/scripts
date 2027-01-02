"""Synthetic restart exercises. No access to production data or the LSF queue."""
import csv
import gzip
import io
import json
import os
from contextlib import redirect_stdout
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
from unittest.mock import patch

ENTRY=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ENTRY/'f'))
import product_paths as paths
import herv_cohort as cohort
import herv_export as hx
import herv_archive as ha


def synthetic_herv(args):
    out=args.out
    hx.ensure_layout(out)
    for name in hx.PRODUCTS:
        hx.product_path(out,name).write_text("synthetic\n")
    pop=cohort.requested_populations(args.populations)
    ids=[{'pop':p, 'sample':p+str(i)} for p in pop for i in range(args.per_pop)]
    n=len(ids)
    (out/'samples.tsv').write_text("sample\tpop\n"+''.join(x['sample']+'\t'+x['pop']+'\n' for x in ids))
    plan=dict(identity=dict(build='GRCh38',seed=args.seed,per_pop=args.per_pop,populations=pop,
                            pfile_dir=str(args.pfile_dir.resolve()), sample_ids=[x['sample'] for x in ids]),samples=ids)
    cohort.save_json(out/'qc/plan.json',plan)
    sequence=dict(chunk_bp=args.chunk_bp,halo=args.halo)
    settings={k:getattr(args,k) for k in ('min_callable','min_region_coverage','stable_retention',
              'stable_min_sample_fraction','stable_min_population_fraction','bootstrap','seed')}
    summary=dict(status='complete',missing_samples=[],planned_samples=n,completed_samples=n,
                 settings=settings,sequence_annotation_settings=sequence)
    cohort.save_json(out/'qc/summary.json',summary)
    files=[]
    for c in cohort.CHROMS:
        for kind in ('segments','uncallable'):
            f=out/'tmp'/(c+'.'+kind+'.gz')
            with gzip.open(f,'wt',newline='') as dest:
                w=csv.writer(dest,delimiter='\t')
                w.writerow(hx.FIELDS)
                w.writerow([c,0,12,ids[0]['sample'],1,'ERV1',pop[0],'AFR'])
            files.append(dict(chrom=c,kind=kind,path=str(f.relative_to(out)),rows=1,sha256=hx.sha(f)))
    manifest=dict(status='complete',build='GRCh38',samples=n,haplotypes=n*2,chromosomes=list(cohort.CHROMS),
                  sequence_annotation_settings=sequence,files=files)
    cohort.save_json(out/'qc/export_manifest.json',manifest)


class Storage(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base=Path(tmp.name)
        self.analysis=self.base/'analysis/allele3'
        self.data=self.base/'data/annot/allele3/38'
        env={k:v for k,v in os.environ.items() if not k.startswith(('ALLELE_','HERV_','LSB_','DIR_'))}
        env.update(DIR_WORK=str(self.base),DIR_GEN=str(self.base/'data/gen'),
            ALLELE_ANALYSIS_ROOT=str(self.analysis),DIR_ANNOT=str(self.base/'data/annot'),
            ANALYSIS_ROOT=str(self.base/'analysis'),WORKFLOW_NEEDS_R='0',submit='local')
        mock=patch.dict(os.environ,env,clear=True)
        mock.start()
        self.addCleanup(mock.stop)

    def test_publication(self):
        args=cohort.parser().parse_args(['run'])
        self.assertEqual(args.out,self.analysis/'2.herv_scan')
        self.assertEqual(args.archive,self.data/'2.herv_scan')
        synthetic_herv(args)
        (args.out/'herv_scan.html').write_text('Census'+cohort.HIGHLIGHT_START+'pending'+cohort.HIGHLIGHT_END)
        (args.out/'figures/family_stability.png').write_bytes(b'fixture')
        with redirect_stdout(io.StringIO()):
            hx.publish(args.out,args.archive)
            shutil.rmtree(self.analysis)
            paths.check_store('herv',args.archive,cohort.CHROMS)
            self.assertFalse(self.analysis.exists())
            self.assertEqual((args.archive/'herv_scan.html').read_text(),'Census')
            self.assertTrue((args.archive/'figures/family_stability.png').is_file())
            result=ha.try_reuse(args)
            self.assertEqual(result['sample_jobs_submitted'],0)
            self.assertFalse((args.out/'qc/archive').exists())
            self.assertFalse((args.out/'reference_herv.bed').exists())
            self.assertTrue(all(hx.product_path(args.archive,k).is_file() for k in hx.PRODUCTS))
            self.assertFalse(any(p.is_symlink() for p in args.archive.rglob('*')))
            args.seed+=1
            with self.assertRaises(ValueError):ha.validate(args)
            args.seed-=1
            (args.archive/'reference_herv.bed').write_text('altered__\n')
            with self.assertRaises(ValueError):ha.validate(args)
            (args.archive/'stable_loci.bed').unlink()
            with self.assertRaises(ValueError):paths.check_store('herv',args.archive,cohort.CHROMS)

    def test_single_supported_block(self):
        import history
        import pandas as pd
        block=pd.DataFrame([dict(design='affinity',comparison='test',measurement='higher_observed',
                            weight=2,cells=1,left_sum=2,right_sum=1)],dtype=object)
        history.matched_tests(block,self.base)
        row=pd.read_table(self.base/'ContextEffects.tsv').iloc[0]
        self.assertEqual(row['status'],'sparse')
        self.assertEqual(row['estimate'],0.5)
        self.assertTrue(pd.isna(row['se']) and pd.isna(row['p']))

    def test_roles(self):
        cfg=paths.defaults()
        for key,rel in [('herv','2.herv_scan'),('summary','3.allele3_scan'),
                        ('detailed','3.allele3_scan/gnomad_detailed'),('avi','4.avi_scan')]:
            self.assertEqual(cfg[key],self.data/rel)
        highlights=cfg['summary']/'herv_highlights/enrichment/gnomad'
        for store in [cfg['summary']/'allofus',cfg['summary']/'gnomad',cfg['detailed'],cfg['avi'],highlights]:
            paths.prepare(store)
            for k in ('tmp','logs','jobs'):
                self.assertTrue(paths.data_path(store,k).is_relative_to(self.analysis))
                self.assertFalse((store/k).exists())
            self.assertTrue(paths.data_path(store,'qc').is_relative_to(self.data))
        self.assertEqual(paths.data_path(highlights,'qc'),highlights/'qc')
        self.assertFalse(list(self.data.rglob('*.lock')))

if __name__=='__main__':unittest.main()
