"""Use tiny files to check reuse boundaries without touching a production dataset."""
import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'f'))
import allofus_split as au
import ancient_split as ad
spec=importlib.util.spec_from_file_location('atlas',ROOT/'0.split_alphag.py')
ag=importlib.util.module_from_spec(spec)
spec.loader.exec_module(ag)


def touch(path):
    path.parent.mkdir(exist_ok=True,parents=True)
    path.write_bytes(b'synthetic test')
    return path


class Restart(unittest.TestCase):
    def setUp(self):
        td=tempfile.TemporaryDirectory()
        self.addCleanup(td.cleanup)
        self.d=Path(td.name)
        self.logs=self.d/'analysis/allele3'

    def test_sites(self):
        out=self.d/'sites'
        a=SimpleNamespace(source=touch(self.d/'raw'),out=out,runtime=self.logs/'0.split_allofus',
                          plan_only=False,replace='FALSE')
        sig=dict(version=au.VERSION,source=au.identity(a.source),schema={'REF':1})
        rows=[]
        for i in range(1,23):
            c='chr'+str(i)
            row=dict(chrom=c,signature=sig,rows=4)
            for key,suffix in [('vcf','.vcf.bgz'),('index','.vcf.bgz.tbi')]:
                p=touch(out/(c+suffix))
                row[key]=dict(name=p.name,identity=au.identity(p))
            rows.append(row)
        au.write_json(out/'manifest.json',dict(build='GRCh38',status='complete',files=rows,source_rows=88,signature=sig))
        self.assertTrue(au.reusable_sites(a))
        self.assertTrue((a.runtime/'qc/chr22.json').is_file())
        a.source.write_text('changed')
        self.assertFalse(au.reusable_sites(a))
        a.source.unlink()
        self.assertTrue(au.reusable_sites(a))
        (out/'chr2.vcf.bgz.tbi').unlink()
        self.assertFalse(au.reusable_sites(a))

    def test_ancient(self):
        d=self.d/'38'
        a=SimpleNamespace(out38=str(d),out37=str(self.d/'37'),input_prefix=str(self.d/'37/ancient'),
                plan_only=False,chromosomes='auto',replace=False,runtime=self.logs/'0.split_ancient',
                chain=str(touch(self.d/'chain')),fasta=str(touch(self.d/'ref')))
        touch(self.d/'ref.fai')
        parts=[]
        for i in range(1,23):
            c='chr'+str(i)
            parts.append(ad.state(touch(d/'pfile'/(c+'.pvar'))))
            for ext in ('.pgen','.psam'):
                (d/'pfile'/(c+ext)).symlink_to(touch(self.d/'37/pfile'/(c+ext)))
        ext=('.pgen','.pvar','.psam')
        key=dict(schema=ad.SCHEMA,source=[ad.state(touch(Path(a.input_prefix+s))) for s in ext],parts=parts)
        ad.record(d/'ancient.prepare.json',key,[touch(d/('ancient'+s)) for s in ext],
                  build='GRCh38',complete=True,resources=ad.lift_resources(a))
        self.assertTrue(ad.reusable_panel(a))
        marker=touch(d/'ancient.prepare.inprogress')
        self.assertFalse(ad.reusable_panel(a))
        marker.unlink()
        Path(a.fasta).write_text('changed reference')
        self.assertFalse(ad.reusable_panel(a))

    def test_atlas_old_driver(self):
        d=self.d/'atlas'
        paths={k:str(touch(self.d/k)) for k in ag.FILES}
        a=SimpleNamespace(phase='all',out_dir=str(d),chromosomes='1',worker=False,
                          compression_level=3,native_binary=None,**paths)
        sources={k:ag.identity(p) for k,p in paths.items()}
        with patch.object(ag,'NATIVE_SOURCE',touch(self.d/'native'),create=True):
            recipe=dict(ag.conversion_recipe(a,sources),orchestrator_sha256=ag.PRIOR_DRIVER)
            token=ag.digest(recipe)
            state=d/'.split2vcf'
            stats=dict(first_pos=10,last_pos=42,token=token,chrom='chr1')
            files=[touch(d/('chr1.vcf.bgz'+s)) for s in ('','.tbi')]
            au.write_json(state/'manifest.json',dict(recipe=recipe,token=token))
            au.write_json(state/'completed/chr1.json',dict(schema=ag.SCHEMA,token=token,
                           stats=stats,products=[ag.identity(p) for p in files]))
            au.write_json(d/'split2vcf.summary.json',dict(status='complete',schema=ag.SCHEMA,token=token,
                           chromosomes=['chr1'],source_identity=sources,per_chromosome={'chr1':stats},
                           output_inventory=ag.stat_inventory(d,files+[touch(d/'split2vcf.summary.tsv')])))
            with patch.object(ag,'validate_vcf') as check:
                self.assertTrue(ag.reusable_catalogue(a))
                check.assert_called_once_with(files[0],files[1],'chr1',10,42)
                a.compression_level=4
                with self.assertRaises(ValueError):ag.reusable_catalogue(a)
                a.compression_level=3
                files[1].unlink()
                self.assertFalse(ag.reusable_catalogue(a))


if __name__=='__main__':unittest.main()
