"""Small regressions for the shared format.sh / BRICS release layout."""
import gzip
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import pandas as pd

HOME = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HOME/"f"))
from brics_driver import graph
from core2 import load_config
from infer import sample_size
from single_gwas import discover_traits
from weight_io import (install_scores, public_names, raw_source, saved_receipt,
                       visible, weight_root, write_scores)

HEADER = "SNP\tCHR\tPOS\tEA\tNEA\tEAF\tN\tBETA\tSE\tP\n"
ROW = "rs1\t1\t101\tA\tC\t0.3\t500\t0.1\t0.05\t0.0455\n"


class CommonScores(unittest.TestCase):
    def setUp(self):
        tmp=TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)
        self.cfg=load_config(HOME/"config/brics.yml")
        self.cfg["inputs"]["gwas_dir"]=str(self.root)

    def gwas(self, relative, data=HEADER+ROW):
        p=self.root/relative
        p.parent.mkdir(exist_ok=True,parents=True)
        with gzip.open(p,"wt") as out:out.write(data)
        return str(p.resolve())

    def test_single_binary_and_one_label(self):
        self.gwas("cad.EUR/gwas/cad.EUR.gz", "unused\n")
        p=self.gwas("cad/gwas/cad.gz")
        source=raw_source(self.cfg,"cad","auto")
        self.assertEqual((source["method"],source["path"]),("cs",p))
        self.assertEqual(public_names("cad",source),{"EUR":"cad.EUR.gz"})
        self.assertEqual(sample_size(p,"cad",{"rs1"})[0],500)
        self.assertEqual(weight_root(self.cfg),self.root)
        self.assertRaises(ValueError,raw_source,self.cfg,"cad","csx")

    def test_joint_ignores_pooled_and_derivatives(self):
        self.gwas("height/gwas/height.gz","ignored\n")
        self.gwas("height/gwas/height.EUR.gz")
        self.gwas("height.AFR/gwas/height.AFR.gz")
        self.gwas("height.HIS.gz")
        self.gwas("height/gwas/height.hm3.gz")
        self.gwas("height/gwas/height.source.grch37.gz")
        self.gwas("height.MULTI/gwas/height.MULTI.gz")
        self.gwas("height/pgs/height.pgs.gz")
        self.assertEqual(discover_traits(self.root),["height"])
        s=raw_source(self.cfg,"height","auto")
        self.assertFalse(s["separate_single"])
        self.assertEqual(set(s["channels"]),{"EUR","AFR","AMR"})
        self.assertEqual(public_names("height",s)["AMR"],"height.HIS.gz")
        self.cfg["inference"]["panels"]=["EUR","AFR"]
        self.assertEqual(set(raw_source(self.cfg,"height","auto")["channels"]),{"EUR","AFR"})

    def test_conflicts_and_missing_single(self):
        self.gwas("ad/gwas/ad.EUR.gz")
        self.assertRaises(FileNotFoundError,raw_source,self.cfg,"ad","auto")
        self.gwas("ad.EUR/gwas/ad.EUR.gz")
        self.assertRaises(ValueError,raw_source,self.cfg,"ad","auto")
        self.gwas("t2dm.AFA.gz")
        self.gwas("t2dm.AFR.gz")
        self.assertRaises(ValueError,raw_source,self.cfg,"t2dm","auto")

    def test_joint_graph(self):
        src=dict(single=False,multi=False,channels=["EUR","AFR"])
        self.assertEqual(set(graph(src,[1])),{"cohort","csx.score","csx"})
        self.assertFalse(graph(src,[1],["disco"]))
        src.update(multi=True,channels=["EUR","AFR","EAS","SAS"])
        self.assertIn("disco",graph(src,[1]))
        self.assertNotIn("single.stack",graph(src,[1]))
        src.update(single=True)
        self.assertIn("single.stack",graph(src,[1]))

    def test_publication(self):
        self.gwas("ad/gwas/ad.gz")
        src=raw_source(self.cfg,"ad","auto")
        self.cfg.update(discovery=src,chromosomes=[1,2])
        pgs=self.root/"ad/pgs"
        current=pgs/"brics"
        dest=pgs/".runs/test/weights"
        dest.mkdir(parents=True)
        old=pgs/"ad.pgs.gz"
        old.write_bytes(b"keep this file")
        single=dest.parent/"single"
        single.mkdir()
        (single/"source.json").write_text(json.dumps(dict(n_gwas=500,n_resolution=dict(rule="N"))))
        files=[]
        for c in [1,2]:
            path=dest/f"cs.EUR.chr{c}.tsv"
            path.write_text(f"SNP\tA1\tA2\tBETA\tCHR\tTARGET_ID\nrs{c}\tC\tA\t0.02\t{c}\trs{c}\n")
            files.append(path)
        tab=pd.DataFrame([dict(family="cs",phi="auto",population="EUR",score_name="cs.EUR",weight_files=files)])
        tab.drop(columns="weight_files").to_csv(dest/"manifest.tsv",sep="\t",index=False)
        write_scores(self.cfg,"ad",dest,tab)
        exports=[dict(name=p.name,size=p.stat().st_size,mtime_ns=p.stat().st_mtime_ns) for p in dest.iterdir()]
        (dest/"posterior.json").write_text(json.dumps(dict(signature=dict(source=src),exports=exports)))
        install_scores(current,dest,"ad",src)
        self.assertTrue(visible(current) and saved_receipt(current))
        score=pgs/"ad.EUR.gz"
        with gzip.open(score,"rt") as source:lines=source.readlines()
        self.assertEqual(len(lines),3)
        self.assertTrue(lines[2].startswith("rs2\t"))
        self.assertEqual(old.read_bytes(),b"keep this file")
        score.unlink()
        self.assertFalse(visible(current))
        install_scores(current,dest,"ad",src)
        self.assertTrue(visible(current))
        score.unlink()
        score.write_bytes(b"unrelated")
        self.assertRaises(FileExistsError,install_scores,current,dest,"ad",src)
        self.assertEqual(score.read_bytes(),b"unrelated")


if __name__=="__main__":
    unittest.main()
