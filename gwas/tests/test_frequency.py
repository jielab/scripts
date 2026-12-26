"""End-to-end synthetic RAF conversion and frequency checks without private data."""
import csv
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

ENGINE = Path(__file__).resolve().parents[1] / "f/frequency.py"


@unittest.skipUnless(shutil.which("c++"), "needs a C++17 compiler")
class Frequency(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.root = Path(cls.tmp.name)
        cls.env = dict(os.environ, GWAS_DATA_ROOT=str(cls.root), GWAS_ANALYSIS_ROOT=str(cls.root/"work"),
                       QC_PREFIX=str(cls.root/"test"), RAF_ROOT=str(cls.root/"annot/raf"), LC_ALL="C",
                       REF_BUILD="38", EAF_SOURCE="gnomad,ygb", GNOMAD_AF="AF_nfe",
                       EAF_MAX_DIFF=".10", EAF_MIN_MARGIN=".10")
        cls.fa = cls.root/"tiny.fa"
        cls.fa.write_text(">chr20\nTGTTCAGTCGGG\n")
        Path(str(cls.fa)+".fai").write_text("chr20\t12\t7\t12\t13\n")
        cls.g = cls.root/"gen/ygb/38/imp"
        cls.g.mkdir(parents=True)
        cls.acount = cls.g/"chr20.account"
        cls.acount.write_text("#CHROM\tID\tREF\tALT\tALT_CTS\tOBS_CT\n"
                              "20\trs1\tA\tG\t80\t100\n20\trs1\tT\tC\t70\t100\n"
                              "20\trs4\tT\tA\t10\t100\n20\trs7\tG\tGA\t20.5\t100\n")
        (cls.g/"chr20.pvar").write_text("#CHROM\tPOS\tID\tREF\tALT\n"
            "20\t-1\t.\tA\tC\n20\t2\trs1\tG\tA\n20\t3\trs1\tT\tC\n"
            "20\t4\trs4\tT\tA\n20\t7\trs7\tG\tGA\n")
        gn = cls.root/"annot/gnomad/38/sites"
        gn.mkdir(parents=True)
        with gzip.open(gn/"gnomad.genomes.sites.chr20.vcf.bgz","wt") as f:
            f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            for p,r,a,z,flag in [(1,"T","C",0,"AC0;AS_VQSR"),(2,"G","A",.21,"PASS"),
                                 (3,"T","C",.30,"PASS"),(5,"C","A",.48,"PASS"),
                                 (6,"A","C,G",.1,"PASS"),(8,"T","A",.2,"PASS"),(8,"T","C",.3,"PASS")]:
                f.write(f"chr20\t{p}\t.\t{r}\t{a}\t.\t{flag}\tAF=0.8;AF_nfe={z};AN=500;AN_nfe=200\n")
        cls.cmd = [sys.executable,str(ENGINE),"build","--chr","20","--grch","38",
                   "--eaf-source","gnomad,ygb","--ref-fasta",str(cls.fa),"--gnomad-af","AF_nfe"]
        subprocess.run(cls.cmd,env=cls.env,check=True,stdout=subprocess.PIPE)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def fill(self, rows):
        header = "CHR POS EA NEA EAF MAF MINOR_ALLELE BETA"
        text = "\n".join([header,*rows]).replace(" ","\t")+"\n"
        run = subprocess.run([sys.executable,str(ENGINE),"fill"],env=self.env,input=text,
                             text=True,capture_output=True)
        self.assertEqual(run.returncode,0,run.stderr)
        return list(csv.DictReader(run.stdout.splitlines(),delimiter="\t"))

    def test_panels(self):
        tables=Path(self.env["RAF_ROOT"])/"38"
        self.assertIn("20\t2\tG\tA\t0.8\t100",(tables/"ygb/chr20.raf").read_text())
        self.assertIn("20\t7\tG\tGA\t0.795\t100",(tables/"ygb/chr20.raf").read_text())
        counts=json.loads((tables/"gnomad/AF_nfe/chr20.raf.json").read_text())["qc"]
        self.assertEqual([counts[k] for k in ("NON_PASS","NON_BIALLELIC_OR_SYMBOLIC","DUPLICATE_POS_ROWS","EXPORTED")],[1,1,2,3])

    def test_directions_and_review(self):
        d=self.fill(["20 2 G A NA .19 NA -.20","20 2 A G NA .19 NA .20",
                     "20 2 A G .81234567 .19 NA .1","20 2 G T NA .20 NA .2",
                     "20 2 G A NA NA NA 0","20 3 C T NA .31 NA .1","20 4 T A NA .1 NA .1",
                     "20 4 T A NA .1 A .1","20 5 C A NA .49 NA .1","20 7 GA G NA .21 NA .1",
                     "20 7 GA G -2 .21 NA .1","20 7 GA G NA 0.6 NA .1"])
        self.assertEqual([x["EAF"] for x in d],["0.81",".19",".81234567","NA","NA","NA","NA","0.9","NA",".21","NA","NA"])
        self.assertEqual([x["EAF_STATUS"] for x in d],["INFERRED_1_MINUS_MAF","INFERRED_MAF",
            "REPORTED_POSSIBLE_FLIP","NO_MATCH","NO_MAF","PANEL_CONFLICT","PALINDROMIC",
            "MINOR_IS_NEA","AMBIGUOUS","INFERRED_MAF","INVALID_EAF","INVALID_MAF"])
        self.assertEqual([d[0][k] for k in ("BETA","EAF_GNOMAD","EAF_YGB")],["-.20","0.79","0.8"])
        with gzip.open(self.root/"test.eaf.review.tsv.gz","rt") as f:
            self.assertIn("PANEL_CONFLICT",f.read())

    def test_wrong_build_or_tag(self):
        for name,value in (("REF_BUILD","37"),("GNOMAD_AF","AF_afr")):
            run=subprocess.run([sys.executable,str(ENGINE),"check"],env={**self.env,name:value},capture_output=True)
            self.assertNotEqual(run.returncode,0)

    def test_x_and_xy_are_disjoint(self):
        # A single physical X VCF supplies independent logical RAF tables.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            ygb = root/"gen/ygb/38/imp"
            gn = root/"annot/gnomad/38/sites"
            ygb.mkdir(parents=True)
            gn.mkdir(parents=True)
            fa = root/"tiny.fa"
            n = 2781481
            fa.write_text(">chrX\n" + "A"*n + "\n")
            Path(str(fa)+".fai").write_text(f"chrX\t{n}\t6\t{n}\t{n+1}\n")
            pos = [10000, 10001, 2781479, 2781480]
            (gn/"chrX.vcf").write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
                "".join(f"chrX\t{p}\t.\tA\tG\t.\tPASS\tAF_nfe=0.2;AN_nfe=200\n" for p in pos))
            for ch,points in (("X",pos[::3]), ("XY",pos[1:3])):
                (ygb/f"chr{ch}.acount").write_text("#CHROM\tPOS\tID\tREF\tALT\tALT_CTS\tOBS_CT\n" +
                    "".join(f"{ch}\t{p}\trs{p}\tA\tG\t20\t100\n" for p in points))
            self.env = dict(self.env, GWAS_DATA_ROOT=tmp, RAF_ROOT=str(root/"annot/raf"))
            cmd = list(self.cmd)
            cmd[cmd.index("20")] = "X,XY"
            cmd[cmd.index(str(self.fa))] = str(fa)
            subprocess.run(cmd,env=self.env,check=True,stdout=subprocess.PIPE)
            for folder in ("gnomad/AF_nfe","ygb"):
                for ch,points in (("X",pos[::3]), ("XY",pos[1:3])):
                    raf = root/"annot/raf/38"/folder/f"chr{ch}.raf"
                    rows = [r.split("\t") for r in raf.read_text().splitlines()[1:]]
                    self.assertEqual([(r[0],int(r[1])) for r in rows],[(ch,p) for p in points])
            results=self.fill([f"X {p} G A NA .2 NA .1" for p in pos])
            for row in results:
                self.assertEqual(row["EAF_STATUS"],"INFERRED_MAF")
                self.assertAlmostEqual(float(row["EAF_YGB"]),0.2)
                self.assertAlmostEqual(float(row["EAF_GNOMAD"]),0.2)

    def test_mismatch_aborts_publication(self):
        before=self.acount.read_text()
        try:
            self.acount.write_text(before.replace("rs4","incorrect"))
            result=subprocess.run([*self.cmd,"--replace","TRUE"],env=self.env,capture_output=True,text=True)
            self.assertNotEqual(result.returncode,0)
            self.assertIn("Count/PVAR mismatch",result.stderr)
            self.assertIn("20\t4\tT\tA\t0.9",(self.root/"annot/raf/38/ygb/chr20.raf").read_text())
        finally:
            self.acount.write_text(before)


if __name__ == "__main__":
    unittest.main()
