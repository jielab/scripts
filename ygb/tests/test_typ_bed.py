"""Synthetic typed BEDs. No participant genotypes, keys, or sample identifiers."""
from pathlib import Path
import importlib.util
import shutil
import subprocess
import sys
import tempfile
import unittest

F = Path(__file__).resolve().parents[1] / "f"
REUSE_PSAM = Path(__file__).resolve().parents[2] / "0crypt" / "reuse_psam.py"


@unittest.skipUnless(shutil.which("plink2") and importlib.util.find_spec("pgenlib"), "needs PLINK 2 + pgenlib")
class Typed(unittest.TestCase):
    def invoke(self, *cmd, fail=False):
        proc = subprocess.run(list(map(str,cmd)),stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        self.assertEqual(proc.returncode != 0, fail, proc.stdout[-500:])
        return proc.stdout

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = b = Path(tmp.name)
        self.raw = d = b / "typ.bed.raw"
        d.mkdir()
        p = b/"old"
        p.mkdir()
        (b/"coded.psam").write_text("#FID IID SEX\nQAA QAA 1\nQBB QBB 2\nQCC QCC 1\n")
        sites = [(str(i+1),"A","G") for i in range(512)] + [
            ("513","AA","A"),("516","G","A"),("517","G","T")]
        (d/"chr1.bim").write_text("".join(f"1 id{i} 0 {bp} {a1} {a2}\n" for i,(bp,a1,a2) in enumerate(sites)))
        (d/"chr1.bed").write_bytes(b"\x6c\x1b\x01"+b"\x38"*len(sites))
        (d/"chr1.fam").write_text("101 101 0 0 1 -9\n102 102 0 0 2 -9\n103 103 0 0 1 -9\n")
        for ext in ("fam","bed","bim"):
            shutil.copyfile(d/("chr1."+ext),d/("chrX."+ext))
        (b/"ref.fa").write_text(">1\n"+"A"*520+"\n")
        (b/"ref.fa.fai").write_text("1\t520\t3\t520\t521\n")
        self.invoke("plink2","--bed",d/"chr1.bed","--bim",d/"chr1.bim","--psam",b/"coded.psam",
                    "--make-pgen","--out",p/"chr1","--memory","1024","--threads","1")
        self.sample = [sys.executable,REUSE_PSAM,"--dir-in",d,"--reuse-pfile",p/"chr1",
                       "--out",b/"ok.psam","--chr","1,X"]
        self.align = [sys.executable,F/"ref_allele.py","--gen-format","bed","--dir-in",d,
                      "--dir-out",b/"typ","--fasta",b/"ref.fa","--grch","37","--chrom","1",
                      "--ref-first","--memory","1024","--threads","1"]

    def test_override_and_tie(self):
        import numpy as np
        import pgenlib
        b=self.base
        self.invoke(*self.sample)
        self.invoke(*self.sample)
        self.assertIn("require --bed-psam",self.invoke(*self.align,fail=True))
        self.invoke(*self.align,"--bed-psam",b/"ok.psam")
        self.assertEqual((b/"old/chr1.psam").read_bytes(),(b/"typ/chr1.psam").read_bytes())
        variants=[s.split()[3:5] for s in (b/"typ/chr1.pvar").read_text().splitlines() if not s.startswith("#")]
        self.assertEqual(variants[-3:],[["AA","A"],["A","G"],["T","G"]])
        with pgenlib.PgenReader(bytes(b/"typ/chr1.pgen")) as rd:
            g=np.empty((3,3),np.int8)
            rd.read_range(512,515,g)
            self.assertEqual(g.tolist(),[[0,1,2],[2,1,0],[2,1,0]])
        stats=(b/"typ/ref_qc/chr1/qc.tsv").read_text()
        self.assertIn("A1_TIEBREAK\t1\n",stats)
        self.assertIn("MISMATCH\t1\n",stats)
        (b/"ok.psam").write_text("changed\n")
        self.assertIn("changed",self.invoke(*self.align,"--bed-psam",b/"ok.psam",fail=True))

    def test_misordered_fam(self):
        fam=self.raw/"chrX.fam"
        fam.write_text("".join(reversed(fam.read_text().splitlines(True))))
        self.assertIn("different sample order",self.invoke(*self.sample,fail=True))
        self.assertFalse((self.base/"ok.psam").exists())

    def test_swapped_genotypes(self):
        bed=self.raw/"chr1.bed"
        bed.write_bytes(bed.read_bytes()[:3]+b"\x0b"+bed.read_bytes()[4:])
        self.assertIn("Genotype/order mismatch",self.invoke(*self.sample,fail=True))
        self.assertFalse((self.base/"ok.psam").exists())


if __name__ == "__main__":
    unittest.main()
