"""Synthetic tests for FASTA assignment, order-independent mapping and format.sh."""
import csv
from contextlib import closing
import gzip
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

SCRIPTS = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(SCRIPTS / "0f"))
from ref_alleles import IndexedFasta, assign_pair, check_build


class ReferenceTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.d = Path(tmp.name)
        self.fa = self.d / "test.fa"
        self.fa.write_text(">chr20\nTGTTCA\nGTCGGG\n")
        (self.d / "test.fa.fai").write_text("chr20\t12\t7\t6\t7\n")

    def test_reference(self):
        with closing(IndexedFasta(self.fa)) as fa:
            self.assertEqual(fa.fetch("20", 1, 12), "TGTTCAGTCGGG")
            self.assertEqual(assign_pair(fa, "chr20", 2, "G", "A"), ("G", "A", "EA_IS_REF"))
            self.assertEqual(assign_pair(fa, 20, 2, "A", "G"), ("G", "A", "NEA_IS_REF"))
            self.assertEqual(assign_pair(fa, "20", 1, "A", "T")[2], "PALINDROMIC_NEA_IS_REF")
            self.assertEqual(assign_pair(fa, "20", 6, "ag", "a")[2], "AMBIGUOUS_INDEL")
            self.assertEqual(assign_pair(fa, "20", 7, "GA", "g"), ("G", "GA", "NEA_IS_REF"))
            self.assertEqual(assign_pair(fa, "20", 3, "A", "C")[2], "POSSIBLE_STRAND_FLIP")
            for chrom, pos, ea, nea, reason in [
                ("20", 0, "T", "C", "INVALID_POSITION"), ("X", 1, "T", "C", "NO_CONTIG"),
                ("20", 3, "C", "G", "MISMATCH"), ("20", 3, "A", "G,C", "MULTIALLELIC"),
                ("20", 4, "D", "I", "INVALID_ALLELES")]:
                self.assertEqual(assign_pair(fa, chrom, pos, ea, nea), ("NA", "NA", reason))
            fa.index["chr20"] = (64444167, 7, 6, 7)
            with self.assertRaises(ValueError):
                check_build(fa, 37)

    def test_ids_and_fasta(self):
        db = self.d / "chr20.pvar"
        db.write_text("#CHROM\tPOS\tID\tREF\tALT\n20\t1\trs10\tT\tA,C\n20\t2\trs11\tG\tA\n20\t2\trs12\tG\tA\n")
        raw = self.d / "in.tsv"
        raw.write_text("CHR\tPOS\tEA\tNEA\nchr20\t1\tC\tT\n20\t1\tA\tC\n20\t2\tA\tG\n")
        dest = self.d / "out.tsv.gz"
        cmd = [sys.executable, SCRIPTS / "0f/add_rsid.py", "-i", raw, "-o", dest, "--fasta", self.fa]
        for args, ids in (([], ["NA"]*3), (["-d", self.d], ["rs10", "rs10", "NA"])):
            subprocess.run([*cmd, *args], check=True)
            with gzip.open(dest, "rt") as inp:
                rows = list(csv.DictReader(inp, delimiter="\t"))
            self.assertEqual([r["SNP"] for r in rows], ids)
            self.assertEqual(rows[0]["FASTA_REF"], "T")
            self.assertEqual(rows[1]["FASTA_REF"], "NA")

    @unittest.skipUnless(shutil.which("bgzip") and shutil.which("tabix"), "requires bgzip and tabix")
    def test_format_switch_and_resume(self):
        raw = self.d / "demo.gz"
        with gzip.open(raw, "wt") as dst:
            dst.write("SNP\tCHR\tPOS\tEA\tNEA\tEAF\tBETA\tSE\tP\tN\n"
                      "rs1\t20\t2\tG\tA\t0.2\t-0.35\t0.14\t0.012\t123\n"
                      "rs2\t20\t6\tAG\tA\t0.3\t0.1\t0.09\t0.23\t123\n")
        out = self.d / "project"
        target = out / "common/demo/gwas/demo.gz"
        qc = out / "common/demo/qc/demo.ref_allele.tsv"
        cmd = ["bash", SCRIPTS / "gwas/format.sh", "format", "--dir-raw", self.d,
               "--raw-file", raw, "--dir-out", out, "--label", "ref", "--gwas", "demo",
               "--category", "common", "--grch", "38", "--hm3", "FALSE", "--thin", "FALSE",
               "--rsid", "FALSE", "--replace", "FALSE", "--jobs", "1", "--foreground", "TRUE",
               "--run-cmd", "TRUE", "--submit", "local", "--cores", "2"]
        env = dict(os.environ, GWAS_DATA_ROOT=str(self.d), GWAS_ANALYSIS_ROOT=str(self.d / "analysis"),
                   GWAS_WORK_ROOT=str(self.d / "work"), DIR_RUNTIME_TMP=str(self.d),
                   IMP_FASTA38=str(self.fa), SHARED_PYTHON=sys.executable)
        def run(*args):
            subprocess.run([*cmd, *args], check=True, env=env, stdout=subprocess.DEVNULL)
            with gzip.open(target, "rt") as fh:
                return list(csv.reader(fh, delimiter="\t"))
        original = run()
        self.assertNotIn("REF", original[0])
        enabled = ("--add-ref-allele", "TRUE")
        annotated = run(*enabled)
        self.assertEqual([row[:-3] for row in annotated], original)
        self.assertEqual(annotated[0][-3:], ["REF", "ALT", "REF_STATUS"])
        self.assertEqual(annotated[1][-3:], ["G", "A", "EA_IS_REF"])
        self.assertEqual(annotated[2][-3:], ["NA", "NA", "AMBIGUOUS_INDEL"])
        self.assertTrue(qc.exists())
        self.assertEqual(run(*enabled), annotated)
        self.fa.write_text(">chr20\nTATTCA\nGTCGGG\n")
        self.assertEqual(run(*enabled)[1][-3:], ["A", "G", "NEA_IS_REF"])
        self.assertEqual(run("--add-ref-allele", "FALSE"), original)
        self.assertFalse(qc.exists())


if __name__ == "__main__":
    unittest.main()
