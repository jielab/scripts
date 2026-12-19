"""Check PLINK genotype recoding through both reference builds."""
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

HELPERS = Path(__file__).resolve().parents[1] / "f"


@unittest.skipUnless(all(shutil.which(x) for x in ("plink2","liftOver")), "requires PLINK 2 and liftOver")
class RefAlleleTest(unittest.TestCase):
    def test_recoding_and_lift(self):
        def run(*cmd):
            subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            inp, aligned = root/"vcf", root/"37"/"typ"
            inp.mkdir()
            for build, seq in ((37, "TGTTCAGTCGGG"), (38, "TATTCAGTCGGG")):
                fa = root / f"{build}.fa"
                fa.write_text(">chr20\n" + seq + "\n")
                Path(str(fa)+".fai").write_text("chr20\t12\t7\t12\t13\n")
            vcf = inp/"chr20.vcf"
            vcf.write_text(
                '##fileformat=VCFv4.2\n##contig=<ID=chr20,length=12>\n'
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
                '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n'
                'chr20\t1\trs1\tA\tT\t.\t.\t.\tGT\t0|1\t1|1\n'
                'chr20\t2\trs1\tG\tA\t.\t.\t.\tGT\t0|1\t0|0\n'
                'chr20\t5\trs3\tA\tG,C\t.\t.\t.\tGT\t2|0\t1|2\n'
                'chr20\t6\trs4\tAG\tA\t.\t.\t.\tGT\t0|1\t0|0\n'
                'chr20\t7\trs5\tGA\tG\t.\t.\t.\tGT\t1|0\t0|1\n')
            run(sys.executable, HELPERS/"ref_allele.py", "--dir-in", inp, "--dir-out", aligned,
                "--grch", "37", "--gen-format", "vcf", "--fasta", root/"37.fa", "--memory", "1024")
            self.assertFalse((aligned/"chr20.pgen").is_symlink())
            run("plink2", "--pfile", aligned/"chr20", "--export", "vcf", "id-paste=iid", "--out", root/"check")
            def calls(path):
                rows = []
                for line in path.read_text().splitlines():
                    if line.startswith("#"):
                        continue
                    fields = line.split()
                    alleles = [fields[3], *fields[4].split(",")]
                    rows.append([[alleles[int(i)] for i in gt.split(":")[0].replace("/", "|").split("|")]
                                 for gt in fields[9:]])
                return rows
            self.assertEqual(calls(vcf), calls(root/"check.vcf"))
            chain = root/"test.chain"
            chain.write_text("chain 100 chr20 12 + 0 12 chr20 12 + 0 12 1\n12\n\n")
            run(sys.executable, HELPERS/"hap_lift.py", "--data", root, "--group", "typ", "--stem", "chr20",
                "--runtime", root/"work", "--chain", chain, "--threads", "1", "--memory", "1024",
                "--source-fasta", root/"37.fa", "--target-fasta", root/"38.fa")
            def read(build):
                path = root / str(build) / "typ/chr20.pvar"
                return [x.split() for x in path.read_text().splitlines() if not x.startswith("#")]
            a,b = read(37), read(38)
            self.assertEqual([x[3] for x in a], ["T","G","C","AG","G"])
            self.assertEqual([x[2] for x in a], [x[2] for x in b])
            self.assertEqual([x[1] for x in b], ["1","2","5","6","7"])
            self.assertEqual([x[3] for x in b], ["T","A","C","AG","G"])
            run("plink2","--pfile",root/"38/typ/chr20","--export","vcf","id-paste=iid","--out",root/"check38")
            self.assertEqual(calls(vcf),calls(root/"check38.vcf"))
            for ext in ("pgen","psam"):
                name = "chr20." + ext
                f = root/"38"/"typ"/name
                self.assertTrue(f.is_file() and not f.is_symlink() and not f.samefile(aligned/name))


if __name__ == "__main__":
    unittest.main()
