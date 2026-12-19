"""Run with a UCSC liftOver executable on PATH or LIFTOVER_BIN set."""
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

WORKER = Path(__file__).resolve().parents[1] / "f/hap_lift.py"


@unittest.skipUnless(shutil.which(os.environ.get("LIFTOVER_BIN", "liftOver"))
                     and shutil.which("samtools"), "requires liftOver and samtools")
class PositionOnly(unittest.TestCase):
    def test_projection_and_rerun(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            src, dst = root/"37.fa", root/"38.fa"
            for fa, seq in ((src, "ACGTACGTACGT"), (dst, "TTACGTACGTACGT")):
                fa.write_text(">chr1\n" + seq + "\n")
                subprocess.run(["samtools", "faidx", fa], check=True)
            chain = root/"test.chain"
            chain.write_text("chain 100 chr1 12 + 0 12 chr1 14 + 2 14 1\n12\n\n")
            for group in ("hap", "typ", "imp"):
                raw, view = root/"37"/group, root/"38"/group
                raw.mkdir(parents=True)
                view.mkdir(parents=True)
                (raw/"chr1.pvar").write_text(
                    "#CHROM\tPOS\tID\tREF\tALT\tINFO\n"
                    "1\t1\tid1\tG\tA\tPR\n"
                    "1\t2\tid2\tC\tT\t.\n"
                    "1\t3\tid2\tA\tT\t.\n"
                    "1\t4\tid3\tG\tTA\tEND=5\n")
                for ext in ("pgen", "psam", "pgen.pgi"):
                    (raw/("chr1."+ext)).write_bytes(b"unchanged")
                    (view/("chr1."+ext)).write_bytes(b"old independent output")
                (view/"chr1.pvar").write_text("obsolete")
                def snapshot():
                    return {p.name: (p.read_bytes(), p.stat().st_mtime_ns) for p in raw.iterdir()}
                before = snapshot()
                cmd = [sys.executable, WORKER, "--data", root, "--group", group, "--stem", "chr1",
                       "--runtime", root/"work", "--chain", chain, "--threads", "1", "--memory", "256",
                       "--source-fasta", src, "--target-fasta", dst]
                for attempt in range(3):
                    if attempt == 2:
                        (view/"chr1.pgen").unlink()
                        (view/"chr1.pgen").write_bytes(b"stale")
                    log = subprocess.check_output(cmd, text=True)
                    self.assertEqual("Already complete" in log, attempt == 1)
                    self.assertEqual(before, snapshot())
                    for ext in ("pgen", "psam", "pgen.pgi"):
                        f = view/("chr1."+ext)
                        self.assertTrue(f.is_symlink() and f.samefile(raw/f.name))
                        self.assertFalse(os.path.isabs(os.readlink(f)))
                    self.assertEqual((view/"chr1.pvar").read_text(),
                        "#CHROM\tPOS\tID\tREF\tALT\tINFO\n"
                        "1\t3\tid1\tG\tA\tPR\n"
                        "1\t4\tid2\tC\tT\t.\n"
                        "1\t-1\tid2\tA\tT\t.\n"
                        "1\t6\tid3\tG\tTA\tEND=7\n")


if __name__ == "__main__":
    unittest.main()
