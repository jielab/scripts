"""Boundary and selector regression tests with synthetic records only."""
import gzip
from io import StringIO
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT/"0f"), str(ROOT/"ygb/f")]
from chromosome_selection import select, PAR, segment, validate
from project import part


class Chromosomes(unittest.TestCase):
    def test_selector(self):
        autosomes = list(map(str, range(1,23)))
        for spec in ("autosome", "1-22"):
            self.assertEqual(select(spec), autosomes)
            self.assertEqual(select(spec+",X,XY"), autosomes+["X","XY"])
        for spec in ("all", "X,XY,X", "autosome,1", "1-23", "3-1", "X,,XY"):
            with self.assertRaises(ValueError):
                select(spec)

    def test_endpoints(self):
        for build, pairs in PAR.items():
            for i,(a,b) in enumerate(pairs,1):
                for pos in [a-1,a,b,b+1]:
                    if pos < 1:
                        continue
                    expected = f"PAR{i}" if pos in (a,b) else "X"
                    self.assertEqual(segment(build,pos), expected)
                    self.assertEqual(part(build,pos), expected)
                    row = f"{expected} {pos} rs1 C G\n"
                    label = "X" if expected == "X" else "XY"
                    validate(StringIO(row),build,label)
                    with self.assertRaises(ValueError):
                        validate(StringIO(row),build,"XY" if label=="X" else "X")

    @unittest.skipUnless(shutil.which("plink2"), "requires PLINK 2")
    def test_make_pfile_does_not_touch_the_other_partition(self):
        with tempfile.TemporaryDirectory() as tmp:
            t = Path(tmp)
            src, dest = t/"vcf", t/"pfile"
            src.mkdir()
            samples = t/"samples.txt"
            samples.write_text("sample fatherID motherID sex pop super_pop\n"
                               "s1 0 0 male GBR EUR\ns2 0 0 female GBR EUR\n")
            pos = [10000,10001,2781479,2781480,155701382,155701383,156030895,156030896]
            with gzip.open(src/"chrX.vcf.gz","wt") as f:
                f.write('##fileformat=VCFv4.2\n##contig=<ID=chrX,length=156040895>\n'
                        '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
                        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n')
                for p in pos:
                    f.write(f"chrX\t{p}\trs{p}\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/1\n")
            env = dict(os.environ, DIR_WORK=tmp, DIR_DAT=tmp, DIR_BIG=str(t/"data"),
                       DIR_DATA=str(t/"data"), DIR_GEN=str(t/"data/gen"), DIR_FILES=str(t/"files"),
                       ANALYSIS_ROOT=str(t/"analysis"), SHARED_PYTHON=sys.executable)
            def make(spec):
                cmd = ["bash",ROOT/"ygb/gen.sh","make-pfile","--submit","local","--grch","38",
                       "--input-format","vcf","--dir-input",src,"--sample-file",samples,
                       "--dir-pfile",dest,"--replace","TRUE","--chr",spec]
                subprocess.run(cmd,env=env,check=True,stdout=subprocess.DEVNULL)
            def check(label, indices):
                path=dest/f"chr{label}.pvar"
                rows=[int(r.split()[1]) for r in path.read_text().splitlines() if not r.startswith("#")]
                self.assertEqual(rows,[pos[i] for i in indices])
                return {p.name:p.stat().st_mtime_ns for p in dest.glob(f"chr{label}.p*")}
            x,xy=(0,3,4,7),(1,2,5,6)
            make("X")
            before=check("X",x)
            self.assertFalse(list(dest.glob("chrXY.*")))
            make("XY")
            self.assertEqual(before,check("X",x))
            before=check("XY",xy)
            make("X")
            self.assertEqual(before,check("XY",xy))
            make("X,XY")
            check("X",x)
            check("XY",xy)


if __name__ == "__main__":
    unittest.main()
