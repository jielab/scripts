"""Offline gen.sh check tests for legacy position-only formats."""
import hashlib
import os
import shutil
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

GEN = Path(__file__).resolve().parents[1]/"gen.sh"


class PositionQC(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory(prefix="lift qc ")
        self.addCleanup(work.cleanup)
        root = Path(work.name)
        self.src, self.dst = root/"source", root/"target"
        self.env = dict(os.environ, YGB_PYTHON=sys.executable, ANALYSIS_ROOT=str(root))
        self.logs = root/"ygb/gen/liftOver/generic"/hashlib.sha256(str(self.dst).encode()).hexdigest()[:16]/"logs"
        for p in (self.src, self.dst, self.logs):
            p.mkdir(parents=True)

    def call(self, *args, status=0):
        cmd = ["bash", GEN, "lift-gen", *args, "--dir-out", self.dst, "--check", "--final"]
        r = subprocess.run(cmd, env=self.env, text=True, capture_output=True)
        self.assertEqual(r.returncode, status, r.stdout+r.stderr)
        return r.stdout+r.stderr

    def fixture(self,bim):
        name = "ancient.bim" if bim else "ancient.pvar"
        a,b = self.src/name,self.dst/name
        for ext in ((".bed",".fam") if bim else (".pgen",".psam")):
            f = a.with_suffix(ext)
            f.write_bytes(b"genotype")
            b.with_suffix(ext).symlink_to(f)
        ref = self.src/"fa"
        for path in (ref,self.src/"fa.fai",self.src/"chain"):
            path.write_bytes(b"reference")
        if bim:
            a.write_text("1 rs1 0 2 A G\n1 rs2 0 6 A T\n")
            b.write_text("1 rs1 0 4 A G\n1 rs2 0 -1 A T\n")
            path=Path(str(b)+".liftGen.log")
            log="verified_either_allele\t1\n"
            opts=["--bim-file",a]
        else:
            h = "#CHROM POS ID REF ALT\n"
            a.write_text(h+"1 2 rs1 A G\n1 6 rs2 A T\n")
            b.write_text(h+"1 4 rs1 A G\n1 -1 rs2 A T\n")
            path=self.logs/(name+".liftOver.log")
            log=f"project_version\t3\nreference\t{ref}\nchain\t{self.src}/chain\nverified_ref\t1\n"
            opts=["--dir-in",self.src,"--data","ancient"]
        log+=f"input\t{a}\noutput\t{b}\ntotal_variants\t2\nunique_forward_same_chr_length\t1\nfailed_pos_minus_1\t1\n"
        self.assertIn("NO_RECEIPT",self.call(*opts,status=2))
        path.write_text(log)
        self.assertIn("POS_minus_1=1",self.call(*opts))
        return opts,b

    @unittest.skipUnless(shutil.which("liftOver"), "requires liftOver")
    def test_bim_par_and_fasta_alias(self):
        source = self.src/"set.bim"
        source.write_text("25 rs1 0 61000 A G\n23 rs2 0 5000 C T\nXY rs3 0 200 A G\n23 rs4 0 5100 A GT\n")
        for extension in (".bed",".fam"):
            source.with_suffix(extension).write_bytes(b"synthetic")
        chain = self.src/"hg19ToHg38.over.chain"
        chain.write_text("chain 100 chrX 69000 + 0 69000 chrX 69000 + 0 69000 1\n69000\n\n")
        fa=self.src/"38.fa"
        fa.write_text(">X\n"+"A"*69000+"\n")
        (self.src/"38.fa.fai").write_text("X\t69000\t3\t69000\t69001\n")
        subprocess.run([sys.executable,GEN.parent/"f/gen.py","lift-bim",source,self.dst,chain,fa],
                       check=True,env=self.env,capture_output=True)
        self.assertIn("POS_minus_1=3",self.call("--bim-file",source))
        rows=(self.dst/"set.bim").read_text().splitlines()
        self.assertEqual(rows[0].split(),source.read_text().splitlines()[0].split())
        self.assertEqual([r.split()[3] for r in rows[1:]],["-1"]*3)

    def test_bim_changed_alleles(self):
        opts,b = self.fixture(True)
        b.write_text(b.read_text().replace("A G","G A"))
        self.assertIn("changed row",self.call(*opts,status=1))

    def test_pvar_wrong_link(self):
        opts,b = self.fixture(False)
        p = b.with_suffix(".psam")
        p.unlink()
        p.symlink_to(self.src/"ancient.pgen")
        self.assertIn("wrong companion",self.call(*opts,status=1))

    def test_no_job_and_protected_target(self):
        src=self.src/"37/hap"
        src.mkdir(parents=True)
        self.assertIn("hap.LIFT",self.call("--dir-in",src,status=1))
        self.call("--dir-in",src,"--submit","hpc",status=2)
        self.assertFalse(list(self.dst.iterdir()))
