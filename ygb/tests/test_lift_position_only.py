"""Small, real PLINK2/liftOver tests, including swapped GT, phase, DS and row order."""
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

HELPERS = Path(__file__).resolve().parents[1]/"f"
LIFT = os.environ.get("LIFTOVER_BIN", "liftOver")


def run(*cmd, ok=True):
    r = subprocess.run(cmd, capture_output=True, text=True)
    if (r.returncode == 0) != ok:
        raise AssertionError(f"{cmd}\n{r.stdout}\n{r.stderr}")
    return r.stdout+r.stderr


def variants(path):
    return [s.split() for s in path.read_text().splitlines() if not s.startswith("#")]


@unittest.skipUnless(shutil.which("plink2") and shutil.which(LIFT), "requires PLINK2 and liftOver")
class IndependentBuild(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def setup_panel(self, group, ref, target, rows, strand="+", ds=False, chain=None):
        root = self.root
        inp = root/("vcf_"+group)
        inp.mkdir()
        for build,seq in ((37,ref),(38,target)):
            fa = root/f"{build}.fa"
            fa.write_text(">chr20\n"+seq+"\n")
            Path(str(fa)+".fai").write_text(f"chr20\t{len(seq)}\t7\t{len(seq)}\t{len(seq)+1}\n")
        (root/"test.chain").write_text(chain or (
            f"chain 100 chr20 {len(ref)} + 0 {len(ref)} chr20 {len(target)} {strand} 0 {len(target)} 1\n"
            f"{len(ref)}\n\n"))
        with (inp/"chr20.vcf").open("w") as f:
            f.write('##fileformat=VCFv4.2\n##contig=<ID=20>\n'
                    '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n')
            if ds:
                f.write('##FORMAT=<ID=DS,Number=1,Type=Float,Description="DS">\n')
            f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n")
            for pos,vid,a,b,gt in rows:
                print(20,pos,vid,a,b,".","PASS",".","GT:DS" if ds else "GT",*gt.split(),sep="\t",file=f)
        target = group if group=="typ" else group+".LIFT"
        self.src, self.dst = root/"37"/group, root/"38"/target
        self.dst.mkdir(parents=True)
        self.state = root/"work"/target/"state/chr20"
        run(sys.executable,HELPERS/"ref_allele.py","--dir-in",inp,"--dir-out",self.src,"--grch","37",
            "--gen-format","vcf","--fasta",root/"37.fa","--memory","1024","--threads","2")
        self.cmd = [sys.executable,HELPERS/"hap_lift.py","--data",root,"--group",group,"--stem","chr20",
                    "--runtime",root/"work","--chain",root/"test.chain","--threads","2","--memory","1024",
                    "--source-fasta",root/"37.fa","--target-fasta",root/"38.fa"]

    def export(self, folder, ds=False):
        run("plink2","--pfile",folder/"chr20","--export","vcf","id-paste=iid",
            *(["vcf-dosage=DS-force"] if ds else []),"--out",self.root/"check")
        return variants(self.root/"check.vcf")

    def audit(self, *options, status=0):
        cmd = ["bash", HELPERS.parent/"gen.sh", "lift-gen", "--dir-in", self.src, "--dir-out", self.dst,
               "--check", "--chr", "20", "--dir-runtime", self.root/"work", *options]
        res = subprocess.run(cmd, env=dict(os.environ,YGB_PYTHON=sys.executable), capture_output=True, text=True)
        self.assertEqual(res.returncode, status, res.stdout+res.stderr)
        return res.stdout+res.stderr

    def test_audit_receipt_and_mapping(self):
        self.setup_panel("hap","ACGTACGT","GCGTCCGT",[
            (1,"r","A","G","0|1 0|1 1|1"),(3,"s","G","T","1|0 0|0 1|1")])
        self.assertIn("NO_RECEIPT",self.audit("--final",status=2))
        self.assertFalse((self.root/"work").exists())
        run(*self.cmd)
        self.assertIn("COMPLETE", self.audit("--deep","--final"))
        path = self.state / "mapping.tsv.gz"
        with gzip.open(path,"rt") as f:
            lines=f.readlines()
        with gzip.open(path,"wt") as f:
            f.writelines(lines[:2]+[lines[2].replace("2\t2\t","2\t1\t",1)])
        self.assertIn("stale lift reports",self.audit("--final",status=1))
        # Even an updated report signature must not hide a duplicated ROW37.
        record = self.state/"complete.json"
        r = json.loads(record.read_text())
        st = path.stat()
        for row in r["reports"]:
            if row[0] == str(path):
                row[1:] = [st.st_size, st.st_mtime_ns, st.st_ino]
        record.write_text(json.dumps(r))
        self.assertIn("repeated ROW37",self.audit("--deep","--final",status=1))

    def test_fasta_renamed_in_place(self):
        self.setup_panel("typ","ACGTACGT","ACGTACGT",[(2,"v","C","G","0|1 0|0 1|1")])
        old = self.root/"1hgp/37/GRCH37.fasta.gz"
        new = old.parent/"fasta"/old.name
        new.parent.mkdir(parents=True)
        # Verify file identity after a directory-only move. No sequence parsing here.
        for ext in ("",".fai"):
            Path(str(old)+ext).write_bytes(b"test")
        script = """import sys,json
from pathlib import Path
from ref_allele import stamp, matches_alignment_fasta
a,b=map(Path,sys.argv[1:])
files=[a,Path(str(a)+'.fai')]
r=dict(fasta=str(a),inputs=stamp(files))
for f in files: f.rename(b.parent/f.name)
assert matches_alignment_fasta(b,r)
b.write_bytes(b'other')
assert not matches_alignment_fasta(b,r)
"""
        run(sys.executable,"-c","import sys; sys.path.insert(0,"+repr(str(HELPERS))+")\n"+script,old,new)

    def verify_files(self):
        self.assertIn("COMPLETE",self.audit("--deep","--final"))
        for ext in ("pgen","pvar","psam"):
            f = self.dst/("chr20."+ext)
            self.assertTrue(f.is_file() and not f.is_symlink() and not f.samefile(self.src/f.name))
        self.assertEqual((self.src/"chr20.psam").read_bytes(), (self.dst/"chr20.psam").read_bytes())
        self.assertEqual(json.loads((self.state/"complete.json").read_text())["method"],"ygb-independent-grch38-v1")
        run("plink2","--pfile",self.dst/"chr20","--validate","--out",self.root/"valid")

    def test_groups_duplicates_multiallelic_and_resume(self):
        for group in ("typ","hap","imp"):
            self.setup_panel(group,"ACGTACGT","GCGTCCGT",[
                (1,"rs1","A","G","0|1 1|1 0|0"),
                (1,"rs1","A","C,G","2|0 1|2 0|1"),
                (2,".","C","G","0|1 1|1 0|0"),
                (5,"rs5","A","G","0|0 1|1 0|1")])
            for ext in ("pgen","psam"):
                (self.dst/("chr20."+ext)).symlink_to(self.src/("chr20."+ext))
            (self.dst/"chr20.pvar").write_text("stale")
            def snapshot():
                return {p.name:(p.read_bytes(),p.stat().st_mtime_ns) for p in self.src.glob("chr*")}
            old = snapshot()
            run(*self.cmd)
            self.verify_files()
            a=self.export(self.dst)
            self.assertEqual([x[2] for x in a],["rs1","rs1","."])
            self.assertEqual([x[3] for x in a],["G","G","C"])
            self.assertEqual(a[0][9:],["1|0","0|0","1|1"])
            alleles=[a[1][3],*a[1][4].split(",")]
            self.assertEqual(["".join(alleles[int(k)] for k in gt.split("|")) for gt in a[1][9:]],["GA","CG","AC"])
            with gzip.open(self.state/"rejected.tsv.gz","rt") as f:
                self.assertIn("target_ref_mismatch",f.read())
            self.assertIn("Already complete",run(*self.cmd))
            dst=self.dst/"chr20.pgen"
            dst.unlink()
            dst.symlink_to(self.src/"chr20.pgen")
            self.assertIn("Materialized",run(*self.cmd))
            self.verify_files()
            self.assertEqual(snapshot(),old)
            (self.dst/"chr20.extract").write_text("old\n")
            (self.state/"mapping.tsv.gz").unlink()
            self.assertIn("Old derived files",run(*self.cmd,ok=False))
            (self.src/"ref_qc/chr20/complete.json").unlink()
            self.assertIn("ref-allele",run(*self.cmd,ok=False))

    def test_reverse_dosage_and_sorted_rows(self):
        self.setup_panel("imp","ACGTACGT","ACGTACTT",[
            (2,"rs2","C","A","0/0:0.2 0/1:1.22 ./.:."),
            (5,"rs5","A","T","1/1:1.8 0/0:0.3 0/1:0.7")],strand="-",ds=True)
        run(*self.cmd)
        self.verify_files()
        a=self.export(self.dst,True)
        self.assertEqual([x[1:5] for x in a],[["4","rs5","T","A"],["7","rs2","T","G"]])
        for x,expected in zip([*a[0][9:],*a[1][9:11]],[1.8,0.3,0.7,1.8,0.78]):
            self.assertAlmostEqual(float(x.split(":")[1]),expected,places=3)
        self.assertEqual(a[1][11].split(":")[1],"." )
        with gzip.open(self.state/"mapping.tsv.gz","rt") as f:
            self.assertEqual([x.split()[1] for x in list(f)[1:]],["2","1"])

    def test_indel_changed_reference_gap(self):
        self.setup_panel("typ","ACGTACGT","ACGTTACGT",[
            (3,"indel","G","GT","0|1 0|0 1|1"),
            (7,"rs7","G","C","0|1 1|0 0|0")],
            chain="chain 100 chr20 8 + 0 8 chr20 9 + 0 9 1\n3 0 1\n5\n\n")
        run(*self.cmd)
        self.assertIn("COMPLETE",self.audit("--deep","--final"))
        a=self.export(self.dst)
        self.assertEqual(a[0][1:5],["3","indel","GT","G"])
        self.assertEqual(a[0][9:],["1|0","1|1","0|0"])
        self.assertEqual(a[1][1],"8")

    def test_reverse_padded_indel(self):
        self.setup_panel("hap","ACGTACGT","ACGTACGT",[
            (3,"del","GT","G","0|1 1|1 0|0")],strand="-")
        run(*self.cmd)
        self.assertIn("COMPLETE",self.audit("--deep","--final"))
        a=self.export(self.dst)
        self.assertEqual(a[0][1:5],["4","del","TA","T"])
        self.assertEqual(a[0][9:],["0|1","1|1","0|0"])

    def test_failed_projection_preserves_existing_files(self):
        self.setup_panel("hap","ACGTACGT","TCGTACGT",[(1,"bad","A","C","0|1 0|0 1|0")])
        old = self.dst/"chr20.pgen"
        old.write_bytes(b"existing")
        self.assertIn("No verified",run(*self.cmd,ok=False))
        self.assertEqual(old.read_bytes(),b"existing")
        self.assertFalse((self.state/"complete.json").exists())


if __name__=="__main__":
    unittest.main()
