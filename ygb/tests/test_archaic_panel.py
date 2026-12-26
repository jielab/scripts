"""Offline integration tests. Uses the project's 0f helpers and pysam."""
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from urllib.parse import unquote

import pysam
from pysam import bcftools

ROOT=Path(__file__).resolve().parents[2]
SAMPLES=["Altai","Altai.2013","Chagyr","Denisova.2013","Denisova25","Denisova3","Goyet","Vindija"]
FILENAMES=["chr{}_mq25_mapab100.vcf.gz","AltaiNea.hg19_1000g.{}.mod.vcf.gz","chr{}.noRB.vcf.gz",
           "DenisovaPinky.hg19_1000g.{}.mod.vcf.gz","chr{}.Den25.L35MQ25.B30.map35_100.vcf.gz",
           "chr{}_mq25_mapab100.vcf.gz","GoyetQ56_1_final.uniq.L35MQ25.sorted.chr_{}.indel_realn_mq25.map35_100.vcf.gz",
           "chr{}_mq25_mapab100.vcf.gz"]


class PanelTest(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory(prefix="gu tests ")
        self.addCleanup(tmp.cleanup)
        self.d=d=Path(tmp.name)
        self.g=d/"gen"
        self.raw37=self.g/"archaic/37/raw"
        self.in37=self.g/"archaic/37/vcf"
        self.out38=self.g/"archaic/38/vcf"
        self.r=d/"analysis"
        self.files=d/"files"
        (self.files/"liftOver").mkdir(parents=True)
        self.chain=self.files/"liftOver/hg19ToHg38.over.chain.gz"
        self.fa={}
        self.chr=[str(n) for n in range(1,23)]+["X"]
        for b in (37,38):
            fa=self.g/f"1hgp/{b}/fasta/GRCH{b}.fasta.gz"
            self.fa[b]=fa
            fa.parent.mkdir(parents=True)
            with pysam.BGZFile(str(fa),"wb") as f:
                for c in self.chr:
                    seq=("ACGTATCACTATGACA" if b==37 else "TACCTCTAGCTAGAACATCT")
                    if c=="X": seq+="A"*60100
                    f.write(((">" if b==37 else ">chr")+c+"\n"+seq+"\n").encode())
            pysam.faidx(str(fa))
        with gzip.open(self.chain,"wt") as f:
            for m,c in enumerate(self.chr):
                n=60100 if c=="X" else 0
                f.write(f"chain 3 chr{c} {16+n} + 0 5 chr{c} {20+n} + 1 6 {m*3+1}\n5\n")
                f.write(f"chain 3 chr{c} {16+n} + 5 7 chr{c} {20+n} - {n} {n+2} {m*3+2}\n2\n")
                f.write(f"chain 3 chr{c} {16+n} + 7 15 chr{c} {20+n} + 8 16 {m*3+3}\n8\n")
                if c=="X": f.write("chain 3 chrX 60116 + 9999 60010 chrX 60120 + 9999 60010 101\n50011\n")
        for c in self.chr:
            for i in range(8):
                if c=="X" and i==6: continue
                self.write_vcf(c,i)

    def write_vcf(self,c,i,wrong=False):
        data=[(1,"A",".","0/0"), (2,"C","T" if i%2==0 else "G","1|0"),(3,"G","C","0|1"),
              (4,"T",".","./."),(5,"A",".","0/0"),(6,"T","C","0/1"),(7,"C",".","0"),
              (8,"A","C,G" if i%2==0 else "G,C","1/2"),(9,"C","CT","1/1"),
              (10,"T","G","0/."),(11,"A",".","0/0"),(13,"G","<DEL>","0/1"),(16,"A",".","0/0")]
        if c=="X": data.extend([(10001,"A","G","1"),(60000,"A","G","0/1"),(60001,"A",".","0/0")])
        if wrong: data[-1]=(16,"T",".","0/0")
        p=self.raw37/SAMPLES[i]/FILENAMES[i].format(c)
        p.parent.mkdir(parents=True,exist_ok=True)
        label=("chr" if i%2 else "")+c
        if c=="X" and i==3: label="23"
        with pysam.BGZFile(str(p),"wb") as f:
            # Identical sample names exercise callset relabeling. Both indexed and
            # unindexed sources are valid. INFO is intentionally nonstandard.
            f.write(b'##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tAncient\n')
            for pos,ref,alt,gt in data:
                if pos==4 and i in (0,1): continue
                filt="LowQual" if i==3 else "."
                fmt,val=("GT:GQ:DP",gt+":33:15") if i%2 else ("GT:DP",gt+":21")
                line=f"{label}\t{pos}\t.\t{ref}\t{alt}\t.\t{filt}\t.;RM\t{fmt}\t{val}\n"
                f.write(line.encode())
        if i%2: pysam.tabix_index(str(p),preset="vcf",force=True)
        return p

    def call(self,b,*args,action="run",ok=True):
        cmd=["bash",str(ROOT/"ygb/0.split_archaic.sh"),action] if b==37 else ["bash",str(ROOT/"ygb/gen.sh"),"lift-gen","--archaic-vcf"]
        env={k:v for k,v in os.environ.items() if not k.startswith(("GU_","IMP_","_OS_DEFAULT_","LSB_"))}
        env.update(GU_ARCHAIC_PYTHON=sys.executable,DIR_DATA=str(self.g.parent),DIR_GEN=str(self.g),DIR_FILES=str(self.files),GU_REF_ROOT=str(self.g),
                   GU_ANALYSIS_BASE=str(self.r),submit="local",SUBMIT="local")
        res=subprocess.run(cmd+["--submit","local","--jobs-N","3",*args],env=env,cwd=self.d,text=True,capture_output=True)
        if ok and res.returncode:
            errors='\n'.join(p.read_text()[-1100:] for p in list(self.r.rglob("*.err"))[:10])
            self.fail(res.stdout[-700:]+res.stderr[-1100:]+errors)
        if not ok: self.assertNotEqual(res.returncode,0,res.stdout)
        return res

    def audit(self, *args, status=0):
        cmd = ["bash", str(ROOT/"ygb/gen.sh"), "lift-gen", "--check", *args, "--archaic-vcf",
               "--runtime", str(self.r/"0.split_archaic"), "--dir-out", str(self.out38)]
        r = subprocess.run(cmd, cwd=self.d, text=True, capture_output=True,
                           env=dict(os.environ, GU_ARCHAIC_PYTHON=sys.executable))
        self.assertEqual(r.returncode, status, r.stdout + r.stderr)
        return r.stdout + r.stderr

    def test_read_only_qc(self):
        self.call(37,"--chr","X,XY")
        self.assertIn("NO_RECEIPT_38", self.audit("--chr","X,XY","--final",status=2))
        self.assertFalse(self.out38.exists())
        self.call(38,"--chr","X,XY")
        opts = ["--chr","X,XY","--final"]
        d = self.r/"0.split_archaic/qc"
        snapshot = lambda: {p:p.stat().st_mtime_ns for p in self.d.rglob("*")}
        before = snapshot()
        result = self.audit(*opts,"--dir-in",str(self.in37),"--detail37","--deep")
        self.assertIn("verified=2/2",result)
        self.assertIn("whole=NOT_REQUESTED",result)
        self.assertIn("checked=2/2",self.audit(*opts,"--files-only"))
        self.audit(*opts,"--submit","hpc",status=2)
        self.assertEqual(snapshot(), before)
        path=d/"38/chrX.json"
        record=json.loads(path.read_text())
        reject=record["qc"]["mapping"]["X"]["rejected"]
        orig=path.read_text()
        reject["fabricated"]=reject.pop(next(iter(reject)))
        path.write_text(json.dumps(record))
        self.assertIn("reject log differs",self.audit(*opts,"--deep",status=1))
        record=json.loads(orig)
        record["qc"]["mapping"]["X"]["counts"]["kept"]+=1
        path.write_text(json.dumps(record))
        self.assertIn("count differs", self.audit(*opts,status=1))
        (d/"37/chrXY.json").unlink()
        result=self.call(38,"--chr","XY",ok=False)
        self.assertIn("Missing GRCh37 receipt",result.stderr)

    def test_panel(self):
        self.call(37,"--chr","22,X,XY",action="check")
        self.assertFalse((self.in37/"chr22.vcf.gz").exists())
        self.call(37)
        self.call(38)
        self.assertIn("whole=OK", self.audit("--final"))
        self.assertIn("whole=NOT_REQUESTED", self.audit("--whole","FALSE","--final"))
        for b,root in [(37,self.in37),(38,self.out38)]:
            self.assertEqual(len(list(root.glob("chr*.vcf.gz.tbi"))),24)
            whole_dir = root.parent if b==37 else root
            if b==37:
                self.assertEqual(len(list(root.iterdir())),48)
            for name in ("chr22","chrX","chrXY","archaic"):
                path=str((whole_dir if name=="archaic" else root)/(name+".vcf.gz"))
                bcftools.norm("-c","e","-f",str(self.fa[b]),"-Ov",path)
            with pysam.VariantFile(str(whole_dir/"archaic.vcf.gz")) as f:
                self.assertEqual(list(f.header.samples),SAMPLES)
                self.assertEqual([c.removeprefix("chr") for c in f.header.contigs],self.chr)
                rows=list(f.fetch("X" if b==37 else "chrX"))
                self.assertTrue(all(r.samples["Goyet"]["SP"]==0 for r in rows))
                self.assertEqual([r.pos for r in rows],sorted(r.pos for r in rows))
                self.assertIn(60001,[r.pos for r in rows])
            with pysam.VariantFile(str(root/"chrX.vcf.gz")) as f:
                self.assertFalse(any(60001<=r.pos<=2699520 for r in f.fetch()))
        with pysam.VariantFile(str(self.in37/"chr22.vcf.gz")) as f:
            rows={r.pos:r for r in f.fetch()}
            self.assertEqual(rows[2].alts,("T","G"))
            self.assertEqual(rows[2].samples[1]["GT"],(2,0))
            self.assertEqual(rows[8].samples[1]["GT"],(2,1))
            self.assertEqual(rows[4].samples[1]["SP"],0)
            self.assertEqual(rows[4].samples[2]["SP"],1)
            self.assertEqual(rows[4].samples[1]["GT"],(None,None))
            self.assertEqual(rows[1].samples[3]["DP"],15)
            self.assertEqual(rows[1].samples[3]["GQ"],33)
            self.assertEqual(rows[1].samples[3]["FT"],"LowQual")
        with pysam.VariantFile(str(self.out38/"chr22.vcf.gz")) as f:
            rows={r.pos:r for r in f.fetch()}
            self.assertEqual(rows[4].samples[0]["GT"],(1,0))
            self.assertTrue(rows[4].samples[0].phased)
            self.assertEqual(rows[6].samples[4]["GT"],(1,1))
            self.assertEqual(rows[19].samples[2]["GT"],(1,))
            self.assertEqual(rows[20].samples[1]["GT"],(1,2))
            self.assertEqual(rows[11].samples[1]["GT"],(0,None))
            self.assertIn(10,rows)
            self.assertNotIn(17,rows)
        old=(self.in37/"chr22.vcf.gz").stat().st_mtime_ns
        self.call(37,"--chr","22")
        self.assertEqual(old,(self.in37/"chr22.vcf.gz").stat().st_mtime_ns)
        self.write_vcf("22",1,wrong=True)
        self.call(37,"--chr","22",ok=False)
        self.assertEqual(old,(self.in37/"chr22.vcf.gz").stat().st_mtime_ns)

    def test_ambiguous_mapping(self):
        self.call(37,"--chr","22")
        with gzip.open(self.chain,"at") as f:
            # First extra block reuses source position 1. Second reuses
            # target position 3. Neither original mapping can be retained.
            f.write("chain 2 chr22 16 + 0 1 chr22 20 + 16 17 200\n1\n")
            f.write("chain 2 chr22 16 + 15 16 chr22 20 + 2 3 201\n1\n")
        self.call(38,"--chr","22")
        qcdir=self.r/"0.split_archaic/qc/38"
        with gzip.open(qcdir/"chr22.rejected.tsv.gz","rt") as f:
            rejects={int(s.split("\t")[1]):s.rstrip().split("\t")[-1] for s in list(f)[1:]}
        for pos in (1,2,16):
            self.assertEqual(rejects[pos],"no_unique_same_chr_block")
        mapping=json.loads((qcdir/"chr22.json").read_text())["qc"]["mapping"]["22"]
        self.assertEqual(mapping["counts"]["input"],mapping["counts"]["kept"]+len(rejects))

    def test_empty_par(self):
        for path in self.raw37.glob("*/*X*.vcf.gz"):
            with gzip.open(path,"rt") as f:
                rows=[s for s in f if s.startswith("#") or int(s.split("\t")[1])<=60000]
            with gzip.open(path,"wt") as f:
                f.writelines(rows)
            Path(str(path)+".tbi").unlink(missing_ok=True)
        for b,root in [(37,self.in37),(38,self.out38)]:
            self.call(b,"--chr","X,XY")
            self.assertEqual(int(bcftools.index("-n",str(root/"chrXY.vcf.gz"))),0)
            self.assertGreater(int(bcftools.index("-n",str(root/"chrX.vcf.gz"))),0)

    def test_subsets(self):
        self.call(37,"--chr","22","--keep-raw","TRUE")
        self.call(38,"--chr","22")
        with pysam.VariantFile(str(self.out38/"chr22.vcf.gz")) as f:
            row=next(f.fetch())
            self.assertIn(".;RM",unquote(row.samples[1]["SRC"]))
        p=self.raw37/"Altai"/FILENAMES[0].format(22)
        other=p.parent/"chr22.vcf.gz"
        other.symlink_to(p)
        self.call(37,"--chr","22",ok=False)
        other.unlink()
        p.unlink()
        self.call(37,"--chr","22",ok=False)
        self.call(37,"--chr","22","--plan-only")
        self.call(38,"--dir-out",str(self.in37),"--chr","22",ok=False)


if __name__=="__main__":
    unittest.main()
