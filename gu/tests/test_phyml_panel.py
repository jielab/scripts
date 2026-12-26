"""Query the real GU panel format, with a synthetic ancestral VCF and bcftools."""
from pathlib import Path
import os
import shutil
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import pysam
ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT/"gu/f"),str(ROOT/"0f")]
import phyml_cohort as pc


@unittest.skipUnless(shutil.which("bcftools"), "requires bcftools")
class PanelQuery(unittest.TestCase):
    def setUp(self):
        tmp=TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)
        self.anc=self.root/"anc"
        self.anc.mkdir()
        self.args=SimpleNamespace(grch_archaic="38",archaic_root=self.root,x_par_diploid=True)

    def write(self,par):
        label="XY" if par else "X"
        pos=10001 if par else 3000000
        p=self.root/f"chr{label}.vcf.gz"
        a=self.anc/"chrX.vcf.gz"
        header="##fileformat=VCFv4.2\n##reference=GRCh38\n##contig=<ID=chrX,length=156040895>\n"
        cols="#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
        with pysam.BGZFile(str(a),"w") as f:
            f.write((header+'##INFO=<ID=AA,Number=1,Type=String,Description="ancestral">\n'+cols+
                     f'\nchrX\t{pos}\t.\tA\tG\t.\t.\tAA=A\n').encode())
        samples="Altai Altai.2013 Chagyr Denisova.2013 Denisova25 Denisova3 Goyet Vindija"
        with pysam.BGZFile(str(p),"w") as f:
            header+="##source=GU_archaic_panel\n"
            for k in ("GT","FT","SP"):
                header+=f'##FORMAT=<ID={k},Number=1,Type={"Integer" if k=="SP" else "String"},Description="test">\n'
            f.write((header+cols+"\tFORMAT\t"+samples.replace(" ","\t")+"\n").encode())
            calls="0/0:PASS:1 1/1:PASS:1 1/1:.:1 0/0:PASS:1 0/0:LowQual:1 ./.:.:0 1/1:PASS:1 1/0:PASS:1".split()
            for row in (calls,["./.:.:0"]*8):
                f.write((f"chrX\t{pos}\t.\tA\tG\t.\t.\t.\tGT:FT:SP\t"+"\t".join(row)+"\n").encode())
        for vcf in (p,a):
            pysam.tabix_index(str(vcf),preset="vcf",force=True)
        return pos

    def query(self,par):
        self.args.x_par_diploid = par
        pos=self.write(par)
        cohort=SimpleNamespace(args=self.args,work=self.root,target_build="38")
        calls, audit, ident = {}, {label:{} for label in pc.gu.REFS}, {}
        core=[dict(pos=pos,ref="A",alt="G")]
        with patch.dict(os.environ,GU_REF_ROOT=str(self.root),PHYML_ANCESTRAL_VCF_DIR=str(self.anc)):
            pc.Cohort.references(cohort,core,"X",calls,audit,ident,{})
        self.assertEqual(calls["Altai"][pos],"A")
        self.assertEqual(calls["Chagyr"][pos],"G")
        self.assertEqual(calls["Vindija"][pos],"N")
        self.assertEqual(audit["Denisova25"][pos],"filtered_LowQual")
        self.assertEqual(audit["Denisova3"][pos],"record_absent")
        self.assertEqual(core[0]["ancestral"],"A")
        self.assertEqual(Path(ident["archaic_panel"]).name,"chrXY.vcf.gz" if par else "chrX.vcf.gz")

    def test_par(self):
        self.query(True)

    def test_nonpar(self):
        self.query(False)
