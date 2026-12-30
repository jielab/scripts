"""Offline integration tests for gen --make-af, gnomAD and ancient AF semantics."""
from collections import Counter
import gzip
import json
import os
from pathlib import Path
import subprocess as sp
import sys
import tempfile

SCRIPTS=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(SCRIPTS/"0f"),str(SCRIPTS/"gen/f"),str(SCRIPTS/"allele3/f")]
import allele_frequency as af
import make_af


def expect_error(fn):
    try:
        fn()
    except (ValueError,FileNotFoundError):
        return
    raise AssertionError("Expected rejection")


def panels(root):
    src=root/"in"
    dest=root/"out"
    src.mkdir()
    p=src/"population.panel.pvar"
    p.write_text("""##INFO=<ID=AF,Number=A,Type=Float,Description="ALT frequency">
##INFO=<ID=AC,Number=A,Type=Integer,Description="ALT counts">
##INFO=<ID=AN,Number=1,Type=Integer,Description="Called">
#CHROM POS ID REF ALT INFO
1 50 rs1 A T,C AF=0.050000012,0.7;AC=1,14;AN=20
1 51 rs2 T C,G AF=.,0.3;AC=1,3;AN=10
1 52 rs3 C A,G AC=0,.;AN=12
1 53 rs4 A G AC=0;AN=0
""")
    q=src/"other.pvar.gz"
    with gzip.open(q,"wt") as f:
        f.write("#CHROM POS ID REF ALT INFO\n2 50 x A G AF=0.1\n1 20 y T C AF=0.3\n1 10 z T C AF=0.2\n")
    files=make_af.discover(src)
    panel=root/"gen/ygb/38/imp"
    panel.mkdir(parents=True)
    original=p.read_text().splitlines()[:5]
    (panel/"chr1.pvar").write_text("\n".join(original)+"\n")
    sp.run([sys.executable,"-B",make_af.__file__],check=True,
           env=dict(os.environ,DIR_DATA=str(root),DIR_GEN=str(root/"gen")))
    for suffix in ("af.vcf.gz","af.vcf.gz.tbi","af.json"):
        assert (panel/("chr1."+suffix)).stat().st_size>0
    assert (panel/"chr1.pvar").read_text().splitlines()==original
    built=make_af.ensure(files,dest,jobs=2,mode="auto")
    assert len(built)==2
    def table(k):
        with gzip.open(dest/(k+".af.vcf.gz"),"rt") as f:
            return [l.rstrip().split("\t") for l in f if not l.startswith("#")]
    t=table("population.panel")
    assert t[0][4]=="T,C" and t[0][7]=="AF=0.050000012,0.7;AF_SRC=INFO_AF,INFO_AF"
    assert t[1][7]=="AF=0.1,0.3;AF_SRC=AC_AN,INFO_AF"
    assert t[2][7]=="AF=0.0,.;AF_SRC=AC_AN,." and t[3][7]=="AF=.;AF_SRC=."
    assert [r[2] for r in table("other")]==["z","y","x"]
    assert (dest/"population.panel.af.vcf.gz.tbi").is_file()
    assert built==make_af.ensure(files,dest,mode="auto")
    # Missing index invalidates one prefix only.
    (dest/"other.af.vcf.gz.tbi").unlink()
    rerun=make_af.ensure(files,dest,mode="auto")
    assert rerun["population.panel"]==built["population.panel"] and rerun["other"]!=built["other"]
    old=(dest/"population.panel.af.vcf.gz").read_bytes()
    for bad in ["AF=0.9","AF=0.1,1.1","AF=0.1,0.2;AF=0.2,0.1","AC=7,9;AN=10"]:
        p.write_text(p.read_text().split("1 50")[0]+"1 50 rs1 A T,C "+bad+"\n")
        expect_error(lambda:make_af.ensure(files,dest,mode="auto"))
        assert (dest/"population.panel.af.vcf.gz").read_bytes()==old

    # Exercise PGEN command and .acount reader with a deterministic PLINK stub.
    p.write_text("#CHROM POS ID REF ALT\n1 80 rs5 G A,C\n")
    for ext in ("pgen","psam"):
        p.with_suffix("."+ext).touch()
    keep=root/"keep"
    keep.write_text("i1\ni2\n")
    program=root/"plink-stub"
    program.write_text("""#!/usr/bin/env python3
from pathlib import Path
import sys
a=sys.argv
assert '--nonfounders' in a and a[a.index('--freq')+1]=='counts'
assert '--keep' in a and Path(a[a.index('--keep')+1]).is_file()
Path(a[a.index('--out')+1]+'.acount').write_text('#CHROM POS ID REF ALT ALT_CTS OBS_CT\\n1 80 rs5 G A,C 0.5,1 4\\n')
""")
    program.chmod(0o700)
    os.environ["PLINK2"]=str(program)
    make_af.ensure({"population.panel":p},dest,mode="pgen",keep=str(keep))
    assert table("population.panel")[0][7]=="AF=0.125,0.25;AF_SRC=PGEN,PGEN"
    p.write_text("#CHROM POS ID REF ALT\n1 80 rs5 G C,A\n")
    expect_error(lambda:make_af.ensure({"population.panel":p},dest,mode="pgen",keep=str(keep)))
    print("PASS: multi-ALT, partial AF, AC/AN, PGEN row validation, sorting, TBI recovery and atomic failure")


def allele3(root):
    import numpy as np
    import summary_scan as scan
    import allele_measurement as measure
    vcf=root/"gnomad.vcf"
    vcf.write_text("""##fileformat=VCFv4.2
#CHROM POS ID REF ALT QUAL FILTER INFO
1 50 rs1 A T,C . PASS AC=1,14;AN=20;AF=0.05,0.7
1 51 rs2 T C . PASS AC=1;AN=10;AF=0.1
1 51 rs2 T G . PASS AC=3;AN=10;AF=0.3
1 52 rs3 G A,C . PASS AC=1,3;AN=10,20
1 53 rs4 T C,G . PASS AC=0,.;AN=100
1 54 rs5 C A,G . PASS AC=7,9;AN=10
""".replace(" ","\t"))
    cfg=dict(populations=["ALL"],target="gnomad")
    sites=scan.site_groups(scan.vcf_records(vcf,cfg,Counter(),{"chr1"}))
    a,b,c,d,e=[scan.prepare_population(g,"ALL",cfg) for g in sites]
    assert a["alts"]==["C","T"] and a["alt_acs"]==[14,1] and a["alt_afs"]==[0.7,0.05]
    assert a["ref_ac"]==5 and a["ref_af"]==0.25
    assert b["ref_af"] is None and "split_records" in b["flags"]
    assert c["ref_af"] is None and "ALT_AN_mismatch" in c["flags"]
    assert d["ref_af"] is None and d["alt_acs"]==[0,None]
    assert e["ref_af"] is None and "ALT_AC_sum_exceeds_AN" in e["flags"]
    assert af.count_af(0,0) is None and af.count_af(0,10)==0 and af.count_af(None,100) is None
    expect_error(lambda:af.count_af(101,100))
    native=measure.PanelRecord("1",50,0,("A","T","C"),True,frozenset("TC"))
    split=[measure.PanelRecord("1",50,i,("A",b),True,frozenset(b)) for i,b in enumerate("TC")]
    assert measure.dosage_plan(split,"A")["status"]!="assayed_pass"
    assert measure.dosage_plan([native],"A")["allele_idx"]==0
    plan=measure.dosage_plan([native],"C")
    class Calls:
        def get_raw_sample_ct(self):return 4
        def get_variant_ct(self):return 1
        def read(self,i,out,allele_idx):
            assert i==0 and allele_idx==2
            out[:]=[2,0,-9,1]
    x=measure.read_counted_dosage(Calls(),plan,4)
    assert af.diploid_af(x[x>=0].sum(),(x>=0).sum())==0.5
    assert np.isnan(af.diploid_af(0,0))
    np.testing.assert_allclose(af.diploid_percent(x[x>=0]),[100,0,50])
    expect_error(lambda:af.diploid_percent(x))
    print("PASS: gnomAD joint vs split, aligned ALT order, AF denominators and ancient hardcall index/missingness")


if __name__=="__main__":
    with tempfile.TemporaryDirectory() as tmp:
        panels(Path(tmp))
        if "--allele3" in sys.argv:
            allele3(Path(tmp))
