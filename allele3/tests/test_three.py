"""Small, deterministic GRCh38 integration fixture. Runs locally without external data."""
import csv
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import numpy as np
import pandas as pd

ENTRY=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ENTRY/"f"))


def fake(root):
    h=root/"2.herv_scan"
    h.mkdir(parents=True)
    (h/"reference_herv.bed").write_text("chr1\t9\t15\tERV1|L1\nchr1\t19\t25\tERV1|L2\n")
    with gzip.open(h/"locus_stability.tsv.gz","wt") as fp:
        fp.write("chrom\tstart0\tend0\tfamily\tplanned_samples\tcompleted_samples\tplanned_populations\tevaluable_samples\tevaluable_populations\tevaluable_haplotypes\tretained_haplotypes\tretention_fraction\tcallable_reference_fraction\n")
        for left,right,n in [(9,15,99),(19,25,90)]:
            fp.write(f"chr1\t{left}\t{right}\tERV1\t50\t50\t25\t50\t25\t100\t{n}\t{n/100}\t1\n")
    for co in ("gnomad","allofus"):
        p=root/"3.allele3_scan"/co
        (p/"shards").mkdir(parents=True)
        (p/"metadata").mkdir()
        (p/"metadata/manifest.json").write_text(json.dumps(dict(status="complete",build="GRCh38",target=co,
            populations=["ALL"],shards=[dict(chrom="chr1",file="chr1.tsv.gz")])))
        with gzip.open(p/"shards/chr1.tsv.gz","wt") as f:
            f.write("chrom\tpos\tpopulation\tref\talts\talt_acs\talt_ans\talt_afs\tflags\n")
            for i in (9,10,11,12,15,16,20,21,22,25,26,30,31,32,36,37,39):
                v=[("C",300)]
                if i%2 or i in (10,20):v.append(("G",100))
                if i==25:v.append(("T",50))
                if i==39:v.append(("T",100))
                if co=="allofus":v.reverse()
                vals=[",".join(str(r[k]) for r in v) for k in (0,1)]
                vals+=[",".join(["1000"]*len(v)),",".join(str(r[1]/1000) for r in v)]
                for pop in ("ALL","EUR" if co=="allofus" else "NFE"):
                    f.write(f"chr1\t{i}\t{pop}\tA\t"+"\t".join(vals)+"\t.\n")
    (root/"atlas").mkdir()
    with gzip.open(root/"atlas/chr1.vcf.bgz","wt") as f:
        f.write("##fileformat=VCFv4.2\n##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for i in range(1,51):
            anchor=2.9 if i%3 else 1.1
            f.write(f"chr1\t{i}\t.\tA\tT,G,C\t.\tPASS\tAG_AVI_PHRED=1,3,{anchor};AG_AVI_RAW=0.1,0.3,0.2;AG_SPLICE=.,0,0\n")
    (root/"sites.tsv").write_text("chrom\tpos\nchr1\t15\nchr1\t51\n")
    (root/"schema.tsv").write_text("feature_id\tmodality\tscale\tactive_threshold\tprovenance\nF1\tRNA\t1\t1\ttrack1\n")
    with (root/"signed.tsv").open("w") as f:
        f.write("chrom\tpos\tref\tallele\tfeature_id\tvalue\tsemantics\tbackground_id\tmodel_version\n")
        for pos in (10,25):
            for b,v in zip("CGT",[1,.8,-1]):
                f.write(f"chr1\t{pos}\tA\t{b}\tF1\t{v}\tsigned_delta_to_ref\tctx\tmodel1\n")
    with gzip.open(root/"uk10k.tab.gz","wt") as f:
        f.write("chrom\tpos\trsid\tAA\tDA\tDAF\tSDS\n2\t136608646\trs4988235\tG\tA\t0.5\t8.5\n6\t32500000\trs1\tG\tC\t0.3\t-6\n")


class TestThree(unittest.TestCase):
    def test_scripts(self):
        with tempfile.TemporaryDirectory() as td:
            t=Path(td)
            fake(t)
            def run(script,action,*args):
                env=dict(os.environ,ALLELE_PYTHON=sys.executable,ALLELE_ATLAS_DIR=str(t/"atlas"),
                         ALLELE_ANNOTATION_ROOT=str(t),ALLELE_ANALYSIS_ROOT=str(t),ANALYSIS_ROOT=str(t),ALLELE_ERV_JOINED=str(t/"absent"),
                         ALLELE_ARCHAIC_CACHE=str(t/"absent"),ALLELE_IBDMIX_ROOT=str(t/"absent"),
                         ALLELE_REPEAT_MASK_BED=str(t/"absent"),ALLELE_LOW_MAPPABILITY_BED=str(t/"absent"))
                subprocess.run(["bash", ENTRY/script,action,"--submit","local",*args],env=env,check=True)
            run("2.herv_scan.sh","stability","--chr","1")
            run("3.allele3_scan.sh","catalogues","--chr","1")
            run("4.avi_scan.sh","scores","--chr","1","--targets",t/"sites.tsv")
            avi=pd.read_table(t/"4.avi_scan/target_scores/AVI_exact.tsv")
            assert len(avi)==3 and avi.loc[avi.alt=="C","PHRED"].iloc[0]==1.1
            run("allele3.sh","run","--ancient","off","--chr","1","--profiles",t/"signed.tsv","--feature-schema",t/"schema.tsv")
            d=t/"main/three/subsets/chr1/results"
            h=pd.read_table(d/"H3_regions.tsv")
            assert set(h.comparison)>={"ERV1_vs_outside","reduced_vs_high_retention"}
            z=pd.read_table(d/"H2_signed_sites.tsv")
            assert len(z)==3 and z.loc[z["rank"]==3,"closer_to_ALT1"].iloc[0]<0
            v=pd.read_table(d.parent/"cache/chr1/opportunity.tsv")
            assert 39 not in set(v.pos) and (v.ALT1=="C").all() and (v.ALT2=="G").all()
            assert v.loc[v.pos==25,"other_role"].iloc[0]=="ALT3"
            assert (pd.read_table(d/"H2_chromosomes.tsv").measure!="SPLICE_abs").all() or (
                pd.read_table(d/"H2_chromosomes.tsv").query("measure=='SPLICE_abs'").n==0).all()
            run("allele3.paper.sh","run","--results",d,"--out",t/"partial")
            run("0.replicate.sh","sds","--sds-file",t/"uk10k.tab.gz")
            assert pd.read_table(t/"0.replicate/sds/Summary.tsv").top_region[0]=="LCT"

    def test_fixed_periods(self):
        from unittest.mock import patch
        from contextlib import nullcontext
        from types import SimpleNamespace
        import history as hist, allele_measurement as am, three_results as reports
        ages=np.repeat([9200,6100,3100,900,0],100)
        people=[dict(region="N" if i%4<2 else "S",formal=True,
                     data_types="shotgun" if i%2==0 else "capture") for i in range(500)]
        controls=np.tile(np.arange(100)<10,5).astype("int8")
        later=np.concatenate([np.arange(100)<i for i in [15,20,8,5,16]]).astype("int8")
        class Reader:
            def get_raw_sample_ct(self):return 500
            def get_variant_ct(self):return 2
            def read(self,index,out,allele_idx):
                assert allele_idx==1
                out[:]=[controls,later][index]
        common=dict(chrom="chr1",ref="C",base="A",tri="GCG",AF=.1,peer_AF=.11,NFE_AF=.10,
                    EUR_AF=.12,k=2,PHRED=1.,erv="ERV1",kg=0,ygb=-1)
        x=pd.DataFrame([dict(common,pos=100+j,idx=j,rank=j+1,peer_rank=j+1,
                             NFE_rank=j+1,EUR_rank=j+1) for j in range(2)])
        with tempfile.TemporaryDirectory() as td,patch.object(hist,"sample_data",return_value=(
                  "fake",people,ages,ages>0,ages==0)),patch.object(am,"panel_pvar",return_value=None),\
                  patch.object(am,"open_pgen_with_pvar",return_value=nullcontext(Reader())):
            dest=Path(td)
            hist.history(SimpleNamespace(three=True),x,dest,{})
            d=pd.read_table(dest/"AncientLaterBases.tsv.gz")
            m=pd.read_table(dest/"AncientMatched.tsv")
            z=reports.ancient(d,m,dest)
            reports.shape(z,dest,"fixture")
            reports.finalize(dest,"chromosome_scans",{})
            assert d.return_modern_1pp[0]==1 and d.return_NFE_EUR_1pp[0]==1
            assert d.dip_fixed_1pp[0]==0 and d.joint_ancient[0]==1
            assert d.recent_pct[0]==2.5 and d.modern_pct[0]==8
            assert len(pd.read_table(dest/"H1_priorities.tsv"))==1
            assert pd.read_table(dest/"Main_Results.tsv").p.isna().all()

    def test_missing_is_not_absence(self):
        import three_results as reports
        c=dict(chrom="chr1",ref="C",base="A",rank=2,k=2,pos=5)
        for k in reports.AGES:
            c.update({k+"_called":100,k+"_carriers":6})
        for k in reports.AGES[:2]:
            c.update({k+"_regions":2,k+"_capture_carriers":3,k+"_shotgun_carriers":3,
                      k+"_support":1,k+"_two_sources":1})
        c["oldest_support"]=np.nan
        z=reports.validate_sites(pd.DataFrame([c]))
        assert z.joint.isna().all()
        c["early_carriers"]=101
        with self.assertRaises(ValueError):reports.validate_sites(pd.DataFrame([c]))

    def test_counts(self):
        import replicate as r
        r.np=np
        with self.assertRaises(ValueError):r.check_counts(pd.DataFrame(dict(n=[3],AC=[7])))
        x=r.check_counts(pd.DataFrame(dict(n=[0,10],AC=[0,4])))
        assert np.isnan(x.local_pct.iloc[0]) and x.local_pct.iloc[1]==20


if __name__=="__main__":unittest.main()
