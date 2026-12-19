"""Define LD-based PLACO loci from this run, using the GRCh37 EUR LD reference."""
import os
import subprocess
import tempfile
from pathlib import Path

import re
import pandas as pd


def run():
    out = Path(os.environ["FLT_NATIVE"])
    out.mkdir(parents=True, exist_ok=True)
    panel = os.environ["FLT_MR_LD_PREFIX"]
    hits = pd.read_csv(Path(os.environ["FLT_PLACO_DIR"])/(os.environ["FLT_PLACO_PREFIX"]+"_hits.tsv"),
                       sep="\t", usecols=["SNP","CHR1","POS1","P_PLACO"])
    hits = hits.loc[hits.P_PLACO.lt(1e-5)].rename(columns={"P_PLACO":"P"})
    if hits.empty:
        raise ValueError("No PLACO candidates at P < 1e-5; the focal locus analyses are unestimable")
    if hits.SNP.duplicated().any():
        raise ValueError("Duplicate PLACO SNPs")
    with tempfile.TemporaryDirectory(dir=os.environ["FLT_TMP"]) as tmp:
        wd = Path(tmp)
        def plink(*args):
            subprocess.run([os.environ["FLT_PLINK"],"--bfile",panel,"--maf","0.01","--allow-no-sex",
                            "--threads",os.environ.get("WORKFLOW_CORES","1"),*map(str,args)],cwd=wd,check=True)
        def clump(frame, threshold, label):
            source = wd/(label+".tsv")
            frame[["SNP","P"]].to_csv(source,sep="\t",index=False)
            prefix = wd/label
            plink("--clump",source,"--clump-p1","1e-5","--clump-p2","1e-5","--clump-r2",threshold,
                  "--clump-kb","1000","--out",prefix)
            if not Path(str(prefix)+".clumped").exists():
                return pd.DataFrame(columns=["SNP","CHR","BP","P"])
            return pd.read_csv(str(prefix)+".clumped",sep=r"\s+")[["SNP","CHR","BP"]].merge(
                frame[["SNP","P"]],validate="one_to_one")
        independent = clump(hits,"0.6","independent")
        if independent.empty:
            (out/"no-reference-leads.txt").write_text("No PLACO candidates retained by the EUR clump.\n")
            return
        leads = clump(independent,"0.1","leads")
        independent.SNP.to_csv(wd/"ids",index=False,header=False)
        plink("--r2","--ld-snp-list",wd/"ids","--ld-window","999999","--ld-window-kb","1000",
              "--ld-window-r2","0.6","--out",wd/"proxy")
        pairs = pd.read_csv(wd/"proxy.ld",sep=r"\s+")
        proxies = pairs.rename(columns={"SNP_A":"anchor","SNP_B":"SNP","BP_B":"BP","CHR_B":"CHR"})[
            ["anchor","SNP","CHR","BP","R2"]]
        self_rows = independent.assign(anchor=independent.SNP,R2=1)[proxies.columns]
        proxies = pd.concat([proxies,self_rows],ignore_index=True).drop_duplicates(["anchor","SNP"])
        # Exclude tested proxies with PLACO P > 0.05; allow untested reference proxies.
        keep = set(proxies.SNP)
        observed = []
        full = Path(os.environ["FLT_PLACO_DIR"])/(os.environ["FLT_PLACO_PREFIX"]+"_all.tsv.gz")
        for chunk in pd.read_csv(full,sep="\t",usecols=["SNP","P_PLACO"],chunksize=400000):
            observed.append(chunk[chunk.SNP.isin(keep)])
        proxies = proxies.merge(pd.concat(observed),how="left",on="SNP",validate="many_to_one")
        proxies = proxies[proxies.P_PLACO.isna() | proxies.P_PLACO.le(.05)].copy()
        second = pd.read_csv(wd/"leads.clumped",sep=r"\s+",keep_default_na=False)
        owner = {r.SNP:r.SNP for r in second.itertuples()}
        for r in second.itertuples():
            for token in str(r.SP2).split(","):
                snp = re.sub(r"\(\d+\)$","",token)
                if snp not in ("","NONE"):
                    owner[snp] = r.SNP
        if set(independent.SNP)!=set(owner):
            raise ValueError("Incomplete second-stage LD membership")
        proxies["lead"] = proxies.anchor.map(owner)
        bounds = proxies.groupby(["CHR","lead"]).BP.agg(["min","max"]).reset_index().sort_values(["CHR","min","max"])
        loc, right, chrom = 0, 0, None
        membership = {}
        for r in bounds.itertuples():
            if r.CHR!=chrom or r.min-right>=250000:
                loc += 1
                right = r.max
            right, chrom = max(right,r.max), r.CHR
            membership[r.lead] = loc
        proxies["GenomicLocus"] = proxies.lead.map(membership)
        proxies.sort_values(["GenomicLocus","anchor","BP"]).to_csv(out/"candidate-variants.tsv.gz",index=False,sep="\t")
        for frame, filename in ((independent,"IndSigSNPs.txt"),(leads,"leadSNPs.txt")):
            frame["GenomicLocus"] = frame.SNP.map(owner).map(membership)
            frame["uniqID"] = frame.CHR.astype(str)+":"+frame.BP.astype(str)+":"+frame.SNP
            frame = frame.merge(hits[["SNP","CHR1","POS1"]],validate="one_to_one")
            if not (frame.CHR==frame.CHR1).all():
                raise ValueError("LD reference and PLACO chromosomes disagree")
            frame.rename(columns={"SNP":"rsID","CHR":"chr","BP":"pos","P":"p","POS1":"pos38"}).drop(
                columns="CHR1").to_csv(out/filename,index=False,sep="\t")
        intervals = proxies.groupby("GenomicLocus").BP.agg(start="min",end="max").reset_index()
        top = leads.sort_values(["P","SNP"]).drop_duplicates("GenomicLocus").rename(
            columns={"SNP":"rsID","CHR":"chr","BP":"pos","P":"p"})
        if set(intervals.GenomicLocus)!=set(top.GenomicLocus):
            raise ValueError("An LD region lacks a lead; inspect clumping and variant coverage")
        intervals.merge(top,validate="one_to_one").to_csv(out/"GenomicRiskLoci.txt",sep="\t",index=False)
    # Merge regions around the observed leads in the GWAS build.
    windows = [(int(r.CHR1),max(1,int(r.POS1)-500000),int(r.POS1)+500000,r.SNP)
               for r in leads[["SNP"]].merge(hits,on="SNP").itertuples()]
    merged = []
    for chrom,left,right,tag in sorted(windows):
        if merged and merged[-1][0]==chrom and left<=merged[-1][2]:
            last = merged[-1]
            last[2],last[3]=max(last[2],right),last[3]+","+tag
        else:
            merged.append([chrom,left,right,tag])
    pd.DataFrame(merged,columns=["chr","start","end","anchors"]).to_csv(out/"coloc-windows.tsv",sep="\t",index=False)
    print(f"{len(hits)} PLACO candidates; {len(independent)} independent SNPs, {len(leads)} leads, {len(intervals)} regions")


if __name__ == "__main__":
    run()
