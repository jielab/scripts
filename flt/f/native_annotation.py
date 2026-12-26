"""Local SNP-to-gene mapping and MAGMA statistics for the current focal PLACO scan."""

# Native annotation
import os
import shutil
import sys
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

from phewas_reference import FDR, PAIR_SUFFIX, rsid_column


def eqtlgen_links(wanted, out):
    # The exact reference used for this run is recorded in design/reference-inputs.json.
    official = Path(os.environ["FLT_REFERENCE_CACHE"]) / FDR
    if not official.is_file():
        raise FileNotFoundError(f"Missing eQTLGen significance table: {official}")
    columns = ["SNP", "ensg"]
    if not wanted:
        return pd.DataFrame(columns=columns), "eQTLGen_FDR05", str(official.resolve()), .05, "no_candidate_variants"
    chunks = pd.read_csv(official, sep="\t", usecols=["SNP", "Gene", "FDR"], chunksize=300000)
    hits = []
    for z in chunks:
        z = z.loc[z.SNP.isin(wanted)]
        if z.empty:
            continue
        q = pd.to_numeric(z["FDR"], errors="raise")
        if not q.between(0, 1).all():
            raise ValueError(f"Invalid FDR in {official}")
        hits.append(z.loc[q.le(.05), ["SNP", "Gene"]].rename(columns={"Gene": "ensg"}))
    links = pd.concat(hits, ignore_index=True) if hits else pd.DataFrame(columns=columns)
    return links, "eQTLGen_FDR05", str(official.resolve()), .05, "complete"


def map_genes(genes,candidates,refs,out):
    # Preserve original GRCh37 extended MHC exclusion for functional annotation.
    variants = candidates[~(candidates.CHR.eq(6) & candidates.BP.between(25000000,34000000))]
    variants = variants[["SNP","CHR","BP","GenomicLocus"]].drop_duplicates()
    wanted = set(variants.SNP)
    position = []
    for chrom, g in genes.groupby("CHR"):
        var = variants[variants.CHR.eq(chrom)].sort_values("BP")
        bp = var.BP.to_numpy()
        for gene in g.itertuples():
            lo, hi = np.searchsorted(bp,[gene.START-10000,gene.END+10001])
            if lo<hi:
                position.append(var.iloc[lo:hi][["SNP","GenomicLocus"]].assign(ensg=gene.GENE,method="position"))
    links = position
    loci = variants[["SNP","GenomicLocus"]].drop_duplicates()
    def egenes(df,label):
        df = df.drop_duplicates().merge(loci,on="SNP")
        if len(df):
            df["ensg"] = df.ensg.str.split(".",regex=False).str[0]
            links.append(df.assign(method=label))
    eqtl, method, source, threshold, status = eqtlgen_links(wanted, out)
    egenes(eqtl, method)
    lookup = refs/"gtex-variants.tsv"
    first = pd.read_csv(lookup,sep="\t",nrows=0)
    rs_col = rsid_column(first.columns)
    matching=[]
    for z in pd.read_csv(lookup,sep="\t",usecols=["variant_id",rs_col],chunksize=300000):
        matching.append(z[z[rs_col].isin(wanted)])
    ids = pd.concat(matching).drop_duplicates().rename(columns={rs_col:"SNP"})
    ids = ids[~ids.variant_id.duplicated(keep=False)]
    for z in pd.read_csv(refs/("Whole_Blood"+PAIR_SUFFIX),sep="\t",usecols=["variant_id","gene_id"],chunksize=300000):
        m = z.merge(ids,on="variant_id")
        egenes(m[["SNP","gene_id"]].rename(columns={"gene_id":"ensg"}),"GTEx_v8/Whole_Blood")
    z = pd.concat(links,ignore_index=True) if links else pd.DataFrame(columns=["SNP","GenomicLocus","ensg","method"])
    z = z[z.ensg.isin(genes.GENE)].drop_duplicates()
    pd.DataFrame([dict(source=source, method=method, threshold=threshold, status=status,
                       candidate_variants=len(wanted), mapped_links=int(z.method.eq(method).sum()))]).to_csv(
        out/"eqtlgen-mapping.tsv", sep="\t", index=False)
    z.to_csv(out/"mapping-links.tsv.gz",sep="\t",index=False)
    summary = []
    for gene,g in z.groupby("ensg"):
        qtl = g[g.method!="position"]
        summary.append([gene,":".join(map(str,sorted(set(g.GenomicLocus)))),g.loc[g.method=="position","SNP"].nunique(),
                        qtl.SNP.nunique(),";".join(sorted(set(qtl.method)))])
    table = pd.DataFrame(summary,columns=["ensg","GenomicLocus","posMapSNPs","eqtlMapSNPs","eqtlMapts"])
    table.merge(genes.rename(columns={"GENE":"ensg","SYMBOL":"symbol"}),on="ensg").to_csv(out/"genes.txt",sep="\t",index=False)


def pathway_sets(genes,refs,dest):
    ids = genes.groupby("SYMBOL").GENE.apply(set).to_dict()
    names = set()
    with dest.open("w") as out:
        for file in ("curated.gmt","ontology.gmt"):
            for line in (refs/file).read_text().splitlines():
                name, _, *symbols = line.split("\t")
                mapped = sorted({g for s in symbols for g in ids.get(s,())})
                if len(mapped)>=3 and name not in names:
                    out.write("\t".join([name,*mapped])+"\n")
                    names.add(name)
    if not names:
        raise ValueError("No gene sets matched the annotation")


def analyze(genes,refs,out):
    panel = os.environ["FLT_MR_LD_PREFIX"]
    exe = shutil.which(os.environ.get("FLT_MAGMA","magma")) or str(refs/"magma")
    native = Path(os.environ["FLT_PLACO_DIR"])/(os.environ["FLT_PLACO_PREFIX"]+"_all.tsv.gz")
    work = out/"magma"
    work.mkdir(exist_ok=True)
    pvals = work/"placo.pval"
    # Use the same rsID / SNP-location adapter as scripts/gwas/format.sh magma.
    # Match variant IDs to the LD panel before assigning GRCh37 coordinates.
    bim = pd.read_csv(panel+".bim",sep=r"\s+",header=None,usecols=[0,1,3,4,5],
                      names=["CHR","SNP","BP","EA_ref","NEA_ref"])
    bim = bim[bim.SNP.str.fullmatch(r"rs\d+",na=False) & ~bim.SNP.duplicated(keep=False)].set_index("SNP")
    rows = work/"placo.rows"
    with rows.open("w") as dest:
        for z in pd.read_csv(native,sep="\t",usecols=["SNP","N1","N2","P_PLACO","CHR1","EA","NEA"],chunksize=350000):
            z=z.join(bim,on="SNP",how="inner")
            sample=np.minimum(z.N1,z.N2)
            allele=z.EA+z.NEA
            ref=z.EA_ref+z.NEA_ref
            comp=ref.str.translate(str.maketrans("ACGT","TGCA"))
            compatible=(allele==ref)|(allele==ref.str[::-1])|(allele==comp)|(allele==comp.str[::-1])
            keep=sample.ge(50) & z.P_PLACO.between(0,1) & z.CHR.eq(z.CHR1) & compatible
            frame=z.loc[keep,["SNP","P_PLACO","CHR","BP","EA_ref","NEA_ref"]].copy()
            frame["P_PLACO"]=frame.P_PLACO.clip(lower=1e-300)
            frame.insert(2,"N",sample[keep].astype(int))
            frame.to_csv(dest,index=False,sep="\t",header=False)
    if not rows.stat().st_size:
        raise ValueError("No PLACO SNPs with positive N and compatible alleles in the EUR LD reference")
    tool=Path(__file__).resolve().parents[2]/"gwas/f/format.py"
    subprocess.run([sys.executable,str(tool),"magma-ids","--rows",str(rows),"--output",str(work/"p.raw"),
                    "--snploc",str(work/"snps.loc"),"--audit",str(work/"variant-audit.tsv"),
                    "--bim",panel+".bim","--dbsnp",panel+".bim","--cache",str(work/"ids-cache")],check=True)
    with pvals.open("wb") as dest,(work/"p.raw").open("rb") as src:
        dest.write(b"SNP\tP\tN\n")
        shutil.copyfileobj(src,dest)
    rows.unlink()
    (work/"p.raw").unlink()
    genes.to_csv(work/"genes.loc",sep="\t",index=False,header=False)
    def magma(*args):
        subprocess.run([exe,*map(str,args)],cwd=work,check=True)
    magma("--annotate","--snp-loc","snps.loc","--gene-loc","genes.loc","--out","scan")
    magma("--bfile",panel,"--pval","placo.pval","ncol=N","--gene-annot","scan.genes.annot","--out","scan")
    stats = pd.read_csv(work/"scan.genes.out",sep=r"\s+")
    stats.drop(columns=["SYMBOL"],errors="ignore").merge(genes[["GENE","SYMBOL"]],on="GENE",validate="one_to_one").to_csv(out/"magma.genes.out",sep="\t",index=False)
    pathway_sets(genes,refs,work/"sets.txt")
    magma("--gene-results","scan.genes.raw","--set-annot","sets.txt","--out","sets")
    shutil.copy2(work/"sets.gsa.out",out/"magma.gsa.out")
    for tissue, file in (("specific","magma_exp_gtex_v8_ts_avg_log2TPM.gsa.out"),
                         ("general","magma_exp_gtex_v8_ts_general_avg_log2TPM.gsa.out")):
        magma("--gene-results","scan.genes.raw","--gene-covar",refs/(tissue+".tsv"),
              "--model","condition=Average","direction-covar=greater","--out",tissue)
        shutil.copy2(work/(tissue+".gsa.out"),out/file)
    (work/"methods.txt").write_text("SNP-wise mean MAGMA; GRCh37 EUR, 0 kb gene window, N=min(N1,N2) per SNP. "
       "The composite PLACO test has no unique participant denominator. Gene-level results are exploratory. "
       "Expression properties condition on average expression across tissues.\n")


def main():
    refs = Path(os.environ["FLT_REFERENCE_CACHE"])
    out = Path(os.environ["FLT_NATIVE"])
    genes = pd.read_csv(refs/"genes.tsv",sep="\t")
    candidates = pd.read_csv(out/"candidate-variants.tsv.gz",sep="\t")
    map_genes(genes,candidates,refs,out)
    analyze(genes,refs,out)


# Define LD-based PLACO loci from this run, using the GRCh37 EUR LD reference.
import tempfile

import re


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
    import sys
    if sys.argv[1:2] == ["native-loci"]:
        del sys.argv[1]
        run()
    else:
        main()
