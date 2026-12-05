"""Local SNP-to-gene mapping and MAGMA statistics for the current focal PLACO scan."""
import os
import shutil
import sys
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from reference_inputs import official_eqtlgen


def eqtlgen_links(wanted, out):
    official = official_eqtlgen(os.environ["FLT_RESOURCE_DIR"], os.getenv("FLT_EQTLGEN_SIGNIFICANT", ""))
    columns = ["SNP", "ensg"]
    if official:
        chunks = pd.read_csv(official, sep="\t", usecols=["SNP", "Gene", "FDR"], chunksize=300000)
        links = pd.concat([z.loc[z.SNP.isin(wanted) & z.FDR.le(.05), ["SNP", "Gene"]]
                           for z in chunks], ignore_index=True).rename(columns={"Gene": "ensg"})
        return links, "eQTLGen_FDR05", str(official), .05, "complete"

    prefix = os.environ["FLT_EQTLGEN"]
    if "eQTLGen" not in os.environ.get("FLT_SMR_TISSUES", "").split() or not shutil.which(os.environ["FLT_SMR"]):
        return pd.DataFrame(columns=columns), "eQTLGen_BESD_P", prefix, 5e-8, "source_unavailable"
    if not wanted:
        return pd.DataFrame(columns=columns), "eQTLGen_BESD_P", prefix, 5e-8, "no_candidate_variants"
    # SMR stops when --extract-snp has no matches. Check the local variant IDs first.
    ids = set()
    with Path(prefix + ".esi").open() as source:
        for row in source:
            fields = row.split()
            if len(fields) > 1 and fields[1] in wanted:
                ids.add(fields[1])
    if not ids:
        return pd.DataFrame(columns=columns), "eQTLGen_BESD_P", prefix, 5e-8, "no_reference_variants"
    with tempfile.TemporaryDirectory(dir=os.environ["FLT_TMP"]) as tmp:
        snps = Path(tmp)/"variants.txt"
        snps.write_text("\n".join(sorted(ids)) + "\n")
        query = Path(tmp)/"result"
        with (out/"eqtlgen-query.log").open("w") as log:
            subprocess.run([os.environ["FLT_SMR"], "--beqtl-summary", prefix, "--extract-snp", str(snps),
                            "--query", "5e-8", "--out", str(query)], stdout=log, stderr=subprocess.STDOUT, check=True)
        response = Path(str(query)+".txt")
        if not response.is_file():
            raise RuntimeError("SMR --query did not produce the eQTLGen association table; see eqtlgen-query.log")
        z = pd.read_csv(response, sep=r"\s+")
        fields = {key.lower(): key for key in z.columns}
        z = z.rename(columns={fields["snp"]: "SNP", fields["probe"]: "ensg", fields["p"]: "P"})
        links = z.loc[z.SNP.isin(ids) & z.P.le(5e-8), columns].copy()
    return links, "eQTLGen_BESD_P", prefix, 5e-8, "complete"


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
    lookup = refs/"gtex-variants.tsv.gz"
    first = pd.read_csv(lookup,sep="\t",nrows=0)
    rs_col, = [c for c in first if c.startswith("rs_id") or c=="rsID"]
    matching=[]
    for z in pd.read_csv(lookup,sep="\t",usecols=["variant_id",rs_col],chunksize=300000):
        matching.append(z[z[rs_col].isin(wanted)])
    ids = pd.concat(matching).drop_duplicates().rename(columns={rs_col:"SNP"})
    ids = ids[~ids.variant_id.duplicated(keep=False)]
    for z in pd.read_csv(refs/"blood-pairs.tsv.gz",sep="\t",usecols=["variant_id","gene_id"],chunksize=300000):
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


if __name__=="__main__":
    main()
