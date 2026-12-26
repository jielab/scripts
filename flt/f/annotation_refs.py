"""Build analysis reference tables offline from user-supplied raw inputs."""

# Reconstruct the independent education instruments from Okbay 2016 supplementary data.
import argparse
import csv
import math
from statistics import NormalDist

from openpyxl import load_workbook


def extract(source, destination):
    wb = load_workbook(source, read_only=True, data_only=True)
    def variants(sheet):
        return {r[0]: r for r in wb[sheet].values if str(r[0]).startswith("rs")}
    pooled = variants("1.11 EduYears SNPs")
    replication_table = variants("1.15 Out-of-Sample Repl.")
    if not pooled:
        raise ValueError("No pooled-sex discovery variants in the specified study table")
    with open(destination, "w", newline="") as dest:
        w = csv.writer(dest, delimiter="\t", lineterminator="\n")
        w.writerow(["SNP","CHR","POS_b37","EA","EAF","BETA","SE","P","SE_source"])
        for snp, row in pooled.items():
            beta, p = row[5:7]
            if snp in replication_table:
                disc = replication_table[snp]
                # Alleles can differ between tables. SE is sign-invariant.
                if not math.isclose(abs(beta), abs(disc[5]), abs_tol=1e-7):
                    raise ValueError(f"Inconsistent discovery effect: {snp}")
                se, how = disc[6], "Table 1.15 discovery column"
            else:
                se, how = abs(beta) / -NormalDist().inv_cdf(p/2), "Table 1.11 absolute beta / two-sided normal Z"
            w.writerow([snp,*row[1:6],se,p,how])
    wb.close()


# Annotation refs
import gzip
import fcntl
import json
import os
import re
import shutil
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from phewas_reference import EA2_SHA256, digest, raw_files
from phewas_reference import CATALOG, INDEX, build_catalog


def genes(gtf,out):
    records = []
    with gzip.open(gtf,"rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            chrom,_,feature,start,end,_,strand,_,attributes = line.rstrip().split("\t")
            a = dict(re.findall(r'(\w+) "([^"]+)"',attributes))
            if feature=="gene" and a.get("gene_type")=="protein_coding" and chrom.removeprefix("chr").isdigit():
                records.append((a["gene_id"].split(".")[0],chrom.removeprefix("chr"),start,end,strand,a["gene_name"]))
    z = pd.DataFrame(records,columns=["GENE","CHR","START","END","STRAND","SYMBOL"])
    z = z.drop_duplicates("GENE",keep=False)
    if z.empty:
        raise ValueError("No protein-coding genes in GENCODE v36lift37")
    z.to_csv(out,sep="\t",index=False)


def tissues(gct,metadata,out):
    samples = pd.read_csv(metadata,sep="\t",usecols=["SAMPID","SMTS","SMTSD"]).set_index("SAMPID")
    with open(gct, "rt", encoding="utf-8-sig") as f:
        next(f); next(f)
        ids = next(f).rstrip("\r\n").split("\t")[2:]
        labels = samples.loc[ids]
        with (out/"specific.tsv").open("w") as a, (out/"general.tsv").open("w") as b:
            groups = []
            for name,expected,dest in (("SMTSD",54,a),("SMTS",30,b)):
                labels1 = labels[name].astype(str).str.replace(r"[^A-Za-z0-9]+","_",regex=True).str.strip("_")
                keys = sorted(set(labels1))
                if len(keys)!=expected:
                    raise ValueError(f"GTEx v8 {name}: expected {expected} tissue groups, got {keys}")
                dest.write("GENE\t"+"\t".join(keys)+"\tAverage\n")
                group = pd.Categorical(labels1,categories=keys).codes.astype(int)
                groups.append((group,np.bincount(group),dest))
            for line in f:
                gene, _, values = line.rstrip().split("\t",2)
                vals = np.fromstring(values,sep="\t")
                if len(vals)!=len(ids) or not np.isfinite(vals).all() or (vals<0).any():
                    raise ValueError(f"Invalid GTEx expression for {gene}")
                for group,counts,dest in groups:
                    expr = np.log2(1+np.bincount(group,weights=vals)/counts)
                    dest.write(gene.split(".")[0]+"\t"+"\t".join(f"{x:.7g}" for x in [*expr,expr.mean()])+"\n")


def prepare():
    sources = raw_files(os.environ)
    if not sources:
        return
    missing = [str(p) for p in sources.values() if not p.is_file() or not p.stat().st_size]
    if missing:
        raise FileNotFoundError("Missing raw references:\n" + "\n".join(missing))
    folder = Path(os.environ["FLT_REFERENCE_CACHE"])
    folder.mkdir(parents=True, exist_ok=True)
    params = folder/"resources.json"
    prior = json.loads(params.read_text()) if params.exists() else {}
    manifest = {}
    for name, path in sources.items():
        path = path.resolve()
        stat = path.stat()
        cached = prior.get(name, {})
        unchanged = (cached.get("path"), cached.get("size"), cached.get("mtime_ns")) == (str(path), stat.st_size, stat.st_mtime_ns)
        manifest[name] = dict(path=str(path), size=stat.st_size, mtime_ns=stat.st_mtime_ns,
                             sha256=cached["sha256"] if unchanged else digest(path))
        # Raw inputs remain under files/eqtl and files/flt. Only derived tables live in the cache.
        link = folder/name
        pending = folder/(name + ".link")
        pending.unlink(missing_ok=True)
        pending.symlink_to(path)
        pending.replace(link)
    if "ea2.xlsx" in sources and manifest["ea2.xlsx"]["sha256"]!=EA2_SHA256:
        raise ValueError("Unexpected Okbay 2016 publisher workbook")
    active = set(sources)
    # Construct derivatives in a temporary directory. Incomplete downloads or parses cannot publish them.
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        tmp = Path(tmp)
        def need(outputs,sources):
            if not all(n in active for n in sources): return False
            rebuild = (any(not (folder/n).is_file() or not (folder/n).stat().st_size for n in outputs)
                       or any(prior.get(n) != manifest[n] for n in sources))
            print(f"[{'BUILD' if rebuild else 'REUSE'}] references/{','.join(outputs)}", flush=True)
            return rebuild
        if need(["genes.tsv"],["gencode.gtf.gz"]):
            genes(folder/"gencode.gtf.gz",tmp/"genes.tsv")
        if need(["education-discovery-leads.tsv"],["ea2.xlsx"]):
            extract(folder/"ea2.xlsx",tmp/"education-discovery-leads.tsv")
        if need(["specific.tsv","general.tsv"],["tpm.gct","sample-attributes.tsv"]):
            tissues(folder/"tpm.gct",folder/"sample-attributes.tsv",tmp)
        if CATALOG in sources:
            summary = build_catalog(sources[CATALOG], tmp/INDEX)
            stat = sources[CATALOG].stat()
            if (stat.st_size, stat.st_mtime_ns) != (manifest[CATALOG]["size"], manifest[CATALOG]["mtime_ns"]):
                raise RuntimeError("GWAS Catalog changed during indexing")
            manifest[CATALOG]["index"] = summary
        for path in tmp.iterdir():
            path.replace(folder/path.name)
        target = tmp/"resources.json"
        target.write_text(json.dumps(manifest,indent=2)+"\n")
        target.replace(params)


if __name__ == "__main__":
    import sys
    if sys.argv[1:2] == ["extract-education-leads"]:
        del sys.argv[1]
        parser = argparse.ArgumentParser(description='Reconstruct the independent education instruments from Okbay 2016 supplementary data.\n\nUsage: python f/annotation_refs.py publisher.xlsx education-discovery-leads.tsv\n')
        parser.add_argument("source")
        parser.add_argument("destination")
        args = parser.parse_args()
        extract(args.source, args.destination)
    else:
        cache = Path(os.environ["FLT_REFERENCE_CACHE"])
        cache.mkdir(parents=True, exist_ok=True)
        with (cache/"prepare.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            prepare()
            if "edu" in os.getenv("FLT_GWAS_Y","").split(",") or not os.getenv("FLT_GWAS_Y"):
                from molecular_inputs import build
                build(os.environ)
            if (cache/"resources.json").is_file():
                shutil.copy2(cache/"resources.json",Path(os.environ["FLT_OUT"])/"design/reference-inputs.json")
