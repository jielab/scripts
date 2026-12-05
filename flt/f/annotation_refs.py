"""Build analysis reference tables offline from user-supplied raw inputs."""
import gzip
import fcntl
import hashlib
import json
import os
import re
import shutil
import tarfile
import tempfile
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

from extract_education_leads import extract


from reference_inputs import raw_files


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(8<<20),b""):
            h.update(block)
    return h.hexdigest()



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
    with gzip.open(gct,"rt") as f:
        next(f); next(f)
        ids = next(f).rstrip("\n").split("\t")[2:]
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
    sources = raw_files(os.environ["FLT_RESOURCE_DIR"], os.environ["FLT_REFERENCE_FILES"].split())
    if not sources:
        return
    missing = [str(p) for p in sources.values() if not p.is_file() or not p.stat().st_size]
    if missing:
        raise FileNotFoundError("Missing raw references:\n" + "\n".join(missing))
    folder = Path(os.environ["FLT_REFERENCE_CACHE"])
    folder.mkdir(parents=True, exist_ok=True)
    params = folder/"resources.json"
    prior = json.loads(params.read_text()) if params.exists() else {}
    manifest = dict(prior)
    manifest.pop("eqtlgen-significant.tsv.gz", None)
    for name, path in sources.items():
        path = path.resolve()
        stat = path.stat()
        cached = prior.get(name, {})
        unchanged = (cached.get("path"), cached.get("size"), cached.get("mtime_ns")) == (str(path), stat.st_size, stat.st_mtime_ns)
        manifest[name] = dict(path=str(path), size=stat.st_size, mtime_ns=stat.st_mtime_ns,
                             sha256=cached["sha256"] if unchanged else digest(path))
        # Raw inputs remain in files/flt. Only derived tables live in the cache.
        link = folder/name
        pending = folder/(name + ".link")
        pending.unlink(missing_ok=True)
        pending.symlink_to(path)
        pending.replace(link)
    if "ea2.xlsx" in sources and manifest["ea2.xlsx"]["sha256"]!="409427a61f1ff0bc61520621b504d5307279d2c77a97c19ee71ad991d328e87f":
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
        if need(["specific.tsv","general.tsv"],["tpm.gct.gz","sample-attributes.tsv"]):
            tissues(folder/"tpm.gct.gz",folder/"sample-attributes.tsv",tmp)
        if need(["blood-pairs.tsv.gz"],["gtex-cis.tar"]):
            with tarfile.open(folder/"gtex-cis.tar","r:") as arch:
                members = [m for m in arch if Path(m.name).name=="Whole_Blood.v8.signif_variant_gene_pairs.txt.gz"]
                if len(members)!=1:
                    raise ValueError("Whole blood significant variant–gene pairs missing from GTEx v8")
                with arch.extractfile(members[0]) as src, (tmp/"blood-pairs.tsv.gz").open("wb") as dest:
                    shutil.copyfileobj(src,dest)
        if need(["catalog.tsv"],["catalog.zip"]):
            with zipfile.ZipFile(folder/"catalog.zip") as archive:
                members=[n for n in archive.namelist() if n.endswith((".tsv",".txt")) and "__MACOSX" not in n]
                if len(members)!=1:
                    raise ValueError("Ambiguous GWAS Catalog association table")
                with archive.open(members[0]) as src,(tmp/"catalog.tsv").open("wb") as dst:
                    shutil.copyfileobj(src,dst)
        for path in tmp.iterdir():
            path.replace(folder/path.name)
        target = tmp/"resources.json"
        target.write_text(json.dumps(manifest,indent=2)+"\n")
        target.replace(params)


if __name__=="__main__":
    cache = Path(os.environ["FLT_REFERENCE_CACHE"])
    cache.mkdir(parents=True, exist_ok=True)
    with (cache/"prepare.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        prepare()
