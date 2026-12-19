"""Resolve one independent GWAS, then harmonize true per-allele PRS-CS posteriors."""
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd
from core2 import POPS, atomic_json, atomic_table
from genomics import text_input

def locate(directory, tag):
    folder = Path(directory)
    paths = [base/name for base in (folder, folder/tag/"gwas")
             for name in (f"{tag}.gz",f"{tag}.tsv.gz",f"{tag}.txt.gz",f"{tag}.tsv",f"{tag}.txt")]
    hits = [p.resolve() for p in paths if p.is_file()]
    if len(hits)>1:
        raise ValueError(f"Ambiguous input for {tag}: {hits}")
    return str(hits[0]) if hits else None

def discover_traits(directory):
    from trait_context import valid_trait
    directory=Path(directory)
    if not directory.is_dir():raise FileNotFoundError(directory)
    names=set()
    candidates=[p for p in directory.iterdir() if p.is_file()]
    candidates.extend(directory.glob("*/gwas/*"))
    for p in candidates:
        stem=p.name
        suffix=next((s for s in (".tsv.gz",".txt.gz",".gz",".tsv",".txt") if stem.endswith(s)),None)
        if not suffix:continue
        stem=stem[:-len(suffix)]
        tag,sep,pop=stem.rpartition(".")
        trait=tag if sep and pop in (*POPS,"AFA") else stem
        if valid_trait(trait):
            names.add(trait)
    return sorted(names)

def header(path):
    with text_input(path) as f:
        for line in f:
            if line.strip() and not line.startswith("##"):
                return line.strip().split(",") if "," in line and len(line.split()) == 1 else line.strip().split()
    raise ValueError(f"Empty discovery input: {path}")

def classify(path):
    from infer import header_aliases
    try:
        header_aliases(header(path))
    except ValueError as exc:
        raise ValueError(f"{path}: expected raw GWAS summary statistics. {exc}") from exc
    return "summary"


def weight_source(cfg, root, trait):
    from driver2 import read_manifest_weights
    source = cfg["discovery"]
    models = read_manifest_weights(root, trait, cfg["chromosomes"])
    model = models.loc[models.score_name.eq(source["score_name"])].iloc[0]
    return model.phi, model

def single_reference(cfg, out, t):
    """Use one native panel, or adapt only its column of the shared HM3 panel."""
    s=cfg["discovery"];pop=s["population"]
    base=Path(cfg["single_gwas"].get("ld_ref") or cfg["inputs"]["ld_ref"])
    for kind in ("1kg","ygbb"):
        h5=f"ldblk_{kind}_chr{{}}.hdf5"
        for panel in (base,base/f"ldblk_{kind}_{pop.lower()}",base/f"ldblk_{kind}_{pop}"):
            if not all((panel/h5.format(c)).is_file() for c in cfg["chromosomes"]):continue
            target=out/f"ldblk_{kind}_{pop.lower()}"
            target.mkdir(exist_ok=True,parents=True)
            native=panel/f"snpinfo_{kind}_hm3"
            if native.exists():
                r=pd.read_csv(native,sep=r"\s+")
            else:
                r=pd.read_csv(base/f"snpinfo_mult_{kind}_hm3",sep=r"\s+")
                r=r[r["FRQ_"+pop].between(0,1,inclusive="neither")].copy()
                flip=r["FLP_"+pop].eq(-1)
                if not r["FLP_"+pop].isin([-1,1]).all():raise ValueError("Invalid native LD orientation")
                r["MAF"]=np.where(flip,1-r["FRQ_"+pop],r["FRQ_"+pop])
                r["A1"],r["A2"]=np.where(flip,r.A2,r.A1),np.where(flip,r.A1,r.A2)
            r=r[r.CHR.isin(cfg["chromosomes"])].copy()
            r["SNP"]=r.SNP.str.lower()
            atomic_table(r[["CHR","SNP","BP","A1","A2","MAF"]],target/f"snpinfo_{kind}_hm3")
            for c in cfg["chromosomes"]:
                link=target/h5.format(c);src=(panel/link.name).resolve()
                if link.is_symlink() and link.resolve()!=src:link.unlink()
                if not link.exists():link.symlink_to(src)
            return r.assign(**{"FRQ_"+pop:r.MAF}),target
    raise ValueError(f"No complete {pop} PRS-CS LD reference in {base}")

def prepare_summary(cfg,out,t):
    from infer import build_target_reference,normalize_sumstats
    from inputs2 import sample_size
    s=cfg["discovery"];pop=s["population"]
    ref,panel=single_reference(cfg,out,t)
    maps=build_target_reference(ref,cfg["inputs"]["genotype_dir"],out,cfg["chromosomes"],cfg["inputs"].get("rsid_map"))
    _,audit=normalize_sumstats(dict(population=pop,files=[s["path"]]),ref,maps,out)
    overrides=cfg["inference"].get("n_gwas",{}).get(t,{})
    if s["bare"]:
        n=overrides.get("SINGLE",None if s["method"]=="csx" else overrides.get(pop))
    else:
        n=overrides.get(pop)
    if n is None:n,detail=sample_size(s["path"],t,set(ref.SNP),cfg["inference"].get("effective_n_columns",{}).get(t))
    else:detail={"rule":"explicit configuration"}
    if not np.isfinite(n) or n<2:raise ValueError("Invalid discovery sample size")
    atomic_json(dict(**s,n_gwas=int(round(n)),panel=str(panel.resolve()),n_resolution=detail,harmonization=audit),out/"source.json")

def infer_one(cfg,out,t,c):
    import json
    from infer import inference_command,export_posterior
    s=json.loads((out/"source.json").read_text());pop=s["population"]
    dest=out/"raw"/f"chr{c}";dest.mkdir(parents=True,exist_ok=True)
    opt=cfg["inference"]
    cmd=inference_command("cs",c,"auto",dest/"posterior",out/f"target/chr{c}",
         {pop:out/f"normalized/{pop}/chr{c}.tsv"},{pop:s["n_gwas"]},s["panel"],t,pop,opt["n_iter"],opt["n_burnin"],opt["thin"],opt["seed"]+c)
    subprocess.run(cmd,check=True)
    export_posterior(dest/f"posterior_pst_eff_a1_b0.5_phiauto_chr{c}.txt",pd.read_csv(out/f"target/chr{c}.tsv",sep="\t"),out/f"single.chr{c}.tsv")
