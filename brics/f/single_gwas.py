"""Resolve one independent GWAS, then harmonize true per-allele PRS-CS posteriors."""
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd
from core2 import POPS, atomic_json, atomic_table
from genomics import text_input

# Keep the four original Disco/BRICS channels separate from the supported LD panels.
LD_PANELS = (*POPS, "AMR")
LABELS = (*LD_PANELS, "HIS", "AFA")
SUFFIXES = (".tsv.gz", ".txt.gz", ".gz", ".tsv", ".txt")


def split_tag(tag):
    trait, dot, label = tag.rpartition(".")
    return (trait, label) if dot and label in LABELS else (tag, None)


def locate(directory, tag):
    """Both format.sh's one-directory-per-ID layout and grouped trait/gwas/."""
    root = Path(directory)
    trait, _ = split_tag(tag)
    bases = dict.fromkeys((root/trait/"gwas", root/tag/"gwas", root))
    hits = list(dict.fromkeys(p.resolve() for base in bases for ext in SUFFIXES
                             if (p := base/(tag+ext)).is_file()))
    if len(hits)>1:
        raise ValueError(f"Ambiguous input for {tag}: {hits}")
    return str(hits[0]) if hits else None


def discover_traits(directory):
    from core2 import valid_trait
    directory=Path(directory)
    if not directory.is_dir():raise FileNotFoundError(directory)
    names=set()
    from itertools import chain
    for p in chain(directory.iterdir(),directory.glob("*/gwas/*")):
        if not p.is_file():continue
        suffix=next((s for s in SUFFIXES if p.name.endswith(s)),None)
        if not suffix:continue
        stem=p.name[:-len(suffix)]
        trait,_=split_tag(stem)
        # Skip derivative statistics, COJO/PGS files and pooled suffixes (e.g. edu.MULTI).
        if "." in trait or not valid_trait(trait):continue
        if p.parent != directory and p.parent.parent.name not in (stem,trait):continue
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

def reference_paths(cfg, pop):
    base=Path(cfg["single_gwas"].get("ld_ref") or cfg["inputs"]["ld_ref"])
    for kind in ("1kg","ygbb"):
        h5=f"ldblk_{kind}_chr{{}}.hdf5"
        for panel in (base,base/f"ldblk_{kind}_{pop.lower()}",base/f"ldblk_{kind}_{pop}"):
            if panel.name.lower().startswith("ldblk_") and not panel.name.lower().endswith("_"+pop.lower()):continue
            if not all((panel/h5.format(c)).is_file() for c in cfg["chromosomes"]):continue
            if (panel/f"snpinfo_{kind}_hm3").is_file() or (base/f"snpinfo_mult_{kind}_hm3").is_file():
                return base,kind,panel,h5
    raise ValueError(f"No complete {pop} PRS-CS LD reference in {base}")


def single_reference(cfg, out, t):
    """Use one native panel, or adapt only its column of the shared HM3 panel."""
    pop=cfg["discovery"]["population"]
    base,kind,panel,h5=reference_paths(cfg,pop)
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
    return r.assign(**{"FRQ_"+pop:r.MAF}).rename(columns={"BP":"REF_BP37"}),target


def prepare_summary(cfg,out,t):
    from infer import build_target_reference,normalize_sumstats
    from infer import sample_size
    s=cfg["discovery"];pop=s["population"]
    ref,panel=single_reference(cfg,out,t)
    maps=build_target_reference(ref,cfg["inputs"]["genotype_dir"],out,cfg["chromosomes"],cfg["inputs"].get("rsid_map"))
    _,audit=normalize_sumstats(dict(population=pop,files=[s["path"]]),ref,maps,out)
    overrides=cfg["inference"].get("n_gwas",{}).get(t,{})
    if s["bare"]:
        n=overrides.get("SINGLE",None if s["method"]=="csx" else overrides.get(pop))
    else:
        n=overrides.get(s["labels"][pop],overrides.get(pop,overrides.get("SINGLE")))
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
