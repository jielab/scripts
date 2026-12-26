"""Raw discovery panels and the shared, per-trait GRCh38 posterior catalog."""
import json
import os
from pathlib import Path
from core2 import POPS, stamp
from single_gwas import classify, locate, LD_PANELS, LABELS, split_tag


def weight_root(cfg, override=None):
    value = override or cfg["inputs"].get("weights_dir") or cfg["inputs"]["gwas_dir"]
    path = Path(value).expanduser()
    if not path.is_absolute():
        path = Path(os.environ.get("DIR_WORK", ".")) / path
    return path.resolve()


def preferred(cfg, trait, panels):
    chosen = cfg["single_gwas"].get("population_by_trait", {}).get(trait)
    default = cfg["single_gwas"]["population"]
    if chosen is not None and chosen not in panels:
        raise ValueError(f"{trait}: configured primary panel {chosen} unavailable in {list(panels)}")
    return chosen or (default if default in panels else next(p for p in LD_PANELS if p in panels))


def raw_source(cfg, trait, method):
    """Select disjoint labelled inputs for CSx. Never use a pooled file as an extra panel."""
    directory = cfg["inputs"]["gwas_dir"]
    if split_tag(trait)[1] or trait.rpartition(".")[2] in {"MULTI","ALL","DIV","META"}:
        raise ValueError(f"Use the base trait name, not {trait}")
    options = cfg["inference"]
    aliases = options.get("ld_panel_by_label", {"AFA":"AFR","HIS":"AMR"})
    channels, labels = {}, {}
    only = options.get("panels")
    if method != "cs":
        for label in LABELS:
            panel = aliases.get(label,label)
            if only and panel not in only:continue
            path = locate(directory, trait+"."+label)
            if not path:continue
            if panel not in LD_PANELS:
                raise ValueError(f"{trait}.{label}: configure inference.ld_panel_by_label or --panels")
            if panel in channels:
                raise ValueError(f"{trait}: {label} and {labels[panel]} both use {panel} LD. Select one source.")
            if any(os.path.samefile(p, path) for p in channels.values()):
                raise ValueError(f"{trait}: duplicate GWAS reused for two LD panels: {path}")
            channels[panel], labels[panel] = path, label
    if method=="auto":
        method="csx" if len(channels)>=2 else "cs"
    if method=="csx":
        if len(channels)<2:raise ValueError(f"{trait}: CSx requires at least two distinct ancestry files")
        for path in channels.values():classify(path)
        pop=preferred(cfg,trait,channels)
        return dict(method=method,population=pop,path=channels[pop],bare=False,separate_single=False,
                    channels=channels,labels=labels)
    bare=locate(directory,trait)
    if not bare:
        raise FileNotFoundError(f"{trait}: PRS-CS needs {directory}/{trait}/gwas/{trait}.gz. "
                                "A lone labelled GWAS is not substituted automatically.")
    classify(bare)
    pop=cfg["single_gwas"].get("population_by_trait",{}).get(trait,cfg["single_gwas"]["population"])
    if pop not in LD_PANELS:raise ValueError(f"{trait}: unsupported PRS-CS LD panel {pop}")
    return dict(method="cs",population=pop,path=bare,bare=True,separate_single=True,
                channels={},labels={pop:pop})


def check_score_names(manifest, source):
    """Validate the published names before selecting any subset of models."""
    prefixes = {"cs": "cs.", "cs_single": "cs.", "csx": "csx.", "csx_meta": "csx."}
    for family, name in manifest[["family", "score_name"]].itertuples(index=False, name=None):
        if family not in prefixes:
            raise ValueError(f"{source}: unsupported posterior family {family!r} for {name!r}. "
                             f"Accepted families: {', '.join(prefixes)}.")
        if not isinstance(name, str) or not name.startswith(prefixes[family]):
            raise ValueError(f"{source}: {family!r} requires a score_name beginning with "
                             f"{prefixes[family]!r}; found {name!r}.")


def saved_receipt(folder):
    """Read and verify the small index of an immutable BRICS generation."""
    try:
        receipt = json.loads((folder / "posterior.json").read_text())
        exports = receipt["exports"]
        names = {entry["name"] for entry in exports}
        if "manifest.tsv" not in names or len(names) != len(exports):
            return None
        for entry in exports:
            name = entry["name"]
            if Path(name).name != name:
                return None
            stat = (folder / name).stat()
            if (stat.st_size, stat.st_mtime_ns) != (entry["size"], entry["mtime_ns"]):
                return None
        return receipt
    except (OSError, KeyError, TypeError, ValueError):
        return None


def public_names(trait,source):
    return {p:f"{trait}.{label}.gz" for p,label in source["labels"].items()}


def write_scores(cfg,trait,dest,models):
    """Export one PLINK-compatible gzip per input panel, one header across autosomes."""
    import gzip
    import pandas as pd
    from core2 import atomic_table
    from infer import phi_key
    src=cfg["discovery"]
    family=src["method"]
    requested=cfg["benchmark"].get("input_phi", "auto") if family=="csx" else "auto"
    phi="auto" if requested is None or str(requested)=="auto" else phi_key(requested)
    selected=models.loc[models.family.eq(family) & models.phi.eq(phi)]
    if set(selected.population)!=set(src["labels"]) or selected.population.duplicated().any():
        raise ValueError(f"{trait}: no complete {family} set for benchmark.input_phi={phi}")
    names=public_names(trait,src)
    if family=="csx":
        sizes=pd.read_csv(dest.parent/"raw_gwas.tsv",sep="\t").set_index("population").to_dict("index")
    else:
        single=json.loads((dest.parent/"single/source.json").read_text())
        sizes={src["population"]:dict(n_gwas=single["n_gwas"],rule=single["n_resolution"]["rule"])}
    entries=[]
    for row in selected.itertuples(index=False):
        panel=row.population
        name=names[panel]
        header=None
        count=0
        temp=dest/(name+".partial")
        try:
            with gzip.open(temp,"wb",compresslevel=5) as output:
                for chrom,path in sorted(zip(cfg["chromosomes"],row.weight_files,strict=True)):
                    with path.open("rb") as data:
                        line=data.readline()
                        if header is None:
                            header=line
                            if header.split()[:4]!=[b"SNP",b"A1",b"A2",b"BETA"] or b"TARGET_ID" not in header.split():
                                raise ValueError(f"Unexpected posterior header in {path}")
                            output.write(header)
                        if line!=header:raise ValueError(f"Inconsistent chromosome header: {path}")
                        idx=header.split().index(b"CHR")
                        first=data.readline()
                        if not first or int(first.split(b"\t")[idx])!=chrom:
                            raise ValueError(f"Missing or wrong chromosome in {path}")
                        output.write(first)
                        count+=1
                        for block in iter(lambda:data.read(2**20),b""):
                            output.write(block)
                            count+=block.count(b"\n")
            temp.replace(dest/name)
        finally:
            temp.unlink(missing_ok=True)
        info=sizes[panel]
        entries.append(dict(trait=trait,file=name,method=family,source_label=src["labels"][panel],
                            ld_panel=panel,phi=phi,score_name=row.score_name,n_variants=count,
                            n_gwas=int(round(float(info["n_gwas"]))),n_rule=info["rule"],
                            build="GRCh38",effect="A1=ALT38",input=src["channels"].get(panel,src["path"])))
    atomic_table(pd.DataFrame(entries),dest/f"{trait}.weights.tsv")


def public_files(folder):
    """Only outputs recorded by this workflow may be updated or withdrawn."""
    try:
        source=json.loads((folder/"posterior.json").read_text())["signature"]["source"]
        trait=folder.parent.parent.name
        names=set(public_names(trait,source).values()) | {trait+".weights.tsv"}
        if any(Path(n).name!=n for n in names):raise ValueError("Invalid export name")
        return names
    except FileNotFoundError:
        return set()


def visible(current):
    names=public_files(current)
    return bool(names) and all((current.parent/n).is_file() and (current/n).is_file()
                               and os.path.samefile(current.parent/n,current/n) for n in names)


def install_scores(current, generation, trait, source):
    """Keep the existing pgs directory (e.g. format.sh's COJO files) intact.

    Entrypoints resolve the versioned data through the atomic brics link.
    The friendly paths are regular hard links on the same filesystem.
    """
    from uuid import uuid4
    parent=current.parent
    old=public_files(current)
    names=set(public_names(trait,source).values()) | {trait+".weights.tsv"}
    token=".link-"+uuid4().hex
    for name in old|names:
        existing=parent/name
        if existing.is_symlink() or (existing.exists() and
           (name not in old or not (current/name).is_file() or not os.path.samefile(existing,current/name))):
            raise FileExistsError(f"Refusing to overwrite an unrelated file: {existing}")
    staged={}
    backups={}
    try:
        for name in names:
            staged[name]=parent/(name+token)
            os.link(generation/name,staged[name])
        for name in old:
            if (parent/name).is_file():
                backups[name]=parent/(name+token+".old")
                os.link(parent/name,backups[name])
        try:
            for name,path in staged.items():path.replace(parent/name)
            for name in old-names:(parent/name).unlink(missing_ok=True)
            if current.resolve()!=generation.resolve():publish_directory(current,generation)
        except BaseException:
            for name in names|old:
                if name in backups:backups[name].replace(parent/name)
                elif name in names and (parent/name).exists() and os.path.samefile(parent/name,generation/name):
                    (parent/name).unlink()
            raise
    finally:
        for path in [*staged.values(),*backups.values()]:path.unlink(missing_ok=True)


def published_source(cfg, trait, directory):
    from driver2 import read_manifest_weights
    from file_lock import file_lock
    current=directory/trait/"pgs/brics"
    if not current.is_dir():
        raise FileNotFoundError(f"{trait}: missing {current}. Run ./2.csx.sh run --traits {trait} first.")
    with file_lock(current.parent/"publication.lock",exclusive=False):
        folder=current.resolve()
        receipt=saved_receipt(folder)
        if not receipt or not visible(current):
            raise ValueError(f"{trait}: damaged or missing score files at {current.parent}. Re-run 2.csx.sh.")
        if receipt["signature"]["chromosomes"]!=cfg["chromosomes"]:
            raise ValueError(f"{trait}: weight chromosomes do not match your configuration")
        manifest=folder/"manifest.tsv"
        models=read_manifest_weights(None,trait,cfg["chromosomes"],folder=folder)
        source=receipt["signature"]["source"]
        joint=models.loc[models.family.eq("csx") & models.phi.eq("auto")]
        channels=set(joint.population)
        if channels!=set(source["channels"]) or len(channels)!=len(joint):
            raise ValueError(f"{trait}: inconsistent joint panels in {manifest}")
        if channels and (len(channels)<2 or not channels<=set(LD_PANELS) or
             len(models.loc[models.family.eq("csx_meta") & models.phi.eq("auto")])!=1):
            raise ValueError(f"{trait}: incomplete joint set in {manifest}")
        cs=models.loc[models.family.eq("cs") & models.phi.eq("auto")]
        if cs.population.duplicated().any() or (not cs.empty and channels and set(cs.population)!=channels):
            raise ValueError(f"{trait}: incomplete independent controls in {manifest}")
        pool=joint if cs.empty else cs
        if pool.empty:raise ValueError(f"{trait}: missing auto weights in {manifest}")
        pop=preferred(cfg,trait,pool.population.tolist()) if len(pool)>1 else pool.population.iloc[0]
        name=pool.loc[pool.population.eq(pop),"score_name"].iloc[0]
        return dict(kind="joint_csx" if cs.empty else "independent_cs",path=str(manifest),
                    manifest_stamp=stamp(manifest),population=pop,score_name=name,
                    single=not cs.empty,multi=set(POPS)<=channels,
                    channels=sorted(channels),missing=[p for p in POPS if p not in channels])


def publish_directory(current, generation):
    """Install a complete generation in one namespace operation (Linux/WSL/LSF)."""
    from uuid import uuid4
    current = Path(current)
    link = current.parent / (".brics-" + uuid4().hex)
    link.symlink_to(os.path.relpath(generation,current.parent), target_is_directory=True)
    try:
        if current.exists() and not current.is_symlink():
            raise FileExistsError(f"Expected a managed symlink, refusing to replace {current}")
        link.replace(current)
    finally:
        if link.is_symlink():
            link.unlink()
