"""Raw discovery panels and the shared, per-trait GRCh38 posterior catalog."""
import json
import os
from pathlib import Path
from core2 import POPS, stamp
from single_gwas import classify, locate, LD_PANELS, LABELS


def weight_root(cfg, override=None):
    value = override or cfg["inputs"].get("weights_dir") or cfg["inputs"]["gwas_dir"]
    path = Path(value).expanduser()
    if path.parts[:1]==("gwas",) and os.environ.get("DIR_GWAS"):
        path=Path(os.environ["DIR_GWAS"]).joinpath(*path.parts[1:])
    elif not path.is_absolute():
        path = Path(os.environ.get("DIR_WORK", ".")) / path
    return path.resolve()


def preferred(cfg, trait, panels):
    chosen = cfg["single_gwas"].get("population_by_trait", {}).get(trait)
    default = cfg["single_gwas"]["population"]
    if chosen is not None and chosen not in panels:
        raise ValueError(f"{trait}: configured primary panel {chosen} unavailable in {list(panels)}")
    return chosen or (default if default in panels else next(p for p in LD_PANELS if p in panels))


def raw_source(cfg, trait, method):
    """One available ancestry uses CS. Pooled inputs never become LD channels."""
    from core2 import valid_trait
    if not valid_trait(trait) or "." in trait:
        raise ValueError(f"Use a base trait name without an ancestry or ALL suffix: {trait}")
    directory = cfg["inputs"]["gwas_dir"]
    options = cfg["inference"]
    aliases = {"AFA":"AFR", "HIS":"AMR", **options.get("ld_panel_by_label", {})}
    only = options.get("panels") or LD_PANELS
    channels, labels = {}, {}
    for label in LABELS:
        panel = aliases.get(label, label)
        if panel not in only and panel in LD_PANELS:
            continue
        path = locate(directory, trait+"."+label)
        if not path:
            continue
        if panel not in LD_PANELS:
            raise ValueError(f"{trait}.{label}: unsupported LD panel {panel}")
        if panel in channels:
            raise ValueError(f"{trait}: {label} and {labels[panel]} both use {panel} LD. Select one source.")
        if any(os.path.samefile(p, path) for p in channels.values()):
            raise ValueError(f"{trait}: duplicate GWAS reused for two LD panels: {path}")
        channels[panel], labels[panel] = path, label
    if method=="csx" or (method=="auto" and len(channels)>=2):
        if len(channels)<2:
            raise ValueError(f"{trait}: CSx requires at least two distinct ancestry files")
        for path in channels.values():
            classify(path)
        pop=preferred(cfg,trait,channels)
        return dict(method="csx",population=pop,path=channels[pop],bare=False,separate_single=False,
                    channels=channels,labels=labels)

    bare=locate(directory,trait)
    default=cfg["single_gwas"]
    pop=default.get("population_by_trait",{}).get(trait,default["population"])
    if bare and pop in only:
        path, label, is_bare = bare, pop, True
    elif len(channels)==1:
        pop,path=next(iter(channels.items()))
        label,is_bare=labels[pop],False
    elif channels:
        raise ValueError(f"{trait}: restrict --panels to one LD panel for --method cs")
    else:
        raise FileNotFoundError(f"{trait}: no eligible ancestry-specific GWAS under {directory}")
    if pop not in LD_PANELS:
        raise ValueError(f"{trait}: unsupported PRS-CS LD panel {pop}")
    classify(path)
    return dict(method="cs",population=pop,path=path,bare=is_bare,separate_single=True,
                channels={},labels={pop:label})


def output_tags(trait, source):
    tags={p:trait if source["bare"] else f"{trait}.{label}" for p,label in source["labels"].items()}
    if source["method"]=="csx":
        tags["META"]=trait+".ALL"
    return tags


def primary_tag(trait, source):
    tags=output_tags(trait,source)
    return tags.get("META",tags[source["population"]])


def public_names(trait,source):
    return {p:tag+".csx.gz" for p,tag in output_tags(trait,source).items()}


def publication_lock(cfg,trait):
    return Path(cfg["analysis_root"])/"2.csx"/"tmp"/trait/"publication.lock"


def active_catalogs(root,trait,*,_publishing=False):
    """Only accept real, owned catalog directories. Never follow an old link."""
    result={}
    for tag in dict.fromkeys([trait,trait+".ALL",*(trait+"."+p for p in LABELS)]):
        folder=Path(root)/tag/"gwas"/(tag+".csx.raw")
        if (folder.parent/".brics-publish").exists() and not _publishing:
            raise RuntimeError(f"Check interrupted publication in {folder.parent}/.brics-publish")
        if folder.is_symlink():
            raise FileExistsError(f"{folder} is a symlink. Finish the one-time conversion before using it.")
        if not folder.exists():continue
        receipt=folder/"posterior.json"
        if (not folder.is_dir() or receipt.is_symlink() or not receipt.is_file()
                or json.loads(receipt.read_text()).get("trait")!=trait):
            raise FileExistsError(f"Refusing an unmanaged catalog: {folder}")
        result[tag]=folder
    return result


def publication_state(root,trait):
    # The directory name is now stable. Detect intervening publications using
    # the receipt identity, even when replacing the same set of channels.
    return {tag:dict(stamp(p/"posterior.json"),inode=(p/"posterior.json").stat().st_ino)
            for tag,p in active_catalogs(root,trait).items()}


def current_catalog(root,trait):
    catalogs=active_catalogs(root,trait)
    if not catalogs:
        raise FileNotFoundError(f"{trait}: no CS/CSx results under {root}. Run ./2.csx.sh run --traits {trait} first.")
    return catalogs.get(trait+".ALL") or next(iter(catalogs.values()))


def discover_published(root):
    from core2 import valid_trait
    return sorted({p.parents[2].name.split(".")[0] for p in Path(root).glob("*/gwas/*.csx.raw/posterior.json")
                   if valid_trait(p.parents[2].name.split(".")[0])})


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
    folder=Path(folder)
    if folder.is_symlink() or (folder/"posterior.json").is_symlink():return None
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
            item = folder / name
            if item.is_symlink() or not item.is_file():return None
            stat = item.stat()
            if (stat.st_size, stat.st_mtime_ns) != (entry["size"], entry["mtime_ns"]):
                return None
        return receipt
    except (OSError, KeyError, TypeError, ValueError):
        return None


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
    selected=models.loc[models.family.isin([family,"csx_meta"]) & models.phi.eq(phi)]
    if set(selected.population)!=set(output_tags(trait,src)) or selected.population.duplicated().any():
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
        if panel=="META":
            entries.append(dict(trait=trait,file=name,method="csx_meta",source_label="ALL",
                                ld_panel=",".join(src["channels"]),phi=phi,score_name=row.score_name,
                                n_variants=count,n_gwas=None,n_rule="see individual GWAS sample sizes",
                                build="GRCh38",effect="A1=ALT38",input=",".join(src["channels"].values())))
            continue
        info=sizes[panel]
        entries.append(dict(trait=trait,file=name,method=family,source_label=src["labels"][panel],
                            ld_panel=panel,phi=phi,score_name=row.score_name,n_variants=count,
                            n_gwas=int(round(float(info["n_gwas"]))),n_rule=info["rule"],
                            build="GRCh38",effect="A1=ALT38",input=src["channels"].get(panel,src["path"])))
    for entry in entries:
        # The public filename already ends in .csx.gz.
        atomic_table(pd.DataFrame([entry]),(dest/entry["file"]).with_suffix(".tsv"))


def visible(current,*,_publishing=False):
    """Validate every member of the physical catalog, including the joint set."""
    current=Path(current)
    receipt=saved_receipt(current)
    if not receipt or not receipt.get("trait"):return False
    trait=receipt["trait"]
    root=current.parents[2]
    src=receipt["signature"]["source"]
    tags=set(output_tags(trait,src).values())
    catalogs=active_catalogs(root,trait,_publishing=_publishing)
    if set(catalogs)!=tags or current!=catalogs[primary_tag(trait,src)]:return False
    for tag,folder in catalogs.items():
        local=saved_receipt(folder)
        if (not local or local["signature"]!=receipt["signature"] or
                local.get("publication")!=receipt.get("publication")):
            return False
        for suffix in (".csx.gz",".csx.tsv"):
            public=folder.parent/(tag+suffix)
            if (public.is_symlink() or not public.is_file() or not (folder/public.name).is_file()
                    or not os.path.samefile(public,folder/public.name)):return False
    return True


def install_scores(root, generation, trait, source):
    """Under the per-trait lock stage, verify, then replace physical directories.

    A swap keeps the old directories intact until the entire panel set passes.
    Public scores are ordinary files hard-linked to the catalog on this volume.
    """
    import errno
    import shutil
    import time
    import pandas as pd
    from core2 import atomic_json, atomic_table
    root=Path(root)
    generation=Path(generation)
    tags=output_tags(trait,source)
    primary=primary_tag(trait,source)
    old=active_catalogs(root,trait)
    receipt=saved_receipt(generation)
    if not receipt or receipt["signature"]["source"]!=source:
        raise ValueError("Invalid staged weight generation")
    manifest=pd.read_csv(generation/"manifest.tsv",sep="\t",dtype=str)
    check_score_names(manifest,generation)
    manifest["output_tag"]=manifest.population.map(tags)
    if (manifest.output_tag.isna().any() or set(manifest.output_tag)!=set(tags.values()) or
            manifest.score_name.duplicated().any() or
            any(not all(c.isalnum() or c in "._-" for c in n) for n in manifest.score_name)):
        raise ValueError("Invalid model destinations")
    def copy_file(src,dest):
        if src.is_symlink() or not src.is_file():raise ValueError(f"Invalid staged file {src}")
        try:os.link(src,dest)
        except OSError as exc:
            if exc.errno!=errno.EXDEV:raise
            shutil.copy2(src,dest)

    order=sorted(set(old)|set(tags.values()),key=lambda tag:(tag==primary,tag))
    # Reject collisions before touching any member of the joint publication.
    for tag in order:
        home=root/tag/"gwas"
        if home.is_symlink() or (root/tag).is_symlink():
            raise FileExistsError(f"Indirect publication path: {home}")
        if (home/".brics-publish").is_symlink() or (home/".brics-publish").exists():
            raise FileExistsError(f"Inspect interrupted publication in {home}/.brics-publish before proceeding")
        if tag in old:
            catalog=old[tag]
            meta=json.loads((catalog/"posterior.json").read_text())
            allowed={"posterior.json",*(e["name"] for e in meta["exports"])}
            if "manifest.tsv" not in allowed or any(p.name not in allowed or p.is_symlink() or not p.is_file()
                                                       for p in catalog.iterdir()):
                raise FileExistsError(f"Unexpected contents. Refusing to replace {catalog}")
        for suffix in (".csx.gz",".csx.tsv"):
            public=home/(tag+suffix)
            if public.is_symlink() or (public.exists() and (tag not in old or
                    not (old[tag]/public.name).is_file() or not os.path.samefile(public,old[tag]/public.name))):
                raise FileExistsError(f"Refusing to overwrite an unrelated file: {public}")

    work={};moves=[]
    publication=str(time.time_ns())
    def move(src,dst):
        src.rename(dst)
        moves.append((src,dst))
    # No link to a versioned directory is ever created. Each temporary workspace
    # lives beside its final path, so all renames are on the same filesystem.
    try:
        for tag in order:
            home=root/tag/"gwas"
            tmp=home/".brics-publish"
            tmp.mkdir(mode=0o700,parents=True)
            work[tag]=tmp
            (tmp/"old").mkdir()
            if tag not in tags.values():continue
            folder=tmp/"new"/(tag+".csx.raw")
            folder.mkdir(parents=True)
            own=manifest.loc[manifest.output_tag.eq(tag)]
            for name in own.score_name:
                ch=receipt["signature"].get("chromosomes")
                paths=([generation/f"{name}.chr{i}.tsv" for i in ch] if ch else
                       sorted(generation.glob(name+".chr*.tsv")))
                if not paths:raise ValueError(f"No chromosome files for {name}")
                for path in paths:copy_file(path,folder/path.name)
            for suffix in (".csx.gz",".csx.tsv"):
                name=tag+suffix
                src=generation/name
                # Older verified generations stored the sidecar with a doubled suffix.
                if suffix==".csx.tsv" and not os.path.lexists(src):
                    legacy=tag+".csx.csx.tsv"
                    recorded={e["name"] for e in receipt["exports"]}
                    if legacy in recorded and name not in recorded:
                        src=generation/legacy
                copy_file(src,folder/name)
                os.link(folder/name,tmp/"new"/name)
            atomic_table(manifest if tag==primary else own,folder/"manifest.tsv")
            exports=[dict(name=p.name,size=p.stat().st_size,mtime_ns=p.stat().st_mtime_ns)
                     for p in sorted(folder.iterdir())]
            atomic_json(dict(trait=trait,signature=receipt["signature"],exports=exports,
                             publication=publication),folder/"posterior.json")
            if not saved_receipt(folder):raise ValueError(f"Staging failed for {tag}")
        for tag in order:
            tmp=work[tag]
            for name in (tag+".csx.gz",tag+".csx.tsv",tag+".csx.raw"):
                public=tmp.parent/name
                if public.exists():move(public,tmp/"old"/name)
                if tag in tags.values():move(tmp/"new"/name,public)
        if not visible(root/primary/"gwas"/(primary+".csx.raw"),_publishing=True):
            raise ValueError(f"Could not verify the new {trait} publication")
    except BaseException:
        # If rollback itself fails, retain both trees for recovery.
        for src,dst in reversed(moves):dst.rename(src)
        for tmp in work.values():shutil.rmtree(tmp)
        raise
    for tmp in work.values():shutil.rmtree(tmp)


def published_source(cfg, trait, directory):
    from driver2 import read_manifest_weights
    from file_lock import file_lock
    with file_lock(publication_lock(cfg,trait),exclusive=False):
        current=current_catalog(directory,trait)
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
                    single=not cs.empty,multi=len(channels)>=2,
                    labels=source["labels"],population_label=source["labels"][pop],
                    channels=sorted(channels),missing=[p for p in POPS if p not in channels])
