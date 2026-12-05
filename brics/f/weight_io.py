"""Raw discovery panels and the shared, per-trait GRCh38 posterior catalog."""
import json
import os
from pathlib import Path
from core2 import POPS, stamp
from single_gwas import classify, locate


def weight_root(cfg, override=None):
    value = override or cfg["inputs"].get("weights_dir")
    if value is None:
        value = Path(os.environ["DIR_GWAS"]) / "4brics/csx_weights"
    path = Path(value).expanduser()
    if not path.is_absolute():
        path = Path(os.environ["DIR_WORK"]) / path
    return path.resolve()


def preferred(cfg, trait, panels):
    chosen = cfg["single_gwas"].get("population_by_trait", {}).get(trait)
    default = cfg["single_gwas"]["population"]
    if chosen is not None and chosen not in panels:
        raise ValueError(f"{trait}: configured primary panel {chosen} unavailable in {list(panels)}")
    return chosen or (default if default in panels else next(p for p in POPS if p in panels))


def raw_source(cfg, trait, method):
    directory = cfg["inputs"]["gwas_dir"]
    bare = locate(directory, trait)
    channels = {p: path for p in POPS if (path := locate(directory, trait+"."+p))}
    if trait == "t2dm" and "AFR" not in channels:
        alias = locate(directory, trait+".AFA")
        if alias:
            channels["AFR"] = alias
    if not (bare or channels):
        raise FileNotFoundError(f"{trait}: no raw GWAS in {directory}")
    for path in [*channels.values(), *([bare] if bare else [])]:
        classify(path)
    if method == "auto":
        method = "csx" if len(channels) >= 2 else "cs"
    if method == "csx" and len(channels) < 2:
        raise ValueError(f"{trait}: PRS-CSx requires at least two ancestry-labelled GWASs in {directory}")
    if bare:
        pop = cfg["single_gwas"].get("population_by_trait", {}).get(trait,cfg["single_gwas"]["population"])
        if pop not in POPS:
            raise ValueError(f"{trait}: unsupported LD panel {pop}")
    else:
        pop = preferred(cfg, trait, channels)
    return dict(method=method, population=pop, path=bare or channels[pop], bare=bool(bare),
                separate_single=bool(method=="cs" or bare),
                channels=channels if method=="csx" else {})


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


def published_source(cfg, trait, directory):
    from driver2 import read_manifest_weights
    folder = (directory / trait / "weights").resolve()
    manifest = folder / "manifest.tsv"
    if not manifest.is_file():
        raise FileNotFoundError(f"{trait}: missing {manifest}. Run ./2.csx.sh run --traits {trait} and wait for publication.")
    if (folder/"posterior.json").is_file() and saved_receipt(folder) is None:
        raise ValueError(f"{trait}: incomplete or changed published files in {folder}. Rerun ./2.csx.sh run --traits {trait}.")
    models = read_manifest_weights(None, trait, cfg["chromosomes"], folder=folder)
    channels = set(models.loc[models.family.eq("csx") & models.phi.eq("auto"), "population"])
    if channels and (not channels <= set(POPS) or len(channels)<2):
        raise ValueError(f"{trait}: invalid joint channels in {manifest}")
    expected = models.loc[models.family.eq("cs") & models.phi.eq("auto")]
    bare = models.loc[models.family.eq("cs_single") & models.phi.eq("auto")]
    if expected.empty:
        kinds = models[["family", "phi"]].drop_duplicates().itertuples(index=False)
        available = ", ".join(f"{row.family}/{row.phi}" for row in kinds)
        raise ValueError(f"{trait}: no independent PRS-CS auto row (family=cs, phi=auto) in {manifest}. "
                         f"Available family/phi: {available}")
    duplicates = expected.loc[expected.population.duplicated(keep=False)]
    if not duplicates.empty:
        names = ", ".join(duplicates.score_name)
        raise ValueError(f"{trait}: multiple independent PRS-CS auto scores for the same panel in {manifest}: {names}")
    if len(bare)>1:
        raise ValueError(f"{trait}: multiple primary cs_single/auto scores in {manifest}: {', '.join(bare.score_name)}")
    if channels and (set(expected.population)!=channels or
                     len(models.loc[models.family.eq("csx_meta") & models.phi.eq("auto")])!=1):
        raise ValueError(f"{trait}: incomplete joint or independent posterior set: {manifest}")
    if len(bare):
        model = bare.iloc[0]
    else:
        pop = preferred(cfg, trait, expected.population.tolist()) if len(expected)>1 else expected.population.iloc[0]
        model = expected.loc[expected.population.eq(pop)].iloc[0]
    return dict(kind="independent_cs", path=str(manifest), manifest_stamp=stamp(manifest), population=model.population,
                score_name=model.score_name, multi=channels==set(POPS),
                channels=sorted(channels), missing=[p for p in POPS if p not in channels])


def publish_directory(current, generation):
    """Install a complete generation in one namespace operation (Linux/WSL/LSF)."""
    import ctypes
    from uuid import uuid4
    current = Path(current)
    link = current.parent / (".weights-" + uuid4().hex)
    link.symlink_to(os.path.relpath(generation,current.parent), target_is_directory=True)
    try:
        if current.is_dir() and not current.is_symlink():
            # Preserve a physical directory from an earlier release on replacement.
            libc = ctypes.CDLL(None, use_errno=True)
            exchange = getattr(libc, "renameat2", None)
            if exchange is None or exchange(-100,os.fsencode(link),-100,os.fsencode(current),2) != 0:
                raise OSError("Cannot atomically switch the existing weights directory on this filesystem. Choose a separate --dir-weights for the new run.")
            link.rename(current.parent / ("prior-weights-" + uuid4().hex[:12]))
        else:
            link.replace(current)
    finally:
        if link.is_symlink():
            link.unlink()
