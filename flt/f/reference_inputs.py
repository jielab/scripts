"""Paths of user-supplied analysis inputs."""
from pathlib import Path


def raw_files(root, required):
    root = Path(root)
    files = {name: root/name for name in (
        "ea2.xlsx", "gencode.gtf.gz", "curated.gmt", "ontology.gmt", "catalog.zip")}
    files.update({name: root/"gtex"/name for name in (
        "tpm.gct.gz", "sample-attributes.tsv", "gtex-cis.tar", "gtex-variants.tsv.gz")})
    return {name: files[name] for name in required}


def official_eqtlgen(root, override=""):
    name = "eqtlgen-significant.tsv.gz"
    root = Path(root)
    candidates = [Path(override)] if override else [root/"eqtl"/name, root/"eqtl/eqtlgen_v1"/name,
                                                   root/"gtex"/name, root/name]
    return next((path.resolve() for path in candidates if path.is_file() and path.stat().st_size), None)


def needed(stages, registry):
    files = []
    if "pair-annotation" in stages:
        files += ["gencode.gtf.gz", "curated.gmt", "ontology.gmt", "tpm.gct.gz",
                  "sample-attributes.tsv", "gtex-cis.tar", "gtex-variants.tsv.gz"]
    if "ea-discovery" in stages and any(r["overlap_protocol"] == "EA4" for r in registry):
        files.append("ea2.xlsx")
    if "pair-phewas" in stages:
        files.append("catalog.zip")
    return files
