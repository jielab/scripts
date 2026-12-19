"""Fixed input layout under DIR_FILES/flt and DIR_FILES/eqtl."""
import gzip
import hashlib
from pathlib import Path
from phewas_reference import CATALOG, validate_catalog

EA2_SHA256 = "409427a61f1ff0bc61520621b504d5307279d2c77a97c19ee71ad991d328e87f"


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(8 << 20), b""):
            h.update(block)
    return h.hexdigest()


GTEX_TPM = "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct"
GTEX_LOOKUP = "GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.lookup_table.txt"
TISSUES = ("Brain_Cortex", "Brain_Cerebellum", "Brain_Cerebellar_Hemisphere", "Esophagus_Muscularis")
PAIR_SUFFIX = ".v8.signif_variant_gene_pairs.txt.gz"
FDR = "cis-eQTL-FDR0.05.gz"
GENERIC = ("ea2.xlsx", "gencode.gtf.gz", "curated.gmt", "ontology.gmt", CATALOG)


def raw_files(env):
    eqtl = Path(env["FLT_EQTL_ROOT"])
    flt = Path(env["FLT_RESOURCE_DIR"])
    gtex = eqtl / "gtex"
    pairs = gtex / "GTEx_Analysis_v8_eQTL"
    files = {name: flt / name for name in GENERIC}
    files.update({
        "tpm.gct": gtex / GTEX_TPM,
        "sample-attributes.tsv": gtex / "sample-attributes.tsv",
        "gtex-variants.tsv": gtex / GTEX_LOOKUP,
        FDR: eqtl / FDR,
    })
    for tissue in ("Whole_Blood", *TISSUES):
        files[tissue + PAIR_SUFFIX] = pairs / (tissue + PAIR_SUFFIX)
    return {k: files[k] for k in env["FLT_REFERENCE_FILES"].split()}


def needed(stages, registry):
    files = []
    edu = any(r["id"] == "edu" for r in registry)
    if "pair-annotation" in stages:
        files += ["gencode.gtf.gz", "curated.gmt", "ontology.gmt", "tpm.gct",
                  "sample-attributes.tsv", "gtex-variants.tsv", FDR, "Whole_Blood" + PAIR_SUFFIX]
        if edu:
            files += [t + PAIR_SUFFIX for t in TISSUES]
    if "ea-discovery" in stages and any(r["overlap_protocol"] == "EA4" for r in registry):
        files.append("ea2.xlsx")
    if "pair-phewas" in stages:
        files.append(CATALOG)
    return files


def header(path, skip=0):
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig") as stream:
        for _ in range(skip):
            stream.readline()
        return stream.readline().rstrip("\r\n").split("\t")


def rsid_column(names):
    cols = [c for c in names if c.startswith("rs_id") or c in ("rsID", "rsid")]
    if len(cols) != 1:
        raise ValueError("Expected one GTEx v8 rsID column, got " + repr(cols))
    return cols[0]


def validate_references(sources):
    """Lightweight header checks before bsub. Workers stream the complete tables."""
    errors = []
    for key, path in sources.items():
        try:
            if not path.is_file() or not path.stat().st_size:
                raise FileNotFoundError("Missing or empty input")
            if key == "ea2.xlsx":
                if digest(path) != EA2_SHA256:
                    raise ValueError("Unexpected Okbay 2016 publisher workbook (SHA256 mismatch)")
                continue
            if key == CATALOG:
                validate_catalog(path)
                continue
            if key == "gencode.gtf.gz":
                with gzip.open(path, "rb") as f:
                    if not f.readline():
                        raise ValueError("Empty GENCODE release")
                continue
            if key == "tpm.gct":
                names = header(path, 2)
                if len(names) < 3 or names[:2] != ["Name", "Description"]:
                    raise ValueError("Expected plain GTEx v8 GCT with a Name/Description header on line 3")
                continue
            if key == FDR:
                required = {"SNP", "Gene", "FDR"}
            elif key == "gtex-variants.tsv":
                required = {"variant_id", rsid_column(header(path))}
            elif key == "sample-attributes.tsv":
                required = {"SAMPID", "SMTS", "SMTSD"}
            elif key.endswith(PAIR_SUFFIX):
                required = {"variant_id", "gene_id"}
                if not key.startswith("Whole_Blood."):
                    required.update(("slope", "pval_nominal"))
            else:
                continue
            missing = required - set(header(path))
            if missing:
                raise ValueError("Missing columns " + ", ".join(sorted(missing)))
        except (OSError, EOFError, ValueError) as exc:
            errors.append(f"{path}: {exc}")
    return errors
