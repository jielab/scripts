"""Index the local GWAS Catalog associations once per FLT run and query exact lead rsIDs."""

# Phewas reference
import csv
import math
import os
from pathlib import Path
import re
import sqlite3
from contextlib import closing

CATALOG = "gwas-catalog.tsv"
INDEX = "gwas-catalog.sqlite"
COLUMNS = ("SNPS", "SNP_ID_CURRENT", "DISEASE/TRAIT", "P-VALUE",
           "STUDY ACCESSION", "PUBMEDID", "INITIAL SAMPLE SIZE")
P_LIMIT = 1e-5
RSID = re.compile(r"(?<![a-zA-Z0-9])rs[0-9]+(?![a-zA-Z0-9])")
INTERACTION = re.compile(r"\s[xX]\s")


def open_table(stream):
    reader = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
    header = next(reader, [])
    missing = [k for k in COLUMNS if k not in header]
    if missing:
        raise ValueError("GWAS Catalog missing columns " + ", ".join(missing))
    if any(header.count(k) != 1 for k in COLUMNS):
        raise ValueError("Duplicate required GWAS Catalog column")
    return reader, header, [header.index(k) for k in COLUMNS]


def validate_catalog(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader, header, _ = open_table(f)
        row = next(reader, None)
        if not row or len(row) != len(header):
            raise ValueError("Missing or incomplete first GWAS Catalog data row")


def build_catalog(path, index):
    """Stream the raw TSV. Never append to or consult a prior analysis."""
    if index.exists():
        raise FileExistsError(index)
    n = kept = matches = invalid = 0
    batch = []
    with path.open(encoding="utf-8-sig", newline="") as f, closing(sqlite3.connect(index)) as db:
        reader, header, columns = open_table(f)
        mapped = header.index("MAPPED_TRAIT") if header.count("MAPPED_TRAIT") == 1 else None
        # This file is private to the staging directory until the completed build is published.
        db.execute("CREATE TABLE hit (rsid TEXT, row_num INTEGER, study TEXT, trait TEXT, "
                   "p REAL, pmid TEXT, n TEXT)")
        insert = "INSERT INTO hit VALUES (?,?,?,?,?,?,?)"
        for n, row in enumerate(reader, 1):
            if not row:
                continue
            if len(row) != len(header):
                raise ValueError(f"{path} line {reader.line_num}: expected {len(header)} fields, got {len(row)}")
            snps, current, trait, value, study, pmid, sample = (row[i].strip() for i in columns)
            try:
                p = float(value)
            except ValueError:
                invalid += 1
                continue
            if not math.isfinite(p) or p < 0 or p > 1:
                invalid += 1
                continue
            if p >= P_LIMIT or INTERACTION.search(snps):
                continue
            ids = set(RSID.findall(snps))
            if current.isdecimal():
                current = "rs" + current
            if RSID.fullmatch(current):
                ids.add(current)
            if not ids:
                continue
            if not trait and mapped is not None and row[mapped].strip():
                trait = row[mapped].strip()
                print(f"[PheWAS] line {reader.line_num} study {study}: using MAPPED_TRAIT={trait}", flush=True)
            if not trait:
                raise ValueError(f"Missing DISEASE/TRAIT at {path} line {reader.line_num}")
            kept += 1
            matches += len(ids)
            batch.extend((snp, n, study, trait, p, pmid, sample) for snp in sorted(ids))
            if len(batch) >= 10000:
                db.executemany(insert, batch)
                batch.clear()
        if not matches:
            raise ValueError(f"No usable rsID associations at P < {P_LIMIT} in {path}")
        if batch:
            db.executemany(insert, batch)
        db.execute("CREATE INDEX rs_lookup ON hit(rsid)")
        db.commit()
    print(f"[PheWAS] {path} | rows={n} retained={kept} invalid_p={invalid} rsID links={matches}", flush=True)
    return dict(rows=n, retained=kept, invalid_p=invalid, rsid_links=matches,
                source=CATALOG, p_lt=P_LIMIT, match_columns=["SNPS","SNP_ID_CURRENT"])


def query(env):
    with (Path(env["FLT_NATIVE"])/"leadSNPs.txt").open(encoding="utf-8-sig") as f:
        leads = sorted({r["rsID"] for r in csv.DictReader(f, delimiter="\t")})
    if not leads or not all(RSID.fullmatch(s) for s in leads):
        raise ValueError("Invalid lead rsIDs for PheWAS")
    dest = Path(env["FLT_TMP"])/"phewas-records"
    dest.mkdir(parents=True, exist_ok=True)
    index = Path(env["FLT_REFERENCE_CACHE"])/INDEX
    with closing(sqlite3.connect(index.resolve(strict=True).as_uri()+"?mode=ro&immutable=1", uri=True)) as db, \
         (dest/"records.tsv").open("w", encoding="utf-8", newline="") as stream, \
         (dest/"coverage.tsv").open("w", encoding="utf-8", newline="") as coverage:
        out = csv.writer(stream, delimiter="\t", lineterminator="\n")
        audit = csv.writer(coverage, delimiter="\t", lineterminator="\n")
        out.writerow(("query_snp","source","study_id","trait","p","n","record_id","pmid"))
        audit.writerow(("query_snp","source","status","records_returned","database_status"))
        for snp in leads:
            count = 0
            for row_num, study, trait, p, pmid, sample in db.execute(
                    "SELECT row_num,study,trait,p,pmid,n FROM hit WHERE rsid=? ORDER BY row_num", (snp,)):
                out.writerow((snp, "GWASCatalog", study, trait, p, sample, f"catalog_row_{row_num}", pmid))
                count += 1
            audit.writerow((snp,"GWASCatalog","complete",count,CATALOG))


# Fixed input layout under DIR_FILES/flt and DIR_FILES/eqtl.
import gzip
import hashlib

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


if __name__ == "__main__":
    query(os.environ)
