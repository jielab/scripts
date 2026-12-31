"""Resolve the selected GWAS releases and cheaply check their format.sh inputs."""
import csv
import gzip
import math
import re
from pathlib import Path

from provenance import RELEASE
from gwas_files import resolve_gwas

ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")

COLUMNS = set("SNP CHR POS EA NEA EAF N BETA SE P".split())
OUTCOME_COLUMNS = ("id", "label", "family", "type", "panel", "cohort",
                   "overlap_protocol", "study_n", "measure", "positive", "independent_key", "release_id")


def table(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def gwas_common(root, group, outcome_common="", exposure_common="", covariate_common=""):
    override = {"brain": outcome_common, "edu": outcome_common, "flt": exposure_common, "covs": covariate_common}.get(group)
    return Path(override) if override else Path(root)/("main" if group in ("brain", "edu") else group)/"common"


def gwas_path(root, group, trait, outcome_common="", exposure_common="", covariate_common="", *, required=False):
    if not all(ID.fullmatch(value) for value in (group, trait)):
        raise ValueError(f"Invalid GWAS group or ID: {group}/{trait}")
    if group == "edu":
        trait = RELEASE[trait]
    directory = gwas_common(root, group, outcome_common, exposure_common, covariate_common)
    return resolve_gwas(directory, trait, required=required)


def select_ids(rows, selected, label, group=None):
    if not selected:
        return rows
    ids = selected.split(",")
    if any(not ID.fullmatch(i) for i in ids) or len(ids) != len(set(ids)):
        raise ValueError(f"Invalid or duplicate {label} IDs: {selected}")
    lookup = {r["id"]: r for r in rows if group is None or r["group"] == group}
    missing = [i for i in ids if i not in lookup]
    if missing:
        raise ValueError(f"Missing {label} metadata: {', '.join(missing)}")
    return [lookup[i] for i in ids]


def adjustments(env):
    rows = table(env.get("FLT_ADJUST", Path(env["FLT_CONFIG"])/"adjustments.tsv"))
    return select_ids(rows, env.get("FLT_GWAS_COV", ""), "covariate", "covs")


def resolve_common(value, root):
    # Portable examples use data/gwas; its prefix belongs to 0f/0os.sh.
    path = Path(value).expanduser()
    if not path.is_absolute() and path.parts[:2] == ("data", "gwas"):
        path = Path(root).joinpath(*path.parts[2:])
    return str(path.resolve())


def outcomes(env):
    configured = env.get("FLT_OUTCOMES")
    path = configured or Path(env["FLT_CONFIG"])/"panels.tsv"
    root = env["FLT_GWAS"]
    common = env.get("FLT_OUTCOME_COMMON", "")
    rows = table(path)
    required = {"id", "label", "family", "type"}
    if not rows or not required.issubset(rows[0]):
        raise ValueError(f"Outcome TSV requires {', '.join(sorted(required))}: {path}")
    rows = [{key: (r.get(key) or "").strip() for key in OUTCOME_COLUMNS} for r in rows]
    ids = [r["id"] for r in rows]
    if len(ids) != len(set(ids)):
        raise ValueError(f"Duplicate outcome IDs in {path}")
    for row in rows:
        if any((row[k].endswith("_clinical") or row[k] in {"depress","depression","stroke_i_raw"}) for k in ("id","release_id","cohort")):
            raise ValueError("Retired disease ID in selected outcome metadata")
        if not ID.fullmatch(row["id"]):
            raise ValueError(f"Invalid outcome ID: {row['id']}")
        row["release_id"] = row["release_id"] or row["id"]
        if not ID.fullmatch(row["release_id"]):
            raise ValueError(f"Invalid source release ID for {row['id']}: {row['release_id']}")
        if not row["label"] or not row["family"] or row["type"] not in {"binary", "continuous"}:
            raise ValueError(f"Invalid outcome metadata for {row['id']} in {path}")
        row["panel"] = row["panel"] or "primary"
        if row["panel"] not in {"primary", "extended"}:
            raise ValueError(f"Unknown registry panel for {row['id']}: {row['panel']}")
        if row["cohort"] and not ID.fullmatch(row["cohort"]):
            raise ValueError(f"Invalid cohort ID for {row['id']}: {row['cohort']}")
    selected = env.get("FLT_GWAS_Y", "")
    if selected:
        return select_ids(rows, selected, "outcome")
    panel = env["FLT_PANEL"]
    if panel == "primary":
        rows = [r for r in rows if r["panel"] == "primary"]
    if panel == "available" and not configured:
        deployed = gwas_common(root, "brain", common)
        known = set(ids) | set(RELEASE.values())
        known |= {i + ".EUR" for i in known if not i.endswith(".EUR")}
        unregistered = sorted(p.parent.parent.name for p in deployed.glob("*/gwas/*.gz")
                              if p.name == p.parent.parent.name + ".gz" and nonempty(p)
                              and p.parent.parent.name not in known
                              and p.parent.parent.name not in {"depress","depression","stroke_i_raw"}
                              and not p.parent.parent.name.endswith("_clinical"))
        if unregistered:
            raise ValueError("Supply --outcomes with metadata for deployed IDs: " + ", ".join(unregistered))
        rows = [r for r in rows if nonempty(gwas_path(root, "brain", r["id"], common))]
    if not rows:
        raise ValueError(f"No outcomes selected for {panel} under {gwas_common(root, 'brain', common)} with registry {path}")
    return rows


def nonempty(path):
    return path.is_file() and path.stat().st_size > 0


def check_component_rows(path):
    """Find an actually usable row without inferring an effective N from another GWAS."""
    with gzip.open(path, "rt", encoding="utf-8-sig") as stream:
        columns = stream.readline().split()
        idx = [columns.index(k) for k in ("SNP","N","BETA","SE","P","EA","NEA")]
        for line in stream:
            fields = line.split()
            if len(fields) != len(columns):
                continue
            snp, n, beta, se, p, ea, nea = (fields[i] for i in idx)
            if not re.fullmatch(r"rs[0-9]+", snp):
                continue
            if ea.upper() + nea.upper() not in ("AC","CA","AG","GA","CT","TC","GT","TG"):
                continue
            try:
                n, beta, se, p = map(float,(n,beta,se,p))
            except ValueError:
                continue
            if n > 0 and se > 0 and 0 <= p <= 1 and all(map(math.isfinite,(n,beta,se,p))):
                return
    raise ValueError(f"No usable rsID with positive N/SE, BETA, P and aligned allele fields in {path}. "
                     "Check the component release and its own sample size before running LDSC.")


def inspect_gwas(root, group, trait, outcome_common="", exposure_common="", covariate_common=""):
    path = gwas_path(root, group, trait, outcome_common, exposure_common, covariate_common, required=True)
    with gzip.open(path, "rt", encoding="utf-8-sig") as handle:
        header_line = handle.readline().rstrip("\r\n")
        first_line = handle.readline().rstrip("\r\n")
        if "\t" in header_line:
            header = header_line.split("\t")
            first = first_line.split("\t")
        else:
            header = header_line.split()
            first = first_line.split()
    missing = COLUMNS - set(header)
    if missing or len(header) != len(set(header)) or len(header) != len(first):
        raise ValueError(f"Invalid GWAS header or first row: {path}. Missing columns: {', '.join(sorted(missing))}")
    build_path = Path(str(path)+".grch")
    build = "38 (declared; no sidecar)"
    if build_path.is_file():
        value = build_path.read_text().strip().lower()
        if value not in {"38", "grch38", "hg38"}:
            raise ValueError(f"Expected GRCh38 GWAS, found {value!r} in {build_path}")
        build = "38 (sidecar)"
    if group == "edu":
        check_component_rows(path)
    first_n = first[header.index("N")]
    try:
        valid_n = math.isfinite(float(first_n)) and float(first_n) > 0
    except ValueError:
        valid_n = False
    stat=path.stat()
    return dict(group=group, id=trait, file_id=path.parent.parent.name, path=str(path.resolve()), build=build,
                first_N=first_n if valid_n else "", tabix=Path(str(path)+".tbi").is_file(),
                size=stat.st_size,mtime_ns=stat.st_mtime_ns)
