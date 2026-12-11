"""Resolve the selected GWAS releases and cheaply check their format.sh inputs."""
import csv
import gzip
import math
import re
from pathlib import Path

ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
COLUMNS = set("SNP CHR POS EA NEA EAF N BETA SE P".split())
OUTCOME_COLUMNS = ("id", "label", "family", "type", "panel", "cohort",
                   "overlap_protocol", "study_n", "measure", "positive", "independent_key", "release_id")


def table(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def gwas_common(root, group, outcome_common="", exposure_common="", covariate_common=""):
    override = {"brain": outcome_common, "flt": exposure_common, "covs": covariate_common}.get(group)
    return Path(override) if override else Path(root)/("main" if group == "brain" else group)/"common"


def gwas_path(root, group, trait, outcome_common="", exposure_common="", covariate_common=""):
    if not all(ID.fullmatch(value) for value in (group, trait)):
        raise ValueError(f"Invalid GWAS group or ID: {group}/{trait}")
    return gwas_common(root, group, outcome_common, exposure_common, covariate_common)/trait/"gwas"/f"{trait}.gz"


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
        gwas_path(root, "brain", row["id"], common)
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
        unregistered = sorted(p.parent.parent.name for p in deployed.glob("*/gwas/*.gz")
                              if p.name == p.parent.parent.name + ".gz" and nonempty(p)
                              and p.parent.parent.name not in ids)
        if unregistered:
            raise ValueError("Supply --outcomes with metadata for deployed IDs: " + ", ".join(unregistered))
        rows = [r for r in rows if nonempty(gwas_path(root, "brain", r["id"], common))]
    if not rows:
        raise ValueError(f"No outcomes selected for {panel} under {gwas_common(root, 'brain', common)} with registry {path}")
    return rows


def nonempty(path):
    return path.is_file() and path.stat().st_size > 0


def inspect_gwas(root, group, trait, outcome_common="", exposure_common="", covariate_common=""):
    path = gwas_path(root, group, trait, outcome_common, exposure_common, covariate_common)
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
    first_n = first[header.index("N")]
    try:
        valid_n = math.isfinite(float(first_n)) and float(first_n) > 0
    except ValueError:
        valid_n = False
    jma = path.with_suffix(".jma.cojo")
    return dict(group=group, id=trait, path=str(path), build=build,
                first_N=first_n if valid_n else "", tabix=Path(str(path)+".tbi").is_file(),
                cojo_jma=jma.is_file() and jma.stat().st_size > 0,
                cojo_ldr=path.with_suffix(".ldr.cojo").is_file(),
                cojo_marker=path.with_suffix(".cojo.done").is_file(),
                clumps=path.with_suffix(".clumps").is_file())
