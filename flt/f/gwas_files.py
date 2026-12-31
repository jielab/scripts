"""Resolve formatted GWAS files without changing logical trait IDs."""
from pathlib import Path
import re


def candidates(common, trait):
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", trait):
        raise ValueError(f"Invalid GWAS identifier: {trait!r}")
    ids = [trait]
    if not trait.endswith(".EUR"):
        ids.append(trait + ".EUR")
    return tuple(Path(common) / name / "gwas" / (name + ".gz") for name in ids)


def resolve_gwas(common, trait, *, required=True):
    """Use the unsuffixed input first. An existing malformed file must fail QC."""
    paths = candidates(common, trait)
    for path in paths:
        if path.is_file():
            return path
    if required:
        raise FileNotFoundError(f"Missing GWAS for {trait}. Checked " + " and ".join(map(str, paths)))
    # Plan-only and optional-component discovery call is_file() on this path.
    return paths[0]
