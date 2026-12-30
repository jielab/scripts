"""YGB individual scores published by gen/gen.sh under DIR_GWAS/SET/common."""
from pathlib import Path
import os


def gwas_root(data):
    return Path(os.getenv("DIR_GWAS", data / "gwas"))


def score_file(common, trait, method="csx", *, compressed=False):
    """Look up only the exact score name. Ignore weights, QC tables and status files."""
    path = Path(common) / trait / "pgs" / method / f"{trait}.{method}.pgs"
    gz = path.with_suffix(".pgs.gz")
    if path.is_file():
        if gz.is_file():
            raise ValueError(f"Two individual scores for {trait}: {path} and {gz}. Keep one.")
        return path
    if compressed or gz.is_file():
        return gz
    return path
