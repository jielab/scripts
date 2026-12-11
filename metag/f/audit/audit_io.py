"""Publish complete diagnostic tables so a killed worker leaves a readable partial report."""
from pathlib import Path

from read_diagnostics import write_rows as write_tsv


def write_rows(path, fields, data):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + '.tmp')
    try:
        write_tsv(tmp, fields, data)
        tmp.replace(path)
    finally:
        tmp.unlink(missing_ok=True)
