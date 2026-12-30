"""Select the EUR rows of an existing family-split BRICS participant roster."""
import argparse
import gzip
import os
import tempfile
from pathlib import Path
import pandas as pd


def write_roster(source, destination):
    rows = pd.read_csv(source, sep="\t", usecols=["id", "role", "group_id", "ancestry"],
                       dtype=str, keep_default_na=False)
    roles = {"train", "tune", "calibration", "test"}
    if rows.id.duplicated().any() or rows.eq("").any().any() or set(rows.role) != roles:
        raise ValueError("Expected unique participants, complete annotations and all four roles")
    if rows.groupby("group_id").role.nunique().max() != 1:
        raise ValueError("Source families cross roles")
    selected = rows.loc[rows.ancestry.eq("EUR"), ["id", "role"]]
    if set(selected.role) != roles:
        raise ValueError("EUR roster has an empty development or test role")
    destination = Path(destination)
    if destination.suffix != ".gz":
        raise ValueError("Use a .tsv.gz output filename")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=destination.parent) as folder:
        tmp = Path(folder) / "roster.tsv.gz"
        selected.to_csv(tmp, sep="\t", index=False, compression="gzip")
        try:
            os.link(tmp, destination)
        except FileExistsError:
            with gzip.open(tmp, "rb") as proposed, gzip.open(destination, "rb") as existing:
                if proposed.read() != existing.read():
                    raise ValueError("Existing roster differs. Use a new output directory")
    return selected.role.value_counts().to_dict()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    print(write_roster(args.source, args.destination))
