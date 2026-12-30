"""Collect completed history-classification and ten-year risk evaluations."""
import argparse
from pathlib import Path
import tempfile
import os
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--analysis-root", type=Path, required=True)
    parser.add_argument("--Y", default="cvd_cad")
    parser.add_argument("--biom", default="met,bbc,prot")
    args = parser.parse_args()
    tables = {"history_twins": [], "fit_test": [], "study_status": []}
    for trait in args.Y.split(","):
        for view in args.biom.split(","):
            book = args.analysis_root / trait / "main/c1_timing_twins" / (view+".xlsx")
            with pd.ExcelFile(book) as data:
                if "history_twins" not in data.sheet_names:
                    raise ValueError(f"{book} lacks history_twins. Rerun yy.sh run for this trait and assay.")
                for name, frames in tables.items():
                    if name in data.sheet_names:
                        frames.append(data.parse(name).assign(trait=trait, assay=view))
    dest = args.analysis_root / "paper" / "history_twins.xlsx"
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        path = Path(tmp) / dest.name
        with pd.ExcelWriter(path) as writer:
            for name, frames in tables.items():
                if frames:
                    pd.concat(frames, ignore_index=True).to_excel(writer, sheet_name=name, index=False)
        os.replace(path, dest)
    print(dest)


if __name__ == "__main__":
    main()
