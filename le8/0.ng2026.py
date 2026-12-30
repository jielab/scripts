#!/usr/bin/env python3
"""Offline preparation for 1.pQTL.sh. See 0.ng2026.url for aria2c input and access links."""
import argparse
import csv
import hashlib
import os
import re
import sys
import tempfile
from pathlib import Path
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("DIR_GWAS", "/work/sph-huangj/data/gwas")) / "prot/pQTL"


def verify(root):
    filename = None
    n = 0
    for line in (HERE / "0.ng2026.url").read_text(encoding="utf-8").splitlines():
        if line.startswith("  out="):
            filename = line.split("=", 1)[1]
        elif line.startswith("  checksum=sha-256="):
            if not filename or Path(filename).name != filename:
                raise ValueError("Invalid manifest entry")
            path = root / filename
            if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != line.split("=")[-1]:
                raise ValueError(f"Missing or different source file: {path}. Check 0.ng2026.url and the provider.")
            filename = None
            n += 1
    if n != 6:
        raise ValueError("Use the accompanying 0.ng2026.url with six public files")


def tsv(path, header, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def prepare(root, tmp):
    from openpyxl import load_workbook
    sys.path.insert(0, str(HERE / "f"))
    from pqtl_score import weights
    rows, skipped = [], []
    matching = set()
    # Keep distinct assays separate, including multiple aptamers for the same symbol.
    for dataset, platform in [("OPD000001", "SomaScan"), ("OPD000002", "Olink")]:
        book = load_workbook(root / f"{dataset}_{platform}_metadata.xlsx", read_only=True, data_only=True)
        try:
            data = iter(book["Scores"].values)
            cols = list(next(data))
            score, gene = cols.index("OmicsPred ID"), cols.index("Gene name(s)")
            names = {}
            for r in data:
                key = r[score]
                if key is None:
                    continue
                if key in names:
                    raise ValueError(f"Duplicate metadata ID {key}")
                names[key] = str(r[gene] or "").strip().upper()
        finally:
            book.close()
        (tmp / platform).mkdir()
        with ZipFile(root / f"{platform}_hm_GRCh38.zip") as arc:
            for item in sorted(arc.infolist(), key=lambda i: i.filename):
                if item.is_dir():
                    continue
                result = re.fullmatch(platform + r"/(OPGS[0-9]+)_hmPOS_GRCh38\.txt(?:\.gz)?", item.filename)
                if not result:
                    raise ValueError(f"Unexpected archive member {item.filename}")
                key = result.group(1)
                symbol = names.pop(key)
                target = tmp / item.filename
                target.write_bytes(arc.read(item))
                reason = ""
                if not re.fullmatch(r"[A-Z0-9_.-]+", symbol):
                    reason = "missing_or_multiple_gene_symbols"
                else:
                    sites = [(c, p, *sorted((u, v))) for c, p, u, v, _, _ in weights(target)]
                    if not sites:
                        reason = "no_usable_weights"
                    elif len(set(sites)) != len(sites):
                        reason = "duplicate_GRCh38_position_and_alleles"
                if reason:
                    skipped.append((platform, key, symbol, reason))
                    target.unlink()
                    continue
                rows.append(("OmicsPred", symbol, platform + "_" + key, item.filename, "GRCh38", "standard"))
                matching.add((symbol, "somalogic" if platform == "SomaScan" else "olink"))
        if names:
            raise ValueError(f"{len(names)} unaccounted metadata IDs in {dataset}")
    # Only use publication tables after candidate construction. No R2-based preselection.
    book = load_workbook(root / "NG2026_Supplementary_Tables.xlsx", read_only=True, data_only=True)
    try:
        ref = [(str(r[0]).upper(), float(r[2]), r[6]) for r in
               book["ST1"].iter_rows(min_row=2, max_col=7, values_only=True) if r[0]]
        if len(set(x[0] for x in ref)) != 94 or len(ref) != 94 or any(not 0 <= r[1] <= 1 for r in ref):
            raise ValueError("Unexpected ST1 records")
        if any((k, platform.lower()) not in matching for k, _, platform in ref):
            raise ValueError("Check ST1 symbol and platform mapping")
        fields = {}
        for r in book["ST8"].iter_rows(min_row=2, max_col=5, values_only=True):
            if r[1] is not None:
                fields.setdefault(str(r[1]), (r[3], r[4]))
        meta = [r for r in book["ST12"].iter_rows(min_row=2, max_col=4, values_only=True) if r[0]]
    finally:
        book.close()
    tsv(tmp / "published_R2.tsv", ["protein", "R2", "platform"], ref)
    tsv(tmp / "ST8_fields.tsv", ["exposure", "description", "category"], [(k, *v) for k,v in fields.items()])
    tsv(tmp / "ST12_GWAS.tsv", ["disease", "endpoint", "FinnGen_endpoint", "release"], meta)
    tsv(tmp / "OmicsPred_excluded.tsv", ["platform", "id", "symbol", "reason"], skipped)
    tsv(tmp / "weights.tsv", ["source", "protein", "platform", "file", "build", "format"], rows)
    print(f"{len(rows)} INTERVAL models for {len(set(r[1] for r in rows))} symbols, {len(skipped)} exclusions.")
    print(f"{len(ref)} published reference proteins, {len(fields)} ST8 exposure labels, {len(meta)} ST12 entries.")
    print("The ST8 list is a field dictionary. Fig6 requires separately authorised FinnGen data.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", nargs="?", type=Path, default=ROOT, help="directory containing the six aria2c files")
    root = p.parse_args().directory.expanduser().resolve()
    verify(root)
    with tempfile.TemporaryDirectory(dir=root, prefix=".ng2026-") as folder:
        tmp = Path(folder)
        prepare(root, tmp)
        # Do not overwrite curated mappings or a manifest supplemented with FinnGen weights.
        files = sorted((x for x in tmp.rglob("*") if x.is_file()), key=lambda x: x.name == "weights.tsv")
        for f in files:
            dst = root / f.relative_to(tmp)
            if dst.is_symlink() or dst.parent.is_symlink() or (dst.exists() and dst.read_bytes() != f.read_bytes()):
                raise FileExistsError(f"Existing, different or linked input {dst}. Use another directory.")
        for f in files:
            dst = root / f.relative_to(tmp)
            dst.parent.mkdir(exist_ok=True)
            if not dst.exists():
                os.link(f, dst)
        print("Inputs ready:", root)


if __name__ == "__main__":
    main()
