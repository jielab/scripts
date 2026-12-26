#!/usr/bin/env python3
"""Sample llm review batch"""
from __future__ import annotations

# Sample llm review batch
import argparse, json
from pathlib import Path
import duckdb


# 🚩 Project utilities
import importlib.util as _module_util
import sys as _module_sys
from pathlib import Path as _ModulePath

_common_name = "pfi_common"
if _common_name not in _module_sys.modules:
	_spec = _module_util.spec_from_file_location(_common_name, _ModulePath(__file__).with_name("0.common.py"))
	_common = _module_util.module_from_spec(_spec)
	_module_sys.modules[_common_name] = _common
	_spec.loader.exec_module(_common)
else:
	_common = _module_sys.modules[_common_name]
parquet_expr = _common.parquet_expr


def main():
	ap = argparse.ArgumentParser()
	ap.add_argument("--blinded", required=True)
	ap.add_argument("--features", required=True)
	ap.add_argument("--out", required=True)
	ap.add_argument("--n", type=int, default=1000)
	ap.add_argument("--seed", type=int, default=1)
	args = ap.parse_args()
	con = duckdb.connect()
	b = parquet_expr(args.blinded)
	df = con.execute(
		f"SELECT coalesce(CAST(article_id AS VARCHAR), CAST(pmid AS VARCHAR), CAST(pmcid AS VARCHAR)) AS article_id, year, coalesce(domain,'unknown') AS domain, coalesce(blinded_text, model_text, full_text, abstract, title, '') AS blinded_text FROM read_parquet('{b}', hive_partitioning=1) WHERE length(coalesce(blinded_text, model_text, full_text, abstract, title, ''))>500 USING SAMPLE reservoir({args.n} ROWS) REPEATABLE ({args.seed})"
	).df()
	con.close()
	Path(args.out).parent.mkdir(parents=True, exist_ok=True)
	with open(args.out, "w", encoding="utf-8") as f:
		for _, r in df.iterrows():
			f.write(json.dumps(r.to_dict(), ensure_ascii=False) + "\n")
	print(f"Wrote {len(df)} records to {args.out}")


# Create simple audit tables for strongly favored/unfavored PFI outliers.
# 🚩 audit_outliers_author_institution

import re
import pandas as pd
import pyarrow.parquet as pq


def read_any(path):
	p = Path(path)
	if not p.exists():
		raise SystemExit(f"ERROR: fairness file missing: {p}")
	if p.suffix.lower() == ".parquet":
		return pq.read_table(p).to_pandas()
	return pd.read_csv(p, low_memory=False)


def audit_outliers():
	ap = argparse.ArgumentParser()
	ap.add_argument("--fairness", required=True)
	ap.add_argument("--out_dir", required=True)
	args = ap.parse_args()
	df = read_any(args.fairness)
	out = Path(args.out_dir)
	out.mkdir(parents=True, exist_ok=True)
	if "fairness_z" in df.columns:
		df["fairness_z"] = pd.to_numeric(df["fairness_z"], errors="coerce")
	else:
		df["fairness_z"] = 0
	if "fairness_category" not in df.columns:
		df["fairness_category"] = "fair"
	df.sort_values("fairness_z", ascending=False).head(1000).to_csv(out / "top_favored_outliers.csv", index=False)
	df.sort_values("fairness_z", ascending=True).head(1000).to_csv(out / "top_unfavored_outliers.csv", index=False)
	if "famous_institution_proxy" in df.columns:
		inst = (
			df.groupby("fairness_category", dropna=False)
			.agg(n=("fairness_category", "size"), famous_institution_rate=("famous_institution_proxy", "mean"))
			.reset_index()
		)
		inst.to_csv(out / "famous_institution_proxy_by_fairness_category.csv", index=False)
	if "journal_title" in df.columns:
		top = df[df["fairness_category"].astype(str).str.contains("strongly_unfair_favored", na=False)]
		top.groupby("journal_title", dropna=False).size().reset_index(name="n_strong_favored").sort_values(
			"n_strong_favored", ascending=False
		).head(200).to_csv(out / "strong_favored_by_journal.csv", index=False)
	print(f"OK: wrote outlier audit tables to {out}")


if __name__ == "__main__":
    import sys
    if sys.argv[1:2] == ["audit-outliers-author-institution"]:
        del sys.argv[1]
        audit_outliers()
    else:
        main()
