#!/usr/bin/env python3
"""Create provisional review inputs for bootstrapping the PFI training flow."""
from __future__ import annotations

# Make pfi review inputs
# 🚩 Imports, paths, and shared inputs

import argparse
import math
import re
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd


def sql_string(value: object) -> str:
	return str(value).replace("'", "''")


def parquet_source(path: str) -> str:
	p = Path(path)
	if p.is_dir() or p.suffix != ".parquet":
		return sql_string(p / "**" / "*.parquet")
	return sql_string(p)


def norm_journal(x: object) -> str | None:
	if x is None or (isinstance(x, float) and math.isnan(x)):
		return None
	s = re.sub(r"[^a-z0-9]+", " ", str(x).lower())
	s = re.sub(r"\s+", " ", s).strip()
	return s or None


def norm_id(x: object) -> str | None:
	if x is None or pd.isna(x):
		return None
	s = str(x).strip()
	if not s or s.lower() in {"nan", "none", "<na>"}:
		return None
	if re.fullmatch(r"\d+\.0", s):
		s = s[:-2]
	return s


def article_key_from(df: pd.DataFrame) -> pd.Series:
	return df["pmid"].map(norm_id).combine_first(df["pmcid"].map(norm_id)).combine_first(df["doi"].map(norm_id))


def infer_domain_from_journal(journal: object) -> str:
	s = str(journal or "").lower()
	if any(k in s for k in ["public health", "epidemiol", "environment", "occupational", "health policy"]):
		return "public_health"
	if any(
		k in s for k in ["clinical", "medicine", "surgery", "oncology", "cardiol", "neurol", "pediatric", "infectious"]
	):
		return "clinical_science"
	if any(
		k in s for k in ["cell", "molecular", "genetic", "genomic", "immunol", "microbiol", "neuroscience", "biochem"]
	):
		return "basic_medical_research"
	if any(k in s for k in ["method", "informatics", "statistics", "bioinformatics", "data"]):
		return "methods_resource"
	return "other_biomedicine"


def clip5(x: float) -> int:
	return int(max(0, min(5, round(float(x)))))


def add_provisional_scores(df: pd.DataFrame) -> pd.DataFrame:
	if "word_count" not in df.columns:
		text = df.get("review_text_preview", pd.Series("", index=df.index)).fillna("").astype(str)
		df["word_count"] = text.str.split().str.len()
	if "sample_size_max" not in df.columns:
		df["sample_size_max"] = 0
	text = df.get("review_text_preview", pd.Series("", index=df.index)).fillna("").astype(str).str.lower()

	text_flags = {
		"has_new_discovery_language": r"\b(?:novel|new|first|discover|identified|demonstrate|showed|revealed)\b",
		"has_replication": r"\b(?:replication|replicated|validated|validation|reproduced)\b",
		"has_method_innovation": r"\b(?:method|algorithm|model|pipeline|tool|protocol|assay|platform|sequencing|framework)\b",
		"has_external_validation": r"\b(?:external validation|independent cohort|validation cohort|held-out|test set)\b",
		"has_sensitivity_analysis": r"\b(?:sensitivity analysis|robustness|subgroup analysis|stratified analysis)\b",
		"has_trial_registration": r"\b(?:clinicaltrials\.gov|trial registration|registered trial)\b",
		"has_ethics": r"\b(?:ethics approval|institutional review board|informed consent)\b",
		"has_data_availability": r"\b(?:data availability|available from|deposited|repository|accession)\b",
		"has_randomized": r"\b(?:randomized|randomised|randomization|randomisation|clinical trial)\b",
		"has_meta_analysis": r"\b(?:meta-analysis|systematic review|pooled analysis)\b",
		"has_large_resource_language": r"\b(?:biobank|database|registry|atlas|genome-wide|nationwide|multi-center|multicenter|large-scale)\b",
		"has_open_science_language": r"\b(?:open source|code availability|github|software|publicly available)\b",
		"has_code_availability": r"\b(?:code availability|github|source code|software package)\b",
	}
	for c, pattern in text_flags.items():
		if c not in df.columns or pd.to_numeric(df[c], errors="coerce").fillna(0).sum() == 0:
			df[c] = text.str.contains(pattern, regex=True, na=False).astype(int)

	for c in df.columns:
		if c.startswith("has_"):
			df[c] = pd.to_numeric(df[c], errors="coerce").fillna(0).clip(0, 1)
	wc = pd.to_numeric(df.get("word_count"), errors="coerce").fillna(0)
	ss = pd.to_numeric(df.get("sample_size_max"), errors="coerce").fillna(0)
	ss_log = np.log1p(ss)
	ss_scaled = 5 * (ss_log - ss_log.min()) / (ss_log.max() - ss_log.min() + 1e-9)

	df["new_results"] = [
		clip5(1 + 2.5 * a + 1.0 * b + 0.5 * c)
		for a, b, c in zip(
			df.get("has_new_discovery_language", 0), df.get("has_replication", 0), wc.ge(1000).astype(int)
		)
	]
	df["new_methods"] = [
		clip5(1 + 2.2 * a + 1.2 * b + 0.8 * c)
		for a, b, c in zip(
			df.get("has_method_innovation", 0),
			df.get("has_external_validation", 0),
			df.get("has_sensitivity_analysis", 0),
		)
	]
	df["new_guidelines"] = [
		clip5(0.5 + 1.5 * a + 1.0 * b + 1.0 * c)
		for a, b, c in zip(
			df.get("has_trial_registration", 0), df.get("has_ethics", 0), df.get("has_data_availability", 0)
		)
	]
	df["big_impact"] = [
		clip5(1 + 1.5 * a + 1.0 * b + 0.5 * c)
		for a, b, c in zip(df.get("has_randomized", 0), df.get("has_meta_analysis", 0), ss_scaled)
	]
	df["big_use"] = [
		clip5(1 + 1.6 * a + 0.9 * b + 0.8 * c)
		for a, b, c in zip(
			df.get("has_large_resource_language", 0),
			df.get("has_open_science_language", 0),
			df.get("has_code_availability", 0),
		)
	]
	df["claim_evidence_gap"] = [
		clip5(2.5 - 0.6 * a - 0.5 * b - 0.4 * c)
		for a, b, c in zip(
			df.get("has_replication", 0), df.get("has_external_validation", 0), df.get("has_sensitivity_analysis", 0)
		)
	]

	score = (
		0.25 * df["new_results"] / 5 * 100
		+ 0.25 * df["new_methods"] / 5 * 100
		+ 0.10 * df["new_guidelines"] / 5 * 100
		+ 0.20 * df["big_impact"] / 5 * 100
		+ 0.20 * df["big_use"] / 5 * 100
		- 0.15 * df["claim_evidence_gap"] / 5 * 100
	)
	df["paper_score"] = score.clip(0, 100).round(1)
	df["score_source_note"] = "provisional_auto_score_needs_manual_review"
	return df


def main():
    import hashlib
    import json
    import uuid
    from make_pfi_training_dataset import parquet_source, normalize_rank_file, norm_id
    p = argparse.ArgumentParser(description='Blind review export with a separate private identity key and real rank provenance.')
    for name in ('master', 'blinded', 'features', 'journal_rank', 'out_csv', 'out_xlsx', 'key_out', 'summary_out'):
        p.add_argument('--' + name, required=True)
    p.add_argument('--n', type=int, default=1000)
    p.add_argument('--seed', type=int, default=1)
    p.add_argument('--min_text_chars', type=int, default=300)
    p.add_argument('--max_scan_rows', type=int, default=200000)
    p.add_argument('--threads', type=int, default=4)
    p.add_argument('--high_anchor_csv')
    p.add_argument('--low_anchor_csv')
    a = p.parse_args()
    if min(a.n, a.max_scan_rows, a.threads) < 1:
        p.error('n, max_scan_rows and threads must be positive')
    paths = [Path(getattr(a, n)).resolve() for n in ('out_csv','out_xlsx','key_out','summary_out')]
    if len(set(paths)) != len(paths):
        raise ValueError('Review outputs and private key must have different paths')
    for path in paths:
        path.parent.mkdir(parents=True, exist_ok=True)
    rank_out = Path(a.key_out).with_suffix('.rank.parquet')
    rank = normalize_rank_file(a.journal_rank, rank_out)
    con = duckdb.connect()
    con.execute(f'PRAGMA threads={a.threads}')
    con.register('rank_table', rank)
    # Read text only from the pre-blinded corpus. Never substitute master text.
    q = f"""SELECT coalesce(CAST(m.pmid AS VARCHAR),CAST(m.pmcid AS VARCHAR),CAST(m.doi AS VARCHAR)) article_key,
        CAST(m.pmid AS VARCHAR) pmid, CAST(m.pmcid AS VARCHAR) pmcid, CAST(m.doi AS VARCHAR) doi,
        m.journal, b.blinded_text
        FROM read_parquet('{parquet_source(a.master)}',union_by_name=true) m
        JOIN read_parquet('{parquet_source(a.blinded)}',union_by_name=true) b
        ON coalesce(CAST(m.pmid AS VARCHAR),CAST(m.pmcid AS VARCHAR),CAST(m.doi AS VARCHAR)) =
           coalesce(CAST(b.pmid AS VARCHAR),CAST(b.pmcid AS VARCHAR),CAST(b.doi AS VARCHAR))
        WHERE length(b.blinded_text)>={a.min_text_chars}
        LIMIT {a.max_scan_rows}"""
    df = con.execute(q).fetchdf()
    con.close()
    from make_pfi_training_dataset import norm_journal
    df['journal_key'] = df.journal.map(norm_journal)
    df = df.merge(rank[['journal_key']], on='journal_key', how='inner', validate='many_to_one')
    if df.article_key.isna().any() or df.article_key.duplicated().any():
        raise ValueError('Master/blinded join must have one row per article_key')
    anchors = {}
    for path, label in ((a.high_anchor_csv,'high'),(a.low_anchor_csv,'low')):
        if not path:
            continue
        rows = pd.read_csv(path, dtype=str)
        if 'article_key' not in rows:
            from make_pfi_training_dataset import article_key_from
            for col in ('pmid','pmcid','doi'):
                if col not in rows: rows[col] = None
            rows['article_key'] = article_key_from(rows)
        for key in rows.article_key.map(norm_id).dropna():
            if key in anchors and anchors[key] != label:
                raise ValueError('Conflicting high/low anchor: ' + key)
            anchors[key] = label
    missing = set(anchors) - set(df.article_key)
    if missing:
        raise ValueError(f'{len(missing)} anchors absent from bounded eligible blinded corpus; increase --max_scan_rows or correct inputs')
    forced = df[df.article_key.isin(anchors)]
    if len(forced) > a.n:
        raise ValueError('More anchors than requested review rows')
    rest = df[~df.article_key.isin(anchors)]
    chosen = pd.concat([forced, rest.sample(min(a.n-len(forced),len(rest)),random_state=a.seed)])
    if chosen.empty:
        raise ValueError('No blinded texts matched the real rank file')
    chosen = chosen.sample(frac=1,random_state=a.seed).reset_index(drop=True)
    chosen['review_id'] = [uuid.uuid4().hex for _ in range(len(chosen))]
    def redact(row):
        text = str(row.blinded_text)
        for field in ('journal','pmid','pmcid','doi'):
            value = norm_id(row[field])
            if value:
                text = re.sub(r'(?<!\w)' + re.escape(value) + r'(?!\w)', '[redacted]', text, flags=re.I)
        return text
    review = pd.DataFrame({'review_id': chosen.review_id, 'blinded_text': chosen.apply(redact,axis=1),
                           'paper_score': '', 'review_notes': ''})
    key = chosen[['review_id','article_key','pmid','pmcid','doi','journal']].copy()
    key['anchor_type'] = chosen.article_key.map(anchors).fillna('')
    review.to_csv(a.out_csv,index=False)
    review.to_excel(a.out_xlsx,index=False)
    key.to_csv(a.key_out,index=False)
    Path(a.key_out).chmod(0o600)
    summary = dict(schema='pfi-blind-review-v2', n=len(review), bounded_scan_rows=a.max_scan_rows,
                   seed=a.seed, rank_input=str(Path(a.journal_rank).resolve()),
                   rank_sha256=hashlib.sha256(Path(a.journal_rank).read_bytes()).hexdigest(),
                   text_source=str(Path(a.blinded).resolve()), key_private=True,
                   scores='blank_for_review', anchors_private=len(forced))
    Path(a.summary_out).write_text(json.dumps(summary,indent=2)+'\n')
    print(f'Wrote {len(review)} blinded review records and a separate private key')


# Write a simple Excel review workbook from the paper-score CSV.
# 🚩 Imports, paths, and shared inputs

import csv
import datetime as dt
import zipfile
from xml.sax.saxutils import escape


def col_name(n: int) -> str:
	out = ""
	while n:
		n, r = divmod(n - 1, 26)
		out = chr(65 + r) + out
	return out


def cell_ref(row: int, col: int) -> str:
	return f"{col_name(col)}{row}"


def is_number(value: str) -> bool:
	return bool(re.fullmatch(r"-?(?:\d+|\d+\.\d+)", value or ""))


def sheet_xml(rows: list[list[str]], sheet_name: str) -> str:
	max_cols = max((len(r) for r in rows), default=1)
	max_rows = max(len(rows), 1)
	dim = f"A1:{cell_ref(max_rows, max_cols)}"
	width = {
		1: 12,
		2: 14,
		3: 22,
		4: 12,
		5: 10,
		6: 38,
		7: 24,
		8: 20,
		9: 12,
		10: 12,
		11: 12,
		18: 12,
		19: 30,
		20: 80,
	}
	cols = "".join(
		f'<col min="{i}" max="{i}" width="{width.get(i, 12)}" customWidth="1"/>' for i in range(1, max_cols + 1)
	)
	body = []
	for r_idx, row in enumerate(rows, 1):
		cells = []
		for c_idx in range(1, max_cols + 1):
			value = row[c_idx - 1] if c_idx <= len(row) else ""
			ref = cell_ref(r_idx, c_idx)
			if r_idx > 1 and is_number(value):
				cells.append(f'<c r="{ref}"><v>{value}</v></c>')
			else:
				cells.append(f'<c r="{ref}" t="inlineStr"><is><t>{escape(value)}</t></is></c>')
		body.append(f'<row r="{r_idx}">{"".join(cells)}</row>')
	return f'''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"
 xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">
  <dimension ref="{dim}"/>
  <sheetViews><sheetView workbookViewId="0"><pane xSplit="4" ySplit="1" topLeftCell="E2" activePane="bottomRight" state="frozen"/><selection pane="bottomRight" activeCell="E2" sqref="E2"/></sheetView></sheetViews>
  <cols>{cols}</cols>
  <sheetData>{"".join(body)}</sheetData>
</worksheet>'''


def write_xlsx(csv_path: Path, xlsx_path: Path, sheet_name: str) -> None:
	with csv_path.open("r", encoding="utf-8-sig", newline="") as f:
		rows = [row for row in csv.reader(f)]
	xlsx_path.parent.mkdir(parents=True, exist_ok=True)
	now = dt.datetime.now(dt.UTC).replace(microsecond=0).isoformat().replace("+00:00", "Z")
	files = {
		"[Content_Types].xml": """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
  <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
  <Default Extension="xml" ContentType="application/xml"/>
  <Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>
  <Override PartName="/xl/worksheets/sheet1.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>
  <Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>
  <Override PartName="/docProps/core.xml" ContentType="application/vnd.openxmlformats-package.core-properties+xml"/>
  <Override PartName="/docProps/app.xml" ContentType="application/vnd.openxmlformats-officedocument.extended-properties+xml"/>
</Types>""",
		"_rels/.rels": """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>
  <Relationship Id="rId2" Type="http://schemas.openxmlformats.org/package/2006/relationships/metadata/core-properties" Target="docProps/core.xml"/>
  <Relationship Id="rId3" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/extended-properties" Target="docProps/app.xml"/>
</Relationships>""",
		"docProps/core.xml": f"""<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<cp:coreProperties xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties" xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:dcterms="http://purl.org/dc/terms/" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">
  <dc:creator>PFI pipeline</dc:creator>
  <cp:lastModifiedBy>PFI pipeline</cp:lastModifiedBy>
  <dcterms:created xsi:type="dcterms:W3CDTF">{now}</dcterms:created>
  <dcterms:modified xsi:type="dcterms:W3CDTF">{now}</dcterms:modified>
</cp:coreProperties>""",
		"docProps/app.xml": """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Properties xmlns="http://schemas.openxmlformats.org/officeDocument/2006/extended-properties" xmlns:vt="http://schemas.openxmlformats.org/officeDocument/2006/docPropsVTypes">
  <Application>PFI pipeline</Application>
</Properties>""",
		"xl/workbook.xml": f'''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">
  <sheets><sheet name="{escape(sheet_name)}" sheetId="1" r:id="rId1"/></sheets>
</workbook>''',
		"xl/_rels/workbook.xml.rels": """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet1.xml"/>
  <Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>
</Relationships>""",
		"xl/styles.xml": """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">
  <fonts count="1"><font><sz val="11"/><name val="Calibri"/></font></fonts>
  <fills count="1"><fill><patternFill patternType="none"/></fill></fills>
  <borders count="1"><border/></borders>
  <cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>
  <cellXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/></cellXfs>
</styleSheet>""",
		"xl/worksheets/sheet1.xml": sheet_xml(rows, sheet_name),
	}
	with zipfile.ZipFile(xlsx_path, "w", compression=zipfile.ZIP_DEFLATED) as z:
		for name, data in files.items():
			z.writestr(name, data)


def export_excel_cli() -> None:
	ap = argparse.ArgumentParser()
	ap.add_argument("--csv", required=True)
	ap.add_argument("--xlsx", required=True)
	ap.add_argument("--sheet_name", default="TrainingData")
	args = ap.parse_args()
	write_xlsx(Path(args.csv), Path(args.xlsx), args.sheet_name)
	print(f"Wrote review xlsx: {args.xlsx}")


if __name__ == "__main__":
    import sys
    if sys.argv[1:2] == ["write-review-xlsx"]:
        del sys.argv[1]
        export_excel_cli()
    else:
        main()
