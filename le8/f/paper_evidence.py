"""Recover selected aggregate estimates from native, losslessly packed LE8 workbooks."""
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile

import pandas as pd


# Exact source names prevent accidental publication of participant-level outputs.
SOURCES = {
    "c1.incident.csv": "incident_association",
    "c2.individual_genetic_decomposition.csv": "pgs_decomposition",
    "c2.dandelion_mr_integration.csv": "dandelion_mr",
    "c3.coloc_summary.csv": "coloc",
    "c3.pgs_observed_coloc_triangulation.csv": "pgs_coloc",
    "c4.mediation_all.csv": "mediation",
    "c2.subanalysis_status.csv": "c2_status",
    "c2.individual_genetic_decomposition_status.csv": "pgs_status",
    "c2.genetic_component_leadtime.csv": "pgs_leadtime",
    "c3.subanalysis_status.csv": "c3_status",
    "c4.focus.contrasts.csv": "panel_contrasts",
    "c4.focus.metrics.csv": "panel_metrics",
    "c4.focus.paired_proxy.csv": "proxy_contrasts",
    "c4.focus.deployed_concept_fidelity.csv": "pillar_fidelity",
    "c4.focus.fixed_panel_transfer.csv": "yang_transfer",
    "c4.focus.design_status.csv": "panel_status",
    "c5.cellulation_status.csv": "cell_status",
}


def extract(scope, layer, tables):
    found = {}
    for module in ("c1_correlate", "c2_cause", "c3_coloc", "c4_connect", "c5_cellulation"):
        for book in sorted((scope / module).glob("c[1-5].*.xlsx")):
            with ZipFile(book) as archive:
                if "le8/manifest.json" not in archive.namelist():
                    continue
                files = json.loads(archive.read("le8/manifest.json"))["files"]
                for source, entry in files.items():
                    name = Path(source).name
                    if name not in SOURCES:
                        continue
                    digest = entry["sha256"]
                    if name in found:
                        if found[name] != digest:
                            raise ValueError(f"Conflicting copies of {source} in {book}")
                        continue
                    data = archive.read(entry["part"])
                    if hashlib.sha256(data).hexdigest() != digest:
                        raise ValueError(f"Invalid checksum for {source} in {book}")
                    found[name] = digest
                    try:
                        frame = pd.read_csv(io.BytesIO(data))
                    except pd.errors.EmptyDataError:
                        frame = pd.DataFrame()
                    if set(frame.columns.str.lower() if len(frame.columns) else []) & {"eid", "participant_id", "person_id"}:
                        raise ValueError(f"Participant identifiers in aggregate {source}")
                    tables.setdefault(SOURCES[name], []).append(frame.assign(
                        layer=layer, source_file=source, source_book=book.name, source_sha256=digest))
                    placeholder = list(frame.columns) == ["note"] and frame["note"].eq("No rows were produced for this optional output.").all()
                    audit(tables, layer, source, "empty" if placeholder or frame.empty else "available",
                          0 if placeholder else len(frame))
    for name in SOURCES.keys() - found.keys():
        audit(tables, layer, name, "source absent", 0)


def audit(tables, layer, source, status, rows):
    tables.setdefault("evidence_status", []).append(pd.DataFrame([
        dict(layer=layer, source=source, status=status, rows=rows)]))
