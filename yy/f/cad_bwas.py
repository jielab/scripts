"""Fit and publish the biomarker-wide history sensitivity analysis for one YY outcome."""
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from uuid import uuid4

HERE = Path(__file__).resolve().parent


def book_name(trait):
    return ("CAD" if trait == "cvd_cad" else trait) + "_BWAS.xlsx"


def scope(layers):
    return "_".join(layer for layer in ("prot", "met", "bbc") if layer in layers)


def published_book(root, trait, layers):
    base = root / trait / "bwas"
    if set(layers) != {"prot", "met", "bbc"}:
        base = base / scope(layers)
    return base / book_name(trait)


def plan_jobs(add, root, args, layers, env, trait, snapshot, parents, rbin):
    run = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "-" + uuid4().hex[:8]
    output = root / "tmp/bwas" / trait / run / "tables"
    private = root / "tmp/bwas" / trait / run
    source = args.ygb_phe.resolve()
    env = dict(env, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    key = "bwas." + trait + "."
    add(key+"prepare", [args.python, __file__, "prepare", trait, rbin, source, snapshot,
                        private, output], parents, env, 1)
    for layer in layers:
        add(key+layer, [rbin, HERE / "cad_bwas_scan.R", source / "Rdata" / (layer + ".rds"),
            private / "cohort_LOCAL_ONLY.tsv.gz", output / layer, layer, args.cores,
            args.random_draws, args.seed], [key+"prepare"], env, args.cores)
    add(key+"report", [args.python, __file__, "report", trait, output, ",".join(layers)],
        [key+layer for layer in layers], env, 1)
    return published_book(root, trait, layers)


def prepare(trait, r_bin, source, snapshot, private, output, *, incident=False):
    sys.path.insert(0, str(HERE.parents[1] / "0f"))
    from phenotype_date_io import (Definitions, choose_path, header, iter_rows,
                                   normal_code, stream_operations)
    if not snapshot.is_file():
        raise FileNotFoundError(f"{trait} AOD endpoint missing: {snapshot}")
    private.mkdir(parents=True, exist_ok=True, mode=0o700)
    output.mkdir(parents=True, exist_ok=True)
    # AOD publishes atomically. Read and fingerprint the same file even if YY is rerun.
    frozen = private / "endpoint_LOCAL_ONLY.tsv.gz"
    if not frozen.exists():
        try:
            os.link(snapshot, frozen)
        except OSError:
            shutil.copy2(snapshot, frozen)
    defs = Definitions(trait, source / "common", None)
    if not (source / "common/srd.lst").is_file():
        raise FileNotFoundError(source / "common/srd.lst")
    srd_rules = defs.local_patterns["srd"]
    srd_basis = "local" if srd_rules else "unmapped"
    match_srd = lambda code: defs.local_match("srd", code)
    maps = source / "common/first_occurrence_maps.tsv"
    if not srd_rules and trait != "cvd_cad" and maps.is_file():
        mapped = Definitions(trait, source / "common", maps)
        official_codes = mapped.official["srd"]
        if official_codes:
            srd_rules = sorted(official_codes)
            match_srd = official_codes.__contains__
            srd_basis = "official ICD-linked exact codes"
    has_srd = bool(srd_rules)
    if trait == "cvd_cad" and not has_srd:
        raise ValueError("Missing baseline CAD self-report definition")
    # Revascularisation supports prior CAD. It cannot establish a prior MI.
    # Use direct trait-coded operations elsewhere; never borrow CAD context.
    direct_op = defs.local_patterns["opcs4"] if trait not in ("cvd_cad", "mi") else []
    op_pattern = (defs.procedure_pattern if trait == "cvd_cad" else
                  "|".join(f"(?:{pat.upper().replace('.', '')})" for pat in direct_op))
    srd = source / "rap/srd.tab.gz"
    cols = [s for s in (header(srd) if has_srd else []) if re.fullmatch(r"(?:participant\.)?p?20002_i0(?:_a\d+)?", s)]
    if has_srd and not cols:
        raise ValueError(f"No UKB field 20002 instance 0 in {srd}")
    with gzip.open(private / "srd_LOCAL_ONLY.tsv.gz", "wt") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["eid", "srd_hit", "srd_code_present"])
        for _, row in (iter_rows(srd) if has_srd else ()):
            tokens = [normal_code("srd", x) for col in cols for x in row[col].split("|") if x.strip()]
            writer.writerow([row["eid"], int(any(match_srd(x) for x in tokens)),
                             int(any(x.isdecimal() for x in tokens))])
    # The published AOD procedure field only covers participants ascertained by another source.
    # Include dated procedures for anyone, including hospital-CAD-free controls.
    raw, status = choose_path("auto", source, "hesin_oper") if op_pattern else (None, "not_applicable")
    raw_info = {"status": status}
    with gzip.open(private / "operations_LOCAL_ONLY.tsv.gz", "wt") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["eid", "day"])
        if raw is not None:
            class Dates:
                def writerow(self, row):
                    if row[1] == ("opcs4_context" if trait == "cvd_cad" else "opcs4") and (incident or row[3]):
                        writer.writerow([row[0], row[3]])
            stream_operations(raw, defs, Dates(), raw_info)
    subprocess.run([r_bin, HERE / "cad_bwas_cohort.R", source, frozen, private, output,
                    op_pattern or "not_applicable", trait, str(int(has_srd)), *(["incident"] if incident else [])], check=True)
    manifest = dict(trait=trait, srd_available=has_srd, snapshot=str(snapshot), snapshot_sha256=sha256(frozen), srd=str(srd),
                    srd_fields=cols, srd_basis=srd_basis, srd_patterns=srd_rules,
                    opcs4_pattern=op_pattern, hesin_oper=str(raw) if raw else None,
                    raw_operations=raw_info, source_files={})
    inputs = [source / "Rdata/all.rds", source / "common/srd.lst"]
    if srd_basis.startswith("official"): inputs.extend([maps, source/"common/fod.lst", source/"common/fod.each.lst"])
    if has_srd: inputs.append(srd)
    if op_pattern: inputs.extend([source / "Rdata/opcs4.code0.rds", source / "Rdata/opcs4.date0.rds"])
    if direct_op: inputs.append(source / "common/opcs4.lst")
    for p in inputs + ([raw] if raw else []):
        manifest["source_files"][str(p)] = {"bytes": p.stat().st_size, "mtime_ns": p.stat().st_mtime_ns}
    (output / "sources.json").write_text(json.dumps(manifest, indent=2))


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def report(trait, output, layers):
    import pandas as pd
    def read(path):
        return pd.read_csv(path, sep="\t", keep_default_na=False, na_values=["NA"])
    results = {}
    for table in ("estimates", "contrasts", "random_controls", "cohort_flow", "assays"):
        results[table] = pd.concat([read(output / layer / (table + ".tsv")) for layer in layers])
    focus = results["contrasts"]
    primary = focus.loc[(focus.model == "basic") & (focus.contrast == "C-A")].copy()
    keys = ["layer", "marker"]
    estimates = results["estimates"].loc[results["estimates"].model == "basic"]
    for arm in ("A", "B", "C"):
        cols = ["N", "events", "HR", "HR_low", "HR_high", "q_BH"]
        side = estimates.loc[estimates.arm == arm, keys + cols].rename(columns={c: f"{c}_{arm}" for c in cols})
        primary = primary.merge(side, on=keys, validate="one_to_one")
    random_cols = ["valid_draws", "requested_draws", "random_mean", "random_p025", "random_p975", "observed_minus_random_mean"]
    primary = primary.merge(results["random_controls"][keys + random_cols], on=keys, validate="one_to_one")
    results["priority_markers"] = primary.loc[primary.priority.notna()].copy()
    counts = []
    for layer, panel in primary.groupby("layer", sort=False):
        fitted = panel.loc[panel.delta_logHR.notna()]
        sig_a = fitted.q_BH_A.lt(.05)
        sig_c = fitted.q_BH_C.lt(.05)
        counts.append(dict(layer=layer, attempted=len(panel), estimable_A_and_C=len(fitted),
                           significant_A=int(sig_a.sum()), significant_C=int(sig_c.sum()),
                           significant_both=int((sig_a & sig_c).sum()), significant_A_only=int((sig_a & ~sig_c).sum()),
                           significant_C_only=int((~sig_a & sig_c).sum()), direction_reversed=int(fitted.direction_reversed.sum()),
                           paired_change_q_lt_05=int(fitted.q_paired_BH.lt(.05).sum()),
                           markers_with_all_random_refits=int(fitted.valid_draws.eq(fitted.requested_draws).sum())))
    results["panel_summary"] = pd.DataFrame(counts)
    results["source_counts"] = read(output / "source_counts.tsv")
    sources = json.loads((output / "sources.json").read_text())
    has_srd = sources["srd_available"]
    has_op = bool(sources["opcs4_pattern"])
    results["methods"] = pd.DataFrame([
        ("Trait", trait), ("Run", output.parent.name if output.name=="tables" else output.name), ("Assays", ", ".join(layers)),
        ("Endpoint", f"First post-baseline hospital ICD-10 {trait} event through each participant's YY censor date."),
        ("A", f"No hospital ICD-10 {trait} on or before baseline; valid follow-up." + (" Baseline self-report extract row required." if has_srd else "")),
        ("B", "A excluding the mapped condition reported at the initial assessment (UKB 20002 i0)." if has_srd else "B equals A. No trait-specific self-report mapping."),
        ("C", "B excluding dated prior GP evidence" + (" or a mapped procedure." if has_op else ". No procedure used for this endpoint.")),
        ("Family dependence", "Uncertainty is paired by participant; related participants are not clustered by family in this analysis."),
        ("Self-report mapping", sources["srd_basis"]), ("Self-report codes", " | ".join(sources["srd_patterns"])), ("OPCS4 prefix regex", sources["opcs4_pattern"]),
        ("GP coverage", "The recorded GP dates do not establish observation or registration coverage for participants without a GP record for this outcome."),
        ("Model", "Efron Cox per marker; age, sex, deprivation, PC1, PC2 and a separate baseline hazard per assessment centre. Marker SD from A, before history exclusions."),
        ("Priority sensitivity", "On the same complete-case subset, refit the basic model and add baseline lipid medication, BMI, physical activity, smoking and sleep scores. No full LE8 composite in the primary model."),
        ("Contrasts", "Later arm minus earlier arm on the log-HR scale. Paired participant-level sandwich variance from the difference in individual dfbeta contributions. C-A is primary."),
        ("Multiplicity", "BH by assay and arm for marker associations, by assay and contrast for the basic panel's paired changes. Other models are descriptive."),
        ("Random controls", "From each marker's A sample, remove at random exactly the C exclusion counts separately for events and non-events. Refit the identical model in each draw. Priority markers use at least 100 draws. Reference quantiles describe the variation under random removal."),
        ("Scope", f"Documented baseline {trait}. Other cardiovascular conditions and undiagnosed disease fall outside this definition."),
        ("Endpoint SHA-256", sources["snapshot_sha256"])
    ], columns=["item", "detail"])
    # Report B-to-C separately: this is the evidence added after baseline self-report.
    inc = results["contrasts"].query('model=="basic" and contrast=="C-B" and priority==priority')
    interpretation = "Increment beyond initial self-report" if has_srd else "B equals A (no mapped self-report)"
    results["increment_after_srd"] = inc.assign(baseline_self_report=interpretation)
    results["priority_sensitivity"] = results["contrasts"].query('priority==priority and model!="basic" and model!="rank_sensitivity_after_failed_basic" and contrast=="C-A"').copy()
    results["random_after_srd"] = pd.concat([read(output / layer / "random_after_srd.tsv") for layer in layers])
    results["random_after_srd"]["baseline_self_report"] = interpretation
    failures = primary.loc[primary.delta_logHR.isna(),keys + ["status"]].rename(columns={"status":"basic_status"})
    ranked = focus.query('model=="rank_sensitivity_after_failed_basic" and contrast=="C-A"')
    results["unstable_markers"] = failures.merge(ranked[keys + ["delta_logHR","delta_low","delta_high","status"]],on=keys,how="left")
    results["methods"].loc[len(results["methods"])] = ["Unstable fits", "Nonconstant markers with a failed primary contrast get a sensitivity fit on baseline inverse-normal midranks. These estimates are displayed separately and excluded from primary FDR counts. Failed random fits are retried on the same sample starting at zero."]
    results["methods"].loc[len(results["methods"])] = ["Priority models", "Additional models isolate baseline lipid medication on the sensitivity-complete sample and stratify by reported baseline use. Between-stratum differences are descriptive. C-B random draws match events and non-events within B."]
    final = output / book_name(trait)
    with pd.ExcelWriter(final, engine="openpyxl") as book:
        for name in ("methods", "source_counts", "cohort_flow", "panel_summary", "priority_markers", "increment_after_srd", "priority_sensitivity", "random_after_srd", "unstable_markers", "contrasts", "estimates", "random_controls", "assays"):
            results[name].to_excel(book, sheet_name=name, index=False)
            ws = book.sheets[name]
            ws.freeze_panes = "C2"
            ws.auto_filter.ref = ws.dimensions
    # Keep concurrent workspaces private, including previously queued plans.
    root = output.parents[4] if output.name == "tables" else output.parents[3]
    parent = published_book(root, trait, layers).parent
    parent.mkdir(exist_ok=True, parents=True)
    # Atomically publish a complete workbook even when other runs execute concurrently.
    with tempfile.NamedTemporaryFile(dir=parent, suffix=".xlsx", delete=False) as temp:
        with final.open("rb") as inp:
            shutil.copyfileobj(inp, temp)
    os.replace(temp.name, parent / final.name)
    print(f"Completed {parent / final.name}", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "prepare":
        prepare(sys.argv[2], sys.argv[3], *map(Path, sys.argv[4:]))
    elif sys.argv[1] == "report":
        report(sys.argv[2], Path(sys.argv[3]), sys.argv[4].split(","))
    else:
        raise SystemExit("Expected prepare or report")
