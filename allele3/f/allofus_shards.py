#!/usr/bin/env python3
"""Checkpoint one sequential ANNOVAR pass, then normalize/query independent windows.

All of Us ANNOVAR hg38 is AF-only. Windows are storage units, not independent
replicates. Missing/zero AF, unreported alleles and uncallable genotypes cannot
be converted to counts. Original gzip restart replays the prefix; no random
access claim is made for the original .idx file.
"""
from __future__ import annotations

# Audit and compare an explicitly described All of Us site-summary table.
import argparse
from collections import Counter
import csv
from dataclasses import dataclass, field
from decimal import Decimal, InvalidOperation
import gzip
import hashlib
import json
import math
from pathlib import Path
import re

from analysis_integrity import identity, transactional


BASES = frozenset("ACGT")
PRIMARY = {str(i) for i in range(1, 23)} | {"X", "Y", "MT"}
MISSING = {"", ".", "na", "nan", "none", "null", "n/a"}
BUILDS = {"37": "GRCh37", "hg19": "GRCh37", "grch37": "GRCh37",
          "38": "GRCh38", "hg38": "GRCh38", "grch38": "GRCh38"}
ANNOVAR_COLUMNS = ["Chr", "Start", "End", "Ref", "Alt", "gvs_all_af", "gvs_max_af",
                   "gvs_afr_af", "gvs_amr_af", "gvs_eas_af", "gvs_eur_af", "gvs_mid_af",
                   "gvs_oth_af", "gvs_sas_af"]
ANNOVAR_POPULATIONS = {name: {"af": "gvs_" + name.lower() + "_af"}
                      for name in ("ALL", "AFR", "AMR", "EAS", "EUR", "MID", "OTH", "SAS")}
ALLELE_FIELDS = ["build", "chrom", "pos", "ref", "alt", "population", "AC", "AN", "AF",
                 "ref_AC", "af_source", "evidence", "count_supported", "min_ac", "reported_max_population_AF"]
SITE_FIELDS = ["build", "chrom", "pos", "ref", "population", "reported_alts", "n_reported_alts",
               "AN", "ref_AC", "n_alts_with_usable_counts", "n_alts_ac_ge_min",
               "count_supported_multi_alt", "n_alts_positive_AF", "frequency_supported_multi_alt",
               "reported_AF_sum", "reported_AF_sum_exceeds_one",
               "n_supported_bases_lower_bound", "at_least_three_bases_demonstrated",
               "evidence", "min_ac", "scope"]
TARGET_ALLELE_FIELDS = ["site_id", "family", "group", "target_alt", "match_status", "source_ref"] + ALLELE_FIELDS
QUERY_TARGET_FIELDS = ["site_id", "family", "group", "target_alts", "matched_target_alts",
                      "unreported_target_alts", "additional_reported_alts", "target_all_alts_count_supported",
                      "match_status", "source_ref"] + SITE_FIELDS


def apply_preset(args):
    """Use the user's actual ANNOVAR schema, preserving tab-separated blanks."""
    if getattr(args, "preset", None) is None:
        if not args.build:
            raise ValueError("An explicit --build or the verified ANNOVAR preset is required")
        return args
    if args.build and build_name(args.build) != "GRCh38":
        raise ValueError("annovar-allofus-hg38 requires GRCh38; it cannot relabel GRCh37")
    if args.delimiter != "tab" or args.coordinate_system not in {None, "1-based"}:
        raise ValueError("ANNOVAR preset requires tab fields and 1-based inclusive coordinates")
    if args.population or any((args.af_column, args.ac_column, args.an_column, args.ref_ac_column)):
        raise ValueError("ANNOVAR preset defines eight AF-only populations; do not override metric columns")
    if args.population_map and json.loads(args.population_map) != ANNOVAR_POPULATIONS:
        raise ValueError("ANNOVAR preset population mapping conflicts with the supplied mapping")
    for key, ordinary, exact in (("chrom_column", "chrom", "Chr"), ("pos_column", "pos", "Start"),
                                 ("ref_column", "ref", "Ref"), ("alt_column", "alt", "Alt"),
                                 ("end_column", None, "End")):
        if getattr(args, key) not in {ordinary, exact}:
            raise ValueError("ANNOVAR preset conflicts with --" + key.replace("_", "-"))
        setattr(args, key, exact)
    if args.columns and [x.strip().lstrip("#") for x in args.columns.split(",")] != ANNOVAR_COLUMNS:
        raise ValueError("ANNOVAR preset headerless order must exactly match the supplied 14-column schema")
    args.build, args.coordinate_system = "GRCh38", "1-based"
    args.population_map = json.dumps(ANNOVAR_POPULATIONS)
    args.max_af_column = "gvs_max_af"
    return args


def build_name(value):
    try:
        return BUILDS[str(value).lower()]
    except KeyError as exc:
        raise ValueError("Build must be explicitly 37/GRCh37/hg19 or 38/GRCh38/hg38") from exc


def chrom_name(value):
    c = str(value).strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    c = c.upper()
    if c in {"M", "MT"}:
        return "MT"
    if c.isdigit():
        return str(int(c))
    return c


def open_text(path):
    # Inspect only the two-byte magic; gzip and BGZF can both stream here.
    path = Path(path)
    with path.open("rb") as handle:
        compressed = handle.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt", encoding="utf-8-sig") if compressed else path.open(encoding="utf-8-sig")


def integer(raw, label, optional=False):
    raw = str(raw).strip()
    if optional and raw.lower() in MISSING:
        return None
    if raw.isdigit():
        return int(raw)
    try:
        value = Decimal(raw)
        if not value.is_finite() or value < 0 or value != value.to_integral_value():
            raise ValueError()
        return int(value)
    except (ValueError, InvalidOperation) as exc:
        raise ValueError(f"{label} must be a finite nonnegative integer: {raw!r}") from exc


def frequency(raw, label):
    if str(raw).strip().lower() in MISSING:
        return None
    try:
        value = float(raw)
    except (ValueError, TypeError) as exc:
        raise ValueError(f"Invalid {label}: {raw!r}") from exc
    if not math.isfinite(value) or not 0 <= value <= 1:
        raise ValueError(f"{label} must lie between zero and one: {raw!r}")
    return value


def split_line(line, delimiter):
    line = line.rstrip("\r\n")
    return line.split("\t") if delimiter == "tab" else line.split()


def populations(args):
    if args.population_map:
        if args.population or any((args.af_column, args.ac_column, args.an_column, args.ref_ac_column)):
            raise ValueError("Use --population-map OR --population and metric-column options")
        result = json.loads(args.population_map)
        if not isinstance(result, dict) or not result:
            raise ValueError("--population-map must be a nonempty JSON object")
    else:
        if not args.population:
            raise ValueError("Analysis requires --population and exact metric columns, or --population-map")
        result = {args.population: {k: v for k, v in dict(
            af=args.af_column, ac=args.ac_column, an=args.an_column, ref_ac=args.ref_ac_column).items() if v}}
    for name, mapping in result.items():
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name) or not isinstance(mapping, dict):
            raise ValueError("Invalid population label or mapping")
        if set(mapping) - {"af", "ac", "an", "ref_ac"} or any(not isinstance(v, str) or not v for v in mapping.values()):
            raise ValueError("Population mappings use only af/ac/an/ref_ac with exact column names")
        if bool(mapping.get("ac")) != bool(mapping.get("an")):
            raise ValueError("Count evidence requires both AC and AN columns")
        if not mapping.get("af") and not mapping.get("ac"):
            raise ValueError("Each population requires AF or AC/AN")
        if mapping.get("ref_ac") and not mapping.get("an"):
            raise ValueError("An explicit REF count requires the AC/AN mapping too")
        if len(mapping.values()) != len(set(mapping.values())):
            raise ValueError("Different metrics cannot refer to the same source column")
    return result


class Table:
    """Read a declared header or explicit headerless column sequence."""
    def __init__(self, path, args, required):
        self.path, self.args, self.required = path, args, set(required)
        self.columns = None

    def rows(self):
        explicit = [x.strip().lstrip("#") for x in self.args.columns.split(",")] if self.args.columns else None
        if explicit:
            self.validate_columns(explicit)
            self.columns = explicit
        with open_text(self.path) as handle:
            for number, line in enumerate(handle, 1):
                if not line.strip() or line.startswith("##"):
                    continue
                comment = line.startswith("#")
                values = split_line(line.lstrip("#") if comment else line, self.args.delimiter)
                if self.columns is None:
                    if comment and not self.required <= set(values):
                        continue
                    if not self.required <= set(values):
                        raise ValueError("No usable source header. Preview first, then supply --columns and exact column mappings")
                    self.validate_columns(values)
                    self.columns = values
                    continue
                if comment:
                    continue
                if values == self.columns:
                    continue
                if len(values) != len(self.columns):
                    raise ValueError(f"Source line {number}: {len(values)} fields, expected {len(self.columns)}")
                yield number, values
        if self.columns is None:
            raise ValueError("No source header or data found")

    def validate_columns(self, names):
        if not names or any(not x for x in names) or len(names) != len(set(names)):
            raise ValueError("Column names must be nonempty and unique")
        missing = self.required - set(names)
        if missing:
            raise ValueError("Missing mapped source columns: " + ",".join(sorted(missing)))


def vector(value, n, label):
    if str(value).strip().lower() in MISSING:
        return [None] * n
    parts = str(value).split(",")
    if len(parts) != n:
        raise ValueError(f"{label}: require one value per ALT, in the supplied ALT order")
    return parts


@dataclass(frozen=True)
class Metric:
    ac: int | None
    an: int | None
    af: float | None
    ref_ac: int | None
    af_source: str = field(compare=False)
    reported_max_af: float | None = None

    @property
    def counted(self):
        return self.ac is not None and self.an is not None and self.an > 0

    @property
    def evidence(self):
        if self.counted:
            return "reported_AC_AN"
        if self.an == 0:
            return "no_callable_alleles"
        return "frequency_only" if self.af is not None else "metrics_missing"


def decode_metrics(row, mappings, n_alts, tolerance, max_af_column=None):
    result = [{} for _ in range(n_alts)]
    max_afs = vector(row[max_af_column], n_alts, "maximum population AF") if max_af_column else [None] * n_alts
    max_afs = [frequency(value, "maximum population AF") if value is not None else None for value in max_afs]
    for population, mapping in mappings.items():
        an = integer(row[mapping["an"]], "AN", True) if mapping.get("an") else None
        ref_ac = integer(row[mapping["ref_ac"]], "REF_AC", True) if mapping.get("ref_ac") else None
        acs = vector(row[mapping["ac"]], n_alts, "AC") if mapping.get("ac") else [None] * n_alts
        afs = vector(row[mapping["af"]], n_alts, "AF") if mapping.get("af") else [None] * n_alts
        if ref_ac is not None and an is not None and ref_ac > an:
            raise ValueError("REF_AC exceeds AN")
        for i in range(n_alts):
            ac = integer(acs[i], "AC", True) if acs[i] is not None else None
            af = frequency(afs[i], "AF") if afs[i] is not None else None
            af_source = "reported" if af is not None else "missing"
            if ac is not None and an is not None:
                if ac > an or (ref_ac is not None and ac + ref_ac > an):
                    raise ValueError("Allele counts exceed AN")
                if an == 0 and af not in {None, 0.0}:
                    raise ValueError("Positive AF with AN=0")
                if an > 0:
                    if af is not None and abs(af - ac / an) > tolerance:
                        raise ValueError("Reported AF disagrees with AC/AN; check mapping or explicitly set rounding tolerance")
                    if af is None:
                        af, af_source = ac / an, "derived_from_reported_AC_AN"
            elif an == 0 and af not in {None, 0.0}:
                raise ValueError("Positive AF with AN=0")
            result[i][population] = Metric(ac, an, af, ref_ac, af_source, max_afs[i])
        # Check the original vector before excluding indels or other ALT
        # identities. Missing AC contributes no known lower bound, and the
        # explicit REF count is added once, not once per ALT.
        known_alt_sum = sum(m[population].ac for m in result if m[population].ac is not None)
        if an is not None and known_alt_sum + (ref_ac if ref_ac is not None else 0) > an:
            raise ValueError("Sum of original ALT counts plus explicit REF count exceeds AN")
    return result


class Site:
    def __init__(self, chrom, pos, ref):
        self.chrom, self.pos, self.ref = chrom, pos, ref
        self.alleles = {}

    def add(self, ref, alt, metrics):
        if ref != self.ref:
            raise ValueError(f"Conflicting REF at {self.chrom}:{self.pos}; no pooling across REF alleles")
        if alt in self.alleles:
            if metrics != self.alleles[alt]:
                raise ValueError(f"Conflicting duplicate ALT metrics at {self.chrom}:{self.pos}:{ref}>{alt}")
            return False
        self.alleles[alt] = metrics
        return True

    def validate(self, population, tolerance):
        mm = [values[population] for values in self.alleles.values()]
        ans = {m.an for m in mm if m.an is not None}
        if len(ans) > 1:
            raise ValueError(f"Inconsistent AN across ALTs at {self.chrom}:{self.pos}, population {population}")
        an = next(iter(ans), None)
        # A missing AN does not license pooling that row's AC/REF_AC with
        # another row's denominator, even when both have the same pop label.
        comparable = [m for m in mm if m.an is not None and m.an == an]
        refs = {m.ref_ac for m in comparable if m.ref_ac is not None}
        if len(refs) > 1:
            raise ValueError(f"Inconsistent explicit REF count at {self.chrom}:{self.pos}, population {population}")
        ref_ac = next(iter(refs), None)
        if an is not None and sum(m.ac or 0 for m in comparable) + (ref_ac or 0) > an:
            raise ValueError(f"Sum of distinct reported allele counts exceeds AN at {self.chrom}:{self.pos}, {population}")
        return mm, an, ref_ac


def allele_row(site, alt, population, build, minimum):
    m = site.alleles[alt][population]
    return dict(build=build, chrom=site.chrom, pos=site.pos, ref=site.ref, alt=alt,
                population=population, AC=m.ac, AN=m.an, AF=m.af, ref_AC=m.ref_ac,
                af_source=m.af_source, evidence=m.evidence,
                count_supported=int(m.ac >= minimum) if m.counted else None, min_ac=minimum,
                reported_max_population_AF=m.reported_max_af)


def site_row(site, population, build, minimum, tolerance):
    mm, an, ref_ac = site.validate(population, tolerance)
    counted = [m for m in mm if m.counted]
    supported = sum(m.ac >= minimum for m in counted)
    af_known = [m for m in mm if m.af is not None and m.an != 0]
    positive = sum(m.af > 0 for m in af_known)
    lower = supported + int(ref_ac is not None and an is not None and an > 0 and ref_ac >= minimum)
    evidence = "reported_AC_AN" if len(counted) == len(mm) else "mixed_counts_and_missing_metrics" if counted else "frequency_only" if af_known else "metrics_unavailable"
    return dict(build=build, chrom=site.chrom, pos=site.pos, ref=site.ref, population=population,
                reported_alts=",".join(sorted(site.alleles)), n_reported_alts=len(mm), AN=an, ref_AC=ref_ac,
                n_alts_with_usable_counts=len(counted), n_alts_ac_ge_min=supported,
                count_supported_multi_alt=1 if supported >= 2 else 0 if len(counted) == len(mm) else None,
                n_alts_positive_AF=positive,
                frequency_supported_multi_alt=1 if positive >= 2 else 0 if len(af_known) == len(mm) else None,
                reported_AF_sum=sum(m.af for m in af_known) if af_known else None,
                reported_AF_sum_exceeds_one=int(sum(m.af for m in af_known) > 1 + len(mm) * tolerance) if af_known else None,
                n_supported_bases_lower_bound=lower if counted else None,
                at_least_three_bases_demonstrated=int(lower >= 3) if counted else None,
                evidence=evidence, min_ac=minimum,
                scope="reported_summary_alleles_only; unreported_not_zero; REF_count_never_inferred")


def read_targets(path, declared_build, source_build):
    if build_name(declared_build) != source_build:
        raise ValueError("Target build differs from source build; no liftover is performed")
    targets = {}
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"chrom", "pos", "ref", "alts"}
        if not required <= set(reader.fieldnames or []):
            raise ValueError("Targets require chrom,pos,ref,alts; positions are 1-based")
        for row in reader:
            c, p, ref = chrom_name(row["chrom"]), integer(row["pos"], "target position"), row["ref"].upper()
            alts = tuple(row["alts"].upper().split(","))
            if c not in PRIMARY or p < 1 or ref not in BASES or not alts or len(alts) != len(set(alts)) or not set(alts) <= BASES - {ref}:
                raise ValueError("Targets must specify primary-chromosome 1-based SNVs with distinct DNA ALT bases")
            for name in ("build", "genome_build", "assembly", "target_build"):
                if row.get(name) and build_name(row[name]) != source_build:
                    raise ValueError("Target row build conflicts with the declared build")
            key = c, p
            normalized = dict(row, chrom=c, pos=p, ref=ref, alts=",".join(sorted(alts)),
                              site_id=row.get("site_id") or f"{c}:{p}:{ref}")
            if key in targets and targets[key] != normalized:
                raise ValueError(f"Conflicting/ambiguous duplicate target coordinate: {c}:{p}")
            targets[key] = normalized
    if not targets:
        raise ValueError("Empty targets table")
    return targets


def sort_key(key):
    c, p = key
    return (int(c) if c.isdigit() else {"X": 23, "Y": 24, "MT": 25}.get(c, 26), p)


class Writer:
    def __init__(self, path, fields):
        self.handle = gzip.open(path, "wt", newline="", compresslevel=3) if str(path).endswith(".gz") else open(path, "w", newline="")
        self.fields = fields
        self.writer = csv.DictWriter(self.handle, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        self.writer.writeheader()

    def write(self, row):
        self.writer.writerow({key: "NA" if row.get(key) is None else row.get(key, "NA") for key in self.fields})

    def close(self):
        self.handle.close()


def preview(args, out):
    with open_text(args.source) as handle:
        prefix = handle.read(args.preview_chars + 1)
    bounded = prefix[:args.preview_chars]
    lines = bounded.splitlines()[:args.preview_lines]
    records = [{"line": i + 1, "field_count": len(split_line(line, args.delimiter)), "text": line}
               for i, line in enumerate(lines)]
    data = dict(status="bounded_preview_only", declared_build=build_name(args.build),
                input=identity(args.source), delimiter=args.delimiter, lines=records,
                max_chars=args.preview_chars, max_lines=args.preview_lines,
                prefix_truncated=len(prefix) > args.preview_chars,
                prefix_sha256=hashlib.sha256(bounded.encode()).hexdigest(),
                schema="Inspect these fields; analysis never guesses AF/AC/AN or population columns",
                index_policy="Sequential reads only; an ANNOVAR .idx is not used as tabix",
                counts_policy="AF alone never supplies AC/AN; missing variants are not zero")
    (out / "preview.json").write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n")
    print("[allofus-preview] bounded prefix read; schema evidence is in preview.json", flush=True)
    return data


def target_outputs(out, targets, sites, mappings, args, build):
    aw, sw = Writer(out / "target_alleles.tsv", TARGET_ALLELE_FIELDS), Writer(out / "target_sites.tsv", QUERY_TARGET_FIELDS)
    matches = Counter()
    try:
        for key in sorted(targets, key=sort_key):
            target, site = targets[key], sites.get(key)
            expected = target["alts"].split(",")
            correct_ref = site is not None and site.ref == target["ref"]
            for population in mappings:
                common = {k: target.get(k, ".") for k in ("site_id", "family", "group")}
                common.update(build=build, chrom=key[0], pos=key[1], ref=target["ref"], population=population,
                              min_ac=args.min_ac, source_ref=site.ref if site else None)
                status = "coordinate_matched" if correct_ref else "reference_mismatch" if site else "not_in_summary"
                matched = [a for a in expected if correct_ref and a in site.alleles]
                unmatched = sorted(set(expected) - set(matched))
                summary = site_row(site, population, build, args.min_ac, args.af_tolerance) if correct_ref else {}
                metrics = [site.alleles[a][population] for a in matched] if correct_ref else []
                target_supported = int(all(m.ac >= args.min_ac for m in metrics)) if len(matched) == len(expected) and all(m.counted for m in metrics) else None
                sw.write(dict(common, **{k: v for k, v in summary.items() if k not in common},
                              target_alts=target["alts"], matched_target_alts=",".join(matched) or ".",
                              unreported_target_alts=",".join(unmatched) or ".",
                              additional_reported_alts=",".join(sorted(set(site.alleles) - set(expected))) if correct_ref else None,
                              target_all_alts_count_supported=target_supported, match_status=status))
                for alt in expected:
                    data = allele_row(site, alt, population, build, args.min_ac) if alt in matched else {}
                    match_status = "matched_" + data["evidence"] if data else "reference_mismatch" if site and not correct_ref else "not_in_summary"
                    matches[match_status] += 1
                    aw.write(common | data | dict(alt=alt, target_alt=alt, match_status=match_status))
    finally:
        aw.close(); sw.close()
    return dict(matches)


def analyze(args, out, build):
    mappings = populations(args)
    targets = read_targets(args.targets, args.targets_build, build) if args.mode == "targeted" else None
    coords = {"chrom": args.chrom_column, "pos": args.pos_column, "ref": args.ref_column, "alt": args.alt_column}
    if args.end_column:
        coords["end"] = args.end_column
    if args.build_column:
        coords["build"] = args.build_column
    required = set(coords.values()) | {name for mapping in mappings.values() for name in mapping.values()}
    if getattr(args, "max_af_column", None):
        required.add(args.max_af_column)
    table = Table(args.source, args, required)
    counters, sites, completed_chroms = Counter(), {}, set()
    current = None
    aw = Writer(out / "allofus_alleles.tsv.gz", ALLELE_FIELDS)
    sw = Writer(out / "allofus_sites.tsv.gz", SITE_FIELDS)

    def emit(site):
        if site is None:
            return
        for pop in mappings:
            summary = site_row(site, pop, build, args.min_ac, args.af_tolerance)
            sw.write(summary)
            counters["site_population_pairs"] += 1
            counters["count_supported_multi_alt_pairs"] += summary["count_supported_multi_alt"] == 1
            counters["frequency_supported_multi_alt_pairs"] += summary["frequency_supported_multi_alt"] == 1
            counters["AF_sum_exceeds_one_pairs"] += summary["reported_AF_sum_exceeds_one"] == 1
            for alt in sorted(site.alleles):
                aw.write(allele_row(site, alt, pop, build, args.min_ac))

    try:
        indices = None
        for line_number, values in table.rows():
            counters["source_rows"] += 1
            if args.progress_every and counters["source_rows"] % args.progress_every == 0:
                print(f"[allofus] scanned {counters['source_rows']:,} rows; retained {counters['unique_snv_alleles']:,} SNV alleles", flush=True)
            if indices is None:
                indices = {name: table.columns.index(name) for name in required}
            if args.build_column and build_name(values[indices[args.build_column]]) != build:
                raise ValueError(f"Source line {line_number}: row build conflicts with declared build")
            chrom = chrom_name(values[indices[args.chrom_column]])
            if chrom not in PRIMARY:
                counters["nonprimary_rows"] += 1
                continue
            raw_pos = integer(values[indices[args.pos_column]], f"position on line {line_number}")
            pos = raw_pos + int(args.coordinate_system == "0-based")
            if pos < 1:
                raise ValueError(f"Source line {line_number}: invalid coordinate")
            key = chrom, pos
            if targets is not None and key not in targets:
                continue
            counters["selected_coordinate_rows"] += 1
            ref = values[indices[args.ref_column]].upper()
            alts = values[indices[args.alt_column]].upper().split(",")
            if ref not in BASES or not any(a in BASES for a in alts):
                counters["selected_non_snv_rows"] += 1
                continue
            if len(alts) != len(set(alts)) or ref in alts:
                raise ValueError(f"Source line {line_number}: REF/ALT identity or duplicate ALT")
            if any(a not in BASES for a in alts):
                counters["selected_mixed_alt_rows"] += 1
                counters["excluded_non_snv_alts"] += sum(a not in BASES for a in alts)
            if args.end_column:
                end = integer(values[indices[args.end_column]], "end coordinate")
                if end != pos:
                    raise ValueError(f"Source line {line_number}: SNV end is not the expected one-base interval")
            row = {name: values[index] for name, index in indices.items()}
            decoded = decode_metrics(row, mappings, len(alts), args.af_tolerance, getattr(args, "max_af_column", None))
            if targets is not None:
                site = sites.setdefault(key, Site(chrom, pos, ref))
            else:
                if current is None or (current.chrom, current.pos) != key:
                    if current is not None:
                        if chrom == current.chrom and pos < current.pos:
                            raise ValueError("normalize requires position-sorted input")
                        if chrom != current.chrom:
                            completed_chroms.add(current.chrom)
                            if chrom in completed_chroms:
                                raise ValueError("normalize requires each chromosome to form one contiguous block")
                        emit(current)
                    current = Site(chrom, pos, ref)
                site = current
            for alt, metrics in zip(alts, decoded):
                if alt not in BASES:
                    continue
                added = site.add(ref, alt, metrics)
                counters["unique_snv_alleles" if added else "identical_duplicate_rows"] += 1
        if targets is None:
            emit(current)
        else:
            for key in sorted(sites, key=sort_key):
                emit(sites[key])
    finally:
        aw.close(); sw.close()
    if not counters["source_rows"]:
        raise ValueError("Source contains no data rows")
    match_counts = target_outputs(out, targets, sites, mappings, args, build) if targets is not None else None
    return dict(mode=args.mode, counts=dict(counters), target_match_counts=match_counts,
                n_targets=len(targets) if targets is not None else None,
                raw_output_scope="source SNVs at selected coordinates; target_*.tsv applies exact REF/ALT matches" if targets is not None else "all streamed primary-chromosome SNVs",
                target_reference_checks={
                    "matched_coordinates": sum(key in sites and sites[key].ref == target["ref"] for key, target in targets.items()),
                    "reference_mismatch_coordinates": sum(key in sites and sites[key].ref != target["ref"] for key, target in targets.items()),
                    "coordinates_not_in_summary": sum(key not in sites for key in targets),
                } if targets is not None else None,
                schema=dict(columns=table.columns, coordinates=coords, populations=mappings,
                            delimiter=args.delimiter, coordinate_system=args.coordinate_system))


@transactional("allofus_manifest.json", input_files=("source", "targets"))
def run(args):
    apply_preset(args)
    build = build_name(args.build)
    if args.min_ac < 1 or not math.isfinite(args.af_tolerance) or args.af_tolerance < 0:
        raise ValueError("min-ac must be positive and AF tolerance finite and nonnegative")
    if not 1 <= args.preview_chars <= 1048576 or not 1 <= args.preview_lines <= 1000 or args.progress_every < 0:
        raise ValueError("Invalid bounded preview or progress settings")
    if args.mode != "preview" and args.coordinate_system is None:
        raise ValueError("Analysis requires explicit --coordinate-system 1-based or 0-based")
    if args.mode == "targeted" and (not args.targets or not args.targets_build):
        raise ValueError("targeted requires --targets and --targets-build")
    if args.mode != "targeted" and (args.targets or args.targets_build):
        raise ValueError("Target inputs are only used in targeted mode")
    source_before = identity(args.source)
    target_before = identity(args.targets, full=True) if args.targets else None
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    result = preview(args, out) if args.mode == "preview" else analyze(args, out, build)
    if source_before != identity(args.source) or (args.targets and target_before != identity(args.targets, full=True)):
        raise ValueError("Input changed during analysis")
    manifest = dict(status="complete_descriptive_unverified", source=source_before, target=target_before,
                    build=build, build_verification="explicit declarations and any mapped row build; no liftover or reference FASTA verification",
                    settings=vars(args), analysis=result,
                    source_identity_policy="size and mtime only; the large source is not hashed or scanned a second time",
                    scan_policy="bounded prefix" if args.mode == "preview" else "one sequential full source pass; no idx/tabix random access",
                    inference="Descriptive source-summary evidence; populations remain separate; no gnomAD+AllofUs count pooling",
                    missingness="not_in_summary is unreported, never AC=0 or allele extinction; reporting/callability policy may be unknown",
                    ref_policy="REF count is used only if explicitly mapped; >=2 supported ALTs does not by itself demonstrate >=3 observed bases",
                    count_policy="Only reported, consistent AC/AN can establish AC thresholds; AF alone remains frequency evidence",
                    frequency_policy="Marginal AF values may have unverified callable denominators; sums above one are flagged, never renormalized or interpreted as a joint nucleotide distribution; gvs_max_af is a cross-population indicator, never a ninth population",
                    enrichment="Not estimated. Independent genome-wide enrichment requires an AllofUs eligible-site denominator, matching callability and covariates, and its own background model; gnomAD expected counts are not transferable",
                    independence="Cohort overlap and independent replication are not established")
    (out / "allofus_manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n")
    return manifest


def sites_parser():
    p = argparse.ArgumentParser(description='Audit and compare an explicitly described All of Us site-summary table.\n\nThe default mode previews a bounded prefix only. ``targeted`` makes one full\nsequential pass, retaining only requested coordinates. ``normalize`` explicitly\nstreams all primary-chromosome SNVs and requires chromosome-contiguous,\nposition-sorted input. An ANNOVAR .idx is never treated as a tabix index.\n\nNo sample-size assumption or AF-to-AC conversion is used. All ancestry metrics\nare selected by exact column names and remain separate. These are descriptive\nsummary-file comparisons, not an independent enrichment or selection test.\n')
    p.add_argument("--source", required=True, help="Local text/gzip summary; default mode reads only a bounded prefix")
    p.add_argument("--build", choices=tuple(BUILDS) + ("GRCh37", "GRCh38"), help="Required without a build-specific preset")
    p.add_argument("--preset", choices=("annovar-allofus-hg38",), help="User-provided 14-column tab-separated AF-only schema; GRCh38 and 1-based inclusive")
    p.add_argument("--out", required=True)
    p.add_argument("--mode", choices=("preview", "targeted", "normalize"), default="preview")
    p.add_argument("--preview-lines", type=int, default=12)
    p.add_argument("--preview-chars", type=int, default=65536)
    p.add_argument("--delimiter", choices=("tab", "whitespace"), default="tab")
    p.add_argument("--columns", help="Exact comma-separated column order for a headerless file; never guessed")
    p.add_argument("--chrom-column", default="chrom")
    p.add_argument("--pos-column", default="pos")
    p.add_argument("--end-column", help="Optional end; one-base SNV interval is checked")
    p.add_argument("--ref-column", default="ref")
    p.add_argument("--alt-column", default="alt")
    p.add_argument("--build-column", help="Optional per-row build; must agree with --build")
    p.add_argument("--coordinate-system", choices=("1-based", "0-based"), help="0-based positions are starts of half-open intervals")
    p.add_argument("--population", help="User-declared label for exactly the selected metric columns")
    p.add_argument("--af-column")
    p.add_argument("--ac-column")
    p.add_argument("--an-column")
    p.add_argument("--ref-ac-column", help="Optional actual REF allele count; never computed as AN minus displayed ALTs")
    p.add_argument("--population-map", help='JSON object, e.g. {"ALL":{"af":"AF"},"AFR":{"af":"AF_afr"}}; no automatic population aliases')
    p.add_argument("--targets", help="Existing TSV with chrom,pos,ref,alts and optional site_id/family/group/build")
    p.add_argument("--targets-build", choices=tuple(BUILDS) + ("GRCh37", "GRCh38"))
    p.add_argument("--min-ac", type=int, default=5)
    p.add_argument("--af-tolerance", type=float, default=1e-6, help="Absolute rounding tolerance for AF vs real AC/AN; never used to infer counts")
    p.add_argument("--progress-every", type=int, default=1000000)
    p.add_argument("--source-version", default="unverified", help="User-declared release; never inferred from filename or sample count")
    p.add_argument("--reporting-policy", default="unknown", help="Document source censoring/QC policy if known")
    return p


def sites_main(argv=None):
    args = sites_parser().parse_args(argv)
    run(args)
    print(f"[allofus] {args.mode} complete; output={Path(args.out).resolve()}", flush=True)


# Allofus shards
from contextlib import contextmanager
import fcntl
import os
import sys

from analysis_integrity import InputPath, atomic_json, check_output_paths, validate_manifest

VERSION = "allofus-annovar-shards-1"
LENGTHS38 = dict(zip([str(i) for i in range(1, 23)] + ["X", "Y", "MT"],
    [248956422,242193529,198295559,190214555,181538259,170805979,159345973,
     145138636,138394717,133797422,135086622,133275309,114364328,107043718,
     101991189,90338345,83257441,80373285,58617616,64444167,46709983,
     50818468,156040895,57227415,16569]))
POPS = tuple(ANNOVAR_POPULATIONS)
AF_COLUMNS = [ANNOVAR_POPULATIONS[p]["af"] for p in POPS]
WIDE_FIELDS = ["chrom", "pos", "ref", "alt", *AF_COLUMNS, "gvs_max_af"]
LOCUS_FIELDS = ["chrom", "pos", "ref", "reported_alts", "n_reported_alts"] + [
    name + "_" + pop for pop in POPS for name in ("n_known_AF", "n_positive_ALT", "reported_AF_sum")]
TARGET_FIELDS = ["site_id", "chrom", "pos", "ref", "alt", "requested_alt", "match_status",
                 "observed_in_target", "additional_reported_alt", "source_ref", *AF_COLUMNS,
                 "gvs_max_af", "build", "evidence"]
TARGET_SITE_FIELDS = ["site_id", "chrom", "pos", "ref", "target_alts", "source_ref", "match_status",
                      "reported_alts", "additional_reported_alts", "unreported_target_alts"] + [
    name + "_" + pop for pop in POPS for name in ("n_known_AF", "n_positive_ALT")] + ["build", "evidence"]
LIMITS = [
    "AF-only; no AC, AN, callable denominator, REF count or AC-threshold event is inferred.",
    "gvs_max_af is a cross-population maximum indicator, not a ninth population.",
    "Positive AF counts reported ALT identities; AF=0 may reflect rounding and is not proof of AC=0.",
    "Missing AF, an empty source window and an unreported allele are unavailable evidence, not extinction.",
    "Marginal AF values are not renormalized or treated as a joint nucleotide probability vector.",
    "X/Y/MT retain reported frequencies; no diploidy or sample-size assumption is made.",
    "Window metrics are descriptions; gnomAD AC>=5 O/E and its denominators are not transferred.",
]


def json_hash(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def chromosomes(value):
    if value == 'all':
        value = '1-22,X'
    if isinstance(value, (list, tuple)):
        tokens = value
    else:
        tokens = str(value).split(",")
    selected = []
    for token in tokens:
        token = str(token).strip()
        if re.fullmatch(r"\d+-\d+", token):
            a, b = map(int, token.split("-"))
            if not 1 <= a <= b <= 22: raise ValueError("Invalid chromosome range")
            selected.extend(str(i) for i in range(a, b+1))
        else:
            selected.append(chrom_name(token))
    if not selected or len(selected) != len(set(selected)) or not set(selected) <= set(LENGTHS38):
        raise ValueError("Select distinct canonical GRCh38 chromosomes, including X/Y/MT if required")
    return sorted(selected, key=lambda c: list(LENGTHS38).index(c))


def make_plan(source, chromosomes="1-22,X", window_bp=10000000, source_version="unverified"):
    """Build the fixed window plan without opening or stat-ing the large source."""
    selected = globals()["chromosomes"](chromosomes)
    if isinstance(window_bp, bool) or not isinstance(window_bp, int) or window_bp < 1:
        raise ValueError("window_bp must be a positive integer")
    shards = []
    for c in selected:
        for start in range(1, LENGTHS38[c]+1, window_bp):
            end = min(start+window_bp-1, LENGTHS38[c])
            shards.append(dict(id=f"chr{c}_{start:09d}_{end:09d}", chrom=c, start=start, end=end))
    value = dict(schema=VERSION, source=os.path.abspath(os.path.expanduser(str(source))), build="GRCh38",
                 coordinate_system="1-based_inclusive", chromosomes=selected, window_bp=window_bp,
                 source_version=source_version, source_columns=ANNOVAR_COLUMNS, populations=list(POPS),
                 chromosome_lengths={c:LENGTHS38[c] for c in selected}, shards=shards)
    value["plan_id"] = json_hash(value)
    return value


def write_plan(plan, out):
    out = Path(out)
    if out.resolve() == Path(plan["source"]).resolve(): raise ValueError("Plan cannot replace source")
    if out.exists():
        old = json.loads(out.read_text())
        if old != plan: raise ValueError("Existing window plan differs; use a new plan/output directory")
        return plan
    atomic_json(out, plan)
    return plan


def read_plan(path):
    result = json.loads(Path(path).read_text())
    expected = make_plan(result["source"], result["chromosomes"], result["window_bp"], result["source_version"])
    if result != expected: raise ValueError("Window plan identity/schema or canonical GRCh38 boundaries differ")
    return result


@contextmanager
def locked_output(out):
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with (out.parent/("."+out.name+".lock")).open("a") as lock:
        try: fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc: raise RuntimeError("Output is in use: "+str(out)) from exc
        out.mkdir(parents=True, exist_ok=True)
        yield out


def source_rows(source):
    args = argparse.Namespace(columns=None, delimiter="tab")
    table = Table(source, args, ANNOVAR_COLUMNS)
    for number, values in table.rows():
        if table.columns != ANNOVAR_COLUMNS:
            raise ValueError("The fixed ANNOVAR preset requires the exact provided 14-column order")
        yield number, values


def raw_path(out, shard):
    return Path(out)/"raw"/(shard["id"]+".tsv.gz")


def receipt_path(out, shard):
    return Path(out)/"receipts"/(shard["id"]+".json")


def validate_receipt(out, shard, plan, source_identity):
    r = json.loads(receipt_path(out, shard).read_text())
    if (r.get("schema") != VERSION or r.get("plan_id") != plan["plan_id"] or
            r.get("shard") != shard or r.get("source_identity") != source_identity):
        raise ValueError("Prepared shard receipt has incompatible provenance: "+shard["id"])
    if r.get("status") == "empty_no_reported_rows":
        if r.get("rows") != 0 or r.get("raw_identity") is not None:
            raise ValueError("Invalid empty-window receipt")
    elif r.get("status") == "complete":
        if r.get("rows", 0) <= 0 or identity(raw_path(out, shard)) != r.get("raw_identity"):
            raise ValueError("Prepared raw shard is missing or has changed: "+shard["id"])
    else:
        raise ValueError("Prepared shard is not complete")
    return r


def prepare(plan_path, out, progress_every=1000000):
    plan = read_plan(plan_path)
    source = Path(plan["source"])
    out = check_output_paths(out, (InputPath(plan_path), InputPath(source)))
    source_id = identity(source)
    if source_id.get("status") == "missing": raise ValueError("Missing ANNOVAR source")
    if progress_every < 0: raise ValueError("progress-every must be nonnegative")
    by_window = {(s["chrom"], (s["start"]-1)//plan["window_bp"]):s for s in plan["shards"]}
    print(f"[dataset] All of Us AF-only source={source}; windows={len(plan['shards'])}; populations={','.join(POPS)}", flush=True)
    print("[build-check] All of Us preset=GRCh38; 1-based inclusive; assembly declaration, no FASTA certification", flush=True)
    with locked_output(out):
        manifest_path = out/"prepare_manifest.json"
        if manifest_path.is_file():
            old = json.loads(manifest_path.read_text())
            if old.get("plan_id") != plan["plan_id"] or old.get("source_identity") != source_id:
                raise ValueError("Prepared cache belongs to different source/plan; use a new output directory")
        else: old = {}
        (out/"raw").mkdir(exist_ok=True); (out/"receipts").mkdir(exist_ok=True)
        completed = {}
        for shard in plan["shards"]:
            if receipt_path(out, shard).is_file():
                completed[shard["id"]] = validate_receipt(out, shard, plan, source_id)
        if old.get("status") == "complete":
            if len(completed) != len(plan["shards"]): raise ValueError("Completed preparation lost a window receipt")
            print(f"[allofus-prepare] reuse complete; {len(completed)} verified windows; source gzip not reopened", flush=True)
            return old
        state = dict(schema=VERSION, status="running", plan_id=plan["plan_id"], plan=plan,
                     source_identity=source_id, limits=LIMITS,
                     original_index="ANNOVAR .idx not used; no random-access guarantee",
                     restart="Replay original gzip prefix and validate source identity; reuse completed window outputs without rewriting them")
        atomic_json(manifest_path, state)
        counters = Counter(); previous_chrom = None; previous_pos = 0; closed = set()
        current = None; handle = None; temporary = None; current_rows = 0

        def finish():
            nonlocal handle, temporary, current_rows
            if current is None: return
            sid = current["id"]
            if sid in completed:
                if completed[sid]["rows"] != current_rows:
                    raise ValueError("Replayed row count differs from completed checkpoint: "+sid)
                counters["reused_nonempty_windows"] += 1
            else:
                handle.close(); handle = None
                os.replace(temporary, raw_path(out, current)); temporary = None
                r = dict(schema=VERSION, status="complete", plan_id=plan["plan_id"], shard=current,
                         source_identity=source_id, rows=current_rows, raw_identity=identity(raw_path(out, current)))
                atomic_json(receipt_path(out, current), r); completed[sid] = r
                counters["new_nonempty_windows"] += 1
            atomic_json(out/"checkpoint.json", dict(plan_id=plan["plan_id"], completed_windows=len(completed),
                last_completed=sid, source_rows_replayed=counters["source_rows"], restart_policy=state["restart"]))

        try:
            for number, values in source_rows(source):
                counters["source_rows"] += 1
                if progress_every and counters["source_rows"] % progress_every == 0:
                    print(f"[allofus-prepare] source rows={counters['source_rows']:,}; complete windows={len(completed)}", flush=True)
                c = chrom_name(values[0])
                if c not in LENGTHS38:
                    if current is not None:
                        finish(); current = None; current_rows = 0
                    counters["noncanonical_rows"] += 1; continue
                pos = integer(values[1], f"Start on source line {number}")
                if not 1 <= pos <= LENGTHS38[c]: raise ValueError(f"Coordinate outside canonical GRCh38 {c}: {pos}")
                if c != previous_chrom:
                    if c in closed: raise ValueError("Source chromosomes must form contiguous blocks")
                    if previous_chrom is not None: closed.add(previous_chrom)
                    previous_chrom, previous_pos = c, 0
                if pos < previous_pos: raise ValueError("Source positions must be sorted within chromosome")
                previous_pos = pos
                if c not in plan["chromosomes"]:
                    if current is not None:
                        finish(); current = None; current_rows = 0
                    counters["unselected_chromosome_rows"] += 1; continue
                shard = by_window[c, (pos-1)//plan["window_bp"]]
                if current is None or current["id"] != shard["id"]:
                    finish(); current, current_rows = shard, 0
                    if shard["id"] not in completed:
                        temporary = raw_path(out, shard).with_suffix(".gz.partial")
                        handle = gzip.open(temporary, "wt", encoding="utf-8", compresslevel=1, newline="")
                        handle.write("#"+"\t".join(ANNOVAR_COLUMNS)+"\n")
                current_rows += 1; counters["selected_rows"] += 1
                if handle is not None: handle.write("\t".join(values)+"\n")
            if not counters["source_rows"]: raise ValueError("Source contains no data rows")
            finish()
            if source_id != identity(source): raise ValueError("Source changed during preparation")
            for shard in plan["shards"]:
                if shard["id"] not in completed:
                    r = dict(schema=VERSION, status="empty_no_reported_rows", plan_id=plan["plan_id"], shard=shard,
                             source_identity=source_id, rows=0, raw_identity=None)
                    atomic_json(receipt_path(out, shard), r); completed[shard["id"]] = r
            state.update(status="complete", counts=dict(counters), n_windows=len(completed),
                         n_nonempty_windows=sum(r["rows"] > 0 for r in completed.values()))
            atomic_json(manifest_path, state)
            print(f"[allofus-prepare] complete rows={counters['source_rows']:,}; nonempty windows={state['n_nonempty_windows']}; empty windows mean no reported source rows", flush=True)
            return state
        except BaseException as exc:
            if handle is not None: handle.close()
            state.update(status="failed", error=str(exc), counts=dict(counters), completed_windows=len(completed))
            atomic_json(manifest_path, state)
            raise


def prepared_info(prepared_dir, shard_id=None):
    directory = Path(prepared_dir)
    m = json.loads((directory/"prepare_manifest.json").read_text())
    if m.get("status") != "complete" or m.get("schema") != VERSION:
        raise ValueError("Preparation must complete before independent normalization/query")
    plan = m["plan"]
    if plan != make_plan(plan["source"], plan["chromosomes"], plan["window_bp"], plan["source_version"]):
        raise ValueError("Preparation plan identity has changed")
    if m.get("plan_id") != plan["plan_id"]: raise ValueError("Preparation identity mismatch")
    if shard_id is None: return m, None, None
    selected = [s for s in plan["shards"] if s["id"] == shard_id]
    if len(selected) != 1: raise ValueError("Unknown shard ID")
    s = selected[0]
    return m, s, validate_receipt(directory, s, plan, m["source_identity"])


def value_text(value):
    return "NA" if value is None else str(value)


class BGZFWriter:
    def __init__(self, path, fields):
        import pysam
        self.path, self.fields = Path(path), fields
        self.handle = pysam.BGZFile(str(path), "wb")
        self.handle.write(("#"+"\t".join(fields)+"\n").encode())
        self.rows = 0
    def write(self, row):
        self.handle.write(("\t".join(value_text(row.get(k)) for k in self.fields)+"\n").encode())
        self.rows += 1
    def close(self):
        self.handle.close()
        if self.rows:
            import pysam
            pysam.tabix_index(str(self.path), seq_col=0, start_col=1, end_col=1, meta_char="#", zerobased=False, force=True)


def parse_snv(values, line_number):
    c = chrom_name(values[0]); pos = integer(values[1], "SNV Start")
    ref, alt = values[3].upper(), values[4].upper()
    if ref not in BASES or alt not in BASES: return None
    if ref == alt: raise ValueError(f"REF equals ALT on line {line_number}")
    if integer(values[2], "SNV End") != pos: raise ValueError("SNV Start and inclusive End differ")
    metrics = {col:frequency(values[ANNOVAR_COLUMNS.index(col)], col) for col in [*AF_COLUMNS, "gvs_max_af"]}
    return dict(chrom=c, pos=pos, ref=ref, alt=alt, **metrics)


def normalize_shard(prepared_dir, shard_id, out):
    m, shard, receipt = prepared_info(prepared_dir, shard_id)
    path = Path(out)/"manifest.json"
    if path.is_file():
        old = json.loads(path.read_text())
        if old.get("status") == "complete_descriptive_unverified":
            old = validate_manifest(out, require_evidence=True)
            if old.get("plan_id") != m["plan_id"] or old.get("shard") != shard or old.get("raw_identity") != receipt["raw_identity"]:
                raise ValueError("Normalized output belongs to a different prepared shard")
            print(f"[allofus-normalize] reuse {shard_id}", flush=True)
            return old
    return _normalize_shard(prepared_dir, shard_id, out)


@transactional("manifest.json", input_dirs=("prepared_dir",), input_prefixes=())
def _normalize_shard(prepared_dir, shard_id, out):
    m, shard, receipt = prepared_info(prepared_dir, shard_id)
    out = Path(out)
    print(f"[dataset] All of Us shard={shard_id}; source_rows={receipt['rows']}; AF-only", flush=True)
    print("[build-check] GRCh38 exact prepared window; 1-based SNVs; X/Y/MT remain frequency summaries", flush=True)
    aw = BGZFWriter(out/"wide_alleles.tsv.gz", WIDE_FIELDS)
    sw = BGZFWriter(out/"wide_loci.tsv.gz", LOCUS_FIELDS)
    counts = Counter(); per_pop = {p:Counter() for p in POPS}; locus = {}; current = None; previous = 0
    def emit():
        if not locus: return
        rows = sorted(locus.values(), key=lambda r:r["alt"])
        counts["snv_loci"] += 1
        summary = {k:rows[0][k] for k in ("chrom", "pos", "ref")}
        summary.update(reported_alts=",".join(r["alt"] for r in rows), n_reported_alts=len(rows))
        for pop, col in zip(POPS, AF_COLUMNS):
            known = [r[col] for r in rows if r[col] is not None]
            positive = sum(x > 0 for x in known)
            summary.update({"n_known_AF_"+pop:len(known), "n_positive_ALT_"+pop:positive,
                            "reported_AF_sum_"+pop:sum(known) if known else None})
            per_pop[pop]["loci"] += 1
            per_pop[pop]["loci_all_reported_AF_known"] += len(known) == len(rows)
            per_pop[pop]["loci_ge2_positive_ALT"] += positive >= 2
            per_pop[pop]["loci_ge3_positive_ALT"] += positive >= 3
            per_pop[pop]["loci_AF_sum_gt1"] += bool(known) and sum(known) > 1 + len(rows)*1e-6
            per_pop[pop]["positive_ALT_rows"] += positive
        for row in rows: aw.write(row)
        sw.write(summary)
    try:
        if receipt["rows"]:
            for number, values in source_rows(raw_path(prepared_dir, shard)):
                counts["source_rows"] += 1
                c = chrom_name(values[0]); pos = integer(values[1], "Start")
                if c != shard["chrom"] or not shard["start"] <= pos <= shard["end"] or pos < previous:
                    raise ValueError("Raw row violates its shard coordinate/order contract")
                previous = pos
                row = parse_snv(values, number)
                if row is None: counts["non_snv_rows"] += 1; continue
                key = c, pos
                if current != key:
                    emit(); locus = {}; current = key
                elif locus and next(iter(locus.values()))["ref"] != row["ref"]:
                    raise ValueError("Conflicting canonical SNV REF at the same coordinate")
                if row["alt"] in locus:
                    if locus[row["alt"]] != row: raise ValueError("Conflicting duplicate SNV frequency metrics")
                    counts["identical_duplicate_rows"] += 1
                else:
                    locus[row["alt"]] = row; counts["unique_snv_alleles"] += 1
            emit()
        if counts["source_rows"] != receipt["rows"]: raise ValueError("Raw shard row count differs from receipt")
    finally:
        aw.close(); sw.close()
    return dict(status="complete_descriptive_unverified", schema=VERSION, plan_id=m["plan_id"], shard=shard,
                source_identity=m["source_identity"], raw_identity=receipt["raw_identity"], counts=dict(counts),
                data_status="reported_snvs" if counts["unique_snv_alleles"] else "no_reported_snv_rows",
                populations={p:dict(v) for p,v in per_pop.items()}, build="GRCh38", evidence="frequency_only",
                cache_schema="one wide row per distinct SNV allele; one wide row per locus; never population-expanded genome-wide output",
                index_status="BGZF_tabix_1based" if counts["unique_snv_alleles"] else "no_index_for_empty_table",
                limits=LIMITS)


def read_normalized(normalized_root, shard, plan_id, source_identity):
    directory = Path(normalized_root)/shard["id"]
    m = validate_manifest(directory, require_evidence=True)
    if (m.get("schema") != VERSION or m.get("plan_id") != plan_id or m.get("shard") != shard
            or m.get("source_identity") != source_identity):
        raise ValueError("Normalized shard provenance differs: "+shard["id"])
    return directory, m


@transactional("manifest.json", input_files=("plan_path",), input_dirs=("normalized_root",), input_prefixes=())
def summarize(plan_path, normalized_root, out):
    plan = read_plan(plan_path); source_identity = None; totals = Counter(); pop_total = {p:Counter() for p in POPS}
    rows = []; receipts = []
    for shard in plan["shards"]:
        directory = Path(normalized_root)/shard["id"]
        m = validate_manifest(directory, require_evidence=True)
        if source_identity is None: source_identity = m.get("source_identity")
        directory, m = read_normalized(normalized_root, shard, plan["plan_id"], source_identity)
        totals.update(m["counts"])
        receipts.append(identity(directory/"manifest.json", full=True))
        for pop in POPS:
            pop_total[pop].update(m["populations"][pop])
            rows.append(dict(shard_id=shard["id"], chrom=shard["chrom"], start=shard["start"], end=shard["end"],
                             population=pop, data_status=m["data_status"], **m["populations"][pop]))
    fields = ["shard_id", "chrom", "start", "end", "population", "data_status", "loci", "loci_all_reported_AF_known",
              "loci_ge2_positive_ALT", "loci_ge3_positive_ALT", "loci_AF_sum_gt1", "positive_ALT_rows"]
    write_tsv(Path(out)/"population_window_summary.tsv", fields, rows)
    write_tsv(Path(out)/"population_summary.tsv", ["population", *fields[6:]],
              [dict(population=p, **v) for p,v in pop_total.items()])
    return dict(status="complete_descriptive_unverified", schema=VERSION, plan_id=plan["plan_id"],
                build="GRCh38", evidence="frequency_only", source_identity=source_identity,
                counts=dict(totals), n_windows=len(plan["shards"]), input_manifests=receipts,
                populations={p:dict(v) for p,v in pop_total.items()}, limits=LIMITS)


def write_tsv(path, fields, rows):
    op = gzip.open(path, "wt", newline="", compresslevel=3) if str(path).endswith(".gz") else Path(path).open("w", newline="")
    with op as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows: writer.writerow({k:value_text(row.get(k)) for k in fields})


@transactional("manifest.json", input_dirs=("prepared_dir", "normalized_root"), input_files=("targets_path",), input_prefixes=())
def query(prepared_dir, normalized_root, targets_path, out):
    m, _, _ = prepared_info(prepared_dir)
    plan = m["plan"]; targets = read_targets(targets_path, "GRCh38", "GRCh38")
    windows = {(s["chrom"], (s["start"]-1)//plan["window_bp"]):s for s in plan["shards"]}
    grouped = {}; unavailable = []; counts = Counter(); output = []; site_output = []; used = []
    for key,target in targets.items():
        shard = windows.get((key[0], (key[1]-1)//plan["window_bp"]))
        if shard is None or key[1] > shard["end"]:
            unavailable.append((target, "outside_prepared_windows"))
        else: grouped.setdefault(shard["id"], (shard, []))[1].append(target)

    def emit(target, records, state="queried"):
        requested = set(target["alts"].split(",")); source_refs = {r["ref"] for r in records}
        if len(source_refs) > 1: raise ValueError("Normalized cache has conflicting SNV references")
        source_ref = next(iter(source_refs), None)
        compatible = source_ref == target["ref"]
        if source_ref is not None and not compatible: state = "reference_mismatch"
        elif not records and state == "queried": state = "not_in_summary"
        reported = {r["alt"]:r for r in records} if compatible else {}
        all_alts = sorted(requested | set(reported))
        for alt in all_alts:
            r = reported.get(alt)
            known_metric = r is not None and any(r[col] is not None for col in AF_COLUMNS)
            status = ("matched_frequency_only" if known_metric else "matched_metrics_missing") if r else state if state != "queried" else "not_in_summary"
            output.append(dict(site_id=target["site_id"], chrom=target["chrom"], pos=target["pos"], ref=target["ref"],
                alt=alt, requested_alt=int(alt in requested), observed_in_target=int(alt in requested),
                additional_reported_alt=int(alt not in requested and r is not None), match_status=status,
                source_ref=source_ref, **({k:r[k] for k in [*AF_COLUMNS,"gvs_max_af"]} if r else {}),
                build="GRCh38", evidence="frequency_only" if known_metric else "metrics_missing" if r else "unavailable"))
            counts[status] += 1
        summary = dict(site_id=target["site_id"], chrom=target["chrom"], pos=target["pos"], ref=target["ref"],
            target_alts=target["alts"], source_ref=source_ref,
            match_status="matched_coordinate" if compatible else state,
            reported_alts=",".join(sorted(reported)) if compatible else None,
            additional_reported_alts=",".join(sorted(set(reported)-requested)) if compatible else None,
            unreported_target_alts=",".join(sorted(requested-set(reported))), build="GRCh38",
            evidence=("frequency_only" if any(r[col] is not None for r in reported.values() for col in AF_COLUMNS)
                      else "metrics_missing") if compatible else "unavailable")
        for pop,col in zip(POPS, AF_COLUMNS):
            summary["n_known_AF_"+pop] = sum(r[col] is not None for r in reported.values()) if compatible else None
            summary["n_positive_ALT_"+pop] = sum(r[col] is not None and r[col] > 0 for r in reported.values()) if compatible else None
        site_output.append(summary)

    import pysam
    for sid,(shard,items) in grouped.items():
        directory, nm = read_normalized(normalized_root, shard, plan["plan_id"], m["source_identity"])
        used.append(identity(directory/"manifest.json", full=True))
        if not nm["counts"].get("unique_snv_alleles", 0):
            for t in items: emit(t, [], "no_reported_snv_rows_in_window")
            continue
        path = directory/"wide_alleles.tsv.gz"
        with pysam.TabixFile(str(path)) as tabix:
            for target in sorted(items, key=lambda t:t["pos"]):
                records = []
                for line in tabix.fetch(target["chrom"], target["pos"]-1, target["pos"]):
                    values = line.split("\t")
                    if len(values) != len(WIDE_FIELDS): raise ValueError("Invalid normalized cache schema")
                    row = dict(zip(WIDE_FIELDS,values)); row["pos"] = integer(row["pos"], "cache position")
                    if row["pos"] != target["pos"]: continue
                    for col in [*AF_COLUMNS,"gvs_max_af"]: row[col] = frequency(row[col],col)
                    records.append(row)
                emit(target, records)
    for target,state in unavailable: emit(target, [], state)
    output.sort(key=lambda r:(*sort_key((r["chrom"],r["pos"])),r["alt"]))
    site_output.sort(key=lambda r:sort_key((r["chrom"],r["pos"])))
    write_tsv(Path(out)/"target_alleles.tsv.gz",TARGET_FIELDS,output)
    write_tsv(Path(out)/"target_sites.tsv",TARGET_SITE_FIELDS,site_output)
    return dict(status="complete_descriptive_unverified", schema=VERSION, plan_id=plan["plan_id"],
                build="GRCh38", evidence="frequency_only", target_count=len(targets), queried_windows=len(grouped),
                source_identity=m["source_identity"], source_manifest=identity(Path(prepared_dir)/"prepare_manifest.json",full=True),
                normalized_manifests=used, counts=dict(counts), targets=identity(targets_path,full=True), limits=LIMITS,
                target_flags="requested_alt/observed_in_target indicate the supplied candidate ALT list, not individual genotypes; additional_reported_alt means source-catalog ALT outside that list, not a new mutation",
                scan_policy="Only candidate windows and indexed exact positions; original billion-row gzip not opened")


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    q = sub.add_parser("plan", help="Create canonical GRCh38 windows without opening the source")
    q.add_argument("--source", required=True); q.add_argument("--out", required=True)
    q.add_argument("--chromosomes", default="1-22,X"); q.add_argument("--window-bp", type=int, default=10000000)
    q.add_argument("--source-version", default="unverified")
    q = sub.add_parser("prepare", help="One sequential gzip pass; persistent per-window checkpoints")
    q.add_argument("--plan", required=True); q.add_argument("--out", required=True)
    q.add_argument("--progress-every", type=int, default=1000000)
    q = sub.add_parser("normalize", help="Normalize a single completed raw window to indexed wide tables")
    q.add_argument("--prepared", required=True); q.add_argument("--shard", required=True); q.add_argument("--out", required=True)
    q = sub.add_parser("summarize", help="Require all normalized planned windows and aggregate small receipts")
    q.add_argument("--plan", required=True); q.add_argument("--normalized-root", required=True); q.add_argument("--out", required=True)
    q = sub.add_parser("query", help="Read only candidate positions from completed indexed wide windows")
    q.add_argument("--prepared", required=True); q.add_argument("--normalized-root", required=True)
    q.add_argument("--targets", required=True); q.add_argument("--out", required=True)
    return p


def main(argv=None):
    args = parser().parse_args(argv)
    if args.command == "plan":
        result = write_plan(make_plan(args.source,args.chromosomes,args.window_bp,args.source_version),args.out)
        print(json.dumps(dict(status="planned",plan_id=result["plan_id"],windows=len(result["shards"]))))
    elif args.command == "prepare": result = prepare(args.plan,args.out,args.progress_every)
    elif args.command == "normalize": result = normalize_shard(args.prepared,args.shard,args.out)
    elif args.command == "summarize": result = summarize(args.plan,args.normalized_root,args.out)
    else: result = query(args.prepared,args.normalized_root,args.targets,args.out)
    if args.command != "plan": print(json.dumps(dict(status=result["status"],counts=result.get("counts",{})),sort_keys=True))
    return 0


if __name__ == "__main__":
    import sys
    if sys.argv[1:2] == ["allofus-sites"]:
        del sys.argv[1]
        sites_main()
    else:
        raise SystemExit(main())
