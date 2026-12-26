#!/usr/bin/env python3
"""Independent human-read validation with BWA-MEM2.

Use --scope candidates to check the existing human split FASTQs without the
original raw reads; use --scope full to screen all original reads and compare
against committed assignments. Every selected record is validated, with mates
kept together. Candidate-only support cannot measure missed human reads.

A human-only GRCh38 reference establishes *human compatibility*. For a stricter
species-specific check, align to a competitive human+chimp+gorilla reference and
set --contig-regex to the prefix used for human contigs (for example '^hs_').
"""
from __future__ import annotations

# Independent human QC alignment, separate from production split semantics.
import json
import mmap
import os
from pathlib import Path
import re
import subprocess
import threading
import time

from common import atomic_json, file_state, sha256
from fastq_stream import fragments, new_digest, update_digest
from species_split import _cigar_metrics, _pair_positive, _stop_process, host_context

__all__ = ["screen_human_fastqs", "host_context", "_pair_positive", "_sam_positive"]


def _sam_positive(fields, context):
    flag = int(fields[1])
    if flag & 0x4:
        return False, {"mapped": False, "mapq": int(fields[4]), "aligned_fraction": 0.0, "identity": 0.0}
    rname = fields[2]
    # GRCh38 no-alt includes the viral chrEBV decoy. Retain its competition,
    # but do not count alignments to this decoy as human evidence.
    excluded = (rname in context.get("exclude_contigs", ["chrEBV", "NC_007605.1"]) or
                (context["contig_regex"] is not None and re.search(context["contig_regex"], rname) is None))
    mapq = int(fields[4])
    aligned, consumed = _cigar_metrics(fields[5])
    sequence = fields[9]
    read_length = len(sequence) if sequence != "*" else consumed
    if read_length <= 0:
        raise RuntimeError("Primary SAM alignment has no query length")
    aligned_fraction = aligned / read_length
    nm = None
    for field in fields[11:]:
        if field.startswith("NM:i:"):
            nm = int(field[5:])
            break
    if nm is None:
        raise RuntimeError("Primary BWA-MEM2 SAM record lacks NM:i tag")
    identity = max(0.0, 1.0 - nm / max(1, aligned))
    positive = (not excluded and context["min_mapq"] <= mapq < 255 and
                aligned_fraction >= context["min_aligned_fraction"] and
                identity >= context["min_identity"])
    return positive, {"mapped": True, "mapq": mapq,
                      "aligned_fraction": aligned_fraction, "identity": identity}


def screen_human_fastqs(cfg, sample, out, expected_fragments, *, expected_digest=None, limit=0,
                       input_sources=None, evidence_database=None):
    """Align a single-end or paired FASTQ stream to the configured host reference.

    Returns a one-byte-per-fragment call file. Bit 0 means R1 passed thresholds,
    bit 1 means R2 passed thresholds. The SAM itself is not retained. Optional
    input_sources streams multiple candidate bins through ONE aligner process;
    all sources must use the same single/paired mode.
    """
    context = host_context(cfg)
    if not context["enabled"]:
        return None
    if isinstance(expected_fragments, bool) or not isinstance(expected_fragments, int) or expected_fragments < 1:
        raise ValueError("expected_fragments must be a positive integer")
    sources = list(input_sources) if input_sources is not None else [sample]
    if not sources or any(not source.get("r1") for source in sources):
        raise ValueError("Host-screen input sources must contain R1 paths")
    paired = sample.get("r2") is not None
    if any(bool(source.get("r2")) != paired for source in sources):
        raise ValueError("Host-screen sources cannot mix single-end and paired-end inputs")
    if limit and len(sources) != 1:
        raise ValueError("A fragment limit is only supported for a single host-screen input")
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    calls_path = out / "human-host-calls.bin"
    seen_path = out / ".human-host-seen.bin"
    for path in (calls_path, seen_path):
        if path.exists() or path.is_symlink():
            raise RuntimeError(f"Refusing to overwrite host-screen state: {path}")
    evidence = None
    evidence_rows = []
    if evidence_database is not None:
        import sqlite3
        evidence_path = Path(evidence_database)
        if evidence_path.exists():
            raise RuntimeError(f"Refusing to overwrite alignment evidence: {evidence_path}")
        evidence = sqlite3.connect(str(evidence_path))
        evidence.execute("PRAGMA journal_mode=OFF")
        evidence.execute("PRAGMA synchronous=OFF")
        evidence.execute("CREATE TABLE alignments (ordinal INTEGER, mate INTEGER, flag INTEGER, contig TEXT, "
                         "position INTEGER, cigar TEXT, mapq INTEGER, aligned_fraction REAL, identity REAL, "
                         "passed INTEGER, PRIMARY KEY (ordinal, mate))")
    with calls_path.open("w+b") as calls_file, seen_path.open("w+b") as seen_file:
        calls_file.truncate(expected_fragments)
        seen_file.truncate(expected_fragments)
        calls_map = mmap.mmap(calls_file.fileno(), expected_fragments)
        seen_map = mmap.mmap(seen_file.fileno(), expected_fragments)
        result = {}
        errors = []
        stopped = threading.Event()
        command = [context["executable"], "mem"]
        if paired:
            command.append("-p")
        command += ["-t", str(context["threads"]), context["reference"], "-"]
        log_path = out / "human-host.log"
        started = time.monotonic()
        process = producer = None

        def input_fragments():
            for source in sources:
                yield from fragments(source["r1"], source.get("r2"), limit)

        def produce():
            digest = new_digest()
            count = 0
            try:
                for a, b in input_fragments():
                    if stopped.is_set():
                        raise RuntimeError("Human host FASTQ stream interrupted")
                    count += 1
                    if count > expected_fragments:
                        raise RuntimeError("Host-screen input has more fragments than Kraken query")
                    update_digest(digest, a, b)
                    records = (a, b) if b is not None else (a,)
                    qname = str(count).encode("ascii")
                    for record in records:
                        process.stdin.write(b"@" + qname + b"\n" + record[1].rstrip(b"\r\n") +
                                            b"\n+\n" + record[3].rstrip(b"\r\n") + b"\n")
                    if count % 1_000_000 == 0:
                        print(f"[{sample.get('sample_id', sample.get('sample', 'sample'))}] human screen streamed {count:,}/{expected_fragments:,}", flush=True)
                if count != expected_fragments:
                    raise RuntimeError(f"Host-screen FASTQ count differs: {count} != {expected_fragments}")
                if expected_digest is not None and digest.hexdigest() != expected_digest:
                    raise RuntimeError("Host-screen FASTQ digest differs from Kraken query input")
                result.update(fragments=count, input_digest=digest.hexdigest())
                process.stdin.close()
            except BaseException as exc:
                errors.append(exc)
                stopped.set()
                _stop_process(process)
                try:
                    process.stdin.close()
                except (OSError, ValueError):
                    pass

        try:
            with log_path.open("w", encoding="utf-8") as log:
                log.write("COMMAND " + json.dumps(command) + "\n")
                log.write("HOST_CONTEXT " + json.dumps(context, sort_keys=True) + "\n")
                log.flush()
                process = subprocess.Popen(command, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                           stderr=log, start_new_session=True, bufsize=1 << 20)
                producer = threading.Thread(target=produce, name="metag-human-producer", daemon=True)
                producer.start()
                primary = mapped = positive_alignments = 0
                for raw in process.stdout:
                    if raw.startswith(b"@"):
                        continue
                    fields_b = raw.rstrip(b"\r\n").split(b"\t")
                    if len(fields_b) < 11:
                        raise RuntimeError(f"Malformed SAM row: {raw[:160]!r}")
                    fields = [x.decode("utf-8", "strict") for x in fields_b]
                    try:
                        ordinal = int(fields[0])
                        flag = int(fields[1])
                    except ValueError as exc:
                        raise RuntimeError(f"Invalid numeric SAM qname/flag: {fields[:2]}") from exc
                    if not 1 <= ordinal <= expected_fragments:
                        raise RuntimeError(f"SAM ordinal outside expected range: {ordinal}")
                    if flag & (0x100 | 0x800):
                        continue
                    index = ordinal - 1
                    if paired:
                        mate_flags = flag & (0x40 | 0x80)
                        if not flag & 0x1 or mate_flags not in (0x40, 0x80):
                            raise RuntimeError("Paired BWA primary record has invalid paired/read1/read2 flags")
                        if mate_flags == 0x40:
                            bit = 0x1
                        else:
                            bit = 0x2
                    else:
                        bit = 0x1
                    if seen_map[index] & bit:
                        raise RuntimeError(f"Duplicate primary SAM record for ordinal {ordinal}, bit={bit}")
                    seen_map[index] |= bit
                    if paired and flag & 0x2:
                        seen_map[index] |= bit << 2
                    primary += 1
                    is_positive, metrics = _sam_positive(fields, context)
                    if evidence is not None:
                        evidence_rows.append((ordinal, bit, flag, fields[2], int(fields[3]), fields[5],
                                              metrics["mapq"], metrics["aligned_fraction"], metrics["identity"], int(is_positive)))
                        if len(evidence_rows) >= 4096:
                            evidence.executemany("INSERT INTO alignments VALUES (?,?,?,?,?,?,?,?,?,?)", evidence_rows)
                            evidence_rows.clear()
                    mapped += int(metrics["mapped"])
                    if is_positive:
                        calls_map[index] |= bit
                        positive_alignments += 1
                code = process.wait()
                producer.join(timeout=15)
                if producer.is_alive():
                    raise RuntimeError("Human host FASTQ producer did not stop")
                if errors:
                    raise RuntimeError(f"Human host FASTQ producer failed: {errors[0]}") from errors[0]
                if code:
                    raise RuntimeError(f"BWA-MEM2 exited {code}; see {log_path}")
                expected_seen = 0x3 if paired else 0x1
                missing = sum(1 for i in range(expected_fragments) if seen_map[i] & 0x3 != expected_seen)
                if missing:
                    raise RuntimeError(f"BWA-MEM2 primary SAM coverage incomplete for {missing:,} fragments")
                contig_counts = None
                if evidence is not None:
                    if evidence_rows:
                        evidence.executemany("INSERT INTO alignments VALUES (?,?,?,?,?,?,?,?,?,?)", evidence_rows)
                        evidence_rows.clear()
                    evidence.commit()
                    contig_counts = dict(evidence.execute("SELECT contig, COUNT(*) FROM alignments WHERE passed=1 GROUP BY contig ORDER BY contig"))
                calls_map.flush()
                calls_file.flush(); os.fsync(calls_file.fileno())
                host_fragments = any_mate = both_mates = concordant_pairs = r1_pos = r2_pos = 0
                for i in range(expected_fragments):
                    bits = calls_map[i]
                    r1_pos += int(bool(bits & 0x1))
                    r2_pos += int(bool(bits & 0x2))
                    any_mate += int(bool(bits & 0x3))
                    both_mates += int((bits & 0x3) == 0x3)
                    concordant_pairs += int((bits & 0x3) == 0x3 and (seen_map[i] & 0xc) == 0xc)
                    host_fragments += int(_pair_positive(bits, context["pair_policy"]))
                summary = {
                    "schema": "metag-human-host-v1", "status": "complete",
                    "paired": paired,
                    "fragments": expected_fragments, "primary_alignments": primary,
                    "mapped_primary_alignments": mapped,
                    "positive_alignments": positive_alignments,
                    "r1_positive": r1_pos, "r2_positive": r2_pos,
                    "any_mate_positive": any_mate, "both_mates_positive": both_mates,
                    "exactly_one_mate_positive": any_mate - both_mates if paired else None,
                    "neither_mate_positive": expected_fragments - any_mate,
                    "both_mates_concordant_positive": concordant_pairs if paired else None,
                    "host_positive_fragments": host_fragments,
                    "host_positive_fraction": host_fragments / expected_fragments,
                    "seconds": time.monotonic() - started,
                    "calls": str(calls_path), "calls_state": file_state(calls_path),
                    "calls_sha256": sha256(calls_path), "context": context,
                    "input_digest": result.get("input_digest")
                }
                if contig_counts is not None:
                    summary["positive_alignment_contig_counts"] = contig_counts
                    summary["positive_alignment_distinct_contigs"] = len(contig_counts)
                atomic_json(out / "human-host-summary.json", summary)
                seen_path.unlink(missing_ok=True)
                return summary
        finally:
            stopped.set()
            _stop_process(process)
            if producer is not None:
                producer.join(timeout=10)
            if process is not None:
                if process.stdout:
                    process.stdout.close()
                try:
                    process.stdin.close()
                except (OSError, ValueError, AttributeError):
                    pass
            calls_map.close()
            seen_map.close()
            if evidence is not None:
                evidence.close()


# Human validate
import argparse
from collections import Counter
from collections import defaultdict
import csv
import gzip
import hashlib
from storage_layout import metadata_dir
from storage_layout import configured_split_root

from fastq_stream import read_id
from result_output import managed_outputs, prepare as prepare_result, finish as finish_result, replace_bool
from common import load_config, require_compute
from result_output import open_assignment_text, find_assignment_source
from data_readme import write_validation_readme


def count_input(r1, r2):
    digest = new_digest()
    count = 0
    for a, b in fragments(r1, r2):
        count += 1
        update_digest(digest, a, b)
        if count % 1_000_000 == 0:
            print(f"FASTQ preflight {count:,} fragments", flush=True)
    if not count:
        raise RuntimeError("FASTQ pair is empty")
    return count, digest.hexdigest()


def count_assignments(path):
    count = 0
    with open_assignment_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or "ordinal" not in reader.fieldnames:
            raise RuntimeError("Assignments lack ordinal column")
        for count, row in enumerate(reader, 1):
            if int(row["ordinal"]) != count:
                raise RuntimeError(f"Assignments ordinal mismatch at {count}")
    if not count:
        raise RuntimeError("Assignment table is empty")
    return count


def compare_assignments(path, calls_path, expected, pair_policy, r1=None, r2=None):
    table = Counter()
    mate_table = Counter()
    kraken_human = kraken_human_aligned = alignment_positive = alignment_positive_kraken_human = 0
    aligned_unclassified = aligned_higher_rank = aligned_other_species = 0
    stream = fragments(r1, r2) if r1 else None
    if Path(calls_path).stat().st_size != expected:
        raise RuntimeError("Human call file length differs from expected fragments")
    with Path(calls_path).open("rb") as raw:
        calls = mmap.mmap(raw.fileno(), expected, access=mmap.ACCESS_READ)
        try:
            with open_assignment_text(path) as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                required = {"ordinal", "assigned_taxid", "group", "status"}
                if not reader.fieldnames or not required <= set(reader.fieldnames):
                    raise RuntimeError(f"Assignments missing required columns {required}: {path}")
                count = 0
                for row in reader:
                    count += 1
                    ordinal = int(row["ordinal"])
                    if ordinal != count or ordinal > expected:
                        raise RuntimeError(f"Assignments ordinal mismatch at row {count}: {ordinal}")
                    if stream is not None:
                        pair = next(stream, None)
                        records = () if pair is None else ((pair[0],) if pair[1] is None else pair)
                        if r2 is None and row.get("r2_read_id"):
                            raise RuntimeError("Single-end FASTQ cannot be compared with paired assignments")
                        if pair is None or any(row.get(col) != read_id(rec[0]).decode("utf-8", "backslashreplace")
                                               for col, rec in zip(("r1_read_id", "r2_read_id"), records)):
                            raise RuntimeError(f"FASTQ/assignment read ID mismatch at ordinal {ordinal}")
                    bits = calls[ordinal - 1]
                    positive = _pair_positive(bits, pair_policy)
                    is_human = row.get("kraken_group", row["group"]) == "human"
                    status = row.get("kraken_status", row["status"])
                    label = "kraken_human" if is_human else status
                    table[("aligned" if positive else "not_aligned", label)] += 1
                    evidence = ("both_mates" if bits & 3 == 3 else
                                "one_mate" if bits & 3 else "neither_mate") if r2 else (
                                "single_read_pass" if bits & 1 else "single_read_fail")
                    mate_table[(label, row.get("kraken_group", row["group"]), evidence)] += 1
                    kraken_human += int(is_human)
                    kraken_human_aligned += int(is_human and positive)
                    alignment_positive += int(positive)
                    alignment_positive_kraken_human += int(positive and is_human)
                    aligned_unclassified += int(positive and status == "unclassified")
                    aligned_higher_rank += int(positive and status == "higher_rank")
                    aligned_other_species += int(positive and status == "assigned_species" and not is_human)
                if count != expected:
                    raise RuntimeError(f"Assignments rows differ from FASTQ fragments: {count} != {expected}")
                if stream is not None and next(stream, None) is not None:
                    raise RuntimeError("FASTQ contains more fragments than assignments")
        finally:
            calls.close()
            if stream is not None:
                stream.close()
    return {
        "fragments": expected,
        "kraken_human_fragments": kraken_human,
        "kraken_human_alignment_supported": kraken_human_aligned,
        "kraken_human_alignment_support_fraction": kraken_human_aligned / kraken_human if kraken_human else None,
        "alignment_positive_fragments": alignment_positive,
        "alignment_positive_also_kraken_human": alignment_positive_kraken_human,
        "kraken_human_fraction_of_alignment_positive": alignment_positive_kraken_human / alignment_positive if alignment_positive else None,
        "alignment_positive_kraken_unclassified": aligned_unclassified,
        "alignment_positive_kraken_higher_rank": aligned_higher_rank,
        "alignment_positive_kraken_other_species": aligned_other_species,
        "crosstab": [{"alignment": key[0], "kraken": key[1], "fragments": value}
                     for key, value in sorted(table.items())],
        "mate_evidence": [{"kraken": key[0], "kraken_group": key[1], "alignment_evidence": key[2], "fragments": value}
                          for key, value in sorted(mate_table.items())],
        "interpretation": "agreement against an independent alignment screen, not a gold-standard sensitivity/PPV estimate"
    }


def _safe_sample_id(value):
    path = Path(value)
    if not value or path.is_absolute() or any(part in {".", ".."} for part in value.split("/")):
        raise ValueError("Sample ID must be a relative DATASET/SAMPLE path without . or ..")
    return path


def candidate_sources(output):
    """Discover flat human bins; above-species mammal calls are not human calls."""
    output = Path(output)
    root = output / "human"
    sources, recognised = [], set()
    if not root.is_dir():
        return sources
    for left in sorted(root.glob("*.R1.fastq.gz")):
        stem = left.name.removesuffix(".R1.fastq.gz")
        right = left.with_name(stem + ".R2.fastq.gz")
        if not right.is_file():
            raise RuntimeError(f"Human bin is missing R2: {left}")
        sources.append({"r1": str(left.resolve(strict=True)), "r2": str(right.resolve(strict=True)),
                        "bin": "human/" + stem})
        recognised.update((left, right))
    for single in sorted(root.glob("*.SE.fastq.gz")):
        sources.append({"r1": str(single.resolve(strict=True)), "r2": None,
                        "bin": "human/" + single.name.removesuffix(".SE.fastq.gz")})
        recognised.add(single)
    other = [path for path in root.rglob("*") if path.is_file() and
             path.name.endswith((".fastq.gz", ".fq.gz", ".fastq", ".fq")) and path not in recognised]
    if other:
        raise RuntimeError("Unrecognised/orphan human FASTQ; supply --target-fastq explicitly: " + str(other[0]))
    if len({bool(source["r2"]) for source in sources}) > 1:
        raise RuntimeError("Human bins mix single-end and paired-end inputs; validate them separately")
    return sorted(sources, key=lambda row: row["r1"])


def count_sources(sources):
    digest = new_digest()
    total = 0
    for source in sources:
        count = 0
        for a, b in fragments(source["r1"], source.get("r2")):
            count += 1
            total += 1
            update_digest(digest, a, b)
        source["fragments"] = count
    return total, digest.hexdigest()


def candidate_complexity(records):
    """Flag simple low-complexity sequences; this is not a repeat annotation."""
    for record in records:
        seq=record[1].strip().upper()
        if not seq or max(Counter(seq).values())/len(seq)>.8:
            return True
        if len({seq[i:i+3] for i in range(max(0,len(seq)-2))})<5:
            return True
    return False


def interval_summary(regions):
    covered=clusters=0
    for intervals in regions.values():
        end=-1
        for left,right in sorted(intervals):
            if left>=end:clusters+=1
            covered+=max(0,right-max(left,end))
            end=max(end,right)
    return dict(passing_distinct_contigs=len(regions),passing_nonoverlapping_regions=clusters,
                passing_covered_reference_bases=covered)


def write_candidate_evidence(sources, calls_path, expected, pair_policy, destination, evidence_database):
    """Join bounded, ordinal-sorted alignment evidence to original candidate IDs."""
    import sqlite3
    per_bin = []
    evidence = sqlite3.connect(str(evidence_database))
    evidence.row_factory = sqlite3.Row
    alignments = iter(evidence.execute("SELECT * FROM alignments ORDER BY ordinal, mate"))
    attributes = ("flag", "contig", "position", "cigar", "mapq", "aligned_fraction", "identity", "passed")
    try:
        with Path(calls_path).open("rb") as calls, Path(destination).open("w", newline="", encoding="utf-8") as out:
            fields = (["ordinal", "bin", "r1_read_id", "r2_read_id"] +
                      [f"r{mate}_{key}" for mate in (1, 2) for key in attributes] +
                      ["pair_pass", "evidence", "low_complexity", "duplicate_sequence", "both_mates_mapper_proper_pair"])
            writer = csv.DictWriter(out, fieldnames=fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            ordinal = 0
            for source in sources:
                counts = Counter()
                regions=defaultdict(list);seen_sequences=set()
                for a, b in fragments(source["r1"], source.get("r2")):
                    raw = calls.read(1)
                    if not raw:
                        raise RuntimeError("Candidate call file ended before input FASTQ")
                    bits = raw[0]
                    ordinal += 1
                    label = ("both_mates" if bits & 3 == 3 else "one_mate" if bits & 3 else "neither_mate") if b else (
                             "single_read_pass" if bits & 1 else "single_read_fail")
                    counts["fragments"] += 1
                    counts["alignment_supported"] += int(_pair_positive(bits, pair_policy))
                    counts[label] += 1
                    records=(a,b) if b else (a,)
                    sequence_key=hashlib.blake2b(b'\0'.join(r[1].strip().upper() for r in records),digest_size=16).digest()
                    duplicate=sequence_key in seen_sequences;seen_sequences.add(sequence_key)
                    low_complexity=candidate_complexity(records)
                    counts['duplicate_sequence_fragments']+=int(duplicate)
                    counts['low_complexity_fragments']+=int(low_complexity)
                    row = {"ordinal": ordinal, "bin": source.get("bin", "explicit"),
                           "r1_read_id": read_id(a[0]).decode("utf-8", "backslashreplace"),
                           "r2_read_id": read_id(b[0]).decode("utf-8", "backslashreplace") if b else "",
                           "pair_pass": int(_pair_positive(bits, pair_policy)), "evidence": label,
                           "low_complexity":int(low_complexity),"duplicate_sequence":int(duplicate)}
                    for mate in (1, 2) if b else (1,):
                        alignment = next(alignments, None)
                        if alignment is None or alignment["ordinal"] != ordinal or alignment["mate"] != mate:
                            raise RuntimeError("Alignment evidence does not match candidate fragment/mate order")
                        for key in attributes:
                            row[f"r{mate}_{key}"] = alignment[key]
                        if alignment['passed']:
                            start=max(0,int(alignment['position'])-1)
                            span=sum(int(n) for n,op in re.findall(r'(\d+)([MIDNSHP=X])',alignment['cigar']) if op in 'MDN=X')
                            regions[alignment['contig']].append((start,start+span))
                    proper=bool(b and bits&3==3 and all(int(row[f'r{m}_flag'])&2 for m in (1,2)) and
                                row['r1_contig']==row['r2_contig'])
                    row['both_mates_mapper_proper_pair']=int(proper)
                    counts['both_mates_mapper_proper_pair']+=int(proper)
                    counts['nonduplicate_nonlowcomplexity_supported_fragments']+=int(
                        _pair_positive(bits,pair_policy) and not duplicate and not low_complexity)
                    writer.writerow(row)
                per_bin.append({"bin": source.get("bin", "explicit"), **dict(counts),**interval_summary(regions)})
            if ordinal != expected or calls.read(1) or next(alignments, None) is not None:
                raise RuntimeError("Candidate input/call/evidence counts differ")
    finally:
        evidence.close()
    Path(evidence_database).unlink()
    return per_bin


def _reserve_output(explicit, cfg, sample_id, scope):
    return (Path(explicit).expanduser().absolute() if explicit else
            Path(cfg["work_dir"]) / "qc" / "human" / _safe_sample_id(sample_id) / scope)


def _summary_rows(report):
    screen = report.get("screen") or {}
    total = int(report["input"]["fragments"])
    rows = [("input_fragments", total, total),
            ("human_compatible_fragments", int(screen.get("host_positive_fragments", 0)), total),
            ("any_mate_pass", int(screen.get("any_mate_positive", 0)), total),
            ("neither_mate_pass", int(screen.get("neither_mate_positive", total)), total)]
    if report["input"]["paired"]:
        rows.extend([("both_mates_pass", int(screen.get("both_mates_positive", 0)), total),
                     ("exactly_one_mate_pass", int(screen.get("exactly_one_mate_positive", 0)), total),
                     ("both_mates_concordant_pass", int(screen.get("both_mates_concordant_positive", 0)), total)])
    agreement = report.get("kraken_agreement")
    if agreement:
        rows.extend([
            ("kraken_human_fragments", agreement["kraken_human_fragments"], total),
            ("kraken_human_alignment_supported", agreement["kraken_human_alignment_supported"], agreement["kraken_human_fragments"]),
            ("aligned_kraken_unclassified", agreement["alignment_positive_kraken_unclassified"], total),
            ("aligned_kraken_higher_rank", agreement["alignment_positive_kraken_higher_rank"], total),
            ("aligned_kraken_other_species", agreement["alignment_positive_kraken_other_species"], total)])
    return [{"metric": key, "fragments": count, "denominator_fragments": denom,
             "fraction": count / denom if denom else ""} for key, count, denom in rows]


@managed_outputs
def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replace", type=replace_bool, default=True)
    parser.add_argument("--config")
    parser.add_argument("--root")
    parser.add_argument("--sample", help="DATASET/SAMPLE under the configured split output root")
    parser.add_argument("--scope", choices=("candidates", "full"), default="full",
                        help="candidates: existing human bins; full: all original reads plus Kraken comparison [full]")
    parser.add_argument("--output-dir", help="Split sample directory; --scope candidates does not need original raw FASTQs")
    parser.add_argument("--target-fastq", nargs="+", metavar="FASTQ",
                        help="Explicit input: one single-end FASTQ or R1 R2; process every selected record")
    parser.add_argument("--reference", help="Indexed FASTA; default: built by 1.lib.sh human")
    parser.add_argument("--bwa-mem2", help="Default: pinned copy installed by 1.lib.sh human")
    parser.add_argument("--threads", type=int, help="Aligner threads [min(24, configured classify_cores)]")
    parser.add_argument("--min-mapq", type=int, default=20)
    parser.add_argument("--min-aligned-fraction", type=float, default=0.80)
    parser.add_argument("--min-identity", type=float, default=0.95)
    parser.add_argument("--pair-policy", choices=("any_mate", "both_mates"), default="any_mate")
    parser.add_argument("--contig-regex", help="Human contig regex for a competitive reference, e.g. '^hs_'")
    parser.add_argument("--assignments", help="Existing read-assignments.tsv.gz or species.tar; full scope only")
    parser.add_argument("--summary", help="Existing summary.json; candidate scope uses only sample-level denominator")
    parser.add_argument("--out", help="Validation directory; default is work_dir/qc/human/DATASET/SAMPLE/SCOPE")
    parser.add_argument("--allow-local", action="store_true")
    args = parser.parse_args(argv)
    if not 0<=args.min_mapq<255 or not 0<=args.min_identity<=1 or not 0<=args.min_aligned_fraction<=1:
        parser.error('Invalid alignment thresholds; MAPQ 255 is unavailable and cannot support a call')
    if args.target_fastq and len(args.target_fastq) not in (1, 2):
        parser.error("--target-fastq accepts one single-end file or two files in R1 R2 order")
    if args.scope == "candidates" and args.assignments:
        parser.error("Candidates use a subset of split reads; --assignments requires --scope full")
    require_compute(args.allow_local)
    cfg = load_config(args.config, args.root)
    args.threads = args.threads if args.threads is not None else min(24, int(cfg.get("classify_cores", 24)))
    if args.threads < 1:
        parser.error("--threads must be positive")
    # This independent QC job has its own scheduler allocation; the classification
    # job's thread setting is not a ceiling on an explicitly requested QC job.
    cfg["classify_cores"] = max(args.threads, int(cfg.get("classify_cores", args.threads)))
    if args.sample:
        if args.output_dir:
            parser.error("Use either --sample or --output-dir")
        args.output_dir = str(configured_split_root(cfg) / _safe_sample_id(args.sample))
    output = Path(args.output_dir).resolve(strict=True) if args.output_dir else None
    saved = None
    if output is not None:
        default_summary = metadata_dir(output) / "summary.json"
        if args.summary is None and default_summary.is_file():
            args.summary = str(default_summary)
    if args.summary:
        saved = json.loads(Path(args.summary).read_text(encoding="utf-8"))
        if args.sample and saved.get("sample_id") not in (None, args.sample):
            parser.error(f"Requested sample {args.sample} differs from split summary {saved['sample_id']}")
    sample_id = args.sample or (saved or {}).get("sample_id") or (
        str(Path(output.parent.name) / output.name) if output else "explicit-input")
    sample_id = str(_safe_sample_id(sample_id))
    sources = []
    if args.target_fastq:
        sources = [{"r1": str(Path(args.target_fastq[0]).resolve(strict=True)),
                    "r2": str(Path(args.target_fastq[1]).resolve(strict=True)) if len(args.target_fastq) == 2 else None,
                    "bin": "explicit"}]
    elif args.scope == "candidates":
        if output is None:
            parser.error("--scope candidates requires --sample, --output-dir or --target-fastq")
        sources = candidate_sources(output)
    elif output is not None:
        if not (metadata_dir(output) / "complete.json").is_file():
            parser.error("Full scope requires a committed split (qc/complete.json)")
        original = json.loads((metadata_dir(output) / "provenance.json").read_text())["context"]["sample"]
        sources = [{"r1": str(Path(original["r1"]).resolve(strict=True)),
                    "r2": str(Path(original["r2"]).resolve(strict=True)) if original.get("r2") else None,
                    "bin": "original_input"}]
    else:
        parser.error("Provide --target-fastq FASTQ [R2], --sample or --output-dir")
    if args.scope == "full" and output is not None:
        if not (metadata_dir(output) / "complete.json").is_file():
            parser.error("Full scope comparison requires a committed split (qc/complete.json)")
        if saved is None:
            parser.error("Committed split is missing summary.json; full comparison cannot verify the saved input identity")
        args.assignments = args.assignments or str(find_assignment_source(output))
    paired = bool(sources[0].get("r2")) if sources else bool((saved or {}).get("paired", True))
    if args.pair_policy == "both_mates" and not paired:
        parser.error("both_mates requires paired FASTQs")
    if any(source.get("r2") and Path(source["r1"]).samefile(source["r2"]) for source in sources):
        parser.error("Paired inputs must be different FASTQ files")
    out = _reserve_output(args.out, cfg, sample_id, args.scope)
    protected = [output, args.reference, args.assignments, args.summary]
    protected += [source.get(mate) for source in sources for mate in ("r1", "r2")]
    if not prepare_result(out, replace=args.replace, cfg=cfg, protected=protected):
        return
    args.reference = args.reference or str(Path(cfg["human_reference_dir"]) / "GCA_000001405.15_GRCh38_no_alt_analysis_set.fa")
    args.bwa_mem2 = args.bwa_mem2 or str(Path(cfg["tools_dir"]) / "bwa-mem2/2.2.1/bwa-mem2-launch")
    cfg.update(human_host_enabled=True,
               human_host_reference=str(Path(args.reference).expanduser().absolute()),
               human_host_executable=args.bwa_mem2,
               human_host_threads=args.threads,
               human_host_min_mapq=args.min_mapq,
               human_host_min_aligned_fraction=args.min_aligned_fraction,
               human_host_min_identity=args.min_identity,
               human_host_pair_policy=args.pair_policy,
               human_host_rescue_policy="unresolved_vertebrate",
               human_host_contig_regex=args.contig_regex)
    context = host_context(cfg) if args.scope == "full" else None
    digest = None
    if args.scope == "candidates":
        expected, digest = count_sources(sources)
        known_human = (saved or {}).get("final_human_fragments", (saved or {}).get("groups", {}).get("human"))
        if not args.target_fastq and known_human is not None and expected != int(known_human):
            raise RuntimeError(f"Human candidate bins contain {expected} fragments but split summary records {known_human}; check incomplete/archived output")
        if not sources and known_human is None:
            raise RuntimeError("No readable human FASTQ bins were found; provide retained candidate FASTQs with --target-fastq")
    elif saved:
        if "paired" in saved and bool(saved["paired"]) != paired:
            parser.error("Target FASTQ single/paired mode differs from the split summary")
        expected = int(saved["fragments"])
        digest = saved.get("input_digest")
        if not isinstance(digest, str) or len(digest) != 64:
            parser.error("Full comparison requires the saved input_digest; a count alone does not establish input identity")
        if saved.get("requested_limit", 0) != 0 or saved.get("validated_scope", "entire_input") != "entire_input":
            parser.error("Full comparison requires an entire-input split summary, not a prefix pilot")
    elif args.assignments:
        expected = count_assignments(args.assignments)
    else:
        expected, digest = count_sources(sources)
    if expected < 0 or (args.scope == "full" and expected == 0):
        parser.error("Full input must contain at least one fragment")
    context = context or (host_context(cfg) if expected else {"meaning": "no human candidates; alignment was not run"})
    screen = None
    if expected:
        sample = {"sample_id": sample_id, "sample": sample_id, **sources[0]}
        screen = screen_human_fastqs(cfg, sample, out, expected, expected_digest=digest,
                                    input_sources=sources,
                                    evidence_database=out / ".human-alignment.sqlite" if args.scope == "candidates" else None)
    report = {
        "schema": "metag-human-validation-v1" if args.scope == "full" else "metag-human-validation-v2",
        "status": "complete" if expected else "no_candidates",
        "sample_id": sample_id, "scope": args.scope, "screen": screen,
        "input": {"r1": sources[0]["r1"] if len(sources) == 1 else None,
                  "r2": sources[0].get("r2") if len(sources) == 1 else None,
                  "sources": sources, "paired": paired, "fragments": expected,
                  "scope": "all_records_in_selected_human_bins" if args.scope == "candidates" else "all_records",
                  "selection": "explicit --target-fastq" if args.target_fastq else
                               "existing human split bins" if args.scope == "candidates" else "split provenance",
                  "raw_reads_retained_in_validation_output": False},
        "sample_fragments": int(saved["fragments"]) if saved else None,
        "reference_interpretation": context["meaning"],
        "interpretation": ("Candidate-only alignment support; missed human-compatible reads and sample-wide human fraction cannot be estimated from this subset."
                           if args.scope == "candidates" else
                           "Full-input human-compatible alignment screen; human-only reference is not a species-specific ground truth."),
        "output_directory": str(out),
    }
    if args.scope == "candidates" and expected:
        report["candidate_bins"] = write_candidate_evidence(sources, screen["calls"], expected, args.pair_policy,
                                                            out / "human-read-evidence.tsv", out / ".human-alignment.sqlite")
        report['candidate_evidence_interpretation']=(
            'Passing alignment loci and duplicate/low-complexity flags describe the selected candidate reads. '
            'Nonoverlapping regions are merged reference intervals, not independent molecules; duplicate '
            'sequences can arise biologically or through amplification. MAPQ is relative to the indexed '
            'reference. A human-only index establishes human compatibility, not human species specificity.')
        with (out/'human-bin-support.tsv').open('w',newline='',encoding='utf-8') as handle:
            fields=list(dict.fromkeys(k for row in report['candidate_bins'] for k in row))
            writer=csv.DictWriter(handle,fieldnames=fields,delimiter='\t',lineterminator='\n')
            writer.writeheader();writer.writerows(report['candidate_bins'])
    if args.assignments:
        report["kraken_agreement"] = compare_assignments(args.assignments, screen["calls"], expected, args.pair_policy,
                                                        sources[0]["r1"], sources[0].get("r2"))
        with (out / "human-validation-crosstab.tsv").open("w", newline="", encoding="utf-8") as handle:
            rows = report["kraken_agreement"]["crosstab"]
            writer = csv.DictWriter(handle, fieldnames=("alignment", "kraken", "fragments"),
                                    delimiter="\t", lineterminator="\n")
            writer.writeheader(); writer.writerows(rows)
    with (out / "human-validation.tsv").open("w", newline="", encoding="utf-8") as handle:
        rows = _summary_rows(report)
        writer = csv.DictWriter(handle, fieldnames=("metric", "fragments", "denominator_fragments", "fraction"),
                                delimiter="\t", lineterminator="\n")
        writer.writeheader(); writer.writerows(rows)
    write_validation_readme(out, sources[0]["r1"] if sources else None, sources[0].get("r2") if sources else None,
                            args.reference, args.assignments, args.summary, scope=args.scope, sources=sources)
    atomic_json(out / "human-validation.json", report)
    finish_result(out)
    print(json.dumps(report, indent=2, ensure_ascii=False, sort_keys=True))


if __name__ == "__main__":
    main()
