#!/usr/bin/env python3
"""Validate YGB v3 MFI against actual PVAR alleles and export projection INFO.

MFI contains imputation quality and a release-level MAF, not observed allele
counts. No PGEN genotypes, PSAM individuals, or .acount files are read. Inputs
are merged by position within each explicitly declared GRCh37 autosome, never
by row number or rsID. Both input streams must be position sorted unless
--sort-inputs requests a bounded-memory external sort of metadata only.
"""
from __future__ import annotations

# Ygb mfi
# Ygb Mfi
# ======================================================================
import argparse
from collections import Counter
from contextlib import contextmanager
import csv
import gzip
import io
import itertools
import json
import math
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "0f"))
from allele_frequency import count_af
import re
import subprocess
import tempfile

from analysis_integrity import InputPath, transactional

VERSION = "ygb-mfi-1.0"
BASES = set("ACGT")
MISSING = {"", ".", "NA", "NAN", "NULL", "NONE", "-"}
MFI_FIELDS = ["chrom", "pos", "mfi_line", "mfi_id", "mfi_rsid", "allele1", "allele2",
              "maf_raw", "minor_allele", "info_raw", "input_layout"]
AUDIT_FIELDS = [*MFI_FIELDS, "mfi_records_at_position", "pvar_records_at_position", "pvar_index",
                "pvar_id", "pvar_ref", "pvar_alt", "id_relation", "match_status", "quality_status", "quality_pass"]
MASK_FIELDS = ["chrom", "pos", "pvar_index", "pvar_id", "pvar_ref", "pvar_alt", "mfi_records_at_position",
               "pvar_records_at_position", "mfi_id", "mfi_rsid", "info_raw", "maf_raw", "match_status", "quality_status", "quality_pass"]
SOURCES = {
    "imputation_build_strand": "https://biobank.ndph.ox.ac.uk/%75%6B%62/label.cgi?id=100319",
    "mfi_resource": "https://biobank.ndph.ox.ac.uk/%75%6B%62/refer.cgi?id=1967",
    "v3_file_verified_prefix": "https://biobank.ndph.ox.ac.uk/%75%6B%62/%75%6B%62/auxdata/%75%6B%62_mfi_chr1_v3.txt",
    "legacy_documentation": "https://biobank.ndph.ox.ac.uk/%75%6B%62/%75%6B%62/docs/%75%6B%62_genetic_data_description.txt",
}
LIMITATIONS = [
    "Official YGB v3 MFI data use column 6=MAF and 7=minor allele; the 2018 prose document lists these in the opposite order. Layout is explicit and checked, never silently inferred.",
    "GRCh37 is an explicit input declaration, checked against recognizable PVAR build headers. Absent headers do not verify assembly; no FASTA or liftover check is performed here.",
    "INFO and MAF annotate this imputed release. They do not establish per-genotype quality, observed WGS AC/AN, native joint multiallelic genotypes, or a third allele.",
    "PVAR REF/ALT determine the exported labels; MFI allele1 is not assumed to remain REF after conversion. Only exact or swapped nucleotide pairs are accepted; no strand-complement guess is made.",
    "Every repeated MFI or PVAR position is excluded conservatively, including split multi-ALT records and identical duplicates. This adapter is for unique biallelic SNV projection markers.",
    "target_info.tsv.gz contains quality-passing, unambiguous matches only. Projection must retain its default rejection of unknown INFO; --allow-unknown-info would weaken this mask.",
    "MFI MAF describes the original release and is not recalculated for a PVAR subset or selected participants. Missing INFO/MAF is never replaced with 1 or inferred from counts.",
]


def chromosomes(value):
    result = []
    for part in value.split(","):
        if re.fullmatch(r"\d+-\d+", part):
            lo, hi = map(int, part.split("-")); current = range(lo, hi+1)
            if lo > hi: raise ValueError("Chromosome ranges must increase")
        elif part.isdigit(): current = [int(part)]
        else: raise ValueError("Use autosomes 1-22, e.g. --chromosomes 1-22 or 1,2")
        result.extend(current)
    if not result or len(set(result)) != len(result) or any(c < 1 or c > 22 for c in result):
        raise ValueError("Select unique autosomes 1-22")
    return sorted(result)


def source_paths(raw):
    selected = chromosomes(raw["chromosomes"])
    result = []
    for kind in ("mfi", "pvar"):
        filename, template = raw.get(kind), raw.get(kind+"_template")
        if bool(filename) == bool(template): raise ValueError(f"Supply exactly one --{kind} or --{kind}-template")
        if filename and len(selected) != 1:
            raise ValueError(f"Single --{kind} file needs exactly one --chromosomes value")
        if template and (template.count("{chrom}") != 1 or re.search(r"[{}]", template.replace("{chrom}", ""))):
            raise ValueError(f"--{kind}-template needs exactly one literal {{chrom}} placeholder")
    for chrom in selected:
        row = {"chrom": chrom}
        for kind in ("mfi", "pvar"):
            row[kind] = str(Path(raw.get(kind) or raw[kind+"_template"].format(chrom=chrom)).expanduser().resolve())
        if row["mfi"] == row["pvar"]: raise ValueError("MFI and PVAR cannot be the same file")
        # Lifted PVARs can lack a build header. Do not compare positions across builds.
        if "/ygb/38/" in Path(row["pvar"]).as_posix().lower():
            raise ValueError("Original MFI needs the matching 37/imp PVAR. For GRCh38 PCA use --dir-info-lift.")
        result.append(row)
    return result


def resolve_inputs(raw):
    return [InputPath(row[kind], "file") for row in source_paths(raw) for kind in ("mfi", "pvar")]


@contextmanager
def text_open(path):
    path = Path(path)
    if str(path).endswith(".zst"):
        try: import zstandard
        except ImportError as exc: raise RuntimeError("Reading .zst metadata requires zstandard") from exc
        with path.open("rb") as raw, zstandard.ZstdDecompressor().stream_reader(raw) as stream, io.TextIOWrapper(stream) as handle:
            yield handle
    elif str(path).endswith((".gz", ".bgz")):
        with gzip.open(path, "rt") as handle: yield handle
    else:
        with path.open("r", buffering=8 << 20) as handle: yield handle


def parsed_number(value):
    if value.upper() in MISSING: return None, "missing"
    try: number = float(value)
    except ValueError: return None, "invalid"
    return (number, "valid") if math.isfinite(number) else (None, "missing")


def mfi_rows(path, chrom, layout):
    with text_open(path) as handle:
        for line_no, line in enumerate(handle, 1):
            if not line.strip(): continue
            values = line.split()
            if len(values) != 8: raise ValueError(f"{path}:{line_no}: require exactly 8 headerless MFI columns")
            vid, rsid, raw_pos, a1, a2, sixth, seventh, inf = values
            try: pos = int(raw_pos)
            except ValueError as exc: raise ValueError(f"{path}:{line_no}: invalid MFI position/header") from exc
            if pos < 1: raise ValueError("MFI positions must be 1-based and positive")
            maf, minor = (sixth, seventh) if layout == "v3" else (seventh, sixth)
            value, number_status = parsed_number(maf)
            if number_status == "invalid":
                raise ValueError(f"{path}:{line_no}: invalid MAF for declared --mfi-layout {layout}; v3 columns 6/7 are MAF/minor allele")
            # Some release IDs encode coordinates; when present, they must agree.
            match = re.match(r"^(?:chr)?([0-9]+|X|Y|MT):([0-9]+)(?:[_:]|$)", vid)
            if match and (not match[1].isdigit() or int(match[1]) != chrom or int(match[2]) != pos):
                raise ValueError(f"{path}:{line_no}: MFI encoded ID conflicts with declared chromosome/position")
            yield dict(chrom=str(chrom), pos=pos, mfi_line=line_no, mfi_id=vid, mfi_rsid=rsid,
                       allele1=a1, allele2=a2, maf_raw=maf, minor_allele=minor, info_raw=inf, input_layout=layout)


def check_build_header(line, declared):
    if not re.match(r"##(?:reference|assembly|genome_build|genomeBuild|contig)\s*=", line, re.I): return []
    found = set()
    for build, pattern in (("GRCh37", r"(?<![A-Za-z0-9])(?:GRCh37|hg19|b37|NCBI37)(?!\d)"),
                           ("GRCh38", r"(?<![A-Za-z0-9])(?:GRCh38|hg38|b38|NCBI38)(?!\d)")):
        if re.search(pattern, line, re.I): found.add(build)
    # Bare numeric declarations also occur in converted metadata. Do not infer
    # an assembly from arbitrary contig lengths or numbers in a file path.
    bare = re.match(r"##(?:reference|assembly|genome_build|genomeBuild)\s*=\s*[\"']?(37|38)[\"']?\s*$", line, re.I)
    if bare: found.add("GRCh"+bare[1])
    for match in re.finditer(r"(?:[,<])\s*assembly\s*=\s*[\"']?(37|38)[\"']?(?=[,>])", line, re.I):
        found.add("GRCh"+match[1])
    if any(build != declared for build in found):
        raise ValueError(f"PVAR build header conflicts with declared {declared}: {line.strip()}")
    return sorted(found)


def pvar_rows(path, chrom, declared, audit):
    columns = None; index = 0
    with text_open(path) as handle:
        for line_no, line in enumerate(handle, 1):
            if not line.strip(): continue
            if line.startswith("##"):
                if columns is not None: raise ValueError("PVAR metadata after its column header")
                if re.match(r"##(?:reference|assembly|genome_build|genomeBuild|contig)\s*=", line, re.I):
                    audit["build_header_lines"].append(line.strip())
                    audit["recognized_builds"].extend(check_build_header(line, declared))
                continue
            fields = line.split()
            if columns is None:
                columns = [x.lstrip("#") for x in fields]
                if len(columns) != len(set(columns)) or not {"CHROM", "POS", "ID", "REF", "ALT"} <= set(columns):
                    raise ValueError(f"{path}:{line_no}: PVAR requires unique CHROM POS ID REF ALT columns")
                continue
            if len(fields) != len(columns): raise ValueError(f"{path}:{line_no}: malformed PVAR row")
            raw = dict(zip(columns, fields)); label = raw["CHROM"].removeprefix("chr")
            if label != str(chrom): raise ValueError(f"{path}:{line_no}: PVAR chromosome {label} conflicts with file chromosome {chrom}")
            try: pos = int(raw["POS"])
            except ValueError as exc: raise ValueError(f"{path}:{line_no}: invalid PVAR position") from exc
            if pos < 1: raise ValueError("PVAR positions must be 1-based and positive")
            yield dict(chrom=str(chrom), pos=pos, pvar_index=index, pvar_id=raw["ID"], pvar_ref=raw["REF"], pvar_alt=raw["ALT"])
            index += 1
    if columns is None: raise ValueError(f"Empty PVAR: {path}")


def ordered(rows, label, sorting, directory, memory):
    """Never hold a chromosome-sized metadata table in memory."""
    if sorting:
        unsorted, sorted_path = Path(directory)/(label+".unsorted"), Path(directory)/(label+".sorted")
        with unsorted.open("w", buffering=8 << 20) as handle:
            for row in rows:
                handle.write(str(row["pos"])+"\t"+json.dumps(row, separators=(",", ":"))+"\n")
        subprocess.run(["sort", "--stable", "-t", "\t", "-k1,1n", "-S", f"{memory}M", "-T", str(directory),
                        "-o", str(sorted_path), str(unsorted)], check=True)
        unsorted.unlink()
        with sorted_path.open(buffering=8 << 20) as handle:
            for line in handle: yield json.loads(line.split("\t", 1)[1])
        sorted_path.unlink()
    else:
        previous = 0
        for row in rows:
            if row["pos"] < previous:
                raise ValueError(f"{label} is not position sorted; rerun with --sort-inputs (metadata-only disk sort)")
            previous = row["pos"]
            yield row


def position_groups(rows):
    for pos, group in itertools.groupby(rows, key=lambda r: r["pos"]):
        # Only one coordinate, never a chromosome. A corruption guard also bounds
        # pathological files containing millions of copies of one position.
        values = list(itertools.islice(group, 10001))
        if len(values) > 10000: raise ValueError(f"More than 10000 records at position {pos}; invalid/unsupported metadata")
        yield pos, values


def merged_groups(left, right):
    sentinel = (math.inf, [])
    a, b = next(left, sentinel), next(right, sentinel)
    while a[0] != math.inf or b[0] != math.inf:
        pos = min(a[0], b[0]); aa = a[1] if a[0] == pos else []; bb = b[1] if b[0] == pos else []
        yield pos, aa, bb
        if a[0] == pos: a = next(left, sentinel)
        if b[0] == pos: b = next(right, sentinel)


def compare(mfi, pvar, min_info, min_maf):
    """One conservative decision shared by the MFI audit and PVAR mask."""
    result = dict(mfi_records_at_position=len(mfi), pvar_records_at_position=len(pvar),
                  match_status="unmatched", quality_status="not_evaluated", quality_pass=0)
    if len(mfi) > 1: result["match_status"] = "duplicate_mfi_position"
    elif len(pvar) > 1: result["match_status"] = "duplicate_pvar_position"
    elif not pvar: result["match_status"] = "outside_pvar_subset"
    elif not mfi: result["match_status"] = "mfi_missing"
    else:
        m, p = mfi[0], pvar[0]
        if p["pvar_ref"] not in BASES or p["pvar_alt"] not in BASES or p["pvar_ref"] == p["pvar_alt"]:
            result["match_status"] = "pvar_not_unique_biallelic_snv"
        elif m["allele1"] not in BASES or m["allele2"] not in BASES or m["allele1"] == m["allele2"]:
            result["match_status"] = "mfi_not_unique_biallelic_snv"
        elif {p["pvar_ref"], p["pvar_alt"]} != {m["allele1"], m["allele2"]}:
            result["match_status"] = "allele_pair_mismatch_no_strand_guess"
        else:
            result["match_status"] = "matched_exact" if p["pvar_ref"] == m["allele1"] else "matched_ref_alt_swapped"
            result["id_relation"] = "alternate_id" if p["pvar_id"] == m["mfi_id"] else "rsid" if p["pvar_id"] == m["mfi_rsid"] else "position_and_alleles_only"
            problems = []
            inf, istatus = parsed_number(m["info_raw"]); maf, mstatus = parsed_number(m["maf_raw"])
            if istatus != "valid": problems.append("info_"+istatus)
            elif not 0 <= inf <= 1: problems.append("info_out_of_range")
            elif inf < min_info: problems.append("info_below_threshold")
            if mstatus != "valid": problems.append("maf_"+mstatus)
            elif not 0 <= maf <= .5: problems.append("maf_out_of_range")
            elif maf < min_maf: problems.append("maf_below_threshold")
            if m["minor_allele"].upper() in MISSING: problems.append("minor_allele_missing")
            elif m["minor_allele"] not in {m["allele1"], m["allele2"]}: problems.append("minor_allele_mismatch")
            if p["pvar_id"].upper() in MISSING: problems.append("pvar_id_missing")
            result["quality_status"] = ";".join(problems) if problems else "pass"
            result["quality_pass"] = int(not problems)
    return result


def tsv_writer(handle, fields):
    writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval="NA")
    writer.writeheader()
    return writer


@contextmanager
def info_output(path, tabix):
    if tabix:
        try: import pysam
        except ImportError as exc: raise RuntimeError("--tabix requires pysam") from exc
        with pysam.BGZFile(str(path), "w") as raw, io.TextIOWrapper(raw) as handle: yield handle
    else:
        with gzip.open(path, "wt") as handle: yield handle


@transactional("manifest.json", resolve_inputs=resolve_inputs, input_prefixes=())
def run(args):
    if not math.isfinite(args.min_info) or not 0 <= args.min_info <= 1 or not math.isfinite(args.min_maf) or not 0 <= args.min_maf <= .5:
        raise ValueError("Require min-info in [0,1] and min-maf in [0,.5]")
    if not 16 <= args.sort_memory_mb <= 4096: raise ValueError("sort-memory-mb must be 16..4096")
    paths, out = source_paths(vars(args)), Path(args.out)
    total = Counter(); by_chrom = []; header_audits = []
    info_path = out/"target_info.tsv.gz"
    with gzip.open(out/"mfi_audit.tsv.gz", "wt") as mh, gzip.open(out/"pvar_quality_mask.tsv.gz", "wt") as ph, info_output(info_path, args.tabix) as ih:
        mw, pw, iw = tsv_writer(mh, AUDIT_FIELDS), tsv_writer(ph, MASK_FIELDS), tsv_writer(ih, ["chrom", "pos", "ref", "alt", "info"])
        for source in paths:
            chrom = source["chrom"]; counts = Counter()
            print(f"[dataset] type=YGB_MFI chr={chrom} mfi={source['mfi']} pvar={source['pvar']} layout={args.mfi_layout} genotype_counts=unavailable", flush=True)
            header = dict(chrom=chrom, pvar=source["pvar"], declared_build=args.genome_build,
                          build_header_lines=[], recognized_builds=[])
            with tempfile.TemporaryDirectory(prefix=f"mfi-chr{chrom}-", dir=out) as temporary:
                left = ordered(mfi_rows(source["mfi"], chrom, args.mfi_layout), "mfi", args.sort_inputs, temporary, args.sort_memory_mb)
                right = ordered(pvar_rows(source["pvar"], chrom, args.genome_build, header), "pvar", args.sort_inputs, temporary, args.sort_memory_mb)
                for pos, ms, ps in merged_groups(iter(position_groups(left)), iter(position_groups(right))):
                    decision = compare(ms, ps, args.min_info, args.min_maf)
                    counts["mfi_rows"] += len(ms); counts["pvar_rows"] += len(ps)
                    counts["positions"] += 1
                    counts["position_"+decision["match_status"]] += 1
                    counts["quality_pass"] += decision["quality_pass"]
                    if decision["quality_status"] != "not_evaluated": counts["quality_status_"+decision["quality_status"]] += 1
                    for m in ms:
                        mw.writerow(dict(m, **(ps[0] if len(ps) == 1 else {}), **decision))
                    for p in ps:
                        pw.writerow(dict(p, **(ms[0] if len(ms) == 1 else {}), **decision))
                    if decision["quality_pass"]:
                        iw.writerow(dict(chrom=chrom, pos=pos, ref=ps[0]["pvar_ref"], alt=ps[0]["pvar_alt"], info=ms[0]["info_raw"]))
            if not counts["mfi_rows"] or not counts["pvar_rows"]:
                raise ValueError(f"Chromosome {chrom}: empty MFI or PVAR; no complete quality contract")
            header["recognized_builds"] = sorted(set(header["recognized_builds"]))
            header["verification"] = "declaration_and_compatible_header" if header["recognized_builds"] else "declaration_only_header_uninformative"
            print(f"[build-check] chr={chrom} declared={args.genome_build} header_builds={','.join(header['recognized_builds']) or 'none'} status={header['verification']}", flush=True)
            print(f"[dataset] chr={chrom} mfi_rows={counts['mfi_rows']} pvar_rows={counts['pvar_rows']} quality_pass={counts['quality_pass']} missing_MFI_positions={counts['position_mfi_missing']} INFO_threshold={args.min_info} MAF_threshold={args.min_maf}", flush=True)
            header_audits.append(header); by_chrom.append(dict(chrom=chrom, **counts)); total.update(counts)
    if args.tabix and total["quality_pass"]:
        import pysam
        pysam.tabix_index(str(info_path), seq_col=0, start_col=1, end_col=1, line_skip=1, zerobased=False, force=True)
    fields = ["chrom", *sorted(set().union(*(r.keys() for r in by_chrom)) - {"chrom"})]
    with (out/"summary.tsv").open("w") as handle:
        writer = tsv_writer(handle, fields)
        for row in by_chrom: writer.writerow({k: row.get(k, 0) for k in fields})
        writer.writerow(dict(chrom="all", **{k: total[k] for k in fields if k != "chrom"}))
    return dict(status="complete" if total["quality_pass"] else "no_usable_exact_high_quality_contrast", schema=VERSION,
                genome_build=args.genome_build, mfi_layout=args.mfi_layout, mfi_layout_columns=(
                    "id rsid pos allele1 allele2 maf minor_allele info" if args.mfi_layout == "v3" else
                    "id rsid pos allele1 allele2 minor_allele maf info"),
                counts=dict(total), chromosomes=by_chrom, pvar_build_audits=header_audits,
                source_files=paths, source_documentation=SOURCES, parameters=vars(args), limitations=LIMITATIONS,
                genotype_access="none; PGEN, PSAM and .acount not read", count_evidence="unknown_from_MFI; no observed AC/AN produced",
                target_info_policy="Only unique exact/swapped SNV matches passing all declared quality checks; absent rows must remain unknown/excluded in projection",
                tabix_index="created" if args.tabix and total["quality_pass"] else "not_created_no_pass_rows" if args.tabix else "not_requested",
                memory="Streaming coordinate merge; at most one coordinate group (cap 10000 rows). Optional external sort uses the declared metadata buffer and temporary disk.")


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("mfi", "pvar"):
        group = p.add_mutually_exclusive_group(required=True)
        group.add_argument("--"+name, help="Single chromosome metadata file; use one --chromosomes value")
        group.add_argument("--"+name+"-template", help="Path with literal {chrom}; quote it in the shell")
    p.add_argument("--chromosomes", default="1-22")
    p.add_argument("--genome-build", choices=("GRCh37",), required=True, help="Explicit declaration; conflicting PVAR build headers fail")
    p.add_argument("--mfi-layout", choices=("v3", "legacy_doc"), default="v3", help="v3: column6=MAF/7=minor allele; legacy_doc is the opposite order in 2018 prose")
    p.add_argument("--min-info", type=float, default=.8)
    p.add_argument("--min-maf", type=float, default=0., help="Require valid MAF [0,.5]; optionally apply a higher floor")
    p.add_argument("--sort-inputs", action="store_true", help="External bounded-memory sort of metadata if positions are not ordered")
    p.add_argument("--sort-memory-mb", type=int, default=128)
    p.add_argument("--tabix", action="store_true", help="Write BGZF target_info.tsv.gz and its tabix index (requires pysam)")
    p.add_argument("--out", required=True)
    return p


def main(argv=None):
    try:
        result = run(parser().parse_args(argv))
        print(json.dumps(dict(status=result["status"], counts=result["counts"]), sort_keys=True))
        return 0
    except (ValueError, OSError, RuntimeError, subprocess.CalledProcessError) as exc:
        raise SystemExit(f"ygb-mfi: {exc}")


# Mfi Merge
# ======================================================================
_description_mfi_merge = 'Merge completed chromosome MFI audits into one exact PVAR-bound INFO table.'

from analysis_integrity import identity, validate_manifest


def merge_checked_sources(directories):
    result=[];chroms=set();contract=None
    for directory in directories:
        directory=Path(directory)
        m=validate_manifest(directory,require_evidence=True)
        if m.get('schema')!='ygb-mfi-1.0' or m.get('genome_build')!='GRCh37' or m.get('status') not in {'complete','no_usable_exact_high_quality_contrast'}:
            raise ValueError('Not a completed GRCh37 MFI audit: '+str(directory))
        params=m.get('parameters',{})
        current={k:params.get(k) for k in ('mfi_layout','min_info','min_maf')}
        if contract is None:contract=current
        elif current!=contract:raise ValueError('Chromosome MFI quality thresholds/layout differ')
        source_files=m.get('source_files',[])
        for source in source_files:
            c=source['chrom']
            if c in chroms: raise ValueError('Overlapping chromosome audits')
            chroms.add(c)
            for key in ('mfi','pvar'):
                saved=m.get('inputs',{}).get(str(Path(source[key]).resolve()))
                if not saved or identity(source[key],full='sha256' in saved)!=saved:
                    raise ValueError('Original source differs from its MFI audit: '+source[key])
        result.append((directory,m))
    if not result:raise ValueError('No MFI audit directories')
    return sorted(result,key=lambda pair:min(int(s['chrom']) for s in pair[1]['source_files']))


def merge_inputs(raw):
    result=[]
    for directory,m in merge_checked_sources(raw['directories']):
        result.append(InputPath(directory,'directory'))
        result += [InputPath(s[key]) for s in m['source_files'] for key in ('mfi','pvar')]
    return result


@transactional('manifest.json',resolve_inputs=merge_inputs,input_prefixes=())
def merge_merge(directories,out):
    import pysam
    sources=merge_checked_sources(directories);out=Path(out);counts=Counter();seen=set();last=None
    target=out/'target_info.tsv.gz';n=0
    with pysam.BGZFile(str(target),'wb') as handle:
        handle.write(b'chrom\tpos\tref\talt\tinfo\n')
        for directory,m in sources:
            counts.update(m.get('counts',{}))
            with gzip.open(directory/'target_info.tsv.gz','rt',newline='') as inp:
                reader=csv.DictReader(inp,delimiter='\t')
                if reader.fieldnames!=['chrom','pos','ref','alt','info']:raise ValueError('Unexpected quality table schema')
                for row in reader:
                    key=(int(row['chrom']),int(row['pos']))
                    if last is not None and key<=last:raise ValueError('Quality records overlap or are not globally sorted')
                    last=key;n+=1
                    handle.write(('\t'.join(row[c] for c in reader.fieldnames)+'\n').encode())
    if n:pysam.tabix_index(str(target),seq_col=0,start_col=1,end_col=1,line_skip=1,zerobased=False,force=True)
    if n!=counts['quality_pass']:raise ValueError('Merged quality row count does not reconcile with input audits')
    return dict(status='complete' if n else 'no_usable_exact_high_quality_contrast',schema='ygb-mfi-1.0',
        genome_build='GRCh37',counts=dict(counts),mfi_layout=sources[0][1]['mfi_layout'],
        parameters={k:sources[0][1]['parameters'][k] for k in ('mfi_layout','min_info','min_maf')},
        source_files=[s for _,m in sources for s in m['source_files']],
        chromosome_manifests=[identity(d/'manifest.json',full=True) for d,_ in sources],
        tabix_index='created' if n else 'not_created_no_pass_rows',
        evidence='Exact PVAR-bound imputation quality only; no genotype counts or WGS event claims',
        limits=['Missing contrasts remain excluded/unknown. Original MFI/PVAR inputs must match each source audit.'])


def merge_main(argv=None):
    p=argparse.ArgumentParser(description=_description_mfi_merge)
    p.add_argument('--directories-json',required=True);p.add_argument('--out',required=True)
    a=p.parse_args(argv);m=merge_merge(json.loads(a.directories_json),a.out)
    print(json.dumps(dict(status=m['status'],counts=m['counts']),sort_keys=True));return 0


def cli(argv=None):
    """Dispatch auxiliary commands owned by this module."""
    import sys
    argv = list(sys.argv[1:] if argv is None else argv)
    routes = {'merge': merge_main}
    entry = routes[argv.pop(0)] if argv and argv[0] in routes else main
    return entry(argv)


# Count prespecified nucleotide alleles in an autosomal PGEN candidate panel.
from array import array
from collections import defaultdict
import os

import numpy as np
from allele_measurement import BASES as panel_BASES, PanelRecord, dosage_plan, read_counted_dosage, panel_pvar

panel_VERSION = "panel-targets-1.0"
panel_MISSING = {"", ".", "NA", "nan", "None"}
FIELDS = ["site_id", "chrom", "pos", "target_build", "target_ref", "target_alts", "requested_bases", "structural_ref_requested", "allele", "allele_role",
          "population", "group_kind", "evidence_kind", "measurement_status", "counting_scope", "pvar_index",
          "panel_alleles", "allele_idx", "reference_label_relation", "n_panel_samples", "n_selected_samples",
          "n_called", "n_missing", "n_carriers", "AC", "AN", "AF", "call_rate"]
AVAILABILITY = ["site_id", "chrom", "pos", "target_ref", "target_alts", "requested_bases", "structural_ref_requested", "panel_record_count", "panel_representation",
                "invalid_reason", "reference_label_relation", "n_requested_bases", "n_measurable_bases",
                "measurable_bases", "unavailable_bases", "joint_multiallelic_inference"]
LIMITS = [
    "Counts are measured PGEN hardcalls from the declared evidence source. Imputed hardcalls are not posterior dosages or observed WGS chromosomes; this module never calls read_dosages.",
    "Every base has its own callable AN. Missing encoded genotypes and unencoded bases are distinct; sums of split-ALT counts do not establish a native joint multiallelic genotype.",
    "A single biallelic row may be an incomplete split. Its REF is not reconstructed as two minus ALT. REF is counted only when directly encoded as an ALT or in an eligible native multiallelic row.",
    "When targets declare requested_bases, only that exact subset is counted. A structural assembly REF outside this subset is retained for representation checks but never added as a requested or observed allele.",
    "All same-position PVAR companions are checked before quality filtering. A hidden low-quality or non-SNV companion cannot create a false native-REF measurement.",
    "No liftover, strand complement, mutation-age inference, selection test, or new third-allele discovery is performed.",
    "Autosomes only; diploid hardcall AN=2*n_called. X/Y are rejected explicitly because their actual sample ploidy requires a separate contract.",
    "Population labels are supplied by the user. ALL is the selected pooled cohort, not ancestry-adjusted; stratified frequencies do not remove relatedness, ascertainment or batch effects.",
    "Build declarations and recognized PVAR headers are checked, but a FASTA reference audit belongs to the upstream data audit.",
]


def build(value):
    value = value.removeprefix("GRCh")
    if value not in {"37", "38"}: raise ValueError("Require explicit GRCh37 or GRCh38")
    return "GRCh"+value


def chrom(value):
    value = str(value).removeprefix("chr")
    if value not in {str(i) for i in range(1, 23)}:
        raise ValueError("panel targets support autosomes 1-22 only; X/Y require actual ploidy and are explicitly unsupported")
    return value


def table(path, required):
    with text_open(path) as handle:
        names = None
        for line_no, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("##"): continue
            values = line.split()
            if names is None:
                names = [v.lstrip("#") for v in values]
                if len(set(names)) != len(names) or not set(required) <= set(names):
                    raise ValueError(f"{path}: need unique columns {','.join(required)}")
                continue
            if len(values) != len(names): raise ValueError(f"{path}:{line_no}: malformed table row")
            yield dict(zip(names, values))
        if names is None: raise ValueError(f"Empty table: {path}")


def load_targets(path, maximum, declared_build=None):
    result, ids, coordinates = [], set(), set()
    for raw in table(path, ("site_id", "chrom", "pos", "ref", "alts")):
        for column in ("build", "genome_build", "assembly", "target_build"):
            if raw.get(column) not in panel_MISSING | {None}:
                observed = build(raw[column])
                if declared_build is not None and observed != build(declared_build):
                    raise ValueError(f"Target {raw['site_id']} {column}={raw[column]} conflicts with --target-build {declared_build}")
        c, pos, ref, alts = chrom(raw["chrom"]), int(raw["pos"]), raw["ref"].upper(), raw["alts"].upper().split(",")
        sid = raw["site_id"]
        if sid in panel_MISSING or sid in ids or (c, pos) in coordinates:
            raise ValueError("Targets need unique nonmissing site_id and unique coordinates")
        if pos < 1 or ref not in panel_BASES or not 1 <= len(alts) <= 3 or len(set(alts)) != len(alts) or any(a not in panel_BASES or a == ref for a in alts):
            raise ValueError("Targets require 1-based coordinates and distinct A/C/G/T REF/ALTs")
        requested = raw["requested_bases"].upper().split(",") if "requested_bases" in raw else [ref, *alts]
        if not requested or len(requested) != len(set(requested)) or not set(requested) <= {ref, *alts}:
            raise ValueError("requested_bases must be a nonempty distinct subset of the structural REF+ALT labels")
        ids.add(sid); coordinates.add((c, pos))
        result.append(dict(site_id=sid, chrom=c, pos=pos, ref=ref, alts=alts, requested_bases=requested))
        if maximum and len(result) > maximum: raise ValueError(f"Target cap {maximum} exceeded; choose candidates or explicitly increase --max-targets")
    if not result: raise ValueError("No target sites")
    return sorted(result, key=lambda r: (int(r["chrom"]), r["pos"]))


def template(value, chromosome, name):
    if value.count("{chrom}") != 1 or re.search(r"[{}]", value.replace("{chrom}", "")):
        raise ValueError(f"{name} must contain one literal {{chrom}} placeholder")
    return Path(value.format(chrom=chromosome)).expanduser().resolve()


def panel_source_paths(raw):
    targets = load_targets(raw["targets"], raw["max_targets"], raw["target_build"])
    sources = []
    for c in sorted({t["chrom"] for t in targets}, key=int):
        prefix = template(raw["pgen_template"], c, "--pgen-template")
        if prefix.suffix == ".pgen": raise ValueError("--pgen-template is a prefix without .pgen")
        pvar = template(raw["pvar_template"], c, "--pvar-template") if raw.get("pvar_template") else panel_pvar(prefix)
        sources.append(dict(chrom=c, pgen=str(prefix)+".pgen", pvar=str(pvar), psam=str(prefix)+".psam"))
    return targets, sources


def panel_resolve_inputs(raw):
    _, sources = panel_source_paths(raw)
    result = [InputPath(row[k], "file") for row in sources for k in ("pgen", "pvar", "psam")]
    if raw.get("quality_info"):
        parent = Path(raw["quality_info"]).expanduser().resolve().parent
        if (parent/"manifest.json").is_file(): result.append(InputPath(parent, "directory"))
    return result


def quality_contract(args, sources):
    if not args.quality_info:
        if args.evidence_kind != "direct_gt": raise ValueError("imputed_hardcall requires --quality-info; PGEN alone is not imputation QC")
        return dict(status="direct_gt_declared_no_INFO", interpretation="User-declared direct genotype source; PVAR FILTER checked, no per-genotype read-depth certification")
    quality = Path(args.quality_info).expanduser().resolve(); manifest = quality.parent/"manifest.json"
    if manifest.is_file():
        proof = validate_manifest(quality.parent, require_evidence=True)
        if proof.get("schema") != "ygb-mfi-1.0" or quality.name != "target_info.tsv.gz":
            raise ValueError("Existing quality manifest is not the YGB MFI target_info contract")
        if proof.get("genome_build") != build(args.panel_build): raise ValueError("Quality INFO build differs from declared panel build")
        for source in sources:
            path = str(Path(source["pvar"]).resolve()); saved = proof.get("inputs", {}).get(path)
            if not saved: raise ValueError("MFI quality does not bind this exact PVAR: "+path)
            current = identity(path, full="sha256" in saved)
            keys = ("size", "sha256") if "sha256" in saved else ("size", "mtime_ns")
            if any(current.get(k) != saved.get(k) for k in keys): raise ValueError("PVAR changed since MFI conversion: "+path)
        if args.quality_build and build(args.quality_build) != proof["genome_build"]:
            raise ValueError("Explicit --quality-build conflicts with MFI manifest")
        return dict(status="verified_mfi_output_and_original_PVAR", manifest=identity(manifest, full=True), genome_build=proof["genome_build"])
    if not args.quality_build: raise ValueError("Standalone INFO without an MFI manifest requires explicit --quality-build")
    if build(args.quality_build) != build(args.panel_build): raise ValueError("Quality INFO build differs from declared panel build")
    return dict(status="standalone_INFO_build_declared_not_source_verified", genome_build=build(args.quality_build))


def load_quality(path, targets):
    if not path: return {}
    wanted = {(t["chrom"], t["pos"]) for t in targets}; result = {}
    for row in table(path, ("chrom", "pos", "ref", "alt", "info")):
        coordinate = chrom(row["chrom"]), int(row["pos"])
        if coordinate not in wanted: continue
        ref, alt = row["ref"], row["alt"]
        if ref not in panel_BASES or alt not in panel_BASES or ref == alt: raise ValueError("Quality table requires individual SNV contrasts, not a comma-joined ALT")
        key = (*coordinate, ref, alt)
        if key in result: raise ValueError("Duplicate quality contrast: "+str(key))
        value = None if row["info"] in panel_MISSING else float(row["info"])
        if value is not None and (not math.isfinite(value) or not 0 <= value <= 1): raise ValueError("INFO must be missing or finite in [0,1]")
        result[key] = value
    return result


def index_pvar(path, chromosome, targets, quality, use_quality, min_info, declared):
    """One metadata pass: exact row indexes plus compact native allele offsets."""
    wanted = {t["pos"] for t in targets}; found = {p: [] for p in wanted}; invalid = {}; nrecords = Counter()
    offsets = array("Q", [0]); names = None; n = 0; headers = []; header_builds = set()
    with text_open(path) as handle:
        for line_no, line in enumerate(handle, 1):
            if not line.strip(): continue
            if line.startswith("##"):
                if names is not None: raise ValueError("PVAR metadata appears after its column header")
                builds = check_build_header(line, declared); header_builds.update(builds)
                if builds: headers.append(line.strip())
                continue
            fields = line.split()
            if names is None:
                names = [v.lstrip("#") for v in fields]
                if len(names) != len(set(names)) or not {"CHROM", "POS", "ID", "REF", "ALT"} <= set(names):
                    raise ValueError("PVAR requires unique CHROM POS ID REF ALT columns")
                continue
            if len(fields) != len(names): raise ValueError(f"{path}:{line_no}: malformed PVAR row")
            row = dict(zip(names, fields)); c, pos = chrom(row["CHROM"]), int(row["POS"])
            if c != chromosome or pos < 1: raise ValueError("PVAR chromosome/position conflicts with its declared template chromosome")
            alleles = (row["REF"], *row["ALT"].split(","))
            if any(not a for a in alleles): raise ValueError("Empty PVAR allele label makes allele offsets unreliable")
            offsets.append(offsets[-1]+len(alleles))
            if pos in wanted:
                nrecords[pos] += 1
                if nrecords[pos] > 64:
                    invalid[pos] = "too_many_same_position_companions"
                elif len(set(alleles)) != len(alleles) or not set(alleles) <= panel_BASES or not 2 <= len(alleles) <= 4:
                    invalid[pos] = "non_snv_or_invalid_companion_at_locus"
                else:
                    hq = frozenset(a for a in alleles[1:] if not use_quality or (
                        quality.get((c, pos, alleles[0], a)) is not None and quality[c, pos, alleles[0], a] >= min_info))
                    found[pos].append(PanelRecord(c, pos, n, alleles, row.get("FILTER", "PASS") in {"PASS", "."}, hq, row["ID"]))
            n += 1
    if names is None or not n: raise ValueError("PVAR has no variants")
    return found, invalid, nrecords, np.frombuffer(offsets, dtype=np.uint64), dict(
        n_pvar_rows=n, allele_offset_bytes=len(offsets)*offsets.itemsize, declared_build=declared,
        build_headers=headers, recognized_builds=sorted(header_builds),
        build_verification="declaration_and_compatible_header" if header_builds else "declaration_only_header_uninformative")


def load_sample_selection(path):
    if not path: return None
    result = {}
    for row in table(path, ("sample_id",)):
        sid = row["sample_id"]
        if sid in panel_MISSING or sid in result: raise ValueError("Samples TSV needs unique sample_id values (PSAM IID)")
        population = row.get("population")
        if population is not None and population in panel_MISSING: population = "UNKNOWN"
        result[sid] = population
    if not result: raise ValueError("Empty sample selection")
    return result


def sample_groups(psam, selection):
    ids = [r["IID"] for r in table(psam, ("IID",))]
    if not ids or len(set(ids)) != len(ids) or any(i in panel_MISSING for i in ids):
        raise ValueError("PSAM needs nonmissing unique IID; ambiguous FID/IID pairs cannot be matched by sample_id")
    lookup = {sid: i for i, sid in enumerate(ids)}
    if selection is not None and not set(selection) <= lookup.keys():
        raise ValueError("Selected sample IDs are absent from PSAM")
    chosen = ids if selection is None else [sid for sid in ids if sid in selection]
    groups = [("ALL", "selected_pooled_unadjusted", np.asarray([lookup[s] for s in chosen], dtype=np.int64))]
    if selection is not None and any(v is not None for v in selection.values()):
        populations = defaultdict(list)
        for sid in chosen: populations[selection[sid] or "UNKNOWN"].append(lookup[sid])
        groups.extend((pop, "user_population_label", np.asarray(indices, dtype=np.int64)) for pop, indices in sorted(populations.items()))
    return len(ids), groups


def plan_target(target, records, invalid_reason, nrecords):
    native = len(records) == 1 and len(records[0].alleles) > 2 and nrecords == 1
    representation = "native_multiallelic_row" if native else "biallelic_or_split_rows" if records and all(len(r.alleles) == 2 for r in records) else "mixed_or_unavailable"
    panel_refs = {r.alleles[0] for r in records}; all_bases = set().union(*(set(r.alleles) for r in records)) if records else set()
    relation = "same_REF_label" if panel_refs == {target["ref"]} else "target_REF_explicitly_in_panel_alleles" if target["ref"] in all_bases else "target_REF_not_encoded"
    reason = invalid_reason or ("target_reference_not_represented" if records and target["ref"] not in all_bases else None)
    requested = set(target.get("requested_bases", [target["ref"], *target["alts"]]))
    entries = []
    for index, base in enumerate([target["ref"], *target["alts"]]):
        if base not in requested: continue
        plan = dict(status=reason) if reason else dosage_plan(records, base)
        entries.append(dict(site_id=target["site_id"], chrom=target["chrom"], pos=target["pos"],
            target_ref=target["ref"], target_alts=",".join(target["alts"]), allele=base,
            requested_bases=",".join(sorted(requested)), structural_ref_requested=int(target["ref"] in requested),
            allele_role="catalog_REF" if index == 0 else f"catalog_ALT_{index}_not_age_rank",
            measurement_plan=plan, reference_label_relation=relation))
    available = [e["allele"] for e in entries if e["measurement_plan"]["status"] == "assayed_pass"]
    audit = dict(site_id=target["site_id"], chrom=target["chrom"], pos=target["pos"], target_ref=target["ref"], target_alts=",".join(target["alts"]),
                 requested_bases=",".join(sorted(requested)), structural_ref_requested=int(target["ref"] in requested),
                 panel_record_count=nrecords, panel_representation=representation, invalid_reason=reason or "none", reference_label_relation=relation,
                 n_requested_bases=len(entries), n_measurable_bases=len(available), measurable_bases=",".join(available) or "NA",
                 unavailable_bases=",".join(e["allele"] for e in entries if e["allele"] not in available) or "NA",
                 joint_multiallelic_inference="native_encoding_only_not_new_variant_discovery" if native and not reason else "not_established_by_separate_ALT_counts")
    return entries, audit


def count_rows(entry, counts, groups, total_samples, args):
    plan = entry["measurement_plan"]; available = plan["status"] == "assayed_pass"
    base = dict(entry, target_build=build(args.target_build), evidence_kind=args.evidence_kind,
                measurement_status=plan["status"], counting_scope=plan.get("measurement_scope", "unavailable"),
                pvar_index=plan.get("pvar_index", "NA"), allele_idx=plan.get("allele_idx", "NA"),
                panel_alleles=",".join(plan.get("panel_alleles", [])) or "NA", n_panel_samples=total_samples)
    for population, kind, indices in groups:
        row = dict(base, population=population, group_kind=kind, n_selected_samples=len(indices))
        if available:
            values = counts[indices]; called = values >= 0; n_called = int(called.sum())
            ac = int(values[called].sum()); an = 2*n_called
            row.update(n_called=n_called, n_missing=len(indices)-n_called, n_carriers=int(np.sum(values[called] > 0)),
                       AC=ac, AN=an, AF=count_af(ac,an) if an else "NA", call_rate=n_called/len(indices))
        else:
            row.update({k: "NA" for k in ("n_called", "n_missing", "n_carriers", "AC", "AN", "AF", "call_rate")})
        yield row


def writer(handle, fields):
    result = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval="NA")
    result.writeheader(); return result


@transactional("manifest.json", input_files=("targets", "samples", "quality_info"), resolve_inputs=panel_resolve_inputs, input_prefixes=())
def panel_run(args):
    if build(args.target_build) != build(args.panel_build): raise ValueError("Targets and panel builds must match; use an independently audited mapping before this module")
    if args.max_targets < 0 or not 1 <= args.chunk_size <= 256 or not math.isfinite(args.min_info) or not 0 <= args.min_info <= 1:
        raise ValueError("Invalid target cap/chunk size/minimum INFO")
    targets, sources = panel_source_paths(vars(args)); quality_proof = quality_contract(args, sources)
    quality = load_quality(args.quality_info, targets); selection = load_sample_selection(args.samples)
    by_chrom = defaultdict(list)
    for t in targets: by_chrom[t["chrom"]].append(t)
    out = Path(args.out); total = Counter(); chromosome_audits = []; saved_plans = []
    with gzip.open(out/"allele_counts.tsv.gz", "wt") as ch, (out/"target_availability.tsv").open("w") as ah, (out/"sample_groups.tsv").open("w") as sh:
        cw, aw, sw = writer(ch, FIELDS), writer(ah, AVAILABILITY), writer(sh, ["chrom", "population", "group_kind", "n_panel_samples", "n_selected_samples"])
        for source in sources:
            c = source["chrom"]; n_samples, groups = sample_groups(source["psam"], selection)
            print(f"[dataset] chr={c} pgen={source['pgen']} pvar={source['pvar']} psam={source['psam']} evidence={args.evidence_kind} actual_PSAM_N={n_samples} selected_N={len(groups[0][2])}", flush=True)
            for pop, kind, indices in groups:
                sw.writerow(dict(chrom=c, population=pop, group_kind=kind, n_panel_samples=n_samples, n_selected_samples=len(indices)))
            found, invalid, nrecords, offsets, audit = index_pvar(source["pvar"], c, by_chrom[c], quality,
                bool(args.quality_info), args.min_info, build(args.panel_build))
            print(f"[build-check] chr={c} targets={build(args.target_build)} panel={build(args.panel_build)} header_builds={','.join(audit['recognized_builds']) or 'none'} status={audit['build_verification']} quality={quality_proof['status']}", flush=True)
            selected = []; reader_audit = Counter()
            for target in by_chrom[c]:
                entries, availability = plan_target(target, found[target["pos"]], invalid.get(target["pos"]), nrecords[target["pos"]])
                aw.writerow(availability); total["target_sites"] += 1
                for entry in entries:
                    saved_plans.append(entry); total["requested_nucleotides"] += 1
                    total["status_"+entry["measurement_plan"]["status"]] += 1
                    if entry["measurement_plan"]["status"] == "assayed_pass": selected.append(entry)
                    else:
                        for row in count_rows(entry, None, groups, n_samples, args): cw.writerow(row)
            selected.sort(key=lambda e: (e["measurement_plan"]["pvar_index"], e["measurement_plan"]["allele_idx"]))
            if selected:
                import pgenlib
                with pgenlib.PgenReader(os.fsencode(source["pgen"]), raw_sample_ct=n_samples, allele_idx_offsets=offsets) as reader:
                    if reader.get_raw_sample_ct() != n_samples or reader.get_variant_ct() != len(offsets)-1:
                        raise ValueError("PGEN dimensions differ from the actual PSAM/PVAR")
                    for start in range(0, len(selected), args.chunk_size):
                        entries = selected[start:start+args.chunk_size]
                        buffer = np.empty((len(entries), n_samples), dtype=np.int8)
                        for i, entry in enumerate(entries):
                            buffer[i] = read_counted_dosage(reader, entry["measurement_plan"], n_samples, reader_audit)
                        for entry, counts in zip(entries, buffer):
                            for row in count_rows(entry, counts, groups, n_samples, args): cw.writerow(row)
                total["measured_nucleotides"] += len(selected)
            audit.update(chrom=c, sources=source, n_panel_samples=n_samples, n_selected_samples=len(groups[0][2]),
                         n_measurable_nucleotides=len(selected), hardcall_measurement_audit=dict(reader_audit),
                         hardcall_measurement_audit_scope="full_PSAM_before_sample_selection",
                         pgen_dimensions="checked" if selected else "not_opened_no_measurable_base", max_genotype_buffer_bytes=args.chunk_size*n_samples)
            requested = sum(len(t["requested_bases"]) for t in by_chrom[c])
            print(f"[dataset] chr={c} requested_nucleotides={requested} measurable={len(selected)} unavailable_NA={requested-len(selected)} full_PSAM_called_nucleotide_person_calls={reader_audit['called_measurements']} full_PSAM_missing_nucleotide_person_calls={reader_audit['missing_measurements']}", flush=True)
            chromosome_audits.append(audit)
    (out/"measurement_plans.json").write_text(json.dumps(dict(schema="panel-nucleotide-count-1",
        genome_build=build(args.panel_build), evidence_kind=args.evidence_kind, measurements=saved_plans), indent=2)+"\n")
    return dict(status="complete" if total["measured_nucleotides"] else "no_usable_exact_high_quality_contrast", schema=panel_VERSION,
                counts=dict(total), target_build=build(args.target_build), panel_build=build(args.panel_build),
                target_build_contract="CLI checked against each nonmissing build/genome_build/assembly/target_build column; no relabeling or liftover",
                quality_contract=quality_proof, chromosomes=chromosome_audits, parameters=vars(args), limitations=LIMITS,
                evidence_kind=args.evidence_kind, evidence_source="user-declared; PGEN itself does not certify WGS/direct versus imputed provenance",
                genotype_semantics="PGEN hardcall 0/1/2 or missing -9; no posterior dosages; actual PSAM N; autosomal AN=2*n_called",
                memory="One PVAR pass per chromosome; compact uint64 allele offsets plus target-only metadata; bounded int8 genotype chunks, never the full variant-by-person matrix",
                inference="Prespecified nucleotide-frequency descriptions only; separate ALT measurements do not establish joint tri-allelism")


def panel_parser():
    p = argparse.ArgumentParser(description='Count prespecified nucleotide alleles in an autosomal PGEN candidate panel.\n\nTargets require exact chrom/pos/ref/alts and the same declared assembly as the\npanel. This is bounded candidate follow-up, not a variant discovery scan. Every\nsame-position PVAR companion is retained before applying quality. Counts use\nPGEN hardcalls and actual PSAM sample numbers; stored posterior dosages are not\nread. A missing/unencoded allele is unavailable, never imputed as zero.\n')
    p.add_argument("--targets", required=True, help="TSV: site_id chrom pos ref alts; optional requested_bases restricts counting to that REF+ALT subset")
    for name in ("target-build", "panel-build"):
        p.add_argument("--"+name, required=True, choices=("37", "38", "GRCh37", "GRCh38"))
    p.add_argument("--pgen-template", required=True, help="PGEN prefix with {chrom}, e.g. /mnt/f/gen/ygb/38/imp/chr{chrom}; .pgen/.psam appended")
    p.add_argument("--pvar-template", help="Explicit .pvar or .pvar.zst with {chrom}; required when both companions exist")
    p.add_argument("--evidence-kind", choices=("direct_gt", "imputed_hardcall"), required=True)
    p.add_argument("--quality-info", help="Exact chrom pos ref alt info table; required for imputed hardcalls")
    p.add_argument("--quality-build", choices=("37", "38", "GRCh37", "GRCh38"), help="Required for standalone INFO without the validated MFI manifest")
    p.add_argument("--min-info", type=float, default=.8)
    p.add_argument("--samples", help="Optional TSV sample_id (=unique PSAM IID), optional population; otherwise ALL uses actual PSAM roster")
    p.add_argument("--max-targets", type=int, default=5000, help="Candidate cap; 0 explicitly removes it")
    p.add_argument("--chunk-size", type=int, default=16)
    p.add_argument("--out", required=True)
    return p


def panel_main(argv=None):
    try:
        result = panel_run(panel_parser().parse_args(argv))
        print(json.dumps(dict(status=result["status"], counts=result["counts"]), sort_keys=True))
        return 0
    except (ValueError, OSError, RuntimeError, KeyError) as exc:
        raise SystemExit(f"panel-targets: {exc}")


if __name__ == "__main__":
    import sys
    if sys.argv[1:2] == ["panel-targets"]:
        del sys.argv[1]
        raise SystemExit(panel_main())
    else:
        raise SystemExit(cli())
