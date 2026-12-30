#!/usr/bin/env python3
"""format workflow utilities; use --help for commands."""

from __future__ import annotations

# Shared readable path registry; fingerprints remain in QC metadata.
import sys as _layout_sys
from pathlib import Path as _LayoutPath
_layout_root = next(p for p in _LayoutPath(__file__).resolve().parents if (p / "0f" / "workflow_layout.py").is_file())
_layout_sys.path.append(str(_layout_root / "0f"))
from workflow_layout import named_directory



# 🚩 gwas_alleles
"""Indexed FASTA access and sequence allele normalization (1-based positions)."""
from runtime_paths import DATA
from contextlib import nullcontext
import ref_alleles
from ref_alleles import IndexedFasta, assign_pair, Annotation


def normalize(pos, ref, alt, fasta=None, chrom=None):
	"""Trim identical sequence and, with FASTA, left-align repeat indels."""
	if ref == alt or not ref or not alt or not set(ref + alt) <= set("ACGT"):
		raise ValueError("Expected two distinct DNA alleles")
	while ref[-1] == alt[-1]:
		if min(len(ref), len(alt)) == 1:
			if fasta is None or pos <= 1 or len(ref) == len(alt):
				break
			previous = fasta.fetch(chrom, pos - 1, 1)
			if previous not in "ACGT":
				break
			ref, alt, pos = previous + ref, previous + alt, pos - 1
		ref, alt = ref[:-1], alt[:-1]
	while min(len(ref), len(alt)) > 1 and ref[0] == alt[0]:
		ref, alt, pos = ref[1:], alt[1:], pos + 1
	return pos, ref, alt


def id_alleles(snp, pos):
	fields = snp.split(":")
	if len(fields) != 4 or fields[1] != str(pos):
		return None
	ref, alt = fields[2:]
	if not ref or not alt or ref == alt or not set(ref + alt) <= set("ACGT"):
		return None
	return ref, alt


# 🚩 gwas_liftover
"""Stream a complete standardized GWAS through UCSC liftOver, retaining X/Y."""
import argparse
from collections import Counter
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile


PRIMARY_CHROMOSOMES = frozenset(str(c) for c in range(1, 26))

# GRC PAR intervals, inclusive and 1-based. Keep source-X PAR associations on
# X when a chain picks the homologous Y representation. True source-Y and
# non-PAR mappings are not changed.
PAR = {
	37: ((60001, 2699520, 10001, 2649520), (154931044, 155260560, 59034050, 59363566)),
	38: ((10001, 2781479, 10001, 2781479), (155701383, 156030895, 56887903, 57217415)),
}


def source_x_par_target(source_chr, source_pos, source_build, target_build, mapping):
	if chrom(source_chr) != "23" or chrom(mapping[0]) != "24":
		return mapping
	start, end = int(mapping[1]) + 1, int(mapping[2])
	for old, new in zip(PAR[source_build], PAR[target_build]):
		if old[0] <= int(source_pos) <= old[1] and new[2] <= start <= end <= new[3]:
			result = list(mapping)
			offset = new[0] - new[2]
			result[0], result[1], result[2] = "chrX", str(start - 1 + offset), str(end + offset)
			return result
	return mapping


def identity(path):
	p = Path(path).resolve()
	s = p.stat()
	return [str(p), s.st_size, s.st_mtime_ns]


def chrom(value):
	value = value.upper().removeprefix("CHR")
	return {"X": "23", "XY": "23", "PAR1": "23", "PAR2": "23", "Y": "24", "M": "25", "MT": "25"}.get(value, value)


def ucsc(value):
	return "chr" + {"23": "X", "24": "Y", "25": "M"}.get(chrom(value), chrom(value))


def reverse_complement(value):
	if not value or any(c not in "ACGT" for c in value.upper()):
		raise ValueError("non-DNA allele on reverse strand")
	return value.upper().translate(str.maketrans("ACGT", "TGCA"))[::-1]


def sort_workers():
    return "--parallel=" + str(max(1, int(os.getenv("GWAS_SORT_THREADS", "1"))))


def bgzf_workers():
    return str(max(1, int(os.getenv("GWAS_CLEAN_COMP_THREADS", "2"))))


def gwas_liftover_run(a):
	src, dst = Path(a.input), Path(a.output)
	if getattr(a, "read_only_source", False):
		build = recorded_build(src, src.parent.parent)
		if build not in ("NA", str(a.source_build)):
			raise ValueError(f"Input metadata indicates {build}, expected {a.source_build}: {src}")
		if dst.exists() and a.replace == "FALSE":
			raise FileExistsError(f"Use a fresh destination or inspect before --replace TRUE: {dst}")
	if src.resolve() == dst.resolve():
		raise ValueError("Source and target must be distinct; retain the source build")
	qc = Path(a.qc_prefix)
	qc.parent.mkdir(parents=True, exist_ok=True)
	dst.parent.mkdir(parents=True, exist_ok=True)
	state = Path(str(qc) + ".liftover.state.json")
	# Reference files are optional for legacy SNV-only use, but mandatory for
	# preserving sequence-resolved indels. Never interpret a point lift as an
	# indel lift without checking its full reference interval.
	add_ref = getattr(a, "add_ref_allele", False)
	fill_eaf = os.environ.get("FILL_EAF") == "TRUE"
	if fill_eaf:
		import frequency
		eaf_env = dict(os.environ, REF_BUILD=str(a.target_build), QC_PREFIX=str(qc))
	fasta_paths = []
	for option, build in (("source_fasta", a.source_build), ("target_fasta", a.target_build)):
		path = getattr(a, option, None)
		if not path:
			candidate = DATA / f"gen/1hgp/{build}/fasta/GRCH{build}.fasta.gz"
			path = str(candidate) if all(Path(str(candidate) + ext).is_file() for ext in ("", ".fai", ".gzi")) else None
		if add_ref and not path:
			raise ValueError(f"Missing indexed GRCh{build} FASTA")
		fasta_paths.append(path)
	signature = dict(
		version=9,
		eaf=frequency.snapshot(eaf_env) if fill_eaf else None,
		annotation=identity(ref_alleles.__file__) if add_ref else None,
		source=identity(src),
		chain=identity(a.chain),
		source_build=a.source_build,
		target_build=a.target_build,
		fastas=[identity(p) if p else None for p in fasta_paths],
		fasta_indexes=[
			[
				identity(str(p) + ext)
				for ext in ((".fai", ".gzi") if str(p).endswith((".gz", ".bgz", ".bgzf")) else (".fai",))
			]
			if p
			else None
			for p in fasta_paths
		],
	)
	if a.replace == "FALSE" and dst.exists() and state.exists():
		saved = json.loads(state.read_text())
		reports = [Path(str(qc) + ".ref_allele" + suffix) for suffix in (".tsv", ".review.tsv.gz")]
		if (saved.get("signature") == signature and saved.get("output") == identity(dst)
				and (not fill_eaf or all(Path(str(qc)+".eaf"+suffix).is_file() for suffix in (".tsv",".review.tsv.gz")))
				and (not add_ref or all(p.is_file() and p.stat().st_size for p in reports))):
			print("Reuse verified liftover: " + str(dst), flush=True)
			return
	# Invalidate before work; a failed run must not leave a success state.
	state.unlink(missing_ok=True)
	env = dict(os.environ, LC_ALL="C")
	counts = Counter()
	by_chr = Counter()
	source_fasta, target_fasta = [IndexedFasta(p) if p else None for p in fasta_paths]
	if add_ref:
		ref_alleles.check_build(source_fasta, a.source_build)
		ref_alleles.check_build(target_fasta, a.target_build)
	sequence_rows = {}
	unresolved_reasons = {}
	with tempfile.TemporaryDirectory(prefix="liftover.", dir=qc.parent) as temp:
		work = Path(temp)
		bed, old = work / "input.bed", work / "input.tsv"
		opener = gzip.open if str(src).endswith((".gz", ".bgz")) else open
		with opener(src, "rt") as inp, bed.open("w") as bp, old.open("w") as op:
			header = inp.readline().rstrip("\r\n").split("\t")
			if getattr(a, "read_only_source", False):
				if not {"SNP","CHR","POS","EA","NEA","N"} <= set(header):
					raise ValueError(f"Expect a formatted, tab-delimited input with SNP CHR POS EA NEA N: {src}")
			# A prior build's REF, ALT and status never travel as literal coordinates.
			source_ref_index = header.index("SOURCE_REF") if "SOURCE_REF" in header else None
			keep = [i for i, field in enumerate(header) if field not in {"SOURCE_REF", "REF", "ALT", "REF_STATUS",
					"EAF_STATUS", "EAF_YGB", "EAF_GNOMAD", "EAF_1KG", "EAF_INPUT"}]
			orig_eaf = header.index("EAF_INPUT") if "EAF_INPUT" in header else None
			original_width = len(header)
			header = [header[i] for i in keep]
			ci, pi, ai, bi = [header.index(c) for c in ("CHR", "POS", "EA", "NEA")]
			for n, line in enumerate(inp, 1):
				row = line.rstrip("\r\n").split("\t")
				if len(row) != original_width:
					raise ValueError(f"Malformed source row {n}")
				source_ref = row[source_ref_index].strip().upper() if source_ref_index is not None else ""
				if orig_eaf is not None and fill_eaf:
					row[keep[header.index("EAF")]] = row[orig_eaf]
				if original_width != len(keep):
					row = [row[i] for i in keep]
				pos = int(row[pi])
				if pos < 1:
					raise ValueError(f"Invalid position at row {n}")
				if chrom(row[ci]) == "25" and pos > 16569:
					raise ValueError(
						"CHR=25 exceeds mitochondrial length. If the source uses PLINK "
						"25=XY/PAR, label those rows XY before liftover."
					)
				key = f"{n:012d}"
				length = 1
				if max(len(row[ai]), len(row[bi])) > 1 and source_fasta and target_fasta:
					pair = id_alleles(row[header.index("SNP")], pos)
					if source_ref not in ("", ".", "NA", "N/A", "NAN", "-"):
						# For a shared-prefix indel (e.g. G/GGATT), both alleles may
						# match the FASTA prefix. Check the declared reference over
						# its full interval on both assemblies, retaining effect order.
						effect, other = row[ai].upper(), row[bi].upper()
						pair = None
						if source_ref in (effect, other) and re.fullmatch("[ACGT]+", source_ref):
							pair = (source_ref, other if source_ref == effect else effect)
							counts["declared_indel_ref"] += 1
						else:
							sequence_rows[key] = "source_reference_not_in_pair"
					elif add_ref:
						# An ID alone does not prove which end of a shared-prefix indel is REF.
						r, alt_seq, reason = assign_pair(source_fasta, row[ci], pos, row[ai], row[bi])
						pair = (r, alt_seq) if r != "NA" else None
						if not pair:
							unresolved_reasons[key] = "SOURCE_" + reason
					if pair and set(pair) == {row[ai].upper(), row[bi].upper()}:
						ref, alt = pair
						if source_fasta.fetch(row[ci], pos, len(ref)) == ref:
							sequence_rows[key] = (ref, alt, row[ai].upper() == ref)
							length = len(ref)
						else:
							sequence_rows[key] = "source_reference_mismatch"
				bp.write(f"{ucsc(row[ci])}\t{pos - 1}\t{pos + length - 1}\t{key}\t0\t+\n")
				op.write(key + "\t" + "\t".join(row) + "\n")
				counts["input"] += 1
				by_chr[(chrom(row[ci]), "input")] += 1
		lifted, unmapped = work / "lifted.bed", work / "unmapped.bed"
		with Path(str(qc) + ".liftover.log").open("w") as log:
			subprocess.run(
				[a.liftOver, str(bed), a.chain, str(lifted), str(unmapped)],
				stdout=log,
				stderr=subprocess.STDOUT,
				check=True,
			)
		ordered = work / "mapped.sorted.bed"
		with ordered.open("w") as out:
			subprocess.run(["sort", sort_workers(), "-T", temp, "-S", "512M", "-k4,4", str(lifted)], stdout=out, env=env, check=True)
		mapped = work / "mapped.tsv"
		with (
			(Annotation(target_fasta, header, qc, a.target_build) if add_ref else nullcontext()) as annotation,
			ordered.open() as lp,
			old.open() as op,
			mapped.open("w") as out,
			gzip.open(str(qc) + ".liftover.par.tsv.gz", "wt") as par_audit,
			gzip.open(str(qc) + ".liftover.nonprimary.tsv.gz", "wt") as nonprimary,
			gzip.open(str(qc) + ".liftover.alleles.tsv.gz", "wt") as allele_audit,
		):
			allele_audit.write("SNP\tCHR_SOURCE\tPOS_SOURCE\tEA_SOURCE\tNEA_SOURCE\tREASON\n")
			nonprimary.write(
				"\t".join(header + ["TARGET_CONTIG", "TARGET_START_0", "TARGET_END_0", "TARGET_STRAND", "REASON"])
				+ "\n"
			)
			par_audit.write("SNP\tCHR_SOURCE\tPOS_SOURCE\tCHAIN_TARGET\tCHAIN_POS\tFINAL_TARGET\tFINAL_POS\tREASON\n")
			current = next(lp, "").split()
			for line in op:
				key, rest = line.rstrip("\n").split("\t", 1)
				row = rest.split("\t")
				source_chr = chrom(row[ci])
				if not current or current[3] != key:
					counts["unmapped"] += 1
					by_chr[(source_chr, "unmapped")] += 1
					continue
				if len(current) != 6:
					raise ValueError("Invalid mapped BED6 interval")
				canonical = source_x_par_target(source_chr, row[pi], a.source_build, a.target_build, current)
				if canonical != current:
					par_audit.write(
						"\t".join(
							[
								row[header.index("SNP")],
								source_chr,
								row[pi],
								current[0],
								str(int(current[1]) + 1),
								canonical[0],
								str(int(canonical[1]) + 1),
								"source_X_PAR_retained_on_homologous_target_X_PAR",
							]
						)
						+ "\n"
					)
					current = canonical
					counts["source_x_par_retained_on_x"] += 1
				if chrom(current[0]) not in PRIMARY_CHROMOSOMES:
					# The project schema/LD references support primary chromosomes.
					# Numeric sorting would interleave chr1 with chr1_* contigs.
					# Preserve the entire source association and mapping separately;
					# do not mislabel these mappings as an autosomal position.
					nonprimary.write(
						"\t".join(
							row
							+ [
								current[0],
								current[1],
								current[2],
								current[5],
								"nonprimary_target_unsupported_by_project_schema_and_LD_references",
							]
						)
						+ "\n"
					)
					counts["nonprimary_excluded"] += 1
					by_chr[(source_chr, "nonprimary_excluded")] += 1
					previous = current[3]
					current = next(lp, "").split()
					if current and current[3] == previous:
						raise ValueError("Multiple mappings for the same source variant")
					continue
				minor_idx = header.index("MINOR_ALLELE") if "MINOR_ALLELE" in header else None
				old_pair = (row[ai].upper(), row[bi].upper())
				seq = sequence_rows.get(key)
				reject = None
				new_pos = int(current[1]) + 1
				expected_length = len(seq[0]) if isinstance(seq, tuple) else 1
				if int(current[2]) - int(current[1]) != expected_length:
					reject = "reference_interval_changed_length"
				if isinstance(seq, str):
					reject = seq
				if isinstance(seq, tuple) and reject is None:
					ref, alt, effect_is_ref = seq
					if current[5] == "-":
						ref, alt = reverse_complement(ref), reverse_complement(alt)
					target_chr = chrom(current[0])
					if target_fasta.fetch(target_chr, new_pos, len(ref)) != ref:
						reject = "target_reference_mismatch"
					else:
						new_pos, ref, alt = normalize(new_pos, ref, alt, target_fasta, target_chr)
						row[ai], row[bi] = (ref, alt) if effect_is_ref else (alt, ref)
						counts["sequence_alleles_lifted"] += 1
				if reject:
					allele_audit.write(
						"\t".join(
							[
								row[header.index("SNP")],
								row[ci],
								row[pi],
								row[ai],
								row[bi],
								reject + "; association_excluded",
							]
						)
						+ "\n"
					)
					counts["alleles_excluded"] += 1
					by_chr[(source_chr, "alleles_excluded")] += 1
					previous = current[3]
					current = next(lp, "").split()
					if current and current[3] == previous:
						raise ValueError("Multiple mappings for the same source variant")
					continue
				# Unknown allele codes or indels lacking explicit REF/ALT and
				# FASTA validation retain association statistics with NA alleles.
				unresolved = any(len(row[i]) != 1 or row[i].upper() not in "ACGT" for i in (ai, bi))
				if isinstance(seq, tuple):
					unresolved = False
				if unresolved:
					allele_audit.write(
						"\t".join(
							[
								row[header.index("SNP")],
								row[ci],
								row[pi],
								row[ai],
								row[bi],
								"alleles_not_resolved_by_point_liftover; association_retained",
							]
						)
						+ "\n"
					)
					row[ai] = row[bi] = "NA"
					counts["alleles_unresolved"] += 1
					by_chr[(source_chr, "alleles_unresolved")] += 1
				if current[5] == "-" and not unresolved and not isinstance(seq, tuple):
					row[ai], row[bi] = reverse_complement(row[ai]), reverse_complement(row[bi])
					counts["reverse_complemented"] += 1
				if minor_idx is not None and row[minor_idx].upper() in old_pair:
					row[minor_idx] = row[(ai,bi)[old_pair.index(row[minor_idx].upper())]]
				row[ci], row[pi] = chrom(current[0]), str(new_pos)
				if annotation:
					resolved = ("NA", "NA", unresolved_reasons[key]) if key in unresolved_reasons else None
					if isinstance(seq, tuple):
						resolved = (ref, alt, "EA_IS_REF" if effect_is_ref else "NEA_IS_REF")
					row = annotation.annotate(row, resolved)
				out.write("\t".join(row) + "\n")
				counts["lifted"] += 1
				by_chr[(source_chr, "lifted")] += 1
				previous = current[3]
				current = next(lp, "").split()
				if current and current[3] == previous:
					raise ValueError("Multiple mappings for the same source variant")
			if current:
				raise ValueError("Unconsumed mapping rows")
		if not counts["lifted"]:
			raise ValueError("No variants lifted; inspect chain/build and liftover.log")
		tmp = Path(str(dst) + ".tmp")
		with tmp.open("wb") as out:
			bg = subprocess.Popen(["bgzip", "-@", bgzf_workers(), "-c"], stdin=subprocess.PIPE, stdout=out)
			try:
				out_header = "\t".join(annotation.output if annotation else header)
				if not fill_eaf:
					bg.stdin.write((out_header + "\n").encode())
				with subprocess.Popen(
					[
						"sort", sort_workers(),
						"-T",
						temp,
						"-S",
						"512M",
						"-t",
						"\t",
						f"-k{ci + 1},{ci + 1}n",
						f"-k{pi + 1},{pi + 1}n",
						"-s",
						str(mapped),
					],
					stdout=subprocess.PIPE,
					env=env,
				) as sorter:
					if fill_eaf:
						frequency.run_fill(eaf_env, sorter.stdout, bg.stdin, out_header)
					else:
						shutil.copyfileobj(sorter.stdout, bg.stdin, 1024 * 1024)
					if sorter.wait():
						raise RuntimeError("Coordinate sort failed")
				bg.stdin.close()
				if bg.wait():
					raise RuntimeError("BGZF compression failed")
			except BaseException:
				bg.kill()
				bg.wait()
				raise
		subprocess.run(
			["tabix", "-s", str(ci + 1), "-b", str(pi + 1), "-e", str(pi + 1), "-S", "1", str(tmp)], check=True
		)
		os.replace(tmp, dst)
		os.replace(str(tmp) + ".tbi", str(dst) + ".tbi")
		Path(str(dst) + ".csi").unlink(missing_ok=True)
		with gzip.open(str(qc) + ".liftover.unmapped.bed.gz", "wb") as out, unmapped.open("rb") as inp:
			shutil.copyfileobj(inp, out)
	with Path(str(qc) + ".liftover.n.tsv").open("w") as out:
		out.write(
			"CHR\tN_INPUT\tN_LIFTED\tN_UNMAPPED\tN_ALLELES_UNRESOLVED\tN_ALLELES_EXCLUDED\tN_NONPRIMARY_EXCLUDED\n"
		)
		for c in sorted({c for c, _ in by_chr}, key=lambda c: int(c)):
			out.write(
				c
				+ "\t"
				+ "\t".join(
					str(by_chr[c, k])
					for k in (
						"input",
						"lifted",
						"unmapped",
						"alleles_unresolved",
						"alleles_excluded",
						"nonprimary_excluded",
					)
				)
				+ "\n"
			)
	for fasta in (source_fasta, target_fasta):
		if fasta:
			fasta.close()
	if not getattr(a, "read_only_source", False):
		Path(str(src) + ".grch").write_text(str(a.source_build) + "\n")
	Path(str(dst) + ".grch").write_text(str(a.target_build) + "\n")
	if not fill_eaf:
		for suffix in (".tsv", ".review.tsv.gz"):
			Path(str(qc) + ".eaf" + suffix).unlink(missing_ok=True)
	if not add_ref:
		for suffix in (".tsv", ".review.tsv.gz"):
			Path(str(qc) + ".ref_allele" + suffix).unlink(missing_ok=True)
	Path(str(qc) + ".grch").write_text(str(a.target_build) + "\n")
	state.write_text(json.dumps(dict(signature=signature, output=identity(dst), counts=counts), indent=2))
	print("Liftover completed: " + json.dumps(counts), flush=True)


def gwas_liftover_cli():
	p = argparse.ArgumentParser(description=__doc__)
	for name in ("input", "output", "chain", "qc-prefix"):
		p.add_argument("--" + name, required=True)
	p.add_argument("--liftOver", default="liftOver")
	p.add_argument("--read-only-source", action="store_true")
	p.add_argument("--source-fasta", help="Indexed source FASTA for sequence-resolved indels")
	p.add_argument("--add-ref-allele", action="store_true")
	p.add_argument("--target-fasta", help="Indexed target FASTA for validation and left alignment")
	p.add_argument("--source-build", type=int, choices=(37, 38), required=True)
	p.add_argument("--target-build", type=int, choices=(37, 38), required=True)
	p.add_argument("--replace", choices=("TRUE", "FALSE"), default="TRUE")
	gwas_liftover_run(p.parse_args())


# 🚩 gwas_h2
"""Summary-statistic SNP heritability, with explicit estimands and unavailable components."""
import argparse
import csv
import zlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys

from compare import DEFAULT_REF, DEFAULT_WEIGHTS, DEFAULT_ALLELES, validate_references, cache_paths


def parse_h2(text):
	pattern = r"Total Observed scale h2:\s*([-+\deE.]+)\s*\(([-+\deE.]+)\)"
	match = re.search(pattern, text)
	if not match:
		raise ValueError("No observed-scale h2 estimate found in LDSC log")
	import math

	estimate, se = map(float, match.groups())
	if not all(map(math.isfinite, (estimate, se))) or se < 0:
		raise ValueError("LDSC returned non-finite h2/SE")
	return estimate, se


def report_rows(trait, sex, estimate, se, chromosomes):
	auto = set(str(c) for c in range(1, 23))
	extra = set(chromosomes) - auto
	rows = []

	def add(metric, value="NA", error="NA", scope="all", status="UNAVAILABLE", reason=""):
		rows.append(
			[
				trait,
				metric,
				value,
				error,
				"LDSC" if value != "NA" else "not_estimated",
				"observed",
				scope,
				sex,
				status,
				reason,
			]
		)

	add(
		"h2_autosome",
		estimate,
		se,
		"1-22",
		"ESTIMATED",
		"SNP heritability tagged by the specified LD reference; not pedigree heritability",
	)
	if extra:
		add(
			"h2_total",
			reason="Cannot call autosomal LDSC whole-genome h2; unestimated chromosomes: " + ",".join(sorted(extra)),
		)
	else:
		add(
			"h2_total", estimate, se, "1-22", "ESTIMATED", "Input contains autosomes only; same estimate as h2_autosome"
		)
	for name, code in [("X", "23"), ("Y", "24")]:
		add(
			"h2_chr" + name,
			scope=name,
			status="UNAVAILABLE" if code in chromosomes else "NOT_PRESENT",
			reason="Standard LDSC/reference does not support this chromosome; requires a validated sex/ploidy-specific LD method"
			if code in chromosomes
			else "No input variants on this chromosome",
		)
	add(
		"h2_sig",
		reason="Do not run LDSC on GWAS-selected significant SNPs: selection bias. Requires an appropriate LD-aware variance/partition model and phenotype-scale information or individual data",
	)
	add(
		"h2_sig_chrX",
		scope="X",
		reason="Same limitation as h2_sig, plus male-X dosage/LD scaling; not the X proportion of significant-SNP heritability",
	)
	add(
		"h2_related",
		reason="Pedigree/close-relative variance requires individual phenotypes and family/genotype data; a reference kinship matrix alone is insufficient",
	)
	for target in ("male", "female"):
		if sex == target:
			add(
				"h2_" + target + "s",
				estimate,
				se,
				"1-22",
				"ESTIMATED",
				"Autosomal estimate for the declared sex-specific GWAS; not an independent estimate or all-chromosome GREML",
			)
		else:
			add(
				"h2_" + target + "s",
				reason="Requires a corresponding sex-specific GWAS or individual-level analysis; cannot split pooled summary statistics",
			)
	return rows


class SampleSizeRequired(Exception):
	pass


def resolve_h2_n(source, supplied=None, *, n_column=None, formatting=False, header_only=False):
	import math
	if supplied is not None:
		if not math.isfinite(supplied) or supplied <= 0:
			raise SampleSizeRequired("Sample size must be finite and positive.")
		return supplied
	with gzip.open(source, "rt") if str(source).endswith((".gz", ".bgz")) else open(source) as handle:
		header = handle.readline().strip().replace(",", " ").split()
		aliases = [n_column.lower()] if n_column else (["n", "obs_ct", "neff"] if formatting else ["n"])
		ni = next((i for alias in aliases for i, h in enumerate(header) if h.lstrip("#").lower() == alias), None)
		missing = ni is None
		if ni is not None and not formatting and not header_only:
			for line in handle:
				try:
					n = float(line.split()[ni])
					missing = not math.isfinite(n) or n <= 0
				except (ValueError, IndexError):
					missing = True
				if missing:
					break
	if not missing:
		return None
	message = str(source) + ": missing/invalid N. Enter the verified sample size (existing valid N will be preserved)"
	try:
		with open("/dev/tty", "r") as terminal, open("/dev/tty", "w") as prompt:
			if os.tcgetpgrp(terminal.fileno()) != os.getpgrp():
				raise OSError("No foreground terminal")
			while True:
				prompt.write("Enter sample size N, or press Enter to cancel: " if formatting else message + ", or press Enter to defer h2: ")
				prompt.flush()
				value = terminal.readline().strip()
				if not value:
					break
				try:
					n = float(value.replace(",", ""))
					if math.isfinite(n) and n > 0:
						return n
				except ValueError:
					pass
				prompt.write("Please enter a finite positive number, e.g. 800000.\n")
	except OSError:
		pass
	if formatting:
		raise SampleSizeRequired("Formatting without an N column needs a verified sample size; rerun format.sh with --fill-n NUMBER.")
	raise SampleSizeRequired("h2 needs a verified sample size; rerun format.sh h2 with --fill-n NUMBER (or this helper with --N NUMBER). Existing PGS outputs are retained.")


def gwas_h2_run(a):
	out = Path(a.output_dir).resolve()
	out.mkdir(parents=True, exist_ok=True)
	provided_n = a.N if a.N is not None else json.loads(os.environ.get("GWAS_H2_SAMPLE_SIZES", "{}" )).get(a.trait)
	a.N = resolve_h2_n(a.gwas_file, provided_n)
	done = out / "h2.done.json"
	table = out / (a.trait + ".h2.tsv")
	refs = validate_references(a.ref_ld_chr, a.w_ld_chr)
	signature = dict(
		version=2,
		fallback_n=a.N,
		source=identity(a.gwas_file),
		sex=a.sex,
		references=[identity(f) for f in refs],
		alleles=identity(a.merge_alleles),
		python=a.python,
		conda_env=a.conda_env,
	)
	if a.replace == "FALSE" and done.exists() and table.exists():
		previous = json.loads(done.read_text())
		if previous.get("signature") == signature and previous.get("table") == identity(table):
			print("Reuse h2: " + str(table))
			return
	done.unlink(missing_ok=True)
	cmd = [
		sys.executable,
		str(Path(__file__).with_name("compare.py")),
		"ldsc-run",
		"--gwas-files",
		a.gwas_file,
		"--output-dir",
		str(out / "ldsc"),
		"--merge-alleles",
		a.merge_alleles,
		"--ref-ld-chr",
		a.ref_ld_chr,
		"--w-ld-chr",
		a.w_ld_chr,
		"--run-rg",
		"FALSE",
		"--conda-env",
		a.conda_env,
	]
	if a.python:
		cmd += ["--python", a.python]
	if a.N is not None:
		cmd += ["--N", str(a.N)]
		(out / "h2.sample_size.json").write_text(json.dumps({"N": a.N, "source": "user-supplied", "policy": "fill missing/invalid N only"}, indent=2))
	with (out / "h2.run.log").open("w") as log:
		subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
	stem = Path(a.gwas_file).name.removesuffix(".gz")
	estimate, se = parse_h2((out / "ldsc" / "h2.log" / (stem + ".h2.log")).read_text())
	with cache_paths(Path(a.gwas_file))[2].open() as handle:
		chromosomes = {row["CHR"]: int(row["INPUT"]) for row in csv.DictReader(handle, delimiter="\t")}
	rows = report_rows(a.trait, a.sex, estimate, se, chromosomes)
	tmp = table.with_suffix(".tmp")
	with tmp.open("w") as handle:
		writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
		writer.writerow(
			["GWAS", "METRIC", "ESTIMATE", "SE", "METHOD", "SCALE", "CHROMOSOMES", "SEX", "STATUS", "REASON"]
		)
		writer.writerows(rows)
	os.replace(tmp, table)
	(out / "h2.components.log").write_text("\n".join("\t".join(map(str, row)) for row in rows) + "\n")
	(out / "h2.err").unlink(missing_ok=True)
	(out / "h2.needs_input.txt").unlink(missing_ok=True)
	done.write_text(
		json.dumps(
			dict(
				signature=signature,
				table=identity(table),
				status="completed_supported_estimates; see component statuses",
			),
			indent=2,
		)
	)
	print(str(table))


def gwas_h2_cli():
	p = argparse.ArgumentParser(description=__doc__)
	p.add_argument("--gwas-file", required=True)
	p.add_argument("--trait", required=True)
	p.add_argument("--output-dir", required=True)
	p.add_argument("--sex", choices=("unknown", "mixed", "male", "female"), default="unknown")
	p.add_argument("--ref-ld-chr", default=DEFAULT_REF)
	p.add_argument("--w-ld-chr", default=DEFAULT_WEIGHTS)
	p.add_argument("--merge-alleles", default=DEFAULT_ALLELES)
	p.add_argument("--conda-env", default="ldsc")
	p.add_argument("--python")
	p.add_argument("--N", type=float, help="Verified sample size to fill missing/invalid N")
	p.add_argument("--replace", choices=("TRUE", "FALSE"), default="TRUE")
	args = p.parse_args()
	try:
		gwas_h2_run(args)
	except SampleSizeRequired as exc:
		out = Path(args.output_dir)
		out.mkdir(parents=True, exist_ok=True)
		(out / "h2.done.json").unlink(missing_ok=True)
		(out / "h2.needs_input.txt").write_text(str(exc) + "\n")
		print("[NEEDS INPUT] " + str(exc), file=sys.stderr)
		raise SystemExit(2)
	except Exception as exc:
		out = Path(args.output_dir)
		out.mkdir(parents=True, exist_ok=True)
		(out / "h2.done.json").unlink(missing_ok=True)
		(out / "h2.err").write_text(str(exc) + "\nSee h2.run.log for tool output.\n")
		raise


# 🚩 gwas_magma_ids
"""Map coordinate GWAS IDs to MAGMA reference rsIDs in the declared build.

The reusable SQLite cache contains only rsIDs present in the MAGMA BIM.
Coordinate matching requires both alleles; ambiguous matches are discarded.
"""
import argparse
from contextlib import closing
import fcntl
import gzip
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import sys
import shutil
import tempfile
import time


def chromosome(value):
	value = value.removeprefix("chr").upper()
	return {"X": 23, "Y": 24, "M": 25, "MT": 25}.get(value) or int(value)


def signature(*paths):
	return hashlib.sha256(
		json.dumps(
			[(str(Path(p).resolve()), Path(p).stat().st_size, Path(p).stat().st_mtime_ns) for p in paths]
		).encode()
	).hexdigest()[:24]


def reference_cache(bim, dbsnp, cache_dir):
	target = Path(cache_dir) / (signature(bim, dbsnp) + ".sqlite3")
	target.parent.mkdir(parents=True, exist_ok=True)
	with open(str(target) + ".lock", "w") as lock:
		fcntl.flock(lock, fcntl.LOCK_EX)
		if target.exists():
			return target
		print("Build MAGMA rsID cache (one dbSNP scan): " + str(target), file=sys.stderr, flush=True)
		ids = set()
		with open(bim, buffering=8 * 1024 * 1024) as source:
			for line in source:
				snp = line.split()[1]
				if snp.startswith("rs") and snp[2:].isdigit():
					ids.add(int(snp[2:]))
		if not ids:
			raise ValueError("Coordinate mapping requires rsIDs in the MAGMA BIM")
		temp = Path(str(target) + f".tmp.{os.getpid()}")
		workspace = tempfile.TemporaryDirectory(prefix="magma-rsid-build-", dir="/tmp")
		local_db = Path(workspace.name) / "reference.sqlite3"
		try:
			# A Connection context manager commits but does not close the file.
			# Close before publishing: renaming an open database on WSL/DrvFS
			# can leave the destination unavailable to subsequent readers.
			with closing(sqlite3.connect(local_db)) as conn:
				conn.execute("PRAGMA journal_mode=OFF")
				conn.execute("PRAGMA synchronous=OFF")
				conn.execute("CREATE TABLE variants (chr INTEGER, pos INTEGER, a TEXT, b TEXT, rs INTEGER)")
				batch = []
				started = time.monotonic()
				with open(dbsnp, "rb", buffering=8 * 1024 * 1024) as compressed, gzip.open(compressed, "rt") as source:
					for row_number, line in enumerate(source, 1):
						if row_number % 5000000 == 0:
							print(
								f"MAGMA cache: scanned {row_number:,} dbSNP rows in {time.monotonic() - started:.0f}s",
								file=sys.stderr,
								flush=True,
							)
						ch, pos, snp, ref, alt = line.rstrip().split("\t")[:5]
						if not snp.startswith("rs") or not snp[2:].isdigit() or int(snp[2:]) not in ids:
							continue
						try:
							ch = chromosome(ch)
						except ValueError:
							continue
						if not 1 <= ch <= 23:
							continue
						for allele in alt.split(","):
							a, b = sorted((ref.upper(), allele.upper()))
							batch.append((ch, int(pos), a, b, int(snp[2:])))
						if len(batch) >= 10000:
							conn.executemany("INSERT INTO variants VALUES (?,?,?,?,?)", batch)
							batch.clear()
					conn.executemany("INSERT INTO variants VALUES (?,?,?,?,?)", batch)
				conn.execute("CREATE INDEX coordinates ON variants(chr,pos)")
				conn.commit()
			shutil.copyfile(local_db, temp)
			temp.replace(target)
			print("MAGMA rsID cache ready: " + str(target), file=sys.stderr, flush=True)
		finally:
			temp.unlink(missing_ok=True)
			workspace.cleanup()
	return target


def map_rows(rows, output, snploc, audit, cache):
	counts = dict(rsid=0, mapped=0, unmatched=0, ambiguous=0)
	conn = sqlite3.connect(Path(cache).resolve().as_uri() + "?mode=ro&immutable=1", uri=True) if cache else None
	if conn:
		# reference_cache publishes a closed database atomically and never edits
		# it. Immutable readers avoid per-variant locks/stat calls on DrvFS.
		# mmap shares cached pages between workers without a private DB copy.
		conn.execute("PRAGMA mmap_size=2147483648")
	previous = None
	matches = {}
	try:
		with open(rows) as source, open(output, "w") as out, open(snploc, "w") as loc:
			for line in source:
				snp, p, n, ch, pos, ea, nea = line.rstrip("\n").split("\t")
				ch, pos = chromosome(ch), int(pos)
				if snp.startswith("rs") and snp[2:].isdigit():
					counts["rsid"] += 1
				else:
					if conn is None:
						raise ValueError("Non-rsID input requires a dbSNP mapping cache")
					key = (ch, pos)
					if key != previous:
						matches = {}
						for a, b, rs in conn.execute("SELECT a,b,rs FROM variants WHERE chr=? AND pos=?", key):
							matches.setdefault((a, b), set()).add(rs)
						previous = key
					candidates = matches.get(tuple(sorted((ea.upper(), nea.upper()))), set())
					if len(candidates) != 1:
						counts["ambiguous" if candidates else "unmatched"] += 1
						continue
					snp = "rs" + str(next(iter(candidates)))
					counts["mapped"] += 1
				out.write(f"{snp}\t{p}\t{n}\n")
				loc.write(f"{snp}\t{ch}\t{pos}\n")
	finally:
		if conn:
			conn.close()
	with open(audit, "w") as out:
		out.write("status\trows\n")
		for key, value in counts.items():
			out.write(f"{key}\t{value}\n")
	print("MAGMA IDs: " + json.dumps(counts), file=sys.stderr)


def gwas_magma_ids_main():
	parser = argparse.ArgumentParser(description=__doc__)
	for name in ("rows", "output", "snploc", "audit", "bim", "dbsnp", "cache"):
		parser.add_argument("--" + name, required=True)
	args = parser.parse_args()
	with open(args.rows) as source:
		need_mapping = any(not (s := line.split("\t", 1)[0]).startswith("rs") or not s[2:].isdigit() for line in source)
	cache = reference_cache(args.bim, args.dbsnp, args.cache) if need_mapping else None
	map_rows(args.rows, args.output, args.snploc, args.audit, cache)


def gwas_magma_ids_cli():
	gwas_magma_ids_main()


# 🚩 prepare_yap2018_mpb
"""Prepare the audited GCST007020 source; this is not a general Y/Z decoder.

Y=first ID allele and Z=second ID allele was checked against 1000G EUR
frequencies in both orientations. Every recovered REF is checked against hg19.
The downloaded original is retained. Downstream use is through format.sh.
"""
import argparse
from collections import Counter
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile


SOURCE_SHA256 = "14d54ed2a090a86ea2e65b83d83489e4359e019c6e3b9cb5c2e0ab9526798190"
HEADER = "SNP CHR POS EA NEA EAF N BETA SE P LOG10P".split()


def decode(row, fasta):
	snp, c, pos, _, ea, nea, eaf, missing, beta, se, _, p = row
	reasons = []
	if c == "25":
		# PLINK 25 is XY; this study's source uses X coordinates for PAR.
		if not (60001 <= int(pos) <= 2699520 or 154931044 <= int(pos) <= 155260560):
			raise ValueError("Source CHR=25 outside GRCh37 X PAR: " + snp)
		c = "23"
		reasons.append("PLINK_XY_25_to_X_23")
	if {ea, nea} == {"Y", "Z"}:
		pair = id_alleles(snp, pos)
		if pair:
			if fasta.fetch(c, int(pos), len(pair[0])) != pair[0]:
				raise ValueError("ID reference allele disagrees with GRCh37: " + snp)
			alleles = dict(zip(("Y", "Z"), pair))
			ea, nea = alleles[ea], alleles[nea]
			reasons.append("Y_first_ID_allele_Z_second_ID_allele")
		else:
			ea = nea = "NA"
			reasons.append("symbolic_SV_without_sequence_or_END;association_retained_alleles_NA")
	elif not set(ea + nea) <= set("ACGT"):
		raise ValueError("Unexpected allele coding: " + snp)
	miss = float(missing)
	if not 0 <= miss < 1:
		raise ValueError("Invalid F_MISS: " + snp)
	n = str(int(205327 * (1 - miss) + 0.5))
	lp = format(-math.log10(float(p)), ".12g") if float(p) > 0 else "NA"
	return [snp, c, pos, ea, nea, eaf, n, beta, se, p, lp], reasons


def prepare_yap2018_mpb_run(a):
	src, dst, qc = Path(a.input), Path(a.output), Path(a.qc_prefix)
	if src.resolve() == dst.resolve():
		raise ValueError("Preserve the original source")
	if dst.exists():
		raise ValueError("Prepared output already exists; inspect its audit before replacing it")
	dst.parent.mkdir(parents=True, exist_ok=True)
	qc.parent.mkdir(parents=True, exist_ok=True)
	fasta = IndexedFasta(a.fasta)
	counts, chromosomes = Counter(), Counter()
	digest = hashlib.sha256()
	with tempfile.TemporaryDirectory(prefix="mpb.prepare.", dir=dst.parent) as tmpdir:
		tsv = Path(tmpdir) / "rows.tsv"
		audit = Path(tmpdir) / "audit.tsv.gz"
		with src.open("rb") as inp, tsv.open("w") as out, gzip.open(audit, "wt") as log:
			first = next(inp)
			digest.update(first)
			expected = "SNP CHR BP GENPOS ALLELE1 ALLELE0 A1FREQ F_MISS BETA SE P_BOLT_LMM_INF P_BOLT_LMM".split()
			if first.decode().split() != expected:
				raise ValueError("Unexpected source header")
			log.write("SNP\tCHR_SOURCE\tEA_SOURCE\tNEA_SOURCE\tCHR\tEA\tNEA\tREASON\n")
			for n, line in enumerate(inp, 1):
				digest.update(line)
				row = line.decode().rstrip("\r\n").split("\t")
				result, reasons = decode(row, fasta)
				out.write("\t".join(result) + "\n")
				counts["input"] += 1
				chromosomes[result[1]] += 1
				for reason in reasons:
					counts[reason] += 1
				if reasons:
					log.write(
						"\t".join([row[0], row[1], row[4], row[5], result[1], result[3], result[4], ";".join(reasons)])
						+ "\n"
					)
				if n % 2000000 == 0:
					print(f"Prepared {n:,} rows", flush=True)
		if digest.hexdigest() != SOURCE_SHA256:
			raise ValueError("Source differs from the audited GCST007020 download; no final output published")
		packed = Path(tmpdir) / "prepared.gz"
		with packed.open("wb") as out:
			bg = subprocess.Popen(["bgzip", "-@", bgzf_workers(), "-c"], stdin=subprocess.PIPE, stdout=out)
			try:
				bg.stdin.write(("\t".join(HEADER) + "\n").encode())
				with subprocess.Popen(
					["sort", "-T", tmpdir, "-S", "1G", "-t", "\t", "-k2,2n", "-k3,3n", "-k1,1", str(tsv)],
					stdout=subprocess.PIPE,
					env=dict(os.environ, LC_ALL="C"),
				) as sorter:
					shutil.copyfileobj(sorter.stdout, bg.stdin)
					if sorter.wait():
						raise RuntimeError("Sort failed")
				bg.stdin.close()
				if bg.wait():
					raise RuntimeError("BGZF compression failed")
			except BaseException:
				bg.kill()
				bg.wait()
				raise
		subprocess.run(["tabix", "-s", "2", "-b", "3", "-e", "3", "-S", "1", str(packed)], check=True)
		os.replace(packed, dst)
		os.replace(str(packed) + ".tbi", str(dst) + ".tbi")
		os.replace(audit, str(qc) + ".source.alleles.tsv.gz")
	fasta.close()
	Path(str(dst) + ".grch").write_text("37\n")
	report = dict(
		source=str(src),
		source_sha256=digest.hexdigest(),
		output=str(dst),
		counts=counts,
		chromosomes=chromosomes,
		build=37,
		n_total=205327,
		note="BETA, SE, EAF and P_BOLT_LMM preserved. Symbolic SV association rows retained with NA alleles.",
	)
	Path(str(qc) + ".source.prepare.json").write_text(json.dumps(report, indent=2) + "\n")
	print(json.dumps(report, indent=2), flush=True)


def prepare_yap2018_mpb_cli():
	p = argparse.ArgumentParser(description=__doc__)
	for arg in ("input", "output", "qc-prefix"):
		p.add_argument("--" + arg, required=True)
	p.add_argument("--fasta", default=str(DATA / "gen/1hgp/37/fasta/GRCH37.fasta.gz"))
	prepare_yap2018_mpb_run(p.parse_args())


# 🚩 Format-time rsID mapping (indexed reference and private position maps)
import csv
from itertools import groupby, islice
from decimal import Decimal, InvalidOperation


def is_rsid(value):
	return value.startswith("rs") and value[2:].isdigit()


def rsid_open(path):
	return gzip.open(path, "rt") if str(path).endswith((".gz", ".bgz")) else open(path)


def rsid_indexed_reference(source, directory):
    """Use a read-only indexed input, or publish a consistent BGZF/index pair."""
    source = Path(source)
    for suffix in (".tbi", ".csi"):
        index = Path(str(source) + suffix)
        if index.is_file() and index.stat().st_mtime_ns >= source.stat().st_mtime_ns:
            subprocess.run(["tabix", "-l", str(source)], check=True, stdout=subprocess.DEVNULL)
            return source
    # A pre-existing, indexed copy belongs to a reference-specific directory.
    legacy = directory / "dbsnp.tsv.gz"
    target = directory / "indexed" / "dbsnp.tsv.gz"
    with (directory / "reference.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        for db in (target, legacy):
            if db.is_file() and Path(str(db)+".tbi").is_file():
                subprocess.run(["tabix", "-l", str(db)], check=True, stdout=subprocess.DEVNULL)
                return db
        # The lock suppresses redundant work. Atomic directory rename also
        # keeps both files together if two different nodes build concurrently.
        print(f"Preparing indexed dbSNP reference {target}", file=sys.stderr, flush=True)
        with tempfile.TemporaryDirectory(prefix=".ref-", dir=directory) as work:
            staging = Path(work) / "indexed"
            staging.mkdir()
            temp = staging / target.name
            with temp.open("wb") as out:
                if str(source).endswith((".gz", ".bgz")):
                    with subprocess.Popen(["gzip", "-cd", "--", str(source)], stdout=subprocess.PIPE) as unzip:
                        result = subprocess.run(["bgzip", "-@", "2", "-c"], stdin=unzip.stdout, stdout=out)
                        unzip.stdout.close()
                        if unzip.wait() or result.returncode:
                            raise RuntimeError("dbSNP decompression/compression failed")
                else:
                    with source.open("rb") as inp:
                        subprocess.run(["bgzip", "-@", "2", "-c"], stdin=inp, stdout=out, check=True)
            subprocess.run(["tabix", "-s", "1", "-b", "2", "-e", "2", str(temp)], check=True)
            try:
                staging.rename(target.parent)
            except OSError:
                if not (target.is_file() and Path(str(target)+".tbi").is_file()):
                    raise
                subprocess.run(["tabix", "-l", str(target)], check=True, stdout=subprocess.DEVNULL)
    return target


def rsid_query_block(reference, labels, requested):
    """Fill only this worker's requested allele pairs. No SQLite connection."""
    with tempfile.TemporaryDirectory(prefix="rsid-query-") as work:
        regions = Path(work) / "regions.tsv"
        with regions.open("w") as out:
            # Do not repeatedly read one compressed block for nearby positions.
            for (ch, _), rows in groupby(sorted(requested), key=lambda p: (p[0], (p[1]-1)//16384)):
                if ch not in labels:
                    continue
                lo = hi = next(rows)[1]
                for _, hi in rows:
                    pass
                out.write(f"{labels[ch]}\t{lo}\t{hi}\n")
        if not regions.stat().st_size:
            return
        cmd = ["tabix", "--cache", "64", "-R", str(regions), str(reference)]
        with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as p:
            try:
                for line in p.stdout:
                    fields = line.rstrip("\r\n").split("\t")
                    if len(fields) < 5:
                        raise ValueError("dbSNP must have CHR POS rsID REF ALT columns")
                    ch, pos, snp, ref, alts = fields[:5]
                    pairs = requested.get((chromosome(ch), int(pos)))
                    if not pairs or not is_rsid(snp):
                        continue
                    ref = ref.upper()
                    for alt in alts.upper().split(","):
                        if ref == alt or not set(ref + alt) <= set("ACGT"):
                            continue
                        candidates = pairs.get(tuple(sorted((ref, alt))))
                        if candidates is not None:
                            candidates.add(snp)
                if p.wait():
                    raise RuntimeError("tabix dbSNP query failed. No block was published.")
            except BaseException:
                p.kill()
                raise


class RsidBlockMapper:
    """Bounded per-worker maps plus immutable, content-keyed result blocks.

    No job opens positions.sqlite3 or positions.lock. Identical requests
    may race to compute a block. Only a complete file can become visible.
    """
    def __init__(self, dbsnp, cache, grch):
        self.dbsnp, self.cache, self.grch = dbsnp, cache, grch
        self.directory = self.reference = None
        self.labels = {}
        self.hit_rows = self.miss_rows = 0

    def close(self):
        self.reference = None
        self.labels.clear()

    @staticmethod
    def read_block(path, digest, size):
        try:
            with gzip.open(path, 'rt') as source:
                if source.readline().rstrip('\n') != f'rsid-block-v2\t{digest}\t{size}':
                    return None
                result = [tuple(line.rstrip('\n').split('\t')) for line in source]
            if len(result) != size or any(len(item) != 2 for item in result):
                return None
            if any(reason not in ('existing_rsid','mapped','unmatched','ambiguous') or
                   (reason in ('existing_rsid','mapped')) != is_rsid(snp) for snp, reason in result):
                return None
            return result
        except (OSError, EOFError, UnicodeError, zlib.error):
            return None

    def resolve(self, variants):
        if all(is_rsid(v[0]) for v in variants):
            return [(v[0], 'existing_rsid') for v in variants]
        if self.directory is None:
            ident = signature(self.dbsnp)
            parent = Path(self.cache) / ('v1.GRCh' + self.grch)
            # Reuse previously prepared reference files, never their SQLite DB.
            # New references have deterministic paths and no shared registry writes.
            registry = parent / "qc" / "directory_names.json"
            name = json.loads(registry.read_text()).get("dbsnp:"+ident) if registry.is_file() else None
            self.directory = parent / (name if name and re.fullmatch(r"dbsnp-\d+",name) else "ref-"+ident)
        digest = hashlib.sha256(''.join('\t'.join(v)+'\n' for v in variants).encode()).hexdigest()
        block = self.directory / 'blocks-v2' / digest[:2] / (digest + '.tsv.gz')
        result = self.read_block(block, digest, len(variants))
        if result is not None:
            self.hit_rows += len(variants)
            return result
        block.parent.mkdir(parents=True, exist_ok=True)
        result = self.resolve_positions(variants)
        # Random names in the same directory work across hosts with equal PIDs.
        with tempfile.TemporaryDirectory(dir=block.parent, prefix=".rs-") as work:
            temp = Path(work) / "block.gz"
            with gzip.open(temp, 'wt', compresslevel=1) as out:
                out.write(f'rsid-block-v2\t{digest}\t{len(variants)}\n')
                out.writelines(f'{snp}\t{reason}\n' for snp, reason in result)
            temp.replace(block)
        self.miss_rows += len(variants)
        return result

    def resolve_positions(self, variants):
        if self.reference is None:
            self.reference = rsid_indexed_reference(self.dbsnp, self.directory)
            for name in subprocess.check_output(["tabix", "-l", str(self.reference)], text=True).splitlines():
                try:
                    ch = chromosome(name)
                except ValueError:
                    continue
                if ch in self.labels:
                    raise ValueError(f"Ambiguous dbSNP chromosome aliases: {self.labels[ch]}, {name}")
                self.labels[ch] = name
        loci = {}
        answer = []
        for snp, ch, pos, ea, nea in variants:
            if is_rsid(snp):
                answer.append((snp, 'existing_rsid'))
            else:
                pairs = loci.setdefault((chromosome(ch), int(pos)), {})
                answer.append(pairs.setdefault(tuple(sorted((ea.upper(), nea.upper()))), set()))
        rsid_query_block(self.reference, self.labels, loci)
        for i, candidates in enumerate(answer):
            if isinstance(candidates, set):
                answer[i] = ((next(iter(candidates)), 'mapped') if len(candidates)==1
                             else ('', 'ambiguous' if candidates else 'unmatched'))
        return answer


def _init_mapper(db, cache, build):
    global _block_mapper
    _block_mapper = RsidBlockMapper(db, cache, build)


def _resolve_block(variants):
    mapper = _block_mapper
    old = mapper.hit_rows, mapper.miss_rows
    result = mapper.resolve(variants)
    return result, mapper.hit_rows-old[0], mapper.miss_rows-old[1]


def map_blocks(mapper, stream, indices=None, width=None, block_size=100000):
    """Keep a bounded queue of ordered requests. Never send statistics to lookup workers."""
    from collections import deque
    from concurrent.futures import ProcessPoolExecutor
    from contextlib import ExitStack
    from multiprocessing import get_context

    workers = max(1, min(4,int(os.environ.get("GWAS_RSID_WORKERS", "1"))))
    pending = deque()
    def take():
        rows, future = pending.popleft()
        result, hits, misses = future.result()
        mapper.hit_rows += hits
        mapper.miss_rows += misses
        return rows, result

    with ExitStack() as stack:
        pool = None
        while True:
            rows = [line.rstrip("\r\n").split("\t") for line in islice(stream, block_size)]
            if not rows: break
            if width is not None and any(len(row)!=width for row in rows):
                raise ValueError("GWAS row length differs from its header")
            if indices is None:
                variants = [(".", *row[1:5]) for row in rows]
            else:
                variants = [tuple(row[i] for i in indices) for row in rows]
            if workers==1 or (pool is None and (len(rows)<block_size or all(is_rsid(v[0]) for v in variants))):
                yield rows, mapper.resolve(variants)
                continue
            if pool is None:
                # spawn avoids inheriting FASTA memory, open pipes and thread locks.
                pool = stack.enter_context(ProcessPoolExecutor(
                    max_workers=workers, mp_context=get_context("spawn"),
                    initializer=_init_mapper, initargs=(mapper.dbsnp,mapper.cache,mapper.grch)))
            pending.append((rows, pool.submit(_resolve_block, variants)))
            if len(pending) >= workers:
                yield take()
        while pending:
            yield take()


def format_rsids_main():
	parser = argparse.ArgumentParser(description='Resolve non-rsID GWAS rows using validated shared variant blocks')
	for name in ('input', 'output', 'audit', 'unresolved', 'dbsnp', 'cache'):
		parser.add_argument('--' + name, required=True)
	parser.add_argument('--grch', choices=('37', '38'), required=True)
	parser.add_argument('--unmatched', choices=('drop', 'keep'), default='drop')
	parser.add_argument('--hm3-file')
	parser.add_argument('--p-hm3', type=float, default=0.001)
	args = parser.parse_args()
	if Path(args.input).resolve() == Path(args.output).resolve():
		parser.error('--output must differ from --input')
	mapper = RsidBlockMapper(args.dbsnp, args.cache, args.grch)
	hm3 = None
	if args.hm3_file:
		with open(args.hm3_file) as source:
			hm3 = {line.split()[0] for line in source if line.strip()}
	counts = dict(input=0, existing_rsid=0, mapped=0, unmatched=0, ambiguous=0, filtered_non_hm3=0, output=0)
	try:
		# One input scan; statistics never enter the reusable map. Drop/keep and
		# HM3/P filtering are evaluated afresh for every trait, including cache hits.
		with rsid_open(args.input) as source, open(args.output, 'w') as out, gzip.open(args.unresolved, 'wt', compresslevel=1) as unresolved:
			header = source.readline().rstrip('\r\n').split('\t')
			if not {'SNP', 'CHR', 'POS', 'EA', 'NEA', 'P'} <= set(header) or len(set(header)) != len(header):
				raise ValueError('rsID mapping requires unique standardized SNP/CHR/POS/EA/NEA/P columns')
			indices = [header.index(name) for name in ('SNP', 'CHR', 'POS', 'EA', 'NEA')]
			snp_col, p_col = indices[0], header.index('P')
			out.write('\t'.join(header) + '\n')
			unresolved.write('\t'.join([*header, 'RSID_REASON']) + '\n')
			for rows, resolved in map_blocks(mapper, source, indices, len(header)):
				for row, (snp, reason) in zip(rows, resolved):
					counts['input'] += 1
					counts[reason] += 1
					if reason in ('unmatched', 'ambiguous'):
						unresolved.write('\t'.join([*row, reason]) + '\n')
						if args.unmatched == 'drop':
							continue
					else:
						row[snp_col] = snp
					if hm3 is not None and row[snp_col] not in hm3:
						try:
							keep = 0 <= float(row[p_col]) < args.p_hm3
						except ValueError:
							keep = False
						if not keep:
							counts['filtered_non_hm3'] += 1
							continue
					out.write('\t'.join(row) + '\n')
					counts['output'] += 1
		counts.update(block_cache_hit_rows=mapper.hit_rows, block_cache_miss_rows=mapper.miss_rows)
		with open(args.audit, 'w') as out:
			out.write('status\trows\n')
			out.writelines(f'{key}\t{value}\n' for key, value in counts.items())
		print('Format rsIDs: ' + json.dumps(counts), file=sys.stderr, flush=True)
		if counts['input'] and not counts['output']:
			raise ValueError('No variants remain after rsID/HM3 matching; verify --grch and --dbsnp (see QC)')
	finally:
		mapper.close()


def sample_info_main():
	parser = argparse.ArgumentParser(description="Validate per-trait sample sizes before GWAS dispatch")
	for name in ("input", "names", "output"):
		parser.add_argument("--" + name, required=True)
	parser.add_argument("--grch", choices=("auto", "37", "38"), default="auto")
	args = parser.parse_args()
	def positive(value):
		try:
			n = Decimal(value)
		except (InvalidOperation, TypeError):
			raise ValueError(f"Invalid sample size: {value!r}") from None
		if not n.is_finite() or n <= 0 or n != n.to_integral_value():
			raise ValueError(f"Expected positive integer sample size: {value!r}")
		return int(n)
	metadata = {}
	with open(args.input, encoding="utf-8-sig") as source:
		for raw in csv.DictReader(source, delimiter="\t"):
			row = {k.lower(): (v or "").strip() for k, v in raw.items()}
			trait = row.get("phenocode", row.get("gwas", ""))
			if not trait or trait in metadata:
				raise ValueError(f"Missing or duplicate trait in sample info: {trait!r}")
			metadata[trait] = row
	rows = []
	for trait in Path(args.names).read_text().splitlines():
		if trait not in metadata:
			raise ValueError(f"No sample size metadata for {trait}")
		row = metadata[trait]
		value = row.get("num_samples") or row.get("n")
		n = positive(value) if value else positive(row.get("num_cases")) + positive(row.get("num_controls"))
		build = row.get("grch", "")
		if build and build not in ("37", "38"):
			raise ValueError(f"Invalid grch metadata for {trait}: {build!r}")
		if build and args.grch != "auto" and build != args.grch:
			raise ValueError(f"{trait}: metadata GRCh{build} conflicts with --grch {args.grch}; use --grch auto for mixed builds")
		rows.append((trait, n, build))
	with open(args.output, "w") as out:
		for trait, n, build in rows:
			out.write(f"{trait}\t{n}\t{build}\n")


# Final-file QC. Run the expensive scan outside the very short report update.
CHECK_FIELDS = ("GWAS Set Status GRCh SNP_total N_min N_max N_missing N_missing_pct "
                "rsID_missing rsID_missing_pct Hit37 Hit38 GRCh_recorded File Category").split()
CHECK_EXTRA = ("N_autosome_min N_autosome_max SNP_X N_X_min N_X_max N_lt100 N_lt1000 "
               "N_autosome_lt1000 N_X_lt1000 N_noninteger").split()
CHECK_FIELDS += CHECK_EXTRA + ["N_by_source", "N_median_filled"]
PRE_ID_FIELDS = CHECK_FIELDS.copy()
ID_FIELDS = ["Duplicate_IDs","Duplicate_rows","IDs_deduplicated","Rows_removed"]
ANOMALIES = ["EAF_missing_or_invalid","BETA_missing_or_invalid","SE_missing_or_invalid","P_missing_or_invalid","allele_pair_invalid"]
CHECK_FIELDS += ID_FIELDS+ANOMALIES
CHECK_AWK = r"""        BEGIN{FS=OFS="\t"}
        function example(reason,num) {
            if (num<=5 && ENVIRON["GWAS_SCAN_EXAMPLES"]!="")
                print reason,n,id,$c,$p > ENVIRON["GWAS_SCAN_EXAMPLES"]
        }
        function numeric(v){return v~/^[+-]?([0-9]+[.]?[0-9]*|[.][0-9]+)([Ee][+-]?[0-9]+)?$/}
        FILENAME!="-" {
            if(FNR>1 && $1~/^rs[1-9][0-9]*$/ && $4!=$5){
                sub(/^chr/,"",$3);sub(/\r$/,"",$5)
                chr[$1]=$3; p37[$1]=$4; p38[$1]=$5
            }
            next
        }
        FNR==1 {
            if(NF==1){FS=" ";$0=$0}
            for(i=1;i<=NF;i++){k=toupper($i);sub(/^#/,"",k);sub(/\r$/,"",k);h[k]=i}
            s=h["SNP"]?h["SNP"]:(h["RSID"]?h["RSID"]:h["ID"])
            c=h["CHR"]?h["CHR"]:h["CHROM"];p=h["POS"]?h["POS"]:h["BP"];j=h["N"];width=NF
            next
        }
        NF>0 {
            n++;if(NF!=width) malformed++
            if (c && p){
                contig=$c;sub(/^chr/,"",contig)
                contig=(contig=="X"?23:contig=="Y"?24:(contig=="MT"||contig=="M")?25:contig+0)
                if(contig<lastchr || (contig==lastchr && $p+0<lastpos)) unsorted++
                lastchr=contig;lastpos=$p+0
                if(contig==23)nx++
            }
            id=s?$s:""; x=j?$j:"";sub(/\r$/,"",x)
            if(x!~/^[+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([Ee][+-]?[0-9]+)?$/ || x+0<=0 || x+0>1e308) example("N_missing",++miss)
            else {
                x+=0;if(!lo||x<lo)lo=x;if(x>hi)hi=x
                if(x<100)lt100++
                if(x<1000)lt1000++
                if(x!=int(x))frac++
                if(contig>=1 && contig<=22){
                    if(!alo||x<alo)alo=x;if(x>ahi)ahi=x
                    if(x<1000)alt1000++
                }else if(contig==23){
                    if(!xlo||x<xlo)xlo=x;if(x>xhi)xhi=x
                    if(x<1000)xlt1000++
                }
            }
            if(h["EAF"] && (!numeric($h["EAF"]) || $h["EAF"]+0<0 || $h["EAF"]+0>1)) example("EAF_missing_or_invalid",++badfreq)
            if(h["BETA"] && !numeric($h["BETA"])) example("BETA_missing_or_invalid",++badbeta)
            if(h["SE"] && (!numeric($h["SE"]) || $h["SE"]+0<=0)) example("SE_missing_or_invalid",++badse)
            if(h["P"] && (!numeric($h["P"]) || $h["P"]+0<0 || $h["P"]+0>1)) example("P_missing_or_invalid",++badp)
            if(h["EA"] && h["NEA"] && (toupper($h["EA"]) !~ /^[ACGT]+$/ || toupper($h["NEA"]) !~ /^[ACGT]+$/ || toupper($h["EA"])==toupper($h["NEA"]))) example("allele_pair_invalid",++badpair)
            key=id; sub(/\r$/,"",key)
            if(key~/^[Rr][Ss][0-9]+$/) key=tolower(key)
            print key
            if(id!~/^rs[1-9][0-9]*$/) example("rsID_missing",++badid)
            else if(c && p && (id in chr)){
                ch=$c;sub(/^chr/,"",ch)
                if(ch==chr[id] && $p==p37[id] && !a[id]++) a37++
                if(ch==chr[id] && $p==p38[id] && !b[id]++) a38++
            }
        }
        function shown(z){return z?sprintf("%.15g",z):"NA"}
        function pct(z){return n?sprintf("%.6f",100*z/n):"NA"}
        END{
            build=(a37 && a38?"MIXED":a38>=2?"38":a37>=2?"37":"UNKNOWN")
            state=(!n?"EMPTY":(!s||!c||!p||!j)?"CHECK_HEADER":malformed?"CHECK_ROWS":unsorted?"CHECK_SORT":miss?"CHECK_N":"OK")
            print state,build,n+0,lo?sprintf("%.15g",lo):"NA",hi?sprintf("%.15g",hi):"NA",miss+0,pct(miss),badid+0,pct(badid),a37+0,a38+0,shown(alo),shown(ahi),nx+0,shown(xlo),shown(xhi),lt100+0,lt1000+0,alt1000+0,xlt1000+0,frac+0,badfreq+0,badbeta+0,badse+0,badp+0,badpair+0 > ENVIRON["GWAS_SCAN_STATS"]
        }
"""


def sentinel_file():
    ref = Path(os.environ.get("CHECK_GRCH_SNP_LIST", os.environ.get("OS_SNP_LIST","")))
    return ref if ref.is_file() else Path(os.devnull)


def scan_gwas(path, repeated=None, examples=None):
    """Check the actual BGZF stream. Sort only ID keys, with bounded sort RAM per worker."""
    ref = sentinel_file()
    # The GWAS order is never changed by the ID sort. Keep only repeated keys
    # in memory, including collisions between different chromosomes / chunks.
    with tempfile.TemporaryDirectory(prefix="gwas-ids-") as work:
        stats = Path(work)/"stats"
        sample = Path(work)/"examples"
        env = dict(os.environ, LC_ALL="C", GWAS_SCAN_STATS=str(stats), TMPDIR=work,
                   GWAS_SCAN_EXAMPLES=str(sample) if examples is not None else "")
        pipeline = r"""
            gzip -dc -- "$1" | awk "$2" "$3" - |
            sort --parallel=1 -S 256M | uniq -c |
            awk '$1>1 { count=$1; sub(/^ *[0-9]+ /,""); print count "\t" $0 }'
        """
        with subprocess.Popen(["bash","-o","pipefail","-c",pipeline,"scan",str(path),CHECK_AWK,str(ref)],
                              stdout=subprocess.PIPE,env=env) as process:
            ids = extra = 0
            for line in process.stdout:
                count, key = line.rstrip(b"\n").split(b"\t",1)
                ids += 1
                extra += int(count)-1
                if repeated is not None:
                    repeated.add(key)
            if process.wait():
                raise ValueError(f"Cannot validate {path}")
        out = dict(zip(CHECK_FIELDS[2:13]+CHECK_EXTRA+ANOMALIES,
                       stats.read_text().rstrip("\n").split("\t"),strict=True))
        if examples is not None:
            examples[:] = sample.read_bytes().splitlines() if sample.exists() else []
    out.update(Duplicate_IDs=ids, Duplicate_rows=extra, sentinels=identity(ref))
    if extra and out["Status"] in ("OK","CHECK_N"):
        out["Status"]="CHECK_DUPLICATE_ID"
    return out


def log_metadata(path):
    log = path.with_suffix(".log")
    try:
        with log.open("rb") as fh:
            first = fh.readline(4096)
        if first.startswith(b"# GWAS_ID_QC_v1\t"):
            meta = json.loads(first.split(b"\t",1)[1])
            if meta["file"] == [path.name, *identity(path)[1:]]:
                return meta
    except (OSError, KeyError, TypeError, ValueError):
        pass
    return {}


def rewrite_unique(src, dst, keys, detail, origins, units, default_n):
    """Only repeated IDs need state here. Copy every retained row byte for byte."""
    seen = set()
    dropped = 0
    with (gzip.open(src,"rb") as inp, dst.open("wb") as target,
          detail.open("wb") as log, (gzip.open(origins,"rb") if origins else nullcontext(iter(()))) as changes,
          subprocess.Popen(["bgzip","-@",bgzf_workers(),"-c"],stdin=subprocess.PIPE,stdout=target) as bg):
        header = inp.readline()
        columns = [x.upper().lstrip(b"#") for x in header.rstrip(b"\r\n").split(b"\t")]
        index = next((columns.index(k) for k in (b"SNP",b"RSID",b"ID") if k in columns),None)
        if index is None or len(set(columns))!=len(columns):
            raise ValueError("Need a unique tab-delimited SNP/RSID/ID column")
        ci = columns.index(b"CHR" if b"CHR" in columns else b"CHROM")+1
        pi = columns.index(b"POS" if b"POS" in columns else b"BP")+1
        bg.stdin.write(header)
        log.write(b"ACTION\tDATA_ROW\tSOURCE_ID\t"+header)
        def change():
            line = next(changes,None)
            if line is None: return (None,None,None)
            n, old, unit = line.rstrip(b"\n").split(b"\t")
            return int(n),old,unit.decode()
        upcoming = change()
        for n, line in enumerate(inp,1):
            if not line.strip():
                continue
            sid = line.split(b"\t",index+1)[index].rstrip(b"\r\n")
            key = sid.lower() if sid[:2].lower()==b"rs" and sid[2:].isdigit() else sid
            if upcoming[0]==n:
                _,old,unit = upcoming
                upcoming = change()
            else:
                old,unit = (sid if origins else b"NA"),default_n
            if key in keys:
                drop = key in seen
                action = b"DUPLICATE_DROP" if drop else b"DUPLICATE_KEEP"
                log.write(b"\t".join((action,str(n).encode(),old,line.rstrip(b"\r\n")))+b"\n")
                if drop:
                    dropped += 1
                    if units is not None:
                        units[unit] -= 1
                    continue
                seen.add(key)
            bg.stdin.write(line)
        bg.stdin.close()
        if bg.wait() or seen != keys or upcoming[0] is not None:
            raise RuntimeError("BGZF compression or duplicate reconciliation failed")
    if not origins:
        opts = ["-S","1","-s",str(ci),"-b",str(pi),"-e",str(pi),str(dst)]
        if subprocess.run(["tabix",*opts]).returncode:
            Path(str(dst)+".tbi").unlink(missing_ok=True)
            subprocess.run(["tabix","-C",*opts],check=True)
        if not subprocess.check_output(["tabix","-l",str(dst)]).strip():
            raise ValueError("Empty tabix index")
    return dropped


def write_id_log(dest, file, info, meta, detail, report, prefix, stages, examples):
    with dest.open("wb") as log:
        def put(*items):
            log.write(("\t".join(map(str,items))+"\n").encode())
        put("# GWAS_ID_QC_v1",json.dumps(meta,separators=(",",":")))
        put("GWAS",file.name)
        put("policy","first final SNP ID in file order; rs prefix is case-insensitive")
        put("input_rows",int(info["SNP_total"])+meta["Rows_removed"])
        put("duplicate_ids",meta["IDs_deduplicated"])
        put("duplicate_rows_removed",meta["Rows_removed"])
        put("output_rows",info["SNP_total"])
        put("remaining_duplicate_rows",info["Duplicate_rows"])
        for k in ("Status","GRCh","N_missing","N_lt100","N_lt1000","N_noninteger","rsID_missing",*ANOMALIES):
            put("final."+k,info[k])
        if examples:
            put("# First five affected rows per issue in the retained output")
            put("ISSUE","OUTPUT_ROW","SNP","CHR","POS")
            for line in examples:
                log.write(line+b"\n")
        if report:
            for group in ("counts","lift"):
                for key,value in sorted(report.get(group,{}).items()):
                    put(group+"."+key,value)
            for ext in ("input.review.tsv.gz","rsid.review.tsv.gz"):
                put("review","../qc/"+file.stem+"."+ext)
        if prefix:
            for ext in ("input.review.tsv.gz","rsid.review.tsv.gz","rsid.unresolved.tsv.gz",
                        "liftover.unmapped.bed.gz","liftover.alleles.tsv.gz","ref_allele.review.tsv.gz","eaf.review.tsv.gz"):
                review = Path(str(prefix)+"."+ext)
                if review.is_file():
                    put("review","../qc/"+review.name)
            for stage in stages:
                table = Path(str(prefix)+"."+stage+".tsv")
                if table.is_file():
                    put("stage",table.name)
                    with table.open("rb") as inp:
                        shutil.copyfileobj(inp,log)
        if detail.exists():
            put("# DATA_ROW is 1-based before deduplication. SOURCE_ID is NA when unavailable.")
            with detail.open("rb") as inp:
                shutil.copyfileobj(inp,log)


def install_id_files(pairs, backup):
    """Snapshot all replaced files before publishing. Restore on ordinary errors."""
    originals = {}
    for src,dst in pairs:
        if dst.is_symlink(): raise ValueError(f"Refusing symlink: {dst}")
        if dst.exists():
            old = backup/(dst.name+".bak")
            try:
                os.link(dst,old)
            except OSError:
                shutil.copy2(dst,old)
            originals[dst] = old
    installed = []
    try:
        for src,dst in pairs:
            if src is None: dst.unlink(missing_ok=True)
            else: os.replace(src,dst)
            installed.append(dst)
    except BaseException:
        for dst in reversed(installed):
            if dst in originals: os.replace(originals[dst],dst)
            else: dst.unlink(missing_ok=True)
        raise


def final_ids(path, *, report=None, origins=None, units=None, default_n=None, prefix=None,
              stages=(), repair=False, expected="auto"):
    """Validate mapped IDs before any downstream stage. Repair mode never touches raw GWAS."""
    path = Path(path)
    if path.is_symlink() or path.parent.is_symlink() or path.parent.parent.is_symlink():
        raise ValueError(f"Use a physical GWAS path: {path}")
    before = identity(path)
    repeated,examples = set(),[]
    info = scan_gwas(path,repeated,examples)
    if identity(path)!=before:
        raise ValueError(f"GWAS changed while checking {path}")
    if info["Status"] not in ("OK","CHECK_N","CHECK_DUPLICATE_ID"):
        raise ValueError(f"{path}: {info['Status']}. Cannot deduplicate malformed or unsorted data.")
    if repair:
        build = recorded_build(path,path.parent.parent)
        observed = {b for b in (expected,build,info["GRCh"]) if b in ("37","38")}
        if build=="CONFLICT" or info["GRCh"]=="MIXED" or len(observed)>1:
            raise ValueError(f"Contradictory genome build at {path}. No changes made.")
    old = log_metadata(path)
    if not repeated and old and report is None:
        info.update({k:old[k] for k in ID_FIELDS[2:]})
        return info
    with tempfile.TemporaryDirectory(prefix=".id-qc-",dir=path.parent) as temp:
        work = Path(temp)
        detail = work/"duplicates"
        data = path
        pairs = []
        counts = dict(IDs_deduplicated=len(repeated), Rows_removed=info["Duplicate_rows"])
        if repeated:
            data = work/path.name
            n = rewrite_unique(path,data,repeated,detail,origins,units,default_n)
            if n!=counts["Rows_removed"]:
                raise ValueError("Dropped count differs from the global ID scan")
            expected_rows = int(info["SNP_total"])-n
            info = scan_gwas(data,examples=examples)
            if (info["Duplicate_rows"] or int(info["SNP_total"])!=expected_rows or
                    info["Status"] not in ("OK","CHECK_N")):
                raise ValueError(f"Post-deduplication validation failed: {info}")
            shutil.copymode(path,data)
            pairs.append((data,path))
            if not origins:
                for suffix in (".tbi",".csi"):
                    new, prior = Path(str(data)+suffix),Path(str(path)+suffix)
                    if new.exists() or prior.exists():
                        pairs.append((new if new.exists() else None,prior))
        info.update(counts)
        if report is not None:
            c=report["counts"]
            c["before_dedup"]=c["output"]
            c["duplicate_ids"]=counts["IDs_deduplicated"]
            c["duplicate_rows_removed"]=counts["Rows_removed"]
            c["output"] -= counts["Rows_removed"]
            c["with_N"] -= counts["Rows_removed"]
        meta = dict(file=[path.name,*identity(data)[1:]],**counts)
        newlog = work/path.with_suffix(".log").name
        write_id_log(newlog,path,info,meta,detail,report,prefix,stages,examples)
        pairs.append((newlog,path.with_suffix(".log")))
        if prefix and (repeated or not repair):
            nrow = work/"count"
            nrow.write_text(f"{path.stem}\t{info['SNP_total']}\n")
            pairs.append((nrow,Path(str(prefix)+".format.nrow.tsv")))
        if repeated and prefix:
            if "liftover" in stages and not repair:
                state = Path(str(prefix)+".liftover.state.json")
                if state.is_file():
                    saved = json.loads(state.read_bytes())
                    if saved.get("output")==before:
                        saved["output"]=[before[0],*identity(data)[1:]]
                        saved.update(counts)
                        replacement = work/"state"
                        replacement.write_text(json.dumps(saved,indent=2)+"\n")
                        pairs.append((replacement,state))
            if repair:
                # Keep the original receipts with the original file. Do not
                # assign historic per-row sources when only aggregate N is known.
                for suffix in (".format.json",".format.dependencies.json",".rsid.done",".liftover.state.json"):
                    receipt=Path(str(prefix)+suffix)
                    if receipt.exists(): pairs.append((None,receipt))
        if identity(path)!=before:
            raise ValueError(f"File changed during ID QC: {path}")
        backup=work
        if repair and (repeated or path.with_suffix(".log").exists()):
            backup=Path(tempfile.mkdtemp(prefix="before-dedup-",dir=prefix.parent))
            print(f"[dedup] {path.stem}: originals in {backup}",flush=True)
        install_id_files(pairs,backup)
        print(f"[ids] {path.stem} duplicate IDs={len(repeated)} removed={counts['Rows_removed']} retained={info['SNP_total']}",flush=True)
        return info


def existing_ids(path, prefix, **options):
    if prefix.parent.is_symlink() or prefix.parent.parent.is_symlink():
        raise ValueError(f"Refusing symlink in the QC path: {prefix}")
    prefix.parent.mkdir(parents=True,exist_ok=True)
    lock = os.open(prefix.parent,os.O_RDONLY)
    try:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        return final_ids(path,prefix=prefix,**options)
    finally:
        os.close(lock)


def final_ids_main():
    path, prefix, lift, rsid, hm3 = sys.argv[1:]
    stages = ["hm3.audit" if hm3=="TRUE" else "format.audit"]
    if rsid=="TRUE": stages.append("rsid")
    if lift=="TRUE": stages.extend(("liftover","liftover.n"))
    stages.extend(("ref_allele","eaf"))
    existing_ids(Path(path),Path(prefix),stages=stages)


def recorded_build(f, d):
    values = set()
    for marker in (Path(str(f)+".grch"), d/"qc"/(f.stem+".grch"), f.with_suffix(".grch")):
        if marker.is_file():
            tag = marker.read_text().strip().lower()
            if tag in ("37","grch37","hg19"): values.add("37")
            if tag in ("38","grch38","hg38"): values.add("38")
    return "CONFLICT" if len(values)>1 else next(iter(values),"NA")


def update_report(out, updates, category, refresh, *, eaf_counts=None):
    # Atomic directory creation on shared storage. No network scans or
    # external commands under this lock. A killed owner leaves a visible lock.
    out.parent.mkdir(parents=True,exist_ok=True)
    lock = out.with_name("."+out.name+".lock")
    deadline = time.monotonic()+120
    while True:
        try:
            lock.mkdir()
            break
        except FileExistsError:
            if time.monotonic() >= deadline:
                raise TimeoutError(f"QC update busy: {lock}. Check for an interrupted writer.")
            time.sleep(0.05 + (os.getpid()%23)*0.005)
    try:
        rows = {}
        if out.exists():
            with out.open(newline="") as old:
                reader = csv.DictReader(old,delimiter="\t")
                if reader.fieldnames not in (CHECK_FIELDS, PRE_ID_FIELDS, CHECK_FIELDS[:16]):
                    raise ValueError(f"Unexpected columns in {out}. Move the earlier report before retrying.")
                for r in reader:
                    if not refresh or r["Category"]!=category:
                        rows[(r["Category"],r["GWAS"])] = r
        # A repair never changes row identities, order, N, build or duplicate counts.
        # Only refresh EAF for an existing check of the same file and row count.
        if eaf_counts is not None:
            touched=False
            for tag,(n,bad) in eaf_counts.items():
                row=rows.get((category,tag))
                if row and row.get("File")==tag+".gz" and row.get("SNP_total")==str(n):
                    if row.get("EAF_missing_or_invalid")!=str(bad):
                        row["EAF_missing_or_invalid"]=str(bad)
                        touched=True
            if not touched:return
        for r in updates:
            rows[(category,r["GWAS"])] = r
        with tempfile.TemporaryDirectory(dir=out.parent,prefix=".format-check-") as folder:
            tmp = Path(folder)/out.name
            with tmp.open("w",newline="") as fp:
                writer=csv.DictWriter(fp,fieldnames=CHECK_FIELDS,delimiter="\t",lineterminator="\n",restval="NA")
                writer.writeheader()
                writer.writerows(rows[k] for k in sorted(rows))
            os.replace(tmp,out)
    finally:
        lock.rmdir()


def check_main():
    project, label, category, select, cfg, mode, expected, clean = sys.argv[1:]
    if not label or Path(label).name!=label or label in (".",".."):
        raise ValueError("Check requires a simple project label")
    root = Path(project)/category
    out = Path(os.environ["GWAS_ANALYSIS_ROOT"])/"format"/(label+".check.tsv")
    definitions = json.loads(Path(cfg).read_bytes())["traits"] if cfg else {}
    configured = set(definitions)
    full = select in ("","all")
    if full:
        # Reference-only studies may be stored outside this collection.
        # A present directory must still contain its correctly named GWAS.
        required = {tag for tag, meta in definitions.items()
                    if meta.get("role") != "reference" or (root/tag).exists()}
        tags = sorted(required | {p.parent.name for p in root.glob("*/gwas") if p.is_dir()})
    elif select.startswith("@"):
        tags = Path(select[1:]).read_text().splitlines()
    else:
        tags = select.split(",")
    if not tags: raise ValueError(f"No GWAS selected for {root}")
    if len(set(tags))!=len(tags): raise ValueError("Duplicate GWAS selection")
    if not sentinel_file().is_file():
        print("No sentinel list. GRCh will be UNKNOWN.",file=sys.stderr)
    def check_one(tag):
        failed = False
        if not tag or tag in (".","..") or "/" in tag:
            raise ValueError(f"Invalid GWAS ID: {tag!r}")
        d = Path(clean).parent if clean else root/tag
        f = d/"gwas"/(tag+".gz")
        row = dict(GWAS=tag, Category=category, Set="config" if tag in configured else "existing",
                   File=f.name, Status="MISSING_FILE", GRCh="UNKNOWN")
        # Report legacy names even when the correct primary file also exists.
        invalid = f if "AFA" in tag.split(".") else None
        if tag.endswith(".AFR") and f.parent.is_dir():
            prefix = tag[:-3] + "AFA"
            invalid = next((p for p in sorted(f.parent.iterdir())
                            if p.name == prefix or p.name.startswith(prefix+".")), None)
        if invalid is not None:
            print(f"ERROR: invalid GWAS name {invalid}. Use .AFR instead of .AFA.", file=sys.stderr)
            row.update(Status="INVALID_NAME", File=invalid.name)
            return row, True
        if mode=="failed":
            row["Status"]="FORMAT_FAILED"
            return row, False
        if not f.is_file():
            return row, True
        try:
            before = identity(f)
            if not before[1]: return row, True
            info = None
            # Historical files may have no receipt. Never guess their N provenance.
            receipt_path=d/"qc"/(f.stem+".format.json")
            if receipt_path.is_file():
                try:
                    receipt=json.loads(receipt_path.read_bytes())
                    outputs=receipt.get("outputs",[])
                    if (outputs and outputs[0]==before and receipt.get("status")=="OK"
                            and receipt.get("id")==f.stem):
                        units=receipt.get("N_audit",{}).get("by_source",{})
                        if units and all(type(v) is int and v>=0 for v in units.values()):
                            row["N_by_source"]="|".join(f"{k}={v}" for k,v in sorted(units.items()))
                            row["N_median_filled"]=sum(v for k,v in units.items() if k.endswith("_median"))
                        cached=receipt.get("check",{})
                        if (mode=="auto" and all(k in cached for k in CHECK_FIELDS[2:13]+CHECK_EXTRA+ID_FIELDS+ANOMALIES)
                                and cached.get("sentinels")==identity(sentinel_file())):
                            info=cached.copy()
                except (OSError,ValueError,TypeError,AttributeError,KeyError):
                    print(f"{tag}: unreadable QC receipt, checking the GWAS directly",file=sys.stderr)
            if mode=="dedup":
                info=existing_ids(f,d/"qc"/tag,repair=True,expected=expected)
            else:
                if not info:
                    info = scan_gwas(f)
                if identity(f)!=before: raise ValueError("File changed during check")
                meta=log_metadata(f)
                for k in ID_FIELDS[2:]:
                    if k in meta: info[k]=meta[k]
            info.pop("sentinels")
            row.update(info)
            if row.get("N_by_source") and sum(units.values())!=int(info["SNP_total"]):
                row.pop("N_by_source", None)
                row.pop("N_median_filled", None)
            row["GRCh_recorded"]=recorded_build(f,d)
            build = row["GRCh"]
            target = expected if expected in ("37","38") else ("38" if cfg else row["GRCh_recorded"])
            if row["Status"]=="OK":
                if build in ("MIXED","UNKNOWN") or (target in ("37","38") and build!=target):
                    row["Status"]="CHECK_GRCh"
                elif row["GRCh_recorded"] not in ("NA",build):
                    row["Status"]="CHECK_TAG"
            if (row["Status"] in ("EMPTY","CHECK_HEADER","CHECK_ROWS","CHECK_SORT","CHECK_DUPLICATE_ID") or
                build=="MIXED" or (build in ("37","38") and target in ("37","38") and build!=target)):
                failed = True
        except (OSError,ValueError,KeyError,IndexError,TypeError,EOFError,RuntimeError,subprocess.SubprocessError) as exc:
            print(f"{tag}: {exc}",file=sys.stderr)
            row["Status"]="READ_ERROR"
            failed = True
        return row, failed

    # The independent gzip/awk streams share no mutable state. Publish only once.
    from concurrent.futures import ThreadPoolExecutor
    workers = min(8, len(tags), max(1, int(os.environ.get("GWAS_CHECK_JOBS", "1"))))
    if workers == 1:
        results = list(map(check_one, tags))
    else:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            results = list(pool.map(check_one, tags))
    records = [r for r, failed in results]
    errors = [r["GWAS"] for r, failed in results if failed]
    update_report(out,records,category,full and mode in ("check","dedup"))
    summary=Counter(r["Status"] for r in records)
    print(f"[check] {out}  {dict(summary)}",flush=True)
    # Finish the report before failing the job, including standalone checks.
    if errors and mode in ("auto","check","dedup"):
        raise SystemExit("ERROR: invalid or missing GWAS file(s): "+", ".join(errors))


SUBCOMMANDS = {
	"final-ids": final_ids_main,
	"check": check_main,
	"format-rsids": format_rsids_main,
	"sample-info": sample_info_main,
	"liftover": gwas_liftover_cli,
	"h2": gwas_h2_cli,
	"magma-ids": gwas_magma_ids_cli,
	"yap2018-mpb": prepare_yap2018_mpb_cli,
}


def main():
	import sys

	if len(sys.argv) > 1 and sys.argv[1] in SUBCOMMANDS:
		return SUBCOMMANDS[sys.argv.pop(1)]()
	if len(sys.argv) < 2 or sys.argv[1] in ("--help", "-h"):
		print("Commands: " + ", ".join(SUBCOMMANDS))
		return
	raise SystemExit("Unknown helper command: " + sys.argv[1])


if __name__ == "__main__":
	main()
