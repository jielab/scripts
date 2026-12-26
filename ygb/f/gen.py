#!/usr/bin/env python3
"""YGB genotype liftover and streamed PLINK exports."""

# Gen
# Shared root defaults come from 0f/0os.sh.
import sys as _paths_sys
from pathlib import Path as _PathsPath
_paths_root = next(p for p in _PathsPath(__file__).resolve().parents if (p / "0f" / "workflow_paths.py").is_file())
_paths_sys.path.insert(0, str(_paths_root / "0f"))
from workflow_paths import configured_path


# 🚩 lift_bim
"""Lift BIM SNP coordinates without changing BED row or allele encoding."""
import collections
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def lift_bim():
	from project import Reference, chromosome, part
	source, outdir, chain, fasta = (Path(x).resolve() for x in sys.argv[1:])
	builds = ("37","38") if chain.name.startswith("hg19ToHg38") else (
		("38","37") if chain.name.startswith("hg38ToHg19") else None)
	source = source.resolve()
	outdir.mkdir(parents=True, exist_ok=True)
	output = outdir / source.name
	if output.resolve() == source:
		raise ValueError("Input and output must differ")
	reference_indexes = [Path(str(fasta) + ".fai")]
	if str(fasta).endswith((".gz", ".bgz", ".bgzf")):
		reference_indexes.append(Path(str(fasta) + ".gzi"))
	for path in (source, chain, fasta, *reference_indexes):
		if not path.is_file():
			raise FileNotFoundError(path)
	companions = [source.with_suffix(ext) for ext in (".bed", ".fam")]
	if source.with_suffix(".nosex").exists():
		companions.append(source.with_suffix(".nosex"))
	for path in companions:
		if not path.exists():
			raise FileNotFoundError(path)
		dst = outdir / path.name
		if dst.exists() and not dst.is_symlink():
			raise FileExistsError(dst)
	rows = [line.split() for line in source.read_text().splitlines()]
	if not rows or any(len(row) != 6 for row in rows):
		raise ValueError("Expected nonempty six-column BIM")
	lift = os.environ.get("LIFTOVER_BIN") or shutil.which("liftOver") or configured_path('DIR_SOFTWARE', 'bin/liftOver', default_mode="local")
	with tempfile.TemporaryDirectory(prefix=".liftGen.bim.", dir=outdir) as tmp:
		tmp = Path(tmp)
		bed, mapped, unmapped = [tmp / name for name in ("source.bed", "mapped.bed", "unmapped.bed")]
		expected = {}
		with bed.open("w") as handle:
			for index, row in enumerate(rows):
				label = row[0].removeprefix("chr")
				chrom = chromosome(label)
				pos = int(row[3])
				# Never project MT through a nuclear chain or infer a strand for non-SNPs.
				if chrom == "chrMT" or pos < 1 or any(a.upper() not in ("A","C","G","T") for a in row[4:6]):
					continue
				region = part(builds[0], pos) if builds and chrom == "chrX" else None
				if label in ("XY", "25", "PAR1", "PAR2") and (
					region in (None, "X") or (label.startswith("PAR") and label != region)):
					continue
				expected[index] = chrom, region
				handle.write(f"{chrom}\t{pos - 1}\t{pos}\t{index}\t0\t+\n")
		groups = collections.defaultdict(list)
		if expected:
			subprocess.run([lift, "-multiple", "-noSerial", "-minMatch=1", str(bed), str(chain),
			                str(mapped), str(unmapped)], check=True)
			for line in mapped.read_text().splitlines():
				fields = line.split()
				groups[int(fields[3])].append(fields)
		positions = {}
		by_chrom = collections.defaultdict(list)
		for index, records in groups.items():
			if len(records) != 1:
				continue
			chrom, start, end, _, _, strand = records[0][:6]
			want, region = expected[index]
			pos = int(start) + 1
			if chrom != want or strand != "+" or int(end) != pos or pos < 1:
				continue
			if region and part(builds[1],pos) != region:
				continue
			positions[index] = pos
			by_chrom[chrom].append(index)
		# Share the PVAR reader's chr aliases and indexed BGZF support.
		reader = Reference(fasta)
		verified = {}
		for chrom, indexes in by_chrom.items():
			seq = reader.sequence(chrom)
			for index in indexes:
				pos = positions[index]
				if seq[pos-1:pos] in [a.upper().encode() for a in rows[index][4:6]]:
					verified[index] = pos
		staged = tmp / source.name
		with staged.open("w") as handle:
			for index, row in enumerate(rows):
				row[3] = str(verified.get(index, -1))
				handle.write("\t".join(row) + "\n")
		os.replace(staged, output)
		for path in companions:
			dst = outdir / path.name
			link = tmp / path.name
			link.symlink_to(os.path.relpath(path, outdir.resolve()))
			os.replace(link, dst)
		report = (
			f"bim_version\t2\nreference\t{fasta}\nchain\t{chain}\n"
			f"input\t{source}\noutput\t{output}\ntotal_variants\t{len(rows)}\n"
			f"unique_forward_same_chr_length\t{len(positions)}\n"
			f"verified_either_allele\t{len(verified)}\nfailed_pos_minus_1\t{len(rows) - len(verified)}\n"
		)
		log = tmp / "complete.log"
		log.write_text(report)
		os.replace(log, str(output) + ".liftGen.log")
		print(report, end="")


# 🚩 export_cli
"""Stream PLINK's sample-major .raw output into gzip without a plain disk copy."""
import argparse
import gzip
import signal


def rename_raw_header(header, alias_file):
	aliases = {}
	for line in Path(alias_file).read_text().splitlines():
		row = line.split()
		if not row or row[0].startswith("#") or row[0].upper() in ("SNP", "RSID", "VARIANT", "ID"):
			continue
		alias = row[1] if len(row) > 1 else row[0]
		if row[0] in aliases or alias in aliases.values():
			raise ValueError("Duplicate SNP or alias in " + str(alias_file))
		aliases[row[0]] = alias
	columns = header.decode().split()
	for i, name in enumerate(columns):
		if name in ("FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE"):
			continue
		snp, sep, allele = name.rpartition("_")
		if not sep or snp not in aliases:
			raise ValueError("Exported SNP absent from alias map: " + name)
		columns[i] = aliases[snp] + "_" + allele
	if len(set(columns)) != len(columns):
		raise ValueError("Duplicate exported column names")
	return ("\t".join(columns) + "\n").encode()


def export_plink_raw(output, command, alias_file=None):
	output = Path(output)
	output.parent.mkdir(parents=True, exist_ok=True)
	# Keep the FIFO on Linux: Windows-mounted output drives may not support it.
	# The compressed staging file stays beside the output for atomic publication.
	with (
		tempfile.TemporaryDirectory(prefix=".raw-pipe.", dir="/tmp") as pipe_directory,
		tempfile.TemporaryDirectory(prefix=".raw-export.", dir=output.parent) as temporary,
	):
		prefix = Path(pipe_directory) / "data"
		fifo = Path(str(prefix) + ".raw")
		os.mkfifo(fifo)
		# Hold the pipe open until PLINK exits, including failure before its first write.
		keeper = os.open(fifo, os.O_RDWR)
		reader = fifo.open("rb")
		packed = Path(temporary) / "raw.gz"
		gzip_proc = plink_proc = None
		try:
			with packed.open("wb") as dest:
				gzip_proc = subprocess.Popen(["gzip", "-1c"], stdin=reader, stdout=dest)
				plink_proc = subprocess.Popen([*command, "--out", str(prefix)])
				while plink_proc.poll() is None:
					if gzip_proc.poll() is not None:
						raise RuntimeError("gzip exited before PLINK completed")
					try:
						plink_proc.wait(timeout=0.2)
					except subprocess.TimeoutExpired:
						pass
				rc = plink_proc.returncode
				os.close(keeper)
				keeper = None
				if rc:
					raise subprocess.CalledProcessError(rc, command)
				if gzip_proc.wait():
					raise RuntimeError("gzip failed while exporting PLINK .raw")
			with gzip.open(packed, "rb") as check:
				if not check.read(1):
					raise RuntimeError("Empty compressed PLINK output")
			if alias_file:
				renamed = Path(temporary) / "named.raw.gz"
				with gzip.open(packed, "rb") as src, gzip.open(renamed, "wb", compresslevel=1) as dst:
					dst.write(rename_raw_header(src.readline(), alias_file))
					shutil.copyfileobj(src, dst)
				packed = renamed
			packed.replace(output)
		finally:
			if keeper is not None:
				os.close(keeper)
			reader.close()
			for proc in (plink_proc, gzip_proc):
				if proc is not None and proc.poll() is None:
					proc.terminate()
					try:
						proc.wait(timeout=10)
					except subprocess.TimeoutExpired:
						proc.kill()
						proc.wait()
			log = Path(str(prefix) + ".log")
			if log.exists():
				shutil.copyfile(log, str(output) + ".log")


def export_cli():
	def stop(signum, frame):
		raise SystemExit(128 + signum)

	for sig in (signal.SIGHUP, signal.SIGTERM):
		signal.signal(sig, stop)
	p = argparse.ArgumentParser()
	p.add_argument("--output", required=True)
	p.add_argument("--alias-file")
	p.add_argument("command", nargs=argparse.REMAINDER)
	a = p.parse_args()
	command = a.command[1:] if a.command[:1] == ["--"] else a.command
	if not command or "--out" in command:
		p.error("supply PLINK command without --out")
	export_plink_raw(a.output, command, a.alias_file)


def write_apoe(vcf_path, output_path):
	"""Read the two PLINK-exported variants in their actual REF/ALT order."""
	haplotypes = {"TC": "e3", "TT": "e2", "CC": "e4", "CT": "e1"}
	samples = []
	calls = {}
	with gzip.open(vcf_path, "rt") as vcf:
		for line in vcf:
			if line.startswith("##"):
				continue
			row = line.rstrip("\r\n").split("\t")
			if row[0] == "#CHROM":
				samples = row[9:]
				if not samples or len(set(samples)) != len(samples):
					raise ValueError("Missing or duplicate APOE sample IDs")
				continue
			chrom, _, variant, ref, alt = row[:5]
			if (chrom.removeprefix("chr") != "19" or variant not in {"rs429358", "rs7412"}
					or variant in calls or {ref, alt} != {"C", "T"} or len(row) != 9 + len(samples)):
				raise ValueError("Unexpected APOE variant or sample count: " + variant)
			gt_index = row[8].split(":").index("GT")
			alleles = str.maketrans({"0": ref, "1": alt})
			calls[variant] = [v.split(":")[gt_index].translate(alleles) for v in row[9:]]
	if not samples or set(calls) != {"rs429358", "rs7412"}:
		raise ValueError("APOE requires both rs429358 and rs7412")
	with open(output_path, "w") as out:
		print("IID apoe", file=out)
		for iid, a, b in zip(samples, calls["rs429358"], calls["rs7412"]):
			result = "NA"
			if (len(a) == len(b) == 3 and a[1] in "|/" and b[1] in "|/"
					and all(base in "CT" for base in (a[0], a[2], b[0], b[2]))):
				if a[0] == a[2] or b[0] == b[2] or a[1] == b[1] == "|":
					pair = [haplotypes[a[0] + b[0]], haplotypes[a[2] + b[2]]]
					result = "".join(sorted(pair))
			print(iid, result, file=out)


# 🚩 Command dispatch


# Read-only audit of gen.sh lift-gen PFILE and BIM outputs. Python 3.8+, stdlib.
from array import array
from collections import Counter
import filecmp
import hashlib
from itertools import zip_longest
import json
import mmap
import re
import zlib

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "0f"))
from chromosome_selection import select, segment

BASE = Path(os.environ.get("ANALYSIS_ROOT") or "/work/sph-huangj/analysis") / "ygb/gen/liftOver"
REPORTS = ("qc.tsv", "rejected.tsv.gz", "mapping.tsv.gz", "plink.log")
METRICS = set(("rows samples verified37 verified38 rejected38 swapped reverse_complement indel "
               "multiallelic verified38_X verified38_PAR1 verified38_PAR2 independent require_ref").split())
SOURCE_REASONS = {"invalid_source_position", "invalid_alleles", "source_ref_mismatch",
                  "unresolved_end", "invalid_source_par", "missing_indel_flank"}
RC = str.maketrans("ACGT", "TGCA")
ERRORS = (OSError, KeyError, TypeError, ValueError, OverflowError, AttributeError,
          IndexError, EOFError, zlib.error)


def require(cond, message):
    if not cond:
        raise ValueError(message)


def report(*items):
    print(*items, file=sys.stderr, sep="\t")


def regular(path, linked=False):
    require(path.is_file() and path.stat().st_size and (linked or not path.is_symlink())
            and not os.path.lexists(str(path)+".aria2"), "missing, linked or incomplete: " + str(path))
    return path


def signature(path, local=False):
    st = regular(path).stat()
    return [path.name if local else str(path.resolve()), st.st_size, st.st_mtime_ns, st.st_ino]


def table(path, qc=False):
    result = {}
    with regular(path).open() as stream:
        if qc:
            require(stream.readline().split() == ["metric", "count"], "wrong QC header")
        for line in stream:
            key, value = line.rstrip("\n").split("\t")
            require(key and key not in result, "invalid or duplicate field " + key)
            if qc:
                require(value.isdecimal(), "invalid counter " + key)
                value = int(value)
            result[key] = value
    return result


def pvar_header(stream):
    while True:
        line = stream.readline()
        if isinstance(line, bytes):
            line = line.decode()
        if not line.startswith("##"):
            require(line.split()[:5] == ["#CHROM", "POS", "ID", "REF", "ALT"], "invalid PVAR header")
            return


def code(chrom):
    x = re.sub("^CHR", "", chrom.upper())
    return {"23":"X", "24":"Y", "25":"XY", "26":"MT", "M":"MT"}.get(x, x)


def audit_deep(src, dst, state, q, reasons):
    # Index byte offsets, not millions of Python row objects. ROW37 is one-based.
    offsets = array("Q", [0])
    with src.open("rb") as handle, mmap.mmap(handle.fileno(), 0, access=mmap.ACCESS_READ) as source:
        pvar_header(source)
        pos = source.tell()
        while pos < len(source):
            offsets.append(pos)
            end = source.find(b"\n", pos)
            if end < 0:
                break
            pos = end + 1
        require(len(offsets) == q["rows"] + 1, "GRCh37 PVAR row count")
        def take(n):
            n = int(n)
            require(1 <= n < len(offsets) and offsets[n], "invalid or repeated ROW37 " + str(n))
            source.seek(offsets[n])
            offsets[n] = 0
            return source.readline().decode().split()[:5]

        observed = Counter()
        with gzip.open(state/"rejected.tsv.gz", "rt") as reject:
            require(reject.readline().split() == "ROW37 CHROM POS37 ID REF37 ALT37 REASON".split(), "bad rejection header")
            for line in reject:
                n, ch, bp, vid, ref, alt, why = line.split()
                require(take(n) == [ch, bp, vid, ref, alt], "rejected PVAR row differs at " + n)
                observed[why] += 1
        require(observed == reasons, "rejection breakdown differs from qc.tsv")
        stats = Counter()
        last = {}
        with gzip.open(state/"mapping.tsv.gz", "rt") as mapping, dst.open() as target:
            pvar_header(target)
            header = "ROW38 ROW37 CHROM POS37 POS38 ID STRAND REF38_INDEX_IN_37 INDEX38_TO_37"
            require(mapping.readline().split() == header.split(), "bad mapping header")
            for i, (meta, line) in enumerate(zip_longest(mapping, target), 1):
                require(meta and line, "GRCh38 PVAR/mapping length mismatch")
                m, n, ch, oldpos, pos, vid, strand, idx, indexes = meta.split()
                oldch, oldbp, oldid, ref, alt = take(n)
                row = line.split()
                err = "mapping/PVAR disagreement at ROW38 " + str(i)
                require(int(m) == i and code(ch) == code(oldch) and oldbp == oldpos and oldid == vid
                        and row[:3] == [ch, pos, vid] and strand in ("+", "-"), err)
                require(int(pos) >= last.get(ch, 1) and int(oldbp) > 0, err)
                last[ch] = int(pos)
                if re.fullmatch("chr(?:[1-9]|1[0-9]|2[0-2]|X|XY|Y|MT)", dst.stem):
                    require(code(ch) == dst.stem[3:] or (dst.stem == "chrXY" and code(ch) in ("PAR1","PAR2")), err)
                if code(ch) in ("X","XY","PAR1","PAR2"):
                    reg = segment("38", int(pos))
                    require(reg == segment("37", int(oldpos)) and code(ch) in (reg, "XY" if reg != "X" else "X"), err)
                    stats["verified38_"+reg] += 1
                old = [ref, *alt.split(",")]
                new = [row[3], *row[4].split(",")]
                order = list(map(int, indexes.split(",")))
                require(len(old) == len(new) and sorted(order) == list(range(len(old))) and order[0] == int(idx), err)
                indel = len(set(map(len,old))) > 1
                expected = [old[j] for j in order]
                if strand == "-":
                    expected = [a.translate(RC)[::-1] for a in expected]
                if strand == "-" and indel:
                    # A reverse indel can be reanchored. Only length differences are invariant.
                    require(len({len(x)-len(y) for x,y in zip(expected,new)}) == 1, err)
                else:
                    require(new == expected, err)
                stats.update(verified38=1, swapped=int(idx) != 0, reverse_complement=strand == "-",
                             indel=indel, multiallelic=len(old)>2)
        require(not any(offsets), "ROW37 absent from both mapping and rejected rows")
        for field in ("verified38","swapped","reverse_complement","indel","multiallelic",
                      "verified38_X","verified38_PAR1","verified38_PAR2"):
            require(stats[field] == q[field], "mapping count differs: " + field)


def independent(src, dst, runtime, deep):
    stem = src.stem
    state = runtime / dst.parent.name / "state" / stem
    record = state / "complete.json"
    aligned = src.parent/"ref_qc"/stem/"complete.json"
    meta = json.loads(regular(aligned).read_text())
    paths = {}
    for prefix in (src, dst):
        if prefix == dst and not record.exists():
            report("NO_RECEIPT", record)
            return None
        require(not os.path.lexists(str(prefix)+".zst"), "conflicting PVAR " + str(prefix))
        files = {ext:prefix.parent/(stem+"."+ext) for ext in ("pgen","psam","pvar","pgen.pgi")}
        if not os.path.lexists(files["pgen.pgi"]):
            files.pop("pgen.pgi")
        for ext, f in files.items():
            regular(f)
            if prefix == dst and ext in paths[src]:
                require(not f.samefile(paths[src][ext]), "shared input/output file " + str(f))
        paths[prefix] = files
        if prefix == src:
            require(meta["request"]["build"] == "37" and
                    sorted(meta["outputs"]) == sorted(signature(p, True) for p in files.values()),
                    "stale GRCh37 ref_qc: " + str(aligned))
    r = json.loads(regular(record).read_text())
    require(r["method"] == "ygb-independent-grch38-v1" and re.fullmatch("[a-f0-9]{64}", r["inputs"]),
            "unknown YGB receipt")
    require(r["aligned"] == [signature(aligned)], "GRCh37 alignment has changed")
    require(sorted(r["outputs"]) == sorted(signature(p) for p in paths[dst].values()), "stale GRCh38 PFILE")
    require(sorted(r["reports"]) == sorted(signature(state/name) for name in REPORTS), "stale lift reports")
    q = table(state/"qc.tsv", True)
    require(METRICS <= set(q) and q["require_ref"] == q["independent"] == 1, "incomplete QC")
    n, kept, lost = q["rows"], q["verified38"], q["rejected38"]
    require(n == meta["counts"]["variants"] == kept+lost and n >= q["verified37"] >= kept > 0, "variant accounting")
    require(all(q[k] <= kept for k in ("swapped","reverse_complement","indel","multiallelic")), "event counts")
    require(q["samples"] == meta["counts"]["samples"] > 0 and
            filecmp.cmp(paths[src]["psam"], paths[dst]["psam"], shallow=False), "sample count or PSAM differs")
    x, par = q["verified38_X"], q["verified38_PAR1"]+q["verified38_PAR2"]
    require(x+par <= kept and (stem != "chrX" or x == kept) and (stem != "chrXY" or par == kept),
            "X/PAR counts disagree")
    reasons = Counter({k:v for k,v in q.items() if k not in METRICS and v})
    require(sum(reasons.values()) == lost and sum(reasons[k] for k in SOURCE_REASONS) == n-q["verified37"],
            "rejection totals disagree")
    if deep:
        audit_deep(src, dst, state, q, reasons)
        # A concurrent publication must invalidate a scan of the previous generation.
        require(json.loads(regular(record).read_text()) == r and
                r["aligned"] == [signature(aligned)] and
                sorted(r["outputs"]) == sorted(signature(p) for p in paths[dst].values()) and
                sorted(meta["outputs"]) == sorted(signature(p, True) for p in paths[src].values()) and
                sorted(r["reports"]) == sorted(signature(state/name) for name in REPORTS),
                "files changed while verifying " + stem)
    return Counter(total=n, kept=kept, rejected=lost, swap=q["swapped"], reverse=q["reverse_complement"]), reasons


def generic(src, dst, runtime, bim):
    log = Path(str(dst)+".liftGen.log") if bim else runtime/"logs"/(src.name+".liftOver.log")
    suffixes = [".bed",".fam"] if bim else [".pgen",".psam"]
    if bim and src.with_suffix(".nosex").exists():
        suffixes.append(".nosex")
    for ext in suffixes:
        a = src.with_suffix(ext)
        require(a.exists() and (ext == ".nosex" or regular(a, True)), "missing " + str(a))
    if not log.exists():
        report("NO_RECEIPT", log)
        return None
    data = table(log)
    require(Path(data["input"]).resolve() == src and Path(data["output"]).resolve() == dst, "wrong paths in log")
    require(not regular(dst).samefile(src) and dst.stat().st_mtime_ns >= src.stat().st_mtime_ns, "stale output map")
    if not bim:
        require(data["project_version"] == "3", "unsupported projection version")
    if bim and "bim_version" in data:
        require(data["bim_version"] == "2", "unsupported BIM projection version")
    if not bim or "bim_version" in data:
        ref = data["reference"]
        for name in [data["chain"], ref, ref+".fai"] + ([ref+".gzi"] if ref.endswith((".gz",".bgz",".bgzf")) else []):
            require(regular(Path(name), True).stat().st_mtime_ns <= dst.stat().st_mtime_ns, "stale projection: "+name)
    for ext in suffixes:
        a, b = src.with_suffix(ext), dst.with_suffix(ext)
        require(b.is_symlink() and b.samefile(a), "wrong companion link: " + str(b))
    chain = Path(data.get("chain","")).name
    builds = ("37","38") if chain.startswith("hg19ToHg38") else (
        ("38","37") if chain.startswith("hg38ToHg19") else None)
    n = lost = 0
    idx = 3 if bim else 1
    with src.open() as a, dst.open() as b:
        if not bim:
            pvar_header(a)
            pvar_header(b)
        for old, new in zip_longest(a,b):
            require(old and new, "input/output row count differs")
            u, v = old.split(), new.split()
            n += 1
            require((len(u)==6 if bim else len(u)>=5) and len(u)==len(v)
                    and u[:idx]==v[:idx] and u[idx+1:]==v[idx+1:], "changed row/alleles at "+str(n))
            require(int(v[idx]) > 0 or v[idx] == "-1", "bad POS at "+str(n))
            if v[idx] != "-1":
                require(int(u[idx]) > 0, "lifted nonpositive source POS at "+str(n))
                if bim:
                    require(all(z.upper() in ("A","C","G","T") for z in v[4:6]), "lifted non-SNP BIM row")
                if builds and code(v[0]) in ("X","XY","PAR1","PAR2"):
                    region = segment(builds[0],int(u[idx]))
                    require(segment(builds[1],int(v[idx])) == region and
                            (code(v[0]) == "X" or (region != "X" and code(v[0]) in (region,"XY"))),
                            "crossed X/PAR boundary at row "+str(n))
            lost += v[idx] == "-1"
    key = "verified_either_allele" if bim else "verified_ref"
    require(n == int(data["total_variants"]) > 0 and int(data["failed_pos_minus_1"]) == lost
            and n-lost == int(data[key]) <= int(data["unique_forward_same_chr_length"]) <= n, "log totals differ")
    return Counter(total=n,kept=n-lost,rejected=lost), Counter({"POS_minus_1":lost} if lost else {})


def show(name, status, result, ygb):
    if result is None:
        print(name, status, *(["NA"]*7), sep="\t")
        return
    q, reasons = result
    reason = ",".join("%s=%s"%x for x in reasons.most_common()) or "-"
    print(name,status,q["total"],q["kept"],q["rejected"],"%.5f"%(100*q["kept"]/q["total"]),
          q["swap"] if ygb else "NA",q["reverse"] if ygb else "NA",reason,sep="\t")


def main():
    parser = argparse.ArgumentParser(description='Read-only audit of gen.sh lift-gen PFILE and BIM outputs. Python 3.8+, stdlib.\n\nDefault YGB checks use recorded file identities and QC accounting. --deep also\nreads both PVARs, mapping and rejection logs. It does not read genotype calls.\nGeneric PVAR and BIM checks always compare the original rows, POS=-1 and links.\nMissing completion records are pending. --final exits 2 if pending, 1 on errors.\n', formatter_class=argparse.RawDescriptionHelpFormatter,
                                     allow_abbrev=False)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--dir-in", type=Path)
    source.add_argument("--bim-file", type=Path)
    parser.add_argument("--dir-out","--dir-out-lift-gen",type=Path,required=True)
    parser.add_argument("--dir-runtime","--runtime",type=Path)
    subset = parser.add_mutually_exclusive_group()
    subset.add_argument("--data", help="one PFILE basename, without extension")
    subset.add_argument("--chr","--chromosomes",help="default: available source autosomes")
    parser.add_argument("--final",action="store_true")
    parser.add_argument("--deep",action="store_true",help="verify both YGB PVARs against mapping and rejected tables")
    a = parser.parse_args()
    dest = a.dir_out.expanduser().resolve()
    bim = a.bim_file is not None
    ygb = False
    if bim:
        if a.data is not None or a.chr is not None or a.dir_runtime is not None:
            parser.error("BIM uses one file and its adjacent output log")
        files = [a.bim_file.expanduser().resolve()]
        require(files[0].suffix.lower() == ".bim" and files[0].parent != dest, "expected a separate BIM destination")
    else:
        src = a.dir_in.expanduser().resolve()
        require(src.is_dir() and dest != src, "expected separate input and output directories")
        ygb = src.parent.name=="37" and src.name in ("typ","hap","imp")
        if ygb:
            name = "typ" if src.name=="typ" else src.name+".LIFT"
            require(dest == src.parent.parent/"38"/name, "expected independent YGB destination 38/"+name)
        if a.data is not None:
            require(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*",a.data), "invalid --data basename")
            files = [src/(a.data+".pvar")]
        elif a.chr is not None:
            labels = select(a.chr,("X","XY","Y","MT","M","X.MALE","23","24","25","26"))
            files = [src/("chr"+("X.male" if k=="X.MALE" else k)+".pvar") for k in labels]
        else:
            files = [src/("chr%d.pvar"%j) for j in range(1,23) if (src/("chr%d.pvar"%j)).is_file()]
        require(files, "no source autosomes found, use --chr or --data")
    if a.deep and not ygb:
        parser.error("--deep is for independent YGB PFILEs. Generic maps are always scanned.")
    runtime = a.dir_runtime or (BASE if ygb else BASE/"generic"/hashlib.sha256(str(dest).encode()).hexdigest()[:16])
    runtime = runtime.expanduser().resolve()
    mode = ("YGB_DEEP" if a.deep else "YGB") if ygb else ("BIM" if bim else "PVAR")
    print("PART","STATUS","INPUT_ROWS","KEPT","REJECTED","KEPT_PCT","SWAP_REF","REVERSE_COMPLEMENT","REASONS",sep="\t")
    total, reasons = Counter(), Counter()
    good = errors = 0
    for src in files:
        try:
            regular(src, not ygb)
            dst = dest/src.name
            result = independent(src,dst,runtime,a.deep) if ygb else generic(src,dst,runtime,bim)
            if result is not None:
                good += 1
                total.update(result[0])
                reasons.update(result[1])
            show(src.stem, "OK" if result else "NO_RECEIPT",result,ygb)
        except ERRORS as exc:
            report("ERROR",src.stem,str(exc))
            show(src.stem,"ERROR",None,ygb)
            errors += 1
    state = "ERROR" if errors else ("COMPLETE" if good == len(files) else "INCOMPLETE")
    show("VERIFIED_ONLY",state,(total,reasons) if good else None,ygb)
    report(mode,state,"verified=%d/%d"%(good,len(files)),"errors=%d"%errors)
    return 1 if errors else (2 if a.final and good < len(files) else 0)


if __name__ == "__main__":
    import sys
    if sys.argv[1:2] == ["lift-qc"]:
        del sys.argv[1]
        try:
            sys.exit(main())
        except ERRORS as exc:
            report("ERROR",str(exc))
            sys.exit(1)
    else:
        if len(sys.argv) < 2 or sys.argv[1] in ("--help", "-h"):
        	print("Usage: gen.py lift-bim BIM OUTPUT_DIR CHAIN FASTA | apoe VCF.GZ OUTPUT | export --output FILE -- PLINK_COMMAND")
        else:
        	operation = sys.argv.pop(1)
        	if operation == "lift-bim":
        		lift_bim()
        	elif operation == "apoe":
        		write_apoe(*sys.argv[1:])
        	elif operation == "export":
        		export_cli()
        	else:
        		raise SystemExit("Unknown genotype operation: " + operation)
