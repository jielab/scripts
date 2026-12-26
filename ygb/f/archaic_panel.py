"""Eight-callset GRCh37 VCF panel and a conservative human-GRCh38 projection."""
from __future__ import annotations
import argparse
import bisect
import collections
from contextlib import ExitStack
import functools
import gzip
import heapq
import itertools
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import sys
import tempfile
from urllib.parse import quote

import pysam
from pysam import bcftools

HERE = Path(__file__).resolve()
ROOT = HERE.parents[2]
sys.path[:0] = [str(ROOT/"0f"), str(ROOT/"ygb/f")]
from submission_io import atomic_json, receipt_lock
from workflow_layout import new_run_dir
from submit_jobs import run as submit_jobs
from project import PAR, part
from archaic_chain import bare, chain_blocks

SAMPLES = ("Altai", "Altai.2013", "Chagyr", "Denisova.2013", "Denisova25", "Denisova3", "Goyet", "Vindija")
ALIASES = {"Chagyr":"Chagyrskaya8", "Goyet":"GoyetQ56-1", "Vindija":"Vindija33.19"}
AUTO = tuple(map(str, range(1, 23)))
ALL = AUTO + ("X", "XY")
FMT = "GT:DP:GQ:FT:SP"
BASE = frozenset("ACGT")
COMP = str.maketrans("ACGT","TGCA")
EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
MISSING = "./.:.:.:.:0"
HEADER = [
    '##FILTER=<ID=DUP_CONFLICT,Description="Incompatible repeated genotypes in one source sample; GT, DP and GQ masked for this sample only">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Source sample depth, with single-sample INFO/DP fallback">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Source genotype quality rounded to whole Phred units">',
    '##FORMAT=<ID=FT,Number=1,Type=String,Description="Source FILTER and genotype FT failures, or PASS or unfiltered">',
    '##FORMAT=<ID=SP,Number=1,Type=Integer,Description="Source record present (1) or absent (0)">',
]
RAW = '##FORMAT=<ID=SRC,Number=1,Type=String,Description="Percent-encoded original GRCh37 rows, separated by encoded newlines within duplicate groups">'


def require(ok, message):
    if not ok:
        raise ValueError(message)


def signature(path):
    path = Path(path)
    require(path.is_file() and not Path(str(path) + ".aria2").exists(), f"Missing or incomplete: {path}")
    st = path.stat()
    require(st.st_size > 0, f"Empty file: {path}")
    return [str(path.resolve()), st.st_size, st.st_mtime_ns]


def ref_contig(fa, chrom):
    names = [s for s in fa.references if bare(s) == chrom]
    require(len(names) == 1, f"Expected one FASTA contig for {chrom}, found {names}")
    return names[0]


def physical(c):
    return "X" if c == "XY" else c


def partition(build, c, pos):
    return ("XY" if part(str(build), pos) != "X" else "X") if c == "X" else c


def chromosomes(value):
    chosen = set()
    for token in value.split(","):
        token = token.strip().upper().removeprefix("CHR")
        if token == "AUTOSOME":
            chosen.update(AUTO)
        elif re.fullmatch(r"[0-9]+-[0-9]+", token):
            a, b = map(int, token.split("-"))
            require(1 <= a <= b <= 22, "Invalid chromosome range")
            chosen.update(map(str, range(a, b+1)))
        else:
            require(token in ALL, "Use --chr autosome,X,XY or a subset")
            chosen.add(token)
    return [c for c in ALL if c in chosen]


def discover(root, key, c):
    # Look only inside known sample directories, never select our own output.
    dirs = [root, root/"avcf"]
    names = list(dict.fromkeys((key, ALIASES.get(key,key))))
    nums = [c, "23"] if c == "X" else [c]
    found = set()
    for folder in dirs:
        for name in names:
            d = folder/name
            if not d.is_dir():
                continue
            for n in nums:
                pattern = re.compile(rf"(?:.*chr_?{n}(?:[._].*)?|(?:.*\.)?{n}(?:\.mod)?)\.vcf\.(?:gz|bgz)$", re.I)
                for p in d.iterdir():
                    if pattern.fullmatch(p.name):
                        found.add(p)
                    elif p.name.endswith(".aria2") and pattern.fullmatch(p.name[:-6]):
                        raise ValueError(f"Unfinished download {p}")
    if not found and key == "Goyet" and c == "X":
        return None
    require(len(found)==1, f"{key} chr{c}: expected one VCF under {root}/{key}, found {sorted(map(str,found))}")
    p = found.pop()
    signature(p)
    return p


def pick_fasta(path, c):
    with pysam.FastaFile(str(path)) as fa:
        key = ref_contig(fa,c)
        return fa.fetch(key).upper()


class ProbeReference:
    """Check a small prefix of each source without reading the full genome."""
    def __init__(self, fa, chrom):
        self.fa = fa
        self.key = ref_contig(fa,chrom)
        self.start = 0
        self.seq = ""

    def __len__(self):
        return self.fa.get_reference_length(self.key)

    def __getitem__(self, span):
        if span.start < self.start or span.stop > self.start + len(self.seq):
            self.start = span.start
            self.seq = self.fa.fetch(self.key,self.start,max(self.start+65536,span.stop)).upper()
        return self.seq[span.start-self.start:span.stop-self.start]


def fasta_paths(path):
    files = [path, Path(str(path)+".fai")]
    if path.suffix in (".bgz",".gz",".bgzf"):
        files.append(Path(str(path)+".gzi"))
    return files


class FastaLengths(dict):
    """Key by canonical chromosome, retain FASTA spelling for VCF/Tabix."""
    def __init__(self):
        super().__init__()
        self.names = {}


def sizes(path):
    result = FastaLengths()
    with open(str(path)+".fai") as fh:
        for line in fh:
            k,n,*_ = line.split()
            c = bare(k)
            if c in AUTO+("X",):
                require(c not in result, f"Ambiguous FASTA alias for {c}")
                result[c] = int(n)
                result.names[c] = k
    return result


def header(build, lengths, raw):
    lines = ["##fileformat=VCFv4.2",f"##reference=GRCh{build}", "##source=GU_archaic_panel",
             "##GU_callsets=Altai.2013_and_Denisova.2013_are_alternative_calls_not_independent_individuals"]
    lines += [f"##contig=<ID={lengths.names[c]},length={lengths[c]}>" for c in AUTO+("X",) if c in lengths]
    lines += HEADER + ([RAW] if raw else [])
    lines += ["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"+"\t".join(SAMPLES)]
    return ("\n".join(lines)+"\n").encode()


def read_head(f, path, c, length):
    meta = []
    for raw in f:
        line = raw.rstrip("\r\n")
        if line.startswith("##"):
            meta.append(line)
            if line.startswith("##contig=<ID="):
                name = re.search(r"ID=([^,>]+)",line)
                n = re.search(r"[,<]length=(\d+)",line,re.I)
                if name and bare(name[1])==c and n and int(n[1]):
                    require(int(n[1]) == length, f"Wrong contig length in {path}")
            continue
        h = line.split("\t")
        require(len(h)==10 and h[0]=="#CHROM" and h[8]=="FORMAT" and h[-1], f"Expected single-sample VCF: {path}")
        return h[9], meta
    raise ValueError(f"No VCF header in {path}")


@functools.lru_cache(256)
def fmt_columns(fmt):
    tags = fmt.split(":")
    require("GT" in tags, "VCF FORMAT has no GT: "+fmt)
    return tuple(tags.index(k) if k in tags else -1 for k in ("GT","DP","GQ","FT"))


@functools.lru_cache(65536)
def recode(gt, old, new):
    if not re.fullmatch(r"(?:\d+|\.)(?:[|/](?:\d+|\.))*", gt):
        raise ValueError("Invalid GT "+repr(gt))
    tokens = re.split(r"([/|])",gt)
    for i in range(0,len(tokens),2):
        if tokens[i] != ".":
            num = int(tokens[i])
            if num >= len(old):
                raise ValueError(f"GT {gt} exceeds allele count {old}")
            tokens[i] = str(new.index(old[num]))
    return "".join(tokens)


@functools.lru_cache(4096)
def parse_alleles(ref, alt):
    alleles = (ref,) if alt=="." else (ref,*alt.split(","))
    require(ref and re.fullmatch("[ACGTN]+",ref) and all(a not in ("",".") for a in alleles)
            and len(alleles)==len(set(alleles)), f"Invalid REF/ALT {ref}/{alt}")
    return alleles


@functools.lru_cache(1024)
def sample_filter(site, ft):
    if ft == ".":
        return site
    failures = list(dict.fromkeys(x for field in (site,ft) for x in field.split(";") if x not in ("",".","PASS")))
    return ";".join(failures) if failures else "PASS"


@functools.lru_cache(4096)
def quality(gq):
    if gq=="." or gq.isdigit():
        return gq
    val=float(gq)
    require(0 <= val < 2**31-1, f"Invalid GQ {gq}")
    return str(int(val+0.5))


@functools.lru_cache(4096)
def ambiguous_ref(ref):
    return bool(re.fullmatch("[ACGTRYSWKMBDHVN]+", ref) and not re.fullmatch("[ACGT]+", ref))


def records(f, path, c, seq, keep, qc):
    prev = 0
    # Read rows directly. Legacy INFO strings such as '.;RM' must not become
    # invalid header tags or change the meaning of another callset's INFO/DP.
    for line in f:
        line = line.rstrip("\r\n")
        row = line.split("\t")
        if len(row)!=10 or bare(row[0])!=c:
            raise ValueError(f"Unexpected chromosome or sample width in {path}: {line[:100]}")
        pos = int(row[1])
        ref = row[3].upper()
        if pos < 1 or pos < prev or seq[pos-1:pos-1+len(ref)]!=ref:
            raise ValueError(f"Unsorted position or GRCh37 REF mismatch at {path} {c}:{pos} REF={ref}")
        prev = pos
        # Keep the coordinate in the merge so other calls at this POS are
        # excluded too, including shorter REF alleles without ambiguity.
        if ambiguous_ref(ref):
            qc["records"] += 1
            qc["ambiguous_ref_rows"] += 1
            yield pos, None, ref, row[4]
            continue
        if "END=" in row[7]:
            end = re.search(r"(?:^|;)END=(\d+)",row[7])
            if end and int(end[1])!=pos+len(ref)-1:
                raise ValueError(f"Unsupported gVCF/SV span at {path} {c}:{pos}")
        alleles = parse_alleles(ref,row[4].upper())
        g,d,q,t = fmt_columns(row[8])
        fields = row[9].split(":")
        gt = fields[g] if g<len(fields) else "."
        dp = fields[d] if 0<=d<len(fields) else "."
        if d < 0 and "DP=" in row[7]:
            match = re.search(r"(?:^|;)DP=(\d+)(?:;|$)",row[7])
            if match: dp = match[1]
        if dp!="." and not dp.isdigit():
            raise ValueError(f"Invalid DP at {path} {c}:{pos}: {dp}")
        gq_raw = fields[q] if 0<=q<len(fields) else "."
        gq = quality(gq_raw)
        ft = sample_filter(row[6],fields[t] if 0<=t<len(fields) else ".")
        suffix = f":{dp}:{gq}:{ft}:1"
        if keep: suffix += ":" + quote(line,safe="")
        qc["records"] += 1
        if gt in ("0","0/0","0|0"): qc["all_ref"] += 1
        if "." in gt: qc["gt_missing"] += 1
        if ft not in ("PASS","."): qc["flagged"] += 1
        yield pos, alleles, gt, suffix, row[2], row[5], gq_raw


# Counts are per sample, then summed across samples. "Group" means a fixed
# (sample, physical chromosome, POS, REF, unordered ALT set).
DUP_FIELDS = ("repeated_sample_sites", "duplicate_groups", "duplicate_rows",
              "collapsed_rows", "gt_agree", "gt_conflicts", "all_missing",
              "different_alt_sites", "different_ref_sites")
DUP_DETAIL = ("PART", "CHROM", "POS", "SAMPLE", "ROW", "REF", "ALT", "GT",
              "FT", "GQ", "QUAL", "DP", "GROUP_SIZE", "ACTION", "GROUP_ALT", "RESULT_GT")


def dup_summary(path, entries):
    """Write chromosome totals and one line per sample, even when all counts are zero."""
    with path.open("w") as out:
        print("PART", "SAMPLE", *DUP_FIELDS, sep="\t", file=out)
        for k, counts in entries:
            for label in ("TOTAL", *SAMPLES):
                q = counts[label]
                require(q["duplicate_groups"] == q["gt_agree"] + q["gt_conflicts"] + q["all_missing"]
                        and q["duplicate_rows"] == q["collapsed_rows"] + q["duplicate_groups"],
                        f"Duplicate QC count mismatch: {k} {label}")
                print(k, label, *(q[x] for x in DUP_FIELDS), sep="\t", file=out)


class DuplicateAudit:
    def __init__(self, part_name, stream=None):
        self.part = part_name
        self.stream = stream
        self.counts = {label: collections.Counter(dict.fromkeys(DUP_FIELDS, 0)) for label in SAMPLES}
        if stream is not None:
            print(*DUP_DETAIL, sep="\t", file=stream)

    def summary(self):
        total = {name: sum(q[name] for q in self.counts.values()) for name in DUP_FIELDS}
        return dict(self.counts, TOTAL=total)


def alt_text(alleles):
    return ",".join(alleles[1:]) or "."


def allele_key(old):
    return old if len(old) <= 2 else (old[0], *sorted(old[1:]))


def rank_number(value):
    if value in ("", "."):
        return float("-inf")
    try:
        n = float(value)
    except ValueError:
        return float("-inf")
    return n if n == n else float("-inf")


def consistent_genotypes(gts):
    """Compare recoded allele indices; do not invent an allele from a partial call."""
    if len(set(gts)) == 1:
        decision = "gt_agree" if re.search(r"\d", gts[0]) else "all_missing"
        return decision, range(len(gts))
    called = []
    for i, gt in enumerate(gts):
        tokens = re.split(r"[/|]", gt)
        obs = tuple(sorted(a for a in tokens if a != "."))
        if obs:
            called.append((i, tokens, obs))
    if not called:
        return "all_missing", list(range(len(gts)))
    if len({len(t) for _, t, _ in called}) != 1:
        return "gt_conflicts", []
    # Compare to a most complete call. Every other observed allele (including
    # its multiplicity) must fit it. All-missing rows cannot veto a valid call.
    template = max((obs for _, _, obs in called), key=len)
    available = collections.Counter(template)
    phased = {}
    for i, tokens, obs in called:
        if collections.Counter(obs) - available:
            return "gt_conflicts", []
        if "|" in gts[i] and "/" not in gts[i]:
            for slot, token in enumerate(tokens):
                if token != "." and phased.setdefault(slot, token) != token:
                    return "gt_conflicts", []
    if collections.Counter(phased.values()) - available:
        return "gt_conflicts", []
    return "gt_agree", [i for i, _, obs in called if len(obs) == len(template)]


def resolve_repeats(idx, rows, keep, audit):
    """Only called for multiple source rows in one sample at one position."""
    name = SAMPLES[idx]
    counts = audit.counts[name]
    counts["repeated_sample_sites"] += 1
    groups = {}
    refs = set()
    for number, row in enumerate(rows, 1):
        refs.add(row[1][0])
        groups.setdefault(allele_key(row[1]), []).append((number, row))
    if len(refs) > 1:
        counts["different_ref_sites"] += 1
    if len(groups) > len(refs):
        counts["different_alt_sites"] += 1

    for group in groups.values():
        n = len(group)
        _, first = group[0]
        base = first[1]  # ALT order before merging samples
        gts = [recode(row[2], row[1], base) for _, row in group]
        metadata = [row[3].split(":", 5) for _, row in group]
        if n == 1:
            selected, decision = 0, "distinct"
        else:
            decision, eligible = consistent_genotypes(gts)
            counts["duplicate_groups"] += 1
            counts["duplicate_rows"] += n
            counts["collapsed_rows"] += n-1
            counts[decision] += 1

            def rank(i):
                dp, ft = metadata[i][1], metadata[i][3]
                row = group[i][1]
                return ({"PASS":2, ".":1}.get(ft, 0), rank_number(row[6]),
                        rank_number(row[5]), rank_number(dp), -i)

            selected = max(eligible, key=rank) if eligible else None
        if selected is None:
            ploidy = max(len(re.split(r"[/|]", x)) for x in gts if re.search(r"\d", x))
            gt = "/".join(["."] * ploidy)
            suffix = ":.:.:DUP_CONFLICT:1"
        else:
            gt = gts[selected]
            suffix = ":".join(metadata[selected][:5])
        if keep:
            # SRC is a single percent-encoded string. Decoding it gives every
            # original record in this group, separated by newlines.
            suffix += ":" + "%0A".join(m[5] for m in metadata)
        ids = dict.fromkeys(x for _, row in group for x in row[4].split(";") if x != ".")
        if audit.stream is not None:
            for i, (number, row) in enumerate(group):
                action = ("KEEP_DISTINCT" if n == 1 else "MASK_CONFLICT" if selected is None
                          else "KEEP" if i == selected else "DROP_DUPLICATE")
                print(audit.part, physical(audit.part), row[0], name, number, row[1][0],
                      alt_text(row[1]), row[2], metadata[i][3], row[6], row[5], metadata[i][1],
                      n, action, alt_text(base), gt, sep="\t", file=audit.stream)
        yield first[0], base, gt, suffix, ";".join(ids) or ".", ".", "."


def combine(group, keep):
    # Group by identical REF span. A one-base observation never establishes
    # a longer haplotype. The source-level resolver already handled repeats.
    cols = [None]*8
    alleles = []
    ids = []
    for idx, (_, old, gt, tail, vid, _, _) in group:
        if cols[idx] is not None:
            raise RuntimeError(f"Internal grouping error for {SAMPLES[idx]} at {group[0][1][0]}")
        cols[idx] = (old, gt, tail)
        for a in old:
            if a not in alleles: alleles.append(a)
        if vid != ".": ids.extend(vid.split(";"))
    alleles=tuple(alleles)
    out = [MISSING+(":." if keep else "")]*8
    for i, item in enumerate(cols):
        if item is not None:
            old,gt,tail=item
            out[i] = recode(gt,old,alleles)+tail
    return (";".join(dict.fromkeys(ids)) or ".", alleles[0], ",".join(alleles[1:]) or ".", *out)


class AmbiguousRefAudit:
    def __init__(self, stream):
        self.stream = stream
        self.counts = dict(sites=0, ambiguous_rows=0, skipped_rows=0)
        if stream is not None:
            print("CHROM", "POS", "SOURCE", "REF", "ALT", "REASON", sep="\t", file=stream)

    def skip(self, chrom, pos, batches):
        self.counts["sites"] += 1
        for i, batch in batches:
            for row in batch:
                self.counts["skipped_rows"] += 1
                if row[1] is None:
                    self.counts["ambiguous_rows"] += 1
                    ref, alt, reason = row[2], row[3], "AMBIGUOUS_REF"
                else:
                    ref, alt, reason = row[1][0], alt_text(row[1]), "SAME_POSITION"
                if self.stream is not None:
                    print(chrom, pos, SAMPLES[i], ref, alt, reason, sep="\t", file=self.stream)


def union(readers, keep, chrom, audits, ambiguous):
    active = {i: row for i,it in readers.items() if (row:=next(it,None)) is not None}
    while active:
        p = min(row[0] for row in active.values())
        batches = []
        skip = False
        for i,row in list(active.items()):
            if row[0] != p:
                continue
            skip |= row[1] is None
            nxt = next(readers[i], None)
            if nxt is not None and nxt[0] == p:
                batch = [row]
                while nxt is not None and nxt[0] == p:
                    skip |= nxt[1] is None
                    batch.append(nxt)
                    nxt = next(readers[i], None)
            else:
                batch = (row,)
            batches.append((i, batch))
            if nxt is None: del active[i]
            else: active[i]=nxt
        k = partition(37, chrom, p)
        if k not in audits:
            continue
        if skip:
            ambiguous[k].skip(chrom, p, batches)
            continue
        groups = {}
        for i, batch in batches:
            rows = batch if len(batch)==1 else resolve_repeats(i, batch, keep, audits[k])
            for row in rows:
                groups.setdefault(row[1][0],[]).append((i,row))
        for group in groups.values():
            if len({i for i,_ in group})==len(group):
                yield p,combine(group,keep)
            else:
                by_alleles = {}
                for i,row in group: by_alleles.setdefault(allele_key(row[1]),[]).append((i,row))
                for sub in by_alleles.values():
                    yield p,combine(sub,keep)


class Writer:
    def __init__(self, stack, path, build, lens, raw):
        self.out=stack.enter_context(pysam.BGZFile(str(path),"wb"))
        self.out.write(header(build,lens,raw))
        self.out.flush()
        self.names=lens.names
        self.fmt=FMT+(":SRC" if raw else "")
        self.n=self.last=0

    def emit(self,c,p,data):
        if p<self.last: raise ValueError(f"Unsorted result {c}:{p}")
        vid,ref,alt,*samples=data
        self.out.write((f"{self.names[c]}\t{p}\t{vid}\t{ref}\t{alt}\t.\t.\t.\t{self.fmt}\t"+"\t".join(samples)+"\n").encode())
        self.last=p
        self.n+=1


def merge37(a, parts, paths, work, probe=False):
    c=physical(parts[0])
    lengths=sizes(a.source_fasta)
    qc, readers, writers = {}, {}, {}
    with ExitStack() as stack:
        if probe:
            seq=ProbeReference(stack.enter_context(pysam.FastaFile(str(a.source_fasta))),c)
        else:
            seq=pick_fasta(a.source_fasta,c)
        for i,(key,path) in enumerate(zip(SAMPLES,paths,strict=True)):
            if path is None:
                qc[key]={"absent":True}
                continue
            f=stack.enter_context(gzip.open(path,"rt",encoding="utf8"))
            sample,meta=read_head(f,path,c,len(seq))
            qc[key]=collections.Counter(records=0,all_ref=0,gt_missing=0,flagged=0)
            qc[key]["sample"]=sample
            qc[key]["path"]=str(path)
            if a.keep_raw and not probe:
                qc[key]["original_header"]=meta
            it=records(f,path,c,seq,a.keep_raw,qc[key])
            if probe:
                rows=list(itertools.islice(it,100))
                readers[i]=iter(rows)
            else:
                readers[i]=it
        audits, ambiguous = {}, {}
        for k in parts:
            log = None
            skipped = None
            if not probe:
                skipped = stack.enter_context(gzip.open(work/f"chr{k}.ambiguous_ref.tsv.gz","wt",compresslevel=1))
                writers[k] = Writer(stack,work/f"chr{k}.vcf.gz",37,lengths,a.keep_raw)
                log = stack.enter_context(gzip.open(work/f"chr{k}.duplicates.tsv.gz","wt",compresslevel=1))
            audits[k] = DuplicateAudit(k, log)
            ambiguous[k] = AmbiguousRefAudit(skipped)
        for p,data in union(readers,a.keep_raw,c,audits,ambiguous):
            k=partition(37,c,p)
            if k in writers: writers[k].emit(c,p,data)
        summaries = {k: audits[k].summary() for k in parts}
        for k, counts in summaries.items():
            if not probe or ambiguous[k].counts["sites"]:
                print("PROBE_AMBIGUOUS_REF" if probe else "AMBIGUOUS_REF", k, ambiguous[k].counts, flush=True)
            if not probe:
                dup_summary(work/f"chr{k}.duplicates.summary.tsv", [(k,counts)])
            if not probe or counts["TOTAL"]["repeated_sample_sites"]:
                print("DUPLICATES" if not probe else "PROBE_DUPLICATES", k, counts["TOTAL"], flush=True)
        for label, q in qc.items():
            if not q.get("absent"):
                require(q["records"]>0, f"Empty source {label} chr{c}")
            if probe:
                print(c,label,q.get("sample","ABSENT"),q.get("path","missing column retained"),sep="\t")
    return dict(sources=qc,rows={k:w.n for k,w in writers.items()},duplicates=summaries,
                ambiguous_ref={k:audit.counts for k,audit in ambiguous.items()})


def ranges(c, k, n):
    if c!="X": return [(0,n)]
    cuts=[0,n]+[p for start,end in PAR["37"] for p in (start-1,end)]
    cuts=sorted(set(x for x in cuts if x<=n))
    return [(l,r) for l,r in zip(cuts,cuts[1:]) if partition(37,c,l+1)==k]


def plan_blocks(blocks, c, k, length):
    # Give each source start exactly one assignment, including unmapped gaps.
    # Read blocks in destination order, buffering only bounded reverse slices.
    accepted=[]
    gaps=[]
    for low,high in ranges(c,k,length):
        start=low
        for x,y,offset,step in blocks:
            if x>=high: break
            if y<=low: continue
            left,right=max(x,low),min(y,high)
            if left>start: gaps.append((start,left))
            start=right
            if step==1:
                accepted.append((offset+left,left,right,offset,step,y))
            else:
                for z in range(left,right,32768):
                    stop=min(z+32768,right)
                    accepted.append((offset-stop+1,z,stop,offset,step,y))
        if start<high: gaps.append((start,high))
    return sorted(accepted),gaps


def get_rows(tab,c,left,right,reverse=False):
    # Tabix returns rows overlapping a region. Filter by POS to avoid counting
    # an indel twice at a block boundary.
    def get():
        for line in tab.fetch(tab.contigs[0],left,right):
            f=line.split("\t")
            i=int(f[1])-1
            if left<=i<right: yield i,f
    return reversed(list(get())) if reverse else get()


def project_call(f, old_seq, new_seq, c, i, j, step, block_end, stats):
    ref,alt=f[3],f[4]
    if old_seq[i:i+len(ref)]!=ref: raise ValueError(f"Wrong source REF in {c}:{i+1}")
    if c=="X" and part("37",i+1)!=part("38",j+1): return "par_changed"
    if len(f)!=9+len(SAMPLES): raise ValueError(f"Wrong column count {c}:{i+1}")
    old=parse_alleles(ref,alt)
    if not all(a in BASE for a in old):
        # No guessed anchors for complex alleles. Keep a forward indel/MNV
        # only when the complete REF span maps exactly within one block.
        if any(not re.fullmatch("[ACGT]+",x) for x in old): return "non_acgt_or_symbolic"
        if step<0 or i+len(ref)>block_end or new_seq[j:j+len(ref)]!=ref: return "complex_span_or_ref"
        if c=="X" and (part("37",i+1)!=part("37",i+len(ref)) or part("38",j+1)!=part("38",j+len(ref))):
            return "complex_par_boundary"
        stats["forward_complex"]+=1
        return (f[2],ref,alt,*f[9:])
    target=new_seq[j]
    if target not in BASE: return "ambiguous_ref38"
    if step<0:
        old=tuple(a.translate(COMP) for a in old)
        stats["reverse_complement"]+=1
    if target==old[0]:
        return (f[2],target,alt if step>0 else ",".join(old[1:]) or ".",*f[9:])
    stats["swap_ref" if target in old else "added_ref"]+=1
    new=(target, *(a for a in old if a!=target))
    samples=[]
    for s in f[9:]:
        gt,sep,tail=s.partition(":")
        samples.append(recode(gt,old,new)+sep+tail)
    return (f[2],target,",".join(new[1:]) or ".",*samples)


def lift38(a, parts, paths, work):
    c=physical(parts[0])
    lengths=sizes(a.ref_fasta)
    old=pick_fasta(a.source_fasta,c)
    new=pick_fasta(a.ref_fasta,c)
    blocks=chain_blocks(a.chain_file,c,len(old),len(new))
    qc=dict(rows={},mapping={})
    for k,path in zip(parts,paths,strict=True):
        counts=collections.Counter(input=0,kept=0)
        rejects=collections.Counter()
        accepted,gaps=plan_blocks(blocks,c,k,len(old))
        with ExitStack() as stack:
            tab=stack.enter_context(pysam.TabixFile(str(path)))
            raw=panel_schema(tab,k,37,len(old))
            out=Writer(stack,work/f"chr{k}.vcf.gz",38,lengths,raw)
            log=stack.enter_context(gzip.open(work/f"chr{k}.rejected.tsv.gz","wt",compresslevel=1))
            log.write("CHROM37\tPOS37\tREF37\tALT37\tREASON\n")
            def reject(f,reason):
                rejects[reason]+=1
                log.write(f"{c}\t{f[1]}\t{f[3]}\t{f[4]}\t{reason}\n")
            if tab.contigs:
                for left,right in gaps:
                    for i,f in get_rows(tab,c,left,right):
                        counts["input"]+=1
                        reject(f,"no_unique_same_chr_block")
                for _,left,right,offset,step,end in accepted:
                    for i,f in get_rows(tab,c,left,right,step<0):
                        counts["input"]+=1
                        require(f[8]==out.fmt,f"Unexpected FORMAT at {c}:{i+1}")
                        j=offset+step*i
                        result=project_call(f,old,new,c,i,j,step,end,counts)
                        if isinstance(result,str):
                            reject(f,result)
                        else:
                            out.emit(c,j+1,result)
                            counts["kept"]+=1
        indexed_n=int(bcftools.index("-n",str(path)).strip())
        require(indexed_n==counts["input"]==out.n+sum(rejects.values()),
                f"chr{k} count mismatch, index {indexed_n}, visited {counts['input']}, kept {out.n}, rejected {sum(rejects.values())}")
        require(out.n or k=="XY",f"No retained variants for chr{k}, inspect chain or source")
        qc["rows"][k]=out.n
        qc["mapping"][k]=dict(counts=counts,rejected=rejects)
    return qc


def panel_schema(tab,k,build,length):
    c=physical(k)
    require([bare(x) for x in tab.contigs]==[c] or (k=="XY" and not tab.contigs), f"Unexpected chr{k} index contigs: {tab.contigs}")
    h=tab.header
    ids=[line.split("ID=",1)[1].split(",",1)[0] for line in h if line.startswith("##contig=<ID=")]
    wanted=[x for x in ids if bare(x)==c]
    require(len(wanted)==1 and (not tab.contigs or tab.contigs[0]==wanted[0]),"Conflicting header/index")
    require(f"##reference=GRCh{build}" in h and f"##contig=<ID={wanted[0]},length={length}>" in h,
            f"Incorrect build or contig length in chr{k}")
    require(tuple(h[-1].split("\t")[9:])==SAMPLES and "##source=GU_archaic_panel" in h,
            f"Expected the eight-column GU panel in chr{k}")
    return RAW in h


def indexed(path, expected, lengths, build, raw):
    pysam.tabix_index(str(path),preset="vcf")
    observed=int(bcftools.index("-n",str(path)).strip())
    require(observed==sum(expected.values()),f"Index count mismatch in {path}: {observed} != {sum(expected.values())}")
    with pysam.TabixFile(str(path)) as tab:
        contigs=[lengths.names[physical(k)] for k,n in expected.items() if n]
        require(list(tab.contigs)==list(dict.fromkeys(contigs)),f"Unexpected contigs in {path}: {tab.contigs}")
        require(tuple(tab.header[-1].split("\t")[9:])==SAMPLES and (RAW in tab.header)==raw,"Wrong output header")
        for k,n in expected.items():
            if not n and k!="XY": raise ValueError(f"No output records for {k}")
        for c in tab.contigs:
            row=next(tab.fetch(c),None)
            require(row is not None and len(row.split("\t"))==17, f"Cannot query {path} {c}")
    with pysam.VariantFile(str(path)) as v:
        require(tuple(v.header.samples)==SAMPLES,"Sample order changed")
        for c in dict.fromkeys(contigs):
            first=next(v.fetch(c))
            require("GT" in first.format and v.header.contigs[c].length==lengths[bare(c)],"Bad VCF header or GT")


def whole(a, work, paths, build, lengths):
    # First check every split receipt, including empty PARs. Reuse compressed
    # autosomal blocks after the flushed header. Only X/PAR must be interleaved.
    counts={}
    dup_parts=[]
    skipped={}
    raw_values=set()
    for k,path in zip(ALL,paths,strict=True):
        receipt=load_receipt(a,build,k)
        require(receipt and successful(receipt) and receipt["outputs"][0]==signature(path),
                f"Stale chr{k} split output. Rerun the chromosome stage.")
        require(receipt["identity"]==identity(a,[k],inputs(a,[k])),f"Source changed for chr{k}")
        counts[k]=receipt["qc"]["rows"][k]
        if build == 37:
            dup_parts.append((k,receipt["qc"]["duplicates"][k]))
            skipped[k]=receipt["qc"]["ambiguous_ref"][k]
        with pysam.TabixFile(str(path)) as tab:
            raw_values.add(panel_schema(tab,k,build,lengths[physical(k)]))
    require(len(raw_values)==1,"Mixed FORMAT schema")
    raw=raw_values.pop()
    out=work/"archaic.vcf.gz"
    with pysam.BGZFile(str(out),"wb") as writer:
        writer.write(header(build,lengths,raw))
    with out.open("r+b") as target:
        target.seek(-len(EOF),2)
        for path in paths[:-2]:
            with pysam.BGZFile(str(path),"rb") as f:
                while True:
                    line=f.readline()
                    require(line.startswith(b"#"), f"Missing header {path}")
                    if line.startswith(b"#CHROM"): break
                virtual=f.tell()
            require((virtual & 65535)==0, f"Header not BGZF-aligned for {path}")
            with path.open("rb") as source:
                start=virtual>>16
                source.seek(-len(EOF),2)
                remaining=source.tell()-start
                require(remaining>0 and source.read()==EOF, f"Truncated BGZF {path}")
                source.seek(start)
                while remaining:
                    chunk=source.read(min(8<<20,remaining))
                    require(chunk,"Short BGZF read")
                    target.write(chunk)
                    remaining-=len(chunk)
        target.truncate()
    with ExitStack() as stack:
        writer=stack.enter_context(pysam.BGZFile(str(out),"ab"))
        inputs_x=[stack.enter_context(pysam.TabixFile(str(x))) for x in paths[-2:]]
        streams=[t.fetch() for t in inputs_x if t.contigs]
        n=0
        for row in heapq.merge(*streams,key=lambda s:int(s.split("\t",2)[1])):
            writer.write((row+"\n").encode())
            n+=1
        require(n==counts["X"]+counts["XY"],"X/XY merge count mismatch")
    indexed(out,counts,lengths,build,raw)
    if build == 37:
        dup_summary(work/"duplicates.summary.tsv", dup_parts)
    result=dict(rows=counts,total=sum(counts.values()))
    if build==37:
        result["ambiguous_ref"]=skipped
        result["ambiguous_ref_total"] = {
            field: sum(v[field] for v in skipped.values())
            for field in ("sites", "ambiguous_rows", "skipped_rows")
        }
    return result


def inputs(a, parts):
    if parts==["whole"]:
        return [a.dir_out/f"chr{k}.vcf.gz" for k in ALL]
    if a.action=="_lift":
        return [a.dir_in/f"chr{k}.vcf.gz" for k in parts]
    return [discover(a.dir_in,key,physical(parts[0])) for key in SAMPLES]


def identity(a,parts,files):
    refs=fasta_paths(a.source_fasta)
    if a.action=="_lift": refs+=fasta_paths(a.ref_fasta)+[a.chain_file]
    indexed_input=(a.action=="_lift" or parts==["whole"])
    data=[]
    for path in files:
        data.append(signature(path) if path else None)
        if indexed_input:
            data.append(signature(str(path)+".tbi"))
    return dict(code=signature(HERE),chain_code=signature(ROOT/"0f/archaic_chain.py"),par=signature(ROOT/"ygb/f/project.py"),
                references=[signature(p) for p in refs],sources=data,
                raw=a.keep_raw if a.action!="_lift" else None,parts=parts)


def receipt_path(a,build,k):
    return a.runtime/"qc"/str(build)/("archaic.json" if k=="whole" else f"chr{k}.json")


def load_receipt(a,build,k):
    p=receipt_path(a,build,k)
    return json.loads(p.read_text()) if p.is_file() else None


def successful(r):
    try:
        return r["status"]=="complete" and all(signature(t[0])==t for t in r["outputs"])
    except (ValueError,KeyError,OSError):
        return False


def names_for(a,build,k):
    name="archaic" if k=="whole" else f"chr{k}"
    folder = a.dir_out.parent if build==37 and k=="whole" and a.dir_out.name=="vcf" else a.dir_out
    vcf=folder/(name+".vcf.gz")
    dest=[vcf,Path(str(vcf)+".tbi")]
    if build==37:
        qc_dir=receipt_path(a,build,k).parent
        if k=="whole":
            dest.append(qc_dir/"duplicates.summary.tsv")
        else:
            dest.extend([qc_dir/f"{name}.duplicates.tsv.gz", qc_dir/f"{name}.duplicates.summary.tsv"])
            dest.append(qc_dir/f"{name}.ambiguous_ref.tsv.gz")
    if build==38 and k!="whole": dest.append(receipt_path(a,build,k).with_name(name+".rejected.tsv.gz"))
    return dest


def reuse(a,build,k,files):
    dest=names_for(a,build,k)
    prev=load_receipt(a,build,k)
    if k!="whole" and any(p and p.resolve()==dest[0].resolve() for p in files):
        raise ValueError(f"Refusing to overwrite input {dest[0]}")
    if any(p.is_symlink() for p in dest):
        raise ValueError(f"Refusing to replace symlink: {dest}")
    require(not Path(str(dest[0])+".csi").exists(),f"Remove conflicting CSI index before publishing {dest[0]}")
    managed=bool(prev and prev.get("outputs") and prev["outputs"][0][0]==str(dest[0]))
    if not managed and any(p.exists() for p in dest) and not a.replace:
        raise ValueError(f"Unmanaged existing output {dest[0]}. Review it or choose another --dir-out.")
    return bool(not a.replace and managed and successful(prev)
                and prev["identity"]==identity(a,[k],files))


def transaction(a,parts):
    full=parts==["whole"]
    build=38 if a.action=="_lift" else 37
    a.dir_out.mkdir(parents=True,exist_ok=True)
    with ExitStack() as stack:
        if build==38 and not full:
            for key in parts:
                stack.enter_context(receipt_lock(a.runtime/"locks"/"37"/key))
        for key in (ALL+("whole",) if full else parts):
            stack.enter_context(receipt_lock(a.runtime/"locks"/str(build)/key))
        if a.frozen:
            require(json.loads(a.frozen.read_text())==identity(a,parts,inputs(a,parts)),
                    "Inputs or code changed after submission. Re-plan this chromosome.")
        todo=[]
        for k in parts:
            files=inputs(a,[k])
            if reuse(a,build,k,files):
                print(f"REUSE GRCh{build} {k}",flush=True)
            else:
                todo.append(k)
        if build == 38:
            from archaic_lift_qc import verify_lift
        if not todo:
            if build == 38:
                verify_lift(a.runtime / "qc", a.dir_out, parts)
            return
        paths=inputs(a,todo)
        before={k:identity(a,[k],inputs(a,[k])) for k in todo}
        stage_root = a.dir_out.parent if build==37 and a.dir_out.name=="vcf" else a.dir_out
        work=Path(stack.enter_context(tempfile.TemporaryDirectory(prefix=".gu-stage-",dir=stage_root)))
        lens=sizes(a.ref_fasta if build==38 else a.source_fasta)
        if full: qc=whole(a,work,paths,build,lens)
        elif build==37: qc=merge37(a,todo,paths,work)
        else: qc=lift38(a,todo,paths,work)
        for k in todo:
            dest=names_for(a,build,k)
            if not full:
                raw=a.keep_raw
                if build==38:
                    with pysam.TabixFile(str(a.dir_in/f"chr{k}.vcf.gz")) as tab: raw=RAW in tab.header
                indexed(work/dest[0].name,{k:qc["rows"][k]},lens,build,raw)
            require(before[k]==identity(a,[k],inputs(a,[k])),f"Source changed during processing: {k}")
        # Stage all artifacts before replacing anything. Retain old hardlinks
        # for rollback if a rename or receipt write fails.
        pending=[]
        backups=[]
        for k in todo:
            for p in names_for(a,build,k):
                p.parent.mkdir(parents=True,exist_ok=True)
                source=work/p.name
                if p.parent not in (a.dir_out,stage_root):
                    tmp=stack.enter_context(tempfile.TemporaryDirectory(dir=p.parent))
                    new=Path(tmp)/p.name
                    shutil.copyfile(source,new)
                    source=new
                pending.append((source,p))
            r=receipt_path(a,build,k)
            r.parent.mkdir(parents=True,exist_ok=True)
            pending.append((None,r))
        for _,p in pending:
            backup=None
            if p.exists():
                tmp=stack.enter_context(tempfile.TemporaryDirectory(dir=stage_root if p.parent==a.dir_out else p.parent))
                backup=Path(tmp)/p.name
                os.link(p,backup)
            backups.append((p,backup))
        try:
            for source,p in pending:
                if source: os.replace(source,p)
            for k in todo:
                artifacts=[signature(p) for p in names_for(a,build,k)]
                per_part = qc
                if build == 37 and not full:
                    per_part = dict(qc, duplicates={k: qc["duplicates"][k]},
                                    ambiguous_ref={k: qc["ambiguous_ref"][k]})
                atomic_json(receipt_path(a,build,k),dict(status="complete",build=build,identity=before[k],
                            outputs=artifacts,qc=per_part,pysam=pysam.__version__))
            if build == 38:
                verify_lift(a.runtime / "qc", a.dir_out, parts)
        except BaseException:
            for p,backup in reversed(backups):
                if backup: os.replace(backup,p)
                else: p.unlink(missing_ok=True)
            raise
        print("DONE",build,",".join(todo),qc["rows"],flush=True)


def schedule(a,groups,full):
    build=38 if a.action=="_lift" else 37
    if not a.plan_only:
        if full:
            dest=names_for(a,build,"whole")
            r=load_receipt(a,build,"whole")
            if any(p.exists() for p in dest) and not a.replace:
                require(r and r.get("outputs") and r["outputs"][0][0]==str(dest[0]),
                        f"Unmanaged whole-panel output {dest[0]}. Review before replacing.")
        # Check all sources before dispatching the first job. No raw index required.
        for parts in groups:
            files=inputs(a,parts)
            identity(a,parts,files)
            if build==38:
                from archaic_lift_qc import receipt as verified_receipt
                lens=sizes(a.source_fasta)
                for k,p in zip(parts,files):
                    # The same receipts are mandatory at publication. Fail before queuing any chromosome.
                    require(verified_receipt(a.runtime/"qc",37,k,a.dir_in) is not None,
                            f"Missing GRCh37 receipt {receipt_path(a,37,k)}. Use the original split --runtime.")
                    with pysam.TabixFile(str(p)) as t: panel_schema(t,k,37,lens[physical(k)])
            else:
                lens=sizes(a.source_fasta)
                c=physical(parts[0])
                for path in files:
                    if path:
                        with gzip.open(path,"rt",encoding="utf8") as f: read_head(f,path,c,lens[c])
            for k in parts: reuse(a,build,k,inputs(a,[k]))
    jobs=new_run_dir(a.runtime/"jobs"/str(build))
    logs=a.runtime/"logs"/str(build)
    logs.mkdir(parents=True,exist_ok=True)
    def script(parts):
        name="whole" if parts==["whole"] else "chr"+physical(parts[0])
        cmd=jobs/(name+".cmd")
        argv=[sys.executable,str(HERE),a.action,"--worker",",".join(parts)]
        if not a.plan_only and parts!=["whole"]:
            frozen=jobs/(name+".inputs.json")
            atomic_json(frozen,identity(a,parts,inputs(a,parts)))
            argv+=["--frozen",str(frozen)]
        for attr in ("dir_in","dir_out","runtime","source_fasta","ref_fasta","chain_file","keep_raw","replace"):
            value=getattr(a,attr)
            argv+=["--"+attr.replace("_","-"),str(value).upper() if isinstance(value,bool) else str(value)]
        cmd.write_text("#!/usr/bin/env bash\n"+
                       f"#BSUB -J gu{build}.{name}\n#BSUB -q {a.queue}\n#BSUB -n 1\n"+
                       f'#BSUB -R "span[hosts=1] rusage[mem={a.memory_gb}GB/host]"\n#BSUB -W {a.walltime}\n'+
                       f'#BSUB -oo "{logs}/{name}.%J.out"\n#BSUB -eo "{logs}/{name}.%J.err"\n'+
                       "set -euo pipefail\nexport PYTHONDONTWRITEBYTECODE=1\n"+
                       "exec "+shlex.join(argv)+"\n")
        return cmd
    cmds=[script(g) for g in groups]
    final=script(["whole"]) if full else None
    print(f"GRCh{build} | {len(cmds)} chromosome jobs + {int(full)} whole-panel job | {jobs}",flush=True)
    if a.plan_only: return
    mode=os.environ["submit"]
    submit_jobs(cmds,mode=mode,jobs=int(os.environ.get("jobs_N",2)),
                wait=os.environ.get("SUBMIT_WAIT")=="TRUE",merge=final,
                journal=jobs/"submitted.jsonl")


def main():
    action=sys.argv[1]
    lift=action=="_lift"
    gen=Path(os.environ.get("GU_REF_ROOT",os.environ["DIR_GEN"]))
    panel37=gen/"archaic/37/vcf"
    base=panel37 if lift else Path(os.environ.get("GU_ARCHAIC37_ROOT",gen/"archaic/37/raw"))
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("action",choices=["run","check","_lift"])
    p.add_argument("--dir-in",type=Path,default=base)
    p.add_argument("--dir-out","--dir-out-archaic",type=Path)
    p.add_argument("--runtime","--dir-runtime",type=Path,default=Path(os.environ["GU_ANALYSIS_BASE"])/"0.split_archaic")
    p.add_argument("--chr","--chromosomes",default="autosome,X,XY")
    p.add_argument("--grch",choices=["38" if lift else "37"])
    p.add_argument("--source-fasta",type=Path,default=os.environ["IMP_FASTA37"])
    p.add_argument("--ref-fasta",type=Path,default=os.environ["IMP_FASTA38"])
    p.add_argument("--chain-file",type=Path,default=Path(os.environ["IMP_CHAIN_DIR"])/"hg19ToHg38.over.chain.gz")
    p.add_argument("--queue",default="38")
    p.add_argument("--memory-gb",type=int,default=8)
    p.add_argument("--walltime",default="120:00")
    p.add_argument("--plan-only",action="store_true")
    p.add_argument("--worker",help=argparse.SUPPRESS)
    p.add_argument("--frozen",type=Path,help=argparse.SUPPRESS)
    for flag,dflt in (("whole","TRUE"),("keep-raw","FALSE"),("replace","FALSE")):
        p.add_argument("--"+flag,choices=["TRUE","FALSE"],type=str.upper,default=dflt)
    a=p.parse_args()
    for key in ("whole","keep_raw","replace"): setattr(a,key,getattr(a,key)=="TRUE")
    if not a.dir_out: a.dir_out=gen/"archaic/38/vcf" if lift else panel37
    for key in ("runtime","dir_in","dir_out","source_fasta","ref_fasta","chain_file"):
        setattr(a,key,getattr(a,key).expanduser().resolve())
    require(not lift or a.dir_in!=a.dir_out,"GRCh38 must use a different output directory")
    require(a.memory_gb>0 and re.fullmatch(r"[A-Za-z0-9._-]+",a.queue) and re.fullmatch(r"\d+:[0-5]\d",a.walltime),
            "Invalid job resources")
    if a.worker:
        parts=a.worker.split(",")
        require(parts==["whole"] or all(k in ALL for k in parts) and len(set(map(physical,parts)))==1,
                "Invalid worker partition")
        transaction(a,parts)
        return
    selected=chromosomes(a.chr)
    groups=[list(v) for _,v in itertools.groupby(selected,key=physical)]
    if action=="check":
        for parts in groups:
            files=inputs(a,parts)
            identity(a,parts,files)
            merge37(a,parts,files,None,probe=True)
        print("CHECK OK. Headers, filenames and first 100 records per available source checked.")
    else:
        schedule(a,groups,a.whole and tuple(selected)==ALL)


if __name__=="__main__":
    try:
        main()
    except (OSError,ValueError,RuntimeError,KeyError,EOFError,IndexError) as err:
        sys.exit(f"ERROR: {err}")
