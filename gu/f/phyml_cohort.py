"""Whole-cohort, locus-specific GU PhyML using phased PGEN hardcalls.

All modern positions, LD and output intervals are in the target assembly.
The archaic VCFs and ancestral INFO/AA panel are queried on their own assembly.
"""
from __future__ import annotations

import argparse
from collections import Counter
from functools import lru_cache
from contextlib import contextmanager
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace

import phyml as gu
from workflow_lock import file_lock
from submission_io import atomic_json



# Per-method tree fits and support reporting.
# Support units and thresholds stay attached to every reported estimate.
MODELS = {
    "phylip": ("PhyML", "HKY85+G4+I", "nonparametric_bootstrap_percent", 70.0, 100),
    "fasttree": ("VeryFastTree", "GTR+CAT20", "SH_like_local_support", 0.95, 1000),
}


def parse_methods(value):
    names = value.split(",")
    if any(name not in MODELS for name in names) or len(set(names)) != len(names):
        raise argparse.ArgumentTypeError("choose phylip, fasttree, or phylip,fasttree (each once)")
    return names


def select_alignment(source, dest, tips, references, limit):
    # The shared metadata follow decreasing copy count, in alignment order.
    selected = gu.choose_tree_haplotypes(tips, limit)
    labels = {h["phy_label"] for h in selected} | references
    dest.unlink(missing_ok=True)
    if len(selected) == len(tips):
        try:
            os.link(source, dest)
        except OSError:
            shutil.copyfile(source, dest)
    else:
        with source.open() as src, dest.open("w") as dst:
            _, sites = next(src).split()
            dst.write(f"{len(labels)} {sites}\n")
            for line in src:
                if line.split(maxsplit=1)[0] in labels:
                    dst.write(line)
    return selected, labels


def checked_tree(path, expected, max_support):
    text = path.read_text().strip()
    if not text.endswith(";"):
        raise ValueError("incomplete Newick tree")
    root = gu.parse_newick(text, validate_lengths=True)
    stack, seen = [root], set()
    while stack:
        node = stack.pop()
        if node.children:
            if node.label and (node.support is None or not 0 <= node.support <= max_support):
                raise ValueError(f"invalid internal support {node.label!r}")
            stack.extend(node.children)
        else:
            if node.label in seen:
                raise ValueError("duplicate tree tip " + node.label)
            seen.add(node.label)
    if seen != expected:
        raise ValueError(f"tree and alignment tip sets differ ({len(expected-seen)} missing, {len(seen-expected)} extra)")
    return root


def fit(method, phy, args, expected):
    folder = phy.parent
    log = folder / "run.log"
    if method == "phylip":
        tree = Path(str(phy) + "_phyml_tree.txt")
        cmd = [sys.executable, str(Path(gu.__file__).resolve()), "run", "--phy", str(phy),
               "--scope", "gwas_risk_core", "--bootstrap", "100", "--timeout", str(args.timeout),
               "--cpus", str(args.cpus), "--mpi-fallback", "serial"]
        with log.open("w") as output:
            for step in (cmd, cmd + ["--verify-only"]):
                proc = subprocess.run(step, stdout=output, stderr=subprocess.STDOUT)
                if proc.returncode:
                    raise RuntimeError(f"PhyML exit {proc.returncode}; see {log}")
        return tree, checked_tree(tree, expected, 100)

    binary = shutil.which("VeryFastTree")
    if not binary:
        raise FileNotFoundError("VeryFastTree is unavailable; run ./install.sh phyml")
    tree = folder/"tree.nwk"
    tree.unlink(missing_ok=True)
    pending = folder/"tree.pending"
    seed = os.environ.get("PHYML_TREE_SEED", "1253")
    cmd = [binary, "-nt", "-gtr", "-cat", "20", "-boot", "1000", "-seed", seed,
           "-threads", str(args.vft_threads), "-threads-mode", "1", str(phy)]
    (folder/"command.json").write_text(json.dumps(cmd, indent=2) + "\n")
    try:
        with pending.open("w") as output, log.open("w") as errors:
            proc = subprocess.run(cmd, stdout=output, stderr=errors, stdin=subprocess.DEVNULL,
                                  timeout=args.timeout or None)
        if proc.returncode:
            raise RuntimeError(f"VeryFastTree exit {proc.returncode}; see {log}")
        root = checked_tree(pending, expected, 1)
        pending.replace(tree)
        return tree, root
    finally:
        pending.unlink(missing_ok=True)


def split_results(root, modern, role_tips, refs, threshold):
    result = {}
    for role, tips in role_tips.items():
        match = gu.risk_clade(root, tips, modern, refs, include_tips=False)
        support = match["bootstrap"] if match else None
        result.update({
            role+"_split": int(match is not None),
            role+"_support": support,
            role+"_pass": int(support >= threshold) if support is not None else (0 if match is None else None),
        })
    return result


def compare(args, out, fit_trees):
    folder = args.out / "loci"
    base = gu.read(args.out/"final/gwas_loci.tsv")[0]
    ready = base["status"] == "sequence_prepared"
    tips, refs = [], set()
    if ready:
        for row in gu.read(folder/"haplotypes.phy.meta.tsv"):
            if row["role"] in ("risk", "nonrisk"):
                tips.append(dict(phy_label=row["phy_label"], role=row["role"], n=int(row["n_copies"])))
            else:
                refs.add(row["phy_label"])
        if refs != set(gu.REFS) | {"Ancestral"}:
            raise ValueError("shared alignment is missing a reference")
    fields = ("locus_id", "index_snp", "chr", "lead_pos", "source_build", "source_pos", "genome_build",
              "dataset_id", "effect_allele", "risk_allele", "beta_j", "p_j", "ld_population",
              "risk_frequency_LD", "n_LD_individuals", "core_start", "core_end", "core_kb", "n_ld_sites",
              "n_sites", "n_ancestral_sites", "n_panel", "n_panel_copies", "n_lead_called_copies",
              "lead_phased_hets", "lead_masked_unphased_hets", "window_phased_hets",
              "window_masked_unphased_hets", "n_recurrent_copies", "n_singleton_copies", "n_recurrent_haplotypes")
    common = {key:base.get(key, "") for key in fields}
    summaries, failed = [], False
    # Finish the scalable tree before spending the allocation on PhyML bootstraps.
    for method in sorted(args.method, key=lambda name: name == "phylip"):
        engine, model, support, threshold, resamples = MODELS[method]
        dest = out/"methods"/method
        dest.mkdir(parents=True, exist_ok=True)
        phy = dest/"haplotypes.phy"
        record = dict(common, locus_dir=str(Path("phyml")/out.name), method=method, engine=engine, model=model, support_type=support,
                      support_threshold=threshold, support_resamples=resamples, tree_scope="",
                      status="skipped", reason=base["reason"], tree_file="", alignment_sha256="",
                      n_tree_haplotypes=None, n_included_tree_copies=None)
        role_fields = {f"{role}_{kind}":None for role in ("risk","nonrisk") for kind in ("split","support","pass")}
        root = None
        limit = args.max_modern_tips
        if limit is None:
            limit = 3994 if method == "phylip" else 0
        record["max_modern_tips"] = limit
        try:
            if ready:
                selected, labels = select_alignment(folder/"haplotypes.phy", phy, tips, refs, limit)
                role_tips = {role:{h["phy_label"] for h in selected if h["role"] == role} for role in ("risk","nonrisk")}
                modern = labels - refs
                record.update(n_tree_haplotypes=len(selected), alignment_sha256=gu.phyml_run_digest(phy),
                              n_included_tree_copies=sum(h["n"] for h in selected),
                              tree_scope="all_recurrent" if len(selected) == len(tips) else "frequency_screened")
                for role in role_tips:
                    total = sum(h["n"] for h in tips if h["role"] == role)
                    included = sum(h["n"] for h in selected if h["role"] == role)
                    record[f"{role}_copy_fraction"] = included/total if total else None
                if not all(role_tips.values()):
                    record.update(reason="insufficient_screened_allele_groups")
                elif not fit_trees:
                    record.update(status="prepared", reason="tree_not_requested")
                else:
                    print(f"[GU tree] {base['locus_id']} {engine}: {len(modern)} modern + {len(refs)} reference tips", flush=True)
                    tree, root = fit(method, phy, args, labels)
                    record.update(status="complete", reason="", tree_file=str(tree.relative_to(out)))
            else:
                record["reason"] = base["status"]
        except (OSError, RuntimeError, ValueError, subprocess.TimeoutExpired) as exc:
            record.update(status="failed", reason=str(exc))
            failed = True
            print(f"[GU tree] {base['locus_id']} {engine}: {exc}", file=sys.stderr, flush=True)
        rows = []
        for lineage, archaics in gu.LINEAGE_REFS.items():
            row = dict(record, lineage=lineage, **role_fields)
            if root is not None:
                row.update(split_results(root, modern, role_tips, archaics, threshold))
            for role in ("risk", "nonrisk"):
                row[f"all_recurrent_{role}_pass"] = row[f"{role}_pass"] if row["tree_scope"] == "all_recurrent" else None
            rows.append(row)
        gu.write(dest/"results.tsv", rows)
        summaries.extend(rows)
    summaries.sort(key=lambda row: args.method.index(row["method"]))
    gu.write(out/"final/gwas_loci.tsv", summaries)
    return int(failed)


@lru_cache(maxsize=128)
def merged_panel(root, build, chrom, is_par):
    """The eight-callset GU panel has one physical X contig in two files."""
    if build != "38":
        return None
    part = "XY" if chrom == "X" and is_par else chrom
    path = root / f"chr{part}.vcf.gz"
    if not path.exists() and not Path(str(path)+".aria2").exists():
        return None
    if (not path.is_file() or Path(str(path)+".aria2").exists() or
            sum(Path(str(path)+ext).is_file() for ext in (".tbi",".csi")) != 1):
        raise ValueError(f"Incomplete or unindexed GU panel: {path}")
    with gzip.open(path,"rt") as f:
        meta = set()
        for line in f:
            if not line.startswith("##"):
                break
            meta.add(line.rstrip())
        else:
            raise ValueError(f"Missing GU header: {path}")
    columns = line.rstrip().split("\t")
    expected = "Altai Altai.2013 Chagyr Denisova.2013 Denisova25 Denisova3 Goyet Vindija".split()
    if ("##reference=GRCh38" not in meta or "##source=GU_archaic_panel" not in meta or
            columns[0] != "#CHROM" or columns[9:] != expected or
            not all(any(t.startswith(f"##FORMAT=<ID={key},") for t in meta) for key in ("GT","FT","SP"))):
        raise ValueError(f"Expected a GRCh38 GU eight-callset VCF with GT, FT and SP: {path}")
    return path


def data_path(value):
    path = Path(value).expanduser()
    if not path.is_absolute() and path.parts[:1] == ("data",):
        path = Path(os.environ["GU_DATA_ROOT"]).joinpath(*path.parts[1:])
    return path.resolve()


def lift_entries(entries, source, dest, work):
    """BED6, same chromosome, unique placement, full length, explicit strand."""
    if source == dest:
        return {key: (pos, "+") for key, chrom, pos, length in entries}
    chain = (os.environ["GU_COJO_CHAIN"] if source == "38" else
             os.environ.get("GU_CHAIN_37_TO_38", str(Path(os.environ["GU_FILES_ROOT"]) / "liftOver/hg19ToHg38.over.chain.gz")))
    bed = work / "source.bed"
    with bed.open("w") as stream:
        for key, chrom, pos, length in entries:
            stream.write(f"chr{chrom}\t{pos-1}\t{pos-1+length}\t{key}\t0\t+\n")
    binary = os.environ.get("GU_LIFTOVER", "liftOver")
    if not os.access(binary, os.X_OK):
        binary = shutil.which("liftOver", path=str(Path(os.environ["GU_ENV_PREFIX"])/"bin")+os.pathsep+os.environ["PATH"]) or binary
    hits = gu.lift(binary, chain, bed, work / "mapped.bed", work / "unmapped.bed")
    result = {}
    for key, chrom, pos, length in entries:
        found = hits[str(key)]
        if len(found) == 1:
            c, start, end, _, _, strand = found[0][:6]
            if c == "chr" + chrom and int(end)-int(start) == length and strand in ("+", "-"):
                result[key] = int(start)+1, strand
    return result


def windows(rows, source, target, flank, work, audit):
    hits = lift_entries([(r["input_row"], r["chr"], r["lead_pos"], max(1, len(r["ref"]))) for r in rows],
                        source, target, work)
    result = []
    for original in rows:
        row = dict(original)
        hit = hits.get(row["input_row"])
        if hit is None:
            audit.append(dict(input_row=row["input_row"], index_snp=row["index_snp"], status="skipped",
                              reason="lead_mapping_absent_ambiguous_or_changes_span"))
            continue
        pos, strand = hit
        chrom = row["chr"]
        if strand == "-":
            for key in ("ref", "alt", "effect_allele"):
                row[key] = gu.complement(row[key])
        low, high = 0, gu.CHROM_LENGTHS[target][chrom]
        x_mode = "diploid"
        if chrom == "X":
            nonpar = gu._common.x_nonpar_intervals(target)
            edges = sorted({z for ends in nonpar for z in ends} | {0, high})
            low, high = next((l, h) for l, h in zip(edges, edges[1:]) if l < pos <= h)
            x_mode = "male" if (low, high) in nonpar else ("PAR1" if low == nonpar[0][1] else "PAR2")
        row.update(lead_pos=pos, strand=strand, target_build=target, search_start=max(low, pos-1-flank),
                   search_end=min(high, pos+flank), x_mode=x_mode)
        result.append(row)
    return result


@contextmanager
def byte_lines(command):
    with tempfile.TemporaryFile() as err:
        proc = subprocess.Popen(list(map(str, command)), stdout=subprocess.PIPE, stderr=err)
        try:
            yield proc.stdout
            if proc.wait():
                err.seek(0)
                raise RuntimeError(f"{command[0]} exited {proc.returncode}: {err.read().decode(errors='replace')}")
        finally:
            proc.stdout.close()
            if proc.poll() is None:
                proc.terminate()
            proc.wait()


def target_records(vcf, region):
    with byte_lines(["tabix", vcf, region]) as lines:
        for line in lines:
            fields = line.rstrip(b"\r\n").split(b"\t", 9)
            if len(fields) != 10 or fields[8] != b"GT":
                raise ValueError("Expected the GT-only PLINK2 regional VCF export")
            yield int(fields[1]), fields[2].decode(), fields[3].decode(), fields[4].decode(), fields[9]


def allele_codes(data, n, haploid):
    """Decode one biallelic VCF GT row. 0=REF, 1=ALT, 2=unknown."""
    import numpy as np
    raw = np.frombuffer(data + b"\t", dtype=np.uint8)
    if haploid:
        ends = np.flatnonzero(raw == 9)
        starts = np.r_[0, ends[:-1] + 1]
        if len(ends) != n or np.any(ends-starts != 1):
            raise ValueError("Expected one haploid GT for each selected male on non-PAR X")
        gt = raw[starts]
        if np.any(~np.isin(gt, [46, 48, 49])):
            raise ValueError("Invalid biallelic haploid GT")
        codes = np.full(2*n, 2, dtype=np.uint8)
        codes[::2] = np.where(gt == 46, 2, gt-48)
        return codes, 0, 0
    if raw.size == 4*n and np.all(raw[3::4] == 9):
        left, sep, right = raw[::4], raw[1::4], raw[2::4]
    else:
        ends = np.flatnonzero(raw == 9)
        starts = np.r_[0, ends[:-1] + 1]
        if ends.size != n:
            raise ValueError("GT count differs from sample header")
        widths = ends - starts
        if np.any(~((widths == 3) | ((widths == 1) & (raw[starts] == 46)))):
            raise ValueError("Unexpected ploidy in diploid GT export")
        left = raw[starts]
        sep = np.where(widths == 3, raw[np.minimum(starts+1, raw.size-1)], 47)
        right = raw[ends-1]
    valid = ((left == 48) | (left == 49)) & ((right == 48) | (right == 49))
    if np.any((sep != 47) & (sep != 124)):
        raise ValueError("Invalid genotype delimiter")
    het = valid & (left != right)
    unphased = het & (sep == 47)
    use = valid & ~unphased
    codes = np.empty(2*n, dtype=np.uint8)
    codes[::2] = np.where(use, left-48, 2)
    codes[1::2] = np.where(use, right-48, 2)
    return codes, int(np.count_nonzero(het & ~unphased)), int(np.count_nonzero(unphased))


def marker_ld(risk, variant):
    import numpy as np
    use = (risk < 2) & (variant < 2)
    n = int(use.sum())
    x, y = (risk == 1) & use, (variant == 1) & use
    nx, ny, both = int(x.sum()), int(y.sum()), int((x & y).sum())
    den = nx * (n-nx) * ny * (n-ny)
    cov = n*both - nx*ny
    return (cov*cov/den if n >= 4 and den else None), n, cov


def partition(codes, risk):
    """Exact iterative grouping of 16-site words, retaining a representative per group."""
    import numpy as np
    indices = np.flatnonzero(risk < 2)
    ranks = np.zeros(len(indices), dtype=np.uint32)
    word = np.zeros(len(indices), dtype=np.uint64)
    packed = []
    for j, (site, alleles) in enumerate(codes, 1):
        values = alleles[indices]
        word <<= 2
        word |= values
        # Keep 4 copies per byte for exact sequence recovery from representatives.
        padded = np.pad(values, (0, (-len(values)) % 4), constant_values=2).reshape(-1, 4)
        packed.append((site, (padded[:, 0] | padded[:, 1]<<2 | padded[:, 2]<<4 | padded[:, 3]<<6)))
        if j % 16 == 0:
            _, inverse = np.unique((ranks.astype(np.uint64)<<32) | word, return_inverse=True)
            ranks = inverse.astype(np.uint32)
            word.fill(0)
    if len(packed) % 16:
        _, ranks = np.unique((ranks.astype(np.uint64)<<32) | word, return_inverse=True)
    if not indices.size:
        return [], 0
    order = np.argsort(ranks, kind="stable")
    counts = np.bincount(ranks.astype(np.intp))
    starts = np.cumsum(counts) - counts
    recurrent = np.flatnonzero(counts >= 2)
    reps = order[starts[recurrent]]
    result = []
    for offset in range(0, len(reps), 1024):
        selection = reps[offset:offset+1024]
        matrix = np.empty((len(selection), len(packed)), dtype=np.uint8)
        for j, (site, data) in enumerate(packed):
            value = (data[selection//4] >> ((selection%4)*2)) & 3
            matrix[:, j] = np.frombuffer((site["ref"]+site["alt"]+"N").encode(), dtype=np.uint8)[value]
        for k, seq in enumerate(matrix):
            g = recurrent[offset+k]
            ix = indices[order[starts[g]:starts[g]+counts[g]]]
            n = len(ix)
            risks = int(np.count_nonzero(risk[ix] == 1))
            result.append(dict(seq=seq.tobytes().decode(), indices=ix, n=n,
                               role="risk" if risks == n else "nonrisk" if risks == 0 else "mixed"))
    result.sort(key=lambda h: (-h["n"], h["seq"]))
    for k, h in enumerate(result, 1):
        h["hap_id"] = f"H{k:05d}"
    return result, int(np.count_nonzero(counts == 1))


def plink_call(cmd, base):
    proc = subprocess.run(list(map(str, cmd)), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if proc.returncode:
        if "No variants remaining" in proc.stdout or "No variants in" in proc.stdout:
            raise gu.SkipLocus("no target variants in the requested window", "lead_absent_or_ambiguous")
        raise RuntimeError(f"PLINK2 failed for {base}:\n{proc.stdout[-4000:]}")


def sorted_window(base, pvar, chrom, row, flags, budget, work):
    """Use physical variant rows even for duplicated rsIDs, indels and POS=-1."""
    from ygb_prepare import read_pvar
    indexed = work/"source.indexed.pvar"
    names = {}
    for record in read_pvar(pvar, indexed, plink_layout=True):
        if record.chrom == chrom and row["search_start"] < record.pos <= row["search_end"]:
            names[f"gu_row_{record.ordinal}"] = record.id
    if not names:
        raise gu.SkipLocus("no mapped target variants in the requested window", "lead_absent_or_ambiguous")
    ids = work/"window.ids"
    ids.write_text("".join(label + "\n" for label in names))
    subset = work/"window"
    plink_call(["plink2", "--pgen", base+".pgen", "--pvar", indexed, "--psam", base+".psam",
                "--chr", chrom, "--extract", ids, *flags, *budget,
                "--make-pgen", "--sort-vars", "--out", subset], base)
    # Restore original IDs AFTER PLINK has permuted PGEN and PVAR together.
    # Only the private regional metadata are rewritten; duplicate IDs are legitimate.
    variant_file = subset.with_suffix(".pvar")
    restored = work/"restored.pvar"
    with variant_file.open() as src, restored.open("w") as dst:
        for line in src:
            if line.startswith("#"):
                dst.write(line)
            else:
                fields = line.rstrip("\r\n").split("\t")
                fields[2] = names.pop(fields[2])
                dst.write("\t".join(fields)+"\n")
    if names:
        raise ValueError(f"PLINK omitted {len(names)} selected variant rows from {base}")
    restored.replace(variant_file)
    return subset


def region_export(args, row, work):
    base = str(args.prefix) + row["chr"]
    chrom = row["chr"]
    flags = []
    if row["x_mode"] == "male":
        if Path(base + ".male.pgen").is_file():
            base += ".male"
        flags += ["--keep-males"]
    elif row["x_mode"].startswith("PAR") and Path(str(args.prefix) + "XY.pgen").is_file():
        base, chrom = str(args.prefix) + "XY", row["x_mode"]
    pfile = ["--pfile", base]
    pvar = Path(base + ".pvar")
    if not pvar.is_file():
        pvar = Path(base + ".pvar.zst")
        if not pvar.is_file():
            raise FileNotFoundError(base + ".pvar[.zst]")
        pfile.append("vzs")
    if args.keep:
        flags += ["--keep", str(args.keep)]
    out = work / "modern"
    budget = ["--threads", str(args.prep_threads), "--memory", str(max(640, args.memory_gb*1024//2))]
    export = [*budget, "--export", "vcf", "bgz", "id-paste=iid", "--out", str(out)]
    try:
        plink_call(["plink2", *pfile, "--chr", chrom, "--from-bp", row["search_start"]+1,
                    "--to-bp", row["search_end"], *flags, *export], base)
    except RuntimeError as exc:
        if not re.search(r"(?:requires? a sorted \.pvar|split chromosome|appears in multiple blocks)", str(exc), re.I):
            raise
        print(f"[GU PGEN] {row['index_snp']}: selecting by original PVAR row; sorting regional PGEN only", flush=True)
        with tempfile.TemporaryDirectory(prefix="extract-", dir=work) as tmp:
            subset = sorted_window(base, pvar, chrom, row, flags, budget, Path(tmp))
            plink_call(["plink2", "--pfile", subset, *export], base)
    vcf = out.with_suffix(".vcf.gz")
    subprocess.run(["tabix", "-f", "-p", "vcf", vcf], check=True)
    return vcf, base


class Cohort:
    def __init__(self, args, work):
        self.args = args
        self.work = work
        self.target_build = args.grch_target
        self.provenance = dict(target_build=args.grch_target, archaic_build=args.grch_archaic,
            loci_build=args.grch_loci, max_modern_tips=args.max_modern_tips, max_site_missing=args.max_site_missing, pgen_prefix=str(args.prefix), cohort_keep=str(args.keep or "all"),
            coordinate_system="target assembly; BED0 intervals; SNP positions 1-based",
            genotype_source="existing PGEN hardcalls; original imputation INFO not verified",
            missing_policy="partial GT and unphased heterozygotes masked; missing bases remain N")

    def modern(self, row, ident, tables):
        import numpy as np
        self.vcf, base = region_export(self.args, row, self.work)
        self.provenance["pgen_chromosome"] = base
        self.haploid = row["x_mode"] == "male"
        other_build = "37" if self.target_build == "38" else "38"
        assembly_status = "user_declared"
        with gzip.open(self.vcf, "rt") as stream:
            for header in stream:
                if header.startswith("#CHROM"):
                    break
                match = re.match(r"##contig=<ID=(?:chr)?([^,>]+),length=(\d+)", header, re.I)
                if match and match[1] == row["chr"]:
                    length = int(match[2])
                    if length == gu.CHROM_LENGTHS[other_build][row["chr"]]:
                        raise ValueError(f"{base} declares a GRCh{other_build} contig, expected GRCh{self.target_build}")
                    if length == gu.CHROM_LENGTHS[self.target_build][row["chr"]]:
                        assembly_status = "contig_length_matches"
            else:
                raise ValueError("Regional VCF lacks #CHROM header")
        self.provenance["target_build_check"] = assembly_status
        samples = header.rstrip("\r\n").split("\t")[9:]
        if not samples or len(set(samples)) != len(samples):
            raise ValueError("Expected unique IID labels in PLINK2 export")
        self.n = n = len(samples)
        self.contig = subprocess.check_output(["tabix", "-l", self.vcf], text=True).strip()
        if not self.contig:
            raise gu.SkipLocus("empty target window", "lead_absent_or_ambiguous")
        if self.contig not in {row["chr"], "chr"+row["chr"], row["x_mode"] if row["chr"]=="X" else row["chr"], "23" if row["chr"]=="X" else row["chr"]}:
            raise ValueError(f"Unexpected regional VCF contig {self.contig}")
        ident.update(ld_population="YGB selected cohort", n_LD_individuals=n, n_panel=n,
                     n_panel_copies=n*(1 if self.haploid else 2), n_EUR_individuals=None)
        meta, ld_copies = None, slice(None)
        if getattr(self.args, "target", "ygb") == "1kg":
            meta = {r["sample"]:r for r in gu.read(Path(self.args.sample_panel))}
            absent = next((sample for sample in samples if sample not in meta), None)
            if absent is not None:
                raise ValueError(f"Missing 1KG sample {absent} in --sample-panel")
            eur = np.array([meta[s].get("super_pop") == "EUR" or meta[s].get("pop") in
                {"CEU", "GBR", "FIN", "IBS", "TSI"} for s in samples])
            if not eur.any():
                raise ValueError("1KG LD requires EUR samples in --sample-panel")
            ld_copies = np.repeat(eur, 2)
            ident.update(ld_population="1KG EUR", n_LD_individuals=int(eur.sum()), n_EUR_individuals=int(eur.sum()))
        pos = row["lead_pos"]
        records = target_records(self.vcf, f"{self.contig}:{pos}-{pos}")
        found = [(vid, ref, alt, gt) for bp, vid, ref, alt, gt in records if bp == pos and "," not in alt
                 and ({ref, alt} == {row["ref"], row["alt"]} if row["ref"] else row["index_snp"] in vid.split(";"))]
        if len(found) != 1:
            raise gu.SkipLocus("exact lead absent or ambiguous in target PGEN", "lead_absent_or_ambiguous")
        vid, ref, alt, gt = found[0]
        risk_base = gu.risk_from_effect(ref, alt, row["effect_allele"], row["beta_j"])
        risk, lead_phased, lead_unphased = allele_codes(gt, n, self.haploid)
        if risk_base == ref:
            risk = np.where(risk < 2, 1-risk, 2).astype(np.uint8)
        nr, nc = int((risk == 1).sum()), int((risk < 2).sum())
        lead = dict(pos=pos, ref=ref, alt=alt, copies=risk, risk_allele=risk_base)
        ident.update(risk_allele=risk_base, n_risk_copies=nr, n_lead_called_copies=nc,
            n_lead_called=int(np.count_nonzero((risk[::2]<2) | (risk[1::2]<2))),
            risk_frequency_LD=nr/nc if nc else None, risk_frequency_EUR=None,
            target_variant=f"{row['chr']}:{pos}:{ref}:{alt}",
            lead_allele_order="swapped" if row["ref"] and ref != row["ref"] else "matched")
        ld_risk = risk[ld_copies]
        if meta is not None:
            called_ld = int((ld_risk < 2).sum())
            freq = int((ld_risk == 1).sum()) / called_ld if called_ld else None
            ident.update(risk_frequency_LD=freq, risk_frequency_EUR=freq)
        required_calls = (1 - self.args.max_site_missing) * ident["n_panel_copies"]
        ident.update(lead_phased_hets=lead_phased, lead_masked_unphased_hets=lead_unphased)
        if nc < required_calls:
            status = "unphased_target_lead" if lead_unphased and not lead_phased else "lead_low_call_rate"
            raise gu.SkipLocus(f"lead has {nc} usable copies among {ident['n_panel_copies']}", status)
        sites, ld, qc, seen = [], [], [], Counter()
        tables["modern_site_qc.tsv"] = qc
        phased = unphased = 0
        for bp, vid, ref, alt, gt in target_records(self.vcf, f"{self.contig}:{row['search_start']+1}-{row['search_end']}"):
            seen[bp] += 1
            q = dict(pos=bp, ref=ref, alt=alt, modern_status="non_biallelic_SNP", retained_modern=0)
            qc.append(q)
            if ref not in gu.BASES or alt not in gu.BASES or ref == alt:
                continue
            codes, ph, un = allele_codes(gt, n, self.haploid)
            phased += ph
            unphased += un
            n0, n1 = int((codes==0).sum()), int((codes==1).sum())
            q.update(modern_called_copies=n0+n1, phased_hets=ph, masked_unphased_hets=un)
            if n0+n1 < required_calls:
                q["modern_status"] = "low_phased_call_rate"
                continue
            if min(n0, n1) < 2:
                q["modern_status"] = "MAC_below_threshold"
                continue
            q.update(modern_status="retained", retained_modern=1)
            r2, called, cov = marker_ld(ld_risk, codes[ld_copies])
            sites.append(dict(pos=bp, vid=vid, ref=ref, alt=alt, ancestral="N"))
            ld.append(dict(pos=bp, id=vid, ref=ref, alt=alt, ld_r2=r2, n_LD_copies=called,
                risk_linked_allele=(alt if cov>0 else ref) if r2 is not None else "",
                core_marker=int(r2 is not None and r2>0.98)))
        ident.update(window_phased_hets=phased, window_masked_unphased_hets=unphased)
        for q in qc:
            if seen[q["pos"]] > 1:
                q.update(modern_status="duplicate_position", retained_modern=0)
        ld = [r for r in ld if seen[r["pos"]] == 1]
        if unphased and not phased and not self.haploid:
            raise gu.SkipLocus("no phased heterozygotes in regional PGEN hardcalls", "unphased_target_window", dict(ld=ld))
        high = [r["pos"] for r in ld if r["core_marker"]]
        if len(high) < 2:
            raise gu.SkipLocus("fewer than two SNPs with LD-panel r² > 0.98",
                               "insufficient_high_LD_markers", dict(ld=ld))
        lo, hi = min(pos, min(high))-1, max(pos+len(lead["ref"])-1, max(high))
        core = [s for s in sites if lo < s["pos"] <= hi and seen[s["pos"]]==1]
        return samples, meta, lead, core, ld, lo, hi

    def haplotypes(self, sites, risk):
        wanted = {s["pos"]: s for s in sites}
        def gen():
            if not wanted:
                return
            count = 0
            for bp, _, ref, alt, gt in target_records(self.vcf, f"{self.contig}:{min(wanted)}-{max(wanted)}"):
                site = wanted.get(bp)
                if site is not None:
                    if (ref, alt) != (site["ref"], site["alt"]):
                        raise ValueError("Regional VCF changed during inference")
                    yield site, allele_codes(gt, self.n, self.haploid)[0]
                    count += 1
            if count != len(sites):
                raise ValueError("Missing regional genotypes in alignment pass")
        return partition(gen(), risk)

    def references(self, core, chrom, calls, audits, ident, tables):
        src, dest = self.target_build, self.args.grch_archaic
        hits = lift_entries([(s["pos"], chrom, s["pos"], 1) for s in core], src, dest, self.work)
        counts = Counter(bp for bp, strand in hits.values())
        by_pos = {s["pos"]: s for s in core}
        projection = []
        for site in core:
            p = site["pos"]
            bp, strand = hits.get(p, (None, ""))
            status = "unique" if bp and counts[bp] == 1 else "target_collision" if bp else "unmapped_or_ambiguous"
            projection.append(dict(chr=chrom, target_build=src, target_pos=p, archaic_build=dest,
                                   archaic_pos=bp, strand=strand, status=status))
        tables["coordinate_map.tsv"] = projection
        reverse = {bp: (p, strand) for p, (bp, strand) in hits.items() if counts[bp] == 1}
        anc_dir = Path(os.environ.get("PHYML_ANCESTRAL_VCF_DIR", str(Path(os.environ["GU_REF_ROOT"]) / "1kg" / dest / "vcf")))
        panel = merged_panel(self.args.archaic_root, dest, chrom, self.args.x_par_diploid)
        if panel:
            ident["archaic_panel"] = str(panel)
            ident["archaic_policy"] = "select one sample by name, SP=1, FT PASS or unfiltered (.), homozygous or haploid SNV only"
        for label in (*gu.REFS, "Ancestral"):
            aa = label == "Ancestral"
            vcf = gu.vcf_path(anc_dir, chrom) if aa else (panel or gu.archaic_vcf(self.args.archaic_root, label, chrom))
            contig = gu.vcf_contig(vcf, chrom)
            lengths = gu.contigs(vcf)
            if lengths[contig] and lengths[contig] != gu.CHROM_LENGTHS[dest][chrom]:
                raise ValueError(f"Contig length in {vcf} disagrees with GRCh{dest}")
            if aa:
                ident["ancestral_source"] = f"{vcf}; GRCh{dest} INFO/AA, allele pair checked, strand corrected"
            else:
                calls[label] = {}
                audits[label].update({q["target_pos"]: ("record_absent" if q["status"]=="unique" else q["status"]) for q in projection})
            if not reverse:
                continue
            bed = self.work / "reference_sites.bed"
            bed.write_text("".join(f"{contig}\t{bp-1}\t{bp}\n" for bp in sorted(reverse)))
            fmt = "%POS\t%REF\t%ALT" + ("\t%INFO/AA" if aa else "[\t%GT]") + "\n"
            selection = ["--allow-undef-tags"] if aa else []
            if panel and not aa:
                selection = ["-s",label]
                fmt = "%POS\t%REF\t%ALT[\t%GT\t%SP\t%FT]\n"
            cmd = ["bcftools","query", *selection, "-R",bed,"-f",fmt,vcf]
            seen = set()
            with byte_lines(cmd) as lines:
                for line in lines:
                    f = line.decode().rstrip("\r\n").split("\t")
                    bp = int(f[0])
                    if bp not in reverse:
                        continue
                    p, strand = reverse[bp]
                    site = by_pos[p]
                    ref, alt = f[1].upper(), f[2].upper()
                    orient = gu.complement if strand == "-" else str
                    if panel and not aa:
                        if len(f) != 6 or f[4] not in ("0","1"):
                            raise ValueError(f"Expected one GT/SP/FT triple for {label} at {bp} in {panel}")
                        if f[4] == "0":
                            continue  # Other samples' rows must not mark a duplicate.
                    if bp in seen:
                        if aa:
                            site["ancestral"] = "N"
                        else:
                            calls[label][p], audits[label][p] = "N", "duplicate_archaic_position"
                        continue
                    seen.add(bp)
                    if aa:
                        if {orient(ref),orient(alt)} == {site["ref"],site["alt"]}:
                            site["ancestral"] = orient(gu.ancestral_allele(f[3],ref,alt,True))
                        continue
                    if panel and f[5] not in (".", "PASS"):
                        calls[label][p], audits[label][p] = "N", "filtered_" + f[5]
                        continue
                    if len(f) != (6 if panel else 4):
                        raise ValueError(f"Expected one selected sample for {label} at {bp} in {vcf}")
                    observed = set(gu.called_base(ref,alt,f[3],False))
                    base = next(iter(observed)) if len(observed)==1 else "N"
                    if ref not in gu.BASES or base not in gu.BASES:
                        base = "N"
                    calls[label][p] = orient(base)
                    audits[label][p] = "callable" if base!="N" else "missing" if "N" in observed else "heterozygous_or_incompatible"
        ident["ancestral_annotated_sites"] = sum(s["ancestral"] in gu.BASES for s in core)


def run_worker(plan, index):
    rows = plan["leads"]
    if not 1 <= index <= len(rows):
        raise ValueError(f"Invalid locus index {index} for {len(rows)} leads")
    row = rows[index-1]
    args = SimpleNamespace(**plan["options"])
    args.method = plan["options"].get("method")
    root = Path(plan["root"])
    out = root / "phyml" / row["unit"]
    args.prefix, args.archaic_root = Path(args.prefix), Path(args.archaic_root)
    args.out, args.dataset = out, plan["dataset"]
    args.x_male_only = row["x_mode"] == "male"
    args.x_par_diploid = row["x_mode"].startswith("PAR")
    out.mkdir(exist_ok=True, parents=True)
    env_bin = Path(os.environ["GU_ENV_PREFIX"]) / "bin"
    if env_bin.is_dir():
        os.environ["PATH"] = str(env_bin) + os.pathsep + os.environ["PATH"]
    os.environ["PHYML_REPLACE"] = "TRUE"
    os.environ["PHYML_BACKEND"] = "cpu"
    with file_lock(out/".phyml.locus.lock"):
        (out / "worker.ok").unlink(missing_ok=True)
        if args.method:
            (out/"final/gwas_loci.tsv").unlink(missing_ok=True)
            for method in args.method:
                (out/"methods"/method/"results.tsv").unlink(missing_ok=True)
        failure = out/"worker.error.txt"
        failure.unlink(missing_ok=True)
        try:
            with tempfile.TemporaryDirectory(prefix="gu-phyml-") as temp:
                args.cohort = Cohort(args, Path(temp))
                if args.method:
                    fit_trees = args.action == "run" and args.plot_phy == "TRUE"
                    args.out, args.action = out / "shared", "match"
                rc = gu.run_locus(args, row)
            if args.method and not rc:
                rc = compare(args, out, fit_trees)
            if rc:
                diagnostic = out/"final/gwas_loci.tsv" if args.method else out/"loci"
                raise RuntimeError(f"Tree fitting failed for {row['index_snp']}; inspect {diagnostic}")
            (out / "worker.ok").touch()
        except (Exception, SystemExit) as exc:
            failure.write_text(str(exc).strip()+"\n")
            raise


def worker_error(out):
    path = out/"worker.error.txt"
    if not path.is_file():
        return "see locus LSF stderr and resource report"
    lines = path.read_text().splitlines()
    return next((s for s in lines if s.startswith("Error:")), lines[0] if lines else "worker failed")


def summarize(plan):
    root = Path(plan["root"])
    rows, failed = [], []
    for row in plan["leads"]:
        out = root / "phyml" / row["unit"]
        if (out/"worker.ok").is_file():
            rows.extend(dict(input_row=row["input_row"], **s) for s in gu.read(out/"final/gwas_loci.tsv"))
            continue
        failed.append(row["index_snp"])
        # A timeout or node loss can interrupt the second fit. Keep verified sibling results.
        for method in plan["options"].get("method") or [None]:
            results = out/"methods"/str(method)/"results.tsv"
            if method and results.is_file():
                rows.extend(dict(input_row=row["input_row"], **s) for s in gu.read(results))
            else:
                rows.append(dict(input_row=row["input_row"], index_snp=row["index_snp"], method=method,
                                 status="worker_incomplete", reason=worker_error(out)))
    rows.extend(plan["input_audit"])
    gu.write(root / "summary.tsv", sorted(rows, key=lambda r: int(r["input_row"])))
    print(f"{len(plan['leads'])} planned leads, {len(failed)} incomplete; {root/'summary.tsv'}", flush=True)
    if failed:
        raise RuntimeError("Incomplete workers: " + ", ".join(failed))
    (root/"jobs/summary.ok").touch()


def positive(value):
    n = int(value)
    if n < 1:
        raise argparse.ArgumentTypeError("expected a positive integer")
    return n


def worker_python():
    interpreter = Path(os.environ["GU_ENV_PREFIX"]) / "bin/python3"
    return str(interpreter) if interpreter.is_file() else sys.executable


def submit_jobs(plan, plan_path, args):
    from qiming_resources import cpu_slots
    hours, minutes = map(int, args.walltime.split(":"))
    queue, slots = cpu_slots(args.queue, max(args.cpus, args.vft_threads, args.prep_threads), args.memory_gb, hours+minutes/60)
    root = Path(plan["root"])
    n = len(plan["leads"])
    fdir = Path(__file__).resolve().parent
    # Freeze the public paths before re-sourcing runtime.env in each allocation.
    keys = ("GU_DATA_ROOT", "GU_REF_ROOT", "GU_ENV_PREFIX", "GU_CONDA_BASE", "GU_FILES_ROOT",
            "GU_LIFTOVER", "GU_COJO_CHAIN", "GU_CHAIN_37_TO_38", "PHYML_ANCESTRAL_VCF_DIR",
            "PHYML_TREE_SEED", "DIR_SOFTWARE", "DIR_WORK", "DIR_RUNTIME_TMP")
    exports = [f"export {k}={shlex.quote(os.environ[k])}" for k in keys if k in os.environ]
    from lsf_submit import require_submitted, submit_attempt
    jobs = root/"jobs"
    issued = {}
    journal = jobs/"submitted.tsv"
    ids = []
    limit = args.jobs or n

    def submit(key, title, command, argv, parents, locus=""):
        script = jobs/(key+".sh")
        script.write_text("\n".join(["#!/usr/bin/env bash", "set -euo pipefail", *exports,
            "source "+shlex.quote(str(fdir/"hpc.runtime.env")), "exec "+shlex.join(command), ""]))
        dep = " && ".join(f"ended({job})" for job in parents)
        if dep:
            argv += ["-w", dep]
        argv += ["-J", title, "-o", str(jobs/(key+".%J.out")), "-e", str(jobs/(key+".%J.err"))]
        def record(result):
            issued[key] = dict(job=key, locus=locus, name=title, status=result["status"],
                job_id=result.get("job_id") or "", depends_on=",".join(parents), script=script.name)
            gu.write(journal, list(issued.values()))
        if args.plan_only:
            print(shlex.join(argv)+" < "+shlex.quote(str(script)))
            record(dict(status="planned"))
            return key
        receipt = jobs/(key+".submission.json")
        def persist(result):
            atomic_json(receipt, result)
            record(result)
        result = submit_attempt(argv, path=script, persist=persist, refresh_rejected=True)
        ident = require_submitted(result, receipt)
        print(f"[GU submitted] {title}  Job <{ident}>", flush=True)
        return ident

    tool = str(Path(__file__).resolve())
    for i, lead in enumerate(plan["leads"]):
        key = f"locus.{i+1:03d}.chr{lead['chr']}.{lead['lead_pos']}"
        parents = [ids[i-limit]] if i >= limit else []
        argv = ["bsub", "-q", queue, "-n", str(slots), "-W", args.walltime,
                "-R", f"span[hosts=1] rusage[mem={args.memory_gb}GB/host]"]
        ids.append(submit(key, "gu.phyml."+key, ["python3",tool,"worker",str(plan_path),str(i+1)],
                          argv, parents, lead["index_snp"]))
    argv = ["bsub", "-q", os.getenv("HPC_CPU_QUEUE","33"), "-n", "1", "-W", "0:30",
            "-R", "span[hosts=1] rusage[mem=2GB/host]"]
    # With an explicit cap, the terminal job in each lane already depends on its predecessors.
    summary_id = submit("summary","gu.phyml.summary",["python3",tool,"summary",str(plan_path)],argv,ids[-limit:])
    if not args.plan_only and os.getenv("SUBMIT_WAIT") == "TRUE":
        subprocess.run(["bwait", "-w", f"ended({summary_id})"], check=True)
        if not (root/"jobs/summary.ok").is_file():
            raise RuntimeError(f"LSF summary job {summary_id} did not complete successfully: {jobs}")


def allocate_run(output, preview):
    """Stable public paths and immutable worker inputs, even across overlapping submissions."""
    output.mkdir(parents=True, exist_ok=True)
    with file_lock(output/".run.lock"):
        parent = output/("plans" if preview else "runs")
        parent.mkdir(exist_ok=True)
        number = 1 + max((int(p.name) for p in parent.iterdir() if p.name.isdigit()), default=0)
        run = parent/f"{number:04d}"
        run.mkdir()
        (run/"jobs").mkdir()
        (run/"phyml").mkdir()
    return run


def publish_run(output, run):
    # One atomic relative link switches logs, leads, locus outputs and summary together.
    names = ("jobs", "phyml", "summary.tsv", "leads.tsv", "input.audit.tsv")
    with file_lock(output/".run.lock"):
        current = output/"current"
        if current.is_symlink() and int(current.resolve().name) > int(run.name):
            return
        for name in names:
            entry = output/name
            if not entry.is_symlink():
                if entry.exists():
                    raise ValueError(f"Existing output would be overwritten: {entry}")
                entry.symlink_to(Path("current")/name)
            elif os.readlink(entry) != str(Path("current")/name):
                raise ValueError(f"Unexpected output link: {entry}")
        tmp = output/".current.next"
        tmp.unlink(missing_ok=True)
        tmp.symlink_to(run.relative_to(output))
        tmp.replace(current)


def main():
    if sys.argv[1:2] in (["worker"], ["summary"]):
        plan = json.loads(Path(sys.argv[2]).read_text())
        if sys.argv[1] == "worker":
            run_worker(plan, int(sys.argv[3]))
        else:
            summarize(plan)
        return
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument("action", nargs="?", choices=["run","check","match"], default="run")
    p.add_argument("--target", choices=("ygb","1kg"), required=True)
    p.add_argument("--method", type=parse_methods,
                   help="phylip,fasttree or either alone; one shared cohort alignment per locus")
    p.add_argument("--grch", choices=("37","38"), help="1KG shorthand for the COJO build, target GRCh37")
    p.add_argument("--sample-panel", type=data_path, help="1KG table with sample and pop or super_pop")
    p.add_argument("--cores", type=positive, help="CPU budget per locus")
    p.add_argument("--grch-target", choices=("37","38"))
    p.add_argument("--grch-archaic", choices=("37","38"), default="37")
    p.add_argument("--grch-loci", choices=("37","38"))
    p.add_argument("--loci", required=True, type=data_path)
    p.add_argument("--loci-format", required=True, choices=["cojo"])
    p.add_argument("--dir-target", dest="prefix", type=data_path)
    p.add_argument("--dir-out", type=Path)
    p.add_argument("--archaic-path", dest="archaic_root", type=data_path)
    p.add_argument("--keep", type=data_path)
    p.add_argument("--max-site-missing", type=float, default=float(os.environ.get("YGB_MAX_MISSING","0.02")),
                   help="maximum missing copy fraction at the lead and each modern site, after phase masking [0.02]")
    p.add_argument("--max-modern-tips", type=int,
                   help="cap all requested methods at whole copy-count tiers [PhyML 3994, VeryFastTree unlimited]; 0 for all")
    p.add_argument("--phyml-window-bp", type=positive, default=500000)
    p.add_argument("--phyml-run", choices=("cpu","auto"), default="cpu")
    p.add_argument("--plot-phy", choices=("TRUE","FALSE"), default="TRUE")
    p.add_argument("--jobs", type=positive, help="maximum simultaneously running locus jobs")
    p.add_argument("--queue", default=os.getenv("GU_QUEUE","auto"))
    p.add_argument("--walltime", default=os.getenv("HPC_WALLTIME","120:00"))
    p.add_argument("--memory-cap", default=os.getenv("GU_MEMORY_CAP","32G"))
    p.add_argument("--plan-only", action="store_true")
    a = p.parse_args()
    if not re.fullmatch(r"[1-9]\d*G", a.memory_cap, re.I) or not re.fullmatch(r"\d+:[0-5]\d", a.walltime):
        p.error("expected --memory-cap in GiB (e.g. 32G) and --walltime HHH:MM")
    if not 0 <= a.max_site_missing < 1:
        p.error("--max-site-missing must be between 0 inclusive and 1 exclusive")
    if a.grch and (a.target != "1kg" or a.grch_loci or a.grch_target):
        p.error("--grch is the 1KG COJO shorthand; otherwise specify the three builds explicitly")
    a.grch_target = a.grch_target or ("37" if a.grch else None)
    if not a.grch_target:
        p.error("specify --grch-target for the phased PGEN dataset")
    if a.target == "1kg" and a.method is None:
        a.method = ["phylip"]
    if not a.method and a.max_modern_tips is None:
        a.max_modern_tips = 3994
    if a.max_modern_tips is not None and a.max_modern_tips < 0:
        p.error("--max-modern-tips must be nonnegative")
    a.memory_gb = int(a.memory_cap[:-1])
    # Loci already run concurrently. Additional bootstrap ranks replicate the
    # tree working set, so opt into MPI independently of PLINK compression.
    budget = a.cores or positive(os.environ.get("WORKFLOW_CORES","1"))
    if os.environ.get("LSB_JOBID") and os.environ.get("LSB_DJOB_NUMPROC"):
        budget = min(budget, positive(os.environ["LSB_DJOB_NUMPROC"]))
    a.cpus = min(budget, positive(os.environ.get("PHYML_TREE_CPUS","1")))
    a.vft_threads = budget if a.method and "fasttree" in a.method else 1
    a.prep_threads = min(budget, 4)
    a.timeout = int(os.environ.get("PHYML_TREE_TIMEOUT", "0"))
    if a.timeout < 0:
        p.error("PHYML_TREE_TIMEOUT must be nonnegative")
    a.grch_loci = a.grch_loci or a.grch or a.grch_target
    ref = Path(os.environ["GU_REF_ROOT"])
    if a.prefix is None:
        group = ref/a.target/a.grch_target
        directory = group/"pfile"
        if a.target == "ygb" and not any(directory.glob("chr*.pgen")) and any((group/"imp").glob("chr*.pgen")):
            directory = group/"imp"
        a.prefix = directory/"chr"
    if a.target == "1kg" and not a.sample_panel:
        a.sample_panel = next((p for p in (a.prefix.parent/"samples.txt", a.prefix.parent.parent/"samples.txt",
            ref/"1kg"/"38"/"samples.txt") if p.is_file()), ref/"1kg"/"38"/"samples.txt")
    if a.sample_panel and not a.sample_panel.is_file():
        p.error(f"missing --sample-panel: {a.sample_panel}")
    if a.sample_panel and a.target == "ygb":
        p.error("--sample-panel selects 1KG EUR LD; for YGB use --keep to select individuals")
    archaic_build = ref/"archaic"/a.grch_archaic
    default_archaic = archaic_build/("raw" if a.grch_archaic=="37" else "vcf")
    a.archaic_root = a.archaic_root or Path(os.environ.get("GU_ARCHAIC_ROOT",
        os.environ.get(f"GU_ARCHAIC{a.grch_archaic}_ROOT", str(default_archaic))))
    dest = (a.dir_out or Path(os.environ["GU_ANALYSIS_BASE"])/"phyml"/a.target).resolve()
    rows, audit = gu.parse_cojo(a.loci, a.grch_loci)
    if a.keep and not a.keep.is_file():
        p.error(f"no such --keep file: {a.keep}")
    with tempfile.TemporaryDirectory(prefix="gu-leads-") as tmp:
        leads = windows(rows, a.grch_loci, a.grch_target, a.phyml_window_bp, Path(tmp), audit)
    for row in leads:
        row["unit"] = "chr"+row["chr"]+"_"+re.sub(r"[^A-Za-z0-9._-]", "_", row["index_snp"])
    # Validate input files before any scheduler submission.
    for row in leads:
        chrom = row["chr"]
        base = str(a.prefix)+chrom
        if row["x_mode"]=="male" and Path(base+".male.pgen").is_file():
            base += ".male"
        if row["x_mode"].startswith("PAR") and Path(str(a.prefix)+"XY.pgen").is_file():
            base = str(a.prefix)+"XY"
        if not all(Path(base+s).is_file() for s in (".psam",".pgen")) or not any(Path(base+s).is_file() for s in (".pvar",".pvar.zst")):
            raise FileNotFoundError("incomplete PGEN trio: "+base)
        if not merged_panel(a.archaic_root, a.grch_archaic, chrom, row["x_mode"].startswith("PAR")):
            for label in gu.REFS:
                gu.archaic_vcf(a.archaic_root,label,chrom)
    if a.action == "check":
        if not leads:
            raise ValueError("No eligible lead in input")
        print(f"{a.target}: checked {len(leads)} loci, {len(audit)} exclusions; prefix={a.prefix}", flush=True)
        return
    output = dest/a.loci.name
    root = allocate_run(output, a.plan_only)
    dataset = a.target
    if a.keep:
        keep_bytes = a.keep.read_bytes()
        dataset += "-subset-" + hashlib.sha256(keep_bytes).hexdigest()[:12]
        a.keep = root/"jobs"/"cohort.keep"
        a.keep.write_bytes(keep_bytes)
    (root/"jobs/gu-target.env").write_text(f"export GU_TARGET={dataset}\nexport GU_BUILD={a.grch_target}\n")
    plan = dict(root=str(root), dataset=dataset, options={k:str(v) if isinstance(v,Path) else v for k,v in vars(a).items()},
                input_sha256=hashlib.sha256(a.loci.read_bytes()).hexdigest(), leads=leads, input_audit=audit)
    plan_path = root/"jobs"/"request.json"
    plan_path.write_text(json.dumps(plan, indent=2)+"\n")
    gu.write(root/"leads.tsv", leads)
    gu.write(root/"input.audit.tsv", audit, ["input_row","index_snp","status","reason"])
    if not a.plan_only:
        publish_run(output, root)
    print(f"{a.target}: {len(leads)} locus jobs, {len(audit)} input exclusions; PGEN={a.prefix}N; "
          f"results={output}; {'plan' if a.plan_only else 'run'}={root}", flush=True)
    if not leads:
        gu.write(root/"summary.tsv", audit)
        raise ValueError("No eligible lead in input; see input.audit.tsv")
    if os.environ.get("submit") == "hpc":
        submit_jobs(plan,plan_path,a)
    elif not a.plan_only:
        failures = []
        for i in range(1,len(leads)+1):
            result = subprocess.run([worker_python(), __file__, "worker", str(plan_path), str(i)])
            if result.returncode:
                failures.append(i)
        summarize(plan)
        if failures:
            raise RuntimeError(f"Failed locus jobs {failures}")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, RuntimeError, OSError, subprocess.CalledProcessError) as exc:
        sys.exit(f"GU PhyML: {exc}")
