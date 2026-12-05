"""Fit independent trees to one phased, cohort-wide GU locus alignment."""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import phyml as gu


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
