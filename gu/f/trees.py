"""COJO-centered phased haplotype comparison. Coordinates are always GRCh38."""

import csv
import gzip
import math
import os
import re
import shutil
import subprocess
from collections import Counter
from pathlib import Path

import numpy as np
from common import (
    BASES,
    DT,
    LENGTH,
    LIMITS,
    dump,
    load,
    need,
    panel_join,
    part,
    reader,
    roster,
    tsv,
)


class Skip(Exception):
    pass


def require(condition, msg):
    if not condition:
        raise Skip(msg)


def cojo(path, wanted):
    leads = []
    audit = []
    seen = set()
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rt") as f:
        head = f.readline().lstrip("#").split()
        need(
            set("SNP Chr bp refA bJ pJ".split()) <= set(head),
            "COJO columns required: SNP Chr bp refA bJ pJ",
        )
        for n, line in enumerate(f, 1):
            if not line.strip():
                continue
            x = line.split()
            r = dict(zip(head, x))
            snp = r.get("SNP", "")
            try:
                need(len(x) == len(head), "wrong column count")
                p = int(r["bp"])
                b = float(r["bJ"])
                pv = float(r["pJ"])
                ch = r["Chr"].lower().removeprefix("chr").upper()
                ch = {"23": "X", "25": "XY"}.get(ch, ch)
                need(ch in LENGTH and 0 < p <= LENGTH[ch], "coordinate out of range")
                c = ("XY" if part(p) % 2 else "X") if ch in ("X", "XY") else ch
                need(ch != "XY" or c == "XY", "non-PAR lead marked XY")
                need(c in wanted, "outside --chr")
                ea = r["refA"].upper()
                need(
                    len(ea) == 1 and ea in BASES and math.isfinite(b) and b != 0 and 0 <= pv <= 1,
                    "invalid effect or pJ",
                )
                m = re.fullmatch(r"(?:chr)?(\d+|XY?):(\d+):([ACGT]):([ACGT])", snp, re.I)
                pair = ""
                if m:
                    k = {"23": "X", "25": "XY"}.get(m[1], m[1].upper())
                    pair = (m[3] + m[4]).upper()
                    need(
                        k in (("X", "XY") if c == "XY" else (c,))
                        and int(m[2]) == p
                        and len(set(pair)) == 2
                        and ea in pair,
                        "ID/position/allele conflict",
                    )
                else:
                    need(re.fullmatch(r"rs\d+", snp), "unsupported SNP ID")
                need(snp not in seen, "duplicate SNP ID")
                seen.add(snp)
                leads.append(
                    dict(
                        row=n,
                        snp=snp,
                        c=c,
                        bp=p,
                        refA=ea,
                        bJ=b,
                        pJ=pv,
                        pair=pair,
                        unit=f"chr{c}_{p}_row{n}",
                    )
                )
            except (ValueError, KeyError) as e:
                audit.append(dict(row=n, snp=snp, status="skipped", reason=str(e)))
    return leads, audit


def binary(method):
    names = {"fasttree": ["VeryFastTree"], "phyml": ["phyml"], "iqtree": ["iqtree3", "iqtree2", "iqtree"]}
    for name in names[method]:
        path = shutil.which(name)
        if path:
            return str(Path(path).resolve())
    if method == "fasttree":
        try:
            from veryfasttree import VFT_BINARY

            if os.access(VFT_BINARY, os.X_OK):
                return str(VFT_BINARY)
        except ImportError:
            pass
    raise FileNotFoundError(f"install {names[method]} in the GU environment")


def hap(pg, idx, n, male):
    alleles = np.empty(2 * n, np.int32)
    phase = np.empty(n, np.uint8)
    pg.read_alleles_and_phasepresent(int(idx), alleles, phase)
    het = alleles[::2] != alleles[1::2]
    if male:
        need(not het.any(), "male X heterozygote detected; check sex, PAR and hardcalls")
        alleles = alleles[::2]
    bad = het & (phase == 0)
    if bad.any():
        alleles.reshape(-1, 2)[bad, :] = -9
    need(not (alleles > 1).any(), "non-biallelic GT at a biallelic PVAR record")
    a = alleles.astype(np.uint8)
    a[a > 1] = 2
    return a, int(het.sum() - bad.sum()), int(bad.sum())


def ld(x, y):
    keep = (x < 2) & (y < 2)
    n = int(np.count_nonzero(keep))
    u = (x == 1) & keep
    v = (y == 1) & keep
    a = int(np.count_nonzero(u))
    b = int(np.count_nonzero(v))
    den = a * (n - a) * b * (n - b)
    return ((n * int(np.count_nonzero(u & v)) - a * b) ** 2 / den if den and n >= 4 else None), n


def choose(count, risk, limit):
    order = np.argsort(-count, kind="stable")
    if not limit or len(count) <= limit:
        return order
    # Preserve both lead backgrounds, including rare backgrounds and mixed classes.
    groups = [
        order[risk[order] == 0],
        order[risk[order] == count[order]],
        order[(risk[order] > 0) & (risk[order] < count[order])],
    ]
    keep = set()
    for g in groups:
        keep.update(g[: limit // 3])
    for j in order:
        if len(keep) >= limit:
            break
        keep.add(j)
    return np.asarray([i for i in order if i in keep], dtype=int)


def decode_rows(ar, indices, base):
    row = ar[indices]
    q = np.arange(len(base))
    vals = (row[:, q // 4] >> ((q % 4) * 2)) & 3
    return base[q, vals]


def hname(i):
    return f"H{i + 1:07d}"


def fit(cfg, folder, method, seqs, stats, counts, risk):
    folder.mkdir()
    binary = cfg["binaries"][method]
    support = {
        "fasttree": "SH-like local fraction",
        "phyml": "bootstrap percent",
        "iqtree": "ultrafast bootstrap percent",
    }[method]
    aln = folder / "input.phy"
    with aln.open("w") as f:
        f.write(f"{len(seqs)} {len(next(iter(seqs.values())))}\n")
        for name, s in seqs.items():
            f.write(f"{name}  {s}\n")
    tree = folder / "tree.nwk"
    threads = str(cfg["cores"])
    if method == "fasttree":
        cmd = [
            binary,
            "-nt",
            "-gtr",
            "-cat",
            "20",
            "-boot",
            "1000",
            "-seed",
            "1253",
            "-threads",
            threads,
            "-threads-mode",
            "1",
            aln.name,
        ]
        result = tree
    elif method == "phyml":
        cmd = [
            binary,
            "-i",
            aln.name,
            "-d",
            "nt",
            "-m",
            "HKY85",
            "-b",
            "100",
            "-c",
            "4",
            "-a",
            "e",
            "-v",
            "0",
            "-o",
            "tlr",
            "--r_seed",
            "1253",
            "--quiet",
        ]
        result = folder / "input.phy_phyml_tree.txt"
    else:
        cmd = [
            binary,
            "-s",
            aln.name,
            "-st",
            "DNA",
            "-m",
            "GTR+ASC+G4",
            "-T",
            threads,
            "-B",
            "1000",
            "-seed",
            "1253",
            "-keep-ident",
            "-pre",
            "iq",
        ]
        result = folder / "iq.treefile"
    dump(folder / "command.json", dict(command=cmd, support=support))
    with (
        (folder / "run.log").open("w") as log,
        (tree if method == "fasttree" else folder / "stdout.txt").open("w") as out,
    ):
        subprocess.run(
            cmd,
            cwd=folder,
            stdin=subprocess.DEVNULL,
            stdout=out,
            stderr=log,
            env=dict(os.environ, PHYMLMPI="no", OMP_NUM_THREADS=threads),
            check=True,
        )
    if method == "phyml":
        with (folder / "input.phy_phyml_boot_trees.txt").open() as f:
            need(sum(line.count(";") for line in f) == 100, "PhyML did not return 100 bootstrap trees")
    if result != tree:
        shutil.copyfile(result, tree)
    need(tree.read_text().strip().endswith(";"), "incomplete Newick")
    from Bio import Phylo

    root = Phylo.read(str(tree), "newick").root
    # Iterative traversal avoids recursion limits for unbalanced large trees.
    nodes = [root]
    parent = {root: None}
    leaves = {}
    for x in nodes:
        need(x.branch_length is None or math.isfinite(x.branch_length), "nonfinite branch length")
        for y in x.clades:
            nodes.append(y)
            parent[y] = x
        if not x.clades:
            need(x.name not in leaves, "duplicate tip")
            leaves[x.name] = x
    need(set(leaves) == set(seqs), "alignment and tree tip sets differ")
    affinities = []
    for ref in cfg["refs"]:
        if ref not in leaves:
            continue
        stack = [(leaves[ref], None, 0.0)]
        matches = []
        while stack:
            x, prev, dist = stack.pop()
            if not x.clades and x.name.startswith("H"):
                matches.append((dist, x.name))
            for y in x.clades:
                if y is not prev:
                    stack.append((y, x, dist + (y.branch_length or 0)))
            if parent[x] is not None and parent[x] is not prev:
                stack.append((parent[x], x, dist + (x.branch_length or 0)))
        distance = min(matches)[0]
        ties = [name for value, name in matches if abs(value - distance) <= 1e-9]
        ns = sum(int(counts[int(k[1:]) - 1]) for k in ties)
        npos = sum(int(risk[int(k[1:]) - 1]) for k in ties)
        affinities.append((ref, distance, len(ties), ns, npos, npos / ns, ",".join(ties)))
    tsv(
        folder / "nearest.tsv",
        "reference distance tied_types copies increasing_copies increasing_fraction tips",
        affinities,
    )
    if cfg["plot_phy"] == "TRUE":
        plot(folder, nodes, leaves, counts, risk, stats, method)
    return dict(method=method, support=support, tree=method + "/tree.nwk")


def plot(folder, nodes, leaves, counts, risk, stats, method):
    """Prune to readable tips, retaining the original fitted topology and path lengths."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    modern = sorted([int(t[1:]) - 1 for t in leaves if t.startswith("H")], key=lambda j: (-counts[j], j))
    chosen = {hname(i) for i in modern[:40]} | {k for k in leaves if not k.startswith("H")}
    depth = {nodes[0]: 0}
    y = {}
    order = []
    pending = [nodes[0]]
    while pending:
        node = pending.pop()
        if not node.clades and node.name in chosen:
            y[node] = len(order)
            order.append(node)
        for child in reversed(node.clades):
            depth[child] = depth[node] + (child.branch_length or 0)
            pending.append(child)
    fig, ax = plt.subplots(figsize=(10, 2 + 0.27 * len(order)))
    xmax = max(max(depth[t] for t in order), 1e-8)
    for t in reversed(nodes):
        kids = [x for x in t.clades if x in y]
        if not kids:
            continue
        y[t] = (y[kids[0]] + y[kids[-1]]) / 2
        ax.plot([depth[t]] * 2, [y[kids[0]], y[kids[-1]]], color="#81909b", lw=0.85)
        for ch in kids:
            ax.plot([depth[t], depth[ch]], [y[ch], y[ch]], color="#64737f", lw=1)
    for t in order:
        label = t.name
        col = "#983b19"
        if label.startswith("H"):
            j = int(label[1:]) - 1
            col = "#006f75" if risk[j] == 0 else "#563890" if risk[j] == counts[j] else "#414951"
            label += f"   {risk[j]:,} / {counts[j]:,}"
        ax.scatter([depth[t]], [y[t]], s=14, c=col, zorder=4)
        ax.text(depth[t] + 0.012 * xmax, y[t], label, va="center", fontsize=8, color=col)
    ax.set_xlim(-0.02 * xmax, 1.53 * xmax)
    ax.set_yticks([])
    ax.spines[["left", "top", "right"]].set_visible(False)
    ax.set_xlabel("Substitutions per retained SNP   |   unrooted tree, arbitrary display root")
    ax.set_title(
        f"{stats['snp']}    GRCh38     {method}   ·   {len(order)} of {len(leaves)} tips shown\n"
        f"Modern labels show {stats['increasing_allele']} copies / total copies   ·   lead site excluded",
        loc="left",
        pad=14,
    )
    fig.tight_layout()
    fig.savefig(folder / "tree.pdf")
    plt.close(fig)


def infer(cfg, row, d):
    c = row["c"]
    p = row["bp"]
    stats = dict(row, status="ok", build="GRCh38")
    src = Path(cfg["out"]) / "work" / ("chr" + c) / "prepare"
    ids, take, groups, meta = roster(cfg, c)
    sites = np.load(src / "sites.npy", mmap_mode="r")
    low, high = (LIMITS[part(p)] + 1, LIMITS[part(p) + 1]) if c in ("X", "XY") else (1, LENGTH[c])
    w = cfg["phyml_window_bp"]
    low = max(p - w, low)
    high = min(p + w, high)
    ar = sites[np.searchsorted(sites["pos"], low) : np.searchsorted(sites["pos"], high, side="right")]
    n = len(ids)
    male = c == "X"
    eur = slice(None)
    if cfg["target"] == "1kg":
        eur = np.array(
            [meta[k][1] == "EUR" or meta[k][0] in ("CEU", "GBR", "FIN", "IBS", "TSI") for k in ids]
        )
        need(eur.any(), "1KG LD requires EUR metadata")
        if not male:
            eur = np.repeat(eur, 2)
    try:
        candidates = ar[ar["pos"] == p]
        require(len(candidates) == 1, "lead absent, duplicate, non-SNV or INFO filtered")
        lead = candidates[0]
        a, b = chr(lead["ref"]), chr(lead["alt"])
        vid = load(src / "leads.json")[str(lead["idx"])]
        require(
            set(row["pair"]) == {a, b} if row["pair"] else row["snp"] in vid.split(";"),
            "exact COJO allele pair or rsID not found",
        )
        require(row["refA"] in (a, b), "effect allele mismatch")
        up = row["refA"] if row["bJ"] > 0 else (b if row["refA"] == a else a)
        with reader(cfg, c, src, take) as pg:
            if not male:
                need(pg.hardcall_phase_present(), "no phased hardcalls in PGEN")
            x, ph, un = hap(pg, lead["idx"], n, male)
            if up == a:
                x = np.where(x == 2, 2, 1 - x).astype(np.uint8)
            stats.update(
                increasing_allele=up,
                lead_ref=a,
                lead_alt=b,
                lead_id=vid,
                n_samples=n,
                total_copies=len(x),
                called_lead=int((x < 2).sum()),
                increasing_copies=int((x == 1).sum()),
                lead_phased_het=ph,
                lead_unphased_het=un,
                ld_copies=len(x[eur]),
            )
            threshold = len(x) * cfg["min_call"]
            require(male or not un or ph > 0, "all lead heterozygotes are unphased")
            require(stats["called_lead"] >= threshold, "low lead phased call rate")
            require(0 < stats["increasing_copies"] < stats["called_lead"], "monomorphic lead")
            ref_x = x[eur]
            markers = []
            table = []
            passed = []
            for s in ar:
                q = int(s["pos"])
                y, nph, nun = hap(pg, s["idx"], n, male)
                ac = int(np.count_nonzero(y == 1))
                rc = int(np.count_nonzero(y == 0))
                good = ac + rc >= threshold and min(ac, rc) >= 2 and (male or not nun or nph > 0)
                r2, nld = ld(ref_x, y[eur]) if good else (None, 0)
                if good:
                    passed.append(s)
                if r2 is not None and r2 > cfg["phyml_ld_r2"]:
                    markers.append(q)
                table.append(
                    [
                        q,
                        chr(s["ref"]),
                        chr(s["alt"]),
                        float(s["info"]),
                        ac,
                        rc,
                        nph,
                        nun,
                        nld,
                        r2,
                        int(good),
                    ]
                )
            tsv(
                d / "ld.tsv.gz",
                "pos ref alt info AC RC phased_het masked_unphased_het ld_n r2 eligible",
                table,
            )
            stats["high_ld_markers"] = len(markers)
            if cfg["phyml_region_mode"] == "ld":
                require(len(markers) >= 2 and p in markers, "insufficient high-LD markers including lead")
                low, high = min(markers), max(markers)
            stats.update(start=low, end=high)
            selected = np.array([s for s in passed if low <= s["pos"] <= high], dtype=DT)
            qc = Counter()
            core = []
            anc = []
            for s, g in panel_join(cfg, c, selected, qc):
                if int(s["pos"]) == p:
                    stats["archaic_lead_gt"] = ",".join(
                        f"{k}={v if v != 9 else '.'}" for k, v in zip(cfg["refs"], g)
                    )
                    continue
                # A single unphased ancient diploid is never split into two artificial haplotypes.
                if not any(v in (0, 2) for v in g):
                    continue
                core.append(s)
                anc.append([v // 2 if v in (0, 2) else 2 for v in g])
            dump(d / "panel_qc.json", dict(qc))
            stats["core_sites"] = len(core)
            require(len(core) >= cfg["min_sites"], "too few jointly observed flanking SNPs")
            anc = np.asarray(anc, np.uint8).T
            refs = [(r, g) for r, g in zip(cfg["refs"], anc) if np.mean(g < 2) >= cfg["min_arch_call"]]
            tsv(
                d / "archaic.tsv",
                "reference callable sites included",
                [
                    (r, int((g < 2).sum()), len(g), int(np.mean(g < 2) >= cfg["min_arch_call"]))
                    for r, g in zip(cfg["refs"], anc)
                ],
            )
            require(refs, "no ancient sequence meets call threshold")
            m = len(core)
            need(
                ((m + 3) // 4) * len(x) * 6 < cfg["memory_gb"] * 2**30,
                "exact haplotype grouping would exceed --memory-cap; increase memory or narrow the interval",
            )
            packed = np.zeros(((m + 3) // 4, len(x)), np.uint8)
            missing = np.zeros(len(x), np.uint32)
            for j, s in enumerate(core):
                y, _, _ = hap(pg, s["idx"], n, male)
                missing += y == 2
                packed[j // 4] |= y << ((j % 4) * 2)
        ok = (x < 2) & (missing <= m * cfg["max_hap_missing"])
        ix = np.flatnonzero(ok)
        require(len(ix) > 0, "no complete-enough modern haplotypes")
        # Exact byte-wise grouping of 2-bit sequences including N; no hashing collisions.
        values = np.ascontiguousarray(packed[:, ix].T)
        del packed
        width = values.shape[1]
        uq, inv, count = np.unique(
            values.view("V" + str(width)).ravel(), return_inverse=True, return_counts=True
        )
        del values
        codes = uq.view(np.uint8).reshape(-1, width)
        inv = inv.ravel()
        inc = np.bincount(inv, weights=x[ix], minlength=len(count)).astype(np.int64)
        rank = np.full(len(x), -1, dtype=np.int32)
        rank[ix] = inv
        limit = cfg["max_modern_tips"]
        selected = choose(count, inc, limit)
        flags = np.zeros(len(count), bool)
        flags[selected] = True
        nsel = int(count[selected].sum())
        stats.update(
            unique_types=len(count),
            singleton_types=int((count == 1).sum()),
            retained_copies=len(ix),
            tree_modern_types=len(selected),
            tree_copies=nsel,
            tree_increasing=int(inc[selected].sum()),
            tree_fraction_total=nsel / len(x),
            tree_fraction_retained=nsel / len(ix),
            ancient_tips=",".join(r for r, g in refs),
        )
        need(
            int(count.sum()) == len(ix) and int(inc.sum()) == int(x[ix].sum()), "copy reconciliation failed"
        )
        tsv(
            d / "copies.tsv.gz",
            "IID copy lead_increasing hap_id selected",
            (
                (
                    ids[j // (1 if male else 2)],
                    1 if male else 1 + j % 2,
                    int(x[j]) if x[j] < 2 else ".",
                    hname(k) if k >= 0 else ".",
                    int(k >= 0 and flags[k]),
                )
                for j, k in enumerate(rank)
            ),
        )
        tsv(
            d / "haplotypes.tsv.gz",
            "hap_id copies increasing other selected",
            ((hname(j), cnt, inc[j], cnt - inc[j], int(flags[j])) for j, cnt in enumerate(count)),
        )
        bases = np.asarray([[s["ref"], s["alt"], 78, 78] for s in core], dtype=np.uint8)
        # Uncapped contrasts use all retained haplotype copies. Missing N is pairwise excluded.
        contrasts = {r: np.zeros((2, 4), np.float64) for r, g in refs}
        reference_bases = {r: bases[np.arange(m), g] for r, g in refs}
        with gzip.open(d / "all_unique.fasta.gz", "wt", compresslevel=2) as f:
            for off in range(0, len(count), 1024):
                sl = slice(off, off + 1024)
                vs = decode_rows(codes, sl, bases)
                for r, seq in reference_bases.items():
                    valid = (vs != 78) & (seq != 78)
                    nobs = valid.sum(axis=1)
                    diff = ((vs != seq) & valid).sum(axis=1)
                    for group, weights in enumerate((count[sl] - inc[sl], inc[sl])):
                        select = (nobs >= cfg["min_sites"]) & (weights > 0)
                        w = weights[select]
                        contrasts[r][group] += [
                            w.sum(),
                            w @ nobs[select],
                            w @ diff[select],
                            w @ (diff[select] / nobs[select]),
                        ]
                for i, v in enumerate(vs, off):
                    f.write(">" + hname(i) + "\n" + v.tobytes().decode() + "\n")
        output = []
        for ref, values in contrasts.items():
            for group, (copies, compared, mismatches, total) in enumerate(values):
                output.append(
                    (
                        ref,
                        group,
                        int(copies),
                        int(compared),
                        int(mismatches),
                        total / copies if copies else None,
                    )
                )
        tsv(
            d / "full_affinity.tsv",
            "reference increasing_allele_group copies compared_bases mismatches mean_per_copy_p_distance",
            output,
        )
        require(len(selected) >= 2, "too few distinct modern sequences")
        need(
            (len(selected) + len(refs)) * m * 120 < cfg["memory_gb"] * 2**30,
            "large tree: raise --memory-cap or use --max-modern-tips",
        )
        seqs = decode_rows(codes, selected, bases)
        labels = [hname(i) for i in selected] + [r for r, g in refs]
        seqs = np.vstack([seqs] + [bases[np.arange(m), g] for r, g in refs])
        variable = sum(np.any(seqs == ord(b), axis=0).astype(np.uint8) for b in BASES) >= 2
        tsv(
            d / "sites.tsv",
            "pos ref alt in_alignment",
            ((s["pos"], chr(s["ref"]), chr(s["alt"]), int(u)) for s, u in zip(core, variable)),
        )
        stats["variable_sites"] = int(variable.sum())
        require(stats["variable_sites"] >= cfg["min_sites"], "too few variable sites after tip selection")
        seqs = {k: v.tobytes().decode() for k, v in zip(labels, seqs[:, variable])}
        require(
            len(set(seqs.values())) >= 4 and all(set(v) - {"N"} for v in seqs.values()),
            "fewer than four distinct sequences or empty tip",
        )
        stats["fits"] = []
        for method in cfg["methods"]:
            stats["fits"].append(fit(cfg, d / method, method, seqs, stats, count, inc))
    except Skip as e:
        stats.update(status="skipped", reason=str(e))
    dump(d / "result.json", stats)


def summary(cfg):
    base = Path(cfg["out"])
    rows = list(cfg["audit"])
    failed = []
    for lead in cfg["leads"]:
        loc = base / "loci" / lead["unit"]
        if not (loc / "done.json").exists():
            rows.append(dict(lead, status="failed", reason="missing worker result"))
            failed.append(lead["snp"])
            continue
        obj = load(loc / "result.json")
        for fitinfo in obj.pop("fits", []) or [{}]:
            rows.append(dict(obj, **fitinfo))
    all_rows = []
    for lead in cfg["leads"]:
        path = base / "loci" / lead["unit"] / "full_affinity.tsv"
        if path.exists():
            with path.open() as f:
                next(f)
                all_rows.extend([lead["row"], lead["snp"], *r] for r in csv.reader(f, delimiter="\t"))
    tsv(
        base / "full_affinity.tsv",
        "row snp reference increasing_allele_group copies compared_bases mismatches mean_per_copy_p_distance",
        all_rows,
    )
    fields = "row snp c bp refA bJ pJ status reason unit method tree support increasing_allele lead_ref lead_alt lead_id n_samples total_copies called_lead increasing_copies lead_phased_het lead_unphased_het ld_copies high_ld_markers start end core_sites variable_sites unique_types singleton_types retained_copies tree_modern_types tree_copies tree_increasing tree_fraction_total tree_fraction_retained ancient_tips archaic_lead_gt".split()
    tsv(
        base / "summary.tsv",
        " ".join(fields),
        ([r.get(k, "") for k in fields] for r in sorted(rows, key=lambda v: v["row"])),
    )
    print("Summary:", dict(Counter(r["status"] for r in rows)), base / "summary.tsv")
    need(not failed, "incomplete loci: " + ",".join(failed))
