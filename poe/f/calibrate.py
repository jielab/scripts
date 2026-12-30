"""Turn family evidence into chromosome-specific P(h0 maternal) and audit calibration."""

import csv
import math
from collections import Counter, defaultdict

import numpy as np
from cohort import COV
from poe import A, dump, require, write


def mt_pairs(o):
    import cyvcf2

    vf = cyvcf2.VCF(str(o.mt_vcf))
    index = {x: i for i, x in enumerate(vf.samples)}
    n = len(index)
    require(n == len(vf.samples), "Repeated mtDNA sample ID")
    # Store one bit per retained minor allele. GT heteroplasmy is uncalled.
    missing = np.zeros(n, np.int32)
    packed = []
    block = []
    m = 0
    for rec in vf:
        require(rec.CHROM in {"M", "MT", "chrM", "chrMT", "NC_012920.1"}, "Expect WGS mtDNA only")
        if rec.FILTER is not None or not rec.is_snp or len(rec.ALT) != 1:
            continue
        gt = rec.genotype.array()[:, :-1]
        a = gt[:, 0]
        good = (a >= 0) & (a < 2)
        if gt.shape[1] > 1:
            good &= (a == gt[:, 1]) | (gt[:, 1] < -1)
        if good.sum() < 0.98 * n:
            continue
        ac = a[good].sum()
        if ac == 0 or ac == good.sum():
            continue
        missing += ~good
        block.append(good & (a == int(ac <= good.sum() / 2)))
        m += 1
        if len(block) == 64:
            packed.append(np.packbits(np.asarray(block), axis=0))
            block = []
    vf.close()
    require(m > 265, "Insufficient callable WGS mtDNA markers, do not use array MT")
    if block:
        packed.append(np.packbits(np.asarray(block), axis=0))
    minor = np.ascontiguousarray(np.concatenate(packed).T)
    del packed
    pc = np.array([i.bit_count() for i in range(256)], np.uint8)
    valid = missing <= 0.02 * m
    seen = 0
    with (o.dir_king / "pairs.tsv").open() as f:
        for x, r, g, deg in (l.split() for l in list_header(f)):
            i, j = index.get(x), index.get(r)
            if i is None or j is None or not (valid[i] and valid[j]):
                continue
            seen += 1
            yield x, int(g), "MT" + deg, float(pc[minor[i] & minor[j]].sum()) / m
    require(seen, "No callable target-relative pairs in WGS mtDNA")
    dump(o.w / "mt.qc.json", dict(sites=m, callable=int(valid.sum()), pairs=seen))


def list_header(f):
    next(f)
    return f


def predictor(train, obs, method, report, heldout=None):
    """Empirical tail accuracy, one calibration observation per target per method.
    obs tuples: target, predicted h0 maternal (0/1), strength.
    Exclude calibration targets from extrapolation. Half-count regularization.
    """
    rows = sorted((s, int(y == train[x])) for x, y, s in obs if x in train)
    scores = np.array([s for s, z in rows])
    correct = np.r_[0, np.cumsum([z for s, z in rows][::-1])]
    n = len(rows)

    def predict(s, exclude=None):
        # For an extreme score use the nearest estimable tail, never an empty tail.
        limit = 51 if exclude is not None else 50
        if n < limit:
            return 0.0
        m = n - np.searchsorted(scores, min(s, scores[-limit]), side="left")
        hits = correct[m]
        if exclude is not None:
            m -= 1
            hits -= exclude
        if m < 50:
            return 0.0
        return (hits + 0.5) / (m + 1)

    val = [z for s, z in rows if predict(s, z) >= 0.99]
    report.append([method, n, len(val), sum(val), sum(val) / len(val) if val else "NA"])
    for x, y, s in obs:
        if x in train:
            pv = predict(s, int(y == train[x]))
            if heldout is not None and pv >= 0.99:
                heldout[x].append((pv, y, method))
            continue
        p = predict(s)
        if p >= 0.99:
            yield x, y, p, method


def truth(o):
    direct = set()
    bad = set()
    global_counts = defaultdict(lambda: [0, 0])
    check = []
    bychr = {}
    agg = {}
    for c in A:
        bychr[c] = {}
        counts = [0] * 5
        with (o.w / "phase" / c / "truth.tsv").open() as f:
            for line in f:
                x, *nums = line.split()
                err, n, ok, m, h, k, anch = map(int, nums)
                direct.add(x)
                for j, v in enumerate((err, k, n, ok, anch)):
                    counts[j] += v
                if n < 10 or err / k > 0.01 or ok / n < 0.98:
                    bad.add((x, c))
                    continue
                if m < 10:
                    continue
                r = h / m
                if max(r, 1 - r) >= 0.90:
                    bychr[c][x] = int(r > 0.5)
                if anch:
                    global_counts[x][0] += h
                    global_counts[x][1] += m
        check.append([c, *counts, counts[0] / counts[1], counts[3] / counts[2]])
    write(
        o.w / "pedigree_qc.tsv",
        [
            "chr\tmendel_errors\tgenotypes\tinformative_hets\tmatched_hets\tanchored_children\terror_rate\torder_concordance"
        ]
        + ["\t".join(map(str, r)) for r in check],
    )
    for x, (h, m) in global_counts.items():
        if m >= 30 and max(h, m - h) / m >= 0.9:
            agg[x] = int(h > m / 2)
    return direct, bad, agg, bychr


def combine(o):
    direct, bad, train, bychr = truth(o)
    global_calls = defaultdict(list)
    local = defaultdict(list)
    report = []
    cv_global = defaultdict(list)
    cv_local = defaultdict(list)

    def learn(data, truth, method, dest):
        for x, y, p, key in predictor(
            truth, data, method, report, cv_local if dest is local else cv_global
        ):
            dest[x].append((p, y, key))

    # X in male targets only. Prefer the longest group-specific D tract.
    best = {}
    tie = set()
    with (o.w / "phase/X/x.tsv").open() as f:
        for row in f:
            x, g, v = row.split()
            v = float(v)
            if v <= 0:
                continue
            if x not in best or best[x][1] < v:
                best[x] = (int(g) == 0, v)
                tie.discard(x)
            elif best[x][1] == v:
                tie.add(x)
    learn([(x, int(y), v) for x, (y, v) in best.items() if x not in tie], train, "X", global_calls)
    if o.mt_vcf:
        # A low shared fraction alone is weak evidence, particularly for distant pairs.
        mt = defaultdict(dict)
        for x, g, method, v in mt_pairs(o):
            old = mt[method].get(x)
            if not old or old[1] < v:
                mt[method][x] = (1 - g, v)
            elif v == old[1] and old[0] != 1 - g:
                mt[method][x] = (None, v)
        for method, d in mt.items():
            learn(
                [(x, y, v) for x, (y, v) in d.items() if y is not None and v > 0],
                train,
                method,
                global_calls,
            )
        del mt
    total = defaultdict(lambda: [0.0, 0.0])
    singles = []
    labels = {}
    for c in A:
        an = set((o.w / "phase" / c / "anchored").read_text().split())
        for row in (o.w / "phase" / c / "sib.tsv").read_text().splitlines():
            x, v, l, n = row.split()
            v = float(v)
            if x in an:
                total[x][0] += v
                total[x][1] += float(l)
            elif abs(v) > 2:
                singles.append(((x, c), int(v > 0), abs(v)))
                if x in bychr[c]:
                    labels[x, c] = bychr[c][x]
    # Pool the chromosome-only validation scores separately from interchromosomal scores.
    learn(singles, labels, "sib.single", local)
    for b in range(0, 45, 3):
        data = [
            (x, int(v > 0), abs(v))
            for x, (v, l) in total.items()
            if v and (abs(l - b - 1.5) < 3 if x in train else b <= l < b + 3)
        ]
        if data:
            learn(data, train, "sib." + str(b), global_calls)
    write(
        o.w / "validation.tsv",
        ["method\ttraining\tLOO_high\tLOO_correct\tLOO_accuracy"]
        + ["\t".join(map(str, row)) for row in report],
    )

    # Haplotypes on non-scaffolded chromosomes never inherit the genome-wide label.
    def choose(calls):
        if not calls:
            return None
        priority = lambda s: 0 if s == "X" else 1 if s.startswith("sib") else 2 if s == "MT2" else 3
        p = max(c[0] for c in calls)
        ties = [c for c in calls if c[0] == p]
        rank = min(priority(c[2]) for c in ties)
        keep = [c for c in ties if priority(c[2]) == rank]
        if len({c[1] for c in keep}) != 1:
            return None
        _, y, k = keep[0]
        return (p if y else 1 - p, k)

    white = set()
    with (o.dir_king / "meta.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["ancestry"] == "1" and all(math.isfinite(float(row[k])) for k in COV):
                white.add(row["eid"])
    union = set()
    eligible = set()
    stats = []
    validation = []
    for c in A:
        an = set((o.w / "phase" / c / "anchored").read_text().split())
        site = defaultdict(Counter)
        # Held-out offspring are scored from non-parental evidence without the pedigree call.
        # The numerator counts informative transmissions, not individuals.
        with (o.w / "phase" / c / "truth.tsv").open() as f:
            for line in f:
                x, err, n, ok, m, h, k, anch = line.split()
                if (x, c) in bad or int(m) < 10:
                    continue
                if x in an:
                    vote = choose(cv_global.get(x) or global_calls.get(x))
                else:
                    vote = choose(cv_local.get((x, c)) or local.get((x, c)))
                if not vote:
                    continue
                p, method = vote
                site[method].update(children=1, hets=int(m), matched=int(h) if p > 0.5 else int(m) - int(h))
        for k, v in site.items():
            validation.append([c, k, v["children"], v["hets"], v["matched"], v["matched"] / v["hets"]])
        calls = {x: (0.0, "ped") for x in direct if (x, c) not in bad}
        for x in an - direct:
            if vote := choose(global_calls.get(x)):
                calls[x] = vote
        for (x, ch), votes in local.items():
            if ch == c and x not in direct and (vote := choose(votes)):
                calls[x] = vote
        union.update(calls)
        calls = {x: v for x, v in calls.items() if x in white}
        eligible.update(calls)
        out = o.w / "phase" / c / "call.tsv"
        write(
            out, ["eid\tp_h0_mat\tmethod"] + [f"{x}\t{calls[x][0]}\t{calls[x][1]}" for x in sorted(calls)]
        )
        freq = Counter("sib" if k.startswith("sib") else k[:2] for p, k in calls.values())
        stats.append([c, len(an), len(calls), freq["pe"], freq["X"], freq["MT"], freq["sib"]])
    require(eligible, "No usable white British targets with complete covariates")
    write(
        o.w / "coverage.tsv",
        ["chr\tanchored_all\teligible\tpedigree\tX\tmtDNA\tsibling"]
        + ["\t".join(map(str, row)) for row in stats],
    )
    write(
        o.w / "heldout.tsv",
        ["chr\tmethod\tchildren\tinformative_hets\tmatched\tconcordance"]
        + ["\t".join(map(str, r)) for r in validation],
    )
    write(o.w / "eligible", sorted(eligible))
    stats = dict(
        ever_assigned=len(union),
        ever_eligible=len(eligible),
        calibration_truth=len(train),
        direct=len(direct),
        rejected_ped_chrom=len(bad),
        wgs_mt=bool(o.mt_vcf),
    )
    dump(o.w / "orientation.json", stats)
    print(stats)
