"""One-to-one BED0 chain intervals for the archaic VCF and callable masks."""

import bisect, collections, gzip, re, functools


def require(ok, message):
    if not ok:
        raise ValueError(message)


@functools.lru_cache(4096)
def bare(s):
    s = s.removeprefix("chr")
    if re.fullmatch(r"NC_\d{6}\.\d+", s):
        s = str(int(s[3:9]))
    return "X" if s in ("23", "XY", "PAR1", "PAR2") else s


# Chain coordinates are zero-based, half-open. Require a single aligned block
# covering each base on BOTH sides of this chain, including competing contigs.
def unique_ranges(intervals):
    delta = collections.Counter()
    for lo, hi in intervals:
        delta[lo] += 1
        delta[hi] -= 1
    prev = depth = 0
    intervals = []
    for pos, change in sorted(delta.items()):
        if depth == 1 and prev < pos:
            intervals.append((prev, pos))
        prev, depth = pos, depth + change
    return intervals


def intersections(ranges, start, end):
    i = max(0, bisect.bisect_right(ranges, (start, float("inf"))) - 1)
    while i < len(ranges) and ranges[i][0] < end:
        left, right = ranges[i]
        if right > start:
            yield max(left, start), min(right, end)
        i += 1


def chain_blocks(path, chrom, len37, len38):
    src, dst, same = [], [], []
    opener = gzip.open if str(path).endswith(".gz") else open
    active = False
    with opener(path, "rt") as stream:
        for line in stream:
            f = line.split()
            if not f or f[0].startswith("#"):
                continue
            if f[0] == "chain":
                require(not active and len(f) == 13, "Malformed chain header")
                _, _, tn, ts, strand, t, te, qn, qs, sign, q, qe, _ = f
                ts, t, te, qs, q, qe = map(int, (ts, t, te, qs, q, qe))
                require(strand == "+" and sign in ("+", "-"), "Unexpected chain strand")
                require(0 <= t < te <= ts and 0 <= q < qe <= qs, "Chain outside contig")
                on_src, on_dst = bare(tn) == chrom, bare(qn) == chrom
                if on_src:
                    require(
                        ts == len37,
                        f"{tn} source length differs from GRCh37 FASTA. Check chain direction.",
                    )
                if on_dst:
                    require(
                        qs == len38,
                        f"{qn} target length differs from GRCh38 FASTA. Check chain direction.",
                    )
                active = True
                continue
            require(active and len(f) in (1, 3), "Malformed chain block")
            n = int(f[0])
            require(n > 0 and t + n <= te and q + n <= qe, "Invalid chain block size")
            a, b = (q, q + n) if sign == "+" else (qs - q - n, qs - q)
            if on_src:
                src.append((t, t + n))
            if on_dst:
                dst.append((a, b))
            if on_src and on_dst:
                same.append((t, t + n, a, b, sign == "-"))
            t += n
            q += n
            if len(f) == 3:
                dt, dq = map(int, f[1:])
                require(min(dt, dq) >= 0, "Negative chain gap")
                t += dt
                q += dq
            else:
                require(t == te and q == qe, "Chain endpoint mismatch")
                active = False
    require(not active and same, f"No complete same-chromosome chain for {chrom}")
    s_ok, d_ok = unique_ranges(src), unique_ranges(dst)
    aligned = []
    for left, right, a, b, reverse in same:
        for x, y in intersections(s_ok, left, right):
            # Target coordinate j = offset +/- source coordinate i.
            if reverse:
                offset = b - 1 + left
                for u, v in intersections(d_ok, offset - y + 1, offset - x + 1):
                    aligned.append((offset - v + 1, offset - u + 1, offset, -1))
            else:
                offset = a - left
                for u, v in intersections(d_ok, x + offset, y + offset):
                    aligned.append((u - offset, v - offset, offset, 1))
    aligned.sort()
    require(
        aligned and all(a[1] <= b[0] for a, b in zip(aligned, aligned[1:])),
        f"Missing or overlapping retained blocks on {chrom}",
    )
    return aligned
