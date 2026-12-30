import gzip
import math

from poe import REG


def inside(r):
    return any(a["chr"] == r["chr"] and int(a["start38"]) <= r["bp"] <= int(a["end38"]) for a in REG)


def results(p, targets=None):
    with gzip.open(p, "rt") as f:
        h = next(f).split()
        idx = [
            h.index(field)
            for field in [
                "CHROM",
                "GENPOS",
                "ID",
                "ALLELE0",
                "ALLELE1",
                "N",
                "BETA",
                "SE",
                "LOG10P",
                "TEST",
            ]
        ]
        for line in f:
            v = line.split()
            if not v or (targets is not None and v[idx[2]] not in targets):
                continue
            c, bp, s, a0, a1, n, b, se, lp, test = [v[i] for i in idx]
            if test != "ADD":
                continue
            try:
                b, se, lp = map(float, (b, se, lp))
                if not (math.isfinite(b) and math.isfinite(se) and se > 0 and lp >= 0):
                    raise ValueError()
            except ValueError:
                continue
            yield dict(chr=c, bp=int(bp), id=s, A0=a0, A1=a1, n=int(n), b=b, se=se, p=10.0**-lp, logp=lp)


def hit(pat, mat):
    if not pat or not mat:
        return ""
    a, b = pat["b"] / pat["se"], mat["b"] / mat["se"]
    if abs(a) > 2 * abs(b):
        return "P"
    if abs(b) > 2 * abs(a):
        return "M"
    if a * b < 0:
        return "B"
    if abs(a) == abs(b):
        return "tie"
    return "PA" if abs(a) > abs(b) else "MA"
