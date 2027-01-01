"""Read REF-aligned GRCh38 typed hardcalls. All internal marker and sample keys are row numbers."""

# YGB marker and sample QC for diploid phasing, including X and PAR.
from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
import gzip
import re

import numpy as np

APOE = {"rs429358": (45411941, 44908684, "T", "C"), "rs7412": (45412079, 44908822, "C", "T")}
BATCHES = ["UNKNOWN"] + [f"Batch_b{i:03d}" for i in range(1, 96)] + [f"UKBiLEVEAX_b{i}" for i in range(1, 12)]
EXTRA = (
    "QC37_POS ARRAY_CODE OFFICIAL_INPUT PASS_BATCH_A PASS_BATCH_B "
    "A_DEN A_CALL B_DEN B_CALL UNKNOWN_CALL MASKED_QC0 KNOWN_CALL_RATE "
    "A_MISS B_MISS ARRAY_CONFLICT RAW_CALLED"
).split()


def op(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def validate(ok, msg):
    if not ok:
        raise ValueError(msg)


def fraction(n, d):
    return f"{n / d:.7f}" if d else "NA"


@lru_cache(maxsize=1)
def batch_lookup(path, size, mtime):
    """Cache one local mapping only for the lifetime of the submitter or worker."""
    result = {}
    with op(path) as f:
        headers = f.readline().strip().lstrip("\ufeff#").lower().split()
        iid = [i for i, k in enumerate(headers) if k in ("eid", "iid")]
        field = [
            i
            for i, k in enumerate(headers)
            if k in ("p22000", "22000", "p22000_i0", "22000-0.0", "f.22000.0.0", "batch")
        ]
        validate(len(iid) == len(field) == 1, f"{path}: expected eid/IID and p22000 columns")
        for n, line in enumerate(f, 2):
            if not line.strip():
                continue
            row = line.split()
            validate(len(row) == len(headers), f"{path}:{n}: bad row, encode missing batches as NA")
            key, raw = row[iid[0]], row[field[0]]
            if re.fullmatch(r"redacted\d*|-[1-9]\d*", key, re.I):
                continue
            validate(key not in result, f"{path}:{n}: repeated IID")
            if raw.upper() in {"NA", ".", "NAN"}:
                val = 0
            else:
                validate(
                    re.fullmatch(r"-?\d+(?:\.0+)?", raw), f"{path}:{n}: expected signed Field 22000 code"
                )
                code = int(raw.split(".")[0])
                validate(-11 <= code <= 95 and code != 0, f"{path}:{n}: invalid Field 22000 batch")
                val = code if code > 0 else 95 - code
            result[key] = val
    return result


def sample_batch_codes(c):
    path = c["batch_file"]
    return batch_lookup(path, *c["inputs"][path][:2])


def set_batches(s, values):
    s.batch = np.asarray(values, dtype=np.uint8)
    n = len(s.batch)
    k = int(np.count_nonzero(s.batch))
    dict.update(
        s.counts,
        batch_known=k,
        batch_unknown=n - k,
        array_axiom=int(np.count_nonzero((s.batch > 0) & (s.batch <= 95))),
        array_bileve=int(np.count_nonzero(s.batch > 95)),
    )
    validate(
        k > 0 and k >= n * 0.99,
        f"Only {k}/{n} eligible IIDs have Field 22000. Check encryption / version of eid vs IID. Need >=99%.",
    )


def chrom(x):
    x = x.upper().removeprefix("CHR")
    return {"23": "X", "25": "XY", "PAR1": "XY", "PAR2": "XY"}.get(x, x)


def columns(header):
    h = header.lstrip("\ufeff#").split()
    # PC loading headings can repeat. Only the explicitly requested names must be unique.
    names = ["rs_id", "affymetrix_snp_id", "chromosome", "position", "array", "in_Phasing_Input"]
    names += [label + "_qc" for label in BATCHES[1:]]
    validate(
        all(h.count(x) == 1 for x in names),
        "Resource 1955 needs unique ID, chr, position, array, phasing and 106 QC fields",
    )
    return len(h), [h.index(x) for x in names]


@dataclass
class Probe:
    bp37: int
    array: int
    official: int
    ok: np.ndarray
    blocked: np.ndarray
    pass_a: int
    pass_b: int


def attach(c, typed):
    """Require a unique ID in the typed files. Disambiguate the QC file using build 37."""
    rows = [v for group in typed.groups.values() for v in group]
    by_name = {}
    for v in rows:
        validate(
            v.name not in by_name and v.name != ".", f"chr{typed.ch}: nonunique or missing typed ID {v.name}"
        )
        by_name[v.name] = v
    if not rows:
        raise ValueError("No candidate markers")
    old = {}
    with open(c["pvar37"]) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            label, bp, name = line.split(None, 3)[:3]
            if name in by_name:
                allowed = {"X", "XY"} if typed.ch in ("X", "XY") else {typed.ch}
                validate(chrom(label) in allowed, f"Unexpected chromosome in 37/typ for {name}")
                validate(name not in old, f"Duplicate 37/typ ID {name}")
                old[name] = int(bp)
    allowed = {"X", "XY"} if typed.ch in ("X", "XY") else {typed.ch}
    with op(c["snp_qc"]) as f:
        width, ix = columns(f.readline())
        for line in f:
            if not line.strip():
                continue
            # Do not materialize all 805,426 x 159 values for each chromosome.
            if ix[:2] == [0, 1]:
                rs, aff = line.split(None, 2)[:2]
                if rs not in old and aff not in old:
                    continue
            r = line.split()
            validate(len(r) == width, "Unexpected field count in Resource 1955")
            rs, aff, lab, pos, arr, flag = [r[i] for i in ix[:6]]
            if chrom(lab) not in allowed:
                continue
            for name in {rs, aff} & old.keys():
                if old[name] != int(pos):
                    continue
                v = by_name[name]
                validate(v.probe is None, f"Ambiguous marker QC match at {name} on chr{typed.ch}")
                if flag in ("NA", ".") and typed.ch in ("X", "XY"):
                    flag = "0"  # no autosomal eligibility requirement on these two segments
                flags = "".join(r[i] for i in ix[6:])
                validate(
                    arr in ("0", "1", "2")
                    and flag in ("0", "1")
                    and len(flags) == 106
                    and set(flags) <= set("01")
                    and all(r[i] in ("0", "1") for i in ix[6:]),
                    f"Invalid array, phasing or batch flag at {name}",
                )
                ok = np.frombuffer(("0" + flags).encode("ascii"), dtype=np.uint8) == 49
                v.probe = Probe(
                    int(pos),
                    int(arr),
                    int(flag),
                    ok,
                    np.flatnonzero(~ok[1:]) + 1,
                    int(ok[1:96].sum()),
                    int(ok[96:].sum()),
                )
    for v in rows:
        if v.probe is None:
            v.reject = "no_qc37_match"
        elif v.name in APOE:
            validate(
                typed.ch == "19" and (v.probe.bp37, v.bp, v.ref, v.alt) == APOE[v.name],
                f"{v.name}: unexpected genome build or alleles",
            )
        elif typed.ch.isdigit() and not v.probe.official and c["panel"] == "core":
            v.reject = "outside_core"
    count = sum(v.probe is not None for v in rows)
    validate(
        count >= 0.99 * len(rows),
        f"Only {count}/{len(rows)} matched Resource 1955. Check the original 37/typ PVAR and ID/build.",
    )
    for seg, group in typed.groups.items():
        keep = [v for v in group if not v.reject]
        validate(keep, f"{seg}: no QC candidates. Check in_Phasing_Input, IDs and chromosome")
        typed.groups[seg] = keep
    typed.batch_qc = BatchQC(typed.samples)
    print(f"chr{typed.ch}: matched {count}/{len(rows)} markers by ID + GRCh37 position; panel={c['panel']}")


class BatchQC:
    def __init__(self, samples):
        b = samples.batch
        self.b = b
        self.sizes = np.bincount(b, minlength=107)
        self.known = int(len(b) - self.sizes[0])
        self.unknown = np.flatnonzero(b == 0)
        self.bileve = np.flatnonzero(b > 95)
        self.members = {}
        self.denominators = {}

    def mask(self, v, g, count):
        # Apply exactly the same mask before sample QC, site QC, BCF and GT checks.
        # Unknown batches keep any released hardcall but never vote on call rates.
        p = v.probe
        if count:
            v.masked = 0
        if not p.blocked.size:
            return
        if p.blocked.size > 16:
            bad = ~p.ok[self.b] & (self.b != 0)
            if count:
                v.masked = int(np.count_nonzero(bad & (g >= 0)))
            g[bad] = -9
        else:
            for k in p.blocked:
                if k not in self.members:
                    self.members[k] = np.flatnonzero(self.b == k)
                where = self.members[k]
                if count:
                    v.masked += int(np.count_nonzero(g[where] >= 0))
                g[where] = -9

    def evaluate(self, c, v, ok):
        p = v.probe
        u = int(np.count_nonzero(ok[self.unknown]))
        b = int(np.count_nonzero(ok[self.bileve]))
        a = v.called - u - b
        key = p.ok.tobytes()
        if key not in self.denominators:
            total = p.ok * self.sizes
            self.denominators[key] = (int(total[1:96].sum()), int(total[96:].sum()))
        da, db = self.denominators[key]
        # A QC flag alone does not prove probe coverage. Do not erase measurements
        # when array labels disagree with calls. Include that chip in QC and flag it.
        conflict = int((p.array == 0 and a > 0) or (p.array == 1 and b > 0))
        if p.array == 0 and not a:
            da = 0
        if (p.array == 1 or v.name in APOE) and not b:
            db = 0
        v.denom = (da, db)
        v.detail = (
            p.bp37,
            p.array,
            p.official,
            p.pass_a,
            p.pass_b,
            da,
            a,
            db,
            b,
            u,
            v.masked,
            fraction(a + b, self.known),
            fraction(da - a, da),
            fraction(db - b, db),
            conflict,
            v.called + v.masked,
        )
        if a + b == 0:
            return "no_pass_calls"
        if (da and da - a > c["geno"] * da) or (db and db - b > c["geno"] * db):
            return "high_chip_missing"
        if a + b < c["min_observed"] * self.known:
            return "low_observed"
        if v.maf < c["min_maf"] and v.seg.isdigit() and not p.official:
            return "low_extension_maf"
        return ""

    def add_expected(self, expected, v):
        da, db = v.denom
        p = v.probe
        if da:
            expected[1:96] += p.ok[1:96]
        if db:
            expected[96:] += p.ok[96:]
        # Unknown-batch samples are evaluated for any available calls only.

    def fail_samples(self, n, expected, mind):
        d = expected[self.b]
        return (n == 0) | ((self.b > 0) & (d - n > mind * d)), d


def details(v):
    if v.detail:
        return v.detail
    p = v.probe
    if p:
        return (p.bp37, p.array, p.official, p.pass_a, p.pass_b) + ("NA",) * (len(EXTRA) - 5)
    return ("NA",) * len(EXTRA)


def report_apoe(typed, out):
    q = typed.batch_qc
    print("ID", "BATCH", "N", "QC", "CALLED_RAW", "CALLED_USED", "MISSING_USED", "STATUS", sep="\t", file=out)
    for v in typed.sites:
        if v.name not in APOE or v.probe is None:
            continue
        with typed.reader(typed.samples.index) as reader:
            g = np.empty(len(q.b), dtype=np.int8)
            reader.read(v.i, g)
        raw = np.bincount(q.b[g >= 0], minlength=107)
        q.mask(v, g, False)
        used = np.bincount(q.b[g >= 0], minlength=107)
        for k, name in enumerate(BATCHES):
            print(
                v.name,
                name,
                q.sizes[k],
                int(v.probe.ok[k]) if k else "NA",
                raw[k],
                used[k],
                q.sizes[k] - used[k],
                v.reject or "kept",
                sep="\t",
                file=out,
            )


def site_status(c, v, n, duplicate, reason):
    """The optional threshold tests a *site* rate, independently of sample --mind."""
    if not v.called:
        return "all_missing"
    if v.seg in ("Y", "MT"):
        return ""
    if duplicate:
        return "duplicate_position"
    if reason:
        return reason
    rate = c["miss_filter"]
    if rate < 1 and (n - v.called) / n > rate:
        return "high_missing"
    return "low_mac" if v.mac < c["mac"] else ""


def inspect(c, typed):
    """Read only the chr19 APOE pair. Final QC uses the post-sample-QC cohort."""
    import sys

    s = typed.samples
    print(f"chr{typed.ch}: eligible before QC {len(s.index)}", dict(s.counts))
    if typed.ch in ("Y", "MT"):
        print("Haploid QC only, no statistical phasing")
        return
    batch = bool(c.get("batch_file"))
    if batch:
        attach(c, typed)
        print(
            "SNP_QC (array_code, official_flag) counts",
            dict(Counter((v.probe.array, v.probe.official) for v in typed.sites if v.probe)),
        )
    print("Candidates", {seg: len(rows) for seg, rows in typed.groups.items()})
    if typed.ch != "19":
        return
    chosen = [v for v in typed.groups["19"] if v.name in APOE]
    validate(
        Counter(v.name for v in chosen) == Counter(APOE.keys()),
        "APOE pair not matched. Inspect the typed PVAR, filters and marker IDs.",
    )
    print("ID", "STATUS", "CALLED", "MISSING", "MISS_FRAC", "MAC", *(EXTRA if batch else ()), sep="\t")
    n = len(s.index)
    dup = Counter(v.bp for v in typed.groups["19"])
    for v, g in typed.calls(chosen, True):
        validate((v.bp, v.ref, v.alt) == APOE[v.name][1:], f"Check GRCh38 alleles for {v.name}")
        ok = g >= 0
        v.called = int(ok.sum())
        ac = int(g[ok].sum())
        v.mac = min(ac, 2 * v.called - ac)
        v.maf = v.mac / (2 * v.called) if v.called else 0
        reason = typed.batch_qc.evaluate(c, v, ok) if batch else ""
        v.reject = site_status(c, v, n, dup[v.bp] > 1, reason)
        print(
            v.name,
            v.reject or "kept",
            v.called,
            n - v.called,
            fraction(n - v.called, n),
            v.mac,
            *(details(v) if batch else ()),
            sep="\t",
        )
    if batch:
        report_apoe(typed, sys.stdout)
        validate(
            not any(v.reject for v in chosen),
            "APOE pre-check failed. Inspect flags and denominators before submitting.",
        )


def audit(c, hap, reference):
    """Compare the two loci by IID, with no individual-level output."""
    import os
    import pgenlib as pg

    def ids(prefix):
        result = {}
        with prefix.with_suffix(".psam").open() as f:
            h = next(x for x in f if x.strip() and not x.startswith("##")).lstrip("#").split()
            k = h.index("IID")
            n = 0
            for line in f:
                row = line.split()
                if not row:
                    continue
                iid = row[k]
                if not REDACTED.fullmatch(iid) and not any(x.lower().startswith("redacted") for x in row):
                    validate(iid not in result, f"Repeated sample in {prefix}.psam")
                    result[iid] = n
                n += 1
        return result, n

    def phased(prefix, target):
        index, n = ids(prefix)
        rows = {}
        with prefix.with_suffix(".pvar").open() as f:
            for i, line in enumerate(x for x in f if x.strip() and not x.startswith("#")):
                ch, pos, name, r, a = line.split(None, 5)[:5]
                if name in APOE:
                    validate(
                        name not in rows and chrom(ch) == "19" and (int(pos), r, a) == APOE[name][1:],
                        f"Review alleles for {name} in {prefix}",
                    )
                    rows[name] = i
        validate(len(rows) == 2, f"Missing APOE pair in {prefix}")
        take = np.fromiter((index.get(k, -1) for k in target), dtype=np.int64)
        shared = take >= 0
        pairs = np.full((2, len(target), 2), -9, dtype=np.int8)
        phase = np.zeros((2, len(target)), dtype=bool)
        with (
            pg.PvarReader(os.fsencode(prefix.with_suffix(".pvar")), omit_chrom=True, omit_pos=True) as pv,
            pg.PgenReader(os.fsencode(prefix.with_suffix(".pgen")), pvar=pv) as reader,
        ):
            validate(reader.get_raw_sample_ct() == n, f"PSAM size mismatch in {prefix}")
            data = np.empty(2 * n, dtype=np.int32)
            flags = np.empty(n, dtype=np.uint8)
            for j, name in enumerate(APOE):
                reader.read_alleles_and_phasepresent(rows[name], data, flags)
                pairs[j, shared] = data.reshape(n, 2)[take[shared]]
                phase[j, shared] = flags[take[shared]] != 0
        gt = pairs.sum(axis=2, dtype=np.int8)
        gt[(pairs < 0).any(axis=2)] = -9
        return shared, gt, phase, pairs[0, :, 0] == pairs[1, :, 0]

    validate(c["chrom"] == "19" and not c["keep"] and not c["pilot_samples"], "audit requires full chr19")
    src = Path(c["src"])
    orig, _ = ids(src)
    wanted, _ = ids(hap / "chr19")
    validate(len(wanted) > 0 and wanted.keys() <= orig.keys(), "Haplotype samples not in typed input")
    indices = np.fromiter((i for i, k in enumerate(orig) if k in wanted), dtype=np.int64)
    order = [k for k in orig if k in wanted]
    del orig, wanted
    s = Samples(c)
    t = Typed(c, s)
    import contextlib, io

    if c.get("batch_file"):
        with contextlib.redirect_stdout(io.StringIO()):
            attach(c, t)
    observed = {}
    known = s.batch[indices] if s.batch is not None else None
    for v, gt in t.calls([v for v in t.groups["19"] if v.name in APOE]):
        validate(
            v.name not in observed and (v.bp, v.ref, v.alt) == APOE[v.name][1:],
            f"Check GRCh38 alleles for {v.name}",
        )
        observed[v.name] = (gt[indices], v.probe.ok[known] if known is not None else None)
    validate(len(observed) == 2, "APOE markers not matched in typed input")
    matched, new, ph, orientation = phased(hap / "chr19", order)
    validate(matched.all() and (new >= 0).all() and ph[new == 1].all(), "Incomplete phased calls")
    shared, lift, lph, lori = phased(reference / "chr19", order)
    validate(shared.any(), "No matching reference IIDs")
    typed = np.stack([observed[name][0] for name in APOE])
    validate(np.array_equal(new[typed >= 0], typed[typed >= 0]), "Phasing changed a usable observed GT")
    print("ID", "STRATUM", "N_NEW", "N_COMPARED", "DISCORDANT", "CONCORDANCE", sep="\t")

    def report(name, label, m, valid, diff):
        k = int((m & valid).sum())
        bad = int((m & valid & diff).sum())
        print(name, label, int(m.sum()), k, bad, fraction(k - bad, k), sep="\t")

    for j, name in enumerate(APOE):
        called = typed[j] >= 0
        if known is None:
            for label, mask in (("typed", called), ("filled", ~called)):
                report(name, label, mask, shared & (lift[j] >= 0), new[j] != lift[j])
            continue
        ok = observed[name][1]
        for label, mask in [
            ("typed_known", called & (known > 0)),
            ("typed_unknown", called & (known == 0)),
            ("filled_BiLEVE", ~called & (known > 95)),
            ("filled_Axiom_qc0", ~called & (known > 0) & (known <= 95) & ~ok),
            ("filled_Axiom_qc1", ~called & (known > 0) & (known <= 95) & ok),
            ("filled_unknown", ~called & (known == 0)),
        ]:
            report(name, label, mask, shared & (lift[j] >= 0), new[j] != lift[j])
    # A complete exchange of both haplotypes within one sample is not a phase difference.
    is_dh = (new == 1).all(axis=0)
    cmp_dh = shared & (lift == 1).all(axis=0) & lph.all(axis=0)
    for label, m in [
        ("double_het_both_typed", (typed == 1).all(axis=0)),
        ("double_het_filled", is_dh & (typed < 0).any(axis=0)),
    ]:
        report("APOE_phase", label, m, cmp_dh, orientation != lori)


# Phase data
import hashlib
import json
import shlex
import subprocess
import pysam.bcftools
import os

import pgenlib as pg
import pysam
from project import Reference, part

LENGTH = dict(
    zip(
        [*map(str, range(1, 23)), "X", "Y"],
        [
            248956422,
            242193529,
            198295559,
            190214555,
            181538259,
            170805979,
            159345973,
            145138636,
            138394717,
            133797422,
            135086622,
            133275309,
            114364328,
            107043718,
            101991189,
            90338345,
            83257441,
            80373285,
            58617616,
            64444167,
            46709983,
            50818468,
            156040895,
            57227415,
        ],
        strict=True,
    )
)
LENGTH["MT"] = 16569
DNA = re.compile("[ACGT]+")
REDACTED = re.compile(r"redacted[0-9]*|-[1-9][0-9]*", re.I)
SEX = {"1": 1, "M": 1, "MALE": 1, "2": 2, "F": 2, "FEMALE": 2}


def column_file(path, sex=False):
    """Optional explicit subset or sex lookup. Never infer sex from haploid calls."""
    if not path:
        return None
    lookup = {}
    with open(path) as src:
        iid, s, has_header = 0, None, False
        for i, line in enumerate(src, 1):
            if not line.strip() or line.startswith("##"):
                continue
            cols = line.lstrip("#").split()
            if "IID" in cols:
                has_header = True
                iid = cols.index("IID")
                if sex:
                    if "SEX" not in cols:
                        raise ValueError(f"{path}: require header IID SEX or FID IID SEX")
                    s = cols.index("SEX")
                continue
            if sex and s is None:
                raise ValueError(f"{path}: require IID and SEX in header")
            if not sex and len(cols) > 1 and not has_header and cols[0] != cols[1]:
                # Multi-column files need a header if FID and IID differ.
                raise ValueError(f"{path}:{i}: use one IID per line or a #FID IID header")
            if len(cols) <= max(iid, s or 0):
                raise ValueError(f"{path}:{i}: missing sample column")
            key = cols[iid]
            if REDACTED.fullmatch(key):
                continue
            val = SEX.get(cols[s].upper(), 0) if sex else 1
            if key in lookup and lookup[key] != val:
                raise ValueError(f"{path}: conflicting entries at row {i}")
            lookup[key] = val
    if not lookup:
        raise ValueError(f"{path}: empty sample list")
    return lookup


class Samples:
    def __init__(self, c):
        self.path = Path(c["src"] + ".psam")
        self.header = []
        self.row_count = 0
        self.counts = Counter()
        self.placeholder_rows = set()
        self.ch = c["chrom"]
        self.override = c["sex_file"] if self.ch in ("X", "Y") else None
        override = column_file(self.override, True)
        keep = column_file(c["keep"])
        active, sexes, seen = [], [], set()
        self.limit = c["pilot_samples"]
        lookup = sample_batch_codes(c) if c.get("batch_file") else None
        codes = []
        with self.path.open() as src:
            for line in src:
                if not line.strip():
                    continue
                self.header.append(line)
                if not line.startswith("##"):
                    break
            if not self.header or "IID" not in self.header[-1].lstrip("#").split():
                raise ValueError(f"{self.path}: no IID header")
            self.cols = cols = self.header[-1].lstrip("#").split()
            iid = cols.index("IID")
            sx = cols.index("SEX") if "SEX" in cols else None
            for line in src:
                row = line.split()
                if not row:
                    continue
                self.row_count += 1
                if self.limit and self.row_count > self.limit:
                    continue
                if len(row) != len(cols):
                    raise ValueError(f"{self.path}: incomplete PSAM row {self.row_count}")
                key = row[iid]
                if REDACTED.fullmatch(key) or any(x.lower().startswith("redacted") for x in row):
                    # Only retain placeholders which impute.sh can unambiguously recognize.
                    if re.fullmatch("redacted[0-9]*", key, re.I) or (
                        re.fullmatch("-[1-9][0-9]*", key)
                        and "FID" in cols
                        and row[cols.index("FID")] == key
                        and (
                            sx is None
                            or row[sx].upper() in ("NA", "0", ".")
                            or self.override
                            or any(re.fullmatch("redacted[0-9]*", x, re.I) for x in row)
                        )
                    ):
                        self.placeholder_rows.add(self.row_count - 1)
                    self.counts["redacted"] += 1
                    continue
                if keep is not None and key not in keep:
                    self.counts["not_in_keep"] += 1
                    continue
                if key in seen:
                    raise ValueError(f"{self.path}: duplicate eligible IID at row {self.row_count}")
                seen.add(key)
                s = SEX.get(row[sx].upper(), 0) if sx is not None else 0
                if override and override.get(key):
                    if s and override[key] != s:
                        raise ValueError(f"{self.path}: conflicting SEX at row {self.row_count}")
                    s = override[key]
                if self.ch in ("X", "Y") and not s:
                    raise ValueError(
                        f"{self.path}: unknown SEX at row {self.row_count}. Supply --sex-file with IID SEX."
                    )
                active.append(self.row_count - 1)
                sexes.append(s)
                if lookup is not None:
                    codes.append(lookup.get(key, 0))
                    if key not in lookup:
                        self.counts["batch_iid_unmatched"] += 1
                    elif not lookup[key]:
                        self.counts["batch_na"] += 1
        if not active:
            raise ValueError(f"{self.path}: no eligible samples")
        self.batch = None
        if lookup is not None:
            set_batches(self, codes)
        self.index = np.asarray(active, dtype=np.uint32)
        self.sex = np.asarray(sexes, dtype=np.uint8)
        self.counts.update(source_rows=self.row_count, before_sample_qc=len(active))
        if self.ch == "Y" and not np.any(self.sex == 1):
            raise ValueError(f"{self.path}: no male samples")
        self.counts["pilot_rows_skipped"] = max(0, self.row_count - self.limit) if self.limit else 0

    def select(self, good):
        self.counts["excluded_low_call"] += int(np.sum(~good))
        if self.batch is not None:
            set_batches(self, self.batch[good])
        self.index, self.sex = self.index[good], self.sex[good]
        self.n = len(self.index) + len(self.placeholder_rows)
        self.counts["masked_placeholders"] = len(self.placeholder_rows)
        self.counts["output_rows"] = self.n
        self.counts["eligible"] = len(self.index)
        self.counts["eligible_males"] = int(np.sum(self.sex == 1))
        # Retain redacted rows as all missing, as in the YGB PFILEs.
        self.dest = np.zeros(len(self.index), dtype=np.intp)
        self.ids = ["s" + str(x + 1) for x in self.index.tolist()]
        if not self.ids:
            raise ValueError("No samples passed sample QC")
        if self.ch not in ("Y", "MT") and len(self.ids) < 2:
            raise ValueError("Population phasing needs multiple eligible samples")

    def write(self, path):
        n, j = 0, 0
        with self.path.open() as src, path.open("w") as out:
            for line in self.header[:-1]:
                out.write(line)
            if self.override and "SEX" not in self.cols:
                out.write(self.header[-1].rstrip() + "\tSEX\n")
            else:
                out.write(self.header[-1])
            for line in src:
                if line.strip() and not line.startswith("##"):
                    break
            for i, line in enumerate(x for x in src if x.strip()):
                if self.limit and i >= self.limit:
                    break
                row = line.split()
                active = j < len(self.index) and i == int(self.index[j])
                if active:
                    self.dest[j] = n
                    s = int(self.sex[j])
                    j += 1
                elif i in self.placeholder_rows:
                    s = 0
                else:
                    continue
                if self.override:
                    if "SEX" in self.cols:
                        row[self.cols.index("SEX")] = str(s)
                    else:
                        row.append(str(s))
                    line = "\t".join(row) + "\n"
                out.write(line)
                n += 1
        if (
            j != len(self.index)
            or n != self.n
            or self.counts["eligible"] + self.counts["masked_placeholders"] != self.n
        ):
            raise ValueError("Sample order changed while processing input")


@dataclass
class Site:
    i: int
    seg: str
    bp: int
    name: str
    ref: str
    alt: str
    reject: str = ""
    called: int = 0
    eligible: int = 0
    mac: int = 0
    maf: float = 0
    probe: object = None
    masked: int = 0
    detail: tuple = ()
    denom: tuple = ()

    @property
    def key(self):
        return "v" + str(self.i + 1)


def interval(ch, bp, end):
    if ch == "X":
        for lo, hi in ((10001, 2781479), (155701383, 156030895)):
            if lo <= end and bp <= hi and not (lo <= bp <= end <= hi):
                return "boundary"
        return part("38", bp)
    if ch == "Y":
        for lo, hi in ((10001, 2781479), (56887903, 57217415)):
            if lo <= end and bp <= hi:
                return "Y_PAR"
    return ch


class Typed:
    def __init__(self, c, samples):
        self.batch_qc = None
        self.prefix = c["src"]
        self.ch = c["chrom"]
        self.contig = "X" if self.ch == "XY" else self.ch
        self.samples = samples
        self.sites, offsets = [], [0]
        self.groups = {seg: [] for seg in c["segments"]}
        self.stats = Counter()
        wanted = None
        if c.get("extract"):
            with open(c["extract"]) as markers:
                wanted = {line.split()[0] for line in markers if line.strip() and not line.startswith("#")}
        with open(self.prefix + ".pvar") as src:
            header = next((x.split() for x in src if x.strip() and not x.startswith("##")), [])
            if header[:5] != ["#CHROM", "POS", "ID", "REF", "ALT"]:
                raise ValueError(f"{self.prefix}: expected plain PVAR with #CHROM POS ID REF ALT")
            for i, line in enumerate(x for x in src if x.strip()):
                lab, pos, name, ref, alt = line.split(None, 5)[:5]
                bp = int(pos)
                label = lab.upper().removeprefix("CHR")
                label = {"23": "X", "24": "Y", "25": "XY", "26": "MT", "M": "MT"}.get(label, label)
                allowed = {"X", "XY", "PAR1", "PAR2"} if self.contig == "X" else {self.contig}
                if label not in allowed:
                    raise ValueError(f"{self.prefix}: unexpected CHROM={lab} at row {i + 1}")
                offsets.append(offsets[-1] + 2 + alt.count(","))
                end = bp + len(ref) - 1
                seg = interval(self.contig, bp, end)
                site = Site(i, seg, bp, name, ref, alt)
                self.sites.append(site)
                if bp < 1 or end > LENGTH[self.contig]:
                    site.reject = "out_of_range"
                elif label in ("XY", "PAR1", "PAR2") and (seg == "X" or label not in ("XY", seg)):
                    site.reject = "wrong_par_label"
                elif seg not in self.groups:
                    site.reject = "outside_requested_segment"
                elif wanted is not None and name not in wanted:
                    site.reject = "not_in_extract"
                elif "," in alt:
                    site.reject = "multiallelic"
                elif ref == alt or not DNA.fullmatch(ref) or not DNA.fullmatch(alt):
                    site.reject = "unsupported_allele"
                else:
                    self.groups[seg].append(site)
        self.offsets = np.asarray(offsets, dtype=np.uintp) if offsets[-1] != 2 * len(self.sites) else None
        for seg, rows in self.groups.items():
            rows.sort(key=lambda x: x.bp)
            if not rows:
                hint = " Check chrXY or the PARs embedded in chrX." if seg.startswith("PAR") else ""
                raise ValueError(f"{self.prefix}: no usable GRCh38 {seg} markers.{hint}")
        with self.reader() as src:
            if src.get_raw_sample_ct() != samples.row_count or src.get_variant_ct() != len(self.sites):
                raise ValueError("PGEN dimensions differ from PVAR/PSAM")

    def reader(self, subset=None):
        return pg.PgenReader(
            os.fsencode(self.prefix + ".pgen"),
            raw_sample_ct=self.samples.row_count,
            variant_ct=len(self.sites),
            allele_idx_offsets=self.offsets,
            sample_subset=subset,
        )

    def check_ref(self, fasta):
        contig = Reference(fasta).contig("chr" + self.contig)
        with pysam.FastaFile(fasta) as fa:
            if fa.get_reference_length(contig) != LENGTH[self.contig]:
                raise ValueError(f"{fasta}: incorrect GRCh38 contig length for {contig}")
            seq = fa.fetch(contig).upper()
        for rows in self.groups.values():
            for v in rows:
                if not seq.startswith(v.ref, v.bp - 1):
                    raise ValueError(
                        f"{self.prefix}: GRCh38 REF mismatch at row {v.i + 1}, {contig}:{v.bp}. Check lift-gen."
                    )

    def calls(self, rows, count=False):
        s = self.samples
        g = np.empty(len(s.index), dtype=np.int8)
        hap = (s.sex == 1) if self.ch in ("X", "Y") else None
        nonmale = (s.sex != 1) if self.ch == "Y" else None
        with self.reader(s.index) as src:
            for v in rows:
                src.read(v.i, g)
                if hap is not None:
                    if nonmale is not None:
                        if count:
                            self.stats["Y_nonmale_calls_masked"] += int(np.count_nonzero(nonmale & (g >= 0)))
                        g[nonmale] = -9
                    bad = hap & (g == 1)
                    if count:
                        self.stats["invalid_male_het_masked"] += int(np.count_nonzero(bad))
                    g[bad] = -9
                if self.batch_qc is not None:
                    self.batch_qc.mask(v, g, count)
                yield v, g

    def sample_qc(self, c, folder):
        s = self.samples
        good = np.ones(len(s.index), dtype=bool)
        if self.ch not in ("Y", "MT"):
            with gzip.open(folder / "sample_exclusions.tsv.gz", "wt", compresslevel=1) as out:
                print("PSAM_ROW", "SEGMENT", "CALLED", "CANDIDATES", sep="\t", file=out)
                for seg, rows in self.groups.items():
                    n = np.zeros(len(s.index), dtype=np.int32)
                    for _, g in self.calls(rows):
                        n += g >= 0
                    fails = n == 0
                    if self.batch_qc is None:
                        fails |= (len(rows) - n) > c["mind"] * len(rows)
                    for i in np.flatnonzero(fails):
                        print(int(s.index[i]) + 1, seg, n[i], len(rows), sep="\t", file=out)
                    good &= ~fails
        s.select(good)
        print("Sample QC", dict(s.counts), flush=True)

    def marker_qc(self, c, folder):
        # A sample can have data only at rejected markers. Remove such samples
        # before SHAPEIT, then recompute AC/AN and missingness on the reduced set.
        s = self.samples
        candidates = self.groups.copy()
        while True:
            bad = np.zeros(len(s.index), dtype=bool)
            self.stats.clear()
            if self.batch_qc is not None:
                self.batch_qc = BatchQC(s)
            for seg, rows in candidates.items():
                self._filter_markers(c, seg, rows, bad, folder)
            if not bad.any():
                break
            s.select(~bad)
        with gzip.open(folder / "sites.tsv.gz", "wt", compresslevel=1) as out:
            print(
                "PVAR_ROW",
                "SEGMENT",
                "POS",
                "ID",
                "REF",
                "ALT",
                "CALLED",
                "MAC",
                "STATUS",
                "N_ELIGIBLE",
                "MISS_FRAC",
                *(EXTRA if self.batch_qc is not None else ()),
                sep="\t",
                file=out,
            )
            for v in self.sites:
                self.stats[v.reject or "kept_" + v.seg] += 1
                print(
                    v.i + 1,
                    v.seg,
                    v.bp,
                    v.name,
                    v.ref,
                    v.alt,
                    v.called,
                    v.mac,
                    v.reject or "kept",
                    v.eligible or "NA",
                    fraction(v.eligible - v.called, v.eligible),
                    *(details(v) if self.batch_qc is not None else ()),
                    sep="\t",
                    file=out,
                )
        self.stats["input_variants"] = len(self.sites)
        kept = [v for vs in self.groups.values() for v in vs]
        if self.ch not in ("Y", "MT"):
            for pct in (5, 50, 80, 95):
                self.stats[f"kept_missing_gt_{pct}pct"] = sum(
                    100 * (v.eligible - v.called) > pct * v.eligible for v in kept
                )
        if self.batch_qc is not None:
            self.stats["official_retained"] = sum(v.probe.official for v in kept)
            self.stats["additional_retained"] = len(kept) - self.stats["official_retained"]
            self.stats["masked_qc0_calls"] = sum(v.masked for v in kept)
            self.stats["array_label_conflicts"] = sum(v.detail[-2] for v in kept)
            self.stats["rescued_vs_pooled_geno"] = sum(
                len(s.index) - v.called - v.masked > len(s.index) * c["geno"] for v in kept
            )
            if self.ch == "19":
                with (folder / "apoe.batches.tsv").open("w") as f:
                    report_apoe(self, f)
        if self.ch == "19":
            for name in APOE:
                v = next((v for v in self.sites if v.name == name), None)
                status = (v.reject or "kept") if v is not None else "missing"
                self.stats[name + "_kept"] = int(status == "kept")
                print(name, status, f"called={v.called}/{v.eligible}" if v else "not found")
        for seg, rows in self.groups.items():
            if len(rows) < (1 if seg in ("Y", "MT") else 2):
                raise ValueError(f"Too few markers after QC for {seg}. Inspect {folder}/sites.tsv.gz")
        print("Final samples", dict(s.counts), "Marker QC", dict(self.stats), flush=True)

    def _filter_markers(self, c, seg, rows, bad, folder):
        s = self.samples
        calls = np.zeros(len(s.index), dtype=np.int32)
        dup = Counter(v.bp for v in rows)
        passed = []
        male = s.sex == 1 if self.ch in ("X", "Y") else None
        n = int(male.sum()) if self.ch == "Y" else len(s.index)
        expected = np.zeros(107, dtype=np.int64)
        for v, g in self.calls(rows, True):
            v.reject = ""
            ok = g >= 0
            v.eligible = n
            v.called = int(np.count_nonzero(ok))
            ac = int(g.sum(dtype=np.int64)) + 9 * (len(g) - v.called)
            an = v.called * 2
            if male is not None:
                # PLINK counts a male X/Y allele twice in its biallelic hardcall.
                valid = male & ok
                ac -= int(np.count_nonzero(valid & (g == 2)))
                an -= int(np.count_nonzero(valid))
            v.mac = min(ac, an - ac)
            v.maf = v.mac / an if an else 0
            reason = self.batch_qc.evaluate(c, v, ok) if self.batch_qc is not None else ""
            v.reject = site_status(c, v, n, dup[v.bp] > 1, reason)
            if not v.reject:
                passed.append(v)
                calls += ok
                if self.batch_qc is not None:
                    self.batch_qc.add_expected(expected, v)
        self.groups[seg] = passed
        if seg not in ("Y", "MT") and passed:
            if self.batch_qc is not None:
                failed, denominator = self.batch_qc.fail_samples(calls, expected, c["mind"])
            else:
                denominator = np.full(len(calls), len(passed))
                failed = (calls == 0) | ((len(passed) - calls) > c["mind"] * len(passed))
            if failed.any():
                with gzip.open(folder / "sample_exclusions.tsv.gz", "at", compresslevel=1) as out:
                    for j in np.flatnonzero(failed):
                        print(
                            int(s.index[j]) + 1,
                            seg + "_retained",
                            calls[j],
                            int(denominator[j]) if s.batch is None or s.batch[j] else "NA",
                            sep="\t",
                            file=out,
                        )
            bad |= failed


# BCF emission, phasing and validated PGEN publication.
# The numerical BCF representation of 0/0, 0/1, 1/1, ./.
# SHAPEIT accepts X haploids as homozygous diploids plus --haploids.
ENCODE = np.array([[2, 2], [2, 4], [4, 4], [0, 0]], dtype=np.int32)


def emit_bcf(path, typed, seg, threads):
    s = typed.samples
    ch = typed.contig
    header = (
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID=chr{ch},length={LENGTH[ch]}>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##INFO=<ID=AC,Number=A,Type=Integer,Description="ALT count in the diploid encoding">\n'
        '##INFO=<ID=AN,Number=1,Type=Integer,Description="Called alleles in the diploid encoding">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(s.ids) + "\n"
    )
    import cyvcf2

    writer = cyvcf2.Writer.from_string(str(path), header, mode="wb1")
    try:
        if threads > 1:
            writer.set_threads(min(threads, 8))
        for v, g in typed.calls(typed.groups[seg]):
            ac = int(g.sum(dtype=np.int64)) + 9 * (len(g) - v.called)
            g[g < 0] = 3
            rec = writer.variant_from_string(
                f"chr{ch}\t{v.bp}\t{v.key}\t{v.ref}\t{v.alt}\t.\tPASS\tAC={ac};AN={2 * v.called}"
            )
            rec.set_format("GT", ENCODE[g])
            if writer.write_record(rec) != 0:
                raise OSError(f"BCF write failed at {v.key}")
    finally:
        writer.close()
    pysam.bcftools.index("-f", "--threads", str(min(threads, 8)), str(path))
    count = int(pysam.bcftools.index("-n", str(path)).strip())
    if count != len(typed.groups[seg]):
        raise ValueError(f"Truncated BCF for {seg}: {count} markers")


def phase(c, typed, seg, folder):
    src = folder / (seg + ".input.bcf")
    dest = folder / (seg + ".phased.bcf")
    done = folder / (seg + ".ready")
    if done.is_file() and dest.is_file():
        st = dest.stat()
        if json.loads(done.read_text()) == [st.st_size, st.st_mtime_ns, st.st_ino]:
            print(f"{seg}: reusing completed SHAPEIT result")
            return dest
    emit_bcf(src, typed, seg, c["threads"])
    args = [
        c["tool"],
        "--input",
        str(src),
        "--region",
        "chr" + typed.contig,
        "--map",
        c["maps"][seg],
        "--thread",
        str(c["threads"]),
        "--seed",
        str(c["seed"]),
        "--output",
        str(dest),
        "--log",
        str(folder / (seg + ".shapeit.log")),
    ]
    if seg == "X" and (typed.samples.sex == 1).any():
        hap = folder / "X.haploids.txt"
        hap.write_text(
            "".join(x + "\n" for x, s in zip(typed.samples.ids, typed.samples.sex, strict=True) if s == 1)
        )
        args += ["--haploids", str(hap)]
    if not any(v.mac >= 5 for v in typed.groups[seg]):
        raise ValueError(
            f"{seg}: no informative PBWT markers with MAC >= 5. Check the input or increase the pilot size."
        )
    for x in (done, dest, Path(str(dest) + ".csi")):
        x.unlink(missing_ok=True)
    print(shlex.join(args), flush=True)
    subprocess.run(args, check=True)
    if not dest.is_file() or not dest.stat().st_size:
        raise ValueError(f"{seg}: SHAPEIT did not produce a BCF")
    pysam.bcftools.index("-f", "--threads", str(min(8, c["threads"])), str(dest))
    if int(pysam.bcftools.index("-n", str(dest)).strip()) != len(typed.groups[seg]):
        raise ValueError(f"{seg}: SHAPEIT output marker count changed")
    st = dest.stat()
    from submission_io import atomic_json

    atomic_json(done, [st.st_size, st.st_mtime_ns, st.st_ino])
    src.unlink()
    Path(str(src) + ".csi").unlink()
    return dest


def checked_calls(typed, seg, path, threads):
    s = typed.samples
    pairs = np.full((s.n, 2), -9, dtype=np.int32)
    if seg == "MT":
        # Preserve PLINK's mixed mitochondrial hardcalls as unphased, not a pair of haplotypes.
        for v, g in typed.calls(typed.groups[seg]):
            pairs[s.dest, 0] = np.where(g < 0, -9, g // 2)
            pairs[s.dest, 1] = np.where(g < 0, -9, (g + 1) // 2)
            typed.stats["MT_mixed_unphased"] += int(np.count_nonzero(g == 1))
            typed.stats["MT_calls"] += int(np.count_nonzero(g >= 0))
            yield v, pairs
        return
    if seg == "Y":
        for v, g in typed.calls(typed.groups[seg]):
            allele = np.where(g < 0, -9, g // 2)
            pairs[s.dest, 0] = pairs[s.dest, 1] = allele
            typed.stats["Y_haploid_calls"] += int(np.count_nonzero(g >= 0))
            yield v, pairs
        return
    import cyvcf2

    bcf = cyvcf2.VCF(str(path), threads=min(8, threads))
    try:
        if bcf.samples != s.ids:
            raise ValueError(f"{seg}: SHAPEIT sample identities/order changed")
        male = s.sex == 1 if seg == "X" else None
        for v, g in typed.calls(typed.groups[seg]):
            r = next(bcf, None)
            if r is None or (r.CHROM, r.POS, r.ID, r.REF, r.ALT) != (
                "chr" + typed.contig,
                v.bp,
                v.key,
                v.ref,
                [v.alt],
            ):
                raise ValueError(f"{seg}: variant missing, reordered or recoded at {v.key}")
            gt = r.genotype.array()
            if gt.shape != (len(g), 3) or np.min(gt[:, :2]) < 0 or np.max(gt[:, :2]) > 1:
                raise ValueError(f"{seg}: missing or non-biallelic output calls at {v.key}")
            het = gt[:, 0] != gt[:, 1]
            if np.any(het & (gt[:, 2] != 1)):
                raise ValueError(f"{seg}: unphased heterozygote at {v.key}")
            if male is not None and np.any(male & het):
                raise ValueError(f"{seg}: heterozygous haploid after SHAPEIT at {v.key}")
            diff = (g >= 0) & (g != gt[:, 0] + gt[:, 1])
            if np.any(diff):
                raise ValueError(f"{seg}: {np.count_nonzero(diff)} valid hardcalls changed at {v.key}")
            typed.stats["called_checked"] += v.called
            typed.stats["filled_missing_or_invalid"] += len(g) - v.called
            typed.stats["phased_hets"] += int(np.count_nonzero(het))
            pairs[s.dest, :] = gt[:, :2]
            yield v, pairs
        if next(bcf, None) is not None:
            raise ValueError(f"{seg}: extra SHAPEIT output rows")
    finally:
        bcf.close()


def save_pfile(c, typed, paths, stage):
    s = typed.samples
    n = sum(map(len, typed.groups.values()))
    s.write(stage / "data.psam")
    digest = hashlib.sha256()
    simple = c["chrom"] in ("Y", "MT")
    pgen = os.fsencode(stage / "data.pgen")
    with (
        pg.PgenWriter(
            pgen, s.n, variant_ct=n, nonref_flags=False, hardcall_phase_present=not simple
        ) as writer,
        (stage / "data.pvar").open("w") as pvar,
    ):
        pvar.write("##assembly=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\n")
        for seg, path in paths.items():
            for v, pairs in checked_calls(typed, seg, path, c["threads"]):
                print(c["chrom"], v.bp, v.name, v.ref, v.alt, sep="\t", file=pvar)
                digest.update(pairs)
                writer.append_alleles(pairs.ravel(), all_phased=not simple)
    # Read back every allele, its order and the phase bit on every heterozygote.
    check = hashlib.sha256()
    alleles = np.empty(2 * s.n, dtype=np.int32)
    phased = np.empty(s.n, dtype=np.uint8)
    with pg.PgenReader(pgen, raw_sample_ct=s.n, variant_ct=n) as r:
        for i in range(n):
            r.read_alleles_and_phasepresent(i, alleles, phased)
            het = alleles[::2] != alleles[1::2]
            if (
                (not simple and np.any(het & (phased == 0)))
                or (c["chrom"] == "Y" and np.any(het))
                or (c["chrom"] == "MT" and np.any(het & (phased != 0)))
            ):
                raise ValueError(f"Phase/ploidy error in final PGEN at row {i + 1}")
            check.update(alleles)
    if check.digest() != digest.digest():
        raise ValueError("PGEN readback failed: allele order or genotypes changed")
    typed.stats.update(
        output_variants=n,
        output_samples=s.n,
        hardcall_mismatches=0,
        unphased_hets=typed.stats["MT_mixed_unphased"],
    )
    return check.hexdigest()


def process(c, folder, stage):
    samples = Samples(c)
    typed = Typed(c, samples)
    if c.get("batch_file"):
        attach(c, typed)
    typed.check_ref(c["fasta"])
    typed.sample_qc(c, folder)
    typed.marker_qc(c, folder)
    paths = {}
    for seg in typed.groups:
        paths[seg] = None if seg in ("Y", "MT") else phase(c, typed, seg, folder)
    try:
        digest = save_pfile(c, typed, paths, stage)
    except ValueError:
        # A BCF producing invalid GTs/metadata must never be reused on retry.
        for seg in paths:
            (folder / (seg + ".ready")).unlink(missing_ok=True)
        raise
    qc = dict(
        chrom=c["chrom"],
        panel=c.get("panel", "haploid"),
        miss_filter=c["miss_filter"],
        method={"Y": "male non-PAR haploid QC", "MT": "mitochondrial hardcalls, no statistical phasing"}.get(
            c["chrom"], "SHAPEIT5 5.1.2 phase_common"
        ),
        samples=dict(samples.counts),
        markers_and_calls=dict(typed.stats),
        allele_order_sha256=digest,
    )
    from submission_io import atomic_json

    atomic_json(folder / "qc.json", qc)
    with (folder / "qc.tsv").open("w") as out:
        out.write("section\tmetric\tcount\n")
        for label, d in [("samples", samples.counts), ("markers_and_calls", typed.stats)]:
            for k, v in sorted(d.items()):
                print(label, k, v, sep="\t", file=out)
    return qc
