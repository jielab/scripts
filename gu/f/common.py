"""Shared GRCh38 input contract. PGEN rows are zero-based, positions are one-based."""

from __future__ import annotations

import csv
import fcntl
import gzip
import json
import os
import re
from array import array
from collections import Counter, defaultdict
from contextlib import contextmanager
from pathlib import Path

import numpy as np
import pgenlib
import pysam

HERE = Path(__file__).resolve().parent
ALL = "Altai Altai.2013 Chagyr Denisova.2013 Denisova25 Denisova3 Goyet Vindija".split()
DEFAULT = "Altai Chagyr Denisova3 Denisova25 Vindija".split()
LENGTH = dict(
    zip(
        [str(c) for c in range(1, 23)] + ["X", "XY"],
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
            156040895,
        ],
    )
)
LIMITS = [0, 10000, 2781479, 155701382, 156030895, 156040895]
BASES = "ACGT"
DT = np.dtype([("pos", "<u4"), ("idx", "<u4"), ("ref", "u1"), ("alt", "u1"), ("info", "<f4")])


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def dump(path, obj):
    path = Path(path)
    path.parent.mkdir(exist_ok=True, parents=True)
    temp = path.with_name(path.name + ".part." + str(os.getpid()))
    temp.write_text(json.dumps(obj, indent=2, default=str, allow_nan=False) + "\n")
    os.replace(temp, path)


def load(p):
    return json.loads(Path(p).read_text())


def tsv(path, header, rows):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "wt", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


@contextmanager
def lock(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a") as f:
        fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
        yield


def stamp(path):
    s = Path(path).stat()
    need(s.st_size > 0, f"empty input {path}")
    return [s.st_size, s.st_mtime_ns]


def chroms(s):
    out = []
    for val in s.split(","):
        v = val.removeprefix("chr")
        if v == "autosome":
            v = "1-22"
        if re.fullmatch(r"\d+-\d+", v):
            lo, hi = map(int, v.split("-"))
            need(1 <= lo <= hi <= 22, "bad chromosome range")
            out.extend(map(str, range(lo, hi + 1)))
        else:
            need(v in LENGTH, f"invalid chromosome {v}")
            out.append(v)
    return list(dict.fromkeys(out))


def part(pos):
    return next(i for i in range(5) if LIMITS[i] < pos <= LIMITS[i + 1])


def psam(file):
    ids, sex, ok = [], [], []
    with open(file) as f:
        head = next(l for l in f if l.strip() and not l.startswith("##")).lstrip("#").split()
        iid = head.index("IID")
        sx = head.index("SEX") if "SEX" in head else None
        fid = head.index("FID") if "FID" in head else None
        for line in f:
            x = line.split()
            if not x:
                continue
            need(len(x) >= len(head), f"truncated PSAM {file}")
            i = x[iid]
            s = x[sx].upper() if sx is not None else "0"
            red = bool(
                re.fullmatch(r"redacted\d*", i, re.I)
                or (re.fullmatch(r"-[1-9]\d*", i) and (fid is None or x[fid] == i))
            )
            ids.append(i)
            sex.append(1 if s in ("1", "M", "MALE") else 2 if s in ("2", "F", "FEMALE") else 0)
            ok.append(not red)
    visible = [i for i, k in zip(ids, ok) if k]
    need(visible and len(set(visible)) == len(visible), f"no usable or duplicate IID: {file}")
    return ids, np.asarray(sex, dtype=np.uint8), np.asarray(ok)


def populations(file):
    data = {}
    with open(file) as f:
        h = f.readline().lower().lstrip("#").split()

        def field(*keys):
            return next((h.index(k) for k in keys if k in h), None)

        i = field("iid", "sample", "sample_id", "id")
        j = field("pop", "population")
        k = field("super_pop", "super_population", "superpop")
        s = field("gender", "sex")
        need(i is not None and j is not None, f"{file}: require sample and pop")
        for line in f:
            t = line.split()
            if not t:
                continue
            need(
                t[i] not in data
                and re.fullmatch(r"[A-Za-z0-9_-]+", t[j])
                and t[j].upper() not in ("NA", "UNKNOWN", "ALL", "NONE"),
                f"invalid metadata for {t[i]}",
            )
            sex = t[s].upper() if s is not None else ""
            data[t[i]] = (
                t[j],
                t[k] if k is not None else "",
                1 if sex in ("MALE", "M", "1") else 2 if sex in ("FEMALE", "F", "2") else 0,
            )
    return data


def roster(cfg, c, data=None):
    ids, sex, ok = data if data is not None else psam(cfg["inputs"][c]["base"] + ".psam")
    n = len(ids)
    if cfg.get("keep"):
        keep = set()
        for line in open(cfg["keep"]):
            x = line.split()
            if x and not x[0].startswith("#") and x[0] not in ("FID", "IID"):
                keep.add(x[1] if len(x) > 1 else x[0])
        ok &= np.fromiter((i in keep for i in ids), bool, n)
    meta = populations(cfg["sample_panel"]) if cfg.get("sample_panel") else {}
    if cfg["target"] == "1kg" or cfg.get("sample_panel"):
        missing = [i for i, k in zip(ids, ok) if k and i not in meta]
        need(
            not missing,
            f"{len(missing)} unmapped IID in sample panel; supply --sample-panel (first {missing[:2]})",
        )
        if c == "X" or cfg.get("keep_males"):
            for j in np.flatnonzero(ok):
                s = meta[ids[j]][2]
                need(not (sex[j] and s and sex[j] != s), f"sex mismatch: {ids[j]}")
                if s:
                    sex[j] = s
    if c == "X" or cfg.get("keep_males"):
        need(not np.any(ok & (sex == 0)), "unknown SEX in male-only analysis")
        ok &= sex == 1
    take = np.flatnonzero(ok).astype(np.uint32)
    need(take.size > 0, "no usable samples")
    labels = [ids[j] for j in take]
    groups = defaultdict(list)
    for j, i in enumerate(labels):
        groups[meta[i][0] if meta else "YGB"].append(j)
    return labels, take, groups, meta


def panel_info(file, c):
    ix = [file + ext for ext in (".tbi", ".csi") if Path(file + ext).is_file()]
    need(len(ix) == 1 and not Path(file + ".aria2").exists(), f"expected one complete index for {file}")
    with pysam.TabixFile(file, index=ix[0]) as f:
        h = f.header
        need(
            "##reference=GRCh38" in h and "##source=GU_archaic_panel" in h,
            f"not a GU GRCh38 panel: {file}",
        )
        names = h[-1].split("\t")[9:]
        need(len(names) == 8 and set(names) == set(ALL), f"unexpected callsets in {file}")
        for k in ("GT", "FT", "SP"):
            need(any(l.startswith("##FORMAT=<ID=" + k + ",") for l in h), f"no FORMAT/{k}: {file}")
        phys = "X" if c == "XY" else c
        need(len(f.contigs) == 1 and f.contigs[0] in (phys, "chr" + phys), f"wrong panel contig: {file}")
        t = f.contigs[0]
        need(
            any(l.startswith(f"##contig=<ID={t},length={LENGTH[c]}") for l in h),
            f"wrong contig length: {file}",
        )
    return dict(vcf=file, index=ix[0], contig=t, names=names)


def decode(fields, columns, ref, alt):
    """Decode called bases, never assume ALT1 is the target. 9 = no usable evidence."""
    if fields[3] != ref or fields[6] not in (".", "PASS"):
        return [9] * len(columns)
    alleles = [ref] + ([] if fields[4] == "." else fields[4].split(","))
    fmt = fields[8].split(":")
    gi, fi, si = [fmt.index(k) for k in ("GT", "FT", "SP")]
    out = []
    for col in columns:
        x = fields[col].split(":")
        if len(x) <= max(gi, fi, si) or x[si] != "1" or x[fi] not in ("PASS", "."):
            out.append(9)
            continue
        gt = x[gi].replace("|", "/").split("/")
        if len(gt) > 2 or "." in gt:
            out.append(9)
            continue
        if not all(a.isdigit() and int(a) < len(alleles) for a in gt):
            raise ValueError(f"invalid GT at {fields[0]}:{fields[1]}")
        bases = [alleles[int(a)] for a in gt]
        if len(bases) == 1:
            bases *= 2
        out.append(bases.count(alt) if all(a in (ref, alt) for a in bases) else 9)
    return out


def panel_join(cfg, c, sites, qc):
    """One indexed scan. Ignore colliding REF records and explicit missing data."""
    if not len(sites):
        return
    a = cfg["inputs"][c]
    cols = [9 + a["names"].index(r) for r in cfg["refs"]]
    pos = sites["pos"]
    j = 0
    pending = None
    last = -1
    with pysam.TabixFile(a["vcf"], index=a["index"], threads=min(4, cfg["cores"])) as f:
        for line in f.fetch(a["contig"], int(pos[0]) - 1, int(pos[-1])):
            p = int(line.split("\t", 2)[1])
            if p < last:
                raise ValueError("unsorted panel")
            last = p
            if pending is not None and p != pending[0]:
                if pending[1] is not None:
                    yield sites[j], pending[1]
                pending = None
                j += 1
            while j < len(pos) and int(pos[j]) < p:
                j += 1
            if j == len(pos):
                break
            if int(pos[j]) != p:
                continue
            x = line.split("\t")
            need(len(x) == 17, f"truncated GU panel at {p}")
            if len(x[3]) != 1:
                continue
            ref, alt = chr(sites[j]["ref"]), chr(sites[j]["alt"])
            if pending is not None:
                pending = (p, None)
                qc["ambiguous_panel_snv"] += 1
                continue
            if x[3] != ref:
                qc["panel_ref_mismatch"] += 1
                pending = (p, None)
                continue
            gt = decode(x, cols, ref, alt)
            pending = (p, gt if min(gt) < 9 else None)
            qc["panel_overlap"] += 1
        if pending is not None and pending[1] is not None:
            yield sites[j], pending[1]


def index_pvar(cfg, c, dest):
    """Sort the site index only. Keep original PGEN offsets for unsorted PVARs."""
    a = cfg["inputs"][c]
    wanted = {r["bp"] for r in cfg.get("leads", []) if r["c"] == c}
    offsets = array("Q", [0])
    ids = {}
    stats = Counter()
    reg = re.compile(rb"(?:^|;)INFO=([^;\t]+)")
    buf = []
    indel = np.zeros(LENGTH[c], bool) if cfg["mode"] == "ibdmix" else None
    raw = dest / "sites.bin"
    with open(a["base"] + ".pvar", "rb") as src, raw.open("wb") as f:
        for l in src:
            if l.startswith(b"#CHROM"):
                need(l.split()[:5] == [b"#CHROM", b"POS", b"ID", b"REF", b"ALT"], "invalid PVAR header")
                info = l.split().index(b"INFO") if b"INFO" in l.split() else None
                break
            if l.startswith(b"##reference=") and re.search(b"GRCh37|hg19", l, re.I):
                raise ValueError("GRCh37 PVAR declaration")
        else:
            raise ValueError("missing PVAR header")
        for line in src:
            if not line.strip():
                continue
            x = line.split()
            i = len(offsets) - 1
            offsets.append(offsets[-1] + 2 + x[4].count(b","))
            p = int(x[1])
            if p <= 0:
                stats["unmapped"] += 1
                continue
            ch = x[0].decode().removeprefix("chr").upper()
            ch = {"23": "X", "25": "XY", "PAR1": "XY", "PAR2": "XY"}.get(ch, ch)
            if ch != c and not (c == "XY" and ch == "X"):
                raise ValueError(f"wrong chromosome {ch} in chr{c}.pvar")
            if p > LENGTH[c]:
                raise ValueError(f"out-of-range chr{c}:{p}")
            if c in ("X", "XY") and (part(p) % 2 == 1) != (c == "XY"):
                stats["other_X_partition"] += 1
                continue
            ref, alt = x[3], x[4]
            if len(ref) != 1 or len(alt) != 1 or ref == alt or ref not in b"ACGT" or alt not in b"ACGT":
                if (
                    indel is not None
                    and any(
                        a not in (b".", b"*") and re.fullmatch(b"[ACGTN]+", a) and len(a) != len(ref)
                        for a in alt.split(b",")
                    )
                    and re.fullmatch(b"[ACGTN]+", ref)
                ):
                    # BED0 range of reference allele plus five flanking bases on each side.
                    indel[max(0, p - 6) : min(LENGTH[c], p - 1 + len(ref) + 5)] = True
                    stats["indel_records"] += 1
                stats["non_biallelic_snv"] += 1
                continue
            if wanted and p in wanted:
                ids[str(i)] = x[2].decode()
            val = float("nan")
            if info is not None:
                m = reg.search(x[info])
                if m and m[1] not in (b".", b"NA"):
                    val = float(m[1])
            buf.append((p, i, ref[0], alt[0], val))
            if len(buf) >= 100000:
                np.asarray(buf, dtype=DT).tofile(f)
                buf.clear()
        np.asarray(buf, dtype=DT).tofile(f)
    ar = np.fromfile(raw, dtype=DT)
    raw.unlink()
    ar = ar[np.argsort(ar["pos"], kind="stable")]
    dup = ar["pos"][1:] == ar["pos"][:-1]
    good = np.ones(len(ar), bool)
    good[1:] &= ~dup
    good[:-1] &= ~dup
    stats["duplicate_snv_rows"] = int((~good).sum())
    if cfg["min_info"] is not None:
        passing = ar["info"] >= np.float32(cfg["min_info"])
        stats["low_or_missing_info"] = int((good & ~passing).sum())
        good &= passing
    ar = ar[good]
    need(len(ar), f"chr{c} no eligible modern SNVs; check INFO and build")
    stats.update(pvar=len(offsets) - 1, eligible=len(ar))
    if indel is not None:
        stats["indel_flank_bp"] = int(indel.sum())
        np.save(dest / "indel.npy", np.packbits(indel, bitorder="little"))
    np.save(dest / "sites.npy", ar)
    if offsets[-1] != 2 * (len(offsets) - 1):
        np.save(dest / "offsets.npy", np.asarray(offsets, dtype=np.uintp))
    dump(dest / "leads.json", ids)
    dump(dest / "index.json", dict(stats))
    return ar


def reader(cfg, c, dest, take):
    args = {}
    if (dest / "offsets.npy").exists():
        args["allele_idx_offsets"] = np.load(dest / "offsets.npy")
    p = pgenlib.PgenReader(os.fsencode(cfg["inputs"][c]["base"] + ".pgen"), **args)
    need(p.get_variant_ct() == load(dest / "index.json")["pvar"], "PGEN/PVAR row count mismatch")
    need(p.get_raw_sample_ct() == cfg["sizes"][c], "PGEN/PSAM row count mismatch")
    if len(take) != p.get_raw_sample_ct():
        p.change_sample_subset(take)
    return p
