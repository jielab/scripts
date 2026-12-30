"""Read the standard signed release once. Keep all dense variants for regional tests."""

from pathlib import Path
import gzip
import numpy as np
import pandas as pd


def bh(p):
    v = np.asarray(p, float)
    out = np.full(v.shape, np.nan)
    i = np.flatnonzero(np.isfinite(v))
    i = i[np.argsort(v[i])]
    out[i] = np.minimum(
        1, np.minimum.accumulate((v[i] * len(v) / np.arange(1, len(i) + 1))[::-1])[::-1]
    )
    return out


def resolve(o):
    files = {}
    builds = {}
    for y in o.Y:
        f = o.gwas / y / "gwas" / (y + ".gz")
        if not f.is_file():
            raise FileNotFoundError(f)
        vals = {
            v.read_text().strip()
            for v in (Path(str(f) + ".grch"), f.parent.parent / "qc" / (y + ".grch"))
            if v.is_file()
        }
        if o.build:
            vals.add(o.build)
        if len(vals) != 1 or not vals <= {"37", "38"}:
            raise ValueError("Verify genome build for " + y)
        files[y] = f
        builds[y] = vals.pop()
    if len(set(builds.values())) != 1:
        raise ValueError("Mixed builds. Harmonize before analysis")
    return files, next(iter(builds.values()))


def read_leads(f, y, choice):
    suffixes = ["clumps2", "clumps", "jma.cojo2", "jma.cojo"] if choice == "auto" else [choice]
    for suffix in suffixes:
        path = f.parent / (y + "." + suffix)
        if not path.exists() or not path.stat().st_size:
            continue
        t = pd.read_csv(path, sep=r"\s+", dtype=str)
        t.columns = [k.upper().lstrip("#") for k in t]
        idcol = next((k for k in ["ID", "SNP", "RSID"] if k in t), None)
        if not idcol:
            raise ValueError("Expected ID or SNP in " + str(path))
        z = t[idcol].dropna()
        # Repeated ambiguous lead IDs are never instruments.
        return (
            set(z[~z.duplicated(keep=False)]) - set([".", ""]),
            suffix,
            path.stat().st_mtime < f.stat().st_mtime,
        )
    return set(), "absent", False


def stage(o, f, y, build, tmp):
    tmp.mkdir()
    leads, kind, stale = read_leads(f, y, o.instruments)
    used = []
    cols = "SNP CHR POS EA NEA BETA SE P".split()
    with gzip.open(f, "rt") as fh:
        header = fh.readline().split()
    if not set(cols) <= set(header):
        raise ValueError(f"{f} needs {cols}")
    extras = [s for s in ["EAF", "N"] if s in header]
    n = 0
    kept = 0
    eligible = 0
    for chunk in pd.read_csv(f, sep=r"\s+", usecols=cols + extras, dtype=str, chunksize=o.chunk):
        n += len(chunk)
        for c in ("EAF", "N"):
            if c not in chunk:
                chunk[c] = np.nan
        chunk["CHR"] = chunk.CHR.str.replace("^chr", "", regex=True, case=False)
        for c in "CHR POS BETA SE P EAF N".split():
            chunk[c] = pd.to_numeric(chunk[c], errors="coerce")
        for c in ["EA", "NEA"]:
            chunk[c] = chunk[c].str.upper()
        ok = (
            chunk.CHR.isin(range(1, 23))
            & chunk.POS.between(1, 300000000)
            & (chunk.POS % 1 == 0)
            & chunk.P.between(0, 1)
            & (chunk.SE > 0)
        )
        ok &= (
            np.isfinite(chunk.BETA) & np.isfinite(chunk.SE) & chunk.SNP.notna() & ~chunk.SNP.eq(".")
        )
        ok &= chunk.EA.isin(list("ACGT")) & chunk.NEA.isin(list("ACGT")) & chunk.EA.ne(chunk.NEA)
        ok &= chunk.EAF.isna() | chunk.EAF.between(0.01, 0.99)
        ok &= ~((chunk.CHR == 6) & chunk.POS.between(25000000, 34000000))
        # Symmetric alleles are ambiguous under DNA strand reversal.
        ok &= ~(chunk.EA + chunk.NEA).isin(["AT", "TA", "CG", "GC"])
        d = chunk.loc[ok, cols + ["EAF", "N"]].copy()
        d[["CHR", "POS"]] = d[["CHR", "POS"]].astype("int32")
        if d.empty:
            continue
        kept += len(d)
        used.extend(d.SNP[d.SNP.isin(leads)].tolist())
        eligible += int((d.P <= o.p_lead).sum())
        for chrom, k in d.groupby("CHR"):
            target = tmp / f"{chrom}.tsv"
            k.drop(columns="CHR").to_csv(
                target, sep="\t", mode="a", header=not target.exists(), index=False
            )
    if not kept:
        raise ValueError("No valid autosomal SNPs in " + str(f))
    from collections import Counter

    valid = {s for s, x in Counter(used).items() if x == 1}
    meta = dict(
        trait=y,
        build=build,
        source=str(f),
        source_bytes=f.stat().st_size,
        source_mtime_ns=f.stat().st_mtime_ns,
        total=n,
        passed_before_position_check=kept,
        genomewide=eligible,
        lead_source=kind,
        lead_file_older=stale,
        leads=len(leads),
        unique_matched_leads=len(valid),
        EAF_column="EAF" in header,
    )
    return valid, meta


def read_chr(path, lead):
    d = pd.read_csv(path, sep="\t", dtype={"SNP": str})
    d = d.loc[~d.POS.duplicated(keep=False)].sort_values("POS").reset_index(drop=True)
    d["instrument"] = d.SNP.isin(lead)
    return d


def harmonize(a, b):
    s = a.merge(b, on="POS", suffixes=("1", "2"), validate="1:1", sort=False)
    one = s.EA1 + s.NEA1
    two = s.EA2 + s.NEA2
    rev = two.str.translate(str.maketrans("ACGT", "TGCA"))
    direct = (one == two) | (one == rev)
    flip = (one == two.str[::-1]) | (one == rev.str[::-1])
    keep = direct ^ flip
    s["swap"] = flip
    s["strand"] = (one == rev) | (one == rev.str[::-1])
    s.loc[flip, "BETA2"] *= -1
    s.loc[flip, "EAF2"] = 1 - s.loc[flip, "EAF2"]
    badfreq = abs(s.EAF1 - s.EAF2) > 0.20
    audit = dict(
        n1=len(a),
        n2=len(b),
        same_position=len(s),
        allele_excluded=int((~keep).sum()),
        frequency_excluded=int((keep & badfreq).sum()),
        swapped=int((keep & flip & ~badfreq).sum()),
    )
    s = s[keep & ~badfreq].copy()
    audit.update(
        shared=len(s),
        rsid_discordant=int(s.SNP1.ne(s.SNP2).sum()),
        missing_eaf=int((s.EAF1.isna() | s.EAF2.isna()).sum()),
    )
    return s.reset_index(drop=True), audit
