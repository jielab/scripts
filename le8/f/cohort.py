"""Baseline-only fields, ICD-10/REF mask, and outcome-blind family partitions."""

from pathlib import Path
import os, subprocess, shutil
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SCORES = "diet pa smoke sleep bmi nonhdl hba1c bp".split()



# Baseline ICD-10 classification using the REF mask.
def classify(data, trait, cutoff):
    d = data.reset_index(drop=True)
    if d.eid.isna().any() or d.eid.astype(str).str.strip().eq("").any() or d.eid.duplicated().any():
        raise ValueError("Expected one row per participant with a valid eid")

    def dates(key):
        return pd.to_datetime(d[key], format="%Y-%m-%d", errors="coerce")

    def invalid(key):
        return d[key].notna() & dates(key).isna() | d.get("invalid_" + key, False)

    start, birth = dates("date_attend"), dates("birth_date")
    end = pd.concat(
        [dates("date_death"), dates("date_lost"), pd.Series(pd.Timestamp(cutoff), index=d.index)],
        axis=1,
    ).min(axis=1)
    valid = start.notna() & ((birth <= start) | birth.isna()) & (start <= end)
    for key in ("birth_date", "date_death", "date_lost"):
        valid &= ~invalid(key)

    def evidence(source):
        f = f"fod_{source}_{trait}"
        dt = dates(f)
        count = pd.to_numeric(d[f"cnt_{source}_{trait}"], errors="coerce")
        bad = invalid(f) | (dt < birth)
        # Missing date plus zero count is a documented negative. Missing both is unknown.
        unresolved = bad | (dt.isna() & (count.isna() | count.ne(0)))
        return dt, unresolved, dt.notna() & ~bad & dt.le(end)

    icd, icd_unknown, icd_pos = evidence("icd10")
    ref, ref_unknown, ref_pos = evidence("ref")
    ref_undated = ref_unknown & pd.to_numeric(d[f"cnt_ref_{trait}"], errors="coerce").gt(0)
    state = pd.Series(
        np.select(
            [
                ~valid,
                icd_unknown,
                (icd_pos & icd.le(start)) | (ref_pos & ref.le(start)),
                icd_pos,
                ref_pos,
                ref_undated,
                ref_unknown,
            ],
            [
                "invalid_followup",
                "uncertain_icd",
                "prevalent",
                "incident",
                "ref_only",
                "ref_only_undated",
                "uncertain_ref",
            ],
            default="control",
        ),
        index=d.index,
    )
    risk = state.isin(["incident", "control"])
    out = pd.DataFrame(
        {
            "eid": d.eid.astype(str),
            "icd": icd.where(state.isin(["prevalent", "incident"])),
            "icd_state": state,
            "icd_Yt2e": state.eq("incident").astype(float).where(risk),
            "icd_t2e": ((icd.where(state.eq("incident"), end) - start).dt.days / 365.25).where(
                risk
            ),
        }
    )
    return out


def num(x):
    return pd.to_numeric(x, errors="coerce")


def rcmd():
    entry = Path(os.getenv("LE8_RSCRIPT") or os.getenv("WORKFLOW_RSCRIPT") or str(Path(__file__).resolve().parents[2] / "0f/0os.sh"))
    return ["bash", str(entry)] if entry.suffix == ".sh" else [str(entry)]


def find_file(root, name):
    for path in [root / "Rdata", root]:
        for suff in [".rds", ".tsv.gz", ".tsv"]:
            f = path / (name + suff)
            if f.is_file():
                return f


def tsv(f):
    return pd.read_csv(
        f,
        sep="\t",
        dtype={"eid": str, "group": str},
        keep_default_na=False,
        na_values=["", "NA", "NaN"],
        low_memory=False,
    )


def groups(d, opt):
    if opt.groups or "group" not in d:
        g = opt.groups or opt.data / "rap/raw/ygb_kinship_groups.tsv"
        rel = opt.data / "rap/raw/ygb_rel.dat"
        if g.is_file():
            roster = tsv(g)
            if not opt.groups and rel.exists() and rel.stat().st_mtime > g.stat().st_mtime:
                raise ValueError(
                    "KING map predates released pairs. Rebuild or supply validated --groups."
                )
        elif not opt.groups and rel.exists():
            import sys
            sys.path.append(str(HERE.parents[1] / "0f"))
            from ygb_kinship import build_kinship_groups, read_pairs

            roster = pd.DataFrame(build_kinship_groups(read_pairs(rel), d.eid)[0])
        else:
            raise ValueError("Supply group column, --groups eid/group TSV or YGB KING data")
        if roster.eid.duplicated().any():
            raise ValueError("Duplicate eid in group map")
        d["group"] = d.eid.map(roster.set_index("eid").group)
    if d.group.isna().any() or d.group.astype(str).str.strip().eq("").any():
        raise ValueError("Incomplete family assignments")
    return d.group.astype(str)


def split_groups(group, seed):
    # Same label for a family in all diseases, all platforms and every run.
    token = pd.util.hash_pandas_object(
        pd.Series(group).astype(str), index=False, hash_key=f"{seed:016d}"
    ).to_numpy()
    return (token % 1000).astype(int)


def prepare(opt, y, output, tmp):
    root = opt.data
    f = find_file(root, "all")
    if not f:
        raise FileNotFoundError(str(root / "Rdata/all.rds"))
    pgs = [s + ".pgs" for s in opt.genes]
    if f.suffix == ".rds":
        subprocess.run(
            rcmd()
            + [
                str(HERE / "phenotype.R"),
                str(f),
                y,
                str(tmp),
                str(HERE.parents[1] / "0f"),
                str(HERE),
                ",".join(opt.genes),
                opt.scores,
            ],
            check=True,
        )
        d = tsv(tmp / "fields.tsv")
        if (tmp / "baseline_audit.csv").exists():
            shutil.copyfile(tmp / "baseline_audit.csv", output / "baseline_audit.csv")
        cutoff = opt.cutoff or (tmp / "followup.txt").read_text().strip()
    else:
        d = tsv(f)
        cutoff = opt.cutoff or "2023-04-01"
    if d.eid.duplicated().any() or d.eid.isna().any():
        raise ValueError("Missing/duplicate eid")
    endpoint = classify(d, y, cutoff)
    if not d.eid.astype(str).equals(endpoint.eid):
        raise ValueError("Row misalignment")
    if "ethnic.c" not in d and not opt.all_ancestries:
        raise ValueError("Missing ethnic.c. Use --all-ancestries only if appropriate")
    pc = [f"PC{i}" for i in range(1, 11) if f"PC{i}" in d]
    if not {"PC1", "PC2"} <= set(pc):
        raise ValueError("PC1,PC2 required")
    basics = ["age", "sex", "tdi"] + pc
    scores = [s + ".pts" for s in SCORES]
    missing = set(basics + scores + pgs) - set(d)
    if missing:
        raise ValueError("Missing baseline columns " + str(sorted(missing)))
    d["group"] = groups(d, opt)
    d["role_code"] = split_groups(d.group, opt.seed)
    d["sex"] = (
        d.sex.astype(str).str.lower().replace({"female": "0", "male": "1", "f": "0", "m": "1"})
    )
    incl = (
        d["ethnic.c"].astype(str).str.lower().isin(["white", "1", "1.0"])
        if not opt.all_ancestries
        else np.ones(len(d), bool)
    )
    cols = basics + scores + pgs
    d[cols] = d[cols].apply(num)
    bad = (d[scores] < 0) | (d[scores] > 100)
    if bad.any().any():
        raise ValueError("Component scores outside 0 to 100")
    d["time"] = endpoint.icd_t2e
    d["event"] = endpoint.icd_Yt2e
    valid = (d.time > 0) & d.event.notna()
    complete = np.isfinite(d[cols]).all(axis=1)
    keep = valid & incl & complete
    flow = {
        **endpoint.icd_state.value_counts().to_dict(),
        "total": len(d),
        "positive_followup": int(valid.sum()),
        "ancestry_eligible": int((valid & incl).sum()),
        "complete": int(keep.sum()),
        "cutoff": cutoff,
        "primary_source": f.name,
        "score_source": opt.scores if f.suffix == ".rds" else "validated TSV",
        "pgs_provenance": opt.pgs_provenance,
    }
    pd.DataFrame([flow]).to_csv(output / "cohort.csv", index=False)
    pd.DataFrame(
        {
            "field": cols,
            "missing_or_nonfinite": (~np.isfinite(d.loc[valid & incl, cols])).sum().values,
        }
    ).to_csv(output / "missing.csv", index=False)
    d = d.loc[keep].copy().reset_index(drop=True)
    if not set(d.sex.unique()) <= {0, 1}:
        raise ValueError("Unexpected sex labels")
    pd.DataFrame(
        {
            "score": pgs,
            "n": len(d),
            "mean": d[pgs].mean().values,
            "sd": d[pgs].std().values,
            "unique_values": d[pgs].nunique().values,
            "provenance": opt.pgs_provenance,
        }
    ).to_csv(output / "pgs_audit.csv", index=False)
    d[pgs].corr().rename_axis("score").reset_index().to_csv(
        output / "pgs_correlation.csv", index=False
    )
    if (d[pgs].std() < 1e-12).any():
        raise ValueError("Constant PGS")
    if "alcohol.c" in d or "alcohol_status" in d:
        ac = d.get("alcohol.c", d.get("alcohol_status")).astype(str).str.lower()
        d["alcohol_now"] = ac.isin(["current", "2", "2.0"]).astype(float)
        d["alcohol_former"] = ac.isin(["previous", "former", "1", "1.0"]).astype(float)
        d["alcohol_missing"] = (
            ~ac.isin(["never", "0", "0.0"]) & d.alcohol_now.eq(0) & d.alcohol_former.eq(0)
        ).astype(float)
    if "smoke.c" in d:
        smoke = d["smoke.c"].astype(str).str.lower()
        d["current_smoker"] = smoke.isin(["current", "2", "2.0"])
    for k in [
        "bmi",
        "nonhdl",
        "hba1c_ngsp",
        "sbp",
        "dbp",
        "sleep_duration",
        "pa_mins",
        "alcohol_days",
        "alcohol_units",
    ]:
        if k in d:
            d[k] = num(d[k])
    if {"alcohol_days", "alcohol_units", "alcohol_now"} <= set(d):
        dose = d.alcohol_days * d.alcohol_units * 8 / 7
        d["alcohol_dose"] = np.where(d.alcohol_now.eq(1), dose.where(dose >= 0), 0.0)
    d["role"] = np.select(
        [d.role_code < 600, d.role_code < 700, d.role_code < 800],
        ["fit", "tune", "calibrate"],
        default="test",
    )
    d["case"] = ((d.event == 1) & (d.time <= opt.horizon)).astype(int)
    d["control"] = d.time > opt.horizon
    if (d.groupby("group").role.nunique() > 1).any():
        raise ValueError("Kinship overlap")
    desc = []
    for role, x in d.groupby("role"):
        desc.append(
            dict(
                role=role,
                n=len(x),
                families=x.group.nunique(),
                events=int(x.case.sum()),
                controls=int(x.control.sum()),
                censored=int((x.case.eq(0) & ~x.control).sum()),
                age_mean=x.age.mean(),
                female_fraction=x.sex.eq(0).mean(),
                **x[scores].mean().to_dict(),
            )
        )
    pd.DataFrame(desc).to_csv(output / "partitions.csv", index=False)
    return d, basics, scores, pgs


def load_biom(root, layer, d, tmp):
    raw = find_file(root, layer + ".raw")
    path = raw or find_file(root, layer)
    if not path:
        raise FileNotFoundError(f"Missing {layer} input")
    if path.suffix == ".rds":
        subprocess.run(rcmd() + [str(HERE / "biom.R"), str(path), str(tmp)], check=True)
        ids = pd.Index((tmp / "ids").read_text().splitlines())
        names = (tmp / "features").read_text().splitlines()
        x = np.memmap(
            tmp / "biom.bin", dtype="<f4", mode="r", order="F", shape=(len(ids), len(names))
        )
    else:
        tb = tsv(path).set_index("eid")
        ids = tb.index
        names = list(tb.columns)
        x = tb.to_numpy(dtype=np.float32)
    if ids.has_duplicates or ids.isna().any() or len(names) != len(set(names)):
        raise ValueError("Duplicate or missing assay ID")
    bad = set(names).intersection(
        set(d.columns) | {"IID", "FID", "event", "control", "case", "time"}
    ) | {v for v in names if v.lower().endswith((".pgs", ".t2e", ".yt2e"))}
    # Distinguish NMR variables from clinical measurements sharing names.
    if bad:
        raise ValueError(
            "Non-assay or duplicated clinical columns in biom table: " + str(sorted(bad)[:12])
        )
    ix = ids.get_indexer(d.eid)
    ok = ix >= 0
    if not ok.any():
        raise ValueError("No phenotype and assay IDs overlap")
    arr = np.asarray(x[ix[ok]], np.float32)
    arr[~np.isfinite(arr)] = np.nan
    if layer == "met":
        arr[arr < 0] = np.nan
    keep = np.isfinite(arr).mean(1) >= 0.7
    rows = np.flatnonzero(ok)[keep]
    return rows, arr[keep], np.array(names), path.name
