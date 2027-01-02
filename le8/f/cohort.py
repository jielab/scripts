"""Baseline-only fields, ICD-10/REF mask, and outcome-blind family partitions."""

from pathlib import Path
from score_paths import score_file
import os, subprocess, shutil
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SCORES = "diet pa smoke sleep bmi nonhdl hba1c bp".split()



def classify(data, trait, cutoff, history="linked"):
    """ICD incidence with baseline-only exclusions. Never select controls by future REF."""
    d = data.reset_index(drop=True)
    def date(key):
        value=pd.to_datetime(d[key],format="%Y-%m-%d",errors="coerce")
        return value.mask(value.isin(pd.to_datetime(["1900-01-01","1901-01-01","1902-02-02","1903-03-03","1909-09-09","2037-07-07"])))
    def bad(key):
        flag = d.get("invalid_" + key, pd.Series(False,index=d.index))
        return (d[key].notna() & date(key).isna()) | flag.astype(str).str.lower().isin(["true","1","1.0"])
    start, birth, death, lost = map(date, ["date_attend","birth_date","date_death","date_lost"])
    end = pd.concat([death, lost, pd.Series(pd.Timestamp(cutoff), index=d.index)], axis=1).min(axis=1)
    valid = start.notna() & ((birth <= start) | birth.isna()) & (start < end)
    for key in ("birth_date","date_death","date_lost"):
        valid &= ~bad(key)
    def evidence(src):
        key = "fod_" + src + "_" + trait
        count = num(d["cnt_" + src + "_" + trait])
        dt = date(key)
        unresolved = bad(key) | (dt < birth) | (dt.isna() & ~count.eq(0)) | (count < 0)
        extra = "cnt_undated_" + src + "_" + trait
        if extra in d:
            unresolved |= num(d[extra]).gt(0)
        return dt, unresolved
    if trait+".t2e" in d:
        years = pd.to_numeric(d[trait+".t2e"], errors="raise")
        flag = pd.to_numeric(d[trait+".Yt2e"], errors="raise")
        if not flag.dropna().isin([0,1]).all():
            raise ValueError("Invalid event indicator for "+trait)
        valid &= np.isfinite(years) & years.gt(0) & flag.notna()
        stop = start + pd.to_timedelta((years.where(valid,0)*365.25).round(),unit="D")
        end = pd.concat([end,stop],axis=1).min(axis=1)
        icd = stop.where(flag.eq(1))
        uncertain = pd.Series(False,index=d.index)
        sources = ["t2e/Yt2e"]
    else:  # Legacy synthetic TSV fixtures
        icd, uncertain = evidence("icd10")
        sources = ["icd10"]
    prior = icd.le(start)
    ref_keys = ["fod_ref_"+trait,"cnt_ref_"+trait]
    if 0 < len(set(ref_keys)&set(d)) < 2:
        raise ValueError("Incomplete REF pair for " + trait)
    if history != "icd" and all(k in d for k in ref_keys):
        ref, ref_bad = evidence("ref")
        prior |= ref.le(start)
        uncertain |= ref_bad
        sources.append("ref")
    if history=="linked":
        for src in ("icd9","srd","gp"):
            k = "fod_"+src+"_"+trait
            if k in d:
                prior |= date(k).le(start)
                uncertain |= bad(k)
                sources.append(src)
        if trait=="t2dm":
            for k,cut in [("dm.baseline",1),("drug.dm",1),("hba1c_ngsp",6.5)]:
                if k in d:
                    prior |= num(d[k]).ge(cut)
                    sources.append(k)
    event = icd.gt(start) & icd.le(end)
    state = pd.Series(np.select([~valid, prior, uncertain, event, death.eq(end)],
                         ["invalid_followup","prevalent","uncertain","incident","death_first"],
                         default="followed"))
    time = (icd.where(event,end)-start).dt.days/365.25
    risk = state.isin(["incident","death_first","followed"])
    return pd.DataFrame(dict(time=time.where(risk),event=event.astype(int),
                             died=state.eq("death_first"),state=state)), "+".join(sources)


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


def read_score(d, path, trait):
    """Validate one YGB score file and align it to the phenotype row order."""
    x = pd.read_csv(path, sep="\t", dtype={"#IID": str}, keep_default_na=False)
    if x.empty or list(x) != ["#IID", trait + ".ALLELE_CT", trait + ".SCORE_SUM"]:
        raise ValueError(f"Invalid PGS header or empty score file: {path}")
    ids = pd.Index(x["#IID"])
    if ids.has_duplicates or ids.isin(["", "NA", "."]).any():
        raise ValueError(f"Missing/duplicate PGS ID: {path}")
    values = x.iloc[:, 1:].apply(pd.to_numeric, errors="raise").to_numpy(dtype=float)
    if not np.isfinite(values).all() or (values[:, 0] < 0).any() or (values[:, 0] % 1).any():
        raise ValueError(f"Invalid PGS values: {path}")
    score = d.eid.map(pd.Series(np.where(values[:,0]>0,values[:,1],np.nan), index=ids))
    matched = int(score.notna().sum())
    if not matched:
        raise ValueError(f"No PGS IDs match phenotype eid: {path}")
    return score, len(x), matched


def load_pgs(d, opt, output, y):
    """Align fresh individual scores by string ID, replacing any cached columns."""
    audit = []
    trait=y
    path = score_file(opt.pgs_dir, trait, opt.pgs_format)
    score, participants, matched = read_score(d, path, trait)
    d[trait + ".pgs"] = score
    audit.append(dict(trait=trait, method=opt.pgs_format, path=str(path),
                      participants=participants, matched=matched, unmatched_phenotypes=len(d)-matched))
    for name, stamp in opt.pgs_files.items():
        if name != path.name: raise ValueError("Unexpected PGS receipt")
        stat = path.stat()
        if [stat.st_size, stat.st_mtime_ns] != stamp:
            raise ValueError(f"PGS input changed during the run: {name}")
    pd.DataFrame(audit).to_csv(output / "pgs_inputs.csv", index=False)


def write_traits(root, codes):
    import tempfile
    specs = {}
    for name, code in codes.items():
        continuous = code == "-"
        role = "primary" if name=="cvd_cad" else (
            "secondary" if name in ("cvd_afib","stroke_i") else "specificity")
        sex = {"ca_breast":"female","ca_prostate":"male"}.get(name,"both")
        specs[name] = dict(trait=name,type="continuous" if continuous else "incident",
                           role="continuous_control" if continuous else role,sex=sex,icd10=code)
    # Concurrent workers publish identical snapshots. No worker reads this shared file.
    with tempfile.NamedTemporaryFile(mode="w",dir=root,delete=False) as f:
        pd.DataFrame(list(specs.values())).to_csv(f,sep="\t",index=False)
    Path(f.name).replace(root/"traits.tsv")
    return specs


def prepare(opt, y, output, tmp):
    root = opt.data
    f = find_file(root, "all")
    if not f:
        raise FileNotFoundError(str(root / "Rdata/all.rds"))
    pgs = [y + ".pgs"]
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
                opt.scores,
                ",".join(opt.Y),
            ],
            check=True,
        )
        definitions = pd.read_csv(tmp/"definitions.tsv",sep="\t",dtype=str,keep_default_na=False)
        codes = dict(zip(definitions.trait, definitions.icd10))
        d = tsv(tmp / "fields.tsv")
        shutil.copyfile(tmp / "endpoint_source.csv", output / "endpoint_source.csv")
        if (tmp / "baseline_audit.csv").exists():
            shutil.copyfile(tmp / "baseline_audit.csv", output / "baseline_audit.csv")
        cutoff = opt.cutoff or (tmp / "followup.txt").read_text().strip()
    else:
        d = tsv(f)
        codes = {}
        for name in opt.Y:
            if "fod_icd10_"+name in d:
                codes[name] = "synthetic"
            elif name in d:
                codes[name] = "-"
            else:
                raise ValueError("Missing TSV target "+name)
        cutoff = opt.cutoff or "2023-04-01"
    opt.study_end=cutoff
    if d.eid.duplicated().any() or d.eid.isna().any() or d.eid.str.strip().isin(["","."]).any():
        raise ValueError("Missing/duplicate eid")
    opt.endpoint = write_traits(opt.analysis_root, codes)[y]
    continuous = opt.endpoint["type"]=="continuous"
    load_pgs(d, opt, output, y)
    pc = [f"PC{i}" for i in range(1, 11) if f"PC{i}" in d]
    if not {"PC1","PC2"} <= set(pc):
        raise ValueError("PC1, PC2 required")
    basics = ["age","sex","tdi"] + pc
    scores = [s + ".pts" for s in SCORES]
    cols = basics + scores + pgs
    missing = set(cols) - set(d)
    if missing:
        raise ValueError("Missing baseline columns " + str(sorted(missing)))
    d["group"] = groups(d,opt)
    d["role_code"] = split_groups(d.group,opt.seed)
    d["sex"] = d.sex.astype(str).str.lower().replace({"female":"0","male":"1","f":"0","m":"1"})
    d[cols] = d[cols].apply(num)
    if not d.sex.dropna().isin([0,1]).all():
        raise ValueError("Unexpected sex labels")
    if ((d[scores]<0)|(d[scores]>100)).any().any():
        raise ValueError("Component scores outside 0 to 100")
    if continuous:
        if y=="edu" and "edu.years" in d:
            raise ValueError("Obsolete education coding")
        target = y
        d["target"] = pd.to_numeric(d[target], errors="raise")
        valid = np.isfinite(d.target)
        if y=="edu" and valid.any() and d.loc[valid,"target"].max()<=7:
            raise ValueError("Expected years of education, check edu.raw")
        sources = target
        flow = dict(observed_target=int(valid.sum()))
    else:
        ep, sources = classify(d,y,cutoff,opt.history)
        flow = ep.state.value_counts().to_dict()
        for key in ("time","event","died"):
            d[key]=ep[key]
        valid = d.time.gt(0)
        if opt.lag:
            valid &= d.time.gt(opt.lag)
    eligible = valid.copy()
    if not opt.all_ancestries:
        eligible &= d["ethnic.c"].astype(str).str.lower().isin(["white","1","1.0"])
    if y in ("ca_breast","ca_prostate"):
        eligible &= d.sex.eq(int(y=="ca_prostate"))
    keep = eligible & np.isfinite(d[cols]).all(axis=1)
    flow.update(total=len(d),at_risk_or_observed=int(valid.sum()),eligible=int(eligible.sum()),
                complete=int(keep.sum()),cutoff=None if continuous else cutoff,
                source=f.name,history_or_target=sources,
                score_source=opt.scores if f.suffix==".rds" else "provided TSV",
                pgs_provenance=opt.pgs_provenance)
    pd.DataFrame([flow]).to_csv(output/"cohort.csv",index=False)
    pd.DataFrame(dict(field=cols,missing_or_nonfinite=(~np.isfinite(d.loc[eligible,cols])).sum().values)
                 ).to_csv(output/"missing.csv", index=False)
    if not keep.any():
        raise ValueError(f"{y}: empty eligible sample. Audit sex, ancestry, follow-up and baseline fields.")
    d=d.loc[keep].copy().reset_index(drop=True)
    pd.DataFrame(dict(score=pgs,n=len(d),mean=d[pgs].mean().values,sd=d[pgs].std().values,
                      unique_values=d[pgs].nunique().values,provenance=opt.pgs_provenance)
                 ).to_csv(output/"pgs_audit.csv", index=False)
    if (d[pgs].std()<1e-12).any():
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
        d["never_smoker"] = smoke.isin(["never","0","0.0"])
    for k in [
        "bmi",
        "bb_LDL",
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
    if not continuous:
        d["case"] = (d.event.eq(1) & d.time.le(opt.horizon)).astype(int)
        d["competing"] = d.died & d.time.le(opt.horizon) & (opt.death=="competing")
        d["control"] = d.time.gt(opt.horizon) | d.competing | (d.time.eq(opt.horizon)&d.event.eq(0))
    if (d.groupby("group").role.nunique()>1).any():
        raise ValueError("Kinship overlap")
    desc=[]
    for role,t in d.groupby("role"):
        row=dict(role=role,n=len(t),families=t.group.nunique(),age_mean=t.age.mean(),
                 female_fraction=t.sex.eq(0).mean(),**t[scores].mean().to_dict())
        if continuous:
            row.update(target_mean=t.target.mean(),target_sd=t.target.std())
        else:
            row.update(events=t.case.sum(),controls=t.control.sum(),competing=t.competing.sum(),
                       censored=(t.case.eq(0)&~t.control).sum())
        desc.append(row)
    pd.DataFrame(desc).to_csv(output/"partitions.csv",index=False)
    return d, basics, scores, pgs


def load_biom(root, layer, d, tmp,coverage=False,proxy=False):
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
    if proxy:
        ix=ids.get_indexer(d.eid); ok=ix>=0
        return np.flatnonzero(ok), np.asarray(x[ix[ok]],np.float32), names, path.name
    bad = {v for v in names if v.lower() in {"eid","iid","fid","event","control","case","time","age","sex","tdi","center","batch","group","date_attend","target"}
           or v.lower().endswith((".pts",".pgs",".t2e",".yt2e")) or v.startswith(("cnt_","fod_","date_"))}
    # Distinguish NMR variables from clinical measurements sharing names.
    if bad:
        raise ValueError(
            "Non-assay or duplicated clinical columns in biom table: " + str(sorted(bad)[:12])
        )
    names = [(layer+"."+v if v in d.columns else v) for v in names]
    if len(set(names))!=len(names): raise ValueError("Duplicate assay names after prefix")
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
    result=rows, arr[keep], np.array(names), path.name
    if coverage:
        # Count even partially assayed people when excluding proteomics families.
        return (*result,np.flatnonzero(ok)[np.isfinite(arr).any(axis=1)])
    return result

