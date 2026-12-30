"""Educational-attainment correlations across sweetened and unsweetened preparations."""
import argparse
import hashlib
from math import comb
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

PAIRS = {"coffee": ("G741", "G740"), "tea": ("G858", "G857")}
LABELS = dict(G741="Coffee without sugar", G740="Coffee with sugar",
              G858="Tea without sugar", G857="Tea with sugar")
IDS = (*LABELS, "edu")


def screen_bounds(screen):
    """Uniform Wald/Bonferroni bound for any two selected ratings and screened outcome."""
    if screen[["food", "outcome"]].isna().any().any() or screen.duplicated(["food", "outcome"]).any():
        raise ValueError("Screen needs unique food/outcome rows with known IDs")
    n_foods = screen.food.nunique()
    n_outcomes = screen.outcome.nunique()
    if n_foods < 2 or n_outcomes == 0:
        raise ValueError("Screen needs at least two foods and one outcome")
    family = comb(n_foods, 2) * n_outcomes
    critical = norm.isf(0.025 / family)
    rows = []
    for outcome, frame in screen.groupby("outcome", sort=False):
        frame = frame.set_index("food")
        for drink, ids in PAIRS.items():
            row = dict(outcome=outcome, drink=drink, without=ids[0], with_sugar=ids[1],
                       n_foods=n_foods, n_outcomes=n_outcomes, family_size=family)
            rows.append(row)
            if not set(ids) <= set(frame.index):
                row["status"] = "item_absent"
                continue
            pair = frame.loc[list(ids)]
            if pair.food_label.astype(str).str.strip().tolist() != [LABELS[i] for i in ids]:
                raise ValueError("Review food ID / preparation mapping: " + drink)
            if not np.isfinite(pair[["rg", "rg_se", "h2_z_flt", "h2_z_outcome"]]).all().all() or not pair.rg_se.gt(0).all():
                row["status"] = "invalid_marginal_estimate"
                continue
            if (pair[["h2_z_flt", "h2_z_outcome"]] < 4).any().any():
                row["status"] = "low_heritability_precision"
                continue
            delta = pair.rg.iloc[0] - pair.rg.iloc[1]
            se_max = pair.rg_se.sum()
            p_bound = 2 * norm.sf(abs(delta) / se_max)
            row.update(status="ok", rg_without=pair.rg.iloc[0], rg_with=pair.rg.iloc[1],
                       difference=delta, se_upper=se_max, lower_simultaneous=delta-critical*se_max,
                       upper_simultaneous=delta+critical*se_max, p_upper=p_bound,
                       p_upper_fwer=min(1., p_bound*family))
    columns = ["outcome","drink","without","with_sugar","n_foods","n_outcomes","family_size","status",
               "rg_without","rg_with","difference","se_upper","lower_simultaneous","upper_simultaneous",
               "p_upper","p_upper_fwer"]
    return pd.DataFrame(rows, columns=columns)


def fingerprint(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024*1024), b""):
            digest.update(block)
    return digest.hexdigest()


def common_inputs(cache, out, ids=IDS):
    """Make identical, allele-matched, finite HM3 inputs for all regressions in a joint fit."""
    out.mkdir(parents=True, exist_ok=True)
    tables = {}
    records = []
    for trait in ids:
        group = {"edu": "brain", "income": "covs", "Cog": "edu", "NonCog": "edu"}.get(trait,"flt")
        name = f"{group}-{trait}-ldsc.sumstats.gz"
        path = cache/name
        if not path.is_file():
            raise FileNotFoundError(path)
        frame = pd.read_csv(path, sep="\t", usecols=["SNP", "N", "Z", "A1", "A2"])
        if frame.SNP.isna().any() or frame.SNP.duplicated().any():
            raise ValueError(f"Missing or duplicate rsID in {path}")
        frame = frame.set_index("SNP")
        size = len(frame)
        frame = frame[np.isfinite(frame.N) & np.isfinite(frame.Z) & (frame.N > 0)]
        if frame.empty:
            raise ValueError(f"No positive-N finite statistics in {path}")
        threshold = max(80., .001 * frame.N.max())
        tables[trait] = frame[frame.Z.pow(2) <= threshold]
        records.append(dict(trait=trait, source=str(path.resolve()), sha256=fingerprint(path),
                            n_input=size, max_chisq=threshold, n_eligible=len(tables[trait])))
    overlap = tables[ids[0]].index
    for trait in ids[1:]:
        overlap = overlap.intersection(tables[trait].index, sort=False)
    if len(overlap) < 200:
        raise ValueError("Fewer than 200 HM3 SNPs in common for 200 jackknife blocks")
    ref = tables[ids[0]].loc[overlap, ["A1", "A2"]]
    if not (ref.A1.isin(list("ACGT")) & ref.A2.isin(list("ACGT")) & ref.A1.ne(ref.A2)).all():
        raise ValueError("Unexpected HM3 allele in reference-aligned FLT input")
    for trait, record in zip(ids, records):
        subset = tables[trait].loc[overlap]
        if not subset[["A1","A2"]].equals(ref):
            raise ValueError(f"Harmonized alleles disagree in {trait} input")
        path = out/(trait + ".sumstats.gz")
        subset[["N", "Z", "A1", "A2"]].to_csv(path, sep="\t", index=True)
        record.update(n_common=len(subset), common_file=str(path.resolve()))
    pd.DataFrame(records).to_csv(out/"trait_manifest.csv", index=False)


def joint_tests(s, v):
    """Propagate the full covariance in GenomicSEM's column-major vech order."""
    k = len(IDS)
    pairs = [(i,j) for j in range(k) for i in range(j,k)]
    if s.shape != (k,k) or v.shape != (len(pairs),len(pairs)):
        raise ValueError("Unexpected GenomicSEM matrix dimensions")
    weights = np.array([[1,-1,0,0], [0,0,1,-1], [1,-1,-1,1]])
    out = pd.DataFrame(dict(contrast=["coffee", "tea", "coffee_minus_tea"]))
    out[["estimate", "se", "lower", "upper", "p", "p_holm_three"]] = np.nan
    if not (np.isfinite(s).all() and np.isfinite(v).all()):
        return out.assign(status="nonfinite_covariance")
    if not np.allclose(v,v.T) or not np.allclose(s,s.T):
        raise ValueError("GenomicSEM returned an asymmetric covariance matrix")
    if np.linalg.eigvalsh(v).min() < -1.e-8*max(1.e-30,abs(v).max()):
        return out.assign(status="invalid_sampling_covariance")
    h2 = s.diagonal()
    variances = np.array([v[pairs.index((i,i)), pairs.index((i,i))] for i in range(k)])
    if np.any(h2<=0) or np.any(variances<=0):
        return out.assign(status="nonpositive_heritability_or_variance")
    z = h2 / np.sqrt(variances)
    correlations = s[:4,4] / np.sqrt(h2[:4]*h2[4])
    gradients = np.zeros((4,len(pairs)))
    for i in range(4):
        gradients[i,pairs.index((4,i))] = 1/np.sqrt(h2[i]*h2[4])
        gradients[i,pairs.index((i,i))] = -correlations[i]/(2*h2[i])
        gradients[i,pairs.index((4,4))] = -correlations[i]/(2*h2[4])
    for j,w in enumerate(weights):
        if min(z[4], z[:4][w!=0].min()) < 4:
            out.loc[j,"status"] = "low_heritability_precision"
            continue
        d = w @ gradients
        variance = d @ v @ d
        if not np.isfinite(variance) or variance<=0:
            out.loc[j,"status"] = "invalid_contrast_variance"
            continue
        estimate = w @ correlations
        se = np.sqrt(variance)
        half = norm.isf(.025)*se
        out.loc[j, ["estimate", "se", "lower", "upper", "p"]] = [
            estimate, se, estimate-half, estimate+half, 2*norm.sf(abs(estimate)/se)]
        out.loc[j,"status"] = "ok"
    order = out.p.dropna().sort_values().index
    if len(order):
        holm = out.loc[order,"p"].to_numpy() * np.arange(3,3-len(order),-1)
        out.loc[order,"p_holm_three"] = np.minimum(1.,np.maximum.accumulate(holm))
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="command", required=True)
    common = sub.add_parser("common")
    common.add_argument("cache", type=Path)
    common.add_argument("out", type=Path)
    joint = sub.add_parser("joint")
    joint.add_argument("fitted", type=Path)
    joint.add_argument("out", type=Path)
    bounds = sub.add_parser("bounds")
    bounds.add_argument("screen", type=Path)
    bounds.add_argument("out", type=Path)
    args = ap.parse_args()
    if args.command == "common":
        common_inputs(args.cache, args.out)
    elif args.command == "joint":
        s = pd.read_csv(args.fitted/"S.csv", index_col=0)
        if tuple(s.index) != IDS or tuple(s.columns) != IDS:
            raise ValueError("Trait order differs from the input manifest")
        v = pd.read_csv(args.fitted/"V.csv", header=None).to_numpy()
        joint_tests(s.to_numpy(), v).to_csv(args.out, index=False)
    else:
        sep = "\t" if ".tsv" in args.screen.suffixes else ","
        screen_bounds(pd.read_csv(args.screen, sep=sep)).to_csv(args.out, index=False)
