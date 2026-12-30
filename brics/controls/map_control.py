"""Test native LD boundaries against nearby genomic groupings with identical SNP-count spectra."""
import gzip
import hashlib
import json
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from core2 import aligned, atomic_json, atomic_table, read_table
from predictability import (auc_influence, cluster_ci, mean_influence, read_labels, read_people,
                            strata)


def partition(weights, native, chrom, seed, dispersed=False):
    """Order covered SNPs by position. Randomize the order of the native block sizes on each chromosome."""
    weights = weights.sort_values(["BP38","TARGET_ID"], kind="stable").reset_index(drop=True)
    sizes = native.n_snps.to_numpy(int)
    counted = weights.block_id.value_counts().reindex(native.block_id, fill_value=0).to_numpy()
    if (len(counted) != len(sizes) or not np.array_equal(counted, sizes)
            or weights.TARGET_ID.duplicated().any() or sizes.sum() != len(weights)):
        raise ValueError(f"Native feature counts and weights disagree on chromosome {chrom}")
    rng = np.random.default_rng(np.random.SeedSequence([seed, int(chrom)]))
    new_sizes = rng.permutation(sizes)
    weights["bin"] = np.repeat(np.arange(len(sizes)), new_sizes)
    cuts = np.cumsum(sizes)[:-1]
    shifted = np.cumsum(new_sizes)[:-1]
    internal = set(cuts[(cuts > 0) & (cuts < len(weights))])
    new_internal = set(shifted[(shifted > 0) & (shifted < len(weights))])
    # Pseudo-bins carry only the span of their covered variants. Gaps can fall within a span.
    ranges = weights.groupby("bin").BP38.agg(["min","max"]).reindex(range(len(sizes)))
    features = pd.DataFrame(dict(chrom38=chrom, map="SINGLE", n_snps=new_sizes,
        block_id=[f"chr{chrom}.rankbin.{i+1}" for i in range(len(sizes))],
        start38=ranges["min"]-1, end38=ranges["max"]))
    audit = dict(chrom=chrom, n_bins=len(sizes), n_empty=int((sizes==0).sum()), n_snps=len(weights),
        native_internal_cuts=len(internal), control_internal_cuts=len(new_internal),
        shared_internal_cuts=len(internal & new_internal),
        same_position_splits=int((weights.BP38.diff().eq(0) & weights.bin.diff().ne(0)).sum()))
    if dispersed:
        # Use the identical permuted bin sizes, but break physical contiguity.
        # The coordinate range is descriptive only and must never be reused as BED.
        weights["bin"]=rng.permutation(weights.bin.to_numpy())
        ranges=weights.groupby("bin").BP38.agg(["min","max"]).reindex(range(len(sizes)))
        features["start38"]=ranges["min"]-1
        features["end38"]=ranges["max"]
        features["block_id"]=[f"chr{chrom}.dispersed.{i+1}" for i in range(len(sizes))]
        for col in ["control_internal_cuts","shared_internal_cuts","same_position_splits"]:audit[col]=np.nan
    return weights, features, audit


def make_matrix(cfg, home, stage, work, seed):
    from genomics import ensure_frequencies, read_roster, score_batch, write_keep
    source = home/"single.blocks"
    roster = read_roster(home/"cohort/participants.tsv.gz")
    ids = read_table(source/"ids.tsv").id
    if roster.id.tolist() != ids.tolist():
        raise ValueError("Primary region rows differ from cohort order")
    native = pd.read_csv(source/"features.tsv", sep="\t")
    if (not native["map"].eq("SINGLE").all() or native.block_id.duplicated().any()
            or not np.array_equal(native.feature_index, np.arange(len(native)))):
        raise ValueError("Expected the ordered, single-channel BRICS block catalog")
    chroms = sorted(native.chrom38.unique())
    weights_path = source/"allelic_weights.tsv.gz"
    cols = ["CHR","BP38","TARGET_ID","A1","A2","BETA","OFFSET","TRAIN_ALT_FREQ","block_id"]
    # Keep the original per-allele coefficient, orientation, frequency and affine offset; discard gap SNPs.
    for raw in pd.read_csv(weights_path, sep="\t", usecols=cols, dtype={"TARGET_ID":str},
                           chunksize=50000, float_precision="round_trip"):
        for chrom, rows in raw.loc[raw.block_id.notna()].groupby("CHR"):
            if chrom not in chroms:
                raise ValueError("Unexpected chromosome in the original covered weights")
            path = work/f"weights.chr{chrom}.tsv"
            rows.to_csv(path, sep="\t", mode="a", header=not path.exists(), index=False, float_format="%.17g")
    primary = np.load(source/"scores.npy", mmap_mode="r",allow_pickle=False)
    if primary.shape != (len(roster), len(native)):
        raise ValueError("Unexpected primary matrix dimensions")
    x = np.lib.format.open_memmap(work/"scores.npy", mode="w+", dtype="float32", shape=primary.shape)
    write_keep(roster, work/"roster.keep")
    write_keep(roster, work/"train.keep", train_only=True)
    opts = cfg["runtime"]
    batch = int(cfg["scoring"]["batch_size"])
    source_counts, features, start = [], [], 0
    with gzip.open(stage/"variant_bins.tsv.gz","wt") as stream:
        stream.write("chr\ttarget_id\tpos\tnative_block\tcontrol_block\n")
        for chrom in chroms:
            path = work/f"weights.chr{chrom}.tsv"
            w = (pd.read_csv(path, sep="\t", dtype={"TARGET_ID":str}, float_precision="round_trip")
                 if path.is_file() else pd.DataFrame(columns=cols))
            subset = native.loc[native.chrom38.eq(chrom)].sort_values("start38")
            w, bins, audit = partition(w, subset, chrom, seed, dispersed=cfg.get("dispersed_control",False))
            features.append(bins)
            source_counts.append(audit)
            if not w.empty:
                # Use the same PLINK frequency-file format and TRAIN-only estimator as the native run.
                extract = work/f"chr{chrom}.ids"
                w.TARGET_ID.to_csv(extract, index=False, header=False)
                freq = ensure_frequencies(Path(cfg["inputs"]["genotype_dir"])/f"chr{chrom}",
                    work/"train.keep", extract, work/f"chr{chrom}.train", plink=opts["plink"],
                    threads=opts["threads"], memory_mb=opts["plink_memory_mb"])
                check = pd.read_csv(freq,sep="\t",dtype={"ID":str}).set_index("ID",verify_integrity=True).loc[w.TARGET_ID]
                if (not np.array_equal(check.ALT,w.A1) or not np.array_equal(check.REF,w.A2)
                        or not np.allclose(check.ALT_FREQS,w.TRAIN_ALT_FREQ,rtol=1e-10,atol=1e-12,equal_nan=True)):
                    raise ValueError(f"TRAIN allele frequencies differ from the original fit on chromosome {chrom}")
                assigned = w[["CHR","TARGET_ID","BP38","block_id"]].assign(control_block=bins.block_id.to_numpy()[w.bin])
                assigned.to_csv(stream,sep="\t",header=False,index=False)
            for low in range(0,len(bins),batch):
                cols_here = np.arange(low,min(low+batch,len(bins)))
                variable = cols_here[bins.n_snps.to_numpy()[cols_here] > 0]
                x[:,start+cols_here] = 0
                if not len(variable):
                    continue
                part = w.loc[w.bin.isin(variable)].copy()
                matrix = part[["TARGET_ID","A1"]].copy()
                labels = [f"B{i}" for i in variable]
                for i, label in zip(variable, labels):
                    matrix[label] = np.where(part.bin.eq(i), part.BETA, 0.)
                offset = part.groupby("bin").OFFSET.sum().loc[variable].to_numpy()
                values = score_batch(Path(cfg["inputs"]["genotype_dir"])/f"chr{chrom}",roster,matrix,labels,
                    work/"roster.keep",work/"train.keep",work/f"chr{chrom}.{low}", frequencies=freq,
                    plink=opts["plink"], threads=opts["threads"], memory_mb=opts["plink_memory_mb"])
                x[:,start+variable] = values + offset
            start += len(bins)
    x.flush()
    # Compare every participant with the original LD map; no score or case may disappear in the control.
    totals = np.empty(len(roster))
    max_error = 0.
    for i in range(0,len(roster),512):
        a = np.asarray(primary[i:i+512], dtype=float)
        b = np.asarray(x[i:i+512], dtype=float)
        original = a.sum(axis=1)
        err = np.abs(original-b.sum(axis=1))
        budget = 1e-6 + 2e-5 * (np.abs(a).sum(axis=1)+np.abs(b).sum(axis=1))
        if not np.isfinite(err).all() or np.any(err > budget):
            raise ValueError("Control and native maps disagree on covered genomic dosage sum")
        max_error = max(max_error,float(err.max()))
        totals[i:i+len(a)] = original
    audit = pd.DataFrame(source_counts)
    atomic_table(audit, stage/"boundary_overlap.tsv")
    if not cfg.get("dispersed_control") and audit.shared_internal_cuts.sum() >= audit.native_internal_cuts.sum():
        raise ValueError("No internal boundary changed; this control is uninformative")
    catalog = pd.concat(features, ignore_index=True)
    catalog["feature_index"] = np.arange(len(catalog))
    atomic_table(catalog,stage/"features.tsv")
    return x, totals, catalog, max_error


def fit_map(cfg, home, stage, seed):
    from twin_support import fit_arm
    from universal_blocks import global_design
    trait = home.name
    people = read_people(home)
    labels = read_labels(home,trait,people)
    with tempfile.TemporaryDirectory(dir=stage, prefix="work-") as temporary:
        x, totals, features, error = make_matrix(cfg,home,stage,Path(temporary),seed)
        digest = hashlib.sha256()
        with gzip.open(stage/"variant_bins.tsv.gz","rb") as stream:
            for chunk in iter(lambda: stream.read(2**20), b""):
                digest.update(chunk)
        primary_spec = json.loads((home/"single.blocks/weight_spec.json").read_text())
        spec = dict(primary_weights_sha256=primary_spec["uncompressed_sha256"],
                    variant_assignment_sha256=digest.hexdigest(), seed=seed)
        # Same TRAIN families, OOF global baseline, regularization grid, TUNE fitting and covariates as single.regional.
        pred, details = fit_arm(cfg,trait,"control.regional",people,x,features,spec,
                     global_design(people,totals),labels,np.ones(len(people),bool),stage)
        atomic_table(pd.DataFrame({"id":people.id,"control.regional":pred}), stage/"predictions.tsv.gz")
    atomic_json(dict(**spec, max_total_score_error=error, fit=details, test_labels_used=False),stage/"fit.json")


def map_evaluation(home, paths, seeds, out, binary, filename="map.paired.tsv", comparator=None):
    trait = home.name
    people = read_people(home)
    people = people.loc[people.role.eq("test")].reset_index(drop=True)
    y = read_labels(home,trait,people,test=True)
    if np.isinf(y).any() or (binary and not np.isin(y[np.isfinite(y)],[0,1]).all()):
        raise ValueError("Invalid TEST phenotype")
    native = aligned(read_table(home/"single.stack/predictions.tsv.gz"), people.id)["single.regional.prediction"].to_numpy(float)
    if comparator is not None:
        native=aligned(read_table(comparator/"predictions.tsv.gz"),people.id)["control.regional"].to_numpy(float)
    controls = [aligned(read_table(p/"predictions.tsv.gz"),people.id)["control.regional"].to_numpy(float) for p in paths]
    if not all(np.isfinite(p).all() for p in [native,*controls]):
        raise ValueError("Missing predictions on the common TEST roster")
    if binary and any(((p<0)|(p>1)).any() for p in [native,*controls]):
        raise ValueError("Out-of-range disease probability")
    rows = []
    for name, stratum in strata(people,binary,y):
        index = stratum & np.isfinite(y)
        ys, group = y[index], people.group_id.to_numpy()[index]
        base = (native[index]-ys)**2
        n = len(ys)
        if not n:
            continue
        mask = np.ones(n,bool)
        variance = np.var(ys)
        n_auc, inf_auc = auc_influence(ys==1,native[index]) if binary else (np.nan, np.zeros(n))
        losses, aucs, influences = [], [], []
        for seed, p in zip(seeds, controls):
            loss = (p[index]-ys)**2
            losses.append(loss)
            if binary:
                c_auc,c_inf = auc_influence(ys==1,p[index])
                aucs.append(c_auc); influences.append(inf_auc-c_inf)
                delta_auc = n_auc-c_auc
                lo,hi = cluster_ci(delta_auc,inf_auc-c_inf,group)
                rows.append(dict(trait=trait,stratum=name,seed=seed,n=n,metric="AUROC",native=n_auc,
                    control=c_auc,native_minus_control=delta_auc,low=lo,high=hi))
        if binary and np.isfinite(n_auc):
            delta = n_auc - np.mean(aucs)
            lo,hi = cluster_ci(delta,np.mean(influences,axis=0),group)
            rows.append(dict(trait=trait,stratum=name,seed="mean_of_map_aucs",n=n,metric="AUROC",native=n_auc,
                             control=np.mean(aucs),native_minus_control=delta,low=lo,high=hi))
        for seed, loss in zip([*seeds,"mean_of_map_losses"],[*losses,np.mean(losses,axis=0)]):
            point, infl = mean_influence(base-loss, mask)
            lo, hi = cluster_ci(point,infl,group)
            rows.append(dict(trait=trait,stratum=name,seed=seed,n=n,metric="Brier" if binary else "MSE",
                native=base.mean(),control=loss.mean(),native_minus_control=point,low=lo,high=hi))
            if not binary and variance>0:
                # Predictive R² uses estimated TEST mean and variance; include denominator uncertainty.
                infl_var = ((ys-ys.mean())**2-variance)/n
                r2 = -point/variance
                lo,hi = cluster_ci(r2,-infl/variance+point*infl_var/(variance*variance),group)
                rows.append(dict(trait=trait,stratum=name,seed=seed,n=n,metric="predictive_R2",
                    native=1-base.mean()/variance,control=1-loss.mean()/variance,
                    native_minus_control=r2,low=lo,high=hi))
    atomic_table(pd.DataFrame(rows),out/filename)
