"""CPU controls on the identical consensus-block representation used by BRICS.

Actual R glmnet and actual CPU LightGBM estimate corrections to the same frozen
CSx baseline. TRAIN uses family-OOF baseline residuals/offsets. TUNE selects
regularization, early stopping and a blend containing zero. No held-out Y enters.
"""
from __future__ import annotations

# Block models
import json
import os
from pathlib import Path
import subprocess
import tempfile
import joblib
from core2 import is_binary
import numpy as np
import pandas as pd
from scipy.special import expit, logit
from core2 import identified, aligned, atomic_table, atomic_json, check_roles, rscript_command
from abm2 import check_oof

PRIMARY = "csx.population"


class BlockTransform:
    """TRAIN-only centering and one scale, retaining relative block amplitude."""
    def fit(self, features, rows, chunk=512):
        self.width = int(features.shape[1])
        mean = np.zeros(self.width); m2 = mean.copy(); n = 0
        for start in range(0, len(rows), chunk):
            x = np.asarray(features[rows[start:start+chunk]], dtype=np.float64)
            if not np.isfinite(x).all():
                raise ValueError("Consensus scores must be finite; structural empty blocks are zero")
            count = len(x); batch_mean = x.mean(0); delta = batch_mean-mean
            m2 += np.square(x-batch_mean).sum(0)+delta**2*n*count/(n+count)
            mean += delta*count/(n+count); n += count
        if n < 20:
            raise ValueError("Block models need at least 20 observed TRAIN outcomes")
        variance = m2/n
        self.active = np.flatnonzero(variance > 1e-20)
        if not len(self.active):
            raise ValueError("All consensus block features are constant in TRAIN")
        self.mean = mean[self.active]
        self.scale = float(np.sqrt(variance[self.active].sum()))
        self.n_train = int(n)
        return self

    def transform(self, values):
        x = np.asarray(values, dtype=np.float32)
        if x.ndim != 2 or x.shape[1] != self.width or not np.isfinite(x).all():
            raise ValueError("Consensus feature width/nonfinite input differs from fitted model")
        return np.asarray((x[:, self.active]-self.mean)/self.scale, dtype=np.float32)

    def rows(self, features, rows, chunk=512):
        out = np.empty((len(rows), len(self.active)), dtype=np.float32)
        for start in range(0, len(rows), chunk):
            ix = rows[start:start+chunk]
            out[start:start+len(ix)] = self.transform(features[ix])
        return out


def combine(base, correction, binary, blend, link=False):
    base = np.asarray(base, float)
    if float(blend) == 0:
        return base.copy()
    if binary and link:
        return expit(logit(np.clip(base, 1e-7, 1-1e-7))+float(blend)*correction)
    raw = base+float(blend)*correction
    return np.clip(raw, 1e-7, 1-1e-7) if binary else raw


def inputs(cohort, outcomes, predictions, trait):
    cohort = identified(cohort); check_roles(cohort)
    p = aligned(predictions, cohort.id, "block model baseline")
    truth = aligned(outcomes, cohort.id, "development labels", allow_missing=True)
    if truth.loc[cohort.role.eq("test"),"y"].notna().any():
        raise ValueError("Development labels contain forbidden TEST outcomes")
    allowed = cohort.role.isin(["train", "tune"]).to_numpy()
    labels = np.full(len(cohort),np.nan)
    labels[allowed] = pd.to_numeric(truth.loc[allowed,"y"], errors="raise").to_numpy(float)
    if np.isinf(labels).any():
        raise ValueError("Nonfinite development label")
    train = np.flatnonzero(cohort.role.eq("train").to_numpy() & np.isfinite(labels))
    tune = np.flatnonzero(cohort.role.eq("tune").to_numpy() & np.isfinite(labels))
    if len(train) < 20 or len(tune) < 10:
        raise ValueError("Block models need observed TRAIN and separate TUNE labels")
    binary = is_binary(trait)
    if binary and any(not np.isin(labels[r], [0, 1]).all() or len(np.unique(labels[r])) != 2 for r in (train,tune)):
        raise ValueError("Binary block models need cases and controls in TRAIN and TUNE")
    base = pd.to_numeric(p[PRIMARY+".prediction"], errors="raise").to_numpy(float)
    observed_train = np.zeros(len(cohort), dtype=bool)
    observed_train[train] = True
    oof = check_oof(cohort, p, observed_train)
    if not np.isfinite(base).all() or not np.isfinite(oof[train]).all():
        raise ValueError("Real family-held-out CSx predictions are mandatory")
    if binary and ((base<0).any() or (base>1).any() or (oof[train]<0).any() or (oof[train]>1).any()):
        raise ValueError("Binary baseline is not a probability")
    return cohort, labels, base, oof, train, tune, binary


def fit_glmnet(features, transform, y, base, oof, train, tune, binary, output, config, seed, rscript, threads=1):
    """R sees TRAIN/TUNE feature rows only, with no CAL/TEST phenotype file."""
    output = Path(output); output.mkdir(parents=True, exist_ok=True)
    rows = np.r_[train,tune]
    with tempfile.TemporaryDirectory(prefix="input-", dir=output) as tmp:
        folder = Path(tmp); width = len(transform.active)
        matrix = np.memmap(folder/"X.bin", mode="w+", dtype="<f8", shape=(len(rows), width))
        for start in range(0,len(rows),512):
            matrix[start:start+512] = transform.transform(features[rows[start:start+512]])
        matrix.flush(); del matrix
        offset = np.r_[oof[train],base[tune]]
        data = pd.DataFrame({"role":["train"]*len(train)+["tune"]*len(tune),
                             "y":y[rows], "base":offset})
        atomic_table(data,folder/"labels.tsv")
        specification = {"n":len(rows),"p":width,"binary":binary,"seed":int(seed),
            "alpha_values":config.get("alpha_values",[0,.5,1]),"nlambda":int(config.get("nlambda",40)),
            "maxit":int(config.get("maxit",100000)),"blend_values":[0,.25,.5,1]}
        if config.get("ridge_output"):
            specification["ridge_output"] = str(Path(config["ridge_output"]).resolve())
        from core2 import worker_count
        matrix_gib=len(rows)*width*8/2**30
        specification["workers"]=worker_count(threads,len(specification["alpha_values"]),
            memory_per_worker_gib=.5+4*matrix_gib,reserve_gib=2*matrix_gib)
        atomic_json(specification,folder/"config.json")
        command=[*rscript_command(rscript),str(Path(__file__).with_name("block_glmnet.R")),str(folder),str(output)]
        with (output/"command.log").open("w") as log:
            subprocess.run(command,check=True,stdout=log,stderr=subprocess.STDOUT,
                env={**os.environ,**{name:"1" for name in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS")}})
    return read_glmnet(output, width, len(train), binary)


def read_glmnet(output, width, train_n, binary):
    coef = pd.read_csv(output/"coefficients.tsv",sep="\t")
    if (not {"feature","coefficient"} <= set(coef) or len(coef)!=width+1
            or not np.array_equal(pd.to_numeric(coef.feature,errors="raise"),np.arange(width+1))
            or not np.isfinite(coef.coefficient).all()):
        raise ValueError("Invalid glmnet coefficient export")
    metadata=json.loads((output/"fit.json").read_text())
    if metadata.get("test_outcomes_used") is not False or metadata.get("train_n") != train_n:
        raise ValueError("glmnet fit did not retain the common label boundary")
    return {"kind":"glmnet","coef":coef.coefficient.to_numpy(float),"blend":float(metadata["blend"]),
            "link":bool(binary),"fit":metadata}


def fit_lightgbm(xtrain, xtune, y, base, oof, train, tune, binary, config, seed, threads):
    import lightgbm as lgb
    target=y[train]-oof[train]; validation=y[tune]-base[tune]
    best_loss=float(np.square(y[tune]-base[tune]).mean())
    selected={"kind":"lightgbm","model":None,"blend":0.,"link":False}
    records=[]
    for leaves in config.get("lightgbm_leaves",[7,15]):
        params=dict(objective="regression",metric="l2",num_leaves=int(leaves),
            learning_rate=.03,min_data_in_leaf=max(20,min(200,len(train)//50)),
            lambda_l2=10.,feature_fraction=.8,bagging_fraction=.8,bagging_freq=1,
            max_bin=63,num_threads=int(threads),seed=int(seed),verbosity=-1,
            deterministic=True,force_col_wise=True,device_type="cpu")
        tr=lgb.Dataset(xtrain,label=target,free_raw_data=False)
        va=lgb.Dataset(xtune,label=validation,reference=tr,free_raw_data=False)
        model=lgb.train(params,tr,num_boost_round=int(config.get("lightgbm_rounds",400)),
            valid_sets=[va],callbacks=[lgb.early_stopping(int(config.get("lightgbm_patience",30)),verbose=False)])
        correction=model.predict(xtune,num_iteration=model.best_iteration)
        for blend in (.25,.5,1.):
            p=combine(base[tune],correction,binary,blend)
            value=float(np.square(y[tune]-p).mean())
            records.append(dict(num_leaves=int(leaves),blend=blend,iterations=int(model.best_iteration),tune_loss=value))
            if value < best_loss:
                best_loss=value;selected.update(model=model,blend=blend)
    selected["fit"]={"implementation":"actual CPU LightGBM","version":lgb.__version__,
        "training_target":"Y minus family-OOF CSx baseline; squared-error residual learner",
        "selection_metric":"Brier" if binary else "MSE","tune_loss":best_loss,"candidates":records,
        "train_n":len(train),"tune_n":len(tune),"test_outcomes_used":False}
    return selected


def corrections(model, values):
    if model["kind"]=="glmnet":
        return model["coef"][0]+values@model["coef"][1:]
    if model["model"] is None:
        return np.zeros(len(values))
    return model["model"].predict(values,num_iteration=model["model"].best_iteration)


def feature_schema(manifest):
    manifest=pd.DataFrame(manifest)
    columns=[c for c in ("block_id","name","map","population","chrom38","start38","end38","chrom37","start37","end37") if c in manifest]
    if not columns:
        raise ValueError("Block feature catalog needs identities or GRCh38 coordinates")
    result=manifest[columns].fillna("").astype(str).to_dict("records")
    if len({json.dumps(x,sort_keys=True) for x in result})!=len(result):
        raise ValueError("Duplicate block feature identities")
    return result


def predict_frozen(bundle, features, base, ids, batch_size=512, feature_manifest=None):
    if isinstance(bundle,(str,Path)):bundle=joblib.load(bundle)
    if len(features)!=len(ids) or len(base)!=len(ids):
        raise ValueError("Block model row count/ID alignment mismatch")
    if feature_manifest is None or feature_schema(feature_manifest)!=bundle["feature_schema"]:
        raise ValueError("Block query features need the same ordered feature catalog as training")
    if batch_size<1 or len(set(map(str,ids)))!=len(ids):
        raise ValueError("Prediction batch size must be positive and IDs unique")
    base=np.asarray(base,float)
    if not np.isfinite(base).all() or (bundle["binary"] and ((base<0).any() or (base>1).any())):
        raise ValueError("Invalid frozen baseline query predictions")
    out=pd.DataFrame({"id":np.asarray(ids,str)})
    for name,model in bundle["models"].items():
        pred=np.empty(len(ids))
        for start in range(0,len(ids),batch_size):
            stop=min(len(ids),start+batch_size)
            x=bundle["transform"].transform(features[np.arange(start,stop)])
            pred[start:stop]=combine(np.asarray(base)[start:stop],corrections(model,x),
                bundle["binary"],model["blend"],model["link"])
        out[name+".prediction"]=pred
    return out


def fit_block_models(cohort,outcomes,predictions,features,feature_manifest,output_dir,*,trait,
                     config=None,seed=20261115,threads=1,rscript="Rscript"):
    config=config or {}
    cohort,y,base,oof,train,tune,binary=inputs(cohort,outcomes,predictions,trait)
    if len(features)!=len(cohort) or features.shape[1]!=len(feature_manifest):
        raise ValueError("Consensus feature roster/catalog mismatch")
    out=Path(output_dir);out.mkdir(parents=True,exist_ok=True)
    transform=BlockTransform().fit(features,train)
    models={}
    if config.get("glmnet",True):
        models["block.glmnet"]=fit_glmnet(features,transform,y,base,oof,train,tune,binary,out/"glmnet",config,seed,rscript,threads=threads)
    if config.get("lightgbm",True):
        xtrain=transform.rows(features,train);xtune=transform.rows(features,tune)
        models["block.lightgbm"]=fit_lightgbm(xtrain,xtune,y,base,oof,train,tune,binary,config,seed,threads)
        del xtrain,xtune
    if not models:raise ValueError("No block control model enabled")
    bundle={"transform":transform,"models":models,"binary":binary,
            "feature_catalog":feature_manifest.to_dict("records"),
            "feature_schema":feature_schema(feature_manifest),"baseline":PRIMARY}
    joblib.dump(bundle,out/"model.joblib")
    prediction=predict_frozen(bundle,features,base,cohort.id,feature_manifest=feature_manifest)
    atomic_table(prediction,out/"predictions.tsv.gz")
    metadata={"trait":trait,"n_catalog":features.shape[1],"n_active":len(transform.active),
        "train_n":len(train),"tune_n":len(tune),"common_baseline":PRIMARY,
        "normalization":"TRAIN centered, single scale preserving block amplitude",
        "methods":{k:{"blend":v["blend"],**v["fit"]} for k,v in models.items()},
        "calibration_outcomes_used":False,"test_outcomes_used":False}
    atomic_json(metadata,out/"model.json")
    return prediction,metadata


# Exact, tiled CPU neighbours in the full frozen consensus-block space.
import time


class ExactBlockIndex:
    def __init__(self, donor_z, donor_groups, donor_ids=None, donor_batch=4096):
        self.z = donor_z
        if len(donor_z.shape) != 2 or not len(donor_z) or donor_z.shape[1] < 1:
            raise ValueError("Nonempty two-dimensional donor features required")
        self.groups = np.asarray(donor_groups, str)
        self.ids = (np.asarray(donor_ids, str) if donor_ids is not None
                    else np.asarray([f"{i:020d}" for i in range(len(donor_z))]))
        if self.groups.shape != (len(donor_z),) or self.ids.shape != self.groups.shape:
            raise ValueError("Donor identity/group shape mismatch")
        if len(set(self.ids)) != len(self.ids) or any(not s.strip() for s in self.groups):
            raise ValueError("Unique donor IDs and nonempty groups required")
        if int(donor_batch) != donor_batch or donor_batch < 1:
            raise ValueError("Positive donor_batch required")
        self.donor_batch = int(donor_batch)
        levels, self.group_code = np.unique(self.groups, return_inverse=True)
        self.group_lookup = dict(zip(levels, range(len(levels))))
        self.group_sizes = np.bincount(self.group_code)
        # A family can span tiles; stream carry below makes its all-radius ESS exact.
        self.order = np.lexsort((self.ids, self.group_code))
        self.tie_rank = np.argsort(np.argsort(self.ids, kind="stable"), kind="stable")
        self.id_lookup = dict(zip(self.ids, self.groups))

    def estimate(self, n_queries, query_batch=64, k=128):
        d = int(self.z.shape[1]); qb = min(int(query_batch), int(n_queries))
        db = min(self.donor_batch, len(self.z))
        return dict(search="exact_exhaustive_float64_tiled_CPU",
                    donor_n=int(len(self.z)), query_n=int(n_queries), dimensions=d,
                    distance_pairs=int(len(self.z))*int(n_queries),
                    approximate_distance_flops=2*int(len(self.z))*int(n_queries)*d,
                    # Includes several distance/mask/top-k temporaries, not BLAS workspace.
                    bounded_scan_working_bytes=int(8*(db*d+qb*d+6*qb*db+8*qb*k)),
                    full_pair_matrix_allocated=False,
                    complexity="O(Nquery*Ndonor*B) compute; query/donor tiles bound scan memory")

    @staticmethod
    def _squared(q, d, qnorm, dnorm, radius2):
        distance = qnorm[:, None]+dnorm[None, :]-2*(q@d.T)
        if not np.isfinite(distance).all():
            raise ValueError("Nonfinite full-space distances")
        tolerance = 64*np.finfo(float).eps*(qnorm[:, None]+dnorm[None, :]+1)
        near = np.abs(distance) <= tolerance
        if radius2 is not None:
            near |= np.abs(distance-radius2) <= tolerance+64*np.finfo(float).eps*radius2
        rr, cc = np.nonzero(near)
        # Avoid an unbounded pair-by-feature temporary when many profiles coincide.
        for start in range(0, len(rr), 128):
            a, b = rr[start:start+128], cc[start:start+128]
            delta = q[a]-d[b]
            distance[a, b] = np.einsum("ij,ij->i", delta, delta)
        return np.maximum(distance, 0.)

    def _local_top(self, distance, indices, k):
        width = min(k, distance.shape[1])
        selected = np.argpartition(distance, width-1, axis=1)[:, :width]
        # Stable exact ties use the donor ID, never row/tile order.
        for r in range(len(distance)):
            cut = distance[r, selected[r]].max()
            strict = np.flatnonzero(distance[r] < cut)
            tied = np.flatnonzero(distance[r] == cut)
            need = width-len(strict)
            if need:
                tied = tied[np.argsort(self.tie_rank[indices[tied]], kind="stable")[:need]]
            selected[r] = np.r_[strict, tied[:need]]
        return np.take_along_axis(distance, selected, axis=1), indices[selected]

    def validate_queries(self, query_z, query_groups, query_ids=None):
        if len(query_z.shape) != 2 or query_z.shape[1] != self.z.shape[1]:
            raise ValueError("Query feature schema differs from donor features")
        groups = np.asarray(query_groups, str)
        if groups.shape != (len(query_z),) or any(not s.strip() for s in groups):
            raise ValueError("Query groups must be explicit")
        ids = None if query_ids is None else np.asarray(query_ids, str)
        if ids is not None:
            if ids.shape != groups.shape or len(set(ids)) != len(ids):
                raise ValueError("Query IDs must be unique and aligned")
            for identity, group in zip(ids, groups):
                if identity in self.id_lookup and self.id_lookup[identity] != group:
                    raise ValueError("Same ID has a conflicting family identity")
        return groups,ids

    def batches(self, query_z, query_groups, k, *, radius=None, query_ids=None,
                batch_size=64, donor_y=None):
        groups,ids=self.validate_queries(query_z,query_groups,query_ids)
        if int(k) != k or k < 1 or int(batch_size) != batch_size or batch_size < 1:
            raise ValueError("Positive integer k and batch_size required")
        if radius is not None and (not np.isfinite(radius) or radius <= 0):
            raise ValueError("Finite positive radius required")
        values = None if donor_y is None else np.asarray(donor_y, float)
        if values is not None and (values.shape != (len(self.z),) or not np.isfinite(values).all()):
            raise ValueError("Finite donor outcome vector required")
        radius2 = None if radius is None else float(radius)**2
        qcodes = np.asarray([self.group_lookup.get(s, -1) for s in groups], int)
        last = time.monotonic()
        for begin in range(0, len(query_z), int(batch_size)):
            end = min(begin+int(batch_size), len(query_z)); n = end-begin
            q = np.asarray(query_z[begin:end], dtype=np.float64)
            if not np.isfinite(q).all(): raise ValueError("Nonfinite query features")
            qnorm = np.einsum("ij,ij->i", q, q)
            best_d = np.full((n, int(k)), np.inf); best_i = np.full((n, int(k)), -1, int)
            count = np.zeros(n, np.int64); group_count = np.zeros(n, np.int64)
            group_square = np.zeros(n); outcome_sum = np.zeros(n); outcome_square = np.zeros(n)
            distance_sum = np.zeros(n)
            previous_code = -2; previous_count = np.zeros(n, np.int64)
            for start in range(0, len(self.z), self.donor_batch):
                ix = self.order[start:start+self.donor_batch]
                d = np.asarray(self.z[ix], dtype=np.float64)
                if not np.isfinite(d).all(): raise ValueError("Nonfinite donor features")
                dn = np.einsum("ij,ij->i", d, d)
                dd = self._squared(q, d, qnorm, dn, radius2)
                eligible = qcodes[begin:end, None] != self.group_code[ix][None, :]
                distance_sum += np.where(eligible, dd, 0.).sum(axis=1)
                if radius2 is not None:
                    inside = eligible & (dd <= radius2)
                    count += inside.sum(axis=1)
                    gc = self.group_code[ix]
                    offsets = np.r_[0, np.flatnonzero(gc[1:] != gc[:-1])+1]
                    counts = np.add.reduceat(inside.astype(np.int32), offsets, axis=1)
                    group_count += (counts > 0).sum(axis=1)
                    group_square += np.square(counts.astype(float)).sum(axis=1)
                    if gc[0] == previous_code:
                        group_square += 2*previous_count*counts[:, 0]
                        group_count -= (previous_count > 0) & (counts[:, 0] > 0)
                        if len(offsets) == 1:
                            carry = previous_count+counts[:, -1]
                        else:
                            carry = counts[:, -1].copy()
                    else:
                        carry = counts[:, -1].copy()
                    previous_count, previous_code = carry, gc[-1]
                    if values is not None:
                        outcome_sum += inside@values[ix]
                        outcome_square += inside@np.square(values[ix])
                dd[~eligible] = np.inf
                local_d, local_i = self._local_top(dd, ix, int(k))
                candidate_d = np.concatenate([best_d, local_d], axis=1)
                candidate_i = np.concatenate([best_i, local_i], axis=1)
                ranks = np.where(candidate_i >= 0, self.tie_rank[np.maximum(candidate_i, 0)], len(self.z))
                order = np.lexsort((ranks, candidate_d), axis=1)[:, :int(k)]
                best_d = np.take_along_axis(candidate_d, order, axis=1)
                best_i = np.take_along_axis(candidate_i, order, axis=1)
            best_i[~np.isfinite(best_d)] = -1
            nearest = np.sqrt(best_d)
            neligible = np.full(n, len(self.z), np.int64)
            known = qcodes[begin:end] >= 0
            neligible[known] -= self.group_sizes[qcodes[begin:end][known]]
            rms = np.sqrt(np.divide(distance_sum, neligible, out=np.full(n, np.nan), where=neligible > 0))
            ess = np.divide(count.astype(float)**2, group_square, out=np.zeros(n), where=group_square > 0)
            summary = dict(n_support=count, n_support_groups=group_count, support_group_ess=ess,
                           n_eligible=neligible, nearest_distance=nearest[:, 0],
                           rms_eligible_distance=rms,
                           nearest_rms_ratio=np.divide(nearest[:, 0], rms, out=np.zeros(n), where=rms > 0),
                           kth_rms_ratio=np.divide(nearest[:, -1], rms, out=np.zeros(n), where=rms > 0),
                           outcome_sum=outcome_sum, outcome_square=outcome_square)
            yield np.arange(begin, end), best_i, nearest, summary
            if time.monotonic()-last >= 40:
                print(f"[abm] exact full-block search {end:,}/{len(query_z):,} queries; {len(self.z):,} donors", flush=True)
                last = time.monotonic()

    def nearest(self, query_z, query_groups, k, *, query_ids=None, batch_size=64, workers=1):
        from core2 import worker_count, ordered_map, row_slices
        self.validate_queries(query_z,query_groups,query_ids)
        count = worker_count(workers, max(1, len(query_z)//batch_size),
                             memory_per_worker_gib=.5+self.estimate(batch_size,batch_size,k)["bounded_scan_working_bytes"]/2**30,
                             reserve_gib=self.z.nbytes/2**30)
        if count > 1:
            slices = row_slices(len(query_z), count)
            arguments = ((self, query_z[a:b], np.asarray(query_groups)[a:b], k,
                          None if query_ids is None else np.asarray(query_ids)[a:b], batch_size)
                         for a,b in slices)
            parts = list(ordered_map(_nearest_part, arguments, count))
            return np.concatenate([p[0] for p in parts]), np.concatenate([p[1] for p in parts])
        indices = np.full((len(query_z), int(k)), -1, int)
        distances = np.full((len(query_z), int(k)), np.inf)
        for rows, ix, dd, _ in self.batches(query_z, query_groups, k, query_ids=query_ids, batch_size=batch_size):
            indices[rows], distances[rows] = ix, dd
        return indices, distances


def _nearest_part(bank, queries, groups, k, ids, batch_size):
    return bank.nearest(queries, groups, k, query_ids=ids, batch_size=batch_size, workers=1)
