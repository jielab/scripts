"""Outcome-blind, full-space radius counts against the phenotyped TRAIN reference."""

# Twin support
from pathlib import Path
import json
import numpy as np
import pandas as pd

from block_models import ExactBlockIndex
from core2 import aligned, atomic_json, atomic_table, check_roles, identified, read_table
from output_layout import project_path, trait_path


def load_inputs(root, trait):
    source = trait_path(root, trait, "single.blocks")
    ids = identified(read_table(source / "ids.tsv")).id
    people = aligned(read_table(project_path(root, "tmp/cohort/participants.tsv.gz")), ids)
    check_roles(people)
    labels = aligned(read_table(project_path(root, f"tmp/cohort/{trait}.development.tsv.gz")),
                     ids, allow_missing=True).y.to_numpy(float)
    if np.isfinite(labels[people.role.eq("test")]).any() or np.isinf(labels).any():
        raise ValueError("Invalid development labels or TEST outcomes in development file")
    x = np.load(source / "scores.npy", mmap_mode="r", allow_pickle=False)
    catalog = read_table(source / "features.tsv")
    if (x.shape != (len(ids), len(catalog)) or not catalog["map"].eq("SINGLE").all()
            or catalog.block_id.isna().any() or catalog.block_id.duplicated().any()):
        raise ValueError("Expected one single-GWAS score per unique block, aligned to the roster")
    return people, labels, x, source


class RadiusIndex:
    """Float64 tiled squared distances to TRAIN participants, excluding the query's entire family."""
    def __init__(self, x, rows, groups, ids, tile, *, signal_fraction=0., frozen=None):
        self.x = x
        # Adjacent members of the same family stay together for distinct-family counting.
        self.rows = rows[np.lexsort((ids[rows], groups[rows]))]
        self.groups = groups[self.rows]
        self.ids = ids[self.rows]
        self.tile = tile
        if frozen is None:
            self.fit_scale(x, rows, tile, signal_fraction)
        else:
            self.active, self.mean, self.scale, self.block_sd = (frozen[n] for n in ("active","mean","scale","block_sd"))
        n = len(rows)
        self.z = np.empty((n, len(self.active)), dtype=float)
        for i in range(0, n, tile):
            self.z[i:i+tile] = self.transform(self.rows[i:i+tile])
        self.norm = np.einsum("ij,ij->i", self.z, self.z)

    def fit_scale(self, x, rows, tile, signal_fraction):
        if not 0 <= signal_fraction <= 1:
            raise ValueError("signal_fraction must be between zero and one")
        mean = np.zeros(x.shape[1])
        m2 = np.zeros_like(mean)
        n = 0
        for i in range(0, len(rows), tile):
            a = np.asarray(x[self.rows[i:i+tile]], dtype=float)
            if not np.isfinite(a).all():
                raise ValueError("Nonfinite TRAIN block score")
            m = a.mean(0)
            delta = m - mean
            m2 += ((a-m)**2).sum(0) + delta**2*n*len(a)/(n+len(a))
            mean += delta*len(a)/(n+len(a))
            n += len(a)
        self.active = np.flatnonzero(m2/n > 1e-20)
        if self.active.size == 0:
            raise ValueError("No variable TRAIN blocks")
        self.mean = mean[self.active]
        var = m2[self.active]/n
        self.block_sd = np.sqrt(var)
        squared_weight = (1-signal_fraction)/(len(var)*var) + signal_fraction/var.sum()
        self.scale = 1/np.sqrt(squared_weight)

    def extreme_block(self, rows, block_ids):
        z = (self.x[rows][:, self.active]-self.mean)/self.block_sd
        idx = np.argmax(np.abs(z),axis=1)
        return block_ids[self.active[idx]], z[np.arange(len(rows)),idx]


    def transform(self, rows):
        q = np.asarray(self.x[rows][:, self.active], dtype=float)
        if not np.isfinite(q).all():
            raise ValueError("Nonfinite query block score")
        return (q-self.mean)/self.scale

    def tiles(self, rows, groups, radius2=None):
        q = self.transform(rows)
        qnorm = np.einsum("ij,ij->i", q, q)
        for i in range(0, len(self.rows), self.tile):
            sl = slice(i, min(i+self.tile, len(self.rows)))
            d = ExactBlockIndex._squared(q, self.z[sl], qnorm, self.norm[sl], radius2)
            d[groups[:, None] == self.groups[sl]] = np.inf
            yield sl, d

    def kth(self, rows, groups, k):
        near = np.full((len(rows), k), np.inf)
        for _, d in self.tiles(rows, groups):
            joined = np.concatenate((near, d), axis=1)
            near = np.partition(joined, k-1, axis=1)[:, :k]
        result = near.max(axis=1)
        if not np.isfinite(result).all():
            raise ValueError("Too few independent-family TRAIN donors for the specified radius k")
        return np.sqrt(result)

    def scan(self, rows, groups, radius, retained=None, donor_values=None):
        donor_sum = np.zeros(len(rows)) if donor_values is not None else None
        count = np.zeros(len(rows), dtype=np.int64)
        families = np.zeros_like(count)
        kept = np.zeros_like(count)
        near = np.full(len(rows), np.inf)
        witness = np.full(len(rows), "", dtype=object)
        last_group = None
        carry = np.zeros(len(rows), dtype=bool)
        for sl, d in self.tiles(rows, groups, radius**2):
            match = d <= radius**2
            count += match.sum(1)
            if retained is None:
                continue
            match &= retained[sl]
            kept += match.sum(1)
            if donor_sum is not None:
                donor_sum += match @ donor_values[sl]
            group = self.groups[sl]
            starts = np.r_[0, np.flatnonzero(group[1:] != group[:-1])+1]
            hits = np.logical_or.reduceat(match, starts, axis=1)
            families += hits.sum(1)
            if last_group == group[0]:
                families -= (carry & hits[:, 0]).astype(int)
                hits[:, 0] |= carry
            carry = hits[:, -1].copy()
            last_group = group[-1]
            d[~match] = np.inf
            pos = np.argmin(d, axis=1)
            best = d[np.arange(len(rows)), pos]
            use = best < near
            near[use] = best[use]
            witness[use] = self.ids[sl][pos[use]]
        result = (count, kept, families, witness, np.where(np.isfinite(near), np.sqrt(near), np.nan))
        if donor_sum is None:return result
        mean = np.divide(donor_sum, kept, out=np.full(len(rows), np.nan), where=kept>0)
        return (*result, mean)


def count_policies(count, ancestry, cuts):
    masks = {}
    for name, by_ancestry in cuts.items():
        if "ALL" in by_ancestry:
            masks[name] = count >= by_ancestry["ALL"]
        else:
            threshold = np.array([by_ancestry.get(a, np.inf) for a in ancestry])
            masks[name] = count >= threshold
    return masks


def query_batches(fn, batches, workers):
    """Share the read-only donor matrix. Only the caller publishes results."""
    from concurrent.futures import ThreadPoolExecutor
    from threadpoolctl import threadpool_limits
    if workers == 1:
        yield from map(fn, batches)
        return
    with threadpool_limits(limits=1, user_api="blas"), ThreadPoolExecutor(workers) as pool:
        yield from pool.map(fn, batches)


def build(cfg, root, trait, out):
    people, y, x, source = load_inputs(root, trait)
    role = people.role.to_numpy()
    train = np.flatnonzero((role == "train") & np.isfinite(y))
    opt = cfg["twins"]
    k, pilot, batch, tile = (int(opt[n]) for n in ("radius_k","pilot_queries","query_batch","donor_batch"))
    q, trim = float(opt["radius_quantile"]), float(opt["trim_fraction"])
    if min(k, pilot, batch, tile) < 1 or len(train) <= k or not (0 < q < 1 and 0 <= trim < 1):
        raise ValueError("Invalid twin geometry settings or insufficient TRAIN donors")
    groups = people.group_id.to_numpy(str)
    ids = people.id.to_numpy(str)
    bank = RadiusIndex(x, train, groups, ids, tile, signal_fraction=opt["signal_fraction"])
    rng = np.random.default_rng(cfg["cohort"]["seed"])
    pilot_rows = rng.choice(train, min(len(train), pilot), replace=False)
    pilot_batches = np.array_split(pilot_rows, int(np.ceil(len(pilot_rows)/batch)))
    from core2 import worker_count
    workers = worker_count(min(20, cfg.get("runtime", {}).get("threads", 1)),
                           len(people), memory_per_worker_gib=max(.25,batch*tile*96/2**30))
    print(f"[twins] parallel query batches={workers}", flush=True)
    d = np.concatenate(list(query_batches(lambda r: bank.kth(r, groups[r], k), pilot_batches, workers)))
    radius = float(np.quantile(d, q, method="higher"))
    train_count = np.empty(len(train), dtype=int)
    def counts(i):
        rows = train[i:i+batch]
        return i, bank.scan(rows, groups[rows], radius)[0]
    for i, values in query_batches(counts, range(0,len(train),batch), workers):
        train_count[i:i+batch] = values
    # A mass at zero can exceed the nominal tail. Keep all positive threshold ties
    # and exclude every unsupported profile when pruning is enabled.
    cutoff = max(1,int(np.quantile(train_count, trim, method="lower"))) if trim else 0
    keep = np.zeros(len(people), dtype=bool)
    keep[train] = train_count >= cutoff
    donor_keep = keep[bank.rows]
    # Original radius and count cutoff stay frozen after this single pruning pass.
    from single_models import match_residuals
    donor_values = match_residuals(cfg,root,trait,people,y,x)[bank.rows]
    frames = []
    block_ids = read_table(source/"features.tsv",["block_id"]).block_id.to_numpy()
    def scan_batch(i):
        rows = np.arange(i,min(i+batch,len(people)))
        return i, rows, bank.scan(rows, groups[rows], radius, donor_keep, donor_values)
    for i, rows, result in query_batches(scan_batch, range(0,len(people),batch), workers):
        n, nr, nf, witness, near, donor_mean = result
        block, z = bank.extreme_block(rows,block_ids)
        frames.append(pd.DataFrame(dict(extreme_block=block, extreme_block_z=z, id=ids[rows], role=role[rows], ancestry=people.ancestry.to_numpy()[rows],
                      donor_residual_mean=donor_mean, initial_count=n, retained=n>=cutoff, twin_count=nr, twin_families=nf,
                      nearest_retained_id=witness, nearest_retained_distance=near)))
        if i % (batch*128) == 0:
            print(f"[twins] {i:,}/{len(people):,} profiles, {len(train):,} TRAIN donors", flush=True)
    support = pd.concat(frames, ignore_index=True)
    if not np.array_equal(support.initial_count.to_numpy()[train],train_count):
        raise RuntimeError("Inconsistent TRAIN counts across scans")
    max_z_cut = float(np.quantile(np.abs(support.extreme_block_z.to_numpy()[train]),.99,method="higher"))
    support["extreme_profile"] = support.extreme_block_z.abs()>max_z_cut
    support["rejected_extreme"] = (~support.retained)&support.extreme_profile
    cal = role == "calibration"
    counts = support.twin_count.to_numpy(int)
    ancestry = people.ancestry.to_numpy(str)
    cuts = {}
    for fraction in (.2,.5,.8):
        name = f"count_pooled_{round(100*fraction)}"
        cuts[name] = {"ALL":max(1,int(np.quantile(counts[cal],1-fraction,method="higher")))}
    cuts["count_within_20"] = {a:max(1,int(np.quantile(counts[cal & (ancestry==a)],.8,method="higher")))
                               for a in sorted(set(ancestry[cal]))}
    for name, membership in count_policies(counts, ancestry, cuts).items():
        support[name] = membership
    atomic_table(support, out/"support.tsv.gz")
    summary = support.groupby(["role","ancestry"]).agg(n=("id","size"), kept=("retained","sum"),
             zero_twins=("twin_count",lambda v: int((v==0).sum())), median_count=("twin_count","median"),
             median_families=("twin_families","median"), n_extreme=("extreme_profile","sum"),
             n_rejected_extreme=("rejected_extreme","sum")).reset_index()
    atomic_table(summary, out/"coverage.tsv")
    # The deployed reference can be reconstructed from the frozen source and its retained TRAIN rows.
    atomic_table(pd.DataFrame({"id":ids[bank.rows],"group_id":groups[bank.rows],"retained":donor_keep,"oof_residual":donor_values}),
                 out/"reference.tsv.gz")
    np.savez(out/"scale.npz",active=bank.active,mean=bank.mean,scale=bank.scale,block_sd=bank.block_sd)
    atomic_json(dict(trait=trait, geometry="full standardized single-GWAS block RMS distance", blocks=x.shape[1],
                     active_blocks=len(bank.active), radius=radius, radius_k=k, radius_quantile=q,
                     radius_pilot_n=len(pilot_rows), donor_n=len(train), retained_donors=int(donor_keep.sum()),
                     max_abs_z_99=max_z_cut, cutoff=cutoff, trim_fraction=trim, excluded_fraction=float(1-donor_keep.mean()),
                     reference=str(source.resolve()), signal_fraction=opt["signal_fraction"], coverage_cutoffs=cuts,
                     weights_sha256=json.loads((source/"weight_spec.json").read_text())["uncompressed_sha256"], seed=cfg["cohort"]["seed"],test_labels_used=False),out/"model.json")
    return ["support.tsv.gz","coverage.tsv","reference.tsv.gz","scale.npz","model.json"]


def match_cli(argv):
    """Apply the saved donor bank, transformation, radius and thresholds to external profiles."""
    import argparse
    from block_models import feature_schema
    cli = argparse.ArgumentParser(description=match_cli.__doc__)
    cli.add_argument("--reference", required=True, type=Path, help="Completed TRAIT/twins directory")
    cli.add_argument("--reference-blocks", type=Path, help="Location of original single.blocks if moved")
    cli.add_argument("--blocks", required=True, type=Path, help="Query scores.npy, ids.tsv, features.tsv, weight_spec.json")
    cli.add_argument("--families", required=True, type=Path, help="Query id, group_id and ancestry; shared family IDs across cohorts")
    cli.add_argument("--out", required=True, type=Path)
    args = cli.parse_args(argv)
    if args.out.resolve() in [args.families.resolve()] or any(args.out.resolve().is_relative_to(p.resolve())
            for p in [args.reference,args.blocks] if args.out.exists()):
        cli.error("Choose a separate output file")
    meta = json.loads((args.reference/"model.json").read_text())
    src = args.reference_blocks or Path(meta["reference"])
    if args.out.exists() and args.out.resolve().is_relative_to(src.resolve()):
        cli.error("Output would overwrite a reference input")
    for folder in (src,args.blocks):
        if json.loads((folder/"weight_spec.json").read_text())["uncompressed_sha256"] != meta["weights_sha256"]:
            raise ValueError("Discovery weights differ from the twin reference")
    if feature_schema(read_table(src/"features.tsv")) != feature_schema(read_table(args.blocks/"features.tsv")):
        raise ValueError("Query block identities/order differ from the reference")
    all_ids = identified(read_table(src/"ids.tsv")).id
    donors = identified(read_table(args.reference/"reference.tsv.gz"))
    rows = pd.Index(all_ids).get_indexer(donors.id)
    if (rows<0).any(): raise ValueError("Missing TRAIN reference rows")
    groups = np.full(len(all_ids),"",dtype=object)
    groups[rows] = donors.group_id
    x = np.load(src/"scores.npy",mmap_mode="r",allow_pickle=False)
    q = np.load(args.blocks/"scores.npy",mmap_mode="r",allow_pickle=False)
    qids = identified(read_table(args.blocks/"ids.tsv")).id
    co = aligned(read_table(args.families),qids)
    if (co.group_id.isna().any() or co.ancestry.isna().any() or
        x.shape!=(len(all_ids),meta["blocks"]) or q.shape!=(len(co),meta["blocks"])):
        raise ValueError("Invalid query metadata or matrix shape")
    known = co.id.map(donors.set_index("id").group_id)
    if (known.notna() & known.ne(co.group_id)).any(): raise ValueError("Known donor has conflicting family ID")
    with np.load(args.reference/"scale.npz",allow_pickle=False) as frozen:
        bank = RadiusIndex(x,rows,groups,all_ids.to_numpy(),4096,frozen=frozen)
    bank.x = q
    block_ids = read_table(args.blocks/"features.tsv",["block_id"]).block_id.to_numpy()
    flags = donors.set_index("id").loc[bank.ids].retained.map({"True":True,"False":False})
    if flags.isna().any(): raise ValueError("Invalid reference eligibility")
    residual = donors.set_index("id").loc[bank.ids].oof_residual.to_numpy(float)
    parts = []
    for i in range(0,len(co),256):
        qr = np.arange(i,min(i+256,len(co)))
        n,nt,nf,ids,dd,mean = bank.scan(qr,co.group_id.to_numpy()[qr],meta["radius"],flags.to_numpy(bool),residual)
        block,z = bank.extreme_block(qr,block_ids)
        data = dict(extreme_block=block,extreme_block_z=z,extreme_profile=np.abs(z)>meta["max_abs_z_99"],
                    id=qids.iloc[qr],donor_residual_mean=mean,initial_count=n,retained=n>=meta["cutoff"],twin_count=nt,
                    twin_families=nf,nearest_retained_id=ids,nearest_retained_distance=dd)
        data.update(count_policies(nt,co.ancestry.to_numpy()[qr],meta["coverage_cutoffs"]))
        parts.append(pd.DataFrame(data))
    atomic_table(pd.concat(parts,ignore_index=True),args.out)


# Paired refits of the one-weight regional model with outcome-blind eligibility.
import joblib
from core2 import is_binary

from benchmark2 import CalibratedModel
from block_models import BlockTransform, feature_schema, fit_glmnet, predict_frozen
from core2 import group_folds
from universal_blocks import BASE_COLS, global_design


def fit_arm(cfg, trait, name, people, x, catalog, spec, design, y, included, out, base_cols=BASE_COLS):
    train = np.flatnonzero(people.role.eq("train") & included & np.isfinite(y))
    tune = np.flatnonzero(people.role.eq("tune") & included & np.isfinite(y))
    binary = is_binary(trait)
    if len(train)<20 or len(tune)<10 or (binary and any(set(y[ix])!={0,1} for ix in (train,tune))):
        raise ValueError(f"{name}: insufficient retained training or tuning outcomes")
    def global_fit(rows):
        return CalibratedModel(base_cols, "binary" if binary else "continuous", 1.).fit(design.iloc[rows], y[rows])
    fitted = global_fit(train)
    base = fitted.predict(design)
    seed = cfg["cohort"]["seed"]
    folds = group_folds(people.group_id.iloc[train], cfg["benchmark"]["oof_folds"], seed)
    oof = np.full(len(people), np.nan)
    for f in np.unique(folds):
        held = train[folds==f]
        oof[held] = global_fit(train[folds!=f]).predict(design.iloc[held])
    transform = BlockTransform().fit(x, train)
    model = fit_glmnet(x, transform, y, base, oof, train, tune, binary, out/name/"glmnet",
                       cfg["block_models"], seed, cfg["runtime"]["rscript"], cfg["runtime"]["threads"])
    bundle = dict(models={name:model}, global_model=fitted, global_name=name+".global",
                  transform=transform, binary=binary, weight_spec=spec, feature_schema=feature_schema(catalog))
    pred = predict_frozen(bundle, x, base, people.id, feature_manifest=catalog)
    joblib.dump(bundle,out/name/"model.joblib")
    return pred[name+".prediction"], {"train_n":len(train), "tune_n":len(tune), "fit":model["fit"]}


def fit(cfg, root, trait, out):
    people, y, x, source = load_inputs(root,trait)
    support = aligned(read_table(trait_path(root,trait,"twins/support.tsv.gz")),people.id)
    kept = support.retained.map({"True":True,"False":False})
    if kept.isna().any():
        raise ValueError("Invalid retained flag")
    # One seeded, outcome-blind random removal control, matched within role and ancestry.
    eligible = people.role.isin(["train","tune"]) & np.isfinite(y)
    random = np.zeros(len(people),dtype=bool)
    rng = np.random.default_rng(cfg["cohort"]["seed"])
    for _,loc in people.loc[eligible].groupby(["role","ancestry"], sort=True).groups.items():
        loc = np.asarray(loc)
        random[rng.choice(loc, int(kept.iloc[loc].sum()), replace=False)] = True
    catalog = pd.read_csv(source/"features.tsv",sep="\t")
    spec = json.loads((source/"weight_spec.json").read_text())
    totals = np.empty(len(people))
    for i in range(0,len(totals),512):
        totals[i:i+512] = np.sum(x[i:i+512],axis=1,dtype=float)
    design = global_design(people, totals)
    pred = pd.DataFrame({"id":people.id})
    meta = {}
    files = []
    for name, subset in (("abm.trim",kept.to_numpy(bool)),("abm.random",random)):
        pred[name+".prediction"], meta[name] = fit_arm(cfg,trait,name,people,x,catalog,spec,design,y,subset,out)
        files.append(name+"/model.joblib")
    atomic_table(pred,out/"predictions.tsv.gz")
    atomic_table(pd.DataFrame({"id":people.id[eligible],"retained":kept[eligible],
                               "random_retained":random[eligible]}),out/"training_masks.tsv.gz")
    atomic_json(dict(trait=trait, method="abm", reference="single.regional", arms=meta,
                     test_labels_used=False),out/"model.json")
    return [*files,"predictions.tsv.gz","model.json","training_masks.tsv.gz"]


# Pre-outcome selection policies and paired TEST comparisons for regional twins.
from sklearn.ensemble import HistGradientBoostingRegressor

from core2 import group_fraction
from evaluate2 import interval, metrics, paired_cluster_contrasts, risk_standardization


def freeze(people, support, anchor, cal_y, seed, cuts):
    """Fit error models on CAL-A; CAL-B fixes coverage. No TEST labels in this interface."""
    cal = people.role.eq("calibration").to_numpy()
    panel = group_fraction(people.group_id, seed, "twin-error-calibration") < .5
    if len(cal_y) != cal.sum():
        raise ValueError("Expected outcomes on CAL only")
    fit = panel[cal] & np.isfinite(cal_y)
    threshold_rows = cal & ~panel
    if fit.sum()<20 or not threshold_rows.any():
        raise ValueError("Insufficient independent calibration families for error forecasts")
    count = support.twin_count.to_numpy(int)
    traits = people[[c for c in ("age","sex","PC1","PC2","PC3","PC4") if c in people]].apply(pd.to_numeric,errors="raise")
    # Ancestry labels are covariates for the error comparator as well as report strata.
    pop = pd.get_dummies(people.ancestry, dtype=float)
    x = np.column_stack([anchor,traits,pop])
    errors = (cal_y[fit] - anchor[cal][fit])**2
    forecasts = {}
    for name, design in (("risk_only",x),("risk_plus_count",np.column_stack([x,np.log1p(count)]))):
        mdl = HistGradientBoostingRegressor(max_iter=70,max_leaf_nodes=9,min_samples_leaf=40,
                                            early_stopping=False,random_state=seed)
        mdl.fit(design[cal][fit],errors)
        forecasts[name] = np.maximum(0,mdl.predict(design))
    keep = support.retained.map({"True":True,"False":False})
    if keep.isna().any(): raise ValueError("Invalid support gate")
    masks = {"all":np.ones(len(count),bool),"retained":keep.to_numpy(bool),"rejected":~keep.to_numpy(bool)}
    masks.update(count_policies(count,people.ancestry.to_numpy(str),cuts))
    thresholds = []
    for name, score in forecasts.items():
        cut = float(np.quantile(score[threshold_rows],.20))
        masks[name+"_20"] = score<=cut
        thresholds.append(dict(policy=name+"_20",cutoff=cut,source="CAL-B",n=int(threshold_rows.sum())))
    edges = np.unique(np.quantile(anchor[threshold_rows],np.arange(.1,1,.1)))
    cells = np.array([f"{a}/{b}" for a,b in zip(people.ancestry,np.searchsorted(edges,anchor))])
    return masks, forecasts, cells, thresholds


def save_forecasts(cfg,root,trait,out):
    """Issue individual forecasts before the paper evaluator can see TEST outcomes."""
    import json
    from core2 import atomic_table, atomic_json
    home=root/trait
    people=read_table(home/"cohort/participants.tsv.gz")
    support=aligned(read_table(home/"twins/support.tsv.gz"),people.id)
    anchor=aligned(read_table(home/"single.stack/predictions.tsv.gz"),people.id)["single.regional.prediction"].to_numpy(float)
    cal=people.role.eq("calibration")
    labels=aligned(read_table(home/f"cohort/{trait}.development.tsv.gz"),people.id[cal]).y.to_numpy(float)
    cuts=json.loads((home/"twins/model.json").read_text())["coverage_cutoffs"]
    masks,forecasts,cells,thresholds=freeze(people,support,anchor,labels,cfg["cohort"]["seed"],cuts)
    data={"id":people.id,"role":people.role,"twin_count":support.twin_count,"risk_cell":cells}
    data.update({"select_"+name:value for name,value in masks.items()})
    data.update({"forecast_"+name:value for name,value in forecasts.items()})
    atomic_table(pd.DataFrame(data),out/"predictability.tsv.gz")
    atomic_json(dict(anchor="single.regional", error="squared loss", fit="CAL-A", threshold="CAL-B",
                     thresholds=thresholds, test_labels_used=False),out/"predictability.json")

def ci_columns(name, point, draws):
    lo,hi,n,status=interval(draws,len(draws))
    return {name:point,name+"_low":lo,name+"_high":hi,name+"_draws":n,name+"_status":status}


def evaluate(cfg,root,trait,twins,sources):
    import json
    people = read_table(project_path(root,"tmp/cohort/participants.tsv.gz"))
    support = aligned(read_table(twins/"support.tsv.gz"),people.id)
    selected = [n for n in ("single.regional","abm.match","abm.match.raw","abm.trim","abm.random","single.stack","block.stack","csx.population","disco")
                if n in sources]
    anchor = "single.regional"
    key = cfg["cohort"]["seed"]
    reps = cfg["evaluation"]["bootstrap"]
    p = {}
    for name in selected:
        _,path,col = sources[name]
        p[name] = aligned(read_table(path,["id",col]),people.id)[col].to_numpy(float)
        if not np.isfinite(p[name]).all(): raise ValueError("Incomplete predictions: "+name)
    cal = people.role.eq("calibration")
    cuts = json.loads((twins/"model.json").read_text())["coverage_cutoffs"]
    issued=aligned(read_table(root/trait/"abm/predictability.tsv.gz"),people.id)
    from evaluate2 import boolean_mask
    masks={col[7:]:boolean_mask(issued[col]) for col in issued if col.startswith("select_")}
    forecasts={col[9:]:issued[col].to_numpy(float) for col in issued if col.startswith("forecast_")}
    cells=issued.risk_cell.to_numpy(str)
    thresholds=json.loads((root/trait/"abm/predictability.json").read_text())["thresholds"]
    test = people.role.eq("test").to_numpy()
    cohort = people.loc[test].reset_index(drop=True)
    y = aligned(read_table(project_path(root,f"tmp/cohort/_private/{trait}.test.tsv.gz")),cohort.id).y.to_numpy(float)
    binary = is_binary(trait)
    names = list(masks)
    mask = np.array([m[test] for m in masks.values()])
    preds = np.array([p[n][test] for n in selected])
    count = support.twin_count.to_numpy(int)[test]
    rows, error_rows = [], []
    for anc in ["ALL",*sorted(cohort.ancestry.unique())]:
        ix = np.ones(len(y),bool) if anc=="ALL" else cohort.ancestry.eq(anc).to_numpy()
        yy,pp,mm = y[ix],preds[:,ix],mask[:,ix]
        group = cohort.group_id.to_numpy()[ix]
        # All selection and model contrasts use identical family draws.
        point, bs, bp, _ = paired_cluster_contrasts(yy,pp,mm,group,reps,key)
        high = names.index("count_pooled_20")
        risk = names.index("risk_only_20")
        adj = risk_standardization(yy,pp,mm[high],group,cells[test][ix],reps,key)
        for i, model in enumerate(selected):
            for j, policy in enumerate(names):
                take = mm[j]
                row = metrics(yy[take],pp[i,take],binary)
                row.update(trait=trait, ancestry=anc, method=model, policy=policy, anchor=anchor,
                           paired_reference=selected[0],n_roster=len(yy),n_selected=int(take.sum()),
                           coverage=take.mean(), median_twins=np.median(count[ix][take]) if take.any() else np.nan)
                row.update(ci_columns("selected_minus_all_loss",point[i,j]-point[i,0],bs[:,i,j]))
                row.update(ci_columns("method_minus_reference_loss",point[i,j]-point[0,j],bp[:,i,j]))
                if model=="abm.trim":
                    for comparator, field in [("abm.random","trim_minus_random_loss"),
                                              ("csx.population","trim_minus_csx_loss"),
                                              ("disco","trim_minus_disco_loss"),
                                              ("block.stack","trim_minus_stack_loss")]:
                        if comparator in selected:
                            k=selected.index(comparator)
                            row.update(ci_columns(field,point[i,j]-point[k,j],bp[:,i,j]-bp[:,k,j]))
                if policy=="risk_plus_count_20":
                    row.update(ci_columns("added_count_selection_loss",point[i,j]-point[i,risk],bs[:,i,j]-bs[:,i,risk]))
                if j==high:
                    row.update(adj[i])
                    row.update(ci_columns("count_minus_risk_only_loss",point[i,j]-point[i,risk],bs[:,i,j]-bs[:,i,risk]))
                if binary:
                    for value,label in [(1,"case"),(0,"control")]:
                        total = np.sum(yy==value)
                        observed = (yy==value)&take
                        row[label+"_retention"] = observed.sum()/total if total else np.nan
                        row[label+"_brier"] = np.square(yy[observed]-pp[i,observed]).mean() if observed.any() else np.nan
                    if np.isfinite(yy).any():
                        rate=np.nanmean(yy)
                        row["brier_at_full_stratum_prevalence"]=rate*row["case_brier"]+(1-rate)*row["control_brier"]
                rows.append(row)
        actual = (yy-p[anchor][test][ix])**2
        predicted = [forecasts[n][test][ix] for n in ("risk_only","risk_plus_count")]
        v,_,draws,_ = paired_cluster_contrasts(actual,predicted,[np.ones(len(yy),bool)],group,reps,key)
        err=dict(trait=trait,ancestry=anc,method=anchor,n_evaluable=int(np.isfinite(actual).sum()),
                 risk_only_forecast_mse=v[0,0],risk_plus_count_forecast_mse=v[1,0])
        err.update(ci_columns("added_count_forecast_mse",v[1,0]-v[0,0],draws[:,1,0]))
        error_rows.append(err)
    cut_rows = [dict(policy=policy,ancestry=a,cutoff=cut,source="CAL features") for
                policy,by_ancestry in cuts.items() for a,cut in by_ancestry.items()]
    return [pd.DataFrame(rows),pd.DataFrame(error_rows),pd.DataFrame(cut_rows+thresholds).assign(trait=trait,anchor=anchor)]
