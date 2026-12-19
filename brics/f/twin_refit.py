"""Paired refits of the one-weight regional model with outcome-blind eligibility."""
import json
import joblib
from trait_context import is_binary
import numpy as np
import pandas as pd

from benchmark2 import CalibratedModel
from block_models import BlockTransform, feature_schema, fit_glmnet, predict_frozen
from core2 import aligned, atomic_json, atomic_table, group_folds, read_table
from output_layout import trait_path
from twin_support import load_inputs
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
