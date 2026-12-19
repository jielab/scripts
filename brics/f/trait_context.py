"""One trait per worker, including its outcome type and output namespace."""
import os
import re
from pathlib import Path
import numpy as np
from core2 import read_table

def valid_trait(name):
    return bool(re.fullmatch(r"[A-Za-z0-9](?:[A-Za-z0-9_-]|\.(?=[A-Za-z0-9]))*", name)) and name not in {
        'main','paper','tmp','jobs','logs','qc','cohort','state','gwas_inputs','pca','prsformer'}

def is_binary(trait):
    if os.environ.get("BRICS_ACTIVE_TRAIT") == trait:
        return os.environ.get("BRICS_OUTCOME_TYPE", "") == "binary"
    return trait == "t2dm"

def set_outcome(cfg, root, trait):
    choice = cfg.get("outcome_types", {}).get(trait, "auto")
    if choice not in {"auto","binary","continuous"}:
        raise ValueError(f"Invalid outcome type for {trait}: {choice}")
    from core2 import aligned
    folder = Path(root)/trait/"cohort"
    people = read_table(folder/"participants.tsv.gz", ["id","role"])
    y = aligned(read_table(folder/f"{trait}.development.tsv.gz"), people.loc[people.role.eq("train"),"id"]).y.to_numpy(float)
    values = np.unique(y[np.isfinite(y)])
    if len(values)<2:
        raise ValueError(f"{trait}: insufficient variation in TRAIN outcomes")
    if choice=="auto":
        choice = "binary" if np.array_equal(values,[0,1]) else "continuous"
    if choice=="binary" and not np.array_equal(values,[0,1]):
        raise ValueError(f"{trait}: binary outcome must be coded 0/1")
    os.environ["BRICS_OUTCOME_TYPE"] = choice
    return choice
