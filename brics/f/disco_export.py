"""Export individual interpolation weights together with independent DiscoDivas predictions."""
import numpy as np
import pandas as pd
from core2 import atomic_table,atomic_json
from disco2 import DEFAULT_ANCHORS as ANCHORS

def decompose(model, frame):
    """Derivative of the interpolated genetic score with respect to each raw discovery score."""
    names = list(model.anchor_names_)
    weights = model.interpolation_weights(frame)
    coefficients = np.stack([model.anchor_models_[a]["score_coef"] for a in names])
    coefficients = coefficients / model.score_scale_[None, :] / model.normalizer_.scale_[:, None]
    slopes = weights @ coefficients
    pcs = frame[list(model.pc_cols_)].to_numpy(float)
    pcfit = np.column_stack((np.ones(len(frame)), pcs)) @ model.normalizer_.coef_
    centering = coefficients @ model.score_mean_
    offset = -np.sum(weights * (centering + (pcfit + model.normalizer_.mean_) / model.normalizer_.scale_), axis=1)
    gates = np.zeros((len(frame), len(ANCHORS)))
    gates[:, [ANCHORS.index(a) for a in names]] = weights
    return gates, slopes, offset


def export(fitted,frame,folds,parts,panels,expected,out,trait):
    """Use the very same held-out models used for the TRAIN genetic predictions."""
    gates,slopes,offset=decompose(fitted,frame)
    # Record the full TRAIN mean before replacing TRAIN rows by held-out slopes.
    mean=slopes[frame.role.eq("train").to_numpy()].mean(0)
    atomic_table(pd.DataFrame([dict(scope="deployment",**dict(zip(panels,mean)))]),out/"channel_slopes.tsv")
    filled=np.zeros(len(frame),dtype=bool)
    for k,(held,(g,s,o)) in parts.items():
        if filled[held].any() or not np.all(folds[held]==k):
            raise ValueError("Invalid held-out fold")
        gates[held],slopes[held],offset[held]=g,s,o
        filled[held]=True
    if not np.array_equal(filled,frame.role.eq("train").to_numpy()):
        raise ValueError("Missing held-out interpolation weights")
    reconstructed=np.sum(frame[list(fitted.score_cols_)].to_numpy(float)*slopes,axis=1)+offset
    if not np.isfinite(reconstructed).all() or not np.allclose(reconstructed,expected,rtol=3e-4,atol=3e-4):
        raise ValueError("DiscoDivas prediction differs from the exported affine weights")
    data=pd.DataFrame({"id":frame.id,"pc_offset":offset})
    for j,a in enumerate(ANCHORS):data["gate_"+a]=gates[:,j]
    for j,a in enumerate(panels):data["slope_"+a]=slopes[:,j]
    atomic_table(data,out/"weights.tsv.gz")
    atomic_json(dict(source="3.disco",trait=trait,channels=panels,anchors=list(ANCHORS),folds=len(parts),
                     max_abs_reconstruction_error=float(np.max(np.abs(reconstructed-expected))),
                     test_labels_used=False),out/"weights.json")
