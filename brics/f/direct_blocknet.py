"""Direct trait predictors sharing the same TRAIN, tuning families and calibration families."""

# Direct blocknet
import hashlib

import joblib
from core2 import is_binary
import numpy as np
import pandas as pd
from sklearn.linear_model import LinearRegression, LogisticRegression, Ridge

from benchmark2 import raw_columns
from abm2 import check_roster, development_outcomes, regional_feature_schema
from core2 import NumericDesign, aligned, atomic_json, atomic_table, read_table
from output_layout import project_path, trait_path
from scipy.linalg import cho_factor, cho_solve
from scipy.linalg.blas import dsyrk


# Matched linear fit on all regional and global features using bounded tall-matrix batches.
RIDGE_PENALTIES = (1., 10., 100., 1000.)


def regional_ridge(array, ix, side, y, build, tune, mu, sd, batch=512):
    # Normal equations accumulated in double precision. No participants-by-participants matrix.
    width = len(mu) + side.shape[1] + 1
    gram = np.zeros((width,width),dtype=float,order="F")
    target = np.zeros(width)

    def batches(rows):
        for start in range(0,len(rows),batch):
            r = rows[start:start+batch]
            x = np.empty((len(r),width),dtype=float)
            x[:,:len(mu)] = ((array[ix[r]]-mu)/sd)[:,:,0]
            x[:,len(mu):-1] = side[r]
            x[:,-1] = 1.
            yield r,x

    for r,x in batches(np.flatnonzero(build)):
        gram = dsyrk(1.,x.T,beta=1.,c=gram,lower=1,overwrite_c=1)
        target += x.T @ y[r]
    coefficients=[]
    for penalty in RIDGE_PENALTIES:
        system=gram.copy(order="F")
        system.ravel(order="F")[::width+1][:-1] += penalty
        coefficients.append(cho_solve(cho_factor(system,lower=True,overwrite_a=True,check_finite=False),
                                      target,check_finite=False))
    candidates=np.column_stack(coefficients)
    sse=np.zeros(len(coefficients))
    for r,x in batches(np.flatnonzero(tune)):
        sse+=np.square(x@candidates-y[r,None]).sum(0)
    best=int(np.argmin(sse))
    beta=coefficients[best]
    raw=np.empty(len(y))
    for r,x in batches(np.arange(len(y))):
        raw[r]=x@beta
    return raw,dict(coefficients=beta,alpha=RIDGE_PENALTIES[best],
                    tune_mse=(sse/tune.sum()).tolist(),penalties=list(RIDGE_PENALTIES))


def fit(cfg, root, trait, method):
    binary = is_binary(trait)
    folder=trait_path(root,trait,method)
    folder.mkdir(parents=True,exist_ok=True)
    region=trait_path(root,trait,"regions")
    cohort=read_table(project_path(root,"tmp/cohort/participants.tsv.gz"))
    check_roster(cohort)
    ids=read_table(region/"ids.tsv").id
    ix=pd.Index(ids).get_indexer(cohort.id)
    array=np.load(region/"scores.npy",mmap_mode="r")[:,:,None]
    if np.any(ix<0) or len(array)!=len(ids):
        raise ValueError("Regional matrix differs from its participant manifest")
    manifest=read_table(region/"features.tsv")
    suffix="37" if "chrom37" in manifest else "38"
    start=manifest["start"+suffix].to_numpy(float)
    end=manifest["end"+suffix].to_numpy(float)
    tokens=pd.DataFrame(dict(CHR=manifest["chrom"+suffix].to_numpy(int),
                             source_population=manifest["map"].replace({"META":"ALL"}),
                             midpoint=(start+end)/2,length=end-start))
    scores=aligned(read_table(trait_path(root,trait,"baseline.predictions.tsv.gz")),cohort.id)
    raw_cols=raw_columns(scores)
    for col in raw_cols:cohort[col]=pd.to_numeric(scores[col],errors="raise")
    columns=raw_cols+cfg["benchmark"]["covariates"]
    dev=read_table(project_path(root,f"tmp/cohort/{trait}.development.tsv.gz"))
    y=development_outcomes(dev,cohort)
    build=cohort.role.eq("train").to_numpy() & np.isfinite(y)
    tune=cohort.role.eq("tune").to_numpy() & np.isfinite(y)
    groups=cohort.group_id.to_numpy(str)
    tune_groups=sorted(set(groups[tune]),key=lambda g:hashlib.sha256((f"blocknet-{trait}|"+g).encode()).digest())
    tune_model=tune & np.isin(groups,tune_groups[::2])
    calibrate=tune & ~tune_model
    if min(build.sum(),tune_model.sum(),calibrate.sum())<2:
        raise ValueError("Direct models need train families and disjoint tuning/calibration families")
    design=NumericDesign(columns).fit(cohort.loc[build])
    side=design.transform(cohort)
    roles=np.full(len(cohort),"query",dtype=object)
    roles[build]="build"
    roles[tune_model]="tune_model"
    opt=dict(cfg["direct_blocknet"],_binary=binary, binary_objective="brier", initialize_prevalence=True)
    if binary and any(len(np.unique(y[mask])) != 2 for mask in (build, tune_model, calibrate)):
        raise ValueError("Binary fits require cases and controls in build, tuning and calibration families")
    bundle=dict(design=design,config=opt,feature_schema=regional_feature_schema(manifest,len(tokens)))
    device="cpu"
    best_epoch=None
    if method=="direct.linear":
        models=[Ridge(alpha=a).fit(side[build],y[build]) for a in (1.,10.,100.,1000.)]
        ridge=min(models,key=lambda m: np.mean((m.predict(side[tune_model])-y[tune_model])**2))
        raw=ridge.predict(side);bundle["ridge"]=ridge
    elif method=="direct.regional_ridge":
        from blocknet import feature_scaler
        mu,sd=feature_scaler(array,ix[build])
        raw,ridge=regional_ridge(array,ix,side,y,build,tune_model,mu,sd)
        bundle.update(ridge=ridge,block_mean=mu,block_sd=sd)
    else:
        import torch
        from blocknet import feature_scaler,train,predict_model
        device=torch.device(cfg["block_deep"]["device"])
        torch.set_num_threads(cfg["runtime"]["threads"])
        opt["amp"]="bf16" if device.type=="cuda" and torch.cuda.is_bf16_supported() else "off"
        kind="transformer" if method=="direct.blocknet" else "side_mlp"
        if kind=="side_mlp":
            array=np.empty((len(array),0,1),np.float32)
            mu=sd=np.empty((0,1),np.float32)
        else:mu,sd=feature_scaler(array,ix[build])
        torch.manual_seed(opt["seed"])
        arr_side=side.astype(np.float32)
        net,history,info=train(kind,array,ix,arr_side,y,roles,tokens,opt,device,mu,sd)
        raw,emb=predict_model(net,kind,array,ix,arr_side,np.arange(len(y)),mu,sd,opt,device,
                              info["ymean"],info["ysd"],embedding=kind=="transformer")
        if emb is not None:np.save(folder/"embedding.npy",emb,allow_pickle=False)
        atomic_table(history,folder/"training.tsv")
        best_epoch=info["best_epoch"]
        bundle.update(tokens=tokens,info=info,block_mean=mu,block_sd=sd,
                      weights={k:v.detach().cpu() for k,v in net.state_dict().items()})
    cal=(LogisticRegression(C=1e6, max_iter=1000) if binary else LinearRegression()).fit(raw[calibrate,None],y[calibrate])
    calibrated = cal.predict_proba(raw[:,None])[:,1] if binary else cal.predict(raw[:,None])
    bundle["calibration"]={method:cal}
    pred=pd.DataFrame({"id":cohort.id,method+".prediction":calibrated})
    joblib.dump(bundle,folder/"model.joblib",compress=3)
    atomic_table(pred,folder/"predictions.tsv.gz")
    atomic_json(dict(trait=trait, binary=binary,
                     methods=[method],
                     side_columns=columns,n_build=int(build.sum()),n_tune_model=int(tune_model.sum()),
                     n_prediction_calibration=int(calibrate.sum()),best_epoch=best_epoch,
                     device=str(device),threads=cfg["runtime"]["threads"],test_labels_used=False,calibration_labels_used=False),folder/"model.json")


# Prospective trait precision screening using a frozen BlockNet and independent calibration families.
from scipy.spatial import cKDTree
from sklearn.decomposition import PCA
from sklearn.ensemble import HistGradientBoostingRegressor

from core2 import identified

POLICIES = ("regional_count", "latent_count", "risk_only", "risk_count", "risk_local")
PREFIX = "selected_twin_"


def tie_key(value):
    return int.from_bytes(hashlib.blake2b(str(value).encode(),digest_size=8,person=b'BRICS-TWIN').digest(),'big')


def freeze_top(scores, reference, ids, fraction=.20):
    """Exact top fraction in reference, stable threshold for subsequent participants including ties."""
    keys=np.array([tie_key(i) for i in ids],dtype=np.uint64)
    r=np.flatnonzero(reference & np.isfinite(scores))
    if not len(r):
        return np.zeros(len(scores),bool),None
    keep=min(len(r),max(1,int(np.ceil(reference.sum()*fraction))))
    last=r[np.lexsort((keys[r],-scores[r]))[keep-1]]
    value=scores[last]
    selected=(scores>value)|((scores==value)&(keys<=keys[last]))
    return selected,dict(score=float(value),tie_key=int(keys[last]),n_reference=int(reference.sum()),n_eligible=len(r))


def count_twins(z, cohort, donor, thresholds, y, workers, radius_k):
    """Exact TRAIN counts within ancestry; query and donor families are disjoint by cohort contract."""
    groups=cohort.group_id.to_numpy(str)
    pop=cohort.ancestry.to_numpy(str)
    query=~cohort.role.eq("train").to_numpy()
    count=np.full(len(z),np.nan); families=count.copy(); spread=count.copy(); kth=count.copy()
    radii={}
    for ancestry in sorted(set(pop[query])):
        bank=np.flatnonzero(donor & (pop==ancestry))
        ref=np.flatnonzero(thresholds & (pop==ancestry))
        rows=np.flatnonzero(query & (pop==ancestry))
        if len(bank)<radius_k or len(ref)<20:
            radii[ancestry]=dict(status="insufficient_reference",donors=len(bank),reference=len(ref))
            continue
        tree=cKDTree(z[bank])
        reference_dist=tree.query(z[ref],k=[radius_k],workers=workers)[0].ravel()
        radius=max(float(np.median(reference_dist)),1e-10)
        radii[ancestry]=dict(status="available",radius=radius,donors=len(bank),reference=len(ref))
        for first in range(0,len(rows),256):
            batch=rows[first:first+256]
            kth[batch]=tree.query(z[batch],k=[radius_k],workers=workers)[0].ravel()/radius
            neighbors=tree.query_ball_point(z[batch],radius,workers=workers)
            for i,local in zip(batch,neighbors):
                matches=bank[np.asarray(local,int)]
                count[i]=len(matches)
                families[i]=len(np.unique(groups[matches]))
                if len(matches)>=2:
                    spread[i]=np.std(y[matches],ddof=1)
    return count,families,kth,spread,radii


def fit_twins(cfg,root,trait):
    opt=cfg["ldl_twins"]
    folder=trait_path(root,trait,"blocknet.twins");folder.mkdir(parents=True,exist_ok=True)
    cohort=identified(read_table(project_path(root,"tmp/cohort/participants.tsv.gz")))
    check_roster(cohort)
    direct=trait_path(root,trait,"direct.blocknet")
    pred=identified(read_table(direct/"predictions.tsv.gz"))
    index=pd.Index(pred.id).get_indexer(cohort.id)
    embedding=np.load(direct/"embedding.npy",mmap_mode="r")
    if np.any(index<0) or len(embedding)!=len(pred) or len(pred)!=len(cohort):
        raise ValueError("BlockNet embeddings, frozen prediction IDs and cohort differ")
    prediction=pred["direct.blocknet.prediction"].to_numpy(float)[index]
    develop=identified(read_table(project_path(root,f"tmp/cohort/{trait}.development.tsv.gz")))
    cal=cohort.role.eq("calibration").to_numpy()
    fit_half=np.asarray([bool(tie_key("cal/"+g)%2) for g in cohort.group_id])
    train=cohort.role.eq("train").to_numpy()
    permitted=train|(cal&fit_half)
    y=np.full(len(cohort),np.nan)
    y[permitted]=pd.to_numeric(aligned(develop,cohort.id[permitted]).y,errors="raise")
    donor=train&np.isfinite(y)
    if donor.sum()<3:
        raise ValueError("Too few TRAIN donors with observed outcomes")
    if not 0<float(opt["coverage"])<1 or int(opt["dimensions"])<1 or int(opt["radius_k"])<1:
        raise ValueError("Twin dimensions and radius_k must be positive; coverage must be between 0 and 1")
    dims=min(int(opt["dimensions"]),int(donor.sum()-1),embedding.shape[1])
    pca=PCA(n_components=dims,svd_solver="full").fit(embedding[index[donor]])
    z=pca.transform(embedding[index])
    threshold=cal&~fit_half
    n,families,kth,spread,radii=count_twins(z,cohort,donor,threshold,y,cfg["runtime"]["threads"],int(opt["radius_k"]))
    bank_ok=np.isfinite(n)
    abm=identified(read_table(trait_path(root,trait,"abm/abm.predictions.tsv.gz")))
    region_count=np.full(len(y),np.nan);query=~train
    region_count[query]=pd.to_numeric(aligned(abm,cohort.id[query]).n_support,errors="raise")
    raw=cohort[["age","sex","PC1","PC2","PC3","PC4"]].apply(pd.to_numeric,errors="raise").to_numpy(float)
    basic=np.column_stack([prediction,raw])
    counts=np.column_stack([basic,np.log1p(n),np.log1p(families)])
    local=np.column_stack([counts,kth,spread])
    extended={"risk_only":basic,"risk_count":counts,"risk_local":local}
    fit_rows=cal&fit_half&bank_ok&np.isfinite(y)
    scores={"regional_count":region_count,"latent_count":n}
    heads={}
    result=cohort[["id","role","ancestry"]].copy()
    result["twin_count"]=n;result["twin_families"]=families
    result["twin_kth_distance_ratio"]=kth;result["twin_train_sd"]=spread
    for name,matrix in extended.items():
        if fit_rows.sum()<2:
            scores[name]=np.full(len(y),np.nan)
            result[name+".twin_expected_loss"]=scores[name]
            continue
        head=HistGradientBoostingRegressor(max_iter=80,max_leaf_nodes=7,min_samples_leaf=max(5,min(150,int(fit_rows.sum()/30))),
            l2_regularization=10.,early_stopping=False,random_state=cfg["cohort"]["seed"])
        head.fit(matrix[fit_rows],np.square(y[fit_rows]-prediction[fit_rows]))
        loss=np.full(len(y),np.nan)
        loss[bank_ok]=np.maximum(0,head.predict(matrix[bank_ok]))
        result[name+".twin_expected_loss"]=loss
        scores[name]=-loss;heads[name]=head
    cuts={}
    for name,values in scores.items():
        selected=np.zeros(len(y),bool);cuts[name]={}
        for ancestry,info in radii.items():
            if info["status"]!="available":continue
            member=bank_ok&cohort.ancestry.eq(ancestry).to_numpy()
            eligible=member&np.isfinite(values)
            if name in ("regional_count","latent_count"):
                eligible &= values>0
            # A zero count cannot be advertised as a matched twin. Coverage is always reported.
            pool=threshold&member
            scores_for_cut=np.where(eligible,values,-np.inf)
            mask,record=freeze_top(scores_for_cut,pool,cohort.id.to_numpy(),opt["coverage"])
            selected|=mask&eligible
            cuts[name][ancestry]=record
        result[PREFIX+name]=selected
    # Use the independent policy-calibration predictions, never TEST outcomes, to define risk cells.
    reference_predictions=prediction[threshold]
    edges=(np.unique(np.quantile(reference_predictions,np.arange(.1,1.,.1)))
           if reference_predictions.size else np.array([],dtype=float))
    result["twin_risk_bin"]=np.searchsorted(edges,prediction,side="right")
    atomic_table(result,folder/"predictions.tsv.gz")
    joblib.dump(dict(pca=pca,error_models=heads,donor_z=z[donor],donor_id=cohort.id.to_numpy()[donor],
                     donor_family=cohort.group_id.to_numpy()[donor],donor_ancestry=cohort.ancestry.to_numpy()[donor],
                     donor_outcome=y[donor]),folder/"model.joblib",compress=3)
    atomic_json(dict(trait=trait,radii=radii,thresholds=cuts,risk_edges=edges.tolist(),dimensions=dims,radius_k=int(opt["radius_k"]),
                     coverage=float(opt["coverage"]),error_fit_n=int(fit_rows.sum()),threshold_n=int(threshold.sum()),
                     head_features={"risk_only":["BlockNet prediction","age","sex","PC1","PC2","PC3","PC4"],
                                    "risk_count":"risk_only + log donor count + log donor family count",
                                    "risk_local":"risk_count + relative kth distance + donor outcome SD"},
                     error_fit="calibration families (hash partition 1), fixed direct.blocknet squared error",
                     threshold_role="disjoint calibration families (partition 0), features only",
                     count_definition="TRAIN donors with observed outcome in the same ancestry, within the frozen embedding radius",
                     test_outcomes_used=False),folder/"model.json")
