"""Apply the two original history models to strict-risk test participants."""
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from full_followup import prepare_blocks, time_frame
from timing_study import fitted, frozen_scale

# From CAD_figure_data.xlsx, window_auc, full follow-up in the v3 manuscript.
REFERENCE = {"NMR": ("met_common",0.7718015232279322),
             "Routine blood": ("bbc_common",0.7689442728968165)}


def project_history(ph, assays, inventory, test_ids, base):
    f,_,_=time_frame(ph,4)
    blocks,_=prepare_blocks(f,assays,inventory)
    labels=("met","bb","bc")
    history_valid=np.logical_and.reduce([blocks[k][2] for k in labels])
    # Keep anchor order, feature order, QC and class weights from full_followup.model.
    fit=history_valid & f.role.eq("training") & (f.pre_icd|f.no_prior)
    check=history_valid & f.role.eq("test") & f.post
    ref=f.loc[check].reset_index(drop=True)
    ids=pd.Index(pd.concat([ref.eid,pd.Series(test_ids,dtype=str)],ignore_index=True).drop_duplicates())
    target={}; target_ok=np.ones(len(ids),bool)
    for key in labels:
        rowmap,names,raw=assays["met" if key=="met" else "bbc"]
        pos=rowmap.reindex(ids); exists=pos.notna().to_numpy()
        fields=list(blocks[key][1]); cols=pd.Index(names).get_indexer(fields)
        if (cols<0).any():raise ValueError("A history-model feature is absent from its baseline assay")
        x=np.full((len(ids),len(fields)),np.nan,np.float32)
        x[exists]=raw[np.ix_(pos[exists].to_numpy(int),cols)]
        target[key]=x
        target_ok &= np.isfinite(x).mean(axis=1)>=.70
    anchor_y=f.loc[fit,"pre_icd"].to_numpy(bool); nt=int(anchor_y.sum()); nn=len(anchor_y)-nt
    if min(nt,nn)<10:raise ValueError("Insufficient original training anchors")
    archived=None
    for study in ("prot_met_bbc","met_bbc"):
        path=base/"tmp/full_followup"/(study+"_scores_LOCAL_ONLY.tsv.gz")
        if path.is_file():
            archived=pd.read_csv(path,sep="\t",dtype={"eid":str},usecols=["eid","met_common","bbc_common"]).set_index("eid",verify_integrity=True)
            break
    result={}; checks=[]
    for name,(archived_col,reference_auc) in REFERENCE.items():
        keys=["met"] if name=="NMR" else ["bb","bc"]
        anchors=np.column_stack([blocks[k][0][fit] for k in keys])
        query=np.column_stack([target[k][target_ok] for k in keys])
        train=np.arange(len(anchors)+len(query))<len(anchors)
        y=np.zeros(len(train),int);y[train]=anchor_y
        w=np.ones(len(y));w[train]=np.where(anchor_y,len(anchor_y)/(2*nt),len(anchor_y)/(2*nn))
        xx,_=frozen_scale(np.vstack([anchors,query]),train)
        s=pd.Series(fitted(xx,train,y,w,~train),index=ids[target_ok])
        original=s.reindex(ref.eid).to_numpy()
        if not np.isfinite(original).all():raise ValueError("Original held-out history participants lost on projection")
        use=(ref.prior|ref.no_prior).to_numpy()
        auc=roc_auc_score(ref.prior[use],original[use])
        maxdiff=np.nan
        if archived is not None:
            a=archived[archived_col].dropna()
            if set(a.index)!=set(ref.eid): raise ValueError("Saved and reconstructed history cohorts differ")
            maxdiff=float((a-s.reindex(a.index)).abs().max())
            if maxdiff>1e-4: raise ValueError("Reconstructed history scores differ from archived scores")
        if (int(ref.prior.sum()),int(ref.no_prior.sum()))!=(678,6156) or abs(auc-reference_auc)>1e-4:
            raise ValueError("Reconstructed history results differ from the v3 full-follow-up reference")
        result[name]=s.reindex(test_ids).to_numpy()
        checks.append(dict(panel=name,original_prevalent_anchors=nt,original_comparison_anchors=nn,
                           reference_AUC=reference_auc,reconstructed_AUC=auc,max_score_difference=maxdiff,
                           checked_archived_scores=archived is not None))
    return result,pd.DataFrame(checks)
