"""Evaluate a frozen trait on its own untouched TEST rows and publish aggregate figure data."""

# Held-out performance, paired family contrasts and calibration curves.
import json

import re

from pathlib import Path

import numpy as np

import pandas as pd

from sklearn.metrics import precision_recall_curve,roc_curve

from core2 import aligned,atomic_json,atomic_table,check_roles,read_table,stamp

from evaluate2 import FrozenDiscrimination,boolean_mask,interval,metrics

from file_lock import file_lock

from output_layout import project_path,trait_path,disco_home

from methods import published

def bootstrap(y,p,refs,groups,binary,reps,seed):
    """One family resample for each candidate and its references, including ties in ranking."""
    _,ix=np.unique(groups,return_inverse=True)
    ng=int(ix.max())+1
    counts=np.bincount(ix)
    ys=np.bincount(ix,weights=y);sq=np.bincount(ix,weights=y*y)
    diffs=np.array([np.bincount(ix,weights=(p-y)**2-(r-y)**2) for r in refs])
    ranks=[FrozenDiscrimination(y,p),*[FrozenDiscrimination(y,r) for r in refs]] if binary else []
    def draw(w):
        n=w@counts
        delta=diffs@w/n
        if not binary:
            var=w@sq/n-(w@ys/n)**2
            return np.column_stack([delta,-delta/var if var>0 else np.full(len(refs),np.nan)])
        scores=np.array([r.scores(w[ix]) for r in ranks])
        return np.column_stack([delta,scores[0]-scores[1:]])
    point=draw(np.ones(ng))
    rng=np.random.default_rng(seed)
    b=np.empty((reps,*point.shape));b[:]=np.nan
    if ng>=2:
        for i in range(reps):b[i]=draw(np.bincount(rng.integers(0,ng,ng),minlength=ng))
    return point,b

def curve_points(y,p,cal,classification,probability):
    """Calibration-set score deciles, test histograms, and full-score ROC / PR."""
    curves=[]
    def add(kind,x,z,n=None,observed=None):
        curves.append(dict(curve=kind,x=float(x),y=float(z),n=n,observed=observed))
    edges=np.unique(np.quantile(cal,np.arange(.1,1,.1)))
    bins=np.searchsorted(edges,p,side="right")
    for k in np.unique(bins):
        ok=bins==k;n=int(ok.sum());obs=float(y[ok].mean());avg=float(p[ok].mean())
        add("outcome by score bin",k+1,obs,n,avg)
        if probability or not classification:add("calibration",avg,obs,n)
    lo,hi=np.min(p),np.max(p)
    if hi<=lo:hi=lo+1e-8
    breaks=np.linspace(lo,hi,41)
    for label,mask in ([("case",y==1),("control",y==0)] if classification else [("all",np.ones(len(y),bool))]):
        ns,_=np.histogram(p[mask],bins=breaks)
        for x,n in zip((breaks[:-1]+breaks[1:])/2,ns):
            add("score distribution · "+label,x,n/max(1,mask.sum()),int(n))
    if classification and len(np.unique(y))==2:
        fpr,tpr,_=roc_curve(y,p);pr,rec,_=precision_recall_curve(y,p)
        for kind,x,z in (("ROC",fpr,tpr),("precision–recall",rec,pr)):
            for i in np.unique(np.linspace(0,len(x)-1,min(180,len(x)),dtype=int)):add(kind,x[i],z[i])
    return curves

def evaluate_method(t,name,y,p,cal,cohort,calpop,refs,cov,cfg):
    perf=[];pairs=[];curves=[]
    observed=np.isfinite(y)
    for anc in ["ALL",*sorted(cohort.ancestry.unique())]:
        mask=observed.copy()
        if anc!="ALL":mask &= cohort.ancestry.eq(anc).to_numpy()
        if not mask.any():continue
        pc=cal if anc=="ALL" else cal[calpop==anc]
        group=cohort.group_id.to_numpy()[mask];yy=y[mask];pp=p[mask]
        for endpoint in [t]:
            from core2 import is_binary
            bi=is_binary(t)
            high=endpoint=="ldl.high"
            target=(yy>=cfg["evaluation"].get("ldl_threshold",4.9)).astype(float) if high else yy
            base=dict(trait=t,endpoint=endpoint,ancestry=anc,method=name)
            if high:
                scores=FrozenDiscrimination(target,pp).scores(np.ones(len(pp)))
                row=dict(auroc=scores[0],auprc=scores[1],n_cases=int(target.sum()),event_fraction=target.mean())
            else:row=metrics(target,pp,bi,fit_calibration=True,covariate=cov[mask] if cov is not None else None)
            perf.append(dict(**base,**{**row,"n":len(yy),"families":len(np.unique(group))}))
            others=[k for k in refs if k!=name]
            if others:
                reps=cfg["evaluation"]["bootstrap"];seed=cfg["cohort"]["seed"]
                # A high-LDL ranking score is in mmol/L. Its MSE against a 0/1 label has no interpretation.
                pt,bs=bootstrap(target,pp,[refs[k][mask] for k in others],group,bi,reps,seed)
                labels=("Brier","AUROC","AP") if bi else ("MSE","predictive_R2")
                for j,ref in enumerate(others):
                    for k,label in enumerate(labels):
                        if high and k==0:continue
                        low,up,n,status=interval(bs[:,j,k],reps)
                        pairs.append(dict(**base,reference=ref,metric=label,difference=pt[j,k],
                                          ci_low=low,ci_high=up,valid_draws=n,ci_status=status))
            if len(pc):
                curves.extend(dict(**base,**r) for r in curve_points(target,pp,pc,bi,bi and not high))
    return [pd.DataFrame(x) for x in (perf,pairs,curves)]

def read_scores(path,cols,ids):
    # Read numeric scores directly, keeping the participant IDs as strings.
    d=pd.read_csv(path,sep="\t",usecols=["id",*cols],dtype={"id":str})
    if d.id.isna().any() or d.id.duplicated().any():raise ValueError("Invalid prediction IDs: "+str(path))
    d=d.set_index("id").reindex(ids)
    if not np.isfinite(d.to_numpy(float)).all():raise ValueError("Incomplete CALIBRATION/TEST predictions: "+str(path))
    return d


# Five main and three supplementary figures; each workbook contains its plotted data.
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import LogNorm
from matplotlib.ticker import PercentFormatter
from matplotlib.cm import ScalarMappable

INK="#203446";TEAL="#087e83";BLUE="#50779d";AMBER="#b06039";LIGHT="#dce5e8"
LABEL={"prsformer":"PRSformer", "single.genomewide":"PRS-CS · genome-wide","single.global":"PRS-CS · covered sum",
       "single.regional":"Regional elastic net","single.ridge":"Regional ridge","single.stack":"Single-GWAS stack",
       "csx.population":"PRS-CSx","disco":"DiscoDivas","block.stack":"Multichannel stack",
       "single.risk":"Risk only","universal.auto":"Regional auto-META",
       "abm.trim":"Support-trimmed refit","abm.random":"Random-trimmed refit",
       "abm.match":"Calibrated twin match","abm.match.raw":"Direct twin match","block.glmnet.constant":"Constant gate",
       "block.glmnet.disco":"Individual gate","count_pooled_20":"Highest counts · pooled",
       "count_within_20":"Highest counts · within ancestry","retained":"Retained","rejected":"Rejected",
       "risk_only_20":"Risk-only selection","risk_plus_count_20":"Risk + count selection"}
def label(x):return LABEL.get(x,x)
def axes(title,n=2):
    fig,ax=plt.subplots(1,n,figsize=(16 if n==3 else 12.8,5.7),layout="constrained",squeeze=False)
    fig.suptitle(title,fontsize=17,fontweight="bold",x=.015,ha="left",color=INK)
    for a in ax[0]:
        a.spines[["top","right"]].set_visible(False)
        a.set_axisbelow(True)
    return fig,ax[0]
def heading(a,i,text):a.set_title(f"({chr(97+i)})  {text}",loc="left",fontsize=12,pad=12,fontweight="bold",color=INK)
def note(a,s):
    a.set_axis_off();a.text(.04,.57,s,transform=a.transAxes,color=INK,fontsize=12,va="center",wrap=True)
def dots(a,v,names,x,lo=None,hi=None,zero=False):
    if v.empty:note(a,"No evaluable contrast");return
    v=v.reset_index(drop=True)
    for j,r in v.iterrows():
        est=r[x]
        if not np.isfinite(est):continue
        if lo and np.isfinite(r[lo]) and np.isfinite(r[hi]):a.plot([r[lo],r[hi]],[j,j],color=TEAL,lw=2)
        a.scatter(est,j,s=45,color=TEAL,zorder=3)
        a.annotate(f"{est:.4g}",(est,j),xytext=(5,6),textcoords="offset points",fontsize=8)
    if zero:a.axvline(0,color="#738595",lw=.8,ls="--")
    a.set_yticks(np.arange(len(v)),[label(str(i)) for i in v[names]])
    a.set_ylim(len(v)-.4,-.7);a.margins(x=.19)
def save(folder,key,fig,meta,desc,*,guide_axes=None,**tables):
    if meta.get("figure_note"):
        fig.supxlabel(meta["figure_note"],fontsize=9,color=INK)
    fig.canvas.draw()
    for ax in fig.axes if guide_axes is None else guide_axes:
        if ax.axison:
            low, high = sorted(ax.get_xlim())
            ticks = [x for x in ax.get_xticks() if low <= x <= high]
            lines = LineCollection([[(x, 0), (x, 1)] for x in ticks],
                                   transform=ax.get_xaxis_transform(), colors="#b5c4c9",
                                   linewidths=.8, alpha=.30, zorder=.5)
            ax.add_collection(lines, autolim=False)
    fig.savefig(folder/(key+".png"),dpi=210,facecolor="white")
    plt.close(fig)
    with pd.ExcelWriter(folder/(key+".out.xlsx"),engine="openpyxl") as w:
        for name,frame in {"figure":pd.DataFrame([{**meta,"figure":key,"description":desc}]),**tables}.items():
            frame=frame.copy()
            frame.to_excel(w,sheet_name=name,index=False)
            sh=w.sheets[name];sh.freeze_panes="B2"
            # Preserve literal text, including strings beginning with '='.
            for row in sh.iter_rows():
                for cell in row:
                    if isinstance(cell.value,str):cell.data_type="s"
            if len(frame.columns):
                sh.auto_filter.ref=f"A1:{get_column_letter(len(frame.columns))}{len(frame)+1}"
                for i,col in enumerate(frame,1):
                    cell=sh.cell(1,i)
                    cell.font=Font(bold=True,color="FFFFFF")
                    cell.fill=PatternFill(fill_type="solid",fgColor="234659")
                    cell.alignment=Alignment(wrap_text=True,vertical="center")
                    width=max(len(str(col))+1,frame[col].head(100).astype(str).str.len().max() if len(frame) else 9)
                    sh.column_dimensions[get_column_letter(i)].width=min(max(13,width+2),78)
                sh.row_dimensions[1].height=30

def architecture(folder,meta,d):
    x=d["atlas"].sort_values(["chrom38","start38"]).copy()
    ranked=x.sort_values("variance_share",ascending=False).reset_index(drop=True)
    ranked["rank"]=np.arange(1,len(x)+1);ranked["cumulative_share"]=ranked.variance_share.cumsum()
    fig,ax=axes(f'{meta["trait"]}   |   Block PRS density across the genome')
    a,b=ax;heading(a,0,"TRAIN variance across LD blocks");heading(b,1,"Concentration of the block score")
    y=x.chrom38.to_numpy(float);left=x.start38.to_numpy()/1e6;right=x.end38.to_numpy()/1e6
    vertices=[[(l,i-.34),(r,i-.34),(r,i+.34),(l,i+.34)] for i,l,r in zip(y,left,right)]
    v=x.variance_share.to_numpy()*100;positive=v[v>0]
    vmin=max(1e-8,min(np.quantile(positive,.03),positive.max()*.5))
    norm=LogNorm(vmin=vmin,vmax=positive.max());cmap=plt.get_cmap("magma")
    colors=cmap(norm(np.maximum(v,vmin)));colors[v==0]=[.87,.89,.9,1]
    a.add_collection(PolyCollection(vertices,facecolors=colors,edgecolors="none"))
    top=ranked.iloc[0];a.plot((top.start38+top.end38)/2e6,top.chrom38,"o",ms=8,mfc="none",mec=TEAL)
    a.set(xlim=(0,right.max()*1.02),ylim=(max(y)+1,min(y)-1),xlabel="Position on chromosome (Mb, GRCh38)",ylabel="Chromosome")
    cs=np.unique(y).astype(int);a.set_yticks(cs if len(cs)<=12 else cs[::2])
    fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),ax=a,location="bottom",shrink=.74,pad=.12,label="Share of summed block variances (%)")
    b.plot(ranked["rank"],ranked.cumulative_share,color=TEAL,lw=2)
    n=min(10,len(ranked));frac=ranked.iloc[n-1].cumulative_share
    b.scatter([n],[frac],color=AMBER,zorder=3);b.annotate(f"Top {n}: {frac:.1%}",(n,frac),xytext=(8,-15),textcoords="offset points")
    b.set_xscale("log");b.yaxis.set_major_formatter(PercentFormatter(1));b.set(xlabel="Blocks ranked by variance",ylabel="Cumulative share",ylim=(0,1.045))
    b.text(.04,.06,f'Largest block\n{top.block_id}\n{top.variance_share:.1%}',transform=b.transAxes,color=INK)
    series=[(str(x.source.iloc[0]),x)]
    if "meta_atlas" in d:series.append((str(d["meta_atlas"].source.iloc[0]),d["meta_atlas"]))
    summary=pd.DataFrame([dict(source=name,blocks=len(frame),active_blocks=int((frame.score_sd>0).sum()),
        top_block=frame.loc[frame.variance_share.idxmax(),"block_id"],top1=frame.variance_share.max(),
        top10=frame.variance_share.nlargest(10).sum()) for name,frame in series])
    extra={"matched_META_atlas":d["meta_atlas"]} if "meta_atlas" in d else {}
    save(folder,"Fig1",fig,meta,"Share = TRAIN variance of one block PRS divided by the sum over blocks; gray marks zero-variance blocks. This quantity describes score concentration.",guide_axes=(b,),atlas=x,ranked_blocks=ranked,concentration=summary,**extra)
def performance_figure(folder,key,meta,d,names,focus,refs,reason=None):
    metric="auroc" if meta["outcome"]=="binary" else "r2";measure="AUROC" if metric=="auroc" else "Predictive R²"
    title="Independent single-GWAS block prediction" if key=="Fig2" else "Multi-ancestry prediction"
    fig,ax=axes(f'{meta["trait"]}   |   {title}',3)
    if reason:
        note(ax[0],reason)
        for a in ax[1:]:a.remove()
        save(folder,key,fig,meta,reason,status=pd.DataFrame([dict(analysis="not available",reason=reason)]));return
    perf=d["performance"];pairs=d["contrasts"]
    p=perf[perf.method.isin(names)].copy()
    p["method"]=pd.Categorical(p.method,names,ordered=True);p=p.sort_values("method")
    h=pairs[(pairs.method==focus)&pairs.reference.isin(refs)&(pairs.metric==("AUROC" if metric=="auroc" else "predictive_R2"))].copy()
    heading(ax[0],0,"All evaluable TEST participants");dots(ax[0],p[p.ancestry=="ALL"],"method",metric);ax[0].set_xlabel(measure)
    heading(ax[1],1,"Paired gain on identical participants")
    contrast=h[h.ancestry=="ALL"].copy()
    contrast["comparison"]=["vs "+label(ref) for ref in contrast.reference]
    dots(ax[1],contrast,"comparison","difference","ci_low","ci_high",True);ax[1].set_xlabel("Difference in "+measure+" (family bootstrap 95% CI)")
    grouped=h.loc[(h.ancestry!="ALL") & (h.reference==refs[0])]
    heading(ax[2],2,"Gain by target ancestry")
    dots(ax[2],grouped,"ancestry","difference","ci_low","ci_high",True)
    ax[2].set_xlabel(f"Difference in {measure} vs {label(refs[0])}")
    details={"stack_weights":d["stack_weights" if key=="Fig2" else "multi_weights"]} if ("stack_weights" if key=="Fig2" else "multi_weights") in d else {}
    if key=="Fig3":
        details.update({k:d[k] for k in ("gate_coefficients","channel_slopes") if k in d})
        details["other_performance"]=perf[~perf.method.isin(names)]
        details["matched_META_contrasts"]=pairs[pairs.method.str.startswith("universal.")]
    save(folder,key,fig,meta,"Performance on held-out TEST outcomes. Workbook includes ancestry-stratified rows and paired differences.",performance=p,contrasts=pairs[pairs.method.isin(names)],**details)
def twin_figures(folder,meta,d):
    pol=d["policies"];anchor=pol.anchor.iloc[0];v=pol[(pol.ancestry=="ALL")&(pol.method==anchor)]
    fig,ax=axes(f'{meta["trait"]}   |   Training support and prospective predictability')
    a,b=ax;heading(a,0,"TEST profiles with zero matched donors");heading(b,1,"Selection by pre-outcome support")
    cov=d["coverage"].copy();cov["zero_fraction"]=cov.zero_twins/cov.n
    sub=cov[cov.role=="test"];a.barh(sub.ancestry,sub.zero_fraction,color=BLUE);a.set_xlim(0,1);a.xaxis.set_major_formatter(PercentFormatter(1));a.set_xlabel("Fraction with zero twins")
    for i,z in enumerate(sub.itertuples()):a.text(min(z.zero_fraction+.012,.85),i,f"{z.zero_fraction:.1%}",va="center",fontsize=9)
    sel=v[v.policy.isin(["retained","rejected","count_pooled_20","count_within_20"])];dots(b,sel,"policy","selected_minus_all_loss","selected_minus_all_loss_low","selected_minus_all_loss_high",True)
    b.set_xlabel("Selected minus full TEST loss (95% CI)")
    save(folder,"Fig4",fig,meta,"Counts exclude the query family. Coverage includes all query profiles. Loss contrasts use participants with observed outcomes.",coverage=cov,policies=pol[pol.method==anchor],cutoffs=d["cutoffs"],**({"geometry":d["geometry"]} if "geometry" in d else {}))
    fig,ax=axes(f'{meta["trait"]}   |   Individual matching and support-filtered prediction')
    a,b=ax;heading(a,0,"Prediction on the full TEST set");heading(b,1,"Trimming versus random removal")
    allp=pol[(pol.ancestry=="ALL")&(pol.policy=="all")&pol.method.isin([anchor,"abm.match.raw","abm.match","abm.trim","abm.random"])];dots(a,allp,"method","primary_loss");a.set_xlabel("Brier score" if meta["outcome"]=="binary" else "Mean squared error")
    rv=pol[(pol.method=="abm.trim") & (pol.policy=="all")]
    dots(b,rv,"ancestry","trim_minus_random_loss","trim_minus_random_loss_low","trim_minus_random_loss_high",True);b.set_xlabel("Trimmed minus random-control loss (95% CI)")
    save(folder,"Fig5",fig,meta,"Lower loss is better. The random control removes the same number within role and ancestry.",policies=pol,performance=d["performance"][d["performance"].method.str.startswith("abm.")],**({"match":d["match"]} if "match" in d else {}))
def supplement(folder,meta,d):
    fig,ax=axes(f'{meta["trait"]}   |   Calibration in TEST',1);a=ax[0]
    curves=d["curves"];v=curves[(curves.ancestry=="ALL")&(curves.curve=="calibration")&curves.method.isin(["single.global","single.stack","universal.auto","csx.population","disco","block.stack","abm.match"])]
    for n,rows in v.groupby("method",sort=True):a.plot(rows.x,rows.y,"o-",ms=4,label=label(n))
    if "prsformer_curves" in d:
        pf=d["prsformer_curves"].query("ancestry=='ALL' and curve=='calibration'")
        if len(pf):
            v=pd.concat([v,pf],ignore_index=True)
            a.plot(pf.x,pf.y,"D--",ms=4,lw=1.8,color="#7C3F89",label="PRSformer")
    if "prsformer_status" in d:
        row=d["prsformer_status"].iloc[0]
        if row.status!="evaluated":
            fig.supxlabel("PRSformer excluded | "+str(row.status)+" (see prsformer_status.tsv)",fontsize=9,color=AMBER)
    if len(v):
        lim=[min(v.x.min(),v.y.min()),max(v.x.max(),v.y.max())];a.plot(lim,lim,"--",color="#95a0a5",lw=.8);a.legend(frameon=False)
    a.set(xlabel="Mean frozen prediction",ylabel="Mean observed phenotype")
    save(folder,"Figs1",fig,meta,"Bin boundaries are learned on CAL. All strata are provided.",curves=curves,
         **{k: v for k, v in d.items() if k.startswith("prsformer_")})
    if "coefficients" not in d:return
    fig,ax=axes(f'{meta["trait"]}   |   Regional coefficients',1);a=ax[0]
    coef=d["coefficients"].copy()
    coef["per_train_sd"]=coef.correction_coef_per_score_unit*coef.score_sd
    show=coef.loc[coef.per_train_sd.abs().nlargest(min(12,len(coef))).index].sort_values("per_train_sd")
    a.barh(show.block_id,show.per_train_sd,color=np.where(show.per_train_sd>=0,TEAL,AMBER));a.set_xlabel("Regional correction per TRAIN SD of the block score")
    extra={k:d[k] for k in ("ridge","sums","counts") if k in d}
    save(folder,"Figs2",fig,meta,"Signed glmnet regional corrections on the fitted scale. Binary coefficients act on the logit scale.",coefficients=coef,**extra)
    fig,ax=axes(f'{meta["trait"]}   |   Does twin count add information about prediction error?')
    err=d["error"];heading(ax[0],0,"Squared-error forecast");dots(ax[0],err,"ancestry","added_count_forecast_mse","added_count_forecast_mse_low","added_count_forecast_mse_high",True);ax[0].set_xlabel("Risk + count minus risk-only forecast MSE")
    pol=d["policies"];v=pol[(pol.method==pol.anchor)&(pol.policy=="risk_plus_count_20")]
    heading(ax[1],1,"Lowest forecast-error fifth");dots(ax[1],v,"ancestry","added_count_selection_loss","added_count_selection_loss_low","added_count_selection_loss_high",True);ax[1].set_xlabel("Risk + count minus risk-only selection loss")
    save(folder,"Figs3",fig,meta,"CAL-A learns the error models and CAL-B fixes the selection cutoffs. TEST supplies evaluation outcomes.",forecast=err,policies=pol[pol.method==pol.anchor],cutoffs=d["cutoffs"])
def draw(folder,meta,d):
    architecture(folder,meta,d)
    if meta.get("single",True):
        performance_figure(folder,"Fig2",meta,d,["single.genomewide","single.global","single.regional","single.ridge","single.stack"],
                           "single.stack",["single.global","single.genomewide"],meta.get("single_unavailable"))
    if meta["multi"] and "multi_weights" not in d:
        performance_figure(folder,"Fig3",meta,d,["csx.population","block.glmnet","universal.auto"],
                           "block.glmnet",["csx.population"])
    else:
        performance_figure(folder,"Fig3",meta,d,["csx.population","disco","block.stack"],"block.stack",["csx.population","disco"],
                           None if meta["multi"] else "Only one discovery GWAS is available for this trait.")
    if meta.get("single",True):
        twin_figures(folder,meta,d)
    supplement(folder,meta,d)


# Trait paper
from contextlib import ExitStack
from tempfile import TemporaryDirectory
import os

from core2 import set_outcome, is_binary

def prsformer_report(cfg, root, trait, roster, development, test_y, preds, *, check_only=False):
    """Compare a completed single-trait PRSformer export on precisely the same TEST families."""
    from core2 import identified
    from core2 import file_record
    from output_layout import module_root

    folder = module_root(root, "prsformer")
    receipt_path = folder / "qc" / f"export-{trait}.json"
    def status(state, reason, **details):
        row = dict(trait=trait, status=state, detail=reason, **details)
        return {"prsformer_status": pd.DataFrame([row])}

    standard = folder / "main" / trait
    has_receipt = receipt_path.is_file()
    evidence = "export_receipt" if has_receipt else "validated_worker_outputs"
    try:
        if has_receipt:
            receipt = json.loads(receipt_path.read_text())
            if receipt["status"] != "predicted" or set(receipt["predictions"]) != {trait}:
                raise ValueError("Export receipt is incomplete or for a different task")
            raw_path = Path(receipt["source"]["path"])
            if stamp(raw_path) != receipt["source"]:
                raise ValueError("Raw predictions changed after export")
            exported = Path(receipt["predictions"][trait])
        else:
            # A historical completed worker may lack only its separate export receipt.
            # Both prediction files, the worker records and the original masked
            # preparation must still agree. No files are regenerated or overwritten.
            raw_path = standard / "test_predictions.tsv.gz"
            exported = standard / "prsformer.predictions.tsv.gz"
            if not raw_path.is_file() or not exported.is_file():
                missing=[str(f) for f in (raw_path,exported) if not f.is_file()]
                return status("no_completed_export", "Missing " + ", ".join(missing))

        # The worker evaluation binds the actual prepared cohort and output used for this checkpoint.
        run = raw_path.parent
        evaluation = json.loads((run / "evaluation.json").read_text())
        if file_record(raw_path) != evaluation["outputs_file_record"][raw_path.name]:
            raise ValueError("Raw predictions differ from the completed worker run")
        data_path = folder / "tmp" / trait / "data.tsv.gz"
        adapter = run / "adapter.json"
        if adapter.is_file():
            cmd = json.loads(adapter.read_text())["worker_command"]
            if "--data" not in cmd:
                raise ValueError("Missing cohort path in PRSformer worker command")
            data_path = Path(cmd[cmd.index("--data") + 1])
        else:
            # Predict-only exports can use a custom cache and have no training adapter in run/.
            from prsformer2 import trait_config, _options
            options = _options(trait_config(cfg, root, [trait]), "prepare")
            data_path = Path(options["cache_dir"]) / "data.tsv.gz"
        if file_record(data_path) != evaluation["inputs"]["data_file_record"]:
            raise ValueError("Prepared cohort differs from the actual worker inputs")
        prepared = json.loads((data_path.parent / "preparation.json").read_text())
        if evaluation.get("preparation_signature") and evaluation["preparation_signature"] != prepared.get("signature"):
            raise ValueError("Worker and preparation signatures differ")
        if prepared["traits"] != [trait] or prepared["covariates"] != list(cfg["benchmark"]["covariates"]):
            raise ValueError("Modeled task or covariate set differs")
        n_people, n_variants = map(int, prepared["shape"])
        small_run = bool(prepared["small_data_experiment"])
        if prepared["outputs"]["data"] != stamp(data_path):
            raise ValueError("Prepared cohort stamp changed")

        # An internal audit can run before the next BRICS cohort exists.
        # It cannot certify a match to that new cohort or produce TEST metrics.
        internal_only = roster is None
        if not check_only and (internal_only or development is None or test_y is None):
            raise ValueError("Formal scoring requires the BRICS cohort and labels")
        data = identified(read_table(data_path), "Prepared PRSformer input")
        if n_people != len(data) or n_variants < 1:
            raise ValueError("Invalid dimensions in preparation record")
        if internal_only:
            roster = data[["id","target","group","brics_role"]].rename(
                columns={"target":"ancestry","group":"group_id","brics_role":"role"})
        else:
            roster = identified(roster)
            if set(data.id) != set(roster.id):
                raise ValueError("Different participant roster")
            data = aligned(data, roster.id)
            for a, b in (("target", "ancestry"), ("group", "group_id"), ("brics_role", "role")):
                if not np.array_equal(data[a].astype(str), roster[b].astype(str)):
                    raise ValueError("Different " + b + " assignments")
        check_roles(roster)
        if roster.ancestry.isna().any() or roster.group_id.astype(str).str.strip().eq("").any():
            raise ValueError("Missing genetic reference group or family assignment")
        ids = roster.id
        test = roster.role.eq("test").to_numpy()
        cal = roster.role.eq("calibration").to_numpy()
        held = test | cal
        for field in cfg["benchmark"]["covariates"]:
            vals=data[field].to_numpy(float)
            if np.isinf(vals).any():
                raise ValueError("Infinite covariate values: " + field)
            if not internal_only and not np.allclose(vals, roster[field].to_numpy(float), rtol=1e-10, atol=1e-12, equal_nan=True):
                raise ValueError("Different covariate values: " + field)
        worker_split = roster.role.map({"train":"train", "tune":"validation", "calibration":"test", "test":"test"})
        if not np.array_equal(worker_split, data.split):
            raise ValueError("Different worker training/validation/held-out assignments")
        labels = data[trait].to_numpy(float)
        if not np.isnan(labels[held]).all() or np.isinf(labels).any():
            raise ValueError("Unmasked held-out outcomes or infinite labels")
        for role in ("train","tune"):
            observed = labels[roster.role.eq(role).to_numpy() & np.isfinite(labels)]
            if not len(observed) or (is_binary(trait) and not np.isin(observed,[0,1]).all()):
                raise ValueError("Invalid or empty " + role + " labels")
        if development is not None and not np.allclose(labels[~held], development[~held], equal_nan=True, rtol=1e-10, atol=1e-12):
            raise ValueError("Mismatched training or tuning labels")

        output = identified(read_table(exported, ["id", "prsformer.prediction"]))
        if set(output.id) != set(ids):
            raise ValueError("Mismatched export roster")
        values = aligned(output, ids)["prsformer.prediction"].to_numpy(float)
        if not np.isnan(values[~held]).all() or not np.isfinite(values[held]).all():
            raise ValueError("Incomplete or incorrectly masked held-out predictions")
        raw = identified(read_table(raw_path))
        if set(raw.id) != set(ids[held]) or not raw.trait.eq(trait).all() or not raw.split.eq("test").all() or raw.y.notna().any():
            raise ValueError("Invalid held-out worker records")
        raw = aligned(raw, ids[held])
        if "target" in raw and not np.array_equal(raw.target.astype(str), roster.loc[held,"ancestry"].astype(str)):
            raise ValueError("Worker reference groups differ")
        if not np.allclose(raw.prediction.to_numpy(float), values[held], rtol=1e-12, atol=1e-12):
            raise ValueError("Export no longer agrees with worker predictions")
        own_base = raw.baseline.to_numpy(float)
        if not np.isfinite(own_base).all():
            raise ValueError("Invalid PRSformer covariate-only predictions")
        if is_binary(trait) and (np.any((values[held] < 0) | (values[held] > 1)) or np.any((own_base < 0) | (own_base > 1))):
            raise ValueError("Invalid probabilities")
    except (OSError, EOFError, KeyError, ValueError, IndexError, TypeError, AttributeError) as exc:
        return status("incompatible_export", str(exc))

    if check_only:
        # Resolve symlinks before telling the operator the export can survive a clean run.
        required=[raw_path, exported, run/"evaluation.json", data_path, data_path.parent/"preparation.json"]
        if has_receipt:required.append(receipt_path)
        if adapter.is_file():required.append(adapter)
        for path in required:
            for name in ("main","jobs","logs","controls","locus_ablation","paper"):
                if path.resolve().is_relative_to((root.parent/name).resolve()):
                    return status("depends_on_old_output", "Preserve this PRSformer dependency before cleanup: "+str(path))
        if internal_only or development is None:
            return status("export_ok", f"PRSformer export internally verified. BRICS cohort match pending. PRSformer TEST n={int(test.sum())}",
                          evidence=evidence, variants=n_variants, small_data_experiment=small_run)
        return status("ready", f"Matched current roster, roles, families, covariates and masked labels. TEST n={int(test.sum())}",
                      evidence=evidence, variants=n_variants, small_data_experiment=small_run)
    refs = {n: preds[n][test] for n in (
        "covariate", "single.global", "single.regional", "single.stack",
        "csx.population", "disco", "block.stack", "universal.auto") if n in preds}
    refs["prsformer.covariate"] = own_base[test[held]]
    # The exported prediction already includes the TRAIN-only linear/logistic covariate baseline.
    perf, pairs, curves = evaluate_method(trait, "prsformer", test_y, values[test], values[cal],
        roster.loc[test].reset_index(drop=True), roster.loc[cal, "ancestry"].to_numpy(), refs, preds["covariate"][test], cfg)
    out = status("evaluated", "Matched TEST comparison of frozen single-trait predictions",
        evidence=evidence, test_roster=int(test.sum()),
        train_labeled=int(np.isfinite(labels[roster.role.eq("train")]).sum()),
        tune_labeled=int(np.isfinite(labels[roster.role.eq("tune")]).sum()), test_evaluable=int(np.isfinite(test_y).sum()),
        variants=n_variants, small_data_experiment=small_run,
        bootstrap=cfg["evaluation"]["bootstrap"])
    # Raw contrasts use the existing evaluated-method minus reference convention.
    # For the displayed summary, positive means the comparator exceeds PRSformer.
    metric = "AUROC" if is_binary(trait) else "predictive_R2"
    value = "auroc" if is_binary(trait) else "r2"
    primary = pairs.loc[pairs.metric.eq(metric)].copy()
    primary = primary.merge(perf[["trait","ancestry","n_evaluable","families",value]],
                              on=["trait","ancestry"],validate="many_to_one")
    primary["prsformer_value"] = primary[value]
    primary["comparator_value"] = primary[value] - primary.difference
    primary["comparator_minus_prsformer"] = -primary.difference
    primary["low"] = -primary.ci_high
    primary["high"] = -primary.ci_low
    primary["small_data_experiment"] = small_run
    primary = primary.rename(columns={"reference":"comparator"})[
        ["trait","ancestry","n_evaluable","families","metric","comparator","comparator_value",
         "prsformer_value","comparator_minus_prsformer","low","high","valid_draws","ci_status","small_data_experiment"]]
    out.update(prsformer_performance=perf, prsformer_contrasts=pairs, prsformer_curves=curves,
               prsformer_comparison=primary)
    return out


def collect(cfg,root,t):
    from benchmark2 import CalibratedModel
    from twin_support import evaluate
    home=root/t
    cdir=home/"cohort"
    d=read_table(cdir/"participants.tsv.gz");dev=aligned(read_table(cdir/f"{t}.development.tsv.gz"),d.id,allow_missing=True)
    test=d.role.eq("test");cal=d.role.eq("calibration");train=d.role.eq("train") & dev.y.notna()
    if dev.y[test].notna().any():raise ValueError("TEST outcomes in development")
    te=d.loc[test].reset_index(drop=True)
    yy=aligned(read_table(cdir/f"_private/{t}.test.tsv.gz"),te.id).y.to_numpy(float)
    if np.isinf(yy).any() or not np.isfinite(yy).any():raise ValueError("No usable TEST outcomes")
    binary=is_binary(t)
    if binary and not np.isin(yy[np.isfinite(yy)],[0,1]).all():raise ValueError("Invalid binary TEST outcomes")
    y=dev.y.to_numpy(float)
    covnames=cfg["benchmark"]["covariates"]
    sources={};meta={}
    def add(folder,names,rel="predictions.tsv.gz"):
        path=home/folder/rel
        for n in names:sources[n]=(folder,path,n+".prediction")
    single=cfg["discovery"].get("single",True)
    if single:
        add("single.stack",["single.genomewide","single.global","single.regional","single.ridge","single.stack"])
        add("abm",["abm.trim","abm.random","abm.match.raw","abm.match"])
    if cfg["discovery"]["multi"]:
        add("",["csx.population","covariate","csx.auto"],"baseline.predictions.tsv.gz")
        add("block.glmnet",["block.glmnet"])
        if cfg["disco_available"]:
            add(disco_home(root,t),["disco"])
            for n in ["block.stack","block.glmnet.disco","blocknet.disco","block.glmnet.constant"]:add(n,[n])
        for n in cfg.get("ready_optional",[]):
            add(n,[n]+(["universal.global."+n.split(".")[-1]] if n.startswith("universal.") else []))
    else:
        mdl=CalibratedModel(covnames,"binary" if binary else "continuous",1.).fit(d[train],y[train])
        meta["covariate_prediction"]=mdl.predict(d)
    preds={}
    for path in {p for _,p,_ in sources.values()}:
        names=[n for n in sources if sources[n][1]==path]
        a=read_scores(path,[sources[n][2] for n in names],d.id)
        for n in names:preds[n]=a[sources[n][2]].to_numpy(float)
    if not cfg["discovery"]["multi"]:preds["covariate"]=meta["covariate_prediction"]
    if binary and any(((v<0)|(v>1)).any() for v in preds.values()):raise ValueError("Invalid frozen probability")
    comparisons={"block.glmnet":["csx.population"],"csx.auto":["csx.population"],"single.stack":["single.genomewide","single.global","single.regional"],
        "single.regional":["single.global"],"universal.auto":["universal.global.auto","disco","csx.population"],
        "universal.fixed":["universal.global.fixed"],"block.stack":["csx.population","disco"],
        "block.glmnet.disco":["block.glmnet.constant","disco"],
        "abm.match":["single.regional","single.stack","abm.match.raw"],"abm.match.raw":["single.global"],
        "abm.trim":["single.regional","abm.random"]}
    perf=[];contrast=[];curves=[]
    for name,p in preds.items():
        refs={n:preds[n][test] for n in comparisons.get(name,[]) if n in preds}
        a,b,c=evaluate_method(t,name,yy,p[test],p[cal],te,d.ancestry[cal].to_numpy(),refs,preds["covariate"][test],cfg)
        perf.append(a);contrast.append(b);curves.append(c)
    def table(p):return pd.read_csv(home/p,sep="\t")
    base=dict(performance=pd.concat(perf,ignore_index=True),contrasts=pd.concat(contrast,ignore_index=True),
              curves=pd.concat(curves,ignore_index=True))
    if single:
        policies,errors,cuts=evaluate(cfg,root,t,home/"twins",sources)
        audit=json.loads((home/"twins/model.json").read_text())
        base.update(policies=policies,error=errors,cutoffs=cuts,atlas=table("single.blocks/atlas.tsv"),
            coverage=table("twins/coverage.tsv"),stack_weights=table("single.stack/stack_weights.tsv"),
            coefficients=table("single.stack/block_coefficients.tsv"),ridge=table("single.stack/ridge/block_coefficients.tsv"),
            sums=table("single.blocks/sum_check.tsv"),counts=table("single.blocks/region_counts.tsv"),
            match=pd.DataFrame([json.loads((home/"abm/match.json").read_text())]),
            geometry=pd.DataFrame([{key:audit[key] for key in ("radius","radius_k","cutoff","donor_n","retained_donors","blocks","active_blocks","excluded_fraction","signal_fraction")}]))
    if cfg["discovery"]["multi"]:
        base["meta_atlas" if single else "atlas"]=table("universal.prepare.auto/atlas.tsv")
        if cfg["disco_available"]:
            base["gate_coefficients"]=table("block.glmnet.constant/regional_coefficients.tsv")
            base["channel_slopes"]=table("block.glmnet.constant/channel_slopes.tsv")
            weights=json.loads((home/"block.stack/model.json").read_text())["weights"]
            base["multi_weights"]=pd.DataFrame(dict(component=list(weights),weight=list(weights.values())))
    base.update(prsformer_report(cfg, root, t, d, y, yy, preds))
    return base

def publish(cfg,root,t):
    from brics_driver import record,verified
    from weight_io import current_catalog
    home=root/t
    initial=record(root,t,"cohort")
    if not initial.is_file():
        raise FileNotFoundError(f"{t}: no BRICS cohort. Run ./brics.sh run --traits {t}.")
    frozen=json.loads(initial.read_text())["inputs"]["settings"]
    if frozen.get("weight_root"):
        active=current_catalog(frozen["weight_root"],t)
        if (active.resolve()!=Path(frozen["discovery"]["path"]).parent or
                stamp(active/"manifest.tsv")!=frozen["discovery"]["manifest_stamp"]):
            raise ValueError(f"{t}: the posterior release changed. Refit before generating the paper.")
    frozen.update(runtime=cfg["runtime"],evaluation=cfg["evaluation"])
    m=frozen["discovery"]["multi"]
    single=frozen["discovery"].get("single",True)
    need=["single.blocks","single.stack","twins","abm"] if single else []
    if m:
        need+=["csx","block.glmnet","universal.auto"]
    folder=root.parent/"paper"/t;folder.mkdir(parents=True,exist_ok=True)
    with ExitStack() as locks:
        visited=set()
        def verify(k):
            if k in visited:return
            path=record(root,t,k)
            locks.enter_context(file_lock(path.with_suffix(".lock"),exclusive=False))
            if not path.exists():raise ValueError(f"Missing {t}/{k}. Run the default analysis for this trait before paper.")
            doc=json.loads(path.read_text())
            for par in doc["inputs"]["parents"]:verify(Path(par["path"]).stem)
            if not verified(doc) or any(stamp(p["path"])!=p for p in doc["inputs"]["parents"]):
                raise ValueError(f"Stale fit {t}/{k}. Resume brics.sh run before paper.")
            visited.add(k)
        # Lock child first for reading; workers also take shared locks on parents.
        for k in need:verify(k)
        available=[]
        if m:
            from disco_input import checked_result
            disco=checked_result(root,t,frozen["discovery"])
            frozen["disco_available"]=disco.get("status")=="complete"
            if frozen["disco_available"]:
                for k in ("block.stack","block.glmnet.constant"):verify(k)
            for k in ("universal.auto","universal.fixed","block.lightgbm","blocknet.disco.global","direct.linear","direct.regional_ridge","direct.global_mlp","direct.blocknet"):
                if k=="blocknet.disco.global" and not frozen["disco_available"]:continue
                if record(root,t,k).is_file():
                    # An old sensitivity run should not invalidate the primary report.
                    try:verify(k)
                    except (FileNotFoundError,ValueError):continue
                    available.append(k)
        frozen["ready_optional"]=available
        kind=set_outcome(frozen,root,t)
        data=collect(frozen,root,t)
        state=data["prsformer_status"].iloc[0]
        print(f"[PRSformer] {t} {state.status} | {state.detail}",flush=True)
        meta=dict(trait=t,outcome=kind,single_source=frozen["discovery"]["path"],
            single_source_type=frozen["discovery"]["kind"],discovery_population=frozen["discovery"].get("population_label",frozen["discovery"]["population"]),
            multi=m,single=single,discovery_panels=",".join(frozen["discovery"].get("labels",{}).values()),
            disco_status=disco.get("status") if m else "not applicable",disco_reason=disco.get("reason") if m else "",
            missing_channels=", ".join(frozen["discovery"]["missing"]),
            validation=frozen["cohort"]["validation_status"],bootstrap=frozen["evaluation"]["bootstrap"])
        with TemporaryDirectory(dir=folder) as tmp:
            draw(Path(tmp),meta,data)
            atomic_table(data["prsformer_status"],Path(tmp)/"prsformer_status.tsv")
            cols=["trait","ancestry","n_evaluable","families","metric","comparator","comparator_value",
                  "prsformer_value","comparator_minus_prsformer","low","high","valid_draws","ci_status","small_data_experiment"]
            atomic_table(data.get("prsformer_comparison",pd.DataFrame(columns=cols)),Path(tmp)/"prsformer_comparison.tsv")
            for key in ("performance","contrasts"):
                frame=data[key]
                if "prsformer_"+key in data:
                    frame=pd.concat([frame,data["prsformer_"+key]],ignore_index=True)
                atomic_table(frame.assign(discovery_panels=meta["discovery_panels"]),Path(tmp)/(key+".tsv"))
            files=sorted(Path(tmp).iterdir())
            # Publish the index last. Retire only obsolete pairs from a previous managed report.
            manifest=folder/"index.tsv"
            prior=set()
            if manifest.is_file():
                prior=set(pd.read_csv(manifest,sep="\t").figure)
            manifest.unlink(missing_ok=True)
            for key in prior-{p.stem for p in files if p.suffix==".png"}:
                if re.fullmatch(r"Fig(?:[1-5]|s[1-3])",key):
                    for ext in (".png",".out.xlsx"):(folder/(key+ext)).unlink(missing_ok=True)
            for p in files:os.replace(p,folder/p.name)
            atomic_table(pd.DataFrame([dict(figure=p.stem,png=p.name,workbook=p.stem+".out.xlsx") for p in files if p.suffix==".png"]),manifest)
        return meta


def check_exports(base, cfg, traits):
    """Check frozen PRSformer files, optionally against an existing BRICS cohort."""
    base=Path(base).expanduser().resolve()
    root=base/"main"
    print(f"[PRSformer] analysis_root={base}",flush=True)
    if not base.is_dir() or not (base/"4.prsformer").is_dir():
        print(f"[PRSformer] missing_root | Cannot find {base/'4.prsformer'}. Check --analysis-root.",flush=True)
        return 1
    failed=False
    for trait in traits:
        try:
            c=root/trait/"cohort"
            participants=c/"participants.tsv.gz"
            labels=c/f"{trait}.development.tsv.gz"
            d=dev=None
            missing=[]
            if participants.is_file():
                d=read_table(participants)
                if labels.is_file():
                    dev=aligned(read_table(labels),d.id,allow_missing=True).y.to_numpy(float)
                    if np.isfinite(dev[d.role.eq("test")]).any() or np.isinf(dev).any():
                        raise ValueError("Invalid development labels")
                else:
                    missing.append(str(labels))
            else:
                missing.append(str(participants))
            os.environ["BRICS_ACTIVE_TRAIT"]=trait
            os.environ["BRICS_OUTCOME_TYPE"]=cfg.get("outcome_types",{}).get(trait,"binary" if trait=="t2dm" else "auto")
            state=prsformer_report(cfg,root,trait,d,dev,None,{},check_only=True)["prsformer_status"].iloc[0]
            context=(" | Missing BRICS input: "+", ".join(missing)) if missing else ""
            print(f"[PRSformer] {trait} | {state.status} | {state.detail}{context}", flush=True)
            failed |= state.status not in ("ready","export_ok")
        except (OSError,EOFError,KeyError,ValueError,TypeError,AttributeError) as exc:
            print(f"[PRSformer] {trait} | check_failed | {exc}", flush=True)
            failed=True
    return int(failed)


if __name__=="__main__":
    import argparse
    from core2 import load_config
    from core2 import valid_trait
    cli=argparse.ArgumentParser(description="Read-only PRSformer export check, with optional comparison to the current BRICS cohort.")
    cli.add_argument("action",choices=["check-prsformer"])
    cli.add_argument("--analysis-root",type=Path)
    cli.add_argument("--config",type=Path,default=Path(__file__).resolve().parents[1]/"config/brics.yml")
    cli.add_argument("--traits")
    cli.add_argument("--dir-gwas","--gwas-dir","--dir-weights",dest="gwas_dir")
    args=cli.parse_args()
    cfg=load_config(args.config)
    if args.traits:
        traits=[x.strip() for x in args.traits.split(",")]
    elif cfg.get("trait_selection")=="discover":
        from single_gwas import discover_traits
        from weight_io import weight_root
        directory=weight_root(cfg,args.gwas_dir)
        traits=discover_traits(directory) if directory.is_dir() else []
        if not traits:
            folder=Path(args.analysis_root or cfg["analysis_root"])/"4.prsformer"/"main"
            traits=sorted(p.name for p in folder.glob("*") if p.is_dir()) or cfg["traits"]
    else:traits=cfg["traits"]
    if not traits or not all(valid_trait(t) for t in traits):cli.error("Invalid trait list")
    raise SystemExit(check_exports(args.analysis_root or cfg["analysis_root"],cfg,traits))
