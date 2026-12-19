"""Five main and three supplementary figures; each workbook contains its plotted data."""
import numpy as np
import pandas as pd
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
       "csx.population":"PRS-CSx","disco":"DiscoDivas","block.stack":"Four-channel stack",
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
    title="Independent single-GWAS block prediction" if key=="Fig2" else "Four-ancestry prediction"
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
    performance_figure(folder,"Fig2",meta,d,["single.genomewide","single.global","single.regional","single.ridge","single.stack"],
                       "single.stack",["single.global","single.genomewide"],meta.get("single_unavailable"))
    multi=meta.get("multi_meta",meta);md=d.get("multi_data",d)
    performance_figure(folder,"Fig3",multi,md,["csx.population","disco","block.stack"],"block.stack",["csx.population","disco"],
                       None if meta["multi"] else "Four-panel comparison requires joint PRS-CSx weights. Missing from this weight catalog: "+meta["missing_channels"])
    twin_figures(folder,meta,d);supplement(folder,meta,d)

