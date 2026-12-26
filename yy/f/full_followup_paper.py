"""Generate the full-follow-up figures from aggregate YY outputs, without reading patient rows."""
import argparse
import json
import os
from pathlib import Path
import shutil
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import pandas as pd

from file_lock import file_lock
from full_followup import scope


LABELS={"met":"Metabolomics","bb":"Blood biochemistry","bc":"Blood counts","bbc":"Blood biochemistry + counts",
        "met_bbc":"Metabolomics + BBC","prot":"Proteomics","urine":"Urine measures"}


def ticks(bounds,key):
    select=bounds[bounds.clock==key].sort_values("band")
    return [f"≤{r.max_day/365.25:.1f}" if i==0 and pd.notna(r.max_day) else
            (f">{(r.min_day-1)/365.25:.1f}" if pd.isna(r.max_day) else f"{(r.min_day-1)/365.25:.1f}–{r.max_day/365.25:.1f}")
            for i,r in enumerate(select.itertuples())]


def draw(tables,folder,trait):
    counts=tables["counts"];bounds=tables["cutpoints"];date=tables["annual_dates"];auc=tables["history_auc"]
    fig,axes=plt.subplots(2,2,figsize=(12,8.8),layout="constrained")
    ax=axes[0,0]
    for (key,z),color in zip(date.groupby("series",sort=False),["#5d718a","#006d73","#ce6427","#aa4165"]):
        ax.plot(z.signed_year,z.percent,color=color,label=key,lw=1.8)
    ax.axvline(0,color="#3d454a",lw=.7)
    ax.set(xlabel="Years before / after baseline",ylabel="Participants in each year (% of series)")
    ax.legend(fontsize=7,frameon=False);ax.set_title("a   Distribution of recorded dates",loc="left")
    ax=axes[0,1];grid=tables["date_grid"]
    sy=ticks(bounds,"REF_before");sx=ticks(bounds,"hospital_after")
    vals=np.zeros((len(sy),len(sx)),int)
    for r in grid.itertuples():vals[r.history_band-1,r.hospital_band-1]=r.N
    ax.imshow(vals,cmap="BuGn",aspect="auto",vmin=0)
    for i,j in np.ndindex(vals.shape):
        ax.text(j,i,f"{vals[i,j]:,}",ha="center",va="center",color="white" if vals[i,j]>.63*vals.max() else "#113747",fontsize=9)
    ax.set(xticks=range(len(sx)),xticklabels=sx,yticks=range(len(sy)),yticklabels=sy,
           xlabel="Years from baseline to first hospital record",ylabel="Years from prior REF to baseline")
    ax.set_title("b   Participants with a prior REF record",loc="left")
    ax=axes[1,0];overall=auc[(auc.hospital_band==0)&(auc.history_band==0)]
    names=[k for k in LABELS if k in overall.panel.unique()]
    for i,name in enumerate(names):
        for adjust,offset,marker,color in [(False,-.13,"o","#126c70"),(True,.13,"D","#ae572b")]:
            cell=overall[(overall.panel==name)&(overall.within_treatment==adjust)]
            if len(cell) and np.isfinite(cell.auc.iloc[0]):
                r=cell.iloc[0];ax.plot([r.lower,r.upper],[i+offset]*2,c=color);ax.scatter(r.auc,i+offset,c=color,marker=marker,s=22)
    ax.axvline(.5,color="#8b9295",ls="--",lw=.8)
    ax.set(yticks=range(len(names)),yticklabels=[LABELS[n] for n in names],xlabel="Held-out history AUC (95% family-bootstrap interval)")
    ax.invert_yaxis();ax.set_title("c   Discrimination over all follow-up",loc="left")
    for marker,c,label in [("o","#126c70","Overall"),("D","#ae572b","Within treatment")]:ax.scatter([],[],c=c,marker=marker,label=label,s=23)
    ax.legend(frameon=False,fontsize=8)
    ax=axes[1,1];pref=next((k for k in ("met_bbc","met","bbc","prot") if k in names),None)
    if pref:
        sub=auc[(auc.panel==pref)&(auc.history_band==0)&(auc.hospital_band>0)]
        for adj,col,mark,label in [(False,"#126c70","o","Overall"),(True,"#ae572b","D","Within treatment")]:
            z=sub[sub.within_treatment==adj].sort_values("hospital_band");t=z.hospital_band.to_numpy()-1
            ax.plot(t,z.auc,color=col,marker=mark,label=label);ax.vlines(t,z.lower,z.upper,color=col)
        ax.legend(frameon=False,fontsize=8)
    ax.axhline(.5,ls="--",color="#8b9295",lw=.8)
    ax.set(xticks=range(len(sx)),xticklabels=sx,xlabel="Years to first hospital record",ylabel="History AUC")
    ax.set_title("d   "+(LABELS[pref] if pref else "Available scores")+" by hospital time",loc="left")
    fig.suptitle(trait+"   |   Baseline blood profiles and recorded disease history",fontsize=15,weight="bold")
    for ax in axes.flat:
        ax.spines[["top","right"]].set_visible(False)
    fig.savefig(folder/"Followup.pdf");fig.savefig(folder/"Followup.png",dpi=300);plt.close(fig)
    markers=tables["markers"]
    with PdfPages(folder/"Markers.pdf") as pdf:
        if markers.empty:
            fig,ax=plt.subplots(figsize=(7,3));ax.axis("off");ax.text(.03,.6,"No estimable marker contrasts for this cohort.");pdf.savefig(fig);plt.close(fig)
        for block,z in markers.groupby("block",sort=False):
            sel=z[z.history_band==0].sort_values("beta_SD",key=abs,ascending=False).field.head(18)
            if sel.empty:continue
            y=z[z.history_band>0].pivot(index="field",columns="history_band",values="beta_SD").reindex(index=sel,columns=range(1,len(sy)+1))
            q=z[z.history_band>0].pivot(index="field",columns="history_band",values="q_BH").reindex_like(y)
            finite=np.abs(y.to_numpy());v=max(.1,np.nanmax(finite)) if np.isfinite(finite).any() else .1
            fig,ax=plt.subplots(figsize=(8,max(4,len(y)*.32+2.4)),layout="constrained")
            im=ax.imshow(y,cmap="RdBu_r",vmin=-v,vmax=v,aspect="auto")
            ax.set(yticks=range(len(y)),yticklabels=y.index,xticks=range(len(sy)),xticklabels=sy,xlabel="Years from recorded prior disease to baseline")
            for i,j in zip(*np.where(q.to_numpy()<.05)):
                ax.text(j,i,"•",ha="center",va="center",color="white" if abs(y.iloc[i,j])>.6*v else "#1c2531")
            ax.set_title(trait+"  |  "+LABELS.get(block,block),loc="left",weight="bold");fig.colorbar(im,ax=ax,label="Standardized difference (SD)")
            fig.supxlabel("Ranks use pooled absolute differences. Points mark BH q <0.05. Columns contain different people.",fontsize=8)
            pdf.savefig(fig);plt.close(fig)
    total=counts.iloc[0]
    text=(f"{trait} had {total.N:,} first post-baseline hospital records. A strictly earlier REF was present in "
          f"{total.prior:,}. Of these, {total.prior_first_year:,} were first hospitalized on days 1–365 and "
          f"{total.prior_after_first_year:,} on day 366 or later.\n\n"
          "All follow-up is the primary comparison. Quantile bands are estimated separately for the two clocks in training "
          "families. The date grid includes all cases with prior REF. Molecular comparisons and marker profiles use held-out families. "
          "Missing or unclassified histories, unavailable assays and insufficient model support are enumerated in Followup.xlsx. "
          "BBC comprises blood biochemistry and counts. Urine measurements are reported separately. "
          "Marker effects are standardized across hospital-time, five-year age, sex and known lipid-treatment strata, using the prior cases’ weights "
          "on strata with overlap. Multiple testing uses BH within assay block across features and history intervals. "
          "A single baseline measurement supports comparisons between people at different durations of recorded history.\n")
    (folder/"Results.md").write_text(text)


def read_fit(base,layers):
    key=scope(layers);src=base/"main/full_followup"/(key+".xlsx")
    if not src.exists():raise FileNotFoundError(f"Run yy.sh run --Y {base.name} --biom {','.join(layers)} to produce {src}")
    tabs=pd.read_excel(src,sheet_name=None);r=tabs["provenance"].iloc[0]
    if r.trait!=base.name or r.scope!=key:raise ValueError(f"Unexpected source in {src}")
    manifest=base/"aod/qc/dx_manifest.json"
    if manifest.is_file() and json.loads(manifest.read_text())["endpoint_sha256"]!=r.snapshot_sha256:
        raise ValueError(f"Changed phenotype dates since fitting {base.name}. Rerun yy.sh.")
    return src,tabs



def joint_history_heatmap(tables,folder):
    data=tables["history_auc"]
    panel=next((name for name in ("met_bbc","met","bbc") if name in set(data.panel)),None)
    if panel is None:return
    cells=data[(data.panel==panel)&(data.hospital_band>0)&(data.history_band>0)]
    bounds=tables["cutpoints"];x=ticks(bounds,"hospital_after");y=ticks(bounds,"REF_before")
    fig,axes=plt.subplots(1,2,figsize=(10,max(3.6,.4*len(y)+2)),layout="constrained")
    for ax,adj,caption in zip(axes,[False,True],["Overall","Within lipid-treatment strata"]):
        z=cells[cells.within_treatment==adj]
        v=z.pivot(index="history_band",columns="hospital_band",values="auc").reindex(index=range(1,len(y)+1),columns=range(1,len(x)+1))
        im=ax.imshow(v,cmap="viridis",vmin=0,vmax=1,aspect="auto")
        for i,j in np.ndindex(v.shape):
            val=v.iat[i,j];ax.text(j,i,f"{val:.2f}" if np.isfinite(val) else "—",ha="center",va="center",color="white" if np.isfinite(val) and val<.65 else "#243444")
        ax.set(xticks=range(len(x)),xticklabels=x,yticks=range(len(y)),yticklabels=y,xlabel="Years to first hospital record",ylabel="Years since prior REF",title=caption)
    fig.colorbar(im,ax=axes,label="Held-out history AUC");fig.suptitle(LABELS[panel]+" in both time dimensions",weight="bold")
    fig.savefig(folder/"FigS21.pdf");plt.close(fig)


def write_candidates(base,layers,tables,folder):
    import csv
    fixed=base/"main/full_followup"/(scope(layers)+"_fixed")
    names=[("FigS17","Followup.pdf","All follow-up, empirical dates and discrimination","Followup.xlsx"),
           ("FigS18","Markers.pdf","Metabolites, biochemistry and counts across empirical history durations","Followup.xlsx")]
    if fixed.is_dir() and not (fixed/"fixed_status.txt").exists():
        for n,file,title in [("FigS19","CAD_history_duration.pdf","Earlier CAD duration and treatment analysis"),("FigS20","CAD_marker_history.pdf","Earlier fixed-duration marker profiles")]:
            if (fixed/file).exists():
                shutil.copyfile(fixed/file,folder/(n+".pdf"));names.append((n,n+".pdf",title,"CAD_history_duration.xlsx"))
        if (fixed/"CAD_history_duration.xlsx").is_file():shutil.copyfile(fixed/"CAD_history_duration.xlsx",folder/"CAD_history_duration.xlsx")
    elif (fixed/"fixed_status.txt").exists():shutil.copyfile(fixed/"fixed_status.txt",folder/"fixed_status.txt")
    joint_history_heatmap(tables,folder)
    if (folder/"FigS21.pdf").exists():names.append(("FigS21","FigS21.pdf","History AUC in each empirical two-time cell","Followup.xlsx"))
    for number,file,title,book in names:
        if number+".pdf"!=file:os.link(folder/file,folder/(number+".pdf"))
    with (folder/"Figure_index.tsv").open("w",newline="") as out:
        w=csv.writer(out,delimiter="\t");w.writerow(["figure","file","analysis","source_workbook"])
        w.writerows([(n,n+".pdf",title,book) for n,file,title,book in names])


def cross_figure(frames,folder):
    rows=pd.concat(frames,ignore_index=True)
    if rows.empty or "reference" not in rows:return
    order=rows.outcome.unique().tolist()
    fig,ax=plt.subplots(figsize=(8,4.8),layout="constrained")
    for ref,offset,label,col in [("met_common",-.1,"Added BBC to metabolites","#147574"),("bbc_common",.1,"Added metabolites to BBC","#b45d31")]:
        z=rows[rows.reference==ref]
        ys=np.array([order.index(v) for v in z.outcome])+offset
        ax.hlines(ys,z.lower,z.upper,color=col);ax.scatter(z.difference,ys,c=col,label=label)
    ax.axvline(0,color="grey",ls="--",lw=1);ax.set_yticks(range(len(order)),order);ax.invert_yaxis()
    ax.set(xlabel="Paired change in held-out AUC (95% family-bootstrap interval)",title="Incremental discrimination on common participants")
    ax.legend(frameon=False);fig.savefig(folder/"FigS22.pdf");plt.close(fig)


def copy_supplements(focus_dir,dest,detailed=None):
    from shutil import copyfile
    dest.mkdir(parents=True,exist_ok=True)
    for src in [*(focus_dir/"CAD").glob("FigS*.pdf"),*focus_dir.glob("FigS*.pdf")]:
        copyfile(src,dest/src.name)
    for src in [focus_dir/"CAD/Followup.xlsx",focus_dir/"CAD/CAD_history_duration.xlsx",focus_dir/"Six_outcomes_full_followup.xlsx"]:
        if src.exists():copyfile(src,dest/src.name)
    rows=pd.read_csv(focus_dir/"CAD/Figure_index.tsv",sep="\t")
    if (dest/"FigS22.pdf").exists():rows.loc[len(rows)]=["FigS22","FigS22.pdf","Six-outcome paired incremental AUC","Six_outcomes_full_followup.xlsx"]
    old=[]
    for f in sorted(dest.glob("Fig*.pdf")):
        if f.name not in rows.file.values:old.append(dict(figure=f.stem,file=f.name,analysis="Existing submission figure",source_workbook="Figure_source_data.xlsx"))
    if detailed is not None:
        for f in sorted(Path(detailed).glob("Figs*.pdf")):
            old.append(dict(figure=f.stem,file="../"+f.name,analysis="Existing detailed supplementary analysis",source_workbook="../"+f.stem+".out.xlsx"))
    pd.concat([pd.DataFrame(old),rows],ignore_index=True).to_csv(dest/"Figure_index.tsv",sep="\t",index=False)


def publish_one(base,layers,dest):
    dest.parent.mkdir(parents=True,exist_ok=True)
    with file_lock(base/"qc/c1_timing_twins/study.lock"),tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        folder=Path(tmp)/"stage";folder.mkdir()
        source,tables=read_fit(base,layers);shutil.copyfile(source,folder/"Followup.xlsx")
        if "bbc" in layers:
            twins={}
            for view in ["bbc"]+(["met_bbc"] if "met" in layers else []):
                book=base/"main/c1_timing_twins"/(view+".xlsx")
                if not book.exists():continue
                with pd.ExcelFile(book) as xls:
                    native=xls.parse("provenance").iloc[0];prior=tables["provenance"].iloc[0]
                    if native.snapshot_sha256!=prior.snapshot_sha256 or native.roster_sha256!=prior.roster_sha256:
                        raise ValueError("BBC twin fit and full follow-up refer to different source data")
                    for sheet in ("study_status","twin_geometry","twin_counts","fit_test","density_gradient","density_contrast","policy_value"):
                        if sheet in xls.sheet_names:twins.setdefault(sheet,[]).append(xls.parse(sheet).assign(panel=view))
            if twins:
                with pd.ExcelWriter(folder/"BBC_twins.xlsx",engine="openpyxl") as writer:
                    for key,frames in twins.items():pd.concat(frames,ignore_index=True).to_excel(writer,sheet_name=key,index=False)
        draw(tables,folder,base.name)
        write_candidates(base,layers,tables,folder)
        backup=Path(tmp)/"previous"
        if dest.exists():os.replace(dest,backup)
        try:os.replace(folder,dest)
        except BaseException:
            if backup.exists():os.replace(backup,dest)
            raise
    return tables


def publish_each(base,layers,rbin,bootstrap):
    import subprocess,sys
    here=Path(__file__).resolve().parent
    paper=base.parent/"paper"/base.name
    legacy=[k for k in ("prot","met") if k in layers]
    if len(legacy)==2:
        subprocess.run([sys.executable,str(here/"ehj_tables.py"),"--trait-dir",str(base),"--r-bin",rbin,
                        "--bootstrap",str(bootstrap),"--output-dir",str(paper)],check=True)
    elif legacy:
        subprocess.run([sys.executable,str(here/"manuscript_figures.py"),"--trait-dir",str(base),
                        "--biom",legacy[0],"--output-root",str(base.parent)],check=True)
    # ehj_tables publishes its own files first, then add the all-follow-up report.
    if "bbc" not in layers and not (base/"main/full_followup"/(scope(layers)+".xlsx")).exists():
        print("Rendered the archived assay report. Rerun yy.sh for the full-follow-up extension.",flush=True)
        return
    publish_one(base,layers,paper/"full_followup"/scope(layers))



def publish_cross(root,layers,stage):
    from workflow_definition import TRAITS
    names=TRAITS.split(",");stage.mkdir(parents=True,exist_ok=True);allrows={};cad=None
    for t in names:
        base=root/t
        if t=="cvd_cad":
            tables=publish_one(base,layers,stage/"CAD");cad=tables
        else:
            with file_lock(base/"qc/c1_timing_twins/study.lock"):
                _,tables=read_fit(base,layers)
        for k in ("counts","time_quantiles","cutpoints","date_grid","coverage","history_auc","paired_auc","models","provenance"):
            allrows.setdefault(k,[]).append(tables[k].assign(outcome=t))
    if len({v.roster_sha256.iloc[0] for v in allrows["provenance"]})!=1:raise ValueError("Family roster differs across outcomes")
    with pd.ExcelWriter(stage/"Six_outcomes_full_followup.xlsx",engine="openpyxl") as w:
        for k,ls in allrows.items():pd.concat(ls,ignore_index=True).to_excel(w,sheet_name=k,index=False,freeze_panes=(1,1))
    cross_figure(allrows["paired_auc"],stage)
    return cad


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trait-dir",type=Path,required=True);parser.add_argument("--layers",required=True)
    parser.add_argument("--r-bin",required=True);parser.add_argument("--bootstrap",type=int,required=True)
    args=parser.parse_args()
    publish_each(args.trait_dir.resolve(),args.layers.split(","),args.r_bin,args.bootstrap)
