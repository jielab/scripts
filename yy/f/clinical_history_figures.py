"""Draw the CAD manuscript panels from the published aggregate workbooks."""
import argparse
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd

INK = "#183546"
TEAL = "#007c78"
AMBER = "#aa5127"
PALE = "#e6ecee"
HEAT = LinearSegmentedColormap.from_list("history", ["#f4f5ed","#b6d8c7","#5baf9e","#116a69","#164853"])
DIVERGE = LinearSegmentedColormap.from_list("analyte", ["#1f6688","#a8d1df","#f5f2ea","#ebbb92","#b65332"])
MARKERS = {
    "IDL_PL":"IDL phospholipids", "Remnant_C":"Remnant cholesterol", "ApoB":"Apolipoprotein B (NMR)",
    "Gln":"Glutamine","Phe":"Phenylalanine","Tyr":"Tyrosine","Total_BCAA":"Branched-chain amino acids",
    "bb_TC":"Total cholesterol","bb_HDL":"HDL cholesterol","bb_LDL":"LDL cholesterol","bb_APOA":"Apolipoprotein A",
    "bb_IGF1":"IGF-1","bb_HBA1C":"Glycated hemoglobin","bc_IRF":"Immature reticulocyte fraction",
}
MODEL_NAMES = {"met":"NMR", "bb":"Chemistry","bc":"Blood counts","bb+bc":"Routine blood","met+bb+bc":"Combined"}

def sheet(book, name):
    return pd.read_excel(book, sheet_name=name)

def save(fig, folder, name):
    for fmt in ("pdf","png"):
        fig.savefig(folder/(name+"."+fmt),dpi=300,facecolor="white",bbox_inches="tight",pad_inches=.13)
    plt.close(fig)

def title(ax, label, text):
    ax.set_title(label+"   "+text,loc="left",fontweight="bold",color=INK,pad=11,fontsize=11)

def intervals(ax, x, lo, hi, y, color, marker="o", label=None):
    ax.hlines(y,lo,hi,color=color,lw=1.6)
    ax.scatter(x,y,s=30,marker=marker,c=color,edgecolors="white",linewidths=.45,zorder=3,label=label)

def format_auc(ax):
    ax.axvline(.5,color="#839398",ls=":",lw=1)
    ax.set_xlabel("History classification AUC")
    ax.grid(axis="x",color=PALE,linewidth=.65)
    ax.set_axisbelow(True)

def year_labels(bounds, clock):
    rows=bounds[bounds.clock.eq(clock)].sort_values("band")
    out=[]
    for r in rows.itertuples():
        low=(r.min_day-1)/365.25
        out.append(f">{low:.1f}" if pd.isna(r.max_day) else f"{low:.1f}–{r.max_day/365.25:.1f}")
    return out

def timing(fixed, empirical, folder):
    counts=sheet(fixed,"All cases").iloc[:-1]
    hist=sheet(empirical,"history_auc")
    dates=sheet(empirical,"cutpoints")
    grid=hist.query("panel=='met_bbc' and hospital_band>0 and history_band>0 and not within_treatment")
    fig,axes=plt.subplots(2,2,figsize=(10,7.6),layout="constrained")
    ax=axes[0,0]
    z=counts.iloc[:,5:].to_numpy().T
    ax.imshow(z,cmap=HEAT,vmin=0,aspect="auto")
    for (i,j),v in np.ndenumerate(z):
        ax.text(j,i,f"{int(v):,}",ha="center",va="center",weight="bold",color="white" if v>z.max()*.52 else INK)
    ax.set_xticks(range(len(counts)),counts.post.str.replace(" y",""));ax.set_yticks(range(z.shape[0]),counts.columns[5:].str.replace(" y",""))
    ax.set_ylabel("Prior record to baseline (years)");ax.set_xlabel("Baseline to first hospital CAD (years)")
    title(ax,"a","Hospital cases with documented prior CAD")
    ax=axes[0,1]
    bands=list(range(1,len(year_labels(dates,"REF_before"))+1));after=list(range(1,len(year_labels(dates,"hospital_after"))+1))
    values=grid.pivot(index="history_band",columns="hospital_band",values="auc").reindex(index=bands,columns=after)
    n=grid.pivot(index="history_band",columns="hospital_band",values="positive").reindex_like(values)
    ax.imshow(values,cmap=HEAT,vmin=.55,vmax=.9,aspect="auto")
    for (i,j),v in np.ndenumerate(values.to_numpy()):
        lab="—" if not np.isfinite(v) else f"{v:.2f}\n(n={n.iloc[i,j]:.0f})"
        ax.text(j,i,lab,ha="center",va="center",fontsize=9,color="white" if v>.75 else INK)
    ax.set_xticks(range(len(after)),year_labels(dates,"hospital_after"));ax.set_yticks(range(len(bands)),year_labels(dates,"REF_before"))
    ax.set_xlabel("Baseline to first hospital CAD (years)");ax.set_ylabel("Prior record to baseline (years)")
    title(ax,"b","Combined-panel AUC in held-out families")
    ax=axes[1,0];auc=sheet(fixed,"Remote history AUC")
    for adjusted,offset,c,m,lab in [(False,-.11,TEAL,"o","Overall"),(True,.11,AMBER,"D","Within treatment")]:
        v=auc[auc.contrast.str.contains("prior ≥5 y",regex=False)&auc.lipid_treatment_stratified.eq(adjusted)]
        intervals(ax,v.auc,v.lower,v.upper,np.arange(len(v))+offset,c,m,lab)
    ax.set_yticks(range(len(counts)),counts.post);ax.invert_yaxis();ax.set_xlim(.43,.9);format_auc(ax)
    ax.set_ylabel("Baseline to first hospital CAD");ax.legend(loc="lower right",bbox_to_anchor=(1,-.37),ncol=2)
    title(ax,"c","Remote history by time to hospitalization")
    ax=axes[1,1];c=sheet(fixed,"Combined panels")
    intervals(ax,c.auc,c.lower,c.upper,np.arange(len(c))-.11,TEAL)
    intervals(ax,c.within_treatment_AUC,c.within_treatment_lower,c.within_treatment_upper,np.arange(len(c))+.11,AMBER,"D")
    ax.set_yticks(range(len(c)),c.model.map(MODEL_NAMES));ax.invert_yaxis();ax.set_xlim(.43,.9);format_auc(ax)
    title(ax,"d","Five models in the same remote-history test set")
    save(fig,folder,"Fig2")

def molecules(fixed, empirical, folder):
    hist=sheet(empirical,"markers")
    order=[key for key in MARKERS if key in set(hist.field)]
    fig,axes=plt.subplots(1,2,figsize=(10,5.7),layout="constrained",width_ratios=[1.35,1])
    ax=axes[0]
    sel=hist[hist.field.isin(order)&hist.history_band.gt(0)]
    vals=sel.pivot(index="field",columns="history_band",values="beta_SD").reindex(order)
    qs=sel.pivot(index="field",columns="history_band",values="q_BH").reindex_like(vals)
    ax.imshow(vals,cmap=DIVERGE,aspect="auto",vmin=-.37,vmax=.37)
    for (i,j),v in np.ndenumerate(vals.to_numpy()):
        ax.text(j,i,"—" if not np.isfinite(v) else f"{v:+.2f}"+("*" if qs.iloc[i,j]<.05 else ""),
                va="center",ha="center",fontsize=8,color="white" if abs(v)>.285 else INK)
    ax.set_yticks(range(len(order)),[MARKERS[k] for k in order])
    ax.set_xticks(range(len(vals.columns)),year_labels(sheet(empirical,"cutpoints"),"REF_before"))
    ax.set_xlabel("Prior record to blood draw (years)");title(ax,"a","History contrasts in four duration groups")
    ax=axes[1];markers=sheet(fixed,"Individual markers")
    keys=["met/IDL_PL","met/Remnant_C","bb_TC","bb_HDL","bb_HBA1C","met/Gln","met/Phe","bc_IRF"]
    names=[k for k in keys if k in set(markers.marker)]
    for flag,off,col,mark,lab in [(False,-.13,TEAL,"o","Base adjustment"),(True,.13,AMBER,"D","+ lipid treatment")]:
        z=markers.query("post=='≥5 y' and history=='≥5 y' and lipid_treatment_adjusted==@flag").set_index("marker").reindex(names)
        intervals(ax,z.beta_SD,z.lower,z.upper,np.arange(len(z))+off,col,mark,lab)
    ax.set_yticks(range(len(names)),[MARKERS[k.removeprefix("met/")] for k in names],fontsize=8)
    ax.invert_yaxis();ax.axvline(0,color="#899ba0",ls=":");ax.grid(axis="x",color=PALE);ax.set_axisbelow(True)
    ax.set_xlabel("Prior minus no-prior group (SD)");ax.legend(loc="lower center",bbox_to_anchor=(.5,-.23),ncol=2,fontsize=8)
    title(ax,"b","Both record intervals ≥5 years")
    save(fig,folder,"Fig3")

def summary_figure(fixed, empirical, folder):
    counts=sheet(fixed,"All cases").set_index("post");r=counts.loc["All"];after=r.REF_prior-counts.iloc[0].REF_prior
    c=sheet(fixed,"Combined panels").set_index("model")
    fig=plt.figure(figsize=(18/2.54,11/2.54))
    ax=fig.add_axes([0,0,1,1]);ax.set_axis_off()
    fig.text(.045,.925,"Recognizing coronary history before a first hospital diagnosis",color=INK,size=12.5,weight="bold")
    fig.text(.045,.85,f"{int(r.hospital_cases):,} first post-baseline hospital cases; {int(r.REF_prior):,} had pre-baseline records.",size=10,color=INK)
    fig.text(.045,.79,f"{int(after):,} of those with prior records first appeared in hospital data after year one.",size=9.5,color=INK)
    ax.plot([.155,.5,.84],[.60]*3,transform=ax.transAxes,color="#91b7b6",lw=3)
    for x,l,sub in [(.155,"Prior CAD record","≥5 years before"),(.5,"Blood draw","baseline"),(.84,"First hospital CAD code","≥5 years after")]:
        ax.scatter(x,.60,transform=ax.transAxes,c=TEAL if x!=.5 else AMBER,s=80,zorder=3)
        ax.text(x,.665,l,ha="center",transform=ax.transAxes,fontsize=9.5,weight="bold",color=INK)
        ax.text(x,.52,sub,ha="center",transform=ax.transAxes,fontsize=9,color=INK)
    anchor=sheet(fixed,"Target comparisons").set_index("contrast").loc["Both ≥5 y"]
    fig.text(.045,.415,f"{int(anchor.ref_prior_qualifying):,} patients had this remote history. Classification in held-out families:",size=9.5,color=INK)
    for x,model,lab in [(.47,"bb+bc","Routine blood"),(.75,"met","NMR metabolites")]:
        fig.text(x,.31,lab,weight="bold",size=10,color=TEAL)
        fig.text(x,.227,f"{c.at[model,'auc']:.3f}",weight="bold",size=13,color=INK)
        fig.text(x,.14,f"{c.at[model,'within_treatment_AUC']:.3f}",size=11,color=AMBER)
    fig.text(.045,.23,"History AUC",size=10,color=INK)
    fig.text(.045,.14,"AUC within lipid-treatment strata",size=9.5,color=INK)
    cohort=c.loc["met"]
    fig.text(.045,.045,f"Same test sample: {int(cohort.positive):,} with remote prior history and {int(cohort.comparison):,} with no earlier record.",size=8.5,color=INK)
    for fmt in ("pdf","png"):
        fig.savefig(folder/("GraphicalAbstract."+fmt),dpi=330,facecolor="white")
    plt.close(fig)


def secondary(report, folder):
    labels={"cvd_cad":"CAD","mi":"MI","cvd_afib":"Atrial fibrillation","cvd_hfail":"Heart failure","cvd_pad":"Peripheral artery disease","stroke_i":"Ischemic stroke"}
    scores=sheet(report/"Six_outcomes_full_followup.xlsx","paired_auc")
    left=scores[scores.reference.eq("met_common")].set_index("outcome").reindex(labels)
    right=scores[scores.reference.eq("bbc_common")].set_index("outcome").reindex(labels)
    fig,axes=plt.subplots(1,2,figsize=(8.3,3.8),layout="constrained",width_ratios=[1.15,1])
    ax=axes[0];y=np.arange(len(labels));ax.set_yticks(y,[(f"{l}  ({int(n):,})" if pd.notna(n) else f"{l}  (NA)") for l,n in zip(labels.values(),left.positive)])
    for v,col,off,mark,lab in [(left,TEAL,-.09,"o","vs NMR"),(right,AMBER,.09,"D","vs routine blood")]:
        intervals(ax,v.difference,v.lower,v.upper,y+off,col,mark,lab)
    ax.axvline(0,color="#899ba0",ls=":");ax.invert_yaxis();ax.set_xlabel("Paired AUC difference")
    ax.legend(loc="upper center",bbox_to_anchor=(.48,-.16),ncol=2)
    title(ax,"a","Adding the second assay")
    ax=axes[1];v=sheet(report/"Six_outcomes_full_followup.xlsx","counts").query("hospital_band==0").set_index("outcome").reindex(labels)
    ax.barh(y,v.prior_pct,color=TEAL,alpha=.86);ax.set_yticks(y,labels.values());ax.invert_yaxis();ax.set_xlim(0,max(v.prior_pct)*1.25)
    for i,pct in enumerate(v.prior_pct):ax.text(pct+.12,i,f"{pct:.1f}%",va="center",size=8)
    ax.set_xlabel("Prior REF among first hospital cases (%)");title(ax,"b","Documented history by endpoint")
    save(fig,folder,"FigS7")
    twin=report/"CAD/BBC_twins.xlsx"
    if not twin.is_file():return
    grad=sheet(twin,"density_gradient")
    fig,axes=plt.subplots(1,3,figsize=(9.5,3.1),layout="constrained")
    for ax,(label,variable,ylab) in zip(axes,[("a","observed_risk","Ten-year event risk (%)"),("b","Brier","Overall Brier score"),("c","case_Brier","Brier score among cases")]):
        for key,col,m,lab in [("bbc",TEAL,"o","Routine blood"),("met_bbc",AMBER,"D","NMR + routine blood")]:
            z=grad[(grad.panel==key)&grad.level.ge(0)].sort_values("level")
            ax.plot(z.level+1, z[variable]*(100 if variable=="observed_risk" else 1),label=lab,color=col,marker=m,lw=2)
        ax.set_xticks([1,2,3,4]);ax.set_xlabel("Match-count quartile");ax.grid(axis="y",color=PALE)
        title(ax,label,ylab)
    axes[1].legend(loc="upper center",bbox_to_anchor=(.5,-.23),ncol=2,fontsize=8)
    save(fig,folder,"FigS8")


def render(report, output):
    fixed=report/"CAD/CAD_history_duration.xlsx";empirical=report/"CAD/Followup.xlsx"
    with pd.ExcelFile(fixed) as book:
        if "Combined panels" not in book.sheet_names or "model" not in book.parse("Combined panels").columns:
            print("No estimated remote-history panel comparison. Skipping clinical-history artwork.")
            return
    output.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as temp, plt.rc_context({
            "font.family":"DejaVu Sans","font.size":9,"axes.spines.top":False,
            "axes.spines.right":False,"axes.labelcolor":INK,"text.color":INK,
            "axes.edgecolor":"#a8b7bb","legend.frameon":False,"pdf.fonttype":42}):
        folder=Path(temp)
        timing(fixed,empirical,folder)
        molecules(fixed,empirical,folder)
        summary_figure(fixed,empirical,folder)
        secondary(report,folder)
        for path in folder.iterdir():
            path.replace(output/path.name)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--report",required=True,type=Path,help="paper/ehj/full_followup/prot_met_bbc")
    p.add_argument("--output",required=True,type=Path)
    a=p.parse_args();render(a.report,a.output)
