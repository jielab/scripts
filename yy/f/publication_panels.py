"""Publication panels made exclusively from group-level YY estimates."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import leaves_list, linkage

from paper_dates import INTERVALS

INK, TEAL, BLUE, RED, GOLD, GREY = "#152f3d", "#007d77", "#355e95", "#b54f36", "#a5751b", "#667781"
LAYERS = {"met": "Metabolites", "prot": "Proteins", "prot_met": "Both assays"}
ARMS = ["ICD only", "REF screen", "REF + metabolic screen", "REF + random screen"]
SHORT = dict(zip(ARMS, ["ICD only", "Prior REF", "REF + score", "REF + random"]))
SOURCES = ["SRD", "GP", "Lipid Rx", "ICD-10", "UKB REF", "Mapped FOD"]
TIMES = ["<−5 y", "−5 to\n−1 y", "−1 y to\n−1 d", "Day 0", "1–90 d", "91–365 d", "1–5 y", ">5 y"]
PRIOR = {"no_prior_any_source": "No prior record", "REF_prior": "Prior REF", "GP_prior": "Prior GP", "SRD_prior": "Prior self-report"}
CM = LinearSegmentedColormap.from_list("disease", ["#2464a0", "#f7f8f5", "#b64831"])
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8.1,"axes.titlesize":9.3,"axes.labelsize":8,
    "axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#84949b","axes.labelcolor":INK,
    "text.color":INK,"xtick.color":INK,"ytick.color":INK,"xtick.labelsize":7,"ytick.labelsize":7.3,
    "legend.fontsize":7,"legend.frameon":False,"savefig.facecolor":"white","axes.titlepad":10,
    "axes.titleweight":"bold","lines.linewidth":1.5,"axes.linewidth":0.65})


def select(df, **values):
    for col, value in values.items():
        if col not in df:
            return df.iloc[0:0]
        df = df.loc[df[col].eq(value)]
    return df


def missing(ax, text="Insufficient data for this comparison"):
    ax.set_axis_off()
    ax.text(.5,.5,text,ha="center",va="center",wrap=True,transform=ax.transAxes,color=GREY)


def layout(titles, height=6.0):
    fig, grid = plt.subplots(2,2,figsize=(8.55,height),layout="constrained")
    fig.get_layout_engine().set(w_pad=.09,h_pad=.095,wspace=.08,hspace=.10)
    axes = grid.ravel()
    for letter, ax, title in zip("abcd",axes,titles):
        ax.set_title(f"{letter}   {title}",loc="left")
        ax.tick_params(length=3,width=.6)
    return fig, axes


def forest(ax, rows, label, value="estimate", null=0, color=TEAL, xlab="", limits=None):
    if value not in rows or rows[value].notna().sum()==0:
        return missing(ax)
    z=rows.dropna(subset=[value]).reset_index(drop=True)
    y=np.arange(len(z))[::-1]
    ax.axvline(null,color="#89979c",ls=":",lw=1)
    if {"lower","upper"} <= set(z):
        ax.hlines(y,z.lower,z.upper,color=color,lw=1.8)
    ax.scatter(z[value],y,color=color,s=22,zorder=3)
    ax.set_yticks(y,z[label]);ax.set_ylim(-.6,len(z)-.4)
    ax.set_xlabel(xlab);ax.grid(axis="x",alpha=.12)
    if limits:ax.set_xlim(*limits)


def date_panels(d):
    fig,(a,b,c,e)=layout(["First-year diagnostic histories","Recorded dates relative to baseline",
        "Prior REF among first hospital records","First hospital record in discordant cases"],6.35)
    z=d["source_patterns"].sort_values("N",ascending=False)
    # Show the most frequent pattern, then patterns with a dated GP or prescription record.
    examples = []
    for _, group in z.groupby("REF_history", sort=True):
        candidates = [group.head(1)]
        for source in ("GP", "Lipid Rx"):
            candidates.append(group.loc[group[source].ne("Undated")].head(1))
        examples.append(pd.concat([*candidates, group]).loc[lambda x: ~x.index.duplicated()].head(3))
    picked = pd.concat(examples, ignore_index=True) if examples else z
    xmap={v:i for i,v in enumerate(INTERVALS)}
    colors=[GREY,TEAL,GOLD,RED,BLUE,"#806599"]; marks=["o","s","^","D","P","X"]
    if len(picked):
        a.axvspan(-.5,3,facecolor="#edf4f6");a.axvspan(3,7.5,facecolor="#faf3ec");a.axvline(3,color=INK,lw=1.1)
        for i,row in picked.iterrows():
            for j,k in enumerate(SOURCES):
                if row[k] in xmap:
                    a.scatter(xmap[row[k]],i+(j-2.5)*.10,s=21,c=colors[j],marker=marks[j],linewidths=.4,zorder=4)
        a.set_yticks(np.arange(len(picked)),[f"n = {v:,}" for v in picked.N])
        a.set_ylim(len(picked)-.35,-.6);a.set_xlim(-.5,7.5);a.set_xticks(range(8),TIMES,rotation=32,ha="right")
        a.legend(handles=[Line2D([],[],ls="",marker=m,c=co,ms=4.5,label=k) for k,m,co in zip(SOURCES,marks,colors)],loc="upper center",bbox_to_anchor=(.5,-.32),ncol=3,columnspacing=.8,handletextpad=.2)
    else:missing(a)
    z=select(d['source_intervals'],population="First-year ICD")
    matrix=z.pivot(index="source",columns="interval",values="N").reindex(index=SOURCES,columns=INTERVALS)
    if len(z) and z.eligible.max()>0:
        mat=100*matrix.to_numpy()/z.eligible.max()
        im=b.imshow(mat,cmap="GnBu",aspect="auto",vmin=0,vmax=max(1,np.nanmax(mat)))
        for i,j in np.ndindex(mat.shape):
            if mat[i,j]>=.5:b.text(j,i,f"{mat[i,j]:.0f}",ha="center",va="center",fontsize=6.6,color="white" if mat[i,j]>.62*np.nanmax(mat) else INK)
        b.set_yticks(range(6),SOURCES);b.set_xticks(range(8),TIMES,rotation=32,ha="right");b.set_xlabel("Percent of all first-year ICD cases")
    else:missing(b)
    z=d["baseline_discordance"]
    period=[]
    for key,g in z.groupby("ICD_period",sort=False):
        n=g.loc[g.REF_state.eq("prevalent"),"N"].sum();tot=g.ICD_incident.max()
        period.append(dict(period=key,prior=n,denominator=tot,percent=100*n/tot))
    p=pd.DataFrame(period)
    if len(p):
        bars=c.barh(np.arange(len(p)),p.percent,color=[RED,BLUE][:len(p)],height=.42)
        c.bar_label(bars,labels=[f"{r.percent:.1f}%   ({r.prior:,}/{r.denominator:,})" for r in p.itertuples()],padding=4,fontsize=7.1)
        c.set_yticks(range(len(p)),p.period);c.invert_yaxis();c.set_xlim(0,max(1,p.percent.max()*1.75));c.set_xlabel("Prior REF (%)");c.margins(y=.4)
    else:missing(c)
    audit=d.get("ref_any",pd.DataFrame())
    prefix="baseline_REF_to_first_postbaseline_ICD_"
    lag=audit.loc[audit.measure.str.startswith(prefix)].copy() if "measure" in audit else pd.DataFrame()
    if len(lag):
        labels={"1_90d":"1–90 d","91_365d":"91–365 d","year2":"Year 2","years3_5":"Years 3–5","after_year5":">5 years"}
        lag["period"]=lag.measure.str.replace(prefix,"",regex=False).map(labels)
        bars=e.bar(range(len(lag)),lag.percent,color=[RED,RED,BLUE,BLUE,BLUE][:len(lag)],width=.65)
        e.bar_label(bars,labels=[f"{v:.0f}%" for v in lag.percent],padding=2,fontsize=7)
        e.set_xticks(range(len(lag)),lag.period,rotation=18);e.set_ylabel("Share of discordant cases (%)");e.margins(y=.16)
    else:missing(e,"Timing distribution unavailable")
    return fig,{"display_histories":picked,"period_comparison":p,"discordant_lags":lag}


def history_panels(d,layer):
    fig,(a,b,c,e)=layout(["History score in the first year","Discrimination by prior record",
                           "Information beyond baseline covariates","Performance at the frozen threshold"])
    z=select(d.get("history_distributions",pd.DataFrame()),layer=layer,panel="All analytes")
    for name,col in [("No prior record",BLUE),("REF prior",RED)]:
        g=select(z,group=name).sort_values("left") if len(z) else z
        if len(g):
            xx=(g.left+g.right)/2;yy=100*g.N/g.total
            a.fill_between(xx,yy,step="mid",color=col,alpha=.12)
            a.step(xx,yy,where="mid",color=col,label=f"{name} (n={int(g.total.iloc[0])})")
    if a.lines:
        a.legend();a.set(xlim=(0,1),xlabel="Frozen history score",ylabel="Percent within record group")
    else:missing(a)
    g=select(d.get("four_groups",pd.DataFrame()),layer=layer)
    if len(g):
        g=g[g.group.ne("no_prior_any_source")].copy()
        g["label"]=[f"{PRIOR.get(r.group,r.group)} (n={r.N_outer_test})" for r in g.itertuples()]
        g=g.rename(columns={"AUC_lower":"lower","AUC_upper":"upper"})
    forest(b,g,"label","AUC_vs_no_prior",.5,BLUE,"AUC vs no prior record",(0,1.02))
    inc=select(d.get("history_increment",pd.DataFrame()),layer=layer,metric="AUC")
    if len(inc):
        r=inc.iloc[0];y=[1,0];p=[r.reference_value,r.model_value]
        c.hlines(y,.5,p,color=[GREY,TEAL],lw=2);c.scatter(p,y,c=[GREY,TEAL],s=35)
        for j,val in zip(y,p):c.text(val+.015,j,f"{val:.3f}",va="center",fontsize=8)
        c.set(xlim=(min(.48,min(p)-.03),max(.90,max(p)+.13)),ylim=(-.95,1.5),xlabel="AUC for prior REF")
        c.set_yticks(y,["Age, sex, lipid Rx","Plus history score"])
        c.text(.03,.05,f"Paired Δ {r.difference:+.3f} ({r.lower:+.3f} to {r.upper:+.3f})",transform=c.transAxes,fontsize=7.4)
    else:missing(c)
    t=select(d.get("history_threshold",pd.DataFrame()),layer=layer,panel="All analytes")
    forest(e,t,"metric",null=.5,xlab="Proportion (95% CI)",limits=(0,1.02))
    return fig,{}


def molecular_panels(d):
    fig,(a,b,c,e)=layout(["First-year metabolic contrasts","Largest prior-REF differences",
                           "Lipoprotein composition","Clustered differences by record source"],6.55)
    allf=select(d.get("four_features",pd.DataFrame()),layer="met")
    if allf.empty:
        for ax in (a,b,c,e):missing(ax,"Metabolic assay unavailable")
        return fig,{}
    z=select(allf,group="REF_prior").copy()
    no=select(allf,group="no_prior_any_source").set_index("feature").SD
    z["reference_SD"]=z.feature.map(no)
    for x in ("lower","upper"):
        z[x+"_SD"]=z.get(x,np.nan)/z.reference_SD.where(z.reference_SD>0)
    z["q_value"]=z.get("FDR",np.nan)
    z["display_name"]=z.feature.str.replace("_"," ",regex=False).str.replace(".pct"," %",regex=False)
    z["evaluable"]=z.q_value.notna()
    z["neg_log10_q"]=-np.log10(z.q_value.clip(lower=np.finfo(float).tiny))
    z=z.replace([np.inf,-np.inf],np.nan)
    m=z.dropna(subset=["mean_z_vs_no_prior"])
    sig=m.q_value.lt(.05);rank=m.sort_values(["mean_z_vs_no_prior","feature"])
    chosen=pd.concat([rank.head(4),rank.tail(4)]).drop_duplicates("feature").sort_values("mean_z_vs_no_prior")
    if m.evaluable.any():
        a.scatter(m.mean_z_vs_no_prior,m.neg_log10_q,s=9,linewidths=0,c=np.where(sig,np.where(m.mean_z_vs_no_prior<0,BLUE,RED),"#bdc7c8"),alpha=.82)
        a.axhline(-np.log10(.05),ls=":",color=GREY);a.axvline(0,lw=.7,color=GREY)
        a.set(xlabel="Mean difference (reference SD)",ylabel="−log₁₀ adjusted P")
        a.text(.98,.95,f"{sig.sum()} / {m.evaluable.sum()} at FDR < 0.05",transform=a.transAxes,va="top",ha="right",fontsize=7.6)
    else:missing(a,"Too few independent families for FDR estimates")
    disp=chosen.drop(columns=["lower","upper"],errors="ignore").rename(columns={"lower_SD":"lower","upper_SD":"upper"})
    forest(b,disp,"display_name","mean_z_vs_no_prior",xlab="Mean difference (reference SD)")
    sizes=["XXL_VLDL","XL_VLDL","L_VLDL","M_VLDL","S_VLDL","XS_VLDL","IDL","L_LDL","M_LDL","S_LDL","XL_HDL","L_HDL","M_HDL","S_HDL"]
    analytes=["C","CE","PL","TG","C.pct","CE.pct","PL.pct","TG.pct"]
    lookup=m.set_index("feature").mean_z_vs_no_prior
    subclasses=pd.DataFrame([[lookup.get(s+"_"+k,np.nan) for k in analytes] for s in sizes],index=sizes,columns=analytes)
    effect=allf[allf.feature.isin(chosen.feature)].pivot(index="feature",columns="group",values="mean_z_vs_no_prior").reindex(columns=["REF_prior","GP_prior","SRD_prior"])
    if len(effect)>1:
        coords=effect.dropna(axis=1)
        if coords.shape[1]:effect=effect.iloc[leaves_list(linkage(coords,method="average",metric="euclidean",optimal_ordering=True))]
    mx=max(.2,float(m.mean_z_vs_no_prior.abs().max())) if len(m) else 1
    for ax,mat,xlabels in [(c,subclasses,["C","CE","PL","TG","C%","CE%","PL%","TG%"]),(e,effect,["REF","GP","Self-report"])]:
        if not len(mat) or mat.isna().all().all():missing(ax);continue
        cmap=CM.copy();cmap.set_bad("#d9dedc")
        im=ax.imshow(mat.to_numpy(float),cmap=cmap,vmin=-mx,vmax=mx,aspect="auto",interpolation="nearest")
        ax.set_yticks(range(len(mat)),[v.replace("_"," ").replace(".pct"," %") for v in mat.index])
        ax.set_xticks(range(len(xlabels)),xlabels)
        if ax==c:ax.axvline(3.5,color="white",lw=2)
        cb=fig.colorbar(im,ax=ax,pad=.02,fraction=.045);cb.set_label("SD")
    return fig,{"metabolite_contrasts":z,"ranked_display":chosen,"subclass_matrix":subclasses.rename_axis("subclass").reset_index(),"source_clusters":effect.reset_index()}


def prediction_panels(d,scope):
    assay="proteins" if scope in ("prot","prot_met") else "metabolites"
    fig,(a,b,c,e)=layout(["ICD-only training","History-screened training",
                             "Mean calibration bias","Protein weights" if scope=="prot_met" else "Molecular weights"])
    cohort="REF baseline eligible"
    perf=select(d.get("lasso_performance",pd.DataFrame()),test_set=cohort,layer=scope)
    roc=select(d.get("lasso_roc",pd.DataFrame()),test_set=cohort,layer=scope)
    status=select(d.get("lasso_status",pd.DataFrame()),layer=scope)
    for ax,arm,col in [(a,ARMS[0],BLUE),(b,ARMS[2],RED)]:
        curve=select(roc,arm=arm);stats=select(perf,arm=arm);fit=select(status,arm=arm)
        if curve.empty or stats.empty:missing(ax,"Paired risk model unavailable");continue
        vals=stats.set_index("metric").estimate
        ax.plot([0,1],[0,1],c=GREY,ls=":",lw=.8);ax.plot(curve.FPR,curve.TPR,color=col,lw=2.1)
        ax.set(xlim=(0,1),ylim=(0,1),xlabel="False-positive rate",ylabel="True-positive rate")
        ax.text(.97,.06,f"Clinical + {assay}\nAUC {vals['AUC']:.4f}   C {vals['Harrell C (10 y)']:.3f}\nFit n={int(fit.train_N.iloc[0]):,}   Events={int(fit.train_events.iloc[0]):,}",ha="right",transform=ax.transAxes,fontsize=7.5)
    cal=select(perf,metric="Calibration bias").copy()
    if len(cal):
        cal[["estimate","lower","upper"]]*=100;cal["label"]=cal.arm.map(SHORT)
    forest(c,cal,"label",xlab="Predicted − observed risk (percentage points)")
    co=select(d.get("lasso_coefficients",pd.DataFrame()),layer=scope)
    selected=pd.DataFrame()
    if len(co):
        table=co.pivot(index="feature",columns="arm",values="coefficient")
        table=table.drop(index=["(Intercept)","age","sex","bmi","sbp","dbp","bb_TC","bb_HDL","bb_HBA1C"],errors="ignore")
        if {ARMS[0],ARMS[2]}<=set(table):
            candidates=(["GDF15","NTPROBNP","MMP12","PCSK9","LPA"] if scope=="prot_met" else [])
            ranked=list(table[ARMS[0]].abs().nlargest(5).index)
            keep=list(dict.fromkeys([v for v in candidates if v in table.index]+ranked))[:5]
            selected=table.reindex(keep).dropna(subset=[ARMS[0],ARMS[2]]).copy()
    if len(selected):
        y=np.arange(len(selected))[::-1]
        for j,(_,r) in enumerate(selected.iterrows()):e.plot([r[ARMS[0]],r[ARMS[2]]],[y[j],y[j]],color="#9faeb0")
        for arm,col,marker in [(ARMS[0],BLUE,"o"),(ARMS[2],RED,"D")]:e.scatter(selected[arm],y,color=col,marker=marker,s=23,label=SHORT[arm],zorder=3)
        e.set_yticks(y,selected.index);e.set_ylim(-.6,len(y)-.4);e.axvline(0,color=GREY,ls=":",lw=.8)
        e.set_xlabel("Standardized log-odds coefficient");e.legend(loc="upper center",bbox_to_anchor=(.5,-.22),ncol=2)
    else:missing(e)
    return fig,{"display_coefficients":selected.reset_index(),"display_calibration":cal}


def support_panels(d,layer):
    fig,(a,b,c,e)=layout(["Mean error by matched-family count","Error among future cases",
                          "High vs low count at similar risk","Selection at equal coverage"])
    z=select(d.get("density_gradient",pd.DataFrame()),layer=layer).copy()
    if len(z):
        z=z.sort_values("level");complete=z[z.level.ge(0)]
        bars=a.bar(range(len(z)),z.Brier,color=[GREY if k<0 else TEAL for k in z.level],width=.65)
        a.bar_label(bars,labels=[f"{v:.3f}" for v in z.Brier],padding=2,fontsize=7)
        a.set_xticks(range(len(z)),z.count_range.str.replace("Incomplete","Missing"),rotation=25)
        a.set(xlabel="Distinct matched families",ylabel="10-year Brier score");a.margins(y=.20)
        if len(complete):
            b.plot(range(len(complete)),complete.case_Brier,marker="o",color=RED)
            b.set_xticks(range(len(complete)),complete.count_range,rotation=25);b.set(xlabel="Distinct matched families",ylabel="Mean squared error in cases")
            b.margins(y=.22)
        else:missing(b)
    else:missing(a);missing(b)
    ci=d.get("density_contrast",pd.DataFrame()).copy()
    if len(ci):ci["label"]=ci.layer.map(LAYERS)
    forest(c,ci,"label","difference",xlab="Risk-standardized ΔBrier (high − low)")
    policy=select(d.get("policy_value",pd.DataFrame()),layer=layer,task="post_assay_error",policy="family_count",comparator="risk_only",metric="Brier").copy()
    if len(policy):
        policy["label"]=[f"{v:.0%} coverage" for v in policy.budget]
    forest(e,policy,"label","difference",color=BLUE,xlab="ΔBrier vs risk-only selection")
    return fig,{}


def sensitivity_panels(d,layer):
    fig,axes=layout(["Treatment and diagnostic timing","Alternative sources of history",
                     "Transfer to held-out centers","Same-person assay comparison"])
    z=select(d.get("history_contrasts",pd.DataFrame()),layer=layer,comparison="REF prior").copy()
    if len(z):
        z=z[z.panel.eq("All analytes")|z.subgroup.eq("All")].copy()
        z["label"]=np.where(z.panel.eq("All analytes"),z.subgroup,z.panel)
        z["label"]=z.label.replace({"No baseline lipid therapy":"No lipid therapy","Baseline lipid therapy":"Lipid therapy",
             "Prior GP prescription observed":"Prior GP prescription","Named non-lipid analytes":"Non-lipid panel"})
    forest(axes[0],z,"label",null=.5,xlab="History AUC (95% CI)",limits=(0,1.02))
    z=select(d.get("history_contrasts",pd.DataFrame()),layer=layer,panel="All analytes",subgroup="All")
    forest(axes[1],z,"comparison",null=.5,color=BLUE,xlab="History AUC (95% CI)",limits=(0,1.02))
    z=d.get("history_centres",pd.DataFrame()).copy()
    if len(z) and "centre_group" in z:z["label"]="Center set "+z.centre_group.astype(str)
    forest(axes[2],z,"label",null=.5,xlab="Metabolic AUC (95% CI)",limits=(0,1.02))
    z=d.get("paired_assay_timing",pd.DataFrame()).copy()
    if "comparison" in z:
        z["label"]=z.comparison.map({"ICD_prebaseline_vs_later":"ICD anchors","early_GP_vs_no_record":"Prior GP","early_SRD_vs_no_record":"Prior self-report"})
    forest(axes[3],z,"label","difference",xlab="ΔAUC (protein − metabolic)")
    return fig,{}


def risk_sensitivities(d):
    fig,axes=layout(["Proteins, REF-eligible test","Proteins, ICD-eligible test",
                     "Metabolites, REF-eligible test","Metabolites, ICD-eligible test"])
    for ax,layer,cohort in zip(axes,["prot_met","prot_met","met","met"],["REF baseline eligible","All ICD eligible"]*2):
        z=select(d.get("lasso_differences",pd.DataFrame()),layer=layer,test_set=cohort,metric="AUC").copy()
        if len(z):
            z["label"]=[SHORT[r.arm]+" vs "+SHORT[r.reference] for r in z.itertuples()]
        forest(ax,z,"label","difference",color=BLUE if layer=="prot_met" else TEAL,xlab="Paired change in 10-year AUC")
    return fig,{}


def policy_sensitivities(d,layer):
    fig,axes=layout(["Outcome risk across count groups","Error among event-free participants",
                     "Removing sparse training profiles","Local and blended risk estimates"])
    z=select(d.get("density_gradient",pd.DataFrame()),layer=layer)
    if len(z):z=z[z.level.ge(0)].sort_values("level")
    for ax,col,lab in [(axes[0],"observed_risk","Observed 10-year event risk (%)"),(axes[1],"noncase_Brier","Mean squared error in noncases")]:
        if z.empty:missing(ax);continue
        ax.plot(range(len(z)),z[col]*(100 if col=="observed_risk" else 1),color=TEAL,marker="o")
        ax.set_xticks(range(len(z)),z.count_range,rotation=20);ax.set_xlabel("Distinct matched families");ax.set_ylabel(lab);ax.margins(y=.22)
    z=select(d.get("policy_pruning",pd.DataFrame()),layer=layer,test_set="all_at_risk",model="sparse_5pct",metric="Brier_IPCW").copy()
    if len(z):z["label"]=z.reference.replace({"full":"vs full fit","random_same_N":"vs equal random removal"})
    forest(axes[2],z,"label","difference",xlab="Paired ΔBrier after training exclusion")
    z=select(d.get("neighbor_models",pd.DataFrame()),layer=layer,metric="Brier_IPCW").copy()
    if len(z):z["label"]=z.model.replace({"neighbor_risk":"Local rate","blended_risk":"Calibrated blend"})
    forest(axes[3],z,"label","difference",xlab="Paired ΔBrier vs molecular model")
    return fig,{}


def graphical(d, layer, trait_name):
    fig = plt.figure(figsize=(18/2.54, 11/2.54), layout="constrained")
    grid = fig.add_gridspec(3, 2, height_ratios=[.45, 1.8, .69], wspace=.12)
    header = fig.add_subplot(grid[0, :])
    header.axis("off")
    header.text(0, .85, trait_name, transform=header.transAxes, fontsize=15, weight="bold", va="top")
    header.text(0, .09, "UK Biobank   •   Baseline blood, linked histories, and ten-year outcomes", fontsize=8.3, color=GREY)
    a, b = [fig.add_subplot(grid[1, i]) for i in range(2)]
    left, right = [fig.add_subplot(grid[2, i]) for i in range(2)]
    for ax in (left, right):
        ax.axis("off")
    z = select(d.get("four_groups", pd.DataFrame()), layer=layer)
    if len(z):
        z = z[z.group.isin(["REF_prior", "no_prior_any_source"])].copy()
        z["name"] = z.group.map(PRIOR)
        z = z.rename(columns={"score_q25":"lower", "score_q75":"upper"})
    forest(a, z, "name", "score_median", null=.5, xlab="Baseline history score (median and IQR)", limits=(0,1))
    a.set_title("History in first-year hospital cases", loc="left", fontsize=8.8)
    positive = select(z, group="REF_prior")
    if len(positive) and pd.notna(positive.iloc[0].get("AUC_vs_no_prior")):
        r = positive.iloc[0]
        left.text(0, .82, f"History AUC {r.AUC_vs_no_prior:.3f}", fontsize=10.5, weight="bold", color=TEAL, transform=left.transAxes)
        left.text(0, .39, f"95% CI {r.AUC_lower:.3f} to {r.AUC_upper:.3f}", fontsize=8.5, transform=left.transAxes)
    g = select(d.get("density_gradient", pd.DataFrame()), layer=layer)
    g = g[g.level.ge(0)].sort_values("level") if len(g) else g
    if len(g):
        b.plot(range(len(g)), g.Brier, "o-", color=TEAL, lw=2)
        b.set_xticks(range(len(g)), g.count_range, rotation=15)
        b.set(xlabel="Matched reference families", ylabel="10-year Brier score")
    else:
        missing(b)
    b.set_title("Error by matched-family count", loc="left", fontsize=8.8)
    c = select(d.get("density_contrast", pd.DataFrame()), layer=layer)
    if len(c) and pd.notna(c.iloc[0].get("difference")):
        r = c.iloc[0]
        right.text(0, .82, f"Adjusted ΔBrier {r.difference:+.4f}", fontsize=10.5, weight="bold", color=TEAL, transform=right.transAxes)
        right.text(0, .25, f"High vs low count at similar risk\n95% CI {r.lower:+.4f} to {r.upper:+.4f}", fontsize=7.7, transform=right.transAxes)
    return fig, {}
