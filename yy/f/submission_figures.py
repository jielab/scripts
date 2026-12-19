"""CAD publication artwork. All drawing coordinates for data marks come from the source tables."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.path import Path
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.ticker import PercentFormatter


TEAL, BLUE, RUST, GOLD, PURPLE, INK = "#087e81","#366b9b","#b84d37","#c58b27","#794c83","#203441"
PALE, GRAY = "#dae4e7","#677881"
DIVERGE = LinearSegmentedColormap.from_list("contrast",[TEAL,"#faf8f3",RUST])
ARMS = ["ICD only","REF screen","REF + metabolic screen","REF + random screen"]
TRAITS = ["cvd_cad","mi","cvd_afib","cvd_hfail","cvd_pad","stroke_i"]
SHORT = ["CAD","MI","AF","HF","PAD","Ischemic stroke"]
LAYERS = ["met","prot","prot_met"]
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.spines.top":False,"axes.spines.right":False,
    "axes.edgecolor":"#a7b2b6","axes.labelcolor":INK,"text.color":INK,"xtick.color":INK,"ytick.color":INK,
    "axes.labelsize":9,"xtick.labelsize":8,"ytick.labelsize":8,"pdf.fonttype":42,"svg.fonttype":"none",
    "legend.frameon":False,"figure.facecolor":"white","savefig.facecolor":"white"})


def panel(ax, letter, title):
    ax.set_title(f"{letter}   {title}",loc="left",fontweight="bold",fontsize=11,pad=12)


def layout(height=6.2):
    return plt.figure(figsize=(8.5,height),layout="constrained")


def ribbon(ax,x0,x1,y0,y1,width,color):
    mid=(x0+x1)/2
    points=[(x0,y0),(mid,y0),(mid,y1),(x1,y1),(x1,y1+width),(mid,y1+width),(mid,y0+width),(x0,y0+width),(x0,y0)]
    ax.add_patch(PathPatch(Path(points,[1,4,4,4,2,4,4,4,79]),color=color,lw=0,alpha=.54))


def flow(ax, data):
    dims=["rx","history","hospital"]
    cats=[["No prior Rx recorded","Prior lipid Rx"],["Other REF status","Baseline REF"],["Days 91–365","Days 1–90"]]
    labels=[["No prior Rx","Prior lipid Rx"],["Other REF status","Prior CAD by REF"],["Days 91–365","Days 1–90"]]
    colors=[[GRAY,GOLD],[BLUE,RUST],[BLUE,PURPLE]]
    n=data.N.sum()
    node=[]
    for j,(dim,values) in enumerate(zip(dims,cats)):
        loc={};base=0
        for k,v in enumerate(values):
            count=data.loc[data[dim]==v,"N"].sum()
            h=count/n
            loc[v]=base
            ax.add_patch(Rectangle((j-.022,base),.044,h,color=colors[j][k],zorder=3))
            ax.text(j,base+h/2,labels[j][k]+f"\n{count:,}",ha="center",va="center",fontsize=8,zorder=4,
                    bbox=dict(boxstyle="round,pad=.22",facecolor="white",alpha=.93,edgecolor="none"))
            base+=h+.10
        node.append(loc)
    for j in range(2):
        left=node[j].copy();right=node[j+1].copy()
        for a in cats[j]:
            for b in cats[j+1]:
                h=data.loc[(data[dims[j]]==a)&(data[dims[j+1]]==b),"N"].sum()/n
                colour=colors[1][cats[1].index(b if j==0 else a)]
                ribbon(ax,j+.022,j+.978,left[a],right[b],h,colour)
                left[a]+=h;right[b]+=h
    ax.set(xlim=(-.35,2.35),ylim=(-.03,1.16));ax.axis("off")


def fig1(s):
    fig=layout(8.6); gs=fig.add_gridspec(3,2,height_ratios=[1.2,1,1.07],width_ratios=[1.18,1])
    a=fig.add_subplot(gs[0,:]);b=fig.add_subplot(gs[1,0]);c=fig.add_subplot(gs[1,1])
    panel(a,"a","Six record sources around the baseline blood draw")
    palette={"SRD":PURPLE,"GP":GOLD,"Lipid Rx":RUST,"ICD-10":INK,"UKB REF":TEAL,"Mapped FOD":BLUE}
    styles=["-","-","-","-","--",":"]
    # Each side of day zero spans half the panel. Labeled ticks give observed time.
    def tf(x):
        x=np.asarray(x)
        return np.arcsinh(x/90)/np.where(x<0,np.arcsinh(3652/90),np.arcsinh(365/90))
    a.axvspan(tf(-3652),0,color="#e6f2ee");a.axvspan(0,tf(365),color="#faf0df")
    for (source,color),ls in zip(palette.items(),styles):
        d=s["date_curve"].query("source==@source")
        a.step(tf(d.day),100*d.recorded/d.N,where="post",label=source,color=color,ls=ls,lw=2)
    ticks=[-3652,-1826,-365,-90,0,90,365]
    a.set(xticks=tf(ticks),xticklabels=["−10 y","−5 y","−1 y","−90 d","Baseline","90 d","1 y"],
          xlim=(tf(-3652),tf(365)),ylim=(-1,102),ylabel="Cases with a dated record (%)")
    a.axvline(0,color=INK,lw=1);a.legend(ncol=3,loc="upper left",fontsize=8)
    panel(b,"b","Treatment and diagnostic records");flow(b,s["record_flow"])
    panel(c,"c","Prior CAD by hospital timing")
    z=s["date_bins"];x=np.arange(len(z));y=100*z.prior/z.N
    c.bar(x,y,color=[RUST,RUST,TEAL,TEAL,TEAL,TEAL],width=.73)
    for i,v in enumerate(y):c.text(i,v+.7,f"{v:.1f}",ha="center",fontsize=8)
    c.set(xticks=x,xticklabels=["1–90 d","91–365 d","Year 2","Years 3–5","Years 6–10",">10 y"],ylim=(0,max(y)*1.18),ylabel="Prior REF (%)")
    c.tick_params(axis="x",rotation=35)
    d=fig.add_subplot(gs[2,0]);panel(d,"d","Examples of recurrent histories")
    z=s["example_histories"]; subset=z[z.row.isin([1,4,5,7,8])]
    for iy,(row,g) in enumerate(subset.groupby("row")):
        for j,src in enumerate(palette):
            record=g[g.source==src].iloc[0]
            if np.isfinite(record.time_bin):
                d.scatter(record.time_bin+(j-2.5)*.09,iy,s=28,color=palette[src],edgecolors="white",linewidths=.3,zorder=3)
    d.axvline(0,color=INK,lw=.8);d.set(xticks=[-3,-2,-1,0,1,2],xticklabels=["<−5 y","−5 to −1 y","−1 y to −1 d","Day 0","1–90 d","91–365 d"],yticks=np.arange(subset.row.nunique()),
       yticklabels=[f"n = {i:,}" for i in subset.groupby("row").N.first()],ylim=(-.7,subset.row.nunique()-.25),xlim=(-3.55,2.55))
    d.tick_params(axis="x",rotation=33);d.invert_yaxis()
    e=fig.add_subplot(gs[2,1]);panel(e,"e","How far before baseline?")
    z=s["lead_time"]; start=np.zeros(len(TRAITS)); labels=["Day 0","1–30 d","31–365 d","366–1826 d",">1826 d"]
    for name,colour,label in zip(labels,["#cbd5da",GOLD,"#9cb6c0",BLUE,TEAL],["Day 0","1–30 d","31–365 d","1–5 y",">5 y"]):
        v=z[z.band==name].set_index("trait").loc[TRAITS].pct_first_year.to_numpy()
        e.barh(np.arange(len(v)),v,left=start,color=colour,label=label);start+=v
    e.set(yticks=np.arange(len(TRAITS)),yticklabels=SHORT,xlabel="All first-year hospital cases (%)")
    e.invert_yaxis();e.legend(fontsize=7,ncol=3,loc="upper center",bbox_to_anchor=(.48,-.21))
    return fig


def fig2(s):
    fig=layout(8.25);gs=fig.add_gridspec(3,2,width_ratios=[1,1.04],height_ratios=[1.05,1,.67])
    a,b,c,d=[fig.add_subplot(gs[i,j]) for i,j in [(0,0),(0,1),(1,0),(1,1)]]
    panel(a,"a","Score distributions by history")
    groups=["Later anchors","First-year, no prior record","First-year, prior REF","Pre-baseline anchors"]
    for i,(g,color) in enumerate(zip(groups,[BLUE,BLUE,RUST,RUST])):
        z=s["history_curves"].query("label==@g"); y=100*z["count"]/z.N
        a.fill_between(z.mid,i,i+y*.06,color=color,alpha=.42,step="mid")
        a.plot(z.mid,i+y*.06,color=color,drawstyle="steps-mid",lw=1)
        a.text(.015,i+.71,["Later hospital anchors","First year · no prior record","First year · prior REF","Pre-baseline anchors"][i]+f"  (n={z.N.iloc[0]:,})",fontsize=8)
    a.set(xlim=(0,1),ylim=(-.05,4.05),yticks=[],xlabel="Full-anchor score");a.spines["left"].set_visible(False)
    panel(b,"b","Score by time of first hospital code")
    z=s["score_timing"];p=z.query("treatment=='All'").period.tolist();x=np.arange(len(p))
    b.axvspan(-.45,3.5,color="#e6f2ee");b.axvline(3.5,lw=.9,color=INK)
    for g,color in [("All",INK),("Treated",RUST),("Untreated",BLUE)]:
        v=z.query("treatment==@g").set_index("period").loc[p]
        b.plot(x,v["median"],marker="o",ms=4,label=g,lw=2,color=color)
    b.set(xticks=x,xticklabels=[">10 y","5–10 y","1–5 y","≤1 y","1–90 d","91–365 d","Year 2","3–5 y","6–10 y"],ylim=(0,1),ylabel="Median full-anchor score")
    b.tick_params(axis="x",rotation=58);b.legend(ncol=3,loc="upper center",fontsize=8)
    panel(c,"c","History across screening-score bands")
    z=s["score_bands"];x=np.arange(len(z)); y=100*z.fraction
    c.bar(x,y,color=[BLUE,"#538794","#6a9999","#b97755",RUST],width=.7)
    c.errorbar(x,y,yerr=np.vstack([y-100*z.lower,100*z.upper-y]),fmt="none",color=INK,capsize=3)
    for i,r in z.iterrows():c.text(i,100*r.upper+2,f"{int(r.positive)}/{int(r.N)}",ha="center",fontsize=8)
    c.axhline(100*z.positive.sum()/z.N.sum(),ls="--",color=GRAY,lw=1)
    c.set(xticks=x,xticklabels=["0–.2",".2–.4",".4–.6",".6–.8",".8–1"],ylim=(0,90),ylabel="With documented prior CAD (%)",xlabel="Screening-score interval")
    panel(d,"d","Yield at the same review workload")
    z=s["review_distribution"];rows=s["review_strata"];exp=rows.random_expected.sum();obs=rows.recovered.sum()
    sel=z[z.probability>.00018]
    d.bar(sel.recovered,sel.probability*100,width=.88,color="#9bb4c1",label="Random within treatment strata")
    d.axvline(obs,color=RUST,lw=2,label=f"Metabolic screen: {obs:.0f}")
    d.axvline(exp,color=INK,lw=1.3,ls="--",label=f"Random expectation: {exp:.1f}")
    d.set(xlabel=f"Prior histories found in {int(rows.reviewed.sum())} reviews",ylabel="Random-review probability (%)",ylim=(0,sel.probability.max()*155))
    d.legend(fontsize=8,loc="upper left")
    e=fig.add_subplot(gs[2,:]);panel(e,"e","Discrimination by time from prior CAD record to enrollment")
    z=s["duration_scores"];e.axvline(.5,color=GRAY,linestyle=":")
    for i,r in enumerate(z.itertuples()):
        e.plot(r.auc,i,"o",color=RUST)
        if np.isfinite(r.lower):e.hlines(i,r.lower,r.upper,color=RUST,lw=2)
        e.text(.99,i,f"{r.auc:.3f}",ha="right",va="center",fontsize=8)
    e.set(yticks=np.arange(len(z)),yticklabels=[f"{r.band}   (n = {r.prior})" for r in z.itertuples()],
          xlabel="Full-anchor AUC against the same no-prior-record cases",xlim=(.37,1),ylim=(len(z)-.5,-.5))
    return fig


def heat(ax,matrix,rows,cols,limit,fmt=None,signif=None):
    cmap=DIVERGE.copy();cmap.set_bad("#d5dadd")
    ax.imshow(matrix,aspect="auto",cmap=cmap,vmin=-limit,vmax=limit,interpolation="nearest")
    ax.set(xticks=np.arange(len(cols)),xticklabels=cols,yticks=np.arange(len(rows)),yticklabels=rows)
    ax.tick_params(length=0);ax.spines[:].set_visible(False)
    for i,j in np.ndindex(matrix.shape):
        v=matrix[i,j]
        val="–" if not np.isfinite(v) else (format(v,fmt) if fmt else "")
        if signif is not None and signif[i,j]:val+="•"
        if val:ax.text(j,i,val,ha="center",va="center",fontsize=7.6,color="white" if abs(v)>.63*limit else INK)


def fig3(s):
    fig=layout(6.7);gs=fig.add_gridspec(2,2,width_ratios=[1.05,1],height_ratios=[1,1])
    a=fig.add_subplot(gs[0,0]);b=fig.add_subplot(gs[1,0]);c=fig.add_subplot(gs[:,1])
    z=s["volcano"].set_index("feature")
    classes=["XXL_VLDL","XL_VLDL","L_VLDL","M_VLDL","S_VLDL","XS_VLDL","IDL","L_LDL","M_LDL","S_LDL","XL_HDL","L_HDL","M_HDL","S_HDL"]
    # Each column uses the same measured lipid, in concentration or fraction units.
    for ax,suffix,letter,title in [(a,"","a","Absolute lipid concentration"),(b,".pct","b","Percentage of subclass lipids")]:
        types=["PL","C","CE","FC","TG"]
        keys=[f"{g}_{v}{suffix}" for g in classes for v in types]
        df=z.reindex(keys);m=df.mean_z_vs_no_prior.to_numpy().reshape(-1,len(types));q=df.q.to_numpy().reshape(m.shape)
        heat(ax,m,[g.replace("_","-") for g in classes],types,.8,signif=q<.05)
        panel(ax,letter,title)
    m=s["cluster_effects"];cols=["REF_prior","GP_prior","SRD_prior"]
    heat(c,m[cols].to_numpy(),m.display.tolist(),["REF","GP","Self-report"],.8,fmt="+.2f")
    panel(c,"c","Profiles across history sources")
    bar=fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(-.8,.8),cmap=DIVERGE),ax=[a,b,c],location="bottom",aspect=55,shrink=.7,pad=.04)
    bar.set_label("Prior history minus no prior record (SD)     • FDR < 0.05 in a and b")
    return fig


def fig4(s):
    fig=layout(6.3);gs=fig.add_gridspec(2,2,height_ratios=[1.15,.95])
    arms=[ARMS[0],ARMS[2]];colors=[BLUE,RUST];per=s["lasso_performance"].query("test_set=='REF baseline eligible'")
    for i,(arm,col) in enumerate(zip(arms,colors)):
        a=fig.add_subplot(gs[0,i]);panel(a,"ab"[i],["Hospital ICD eligibility","REF and metabolic screening"][i])
        z=s["lasso_roc"].query("arm==@arm and test_set=='REF baseline eligible'")
        perf=per.query("arm==@arm").set_index("metric").estimate; stat=s["lasso_status"].set_index("arm").loc[arm]
        a.plot(z.FPR,z.TPR,color=col,lw=2.2);a.fill_between(z.FPR,z.FPR,z.TPR,color=col,alpha=.15)
        a.plot([0,1],[0,1],ls=":",color=GRAY)
        a.text(.98,.035,f"Training n = {stat.train_N:,}\nEvents = {stat.train_events:,}\nAUC {perf['AUC']:.5f}\nHarrell C {perf['Harrell C (10 y)']:.3f}",
               va="bottom",ha="right",transform=a.transAxes,fontsize=9)
        a.set(xlim=(0,1),ylim=(0,1),xlabel="False-positive fraction",ylabel="True-positive fraction")
    a=fig.add_subplot(gs[1,0]);panel(a,"c","Paired comparison of training rules")
    z=s["lasso_differences"]
    z=z[(z.layer=="prot_met")&(z.test_set=="REF baseline eligible")&(z.metric=="AUC")&(z.arm==ARMS[2])].set_index("reference").loc[[ARMS[0],ARMS[1],ARMS[3]]]
    a.axvline(0,color=GRAY,lw=1)
    for i,r in enumerate(z.itertuples()):
        a.errorbar(r.difference,2-i,xerr=[[r.difference-r.lower],[r.upper-r.difference]],fmt="o",capsize=3,color=[RUST,TEAL,BLUE][i])
    a.set(yticks=[2,1,0],yticklabels=["vs ICD only","vs REF alone","vs random removal"],ylim=(-.7,2.7),xlabel="Paired AUC difference (95% CI)")
    a.ticklabel_format(axis="x",style="plain",useOffset=False);a.locator_params(axis="x",nbins=5)
    b=fig.add_subplot(gs[1,1]);panel(b,"d","Selected protein coefficients")
    z=s["lasso_coefficients"].pivot(index="feature",columns="arm",values="coefficient")
    names=["NTPROBNP","GDF15","PCSK9"];x=np.arange(3)
    for j,arm in enumerate([ARMS[0],ARMS[1],ARMS[2]]):
        b.bar(x+(j-1)*.24,z.loc[names,arm],width=.22,label=["ICD","REF","REF + met"][j],color=[BLUE,"#a0aeb6",RUST][j])
    b.set(xticks=x,xticklabels=["NT-proBNP","GDF15","PCSK9"],ylabel="Standardized coefficient");b.legend(fontsize=8)
    return fig


def fig5(s):
    fig=layout(8.2);gs=fig.add_gridspec(3,2,height_ratios=[1,1,.74])
    a,b,c,d=[fig.add_subplot(gs[i,j]) for i,j in [(0,0),(0,1),(1,0),(1,1)]]
    panel(a,"a","Coverage at each match threshold")
    z=s["twin_coverage"];x=np.arange(len(z))
    for k,col,label in [("coverage",TEAL,"Participants"),("case_coverage",RUST,"Observed CAD events")]:
        a.plot(x,100*z[k],color=col,marker="o",label=label)
    a.fill_between(x,100*z.case_coverage,100*z.coverage,color=GOLD,alpha=.24)
    a.set(xticks=x,xticklabels=z.min_twins.astype(str),xlabel="Minimum matched families",ylabel="Retained (%)",ylim=(0,72))
    a.legend(fontsize=8)
    z=s["density_gradient"].query("layer=='met' and level>=0").sort_values("level")
    x=np.arange(len(z)); labels=z.count_range.str.replace(" ","").tolist()
    for ax,title,letter,k,col in [(b,"Error in all participants","b","Brier",TEAL),
                                  (c,"Error in eventual CAD cases","c","case_Brier",RUST)]:
        panel(ax,letter,title);ax.bar(x,z[k],color=col,width=.63)
        for i,v in enumerate(z[k]):ax.text(i,v+.02*z[k].max(),f"{v:.3f}",ha="center")
        ax.set(xticks=x,xticklabels=labels,ylim=(0,z[k].max()*1.19),xlabel="Baseline matched families",ylabel="Mean squared error")
    panel(d,"d","Error within risk deciles")
    tab=s["risk_by_count"].query("level>=0").pivot(index="level",columns="risk_bin",values="brier").sort_index()
    img=d.imshow(tab.values,aspect="auto",cmap="YlGnBu",vmin=0,vmax=tab.max().max())
    d.set(xticks=[0,2,4,6,9],xticklabels=[1,3,5,7,10],yticks=np.arange(4),yticklabels=labels,xlabel="Baseline risk decile",ylabel="Matched families")
    fig.colorbar(img,ax=d,orientation="horizontal",pad=.12,aspect=30,label="Ten-year Brier score")
    e=fig.add_subplot(gs[2,:]);panel(e,"e","Prediction error across six outcomes in the same low- and high-count groups")
    t=s["common_gradient"].set_index(["group","trait"])
    for j,(key,col,label) in enumerate([("Brier",TEAL,"All participants"),("case_Brier",RUST,"Eventual cases")]):
        delta=t.loc["High",key].reindex(TRAITS)-t.loc["Low",key].reindex(TRAITS)
        e.bar(np.arange(6)+(j-.5)*.34,delta,width=.33,color=col,label=label)
    e.axhline(0,lw=.7,color=GRAY);e.set(xticks=range(6),xticklabels=SHORT,ylabel="High − low error");e.legend(ncol=2,fontsize=8)
    return fig


def supplement1(s):
    fig=layout(5.4);gs=fig.add_gridspec(1,2,width_ratios=[1,1.12])
    a=fig.add_subplot(gs[0,0]);panel(a,"a","Paired record dates")
    names=["SRD","GP","Lipid Rx","ICD-10","UKB REF","Mapped FOD"]
    z=s["date_pairs"].pivot(index="row",columns="column",values="median_years").reindex(index=names,columns=names)
    heat(a,z.values,names,names,5,fmt="+.1f");a.tick_params(axis="x",rotation=50)
    b=fig.add_subplot(gs[0,1]);panel(b,"b","History discrimination by assay")
    z=s["endpoints"];axes=["met","prot"]
    mat=z.pivot(index="trait",columns="layer",values="auc").reindex(index=TRAITS,columns=axes)
    b.imshow(mat,aspect="auto",cmap="BuGn",vmin=.5,vmax=.9)
    for i,t in enumerate(TRAITS):
        for j,g in enumerate(axes):
            r=z[(z.trait==t)&(z.layer==g)].iloc[0]
            val=f"{r.auc:.3f}" if np.isfinite(r.auc) else "NE"
            b.text(j,i,f"{val}\n{int(r.pos)}/{int(r.neg)}",ha="center",va="center",color="white" if r.auc>.78 else INK)
    b.set(yticks=range(6),yticklabels=SHORT,xticks=[0,1],xticklabels=["Metabolites","Proteins"])
    return fig


def supplement2(s):
    fig=layout(4.4);gs=fig.add_gridspec(1,2,width_ratios=[1.25,1])
    a=fig.add_subplot(gs[0,0]);panel(a,"a","Measured biochemical families")
    z=s["pathway_nodes"].reindex([0,1,2,3,4,5,6,7,8,9,10]);v=z.mean_z_vs_no_prior.to_numpy()
    colors=[TEAL]*3+[GOLD]*3+[PURPLE]*3+[BLUE]*2
    a.barh(np.arange(len(z)),v,color=colors);a.set(yticks=range(len(z)),yticklabels=z.display,xlabel="Prior REF minus no prior record (SD)")
    a.axvline(0,color=GRAY,lw=.9);a.invert_yaxis()
    from matplotlib.patches import Patch
    a.legend(handles=[Patch(color=col,label=label) for col,label in [(TEAL,"Lipoproteins"),(GOLD,"Glycolysis"),(PURPLE,"Ketone bodies"),(BLUE,"Aromatic amino acids")]],fontsize=7,ncol=2,loc="upper center",bbox_to_anchor=(.52,-.17))
    b=fig.add_subplot(gs[0,1]);panel(b,"b","History score and treatment")
    c=s["conditional_auc"].set_index("contrast");h=s["history_contrasts"].query("panel=='Named non-lipid analytes' and comparison=='REF prior' and subgroup=='All'").iloc[0]
    rows=[c.loc["Marginal, verified treatment"],c.loc["Within treatment"],h]
    for i,r in enumerate(rows):
        b.errorbar(r.estimate,2-i,xerr=[[r.estimate-r.lower],[r.upper-r.estimate]],fmt="o",color=[RUST,TEAL,BLUE][i],capsize=3)
    b.axvline(.5,ls=":",color=GRAY);b.set(xlim=(.45,.86),ylim=(-.8,2.8),yticks=[2,1,0],yticklabels=["All pairs","Same treatment","Non-lipid panel"],xlabel="History AUC (95% CI)")
    return fig


def supplement3(s):
    fig=layout(4.6);gs=fig.add_gridspec(1,2)
    a=fig.add_subplot(gs[0,0]);panel(a,"a","Metabolic screening beyond REF")
    z=s["paired_screens"]; z=z[(z.arm==ARMS[2])&(z.reference==ARMS[1])&(z.metric=="AUC")]
    for j,(group,col,name) in enumerate([("REF baseline eligible",TEAL,"REF eligible"),("All ICD eligible",RUST,"ICD eligible")]):
        q=z[z.test_set==group].set_index("trait").reindex(TRAITS)
        a.errorbar(q.difference,np.arange(6)+(j-.5)*.22,xerr=[q.difference-q.lower,q.upper-q.difference],fmt="o",ms=4,capsize=2,color=col,label=name)
    a.locator_params(axis="x",nbins=4);a.axvline(0,color=GRAY,lw=.8);a.set(yticks=range(6),yticklabels=SHORT,ylim=(6.5,-.6),xlabel="Paired change in protein-model AUC");a.legend(fontsize=8,loc="lower left")
    b=fig.add_subplot(gs[0,1]);panel(b,"b","Additional training exclusions")
    z=s["screen_counts"];z=z[z.arm==ARMS[2]].set_index("trait").reindex(TRAITS)
    b.barh(np.arange(6),z.metabolic_or_random_exclusions,color=TEAL)
    for i,v in enumerate(z.metabolic_or_random_exclusions):b.text(v+.12,i,str(int(v)),va="center")
    b.set(yticks=range(6),yticklabels=SHORT,ylim=(6.5,-.6),xlim=(0,1.25*max(1,z.metabolic_or_random_exclusions.max())),xlabel="Beyond baseline REF exclusions")
    return fig


def supplement4(s):
    fig=layout(5.0);gs=fig.add_gridspec(1,2,width_ratios=[1.15,1])
    a=fig.add_subplot(gs[0,0]);panel(a,"a","Common low- and high-count groups")
    z=s["common_gradient"].set_index(["trait","group"])
    keys=["observed","Brier","case_Brier","noncase_Brier"];m=np.array([[z.at[(t,"High"),k]-z.at[(t,"Low"),k] for k in keys] for t in TRAITS])
    a.imshow(m/np.maximum(np.max(abs(m),axis=0),1e-15),aspect="auto",cmap=DIVERGE,vmin=-1,vmax=1)
    for i,j in np.ndindex(m.shape):a.text(j,i,f"{m[i,j]:+.3f}",ha="center",va="center",fontsize=8,color="white" if abs(m[i,j])>.65*np.max(abs(m[:,j])) else INK)
    a.set(yticks=range(6),yticklabels=SHORT,xticks=range(4),xticklabels=["Event rate","Brier","Case error","Noncase error"]);a.tick_params(axis="x",rotation=35)
    b=fig.add_subplot(gs[0,1]);panel(b,"b","At a common baseline risk mix")
    z=s["common_contrast"].set_index("trait").loc[TRAITS];b.axvline(0,lw=1,color=GRAY)
    b.errorbar(z.difference,np.arange(6),xerr=[z.difference-z.sim_lower,z.sim_upper-z.difference],fmt="o",capsize=3,color=TEAL)
    b.set(yticks=range(6),yticklabels=SHORT,ylim=(5.6,-.6),xlabel="Brier difference (simultaneous 95% CI)");return fig


def graphical(s):
    fig=plt.figure(figsize=(18/2.54,11/2.54),layout="constrained")
    gs=fig.add_gridspec(2,2,height_ratios=[.52,1]);top=fig.add_subplot(gs[0,:]);top.axis("off")
    z=s["date_bins"].iloc[:2];n=z.N.sum();p=z.prior.sum()
    top.text(0,.88,"Coronary history at the first hospital diagnosis",fontsize=14,weight="bold")
    top.text(0,.48,f"{int(n):,} people first recorded in hospital in year one",fontsize=10)
    top.barh(0,p/n,height=.21,color=RUST);top.barh(0,1-p/n,left=p/n,height=.21,color="#dbe5e7")
    top.text(.012,0,f"{100*p/n:.1f}% prior CAD",color="white",size=8,va="center",weight="bold");top.set(xlim=(0,1),ylim=(-.25,1.08))
    a=fig.add_subplot(gs[1,0]);panel(a,"a","Baseline history score")
    for g,col,lab in [("First-year, prior REF",RUST,"Prior CAD"),("First-year, no prior record",TEAL,"No earlier record")]:
        v=s["history_curves"].query("label==@g");a.fill_between(v.mid,0,100*v["count"]/v.N,step="mid",alpha=.5,label=lab,color=col)
    a.set(xlabel="Full-anchor score",ylabel="Participants per bin (%)",xlim=(0,1));a.legend(fontsize=8)
    b=fig.add_subplot(gs[1,1]);panel(b,"b","Error by match count")
    z=s["density_gradient"].query("layer=='met' and level>=0").sort_values("level")
    low,high=z.iloc[0],z.iloc[-1]
    for i,(col,lab) in enumerate(zip([TEAL,RUST],["All participants","Future CAD cases"])):
        key=["Brier","case_Brier"][i]; y=[low[key],high[key]]
        b.plot([0,1],y,"o-",color=col,label=lab,lw=2)
        for x,v in enumerate(y):b.text(x,v+.045,f"{v:.3f}",ha="center",fontsize=8)
    b.set(xticks=[0,1],xticklabels=["Low count","High count"],ylim=(0,1.02),xlim=(-.25,1.25),ylabel="Mean squared error");b.legend(fontsize=8,loc="center")
    return fig
