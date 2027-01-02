"""Figures from checked numerical outputs only. No reranking or silent borrowing of old tables."""
import csv
import json
import shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from rank_gradient import sha

INK="#19232b"
COOL="#17688b"
SEA="#067966"
RED="#b34627"
GREY="#60737d"
LINE="#dbe1e4"
H1LABEL={"oldest_support":"8–10 ka support","joint_ancient":"Two periods, two sources",
   "dip_1pp":"Ancient trough","return_modern_1pp":"Rebound to modern"}
H3LABEL={"any_ERV_vs_outside":"All HERV families","ERV1_vs_outside":"ERV1","ERVK_vs_outside":"ERVK",
   "ERVL_vs_outside":"ERVL","ERVL-MaLR_vs_outside":"ERVL–MaLR",
   "reduced_vs_high_retention":"Reduced retention","1kg_inside_vs_outside":"1KG tracts",
   "ygb_inside_vs_outside":"YGB tracts"}
plt.rcParams.update({"axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#a2aeb5",
    "text.color":INK,"axes.labelcolor":INK,"xtick.color":INK,"ytick.color":INK,"font.size":10,
    "axes.titleweight":"bold","axes.titlesize":11,"pdf.fonttype":42,"font.family":"DejaVu Sans"})


def draw(fig,dest,name,note):
    fig.text(.014,.028,note,fontsize=9,color=GREY,va="bottom")
    for ext in ["pdf","png"]:
        fig.savefig(dest/(name+"."+ext),dpi=230,facecolor="white",bbox_inches="tight",pad_inches=.13)
    plt.close(fig)


def title(ax,t):
    ax.set_title(t,loc="left",pad=14)
    ax.tick_params(length=3)
    ax.set_axisbelow(True)


def blank(ax,msg):
    ax.axis("off")
    ax.text(.50,.5,msg,transform=ax.transAxes,ha="center",va="center",color=GREY,wrap=True)


def forest(ax,rows,xlabel,c=COOL):
    if not rows:return blank(ax,"No eligible contrasts")
    ax.axvline(0,lw=1,ls="--",color=GREY)
    for i,(label,x,lo,hi) in enumerate(rows):
        if np.isfinite(lo) and np.isfinite(hi):
            ax.plot([lo,hi],[i,i],color=c,lw=2)
        ax.plot(x,i,"o",color=c,ms=6)
    ax.set_ylim(len(rows)-.45,-.55)
    ax.set_yticks(range(len(rows)),labels=[r[0] for r in rows])
    ax.set_xlabel(xlabel)
    ax.grid(axis="x",color=LINE,linewidth=.6)
    ax.margins(x=.12)


def h1(read,dest,m):
    a=read("H1_sample_size")
    b=read("H1_modern_sensitivity")
    fig,(ax,bx,cx)=plt.subplots(1,3,figsize=(13,4.45),gridspec_kw={"width_ratios":[1.22,1,1]})
    fig.subplots_adjust(left=.065,right=.985,bottom=.27,top=.82,wspace=.74)
    title(ax,"a   Detecting five or more carriers")
    if not a.empty and (a["rank"]==2).any():
        v=a[a["rank"]==2]
        t=np.arange(len(v))
        ax.plot(t,v.observed*100,"o-",color=GREY,label="Observed sample sizes")
        ax.plot(t,v.standardized*100,"o-",color=SEA,label=f"Equal draws of {int(v.draw.iloc[0])}")
        ax.set(ylim=(0,104),xticks=t,xticklabels=v.label, ylabel="ALT2 bases detected (%)",xlabel="Period (thousand years ago)")
        ax.tick_params(axis="x",labelsize=9)
        ax.grid(axis="y",color=LINE,lw=.6)
        ax.legend(frameon=False,loc="lower left",fontsize=9)
    else:blank(ax,"Equal-size draws unavailable")
    title(bx,"b   Matched ALT1 comparison")
    forest(bx,[(H1LABEL.get(x.endpoint,x.endpoint),x.estimate,x.ci_low,x.ci_high) for x in m.itertuples()],
           "ALT2 − ALT1 (percentage points)")
    title(cx,"c   Return to modern frequency")
    if not b.empty:
        v=b[(b["rank"]==2)&(b.modern_endpoint=="both_pooled_pp")]
        if len(v):
            xx=np.arange(len(v))
            high=max(1,v.modern_panel.max())
            for j,(key,color,label) in enumerate([("modern_panel",COOL,"Modern panel"),("all_three",RED,"Also in both catalogues")]):
                bars=cx.bar(xx+(j-.5)*.34,v[key],.31,color=color,label=label)
                cx.bar_label(bars,padding=2,size=9)
            cx.set(xticks=xx,xticklabels=[f">{i} pp" for i in v.threshold_pp],
                   xlabel="Minimum change on each arm",ylabel="ALT2 bases",ylim=(0,1.49*high))
            cx.legend(frameon=False,fontsize=9)
        else:blank(cx,"No rank-2 time series")
    else:blank(cx,"No paired modern endpoints")
    draw(fig,dest,"Fig1_History","Ancient trough uses 5–8, 2–5 and 0–2 ka. Modern rebound uses 5–8 ka, 0–2 ka and modern samples.\nIntervals show 95% chromosome jackknife limits where estimable. Detection rates depend on sampling and imputation.")


def candidates(read,dest):
    """Observed trajectories selected by the explicit minimum-arm criterion."""
    z=read("H1_priorities")
    if z.empty:return
    z=z.sort_values(["minimum_change_pp","chrom","pos"],ascending=[False,True,True]).head(3)
    fig,axes=plt.subplots(1,len(z),figsize=(4.15*len(z),4.25),squeeze=False)
    fig.subplots_adjust(left=.18 if len(z)==1 else .075,right=.98,bottom=.31,top=.8,wspace=.36)
    for j,(ax,r) in enumerate(zip(axes.flat,z.itertuples())):
        title(ax,f"{r.chrom}:{r.pos:,}   {r.ref}>{r.base}  (ALT{r.rank})")
        values=[r.oldest_pct,r.early_pct,r.middle_pct,r.recent_pct,r.modern_pct]
        ax.plot(range(5),values,"o-",lw=1.9,color=COOL,markersize=5)
        ax.scatter(4.45,r.AF*100,marker="s",color=SEA,zorder=3,s=30)
        ax.scatter(4.9,r.peer_AF*100,marker="D",color=RED,zorder=3,s=24)
        ax.set(xticks=[0,1,2,3,4.4],xticklabels=["8–10","5–8","2–5","0–2","Modern"],
               xlabel="Period (thousand years ago)",xlim=(-.3,5.28))
        ax.grid(axis="y",color=LINE,lw=.6)
        ax.set_ylim(bottom=0)
        if not j:ax.set_ylabel("Allele frequency (%)")
    if len(z)==1:
        note="Circles • dated and modern panel\\nSquare • gnomAD    Diamond • All of Us\\nSelected trajectories, descriptive only."
    else:
        note=("Circles show dated and modern panel frequencies. Green squares and orange diamonds show overall gnomAD and All of Us frequencies.\\n"
              "Examples ranked by the minimum change across both arms and all modern endpoints. Selection on the observed changes limits inference.")
    draw(fig,dest,"Fig1b_Candidates",note.replace("\\n","\n"))


def h2(read,dest,m):
    fig,(ax,bx)=plt.subplots(1,2,figsize=(10.4,4.25))
    fig.subplots_adjust(left=.19,right=.97,top=.82,bottom=.30,wspace=.54)
    title(ax,"a   Higher-scoring candidate observed as ALT2")
    title(bx,"b   Difference between matched groups")
    if len(m):
        r=m.iloc[0]
        for i,(value,color) in enumerate([(r.left,COOL),(r.right,SEA)]):
            ax.plot(value,i,"o",ms=8,color=color)
            ax.text(value,i-.19,f"{value:.3f}%",ha="center",va="bottom",color=color,fontweight="bold")
        pad=max(2,abs(r.left-50),abs(r.right-50))*1.46
        ax.set(yticks=[0,1],yticklabels=["Higher closer to ALT1","Lower closer to ALT1"],ylim=(1.48,-.62),
               xlabel="Matched probability (%)",xlim=(50-pad,50+pad))
        ax.grid(axis="x",color=LINE)
        ax.axvline(50,color=GREY,lw=.8,ls="--")
        forest(bx,[("Higher closer\n− lower closer",r.estimate,r.ci_low,r.ci_high)],"Difference (percentage points)",SEA)
        label=f"{r.estimate:+.3f} pp"
        if pd.notna(r.ci_low):label+=f"   [{r.ci_low:+.3f}, {r.ci_high:+.3f}]"
        bx.text(.50,.76,label,transform=bx.transAxes,ha="center",fontsize=10)
        bx.text(.50,.16,f"Matched weight {r.weight:,.0f}    P = {fmt(r.p)}",transform=bx.transAxes,ha="center")
    else:
        for axis in [ax,bx]:blank(axis,"No common support for candidate comparison")
    draw(fig,dest,"Fig2_Affinity","Candidates share the same locus. Their AVI PHRED distances to ALT1 define the groups. Positive differences favour affinity.\nIntervals show 95% chromosome jackknife limits where estimable. AVI describes predicted impact magnitude.")
    s=read("H2_signed")
    if len(s):
        fig,ax=plt.subplots(figsize=(8.1,4.0))
        fig.subplots_adjust(left=.37,right=.95,bottom=.31,top=.83)
        title(ax,"Signed molecular profiles")
        forest(ax,[(f"ALT{int(r.rank)}  "+("vs REF" if r.contrast=="closer_to_ALT1" else "vs unused base"),
                     r.estimate,r.lo,r.hi) for r in s.itertuples()],"Mean distance advantage (scaled RMS)",SEA)
        draw(fig,dest,"Fig2b_Signed","Positive values indicate greater proximity to ALT1. Only complete four-base profiles enter this analysis.")


def h3(read,dest,m):
    x=read("H3_regions")
    order=[k for k in H3LABEL if k in set(m.endpoint)]
    fig,(ax,bx)=plt.subplots(1,2,figsize=(10.6,1.9+max(5,len(order))*.6))
    fig.subplots_adjust(left=.19,right=.965,bottom=.23,top=.85,wspace=.38)
    for i,(a,measure,heading) in enumerate([(ax,"same_extra_1e4","a   Shared extra base at AF ≥ 0.01%"),
                                           (bx,"same_extra_1e3","b   Shared extra base at AF ≥ 0.1%")]):
        title(a,heading)
        y=x[x.measurement==measure].set_index("comparison")
        rows=[]
        for k in order:
            r=y.loc[k] if k in y.index else None
            rows.append((H3LABEL[k] if i==0 else "",*(np.array([r.estimate,r.lo,r.hi])*1e5 if r is not None else [np.nan]*3)))
        forest(a,rows,"Difference per 100,000 matched sites",SEA if i==0 else COOL)
        a.tick_params(axis="y",length=0)
        for j,k in enumerate(order):
            s=y.loc[k,"ratio"] if k in y.index else np.nan
            a.text(1.025,j,f"{s:.3f}×" if np.isfinite(s) else "—",transform=a.get_yaxis_transform(),
                   va="center",ha="left",fontsize=9)
    draw(fig,dest,"Fig3_Context","Dots show exposed minus matched control, with 95% chromosome jackknife intervals. Labels give the exposed-to-control ratio.\nControl sites lie outside the annotation. Reduced retention is compared with high retention within the same HERV family.")


def fmt(x):
    return f"{x:.3g}" if np.isfinite(x) else "NA"


def narrative(read,m,manifest):
    src=manifest["source"]
    text=["# Third and fourth alleles in human variation","",
      "GRCh38 autosomal SNVs. REF is fixed. ALT1, ALT2 and ALT3 are ordered by positive modern allele frequency. "
      "Allele3 denotes ALT2 plus ALT3. Their ranks are held fixed through time.",""]
    if src=="archived_tables":
        text+=["**Archived analysis.** Recounted carrier support and paired time series. Matched effects and their uncertainty come from the previous exported analyses. The modern rebound comparison against matched ALT1 requires genotypes. No raw genomes were read.",""]
    else:
        p=manifest["parameters"]
        text+=["**Chromosome scan.** "+", ".join(p["chromosomes"])+". "+("Partial genome." if p["partial"] else "All autosomes."),"",
               "Masks and annotation availability are recorded in manifest.json. Sparse rows are descriptive.",""]
    text+=["## H1 · Ancient support and frequency rebound",""]
    s=read("H1_support")
    if len(s):
        for r in s[s.panel.eq("shared")].itertuples():
            text+=[f"- ALT{r.rank} had support in both early periods for {r.joint:,} of {r.joint_n:,} evaluable bases. {r.sustained:,} of {r.sustained_n:,} also had five or more carriers in each subsequent period."]
        text+=["","Each early period requires at least five carriers in two or more regions and at least two carriers per sequencing source. These imputed genotypes establish panel support. Recurrent mutation, imputation and changes in population composition limit inference about origin.",""]
        v=read("H1_modern_sensitivity")
        if len(v):
            for r in v[(v.threshold_pp==1)&(v["rank"]==2)].itertuples():
                text+=[f"At {r.n:,} paired sites, {r.modern_panel:,} ALT2 frequencies fell by >1 percentage point from 5–8 to 0–2 ka and rose by >1 point to the modern panel. {r.all_three:,} also met both criteria using both {r.modern_endpoint.replace('_pp','').replace('both_','')} catalogue frequencies. These are descriptive counts in a selected subset.",""]
        if len(read("H1_priorities")):
            text+=["H1_priorities.tsv intersects early support with the three modern endpoints. These candidates were selected on their observed changes. Global catalogue frequencies can differ because of ancestry.",""]
        text+=["H1_carrier_screen uses the larger of two one-sided Fisher P values for a decline and a rise in carrier prevalence, with BH across both ranks. This exploratory screen is unadjusted for ancestry. Allele frequencies use separate chromosome counts.",""]
    else:text+=["Ancient genotypes were unavailable or excluded. No historical inference was made.",""]
    text+=["## H2 · Affinity to ALT1","",
      "The primary contrast tests whether the higher-scoring candidate is observed more often when its AVI PHRED is closer to ALT1, conditional on candidate identities, score bins, trinucleotide, chromosome and both ALT1 frequency bins. A positive effect favours affinity. PHRED measures magnitude. Only signed profiles support comparisons of molecular direction.",""]
    dist=read("H2_distances")
    if len(dist):
        for v in dist[(dist.statistic=="win_minus_half")&(dist.measure=="PHRED")].itertuples():
            text+=[f"Within sites ({v.contrast}), ALT2 was closer to ALT1 in {100*(v.estimate+.5):.2f}% of {v.n:,} opportunities, splitting ties equally. This comparison is descriptive.",""]
    if not len(read("H2_signed")):text+=["Signed profiles were unavailable.",""]
    text+=["## H3 · HERVs and introgressed segments","",
      "The numerator requires a shared extra nucleotide at AF ≥0.0001 in each catalogue. Denominators require the same ALT1. Matching uses 1 Mb windows, trinucleotide, ALT1 base and both ALT1 AF bins. IBDmix unions are cohort-specific genomic annotations. Overlap alone cannot establish archaic origin or mutation rate.",""]
    if len(read("H3_fourth")):
        text+=["H3_fourth.tsv requires both extra nucleotides in both catalogues. It uses a separate set of multiple comparisons to describe four-allele sites.",""]
    for ann in read("H3_annotations").itertuples():
        text+=[f"{ann.annotation} had intervals on {ann.chromosomes_with_intervals} scanned chromosomes.",""]
    if "reduced_vs_high_retention" not in set(m.endpoint):text+=["No matched contrast between low and high HERV retention was estimable.",""]
    text+=["## Primary contrasts","",
        "H1 and H2 report percentage points. H3 reports sites per 100,000 shared anchors. Confidence limits use a delete-one-chromosome jackknife. BH correction covers all primary contrasts with a finite P value in this run. The status field describes data support.","",
        "| Hypothesis | Endpoint | Left | Right | Difference | 95% CI | P | BH q |",
        "|---|---|---:|---:|---:|---:|---:|---:|"]
    for r in m.itertuples():
        label={**H1LABEL,**H3LABEL,"ALT1_affinity":"ALT1 affinity"}.get(r.endpoint,r.endpoint)
        ci=f"{r.ci_low:+.3f} to {r.ci_high:+.3f}" if np.isfinite(r.ci_low) else "NA"
        text+=[f"| {r.hypothesis} | {label} | {r.left:.3f} | {r.right:.3f} | {r.estimate:+.3f} | {ci} | {fmt(r.p)} | {fmt(r.q)} |"]
    return "\n".join(text)+"\n"


def render(results,dest):
    manifest=json.loads((results/"manifest.json").read_text())
    if manifest["source"] not in ("archived_tables","chromosome_scans"):raise ValueError("Unknown inputs")
    files=manifest["files"]
    if not {"Coverage.tsv","Main_Results.tsv"}<=set(files):raise ValueError("Incomplete outputs")
    fig=dest/"Figures";fig.mkdir()
    source=dest/"Source_Data";source.mkdir()
    for name,value in files.items():
        path=results/name
        if name!=path.name or path.suffix!=".tsv" or sha(path)!=value:raise ValueError("Changed table "+name)
        if name in ("Coverage.tsv","Main_Results.tsv","H1_support.tsv","H1_priorities.tsv","H1_modern_sensitivity.tsv",
                    "H2_distances.tsv","H2_signed.tsv","H3_coverage.tsv","H3_fourth.tsv","ChromosomeQC.tsv"):
            shutil.copyfile(path,dest/name)
        with path.open(newline="") as fh,(source/(path.stem+".csv")).open("w",newline="") as out:
            csv.writer(out,lineterminator="\n").writerows(csv.reader(fh,delimiter="\t"))
    shutil.copyfile(results/"manifest.json",dest/"manifest.json")
    def read(key):
        return pd.read_table(results/(key+".tsv")) if key+".tsv" in files else pd.DataFrame()
    m=read("Main_Results")
    if m.duplicated(["hypothesis","endpoint"]).any():raise ValueError("Duplicate primary endpoint")
    cov=read("Coverage")
    counts=m.hypothesis.value_counts()
    if len(cov)!=3 or any(v.estimated!=counts.get(v.hypothesis,0) for v in cov.itertuples()):
        raise ValueError("Coverage and contrast tables differ")
    for tag,func in [("H1",h1),("H2",h2),("H3",h3)]:
        rows=m[m.hypothesis==tag]
        if len(rows):func(read,fig,rows)
    candidates(read,fig)
    (dest/"Results.md").write_text(narrative(read,m,manifest))
