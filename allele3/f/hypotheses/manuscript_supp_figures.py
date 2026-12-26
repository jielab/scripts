"""Render the eight manuscript supplementary figures from the paper/ng TSV archive."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


BLUE, ORANGE, GREEN, GRAY = "#24638A", "#AC572C", "#337B68", "#606A75"
BANDS = ["01_05", "05_10", "10_20", "20_30", "30_40", "40_50"]
BAND_LABELS = ["1–5", "5–10", "10–20", "20–30", "30–40", "40–50"]
GROUPS = [("ALL", "Pooled", BLUE), ("AFR", "AFR", ORANGE)]


def save(fig, out, number):
    for suffix in ("png", "pdf"):
        fig.savefig(out / f"FigS{number}.{suffix}", dpi=300, bbox_inches="tight", pad_inches=.12)
    plt.close(fig)


def axes(count, width=7, height=3.6, sharey=False):
    fig, axs = plt.subplots(1, count, figsize=(width, height), sharey=sharey, layout="constrained", squeeze=False)
    for label, ax in zip("abcd", axs[0]):
        ax.text(0, 1.10, label, transform=ax.transAxes, weight="bold", fontsize=13)
    return fig, axs[0]


def forest(ax, data, pos, color, label=None):
    point = data.estimate.to_numpy()
    ax.errorbar(point, pos, xerr=[point - data.ci_low.to_numpy(), data.ci_high.to_numpy() - point],
                fmt="o", color=color, ms=4, lw=1.05, capsize=2.2, label=label)


def catalogue_thresholds(tables, out):
    data = pd.read_table(tables / "each/T1_scan_counts.tsv").query("population == 'ALL'")
    fig, axs = axes(2, sharey=True)
    for ax, group, title, color in zip(axs, ["gnomad","allofus"], ["gnomAD","All of Us"], [BLUE,ORANGE]):
        part = data[data.target.eq(group)].sort_values("threshold")
        labels = ["≥1","≥2","≥5","≥10"] if group == "gnomad" else [">0","≥10⁻⁵","≥10⁻⁴","≥10⁻³"]
        ax.plot(range(4), part.multi_alt_sites / 1e6, marker="o", color=color)
        ax.set_yscale("log")
        ax.set_ylim(.15, 180)
        ax.set_xticks(range(4), labels)
        ax.set_xlabel("Threshold per ALT (" + ("AC" if group=="gnomad" else "AF") + ")")
        ax.set_title(title)
        ax.grid(axis="y", which="major")
    axs[0].set_ylabel("Positions with ≥2 ALTs (millions, log scale)")
    save(fig,out,1)


def pooling(tables, out):
    data = pd.read_table(tables / "population/sampling.tsv")
    fig, ax = plt.subplots(figsize=(7,3.75), layout="constrained")
    for band, label, color, symbol in [("1","1",GRAY,"s"),("2-5","2–5",ORANGE,"o"),("6-20","6–20",BLUE,"^"),("21+","≥21",GREEN,"D")]:
        group = data[data.partner_AC_band.eq(band)].sort_values("rarer_AC")
        x = group.rarer_AC.to_numpy()
        y = 100 * group.excess_over_upper
        ax.errorbar(x,y,yerr=[y-100*group.ci_low,100*group.ci_high-y],label=label,marker=symbol,
                    ms=4.6,capsize=2,lw=1.15,color=color)
    ax.set_xticks(range(1,11))
    ax.set_xlabel("Rarer ALT count")
    ax.set_ylabel("Excess above upper expectation (pp)")
    ax.legend(title="Partner ALT count",ncol=4,frameon=False,loc="lower right")
    ax.grid(axis="y")
    ax.axhline(0,color=GRAY,lw=.7)
    save(fig,out,2)


def common_support(tables, out):
    data = pd.read_table(tables / "support.tsv").query("design == 'dose' and impact == 'all'")
    raw = pd.read_table(tables / "raw.tsv")
    fig, axs = axes(2,sharey=True)
    for ax, (group, label, _) in zip(axs,GROUPS):
        s = data[data.population.eq(group)].set_index("band").loc[BANDS]
        r = raw[raw.population.eq(group)].set_index("band").loc[BANDS]
        for numerator, denominator, desc, color, symbol in [
            (s.tested,r.tested,"Anchors",GRAY,"s"),
            (s.exactly_one,r.extra_one,"One extra",BLUE,"o"),
            (s.both,r.extra_two,"Both extra",ORANGE,"D")]:
            pct = numerator.div(denominator.where(denominator.gt(0))).mul(100)
            ax.plot(range(6),pct,marker=symbol,label=desc,ms=4,lw=1.2,color=color)
        ax.set_xticks(range(6),BAND_LABELS,rotation=30)
        ax.set_ylim(-4,104)
        ax.set_title(label)
        ax.set_xlabel("Anchor MAF (%)")
        ax.grid(axis="y")
    axs[0].set_ylabel("Retained on six-band support (%)")
    axs[1].legend(frameon=False,loc="center left",fontsize=8)
    save(fig,out,3)


def conditional_fractions(tables, out):
    effects = pd.read_table(tables / "dose.tsv").query("design == 'dose' and measure == 'risk' and impact == 'all'")
    counts = pd.read_table(tables / "support.tsv").query("design == 'dose' and impact == 'all'")
    fig, axs = axes(2,sharey=True)
    for ax,(group,label,color) in zip(axs,GROUPS):
        x = effects[effects.population.eq(group)].pivot(index="band",columns="endpoint",values="estimate").loc[BANDS]
        s = counts[counts.population.eq(group)].set_index("band").loc[BANDS]
        pct = 100*x.both/x["any"]
        ax.bar(range(6),pct,color=color,width=.62)
        ax.set_xticks(range(6),BAND_LABELS,rotation=30)
        for i,(value,n) in enumerate(zip(pct,s.both)):
            ax.annotate(str(n),(i,value),xytext=(0,4),textcoords="offset points",ha="center",fontsize=8)
        ax.set_ylim(0,13.6)
        ax.set_xlabel("Anchor MAF (%)")
        ax.set_title(label)
        ax.grid(axis="y")
    axs[0].set_ylabel("Both extras among any extra (%)")
    save(fig,out,4)


def calibration(tables, out):
    data = pd.read_table(tables / "calibration.tsv")
    fig, axs = axes(2)
    for group,label,color in GROUPS:
        for score,style,mark in [("PHRED","-","o"),("SPLICE","--","s")]:
            part=data[data.population.eq(group) & data.score.eq(score)].set_index("strata").loc[
                ["context_change","context_change_MAF","context_change_MAF_AN"]]
            for ax,field in zip(axs,["retained_pct","half_width_pp"]):
                ax.plot(range(3),part[field],color=color,linestyle=style,marker=mark,ms=4,lw=1.35,
                        label=label+" "+("splice" if score=="SPLICE" else score))
    for ax,title in zip(axs,["Support","Uncertainty"]):
        ax.set_xticks(range(3),["Context\n+ change","+ MAF","+ AN"])
        ax.set_xlabel("Calibration strata")
        ax.set_title(title)
        ax.grid(axis="y")
    axs[0].set_ylim(0,105)
    axs[0].set_ylabel("Observed choices retained (%)")
    axs[1].set_ylim(0,35)
    axs[1].set_ylabel("95% interval half-width (pp)")
    axs[1].legend(frameon=False,loc="upper left",fontsize=8)
    save(fig,out,5)


def score_geometry(tables, out):
    geo = pd.read_table(tables / "each/T8b_matched_alt_similarity.tsv")
    geo = geo[geo.sensitivity.eq("exclude_mask")]
    two = geo[geo.metric.eq("normalized_extra_ALT_distance_to_top_minus_unreported")]
    three = pd.read_table(tables / "weak_pairs.tsv")
    fig, axs = axes(2,width=7.2,height=3.45,sharey=True)
    order=[("gnomad","ALL"),("gnomad","AFR"),("allofus","ALL"),("allofus","AFR")]
    for ax,frame,title in zip(axs,[two,three],["Two reported ALTs","Three reported ALTs"]):
        for scale,color,offset in [("PHRED",BLUE,-.11),("SPLICE",ORANGE,.11)]:
            part=frame[frame.scale.eq(scale)].set_index(["target","population"]).loc[order]
            forest(ax,part,np.arange(4)+offset,color,scale if scale=="PHRED" else "Splice")
        ax.set_xlim(-.041,.016)
        ax.axvline(0,color=GRAY,lw=.8,ls="--")
        ax.set_title(title)
        ax.grid(axis="x")
        ax.set_xlabel("Normalized distance contrast")
    axs[0].set_yticks(range(4),["gnomAD pooled","gnomAD AFR","All of Us pooled","All of Us AFR"])
    axs[0].set_ylim(3.6,-.7)
    axs[1].legend(frameon=False,fontsize=8,loc="upper right")
    save(fig,out,6)


def repeat_families(tables, out):
    data = pd.read_table(tables / "erv_support.tsv")
    regs=["ERV1","ERVK","ERVL","ERVL-MaLR"]
    fig, axs = axes(2,sharey=True)
    for ax, target, title in zip(axs,["gnomad","allofus"],["gnomAD","All of Us"]):
        for universe,color,offset in [("Native",GRAY,-.11),("Shared",BLUE,.11)]:
            part = data[data.target.eq(target) & data.universe.eq(universe)].set_index("region").loc[regs]
            forest(ax,part.rename(columns={"oe":"estimate"}),np.arange(4)+offset,color,universe)
        ax.set_xlim(.67,1.32)
        ax.axvline(1,color=GRAY,lw=.8,ls="--")
        ax.set_xlabel("Observed / expected")
        ax.set_title(title)
        ax.grid(axis="x")
    axs[0].set_yticks(range(4),regs)
    axs[0].set_ylim(3.6,-.7)
    axs[1].legend(frameon=False,fontsize=8,loc="upper right")
    save(fig,out,7)


def ancient_panel(tables, out):
    pca=pd.read_table(tables / "each/S1_pca_counts.tsv").query("cohort == 'ancient'")
    coverage=pd.read_table(tables / "each/S23_ancient_coverage.tsv").query("level == 'family' and family in ['ERV1','ERVK']")
    fig, axs=axes(2,width=7.1,height=3.5)
    axs[0].bar(pca.age_from_bp/1000+.5,pca.n_plotted,width=.86,color=BLUE)
    axs[0].set_xlabel("Age (thousands of years BP)")
    axs[0].set_ylabel("Ancient records plotted")
    axs[0].set_title("Ancient PCA sample")
    axs[0].set_xticks(range(0,21,5))
    ratio=coverage.pivot(index=["family","group"],columns="metric",values="value")
    for group,color,offset in [("case",BLUE,-.19),("control",GRAY,.19)]:
        part=ratio.xs(group,level="group").loc[["ERV1","ERVK"]]
        axs[1].bar(np.arange(2)+offset,100*part.any_HQ_exact_ALT_sites/part.catalog_sites,
                   width=.35,color=color,label=group.capitalize())
    axs[1].set_xticks(range(2),["ERV1","ERVK"])
    axs[1].set_ylim(0,20)
    axs[1].set_ylabel("Catalogue sites with HQ ALT (%)")
    axs[1].set_title("Ancient ALT representation")
    axs[1].legend(frameon=False,fontsize=8,ncol=2)
    for ax in axs:
        ax.grid(axis="y")
    save(fig,out,8)


def build(ng_root, out):
    tables = Path(ng_root) / "tables"
    out = Path(out)
    out.mkdir(parents=True,exist_ok=True)
    with plt.rc_context({"font.family":"DejaVu Sans","font.size":9.4,"axes.titlesize":10,
                         "axes.spines.right":False,"axes.spines.top":False,"axes.axisbelow":True,
                         "grid.color":"#e2e5e6","grid.linewidth":.6,"pdf.fonttype":42,"ps.fonttype":42}):
        catalogue_thresholds(tables,out)
        pooling(tables,out)
        common_support(tables,out)
        conditional_fractions(tables,out)
        calibration(tables,out)
        score_geometry(tables,out)
        repeat_families(tables,out)
        ancient_panel(tables,out)


if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ng-root",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    a=parser.parse_args()
    build(a.ng_root,a.out)
