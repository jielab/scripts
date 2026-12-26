#!/usr/bin/env python3
"""Render the submission figures from collected paper tables and the step-5 chromosome shards."""

# Reproduce the genome and population-history figures from published paper tables.
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

COHORTS = ['gnomad','allofus']
NAMES = ['gnomAD','All of Us']
COLORS = ['#245781','#c06b36']
FAMILIES = ['ERV1','ERVK','ERVL','ERVL-MaLR']
REGIONS = ['C','E','N','SE','SW']


def render(root, out):
    def read(name):
        return pd.read_table(root/(name+'.tsv'))
    def axis(ax,letter,title):
        ax.set_title(letter+'   '+title,loc='left',fontweight='bold',fontsize=10,pad=11)
        ax.spines[['top','right']].set_visible(False)
        ax.tick_params(labelsize=8)
    def save(fig,name,tables):
        for ext in ('png','pdf'):
            fig.savefig(out/(name+'.'+ext),dpi=360,bbox_inches='tight',pad_inches=.12)
        plt.close(fig)
        with pd.ExcelWriter(out/(name+'.out.xlsx')) as w:
            for sheet,frame in tables.items():
                frame.to_excel(w,sheet_name=sheet,index=False)
    def interval(ax,x,y,lo,hi,col,marker='o'):
        ax.errorbar(x,y,xerr=[np.asarray(x)-lo,hi-np.asarray(x)],fmt=marker,ms=4,capsize=2,color=col,lw=1.25)
    out.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.size':8,'font.family':'DejaVu Sans','axes.edgecolor':'#82909a','pdf.fonttype':42})
    counts=read('T1b_base_evidence').query("population=='ALL'").set_index('target').loc[COHORTS]
    shared=read('T8_matched_cohort_enrichment').query("population=='ALL' and outcome=='multi_ALT' and sensitivity=='exclude_mask' and region in @FAMILIES")
    ends=read('T6c_boundary_validation').query("validation_threshold==5").copy()
    ranks=read('T8b_matched_alt_similarity').query("population=='ALL' and sensitivity=='exclude_mask' and metric=='normalized_weak_pair_distance_minus_other_pairs' and scale in ['PHRED','SPLICE']")
    fig,axs=plt.subplots(2,2,figsize=(8.3,6.0),layout='constrained')
    a,b,c,d=axs.ravel()
    axis(a,'a','Nucleotides reported at each site')
    x=np.arange(3)
    for j,(tar,name,col) in enumerate(zip(COHORTS,NAMES,COLORS)):
        vals=counts.loc[tar,['one_observed_alt_sites','two_observed_alt_sites','three_observed_alt_sites']].to_numpy(dtype=float)/1e6
        a.bar(x+(j-.5)*.34,vals,.32,color=col,label=name)
    a.set_yscale('log');a.set_ylim(.75,1700);a.set_ylabel('Sites (millions, log scale)');a.set_xticks(x,['One ALT','Two ALTs','Three ALTs']);a.legend(frameon=False)
    axis(b,'b','Repeat families on shared sites')
    for j,(tar,name,col) in enumerate(zip(COHORTS,NAMES,COLORS)):
        z=shared[shared.target==tar].set_index('region').loc[FAMILIES]
        interval(b,z.oe,np.arange(4)+(j-.5)*.23,z.ci_low,z.ci_high,col,['o','s'][j])
    b.axvline(1,color='.66',ls='--',lw=1);b.set_yticks(range(4),FAMILIES);b.invert_yaxis();b.set_xlabel('Observed / expected multi-ALT sites')
    axis(c,'c','Enrichment inside annotated repeat ends')
    for i,r in enumerate(ends.itertuples()):
        interval(c,[r.validation_local_ratio],[i],np.array([r.validation_ci_low]),np.array([r.validation_ci_high]),'#336c69')
    c.set_yticks(range(4),[r.family+' '+r.boundary.replace('p','′') for r in ends.itertuples()]);c.invert_yaxis();c.axvline(1,color='.66',ls='--',lw=1);c.set_xlabel('Window / flank O/E on held-out autosomes')
    axis(d,'d','Two lower-frequency ALTs at three-ALT sites')
    for j,(tar,name,col) in enumerate(zip(COHORTS,NAMES,COLORS)):
        z=ranks[ranks.target==tar].set_index('scale').loc[['PHRED','SPLICE']]
        interval(d,100*z.estimate,np.arange(2)+(j-.5)*.20,100*z.ci_low,100*z.ci_high,col,['o','s'][j])
    d.axvline(0,color='.66',ls='--',lw=1);d.set_yticks([0,1],['AVI','Splicing']);d.set_ylim(1.55,-.55);d.set_xlabel('Pair-distance contrast (% of score range)')
    thresholds=read('T1_scan_counts').query("population=='ALL'").sort_values(['target','threshold'])
    thresholds['sites_in_interval']=thresholds.multi_alt_sites-thresholds.groupby('target').multi_alt_sites.shift(-1,fill_value=0)
    thresholds['next_threshold_exclusive']=thresholds.groupby('target').threshold.shift(-1)
    thresholds['percent_of_multi_ALT']=100*thresholds.sites_in_interval/thresholds.groupby('target').multi_alt_sites.transform('max')
    if (thresholds.sites_in_interval<0).any():raise ValueError('Nonmonotonic multi-ALT counts')
    save(fig,'Fig1',{'second_ALT_spectrum':thresholds,'a_occupancy':counts.reset_index(),'b_ERVs':shared,'c_ends':ends,'d_three_ALTs':ranks})

    pop=read('S14_population_patterns').copy()
    pop['pooling_pct']=100*pop.observed_between_population_only_sites/(pop.observed_between_population_only_sites+pop.observed_within_population_multi_ALT_sites)
    pop['reversal_pct']=100*pop.af_rank_reversal_sites/pop.af_rank_comparable_sites
    pts=read('S1_pca_points')
    m=read('S24_herv_time_models').query("family=='ERV1' and partition=='tail' and role=='secondary' and membership_scope=='nonoverlap_main' and status=='estimated'").set_index('region')
    if not m.index.is_unique or set(m.index)!=set(REGIONS+['all']) or m.loc[REGIONS].n.sum()!=m.loc['all','n'] or m.n_fixed_pairs.nunique()!=1:
        raise ValueError('Expected the same fixed panel in five disjoint regions and their union')
    regional=[]
    for omitted in ['none',*REGIONS]:
        z=m.loc[[r for r in REGIONS if r!=omitted]]
        est=z.estimate.mean()*100; se=np.sqrt(np.sum(z.se**2))*100/len(z)
        regional.append([omitted,len(z),int(z.n.sum()),est,se,est-norm.ppf(.975)*se,est+norm.ppf(.975)*se])
    equal=pd.DataFrame(regional,columns=['region_omitted','regions','people','pp_per_kyr','se','low','high'])
    equal.to_csv(out/'regional_time.tsv',sep='\t',index=False)
    fig=plt.figure(figsize=(8.3,6.45),layout='constrained');g=fig.add_gridspec(2,2)
    a=fig.add_subplot(g[0,0]);b=fig.add_subplot(g[0,1]);c=fig.add_subplot(g[1,0],projection='3d');d=fig.add_subplot(g[1,1])
    axis(a,'a','Multi-ALT status seen only after pooling');axis(b,'b','Frequency order switches between groups')
    sel=pop[pop.chrom.isin([f'chr{i}' for i in range(1,23)])].copy()
    for j,(tar,name,col) in enumerate(zip(COHORTS,NAMES,COLORS)):
        zz=sel[sel.target==tar]; x=zz.chrom.str[3:].astype(int)
        for ax,k in [(a,'pooling_pct'),(b,'reversal_pct')]:
            ax.scatter(x,zz[k],color=col,s=13,marker=['o','s'][j],label=name)
            ax.axhline(pop[(pop.target==tar)&(pop.chrom=='all_chromosomes')][k].item(),color=col,ls='--',lw=.9)
            ax.set_xticks([1,5,10,15,20,22]);ax.set_xlabel('Autosome')
    a.set_ylabel('Pooling-only / resolved sites (%)');b.set_ylabel('Rank reversal / comparable sites (%)');a.legend(frameon=False,fontsize=8,loc='center right')
    c.set_title('c   Genetic variation and sample age',loc='left',fontweight='bold',fontsize=10)
    for gr,col in [('ancient','#317e78'),('modern','#c06b36')]:
        v=pts[pts.cohort==gr]; c.scatter(v.pc1,v.pc2,v.age_bp/1000,c=col,s=2 if gr=='ancient' else 4,alpha=.45,linewidths=0,rasterized=True)
    c.set(xlabel='PC1',ylabel='PC2',zlabel='Age (kyr BP)');c.tick_params(labelsize=6,pad=0);c.view_init(21,-59);c.zaxis.labelpad=0
    axis(d,'d','Secondary ALT dosage at ERV1 tails')
    labels=['C','E','N','SE','SW','All people','Equal regions']
    for i,k in enumerate(REGIONS+['all']):
        r=m.loc[k];interval(d,[100*r.estimate],[i],np.array([100*r.ci_low]),np.array([100*r.ci_high]),'#245781' if k=='all' else '#59747a')
    r=equal.iloc[0];interval(d,[r.pp_per_kyr],[6],np.array([r.low]),np.array([r.high]),'#c06b36','s')
    d.set_yticks(range(7),labels);d.invert_yaxis();d.axvline(0,color='.66',ls='--',lw=1);d.set_xlabel('Case minus control (pp per millennium)')
    save(fig,'Fig2',{'a_b_groups':pop,'c_PC_age':pts,'d_regional_models':m.reset_index(),'d_equal_regions':equal})


# Figures
import fcntl
import os
import subprocess
import sys
import tempfile

matplotlib.use("Agg")
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
if __package__:
    from .anchor_audit import BANDS, read_shards, standardized
else:
    from anchor_audit import BANDS, read_shards, standardized

BLUE, TEAL, GOLD, PLUM, INK = "#246bb4", "#008782", "#c47715", "#78539d", "#192d47"
TARGET = {"gnomad": ("gnomAD", BLUE), "allofus": ("All of Us", TEAL)}
POPS = ["ALL", "AFR"]
CHRS = [f"chr{i}" for i in range(1, 23)]
BAND_LABELS = ["1–5", "5–10", "10–20", "20–30", "30–40", "40–50"]
FAMILIES = ["ERV1", "ERVK", "ERVL", "ERVL-MaLR"]
DIVERGE = LinearSegmentedColormap.from_list("logratio", ["#326c9a", "#f8f8f5", "#c36a35"])
plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":8, "axes.titlesize":9,
    "axes.labelsize":8, "axes.edgecolor":"#8896a1", "axes.linewidth":0.7, "text.color":INK,
    "axes.labelcolor":INK, "xtick.color":INK, "ytick.color":INK, "xtick.labelsize":7,
    "ytick.labelsize":7, "axes.spines.top":False, "axes.spines.right":False,
    "legend.frameon":False, "legend.fontsize":7, "pdf.fonttype":42, "svg.fonttype":"none"})

def heading(fig, x, y, letter, title):
    fig.text(x, y, letter, fontsize=13, fontweight="bold", va="center")
    fig.text(x+0.031, y, title, fontsize=9.5, fontweight="bold", va="center")

def save(fig, out, name, sheets):
    for ext in ["pdf", "png"]:
        fig.savefig(out/f"{name}.{ext}", dpi=350, facecolor="white")
    plt.close(fig)
    with pd.ExcelWriter(out/f"{name}.out.xlsx", engine="openpyxl") as writer:
        for title, table in sheets.items():
            table.to_excel(writer, sheet_name=title, index=False)
            ws = writer.sheets[title]
            ws.freeze_panes = "A2"
            ws.auto_filter.ref = ws.dimensions

def image_grid(ax, values, rows, cols, cmap, norm, fmt, white_threshold):
    ax.imshow(values, cmap=cmap, norm=norm, aspect="auto", interpolation="nearest")
    ax.set_yticks(range(len(rows)), rows)
    ax.set_xticks(range(len(cols)), cols)
    ax.tick_params(length=0, pad=4)
    for i,j in np.ndindex(values.shape):
        v=values[i,j]
        ax.text(j,i,fmt.format(v) if np.isfinite(v) else "NA", ha="center", va="center",
                fontsize=7.3, color="white" if white_threshold(v) else INK)
    for s in ax.spines.values():
        s.set_visible(False)

def population(tables, out):
    pca = pd.read_table(tables/"S1_pca_points.tsv")
    if not np.isfinite(pca[["pc1","pc2","age_bp"]]).all().all():
        raise ValueError("Missing PC or age in PCA display")
    s = pd.read_table(tables/"S14_population_patterns.tsv")
    s["resolved"] = s.observed_between_population_only_sites + s.observed_within_population_multi_ALT_sites
    s["pooling_pct"] = 100*s.observed_between_population_only_sites/s.resolved
    s["reversal_pct"] = 100*s.af_rank_reversal_sites/s.af_rank_comparable_sites
    pooled = s[s.chrom=="all_chromosomes"].set_index("target")
    counts=pd.read_table(tables/"T1b_base_evidence.tsv").query("population=='ALL'")
    fig=plt.figure(figsize=(7.6,5.8))
    heading(fig,.025,.96,"a","Genetic structure through time")
    ax=fig.add_axes([.015,.466,.49,.445], projection="3d")
    ancient=pca[pca.cohort=="ancient"]; modern=pca[pca.cohort=="modern"]
    ax.scatter(ancient.pc1,ancient.pc2,ancient.age_bp/1000,c=ancient.age_bp/1000,cmap="viridis",
               s=1.9,alpha=.55,linewidths=0,depthshade=False,rasterized=True)
    ax.scatter(modern.pc1,modern.pc2,modern.age_bp/1000,c="#db7753",s=2.6,alpha=.7,linewidths=0,rasterized=True)
    ax.set(xlabel="PC1",ylabel="PC2",zlabel="Age (kyr BP)")
    for axis in (ax.xaxis,ax.yaxis,ax.zaxis):
        axis.set_pane_color((.965,.975,.985,1))
        axis.set_major_locator(plt.MaxNLocator(4))
        axis.labelpad=1
    ax.tick_params(pad=-1,labelsize=6.2)
    ax.view_init(23,-62)
    fig.text(.055,.423,f"{len(ancient):,} ancient     {len(modern):,} modern (orange, age zero)",fontsize=7.4)
    heading(fig,.54,.96,"b","How pooling adds an alternate base")
    ax=fig.add_axes([.57,.57,.40,.325]);ax.axis("off")
    for j,lab in enumerate(["REF","ALT 1","ALT 2","ALT 3"]):
        ax.text(.35+j*.17,.88,lab,ha="center",fontsize=6.8)
    for y,(label,bases) in zip([.65,.43,.21],[("Group 1","AC"),("Group 2","AG"),("Pooled","ACG")]):
        ax.text(.0,y,label,va="center",fontweight="bold" if label=="Pooled" else "normal")
        for j,(base,color) in enumerate(zip("ACGT",[BLUE,TEAL,GOLD,PLUM])):
            if base in bases:
                x=.35+j*.17
                ax.text(x,y,base,ha="center",va="center",fontweight="bold",color="white",
                        bbox=dict(boxstyle="circle,pad=.27",facecolor=color,edgecolor="none"))
    ax.text(0,-.02,"Illustrative nucleotide identities",fontsize=7,color="#526879")
    rank = [pooled.loc[t, "reversal_pct"] for t in TARGET]
    ax.text(0,-.22,f"ALT ranks reversed at {rank[0]:.1f}% (gnomAD) and {rank[1]:.1f}%\n(All of Us) of rank-comparable sites.",fontsize=7,color=INK)
    heading(fig,.025,.37,"c","Alternate alleles per site")
    ax=fig.add_axes([.10,.11,.345,.20])
    x=np.arange(3)
    for offset,(t,(lab,col)) in zip([-.18,.18],TARGET.items()):
        r=counts[counts.target==t].iloc[0]
        vals=np.array([r.one_observed_alt_sites,r.two_observed_alt_sites,r.three_observed_alt_sites])/1e6
        ax.bar(x+offset,vals,width=.32,color=col,label=lab)
    ax.set_yscale("log");ax.set_ylim(.7,1500)
    ax.set_yticks([1,10,100,1000],["1","10","100","1,000"])
    ax.set_xticks(x,["One","Two","Three"]);ax.set_ylabel("Positions (millions)");ax.set_xlabel("Positive ALTs per position")
    ax.legend(loc="upper right",fontsize=6.6)
    heading(fig,.50,.37,"d","Population pooling across autosomes")
    ax=fig.add_axes([.575,.11,.39,.20])
    for t,(lab,col) in TARGET.items():
        a=s[s.target==t].set_index("chrom").loc[CHRS]; x=np.arange(1,23)
        ax.scatter(x,a.pooling_pct,s=10,c=col,linewidths=0)
        ax.axhline(pooled.loc[t,"pooling_pct"],color=col,lw=.85,ls="--")
    ax.set(ylim=(41,54),ylabel="Pooling-only sites (%)",xlabel="Autosome")
    ax.set_xticks([1,5,10,15,20,22]);ax.set_yticks([42,46,50,54])
    save(fig,out,"Fig1",{"a_PC_time":pca,"c_ALT_counts":counts,"d_population":s})

def regions(tables,out):
    sel="outcome=='multi_ALT' and sensitivity=='exclude_mask' and region in @FAMILIES"
    h=pd.concat([pd.read_table(tables/file).query(sel).assign(design=design) for file,design in
                [("T8_matched_cohort_enrichment.tsv","shared"),("T2_region_enrichment.tsv","native")]])
    b=pd.read_table(tables/"T6c_boundary_validation.tsv")
    m=pd.read_table(tables/"S24_herv_time_models.tsv").query("membership_scope=='nonoverlap_main' and role=='secondary' and region=='all' and status=='estimated'")
    fig=plt.figure(figsize=(7.6,5.3))
    heading(fig,.025,.955,"a","Repeat-family occupancy depends on the comparison sites")
    ax=fig.add_axes([.17,.61,.75,.24])
    series=[]; labels=[]
    for design,pop in [("native","ALL"),("shared","ALL"),("shared","AFR")]:
        for t,(lab,_) in TARGET.items():
            r=h.query("design==@design and population==@pop and target==@t").set_index("region").loc[FAMILIES]
            series.append(r.oe.values);labels.append(lab)
    vals=np.array(series).T
    image_grid(ax,vals,FAMILIES,labels,DIVERGE,TwoSlopeNorm(vmin=.78,vcenter=1,vmax=1.23),"{:.2f}",lambda v:v>1.16 or v<.85)
    for center,lab in zip([.5,2.5,4.5],["Native sites, pooled","Shared sites, pooled","Shared sites, AFR"]):
        ax.text(center,-.81,lab,ha="center",fontweight="bold",fontsize=7.4,clip_on=False)
    for v in [1.5,3.5]:ax.axvline(v,color="white",lw=3)
    fig.text(.17,.525,"Cell values are observed / expected multi-ALT sites. Blue < 1, rust > 1.",fontsize=7)
    heading(fig,.025,.45,"b","Held-out repeat-end windows")
    ax=fig.add_axes([.13,.11,.34,.26])
    bb=b[b.validation_threshold==5].copy().reset_index(drop=True)
    for i,r in bb.iterrows():
        inward=r.start_bp if r.boundary=="5p" else -r.end_bp
        ax.barh(i,200,left=inward,height=.44,color=TEAL if r.family=="ERV1" else PLUM)
        ax.text(inward+100,i,f"{r.validation_local_ratio:.2f}×",color="white",ha="center",va="center",fontsize=7,fontweight="bold")
    ax.set_yticks(range(len(bb)),[r.family+"  "+r.boundary.replace("p","′") for r in bb.itertuples()]);ax.invert_yaxis()
    ax.set_xlim(0,780);ax.set_xticks([0,200,400,600]);ax.set_xlabel("Distance inward from annotated end (bp)")
    heading(fig,.52,.45,"c","Secondary ALTs in ancient samples")
    ax=fig.add_axes([.599,.11,.355,.26])
    parts=["head","body","tail","short_element"]
    for i,(fam,col) in enumerate([("ERV1",TEAL),("ERVK",PLUM)]):
        z=m[m.family==fam].set_index("partition"); valid=[k for k in parts if k in z.index]
        z=z.loc[valid]; x=np.array([parts.index(k) for k in valid])+(i-.5)*.20
        ax.errorbar(x,100*z.estimate,yerr=[100*(z.estimate-z.ci_low),100*(z.ci_high-z.estimate)],fmt=["o","s"][i],ms=4,lw=1.2,capsize=2,color=col,label=fam)
    ax.axhline(0,color=".65",lw=.7);ax.set_xticks(range(4),["Head","Body","Tail","Short"]);ax.set_ylabel("Paired change\n(pp per 1,000 years)");ax.legend(loc="upper right",fontsize=6.8)
    save(fig,out,"Fig2",{"a_family":h,"b_ends":b,"c_fixed_pair_models":m})

def anchors(root,out):
    cells=[]; rare=[]; estimates=[]; raw=[]
    for pop in POPS:
        x=read_shards(root/pop,"counts",CHRS)
        x["change"]=x.context.str[1]+"→"+x.anchor
        g=x.groupby(["change","MAF_bin"],as_index=False)[["tested","extra_one","extra_two"]].sum()
        g["rate"]=1e5*(g.extra_one+g.extra_two)/g.tested
        cells.append(g.assign(population=pop))
        common=standardized(x,False)
        rare.append(common.groupby(["chrom","MAF_bin"],as_index=False)[["extra_two","tested"]].sum().assign(population=pop))
        estimates.append(pd.read_table(root/pop/"estimates.tsv").assign(population=pop))
        raw.append(pd.read_table(root/pop/"rates.tsv").assign(population=pop))
    cells=pd.concat(cells);rare=pd.concat(rare);estimates=pd.concat(estimates)
    fig=plt.figure(figsize=(7.6,5.5))
    for j,(pop,letter,tag) in enumerate(zip(POPS,"ab",["Pooled catalogs","AFR stratum"])):
        left=.025+j*.497;heading(fig,left,.955,letter,tag)
        ax=fig.add_axes([left+.075,.625,.375,.255])
        rates=cells[cells.population==pop].pivot(index="change",columns="MAF_bin",values="rate").reindex(columns=BANDS)
        image_grid(ax,rates.values,rates.index,BAND_LABELS,"Blues",plt.Normalize(0,25),"{:.1f}",lambda v:v>=15)
        ax.set_xlabel("Anchor MAF (%)");ax.set_ylabel("REF → anchor")
    fig.text(.10,.523,"Any extra ALT per 100,000 eligible anchors. Both panels use the same color scale.",fontsize=7.5)
    heading(fig,.025,.455,"c","Both extra ALTs on common support")
    ax=fig.add_axes([.12,.15,.42,.225]);rows=[];labs=[]
    for pop in POPS:
        for b,lab in [(BANDS[0],"1–5"),(BANDS[-1],"40–50")]:
            z=rare[(rare.population==pop)&(rare.MAF_bin==b)].set_index("chrom").loc[CHRS]
            rows.append(z.extra_two.values);labs.append(f"{pop}  {lab}%")
    vals=np.array(rows)
    ax.imshow(vals,cmap=LinearSegmentedColormap.from_list("events",["#f1f2f5",GOLD,"#9d4d17"]),vmin=0,vmax=max(2,vals.max()),aspect="auto")
    for i,j in np.argwhere(vals>0):ax.text(j,i,str(vals[i,j]),color="white" if vals[i,j]>1 else INK,ha="center",va="center",fontsize=6.5)
    ax.set_yticks(range(4),labs);ax.set_xticks([0,4,9,14,19,21],[1,5,10,15,20,22]);ax.set_xlabel("Autosome");ax.tick_params(length=0);ax.axhline(1.5,color="white",lw=3)
    for spine in ax.spines.values():spine.set_visible(False)
    fig.text(.12,.07,"Printed counts are events. Empty tiles contain zero.",fontsize=7)
    heading(fig,.565,.455,"d","Balanced versus low MAF")
    ax=fig.add_axes([.68,.15,.28,.225])
    y=0
    for endpoint in ["any_additional","both_additional"]:
        for pop,col in zip(POPS,[BLUE,GOLD]):
            r=estimates.query("population==@pop and endpoint==@endpoint and contrast=='balanced_vs_low_MAF_all'").iloc[0]
            ax.errorbar(r.estimate,y,xerr=[[r.estimate-r.ci_low],[r.ci_high-r.estimate]],fmt="o",color=col,capsize=2.2,ms=4)
            y+=1
        y+=.45
    ax.set_xscale("log");ax.axvline(1,color=".7",lw=.8);ax.set_yticks([0,1,2.45,3.45],["Any · ALL","Any · AFR","Both · ALL","Both · AFR"]);ax.invert_yaxis()
    ax.set_xticks([.1,1,10],["0.1","1","10"]);ax.set_xlabel("Standardized risk ratio")
    save(fig,out,"Fig3",{"a_b_crude_rates":cells,"c_comparable_events":rare,"d_estimates":estimates,"all_MAF_totals":pd.concat(raw)})

def function(tables,root,out):
    metric="normalized_extra_ALT_distance_to_top_minus_unreported"
    s=pd.read_table(tables/"T8b_matched_alt_similarity.tsv").query("metric==@metric and scale in ['PHRED','SPLICE']")
    cf=pd.read_table(out/"source_data/cross_fitted_choice.tsv")
    panel=pd.read_table(root/"ALL/profile_targets.tsv").sort_values(["chrom","pos"],key=lambda v:v.str.removeprefix("chr").astype(int) if v.name=="chrom" else v)
    r=panel.iloc[0]
    fig=plt.figure(figsize=(7.6,5.55))
    heading(fig,.025,.956,"a","Freeze base identity across catalogs")
    ax=fig.add_axes([.06,.63,.40,.245]);ax.axis("off")
    ax.text(0,.96,f"GRCh38  {r.chrom}:{r.pos:,}",fontweight="bold",fontsize=9)
    for j,(role,base,col) in enumerate(zip(["REF","Anchor","Extra","Rival"],[r.ref,r.anchor,r.extra,r.rival],[BLUE,TEAL,GOLD,PLUM])):
        x=.085+.235*j;ax.text(x,.60,base,ha="center",va="center",fontsize=12,color="white",fontweight="bold",bbox=dict(boxstyle="circle,pad=.38",fc=col,ec="none"))
        ax.text(x,.33,role,ha="center",fontsize=7.5)
    ax.text(0,.04,"gnomAD fixes the pair. All of Us identifies the extra base.",fontsize=7)
    heading(fig,.495,.956,"b","Within-site distance to the leading ALT")
    ax=fig.add_axes([.62,.64,.33,.225]);cols=[];labs=[]
    for tar,(lab,_) in TARGET.items():
        for score in ["PHRED","SPLICE"]:
            cols.append([s.query("target==@tar and scale==@score and population==@p and sensitivity=='all_available'").estimate.iloc[0]*100 for p in POPS])
            labs.append(lab+"\n"+("AVI" if score=="PHRED" else "Splice"))
    v=np.array(cols).T
    image_grid(ax,v,POPS,labs,"PuBu_r",plt.Normalize(-2.5,0),"{:.2f}",lambda x:x< -1.65)
    fig.text(.55,.505,"Distance difference (% of the three-ALT score range)",fontsize=7.1)
    heading(fig,.025,.435,"c","Held-out prediction of the closer base")
    ax=fig.add_axes([.10,.13,.34,.22])
    base=cf[cf.strata=="context_change"].copy()
    for j,(pop,score) in enumerate([(p,sco) for p in POPS for sco in ["PHRED","SPLICE"]]):
        w=base[(base.population==pop)&(base.score==score)].iloc[0]
        ax.plot([j,j],[w.expected*100,w.observed*100],c="#7c8995",lw=2,zorder=1)
        ax.scatter(j,100*w.expected,s=35,facecolor="white",edgecolor=PLUM,zorder=2)
        ax.scatter(j,100*w.observed,s=21,color=TEAL,marker="D",zorder=3)
    ax.set_xticks(range(4),["ALL\nAVI","ALL\nSplice","AFR\nAVI","AFR\nSplice"])
    ax.set_ylim(44,60);ax.set_ylabel("Closer choices (%)")
    ax.legend(handles=[Line2D([],[],ls="",marker="o",mec=PLUM,mfc="white",label="Expected"),Line2D([],[],ls="",marker="D",color=TEAL,label="Observed")],loc="upper center",ncol=2,fontsize=6.5)
    heading(fig,.50,.435,"d","Sensitivity to calibration strata")
    ax=fig.add_axes([.59,.13,.36,.22])
    labels=["Context"," + MAF"," + MAF, AN"]
    for i,(pop,col) in enumerate(zip(POPS,[BLUE,GOLD])):
        z=cf[(cf.population==pop)&(cf.score=="PHRED")].set_index("strata").loc[["context_change","context_change_MAF","context_change_MAF_AN"]]
        ax.errorbar(np.arange(3)+(i-.5)*.18,z.excess*100,yerr=[(z.excess-z.ci_low)*100,(z.ci_high-z.excess)*100],fmt=["o","s"][i],ms=4,color=col,capsize=2,label=pop)
    ax.axhline(0,c=".6",lw=.8);ax.set_xticks(range(3),labels);ax.set_ylabel("Observed − expected (pp)")
    ax.legend(loc="upper left",ncol=2,fontsize=6.4);ax.set_ylim(min(-11,100*cf.query("score=='PHRED'").ci_low.min()-1),max(17,100*cf.query("score=='PHRED'").ci_high.max()+2))
    save(fig,out,"Fig4",{"a_identity_example":panel.iloc[:1],"b_within_site":s,"c_d_cross_fit":cf})

def supplements(tables,out):
    fig,axs=plt.subplots(1,2,figsize=(7.6,2.85))
    fig.subplots_adjust(left=.12,right=.97,bottom=.24,top=.76,wspace=.44)
    s=pd.read_table(tables/"T1_scan_counts.tsv").query("population=='ALL'")
    for ax,(tar,(lab,col)),letter,labels in zip(axs,TARGET.items(),"ab",[["≥1","≥2","≥5","≥10"],[">0","≥10⁻⁵","≥10⁻⁴","≥10⁻³"]]):
        z=s[s.target==tar].sort_values("threshold");ax.bar(range(4),z.multi_alt_sites/1e6,color=col)
        ax.set_yscale("log");ax.set_ylim(.1,230);ax.set_xticks(range(4),labels);ax.set_yticks([.1,1,10,100],["0.1","1","10","100"])
        ax.set_xlabel("ALT count threshold" if tar=="gnomad" else "ALT frequency threshold")
        ax.set_ylabel("Multi-ALT positions (millions)")
        ax.set_title(lab,fontweight="bold",loc="left");ax.text(-.19,1.095,letter,transform=ax.transAxes,fontweight="bold",fontsize=12)
    save(fig,out,"FigS1",{"thresholds":s})
    m=pd.read_table(tables/"S24_herv_time_models.tsv").query("family=='ERV1' and partition=='tail' and membership_scope=='nonoverlap_main' and role=='secondary' and status=='estimated'").copy()
    d=pd.read_table(out/"source_data/deletion.tsv").query("population=='ALL' and impact=='all' and endpoint=='weighted_extra_two'")
    fig,axs=plt.subplots(1,2,figsize=(7.6,2.85));fig.subplots_adjust(left=.11,right=.97,bottom=.24,top=.75,wspace=.48)
    ax=axs[0];ax.axhline(0,color=".7",lw=.8);ax.errorbar(np.arange(len(m)),100*m.estimate,yerr=[100*(m.estimate-m.ci_low),100*(m.ci_high-m.estimate)],fmt="o",ms=4,color=TEAL,capsize=2);ax.set_xticks(range(len(m)),m.region.str.upper());ax.set_ylabel("Paired change (pp / kyr)");ax.set_xlabel("Ancient sample region")
    ax=axs[1];dd=d[d.omit!="none"].copy();ax.scatter(dd.omit.str[3:].astype(int),dd.RR,s=15,color=BLUE);ax.axhline(d[d.omit=="none"].RR.iloc[0],color=GOLD,ls="--");ax.set_xticks([1,5,10,15,20,22]);ax.set_xlabel("Autosome omitted");ax.set_ylabel("Standardized risk ratio");ax.set_ylim(0,19)
    for ax,letter,title in zip(axs,"ab",["Ancient ERV1 tail contrasts","Influence on the pooled rare endpoint"]):
        ax.set_title(title,loc="left",fontweight="bold",fontsize=8.5);ax.text(-.17,1.09,letter,transform=ax.transAxes,fontweight="bold",fontsize=12)
    save(fig,out,"FigS2",{"a_region_slopes":m,"b_deletions":d})

REQUIRED = ["S1_pca_points","S14_population_patterns","T1b_base_evidence","T8_matched_cohort_enrichment","T2_region_enrichment","T6c_boundary_validation","S24_herv_time_models","T8b_matched_alt_similarity","T1_scan_counts"]
def missing_inputs(tables,root):
    paths=[tables/(name+".tsv") for name in REQUIRED]
    for pop in POPS:
        paths.extend(root/pop/name for name in ["estimates.tsv","rates.tsv","settings.json","profile_targets.tsv"])
        paths.extend(root/pop/"shards"/chrom/(name+".tsv") for chrom in CHRS for name in ["counts","choice","qc"])
    return [p for p in paths if not p.is_file()]

def build(tables,root,out):
    missing=missing_inputs(tables,root)
    if missing:raise FileNotFoundError(f"{len(missing)} publication inputs absent, first: {missing[0]}")
    data=out/"source_data";data.mkdir(parents=True,exist_ok=True)
    here=Path(__file__).resolve().parent
    for flags,dest in [([],data),(["choice-transfer"],data/"cross_fitted_choice.tsv")]:
        subprocess.run([sys.executable,str(here/"anchor_audit.py"),*flags,"--root",str(root),"--out",str(dest)],check=True)
    render(tables, out)
    anchors(root,out);function(tables,root,out);supplements(tables,out)
    (out/".allele3-submission").write_text("publication-figures-v3\n")

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--analysis-root",type=Path,required=True)
    parser.add_argument("--paper-root",type=Path,help="Directory holding the collected main/ tables")
    parser.add_argument("--cross-cohort-root",type=Path)
    args=parser.parse_args()
    tables=((args.paper_root or args.analysis_root/"paper")/"main").resolve()
    root=(args.cross_cohort_root or args.analysis_root/"main"/"cross_cohort").resolve()
    dest=tables/"submission"
    if not tables.is_dir():parser.error(f"Missing report tables: {tables}")
    # Share the parent report lock so a full rebuild cannot replace the inputs during rendering.
    lock=tables.parent/"qc"/"paper.lock";lock.parent.mkdir(exist_ok=True)
    with lock.open("a+") as f, tempfile.TemporaryDirectory(dir=tables.parent,prefix=".figures-") as tmp:
        fcntl.flock(f,fcntl.LOCK_EX)
        stage=Path(tmp)/"submission";stage.mkdir()
        build(tables,root,stage)
        if dest.exists() and not (dest/".allele3-submission").is_file():
            raise ValueError(f"Unrecognized publication directory: {dest}")
        backup=Path(tmp)/"old"
        if dest.exists():os.replace(dest,backup)
        try:os.replace(stage,dest)
        except BaseException:
            if backup.exists():os.replace(backup,dest)
            raise
    print(f"Four main figures, two supplementary figures and source data: {dest}")


if __name__ == "__main__":
    import sys
    if sys.argv[1:2] == ["genome-history"]:
        del sys.argv[1]
        p=argparse.ArgumentParser(description='Reproduce the genome and population-history figures from published paper tables.')
        p.add_argument('--paper-root',type=Path,required=True,help='paper/main with saved TSV tables')
        p.add_argument('--out',type=Path,required=True)
        a=p.parse_args()
        import fcntl
        import os
        from tempfile import TemporaryDirectory
        a.out.mkdir(parents=True,exist_ok=True)
        with (a.out/'genome_history.lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            with TemporaryDirectory(dir=a.out) as stage:
                temp=Path(stage)
                render(a.paper_root,temp)
                for f in sorted(temp.iterdir()):
                    os.replace(f,a.out/f.name)
    else:
        main()
