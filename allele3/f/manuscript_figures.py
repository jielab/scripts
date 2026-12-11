"""Numbered manuscript figures and their panel-level source-data workbooks."""
from pathlib import Path
from dataclasses import dataclass
import string
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from openpyxl.utils import get_column_letter
from openpyxl.styles import Alignment

COLORS = ["#146C77", "#B85A37", "#61578E", "#658343", "#845E74"]
NAMES = {"gnomad": "gnomAD", "allofus": "All of Us"}
HERV = ["ERV1", "ERVK", "ERVL", "ERVL-MaLR"]
GRAD = ["AVI_mean_abs_gradient_low", "AVI_mean_abs_gradient_high"]
EXTRA = "normalized_extra_ALT_distance_to_top_minus_unreported"
WEAK = "normalized_weak_pair_distance_minus_other_pairs"
EFFECT = "T8b_matched_alt_similarity"
REGION = "T8_matched_cohort_enrichment"
PATTERN = "S14_population_patterns"
POINTS = "S1_pca_points"
CELL = "S9_space"

@dataclass
class Panel:
    title: str
    source: str
    data: pd.DataFrame
    kind: str
    label: str
    note: str
    null: float = 0

def read(root, key):
    path = root / (key + ".tsv")
    return pd.read_csv(path, sep="\t") if path.is_file() else pd.DataFrame()

def select(df, **filters):
    for col, val in filters.items():
        if col not in df:
            return df.iloc[:0].copy()
        df = df[df[col].isin(val if isinstance(val, (list, tuple)) else [val])]
    return df.copy()

def series_text(d, columns):
    return d[list(columns)].astype(str).replace(NAMES).agg(" · ".join, axis=1)

def measure(title, source, df, keys, groups, value, axis, note, ref=0,
            ci=("ci_low", "ci_high"), kind="dot"):
    d = df.copy()
    if not d.empty:
        d["plot_value"] = pd.to_numeric(d[value], errors="coerce")
        d = d.loc[np.isfinite(d.plot_value)].copy()
    if not d.empty:
        d["plot_category"] = series_text(d, keys).str.replace("exclude_mask","Masked",regex=False).str.replace("all_available","All available",regex=False).str.replace("equal_reported_AN","Equal reported AN",regex=False).str.replace("archaic:","",regex=False)
        d["plot_group"] = series_text(d, groups) if groups else "Estimate"
        for dst, col in zip(("plot_low","plot_high"), ci):
            d[dst] = pd.to_numeric(d[col], errors="coerce") if col in d else np.nan
        if d.duplicated(["plot_category", "plot_group"]).any():
            raise ValueError("Ambiguous figure strata: " + title)
    return Panel(title, source, d, kind, axis, note, ref)

def build(root):
    cache = {}
    def get(key, **filters):
        if key not in cache:
            cache[key] = read(root, key)
        return select(cache[key], **filters)
    def effects(title, source, keys, groups, axis, note, **filters):
        return measure(title,source,get(source,**filters),keys,groups,"estimate",axis,note)
    def oe(title, source, keys, groups, note, **filters):
        d = get(source,**filters)
        if not d.empty:
            d["region_label"] = d.region.replace(dict(zip(GRAD, ["Low gradient", "High gradient"])))
            d["outcome_label"] = d.outcome.replace({"two_ALT":"2 ALTs", "three_ALT":"3 ALTs", "multi_ALT":"≥2 ALTs"})
        return measure(title,source,d,keys,groups,"oe","Observed / expected",note,1)
    # Plot unrounded values. Each panel carries full source columns alongside plot fields.
    figures = {}
    points = get(POINTS)
    source = POINTS
    if points.empty:
        points = get(CELL).rename(columns={"frame_PC1":"pc1", "frame_PC2":"pc2", "frame_age_bp":"age_bp"})
        source = CELL
    if not points.empty:
        points["plot_age_bp"] = points.age_bp
        if source==CELL:
            present=points.cohort.eq("modern") & points.time_bin.eq("modern") & points.age_bp.isna()
            points.loc[present,"plot_age_bp"]=0.
        points = points.dropna(subset=["pc1","pc2","plot_age_bp"])
        points = points[points.cohort.isin(["ancient","modern"]) & points.plot_age_bp.ge(0)].copy()
        points["plot_ka_bp"] = points.plot_age_bp / 1000
        points["plot_marker_area"] = (4 + 2*np.sqrt(points.n_frame_samples)) if source==CELL else 5.0
    proj_note = ("One point per occupied sampling cell at its mean PC1, PC2 and age. Modern bins without a numeric age are placed at the present (0 BP). Size increases with the square root of sample count. The space analysis has its own sample frame."
                 if source==CELL else "One point per sample. PC1 and PC2 are genetic coordinates. The third axis is sample age.")
    pca = Panel("Genetic coordinates and sample age",source,points,"3d","",proj_note)
    ages = get("S1_pca_counts")
    age = Panel("Age coverage of the PCA sample","S1_pca_counts",ages,"age","Samples per 1,000-year interval","Counts are from the PCA sample audit. BP denotes years before present.")
    base_key = "T1b_base_evidence"
    def counts(pop):
        d = get(base_key, population=pop)
        if d.empty:
            return d
        cols = ["one_observed_alt_sites","two_observed_alt_sites","three_observed_alt_sites"]
        d = d.melt(id_vars=[c for c in d if c not in cols],value_vars=cols,var_name="count_field",value_name="sites_in_class")
        d["multiplicity"] = d.count_field.map(dict(zip(cols,["1 ALT","2 ALTs","3 ALTs"])))
        return d
    counts_note = "Positive nonreference alleles per site in the native summary. REF occupancy can be unresolved. The axis uses a logarithmic scale."
    base = measure("Modern sites by observed ALT count",base_key,counts("ALL"),["multiplicity"],["target"],"sites_in_class","Number of sites",counts_note,kind="logdot")
    figures["Fig1"] = ("The modern and ancient sampling frames",[pca, age, base])

    pooled = get(PATTERN,chrom="all_chromosomes")
    if not pooled.empty:
        pooled["numerator"] = pooled.observed_between_population_only_sites
        pooled["denominator"] = pooled.numerator + pooled.observed_within_population_multi_ALT_sites
        pooled["percent"] = 100*pooled.numerator/pooled.denominator.replace(0,np.nan)
    structure = measure("Multiple ALTs revealed by pooling",PATTERN,pooled,["target"],[],"percent","Resolved sites seen only after pooling (%)","Denominator is the sum of within-population and between-population-only multi-ALT sites.")
    rev = get(PATTERN)
    if not rev.empty:
        rev["percent"] = 100*rev.af_rank_reversal_sites/rev.af_rank_comparable_sites.replace(0,np.nan)
    reversal = Panel("ALT frequency rank reversals by chromosome",PATTERN,rev,"chrom","Comparable sites with a reversal (%)","Denominator is the number of sites with comparable ALT ranks on each chromosome. Dashed lines show genome-wide fractions.")
    def cross_rows(file,component):
        parts=[]
        status=get("cross_cohort/status", component=component, status="available")
        for pop in ("ALL","AFR"):
            if status.empty or pop not in set(status.population):
                continue
            tag = "cross_cohort/"+pop+"/"+file
            part=get(tag)
            if not part.empty:
                part["population"] = pop
                part["source_file"] = tag+".tsv"
                part["chromosome_scope"] = status.loc[status.population.eq(pop),"chromosome_scope"].iloc[0]
                parts.append(part)
        return pd.concat(parts,ignore_index=True) if parts else pd.DataFrame()
    rates=cross_rows("rates","cross_cohort")
    cross_src="cross_cohort/{ALL,AFR}/estimates.tsv"
    if not rates.empty:
        rates=rates.groupby(["population","MAF_bin","source_file","chromosome_scope"],as_index=False)[["extra_one","extra_two","tested"]].sum()
        rates["percent"]=100*(rates.extra_one+rates.extra_two)/rates.tested.replace(0,np.nan)
    rate=Panel("Additional ALT detection by anchor MAF","cross_cohort/{ALL,AFR}/rates.tsv",rates,"rates","All of Us sites with an extra ALT (%)","Unadjusted detection among evaluable gnomAD anchors. Counts pool the AVI impact strata. Requires completed step 5.")
    est=cross_rows("estimates","cross_cohort")
    def risk(title,contrast,axis):
        d=select(est,contrast=contrast,endpoint=["any_additional","both_additional"])
        if not d.empty:
            d["event"]=d.endpoint.map({"any_additional":"≥1 extra ALT","both_additional":"2 extra ALTs"})
        return measure(title,cross_src,d,["event"],["population"],"estimate",axis,"MAF 40–50% versus 1–5%. Conditional on common support across chromosome, oriented context, anchor and AN band. Requires completed step 5.",1)
    figures["Fig2"]=("Population structure and the frequency of additional alleles",[structure,reversal,rate,risk("Balanced versus low-frequency anchors","balanced_vs_low_MAF_all","Risk ratio"),risk("Modification by anchor impact","high_over_lower_impact_ratio_of_RRs","Risk ratio at high / lower AVI")])

    dist_note="At sites with two observed ALTs, (distance of second ALT to top ALT minus distance of unused substitution to top ALT) / score range. Ranking uses AF. Negative values favor the observed substitution."
    func=[effects("Similarity to the highest-frequency ALT",EFFECT,["scale","population"],["target"],"Normalized distance difference",dist_note,metric=EXTRA,scale=["PHRED","SPLICE"],sensitivity="all_available",population=["ALL","AFR"]),
          effects("Pairing of the two lower-frequency ALTs",EFFECT,["scale","population"],["target"],"Normalized distance difference","At three-ALT sites, lower-AF pair distance minus the mean distance of those ALTs to the top ALT, divided by the three-score range.",metric=WEAK,scale=["PHRED","SPLICE"],sensitivity="all_available",population=["ALL","AFR"])]
    func.append(measure("Allele choice above the context expectation",cross_src,select(est,contrast="excess_over_context_null"),["endpoint"],["population"],"estimate","Excess fraction choosing the closer ALT","Cross-cohort allele choice relative to the context-conditional expectation. Requires step 5."))
    signed=cross_rows("signed/signed_summary","signed_profiles")
    func.append(measure("Signed molecular distance to ALT and REF","cross_cohort/{ALL,AFR}/signed/signed_summary.tsv",select(signed,metric="extra_to_anchor_minus_extra_to_ref"),["population"],[],"estimate","Distance to anchor minus distance to REF","Optional signed molecular predictions directly compare the additional ALT with the anchor and REF."))
    figures["Fig3"]=("Predicted consequences of the observed and unused substitutions",func)

    shared=dict(sensitivity="exclude_mask",population="ALL")
    shared_note="Shared observed-site support and AF threshold of 0.0001. Masked regions are excluded. O/E uses the eligible variant-site background."
    # multi_ALT is defined among positions with >=1 qualifying ALT. Its complement
    # on identical supported sites gives the single-ALT counts and expectation.
    by_alt=get(REGION,region=HERV,outcome=["multi_ALT","two_ALT","three_ALT"],**shared)
    if not by_alt.empty:
        frames=[]
        for (target,region),g in by_alt.groupby(["target","region"],sort=False):
            native=g[g.outcome.isin(["two_ALT","three_ALT"])].copy()
            native["derivation"]="Direct estimate"
            frames.extend(native.to_dict("records"))
            if (set(g.outcome)=={"multi_ALT","two_ALT","three_ALT"} and len(g)==3 and
                    g.n_eligible_supported.nunique()==1 and g.n_unsupported.nunique()==1):
                row=g[g.outcome.eq("multi_ALT")].iloc[0].copy()
                if row.observed!=native.observed.sum():
                    raise ValueError(f"ALT counts disagree for {target} / {region}")
                denom=row.n_eligible_supported
                row["multi_observed"],row["multi_expected"]=row.observed,row.expected
                row["observed"],row["expected"]=denom-row.observed,denom-row.expected
                if row.expected>0 and row.observed>=0:
                    row["outcome"],row["oe"]="one_ALT",row.observed/row.expected
                    row[["ci_low","ci_high","p","fdr"]]=np.nan
                    row["inference"]="complement_point_estimate"
                    row["derivation"]="(supported N − multi observed) / (supported N − multi expected)"
                    frames.append(row.to_dict())
        by_alt=pd.DataFrame(frames)
        by_alt["count"]=by_alt.outcome.map({"one_ALT":"1 ALT*","two_ALT":"2 ALTs","three_ALT":"3 ALTs"})
        by_alt=by_alt.sort_values(["region","count","target"])
    multi_panel=measure("Enrichment by qualifying ALT count",REGION,by_alt,["region","count"],["target"],"oe","Observed / expected",
        shared_note+" *1 ALT uses the complement of ≥2 ALTs among sites with ≥1 qualifying ALT. The block-level inputs for this interval are absent from the summary. Points for this class have no interval.",1)
    figures["Fig4"]=("Multi-ALT enrichment by genomic context",[
        oe("HERV families",REGION,["region"],["target"],shared_note,outcome="multi_ALT",region=HERV,**shared),
        multi_panel,
        oe("High and low local AVI gradients",REGION,["region_label","outcome_label"],["target"],shared_note,outcome=["two_ALT","three_ALT"],region=GRAD,**shared),
        effects("Proximal versus distal AVI gradient","T8d_matched_distance",["population"],["target"],"Case–control difference in gradient change","Matched near-minus-far differences. The focal tile is excluded. Exact bands and counts are in the workbook.",metric="mean_abs_gradient",population=["ALL","AFR"],sensitivity="exclude_mask")])

    cov_key="S23_ancient_coverage"
    cov=get(cov_key,level="catalog",source="herv_enrichment")
    if not cov.empty:
        vals=cov.set_index("metric").value.to_dict()
        pairs=[("Sites with an ancient ALT","any_HQ_exact_ALT_sites","catalog_sites"),("Exact modern ALT contrasts","represented_HQ_ALT_contrasts","modern_ALT_bases")]
        cov=pd.DataFrame([dict(unit=unit,numerator_field=n,denominator_field=d,numerator=vals[n],denominator=vals[d],percent=100*vals[n]/vals[d]) for unit,n,d in pairs if n in vals and d in vals and vals[d]>0])
    coverage=measure("Representation in ancient calls",cov_key,cov,["unit"],[],"percent","Share of modern catalogue (%)","The first denominator counts sites, the second counts modern ALT bases. Each requires at least one high-quality ancient match for the numerator.")
    time=effects("Secondary ALT through time","S24_herv_time_models",["partition"],["family"],"Change in case–control allele fraction per 1,000 years","Slope toward present in people with complete fixed pairs. HC3 intervals condition on fixed loci. Workbook includes chromosome sensitivity.",partition=["head","body","tail"],membership_scope="nonoverlap_main",region="all",role="secondary",status="estimated")
    archaic=oe("Overlap with archaic tracts","T2_region_enrichment",["region"],["target"],"Modern multi-ALT sites in 1KG tract annotations. Tract overlap measures location. Archaic genome allele identity is a separate assay.",reference="archaic",gu_cohort="1kg",region=["archaic:Altai.2013","archaic:Denisova.2013"],outcome="multi_ALT",**shared)
    selection_key="S12_selection"
    selection=get(selection_key,role="secondary",comparison_partition="tail")
    tail=measure("Published selection calls at HERV tails",selection_key,selection,["family"],["group"],
        "FDR_le_0_05_fraction_of_valid_accepted_filter_bases","Fraction of tested bases at FDR ≤ 0.05",
        "Overlap in the published ancient selection catalogue. The denominator counts tested secondary bases passing the filters. Related bases may share a locus.")
    series_key="S8_allele_time"
    epochs=get(series_key,source="herv_enrichment",role="secondary",family="ERV1",partition="all_partitions",
               region="all",measurement_source="all",group=["case","control"],cohort=["ancient","modern"])
    if not epochs.empty:
        epochs=epochs.dropna(subset=["mean_AF"]).copy()
        epochs["ka_bp"]=((epochs.start_bp+epochs.end_bp)/2000).where(epochs.cohort.eq("ancient"),0.0)
        epochs=epochs.dropna(subset=["ka_bp"])
    trajectory=Panel("ERV1 secondary-ALT frequencies from ancient samples to the present",series_key,epochs,"trajectory","Mean counted-allele frequency",
        "Descriptive fixed catalogues across all ERV1 partitions. Ancient epochs are plotted at their midpoint. Diamonds show the separately sampled modern endpoint. The fixed-pair time model in panel b uses its own matched panel.")
    figures["Fig5"]=("Ancient allele evidence and archaic tract overlap",[coverage,time,archaic,tail,trajectory])

    figures["FigS1"]=("Observed ALT counts within ancestry groups",[
        measure("Sites with two or three observed ALTs",base_key,select(counts(["AFR","EAS","AMR","SAS","EUR","NFE"]),multiplicity=["2 ALTs","3 ALTs"]),["population","multiplicity"],["target"],"sites_in_class","Number of sites",counts_note+" Cohort ancestry labels are retained as reported.",kind="logdot")])
    figures["FigS2"]=("HERV enrichment across populations",[
        oe("Masked shared-support analysis",REGION,["region","population"],["target"],shared_note,region=HERV,outcome="multi_ALT",sensitivity="exclude_mask",population=["ALL","AFR"])])
    figures["FigS3"]=("Sensitivity to window mean AVI",[
        oe("Local gradient tails after matching mean AVI","T8c_mean_adjusted_gradient",["region_label","sensitivity"],["target"],"Background strata include window mean AVI. Each point retains its eligible-site count.",region=GRAD,outcome="multi_ALT",population="ALL")])
    figures["FigS4"]=("Sensitivity of within-site contrasts to allele number",[
        effects(t,"T5_within_site",["sensitivity"],["target"],"Normalized distance difference",note,metric=metric,scale="PHRED",population="ALL")
        for t,metric,note in [("Two observed ALTs",EXTRA,dist_note),("Three observed ALTs",WEAK,"Negative values favor pairing the two lower-frequency ALTs. Equal reported AN is available where joint reporting permits it.")]])
    figures["FigS5"]=("Flanking AVI by number of qualifying ALTs",[
        effects(t,"T4b_paired_near_far_by_alt_count",["qualifying_alts"],["target"],"Case–control difference in near–far change","Native cohort analysis. Each matched set requires the same controls in both bands. The workbook gives the band limits and units by metric.",metric=k,population="ALL")
        for k,t in [("mean_abs_gradient","Adjacent-base gradient"),("mean_alt_range","Within-position ALT range")]])
    bd_key="T6c_boundary_validation"
    bd=get(bd_key)
    if not bd.empty:
        bd["window"]=bd.family+" "+bd.boundary+" ("+bd.start_bp.astype(str)+" to "+bd.end_bp.astype(str)+" bp)"
        bd["threshold"]="AC ≥ "+bd.validation_threshold.astype(str)
    figures["FigS6"]=("HERV boundaries on held-out chromosomes",[measure("Frozen boundary windows",bd_key,bd,["window"],["threshold"],"validation_local_ratio","Local ratio on held-out chromosomes","Includes every nominated window and its validation status. Coordinates are relative to the annotated boundary.",1,("validation_ci_low","validation_ci_high"))])
    gt_key="S18_genotypes"
    figures["FigS7"]=("Genotype confirmation at prespecified sites",[
        measure(fam,gt_key,get(gt_key,family=fam),["population"],["group"],"confirmed_fraction","Confirmed fraction among evaluable sites","Selected modern targets. Intervals are descriptive Wilson intervals. Counts and eligibility are in the source sheet.",0,("confirmed_wilson_low","confirmed_wilson_high")) for fam in ["ERV1","ERVK"]])
    sel_key="S12_selection"
    panels=[]
    for fam in ["ERV1","ERVK"]:
        d=get(sel_key,family=fam,role="secondary",comparison_partition=["head","body","tail"])
        panels.append(measure(fam,sel_key,d,["comparison_partition"],["group"],"FDR_le_0_05_fraction_of_valid_accepted_filter_bases","Fraction at catalogue FDR ≤ 0.05","Descriptive overlap for measured secondary bases passing the published filters. Workbook retains the number passing and the denominator. Bases can share a locus."))
    figures["FigS8"]=("Overlap with the published ancient selection catalogue",panels)
    return figures

def draw(ax, panel):
    d=panel.data
    if panel.kind=="3d":
        for i,(cohort,g) in enumerate(d.groupby("cohort",sort=True)):
            ax.scatter(g.pc1,g.pc2,g.plot_ka_bp,s=g.plot_marker_area,alpha=.43,color=COLORS[i],label=cohort.capitalize(),linewidths=0)
        ax.set(xlabel="PC1",ylabel="PC2",zlabel="Age (ka BP)")
        ax.view_init(23,-57)
        ax.legend(loc="upper left",frameon=False,fontsize=8)
        return
    if panel.kind=="age":
        for i,(cohort,g) in enumerate(d.groupby("cohort",sort=True)):
            ax.bar((g.age_from_bp+g.age_to_bp_exclusive)/2000 + (i-.5)*.38,g.n_plotted,width=.38,color=COLORS[i],label=cohort.capitalize())
        ax.set(xlabel="Sample age (ka BP)",ylabel=panel.label)
    elif panel.kind=="chrom":
        xs=["chr"+str(i) for i in range(1,23)]+["chrX","chrY"]
        for i,(cohort,g) in enumerate(d.groupby("target",sort=False)):
            g=g.set_index("chrom")
            if "all_chromosomes" in g.index:
                ax.axhline(g.loc["all_chromosomes","percent"],color=COLORS[i],ls="--",alpha=.65,lw=.9)
            ax.plot(range(len(xs)),g.reindex(xs).percent,color=COLORS[i],marker="o",ms=3,label=NAMES.get(cohort,cohort))
        ticks=[0,4,9,14,19,22,23]
        ax.set_xticks(ticks,[xs[t][3:] for t in ticks])
        ax.set(xlabel="Chromosome",ylabel=panel.label)
    elif panel.kind=="trajectory":
        for i,(group,g) in enumerate(d.groupby("group",sort=True)):
            ancient=g[g.cohort.eq("ancient")].sort_values("ka_bp")
            modern=g[g.cohort.eq("modern")]
            ax.plot(ancient.ka_bp,ancient.mean_AF,color=COLORS[i],marker="o",ms=3,label=group.capitalize())
            ax.fill_between(ancient.ka_bp,ancient.ci_low,ancient.ci_high,color=COLORS[i],alpha=.13)
            if len(modern):
                ax.vlines(modern.ka_bp,modern.ci_low,modern.ci_high,color=COLORS[i],lw=1.6)
                ax.scatter(modern.ka_bp,modern.mean_AF,color=COLORS[i],marker="D",s=35)
        ax.invert_xaxis()
        ax.set(xlabel="Sample age (ka BP; diamonds at present)",ylabel=panel.label)
    elif panel.kind=="rates":
        bands=["01_05","05_10","10_20","20_30","30_40","40_50"]
        for i,(pop,g) in enumerate(d.groupby("population",sort=False)):
            g=g.set_index("MAF_bin").reindex(bands)
            ax.plot(range(6),g.percent,color=COLORS[i],marker="o",ms=4,label=pop)
        ax.set_xticks(range(6),["1–5","5–10","10–20","20–30","30–40","40–50"])
        ax.set(xlabel="Anchor MAF (%)",ylabel=panel.label)
    else:
        categories=list(dict.fromkeys(d.plot_category))
        groups=list(dict.fromkeys(d.plot_group))
        if set(groups).issubset(NAMES.values()):
            groups=[group for group in NAMES.values() if group in groups]
        for i,group in enumerate(groups):
            sub=d.loc[d.plot_group.eq(group)]
            yy=np.array([categories.index(k) for k in sub.plot_category]) + (i-(len(groups)-1)/2)*min(.25,.7/len(groups))
            color=COLORS[i%len(COLORS)]
            if group in NAMES.values():
                color=COLORS[list(NAMES.values()).index(group)]
            ax.hlines(yy,sub.plot_low,sub.plot_high,color=color,lw=1.35)
            ax.scatter(sub.plot_value,yy,color=color,s=26,marker=["o","D","^","s"][i%4],label=group,zorder=3)
        ax.set_yticks(range(len(categories)),categories)
        ax.set_ylim(len(categories)-.4,-.6)
        if panel.kind=="logdot":
            ax.set_xscale("log")
        else:
            ax.axvline(panel.null,color="#8B9899",linestyle="--",lw=.8)
        ax.set_xlabel(panel.label)
        if len(groups)==1 and groups[0]=="Estimate":
            groups=[]
        if groups:
            ax.legend(frameon=False,fontsize=8,ncol=min(3,len(groups)),loc="upper left",bbox_to_anchor=(0,-.14),borderaxespad=0)
        ax.grid(axis="x",color="#DBE3E4",lw=.5)
        return
    ax.legend(frameon=False,fontsize=8)
    ax.grid(axis="y",color="#DBE3E4",lw=.5)

def export(root, out):
    out.mkdir(parents=True,exist_ok=True)
    figures=build(root)
    records=[]
    with plt.rc_context({"font.family":"DejaVu Sans","font.size":9,"axes.spines.top":False,"axes.spines.right":False,
                         "axes.labelcolor":"#243F45","text.color":"#243F45","axes.edgecolor":"#8A9B9E","axes.axisbelow":True}):
        for name,(title,panels) in figures.items():
            meta=[]
            live=[]
            for letter,panel in zip(string.ascii_lowercase,panels):
                scope=""
                if "chromosome_scope" in panel.data:
                    scope=" | ".join(sorted(set(panel.data.chromosome_scope)))
                status="plotted" if not panel.data.empty else "unavailable or no finite estimate"
                if status=="plotted" and "source_file" in panel.data:
                    measured=sorted(set(panel.data.population))
                    scope += " ("+", ".join(measured)+")"
                meta.append(dict(figure=name,figure_title=title,panel=letter,title=panel.title,status=status,rows=len(panel.data),source=panel.source,scope=scope,description=panel.note))
                if not panel.data.empty:
                    live.append((letter,panel))
            records.extend(meta)
            # On partial archives, the index retains every missing panel and figure.
            if not live:
                continue
            count=len(live)
            cols=1 if count==1 else 2
            rows=(count+cols-1)//cols
            tall=any("plot_category" in p.data and p.data.plot_category.nunique()>9 for _,p in live)
            fig=plt.figure(figsize=(7.7 if cols==1 else 12.6, .95+(4.65 if tall else 4.05)*rows),layout="constrained")
            fig.get_layout_engine().set(w_pad=.13,h_pad=.13,hspace=.09,wspace=.08)
            grid=fig.add_gridspec(rows,cols)
            ident=("Supplementary Figure "+name[4:]) if name.startswith("FigS") else ("Figure "+name[3:])
            heading=textwrap.fill(ident+"   "+title,54 if cols==1 else 93)
            fig.suptitle(heading,fontsize=14,fontweight="bold")
            for i,(letter,panel) in enumerate(live):
                span=grid[i//cols,:] if i==count-1 and count%cols==1 and panel.kind!="3d" else grid[i//cols,i%cols]
                ax=fig.add_subplot(span,projection="3d" if panel.kind=="3d" else None)
                subtitle=panel.title
                if panel.kind=="3d":
                    subtitle += " (cell centroids)" if panel.source==CELL else " (individuals)"
                ax.set_title(letter+"   "+subtitle,loc="left",fontsize=11,fontweight="bold",pad=11)
                draw(ax,panel)
            unavailable=[m["panel"] for m in meta if m["status"]!="plotted"]
            if unavailable:
                fig.supxlabel("Data pending for panel"+("s " if len(unavailable)>1 else " ")+", ".join(unavailable)+". See the panel index in the source workbook.",fontsize=8)
            fig.savefig(out/(name+".png"),dpi=600,facecolor="white")
            plt.close(fig)
            with pd.ExcelWriter(out/(name+".out.xlsx"),engine="openpyxl") as writer:
                pd.DataFrame(meta).to_excel(writer,sheet_name="Panel_index",index=False)
                for letter,panel in live:
                    panel.data.to_excel(writer,sheet_name=letter+"_data",index=False)
                for sheet in writer.sheets.values():
                    sheet.freeze_panes="A2"
                    sheet.auto_filter.ref=sheet.dimensions
                    for cell in sheet[1]:
                        sheet.column_dimensions[get_column_letter(cell.column)].width=min(65,max(15,len(str(cell.value))+4))
                index_sheet=writer.sheets["Panel_index"]
                for column,width in {"B":42,"D":42,"E":28,"G":42,"H":28,"I":78}.items():
                    index_sheet.column_dimensions[column].width=width
                for row in index_sheet.iter_rows(min_row=2):
                    index_sheet.row_dimensions[row[0].row].height=57
                    for cell in row:
                        cell.alignment=Alignment(vertical="top",wrap_text=True)
    frame=pd.DataFrame(records)
    frame.to_csv(out/"Figure_index.tsv",sep="\t",index=False)
    return frame

if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables",required=True,type=Path,help="Published paper/main table directory")
    parser.add_argument("--out",required=True,type=Path,help="Output directory for the PNG and XLSX pairs")
    args=parser.parse_args()
    if args.out.is_dir() and any(args.out.glob("Fig*.out.xlsx")):
        parser.error("Use a fresh output directory. The paper workflow publishes replacements transactionally.")
    export(args.tables,args.out)
