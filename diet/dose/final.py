#!/usr/bin/env python3
"""Assemble DOSE manuscript figures from computed aggregates and native figures.

Usage: python diet/dose/final.py --output /path/to/analysis/diet
No participant records are required. No estimates are copied from the manuscript.
Publication figures are saved as PNG only; legacy PDF-only inputs remain readable.
"""
from __future__ import annotations

import argparse
import csv
import math
import shutil
from pathlib import Path

import fitz
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def number(value):
    try:
        x = float(value)
        return x if math.isfinite(x) else None
    except (ValueError, TypeError):
        return None


def count(value):
    x = number(value)
    return f"{int(round(x)):,}" if x is not None else "not available"


def extension(stem: Path, suffix: str):
    """Append a format extension without dropping dotted scientific figure names."""
    return Path(str(stem) + suffix)


def choose(stem: Path):
    # Prefer the retained PNG; accept legacy PDF-only analysis inputs.
    for suffix in (".png", ".pdf"):
        path = extension(stem, suffix)
        if path.is_file() and path.stat().st_size:
            return path
    return None


def clear_generated(stem: Path):
    for suffix in (".pdf", ".png"):
        path = extension(stem, suffix)
        if path.is_file():
            path.unlink()


def add_asset(page, rect, path: Path):
    if path.suffix.lower() == ".pdf":
        with fitz.open(path) as source:
            if not source.page_count:
                raise ValueError(f"Empty PDF panel: {path}")
            page.show_pdf_page(rect, source, 0, keep_proportion=True)
    else:
        page.insert_image(rect, filename=str(path), keep_proportion=True)


def aspect(path: Path):
    if path.suffix.lower() == ".pdf":
        with fitz.open(path) as document:
            rect = document[0].rect
            return rect.height / rect.width
    pixmap = fitz.Pixmap(str(path))
    return pixmap.height / pixmap.width


def status(figure, state, stem, missing, sources):
    return dict(figure=figure, status=state,
                pdf=str(extension(stem, ".pdf")) if extension(stem, ".pdf").is_file() else "",
                png=str(extension(stem, ".png")) if extension(stem, ".png").is_file() else "",
                missing_panels="; ".join(missing), sources="; ".join(map(str, sources)))


def compose(stem, figure, title, panels, columns):
    """Fit complete vector panels in independent columns, then across the bottom."""
    missing = [key for key, panel in panels.items() if not panel["source"]]
    if missing:
        clear_generated(stem)
        return status(figure, "input_missing", stem, missing, [])
    # The score figure has two reading columns followed by the cross-cohort forest.
    width, margin, gap, band = 1100.0, 18.0, 12.0, 23.0
    usable = width - 2 * margin
    boxes = []
    top = 44
    for group in columns:
        x = margin
        bottom = top
        for fraction, keys in group:
            w = (usable-gap*(len(group)-1))*fraction
            y = top
            for key in keys:
                asset = panels[key]["source"]
                h = w * aspect(asset)
                boxes.append((key, x, y, w, h))
                y += band + h + gap
            x += w + gap
            bottom = max(bottom, y)
        top = bottom
    with fitz.open() as canvas, fitz.open() as document:
        page = canvas.new_page(width=width, height=top + 4)
        page.insert_text((margin,27), title, fontsize=21, color=(.10,.18,.25))
        for key,x,y,w,h in boxes:
            page.insert_text((x+1,y+15), f"{key}  {panels[key]['label']}", fontsize=14, color=(.10,.18,.25))
            add_asset(page,fitz.Rect(x,y+band,x+w,y+band+h),panels[key]["source"])
        print_width = 190/25.4*72
        printed = document.new_page(width=print_width,height=page.rect.height*print_width/width)
        printed.show_pdf_page(printed.rect,canvas,0)
        document.set_metadata({"title":title,"subject":"Computed DOSE estimates"})
        scale = 3250 / printed.rect.width
        pixels = printed.get_pixmap(matrix=fitz.Matrix(scale, scale), alpha=False)
        pixels.set_dpi(round(72*scale), round(72*scale))
        pixels.save(extension(stem, ".png"))
    return status(figure,"complete",stem,[],[p["source"] for p in panels.values()])


BLUE = "#294f72"
TEAL = "#257b74"
INK = "#203549"


def primary_row(records, **conditions):
    hits = [r for r in records if all(r.get(k) == v for k,v in conditions.items())]
    if len(hits) != 1:
        raise ValueError(f"Expected one aggregate row for {conditions}, found {len(hits)}")
    return hits[0]


def stroke_comparison(base, final):
    source = base / "ygb/04score/overall_stroke_comparison"
    uk = read_csv(source / "YGB_overall_stroke_M2.csv")
    contrasts = read_csv(source / "YGB_DOSE_DASH_P10P90_trend.csv")
    ranges = read_csv(source / "NHANES_DOSE_DASH_ranges.csv")
    nh = [r for r in read_csv(base/"nhanes/NHANES_M2_results.csv")
          if r["Analysis"]=="two_day_2003_2018" and r["Model"]=="M2"]
    records = []
    for score in ("dose","dash"):
        trend = primary_row(contrasts,Diet=score)
        group = [r for r in uk if r["Diet"]==score and r["Model"]=="M2"]
        total = primary_row(group,Contrast="Per SD")
        spec = primary_row(ranges,Diet=score)
        for cohort,levels in [("UK Biobank",["Q1","Q2","Q3","Q4","P10–P90"]),
                              ("NHANES",["T1","T2","T3","P10–P90"])]:
            for label in levels:
                continuous = label=="P10–P90"
                if cohort=="UK Biobank":
                    row = trend if continuous else primary_row(group,Contrast=label)
                    counts = total if continuous else row
                    est,lo,hi = (float(row[k]) for k in ("Estimate","LCI","UCI"))
                    cases = counts["Events"]
                    p_trend=float(trend["P_trend"])
                else:
                    row = primary_row(nh,Score=score,Contrast="Per point" if continuous else label)
                    counts = row
                    cases=row["Cases"]
                    # Raising all three bounds to the weighted score increment preserves the survey t interval.
                    increment=float(spec["Increment"]) if continuous else 1.
                    if increment<=0: raise ValueError("NHANES weighted P90 must exceed P10")
                    est,lo,hi = (float(row[k])**increment for k in ("OR","LCI","UCI"))
                    p_trend=float(primary_row(nh,Score=score,Contrast="T3")["P_trend"])
                if not (0<lo<=est<=hi and math.isfinite(hi)): raise ValueError(f"Invalid interval: {row}")
                records.append(dict(score=score.upper(),cohort=cohort,contrast=label,N=int(counts["N"]),
                                    events=int(cases),estimate=est,lower=lo,upper=hi,P_trend=p_trend))
    audit=final/"_audit"
    with (audit/"Fig3f.estimates.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=records[0]); writer.writeheader();writer.writerows(records)
    fig,axes=plt.subplots(1,2,figsize=(11.6,4.45))
    for ax,score in zip(axes,("DOSE","DASH")):
        vals=[r for r in records if r["score"]==score]
        yy=[9,8,7,6,5,3,2,1,0]
        ax.axvline(1,color="#8d9ba5",ls="--",lw=.8)
        ax.set_xscale("log");ax.set_xlim(min(r["lower"] for r in vals)*.92,max(r["upper"] for r in vals)*1.08)
        for r,y in zip(vals,yy):
            color=BLUE if r["cohort"]=="UK Biobank" else TEAL
            x=r["estimate"]
            ax.errorbar(x,y,xerr=[[x-r["lower"]],[r["upper"]-x]],fmt="s" if r["contrast"]=="P10–P90" else "o",
                        color=color,ms=4,capsize=2,lw=1)
            ax.text(1.06,y,f'{r["events"]:,}/{r["N"]:,}',transform=ax.get_yaxis_transform(),va="center",fontsize=7)
            ax.text(1.57,y,("Reference" if r["contrast"] in ("Q1","T1") else f'{x:.2f} ({r["lower"]:.2f}–{r["upper"]:.2f})'),
                    transform=ax.get_yaxis_transform(),va="center",fontsize=7)
        ax.set_yticks(yy,[r["contrast"] for r in vals],fontsize=8)
        ax.set_ylim(-.65,11.6)
        ax.set_title(score,loc="left",fontweight="bold",color=INK)
        ax.text(1.06,11.05,"Events / N",transform=ax.get_yaxis_transform(),fontsize=8,weight="bold")
        ax.text(1.57,11.05,"Ratio (95% CI)",transform=ax.get_yaxis_transform(),fontsize=8,weight="bold")
        for r,y,tag in [(vals[0],10,"UK Biobank · incident stroke · HR"),(vals[-1],4,"NHANES · self-reported stroke · OR")]:
            p=r["P_trend"];pt="<0.001" if p<.001 else f"= {p:.3f}"
            ax.text(-.30,y,f"{tag}     P trend {pt}",transform=ax.get_yaxis_transform(),fontsize=7.4,color=INK,weight="bold")
        ax.set_xlabel("Effect ratio (log scale)",fontsize=8)
        ax.tick_params(axis="x",labelsize=7)
        ax.spines[["top","right","left"]].set_visible(False)
        ax.tick_params(axis="y",length=0)
    fig.subplots_adjust(left=.07,right=.78,bottom=.14,top=.91,wspace=1.47)
    path=audit/"Fig3f.png"
    fig.savefig(path,dpi=300,bbox_inches="tight");plt.close(fig)
    return path


def overview(base, final):
    from matplotlib.ticker import MaxNLocator
    uk = base/"ygb"
    flow = read_csv(uk/"00data/flow.csv")
    events = read_csv(uk/"00data/tab_event.csv")
    patterns = [r for r in read_csv(uk/"04score/pattern/pattern_continuous_10patterns.csv")
                if r["model"]=="M2" and r["scale"]=="P10-P90" and r["outcome"]=="cvd_stroke_i"]
    foods = read_csv(uk/"02foodwas/food_group_map.csv")
    imp = sorted(read_csv(uk/"03ml/Food_Importance.csv"),key=lambda r:-float(r["TotalGain_cv"]))
    nh = primary_row(read_csv(base/"nhanes/NHANES_M2_results.csv"),Analysis="two_day_2003_2018",
                     Score="dose",Model="M2",Contrast="Per point")
    groups = len({r["Food.Group"] for r in foods if r["Food.Group"]})
    stroke = primary_row(events,outcome="Ischemic stroke"); overall=primary_row(events,outcome="Overall stroke")
    if len(flow)!=4 or len(patterns)!=10 or not imp:raise ValueError("Missing DOSE overview source rows")
    fig=plt.figure(figsize=(10.5,8.1),layout="constrained")
    grid=fig.add_gridspec(3,2,height_ratios=(.95,1.2,.82))
    axs=[fig.add_subplot(grid[0,:]),fig.add_subplot(grid[1,0]),fig.add_subplot(grid[1,1]),fig.add_subplot(grid[2,0]),fig.add_subplot(grid[2,1])]
    def heading(ax,letter,title):
        ax.set_title(f"{letter}   {title}",loc="left",color=INK,weight="bold",fontsize=12,pad=12)
    ax=axs[0];heading(ax,"a","Study population and prospective follow-up");ax.axis("off")
    labels=["Any Oxford WebQ","Eligible baseline diet","Passed recall QC","Stroke-free cohort"]
    for i,(r,label) in enumerate(zip(flow,labels)):
        x=.01+i*.253;ax.text(x,.70,label,transform=ax.transAxes,fontsize=10,color=INK)
        ax.text(x,.46,count(r["n"]),transform=ax.transAxes,fontsize=20,weight="bold",color=BLUE)
        if i:ax.text(x,.27,"−"+count(int(flow[i-1]["n"])-int(r["n"]))+" excluded",transform=ax.transAxes,fontsize=8,color="#52677a")
        if i<3: ax.annotate("",xy=(x+.232,.58),xytext=(x+.177,.58),xycoords="axes fraction",arrowprops=dict(arrowstyle="->",color="#849cab"))
    ax.text(.01,.04,f'UK Biobank  ·  {float(stroke["median_fu"]):.1f} years median follow-up  ·  {count(stroke["case"])} ischemic strokes  ·  {count(overall["case"])} overall strokes',transform=ax.transAxes,color=INK,fontsize=10)
    ax=axs[1];heading(ax,"b","Food-group prioritization")
    top=imp[:6][::-1];ax.barh(range(len(top)),[float(r["TotalGain_cv"]) for r in top],color=TEAL,height=.56)
    ax.set_yticks(range(len(top)),[r["Food"].replace("_"," ") for r in top],fontsize=8)
    ax.set_xlabel(f"Cross-validated gain   ·   {groups} food groups screened",fontsize=8)
    ax=axs[2];heading(ax,"c","Diet scores and ischemic stroke")
    top=sorted(patterns,key=lambda r:float(r["HR"]))[:6][::-1]
    for i,r in enumerate(top):
        x,lo,hi=map(float,[r["HR"],r["LCI"],r["HCI"]])
        ax.errorbar(x,i,xerr=[[x-lo],[hi-x]],fmt="o",color=TEAL if r["diet"]=="dose" else BLUE,capsize=2)
    ax.set_yticks(range(len(top)),[r["label"] for r in top],fontsize=8);ax.axvline(1,c=".55",lw=.8,ls="--")
    ax.set_xlabel("HR and 95% CI, P10 to P90  ·  six lowest of ten estimates",fontsize=8)
    for ax in axs[1:3]:
        ax.tick_params(length=0,labelsize=8);ax.spines[["right","left","top"]].set_visible(False)
        ax.xaxis.set_major_locator(MaxNLocator(5));ax.grid(axis="x",alpha=.13)
    ax=axs[3];heading(ax,"d","External comparison");ax.axis("off")
    ax.text(.01,.76,"NHANES 2003–2018",transform=ax.transAxes,fontsize=12,color=TEAL,weight="bold")
    ax.text(.01,.53,f'{count(nh["N"])} participants   ·   {count(nh["Cases"])} stroke cases',transform=ax.transAxes,fontsize=10)
    ax.text(.01,.22,"Two dietary recalls per participant\nSurvey-weighted odds of self-reported stroke",transform=ax.transAxes,fontsize=9,linespacing=1.6)
    ax=axs[4];heading(ax,"e","Score construction and biological follow-up");ax.axis("off")
    for y,title,body in [(.80,"DOSE  ·  0 to 9 points","11 intake criteria across nine domains"),(.49,"Blood biomarkers","Metabolite signature, mediation and protein pathways"),(.18,"Brain structure","Cortical thickness, regional volumes and white matter")]:
        ax.text(.01,y,title,transform=ax.transAxes,fontsize=10,weight="bold",color=BLUE)
        ax.text(.01,y-.15,body,transform=ax.transAxes,fontsize=8.5)
    stem=final/"Fig1.DOSE.overview"
    fig.savefig(extension(stem,".png"),dpi=300,bbox_inches="tight",facecolor="white");plt.close(fig)
    return status("Fig1","complete",stem,[],[uk/"00data/flow.csv",uk/"00data/tab_event.csv",uk/"02foodwas/food_group_map.csv",uk/"03ml/Food_Importance.csv",uk/"04score/pattern/pattern_continuous_10patterns.csv",base/"nhanes/NHANES_M2_results.csv"])


def trend_panel(base, audit):
    records = [r for r in read_csv(base/"ygb/02foodwas/group/Group_trend_cvd_stroke_i.csv") if r["model"]=="M2"]
    if not records: return None
    records.sort(key=lambda r:r["exposure"].lower())
    if len({r["exposure"] for r in records})!=len(records): raise ValueError("Duplicate M2 food-group trend")
    values = {r["exposure"]: math.copysign(-math.log10(max(float(r["P_trend"]),1e-300)),float(r["HR"])-1) for r in records}
    threshold=-math.log10(.05)
    limit=max(threshold,max(abs(v) for v in values.values()))*1.09
    fig,axes=plt.subplots(1,3,figsize=(12.9,4.0),layout="constrained",sharex=True)
    chunk=math.ceil(len(records)/len(axes))
    for i,ax in enumerate(axes):
        section=records[i*chunk:(i+1)*chunk]
        for y,r in enumerate(section):
            value=values[r["exposure"]]; color=TEAL if value<0 else "#AE633D"
            ax.hlines(y,0,value,color=color,linewidth=1)
            ax.plot(value,y,"o",color=color,markersize=3)
        ax.axvline(0,color="0.42",lw=.6)
        for cut in [-threshold,threshold]: ax.axvline(cut,color="0.65",ls="--",lw=.65)
        ax.set_yticks(range(len(section)),[r["exposure"].replace("_"," ") for r in section],fontsize=8)
        ax.set_xlim(-limit,limit); ax.invert_yaxis()
        ax.spines[["left","top","right"]].set_visible(False);ax.tick_params(length=0)
    fig.supxlabel("Signed −log₁₀(P for trend)    ·    left, lower hazard with higher intake    ·    dashed, nominal P = 0.05",fontsize=9)
    path=audit/"Fig2b.food_trends.png";fig.savefig(path,dpi=300);plt.close(fig)
    return path


def family_panel(base, audit):
    records = [r for r in read_csv(base/"ygb/04score/otherOutcomes/Plot_DOSE_OutcomeWide_M1.csv") if r["scale"]=="P10-P90" and r["model"]=="M1"]
    if not records: return None
    if len({r["outcome"] for r in records})!=len(records): raise ValueError("Duplicate outcome in M1 P10-P90 analysis")
    counts={}
    for r in records:
        q=number(r["FDR"]);hr=number(r["HR"])
        if q is None or hr is None: raise ValueError("Incomplete M1 outcome result: "+r["outcome"])
        bucket=0 if q<.05 and hr<1 else 1 if q<.05 else 2
        counts.setdefault(r["Category"],[0,0,0])[bucket]+=1
    families=sorted(counts,key=lambda key:(-sum(counts[key]),key))
    fig,axes=plt.subplots(1,2,figsize=(11.5,2.8),layout="constrained",sharex=True)
    for block,ax in enumerate(axes):
        half=math.ceil(len(families)/2); labels=families[block*half:(block+1)*half]
        starts=[0]*len(labels)
        for idx,(name,color) in enumerate((("Lower HR, FDR < 0.05",TEAL),("Higher HR, FDR < 0.05","#AE633D"),("FDR ≥ 0.05","#d5dce0"))):
            v=[counts[k][idx] for k in labels];ax.barh(range(len(labels)),v,left=starts,label=name,color=color,height=.62)
            starts=[a+b for a,b in zip(starts,v)]
        ax.set_yticks(range(len(labels)),labels,fontsize=8);ax.invert_yaxis()
        ax.spines[["left","top","right"]].set_visible(False);ax.tick_params(length=0)
        ax.set_xlabel("Number of outcomes",fontsize=9)
    axes[1].legend(loc="lower right",fontsize=7,frameon=False)
    path=audit/"Fig4b.disease_families.png";fig.savefig(path,dpi=300);plt.close(fig)
    return path


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path, help="analysis/diet root")
    args = parser.parse_args(argv)
    output = args.output.resolve()
    final = output / "paper/dose"
    base = final
    (final / "_audit").mkdir(parents=True, exist_ok=True)
    final.mkdir(parents=True, exist_ok=True)
    rows = [overview(base, final)]
    food = {"a":dict(label="Intake categories and incident ischemic stroke",source=choose(base/"ygb/02foodwas/group/figures/food_group_MYTH_circular_ref_first_ordered")),
            "b":dict(label="Continuous trends across all food groups",source=trend_panel(base,final/"_audit"))}
    rows.append(compose(final/"Fig2.DOSE.foodwas","Fig2","Food groups and ischemic stroke",food,[[(1.,["a","b"])]]))
    comparison = stroke_comparison(base, final)
    panels = {
        "a": dict(label="Food prioritization and cumulative association", source=choose(base / "ygb/03ml/figures/Fig_ML_pAB_Cox")),
        "b": dict(label="DOSE scoring criteria", source=choose(base / "ygb/04score/figures/Fig_DOSE9HALF")),
        "c": dict(label="Food intake and score distribution", source=choose(base / "ygb/04score/figures/Fig_DOSE_adherence")),
        "d": dict(label="Ten dietary patterns and ischemic stroke", source=choose(base / "ygb/04score/pattern/figures/Fig_Pattern_Stroke_Forest_M2")),
        "e": dict(label="DOSE quartiles and spline association", source=choose(base / "ygb/04score/pattern/figures/Fig_DOSE_Quartiles_RCS_M2")),
        "f": dict(label="Incident stroke in UK Biobank and prevalent stroke in NHANES", source=comparison),
    }
    rows.append(compose(final / "Fig3.DOSE.score", "Fig3", "DOSE construction and stroke associations", panels,
                        [[(.51, ["a","d"]), (.49, ["b","c","e"])], [(1., ["f"])]]))
    outcomes = {"a":dict(label="Model 1 hazard ratios and 95% confidence intervals",source=choose(base/"ygb/04score/otherOutcomes/figures/Fig_DOSE_OutcomeWide_M1_ChapterForest_P10P90")),
                "b":dict(label="Outcome-wide associations by disease family",source=family_panel(base,final/"_audit"))}
    rows.append(compose(final/"Fig4.DOSE.outcomes","Fig4","DOSE and incident health outcomes",outcomes,[[(1.,["a","b"])]]))
    mechanism = {
        "a-j": dict(label="Metabolomic, inflammatory and proteomic correlates", source=choose(base / "ygb/05mechanism/summary_figures/Fig_s4_mechanism_summary")),
        "k": dict(label="Brain structural correlates", source=choose(base / "ygb/05mechanism/04mri/figures/main/Figure4_MRI")),
    }
    enrichment = base / "ygb/05mechanism/protein/M2/PPI_pathway/Top_significant_pathways/Enrichr_default_background.csv"
    if not read_csv(enrichment):
        mechanism["j"] = dict(label="Enrichr default-background source",source=None)
    rows.append(compose(final / "Fig5.DOSE.mechanisms", "Fig5", "Biological correlates of DOSE", mechanism,
                        [[(1., ["a-j","k"])]]))
    for record in rows:
        for key in ("pdf","png","sources"):
            if record[key]:
                record[key] = "; ".join(str(Path(x).relative_to(output)) for x in record[key].split("; "))
    path = final / "_audit/composite_status.tsv"
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["figure", "status", "pdf", "png", "missing_panels", "sources"], delimiter="\t")
        writer.writeheader(); writer.writerows(rows)
    for row in rows:
        print(f"{row['figure']}: {row['status']}" + (f" ({row['missing_panels']})" if row['missing_panels'] else ""))
    print(f"Saved figure status: {path}")
    failed = [r for r in rows if r["status"]!="complete"]
    if failed:
        raise SystemExit("Missing figure inputs: " + ", ".join(r["figure"]+" ("+r["missing_panels"]+")" for r in failed))


if __name__ == "__main__":
    main()
