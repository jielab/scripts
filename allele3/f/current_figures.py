"""Draw the five manuscript figures directly from allele3/paper/ng TSVs."""
import argparse
from pathlib import Path
import hashlib
import json
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

POPS = ("ALL", "AFR")
POP_NAMES = {"ALL": "Pooled", "AFR": "AFR"}
TEAL, ORANGE, GREY = "#126B70", "#AD5026", "#566776"
BANDS = ["01_05", "05_10", "10_20", "20_30", "30_40", "40_50"]
BAND_LABELS = ["1–5", "5–10", "10–20", "20–30", "30–40", "40–50"]
COHORTS = [("gnomad", "gnomAD", TEAL), ("allofus", "All of Us", ORANGE)]
PALETTE = LinearSegmentedColormap.from_list("density", ["#edf6f5", "#b4d9d5", "#70aaa7", "#337d80", "#17494e"])
MAIN_STYLE = {"font.family": "DejaVu Sans", "font.size": 8.8, "axes.labelsize": 9,
                     "axes.titlesize": 10.5, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.labelcolor": "#252d32", "axes.edgecolor": "#78858b", "axes.linewidth": .7,
                     "xtick.major.width": .65, "ytick.major.width": .65, "xtick.color": "#35424a",
                     "ytick.color": "#35424a", "legend.frameon": False, "legend.fontsize": 8.2,
                     "pdf.fonttype": 42, "figure.facecolor": "white", "savefig.facecolor": "white"}


def panel(ax, letter, title):
    ax.set_title(r"$\mathbf{" + letter + r"}$" + "   " + title, loc="left", pad=9)


def rule(ax, which="x"):
    ax.set_axisbelow(True)
    ax.grid(axis=which, linewidth=.55, color="#e1e6e7")


def mark(ax, x, lo, hi, y, color, marker="o", open_marker=False):
    ax.errorbar(x, y, xerr=[[x-lo], [hi-x]], fmt=marker, ms=5.3, color=color,
                mfc="white" if open_marker else color, mew=1.1, capsize=2.3, lw=1.15)


def save(fig, out, number):
    for ext, kwargs in [("png", {"dpi": 340}), ("pdf", {})]:
        fig.savefig(out / f"Fig{number}.{ext}", bbox_inches="tight", pad_inches=.08, **kwargs)
    plt.close(fig)


def spectrum(root, out):
    tab = pd.read_table(root / "tables/each/T1b_base_evidence.tsv")
    flow = pd.read_table(root / "source_data/flow.tsv").pivot(index="reason", columns="population", values="n")
    fig, (a,b) = plt.subplots(2, 1, figsize=(7.1, 5.05), layout="constrained", height_ratios=[1.05,1])
    panel(a, "a", "Sites by number of observed ALTs")
    fields = ["one_observed_alt_sites", "two_observed_alt_sites", "three_observed_alt_sites"]
    for j, (cohort, label, color) in enumerate(COHORTS):
        row = tab.query("target==@cohort and population=='ALL'").iloc[0]
        counts = row[fields].astype(int).to_numpy()
        if (counts < 0).any() or counts.sum() > row.sites:
            raise ValueError("Inconsistent pooled ALT multiplicity counts")
        for x, n in enumerate(counts):
            pos = x+(j-.5)*.28
            a.bar(pos,n/1e6,.245,color=color,label=label if x==0 else None,zorder=2)
            a.annotate(f"{n/1e6:.2f}",(pos,n/1e6),xytext=(0,4),textcoords="offset points",
                       ha="center",fontsize=8)
    a.set_yscale("log")
    a.set_ylim(.6,max(2300, a.dataLim.ymax * 1.6))
    a.set_yticks([1,10,100,1000],["1","10","100","1,000"])
    a.set_xticks(range(3),["One ALT","Two ALTs","Three ALTs"])
    a.set_ylabel("Sites (millions, log scale)")
    a.legend(loc="upper right",ncol=2)
    rule(a, "y")
    panel(b,"b","Count-supported gnomAD anchors and cross-catalogue confirmation")
    for y, pop in enumerate(POPS):
        n,m = flow.loc["gnomad_anchor",pop],flow.loc["peer_anchor_confirmed",pop]
        b.barh(y,n/1e6,height=.43,color="#dbe1e3")
        b.barh(y,m/1e6,height=.43,color=TEAL)
        b.text(m/1e6-.13,y,f"{m:,.0f}",ha="right",color="white",va="center",weight="bold",fontsize=8.5)
        b.text(n/1e6+.13,y,f"{n:,.0f}",va="center",fontsize=8.3,color="#303d45")
    b.set_yticks([0,1],["Pooled","AFR"])
    b.invert_yaxis()
    b.set_xlim(0,max(13.9, flow.loc["gnomad_anchor"].max() * 1.16e-6))
    b.set_xlabel("Anchors (millions)")
    rule(b)
    b.legend([plt.Rectangle((0,0),1,1,color=TEAL),plt.Rectangle((0,0),1,1,color="#dbe1e3")],
             ["Anchor ALT confirmed in All of Us","All eligible gnomAD anchors"],loc="lower center",
             bbox_to_anchor=(.5,-.52),ncol=2)
    save(fig,out,1)


def tile(ax, frame, field, maximum, fmt):
    bands = ["1","2-5","6-20","21+"]
    counts = range(1, int(frame.rarer_AC.max()) + 1)
    arr = frame.pivot(index="partner_AC_band",columns="rarer_AC",values=field).reindex(index=bands,columns=counts).to_numpy()*100
    palette=PALETTE.copy()
    palette.set_bad("#f1f2f2")
    ax.imshow(np.ma.masked_invalid(arr),aspect="auto",norm=Normalize(0,maximum),cmap=palette)
    for i,j in np.ndindex(arr.shape):
        val=arr[i,j]
        s=fmt.format(val) if np.isfinite(val) else "–"
        ax.text(j,i,s,ha="center",va="center",color=("white" if val/maximum>.61 else "#27343a") if np.isfinite(val) else "#879399",fontsize=8.6)
    ax.set_xticks(range(len(counts)),counts)
    ax.set_yticks(range(4),["1","2–5","6–20","≥21"])
    ax.set_xticks(np.arange(-.5,len(counts),1),minor=True)
    ax.set_yticks(np.arange(-.5,4,1),minor=True)
    ax.grid(which="minor",color="white",lw=1.15)
    ax.tick_params(which="both",length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_ylabel("Partner ALT count")


def pooling(root, out):
    tab = pd.read_table(root/"tables/population/sampling.tsv",dtype={"partner_AC_band":str})
    fig, (a,b) = plt.subplots(2,1,figsize=(7.1,4.45),layout="constrained")
    panel(a,"a","Two ALTs reported in different groups (% of sites)")
    tile(a,tab,"observed_fraction",75,"{:.1f}")
    panel(b,"b","Excess over the upper sampling expectation (percentage points)")
    tile(b,tab,"excess_over_upper",25,"{:.1f}")
    b.set_xlabel("Rarer ALT count")
    save(fig,out,2)


def frequency(root, out):
    ef = pd.read_table(root/"tables/hypotheses/dose/effects.tsv").query("impact=='all'")
    fig,ax=plt.subplots(2,2,figsize=(7.1,5.5),layout="constrained",height_ratios=[1,1.07])
    categories = ["exactly_one","both","any"]
    for j,pop in enumerate(POPS):
        a,b = ax[:,j]
        panel(a,"ab"[j],f"Any extra base, {POP_NAMES[pop].lower() if pop=='ALL' else pop}")
        g=ef.query("population==@pop and design=='dose' and measure=='risk' and endpoint=='any'").set_index("band").loc[BANDS]
        x=np.arange(6)
        gcol=GREY
        a.errorbar(x,g.estimate,yerr=[g.estimate-g.ci_low,g.ci_high-g.estimate],color=gcol,marker="o",ms=4.5,lw=1.05,capsize=2.4)
        a.set_xticks(x,BAND_LABELS,rotation=27,ha="right")
        a.set_ylim(0,max(15.2,g.ci_high.max()*1.05))
        a.set_xlabel("Anchor minor allele frequency (%)")
        a.set_ylabel("Reports per 100,000 anchors" if j==0 else "")
        rule(a,"y")
        panel(b,"cd"[j],f"Balanced minus low, {POP_NAMES[pop].lower() if pop=='ALL' else pop}")
        b.axvline(0,color="#606a72",lw=.8)
        for i,key in enumerate(categories):
            for d,(design,color,mk) in enumerate([("extremes",TEAL,"o"),("dose",ORANGE,"s")]):
                row=ef.query("population==@pop and design==@design and measure=='RD_vs_first' and endpoint==@key and band=='40_50'").iloc[0]
                mark(b,row.estimate,row.ci_low,row.ci_high,i+(d-.5)*.29,color,mk)
        b.set_yticks(range(3),["One extra","Both extras","Any extra"] if j==0 else ["","",""])
        b.set_ylim(2.55,-.55)
        b.set_xlim(min(-4.1, b.dataLim.xmin-.06), max(4.1,b.dataLim.xmax+.06))
        if b.get_xlim() == (-4.1,4.1):
            b.set_xticks([-4,-2,0,2,4])
        b.set_xlabel("Difference per 100,000 anchors")
        rule(b)
    labels=[Line2D([],[],color=c,marker=m,lw=1.1,ms=4.7,label=l) for c,m,l in
            [(TEAL,"o","Common support across two extreme bands"),(ORANGE,"s","Common support across all six bands")]]
    fig.legend(handles=labels,loc="outside lower center",ncol=2)
    save(fig,out,3)


def substitutions(root, out):
    d=pd.read_table(root/"tables/changes.tsv")
    omit=pd.read_table(root/"tables/omissions.tsv")
    sub=["C→A","C→G","C→T","T→A","T→C","T→G"]
    fig,(a,b)=plt.subplots(1,2,figsize=(7.1,3.55),layout="constrained",width_ratios=[.92,1.12])
    panel(a,"a","Both-extra event counts")
    mat=d.set_index(["change","population","MAF_bin"]).extra_two.unstack(["population","MAF_bin"]).loc[sub,[(pop,band) for pop in POPS for band in ["01_05","40_50"]]].to_numpy()
    a.imshow(mat,cmap=PALETTE,norm=Normalize(0,mat.max()),aspect="auto")
    for i,j in np.ndindex(mat.shape):
        a.text(j,i,str(mat[i,j]),ha="center",va="center",fontsize=9.4,color="white" if mat[i,j]>mat.max()*.61 else "#28363b")
    a.set_xticks(range(4),["1–5","40–50","1–5","40–50"])
    a.set_xlabel("Anchor MAF (%)")
    a.set_yticks(range(6),sub)
    a.set_xticks(np.arange(-.5,4,1),minor=True)
    a.set_yticks(np.arange(-.5,6,1),minor=True)
    a.grid(which="minor",color="white",linewidth=1)
    a.tick_params(which="both",length=0)
    a.axvline(1.5,color="white",lw=3)
    for k,label in enumerate(["Pooled","AFR"]):
        a.text(.25+k*.5,1.015,label,transform=a.transAxes,ha="center",va="bottom",fontsize=8.4)
    a.set_title(r"$\mathbf{a}$   Both-extra event counts",loc="left",pad=22)
    for spine in a.spines.values():
        spine.set_visible(False)
    b.set_title(r"$\mathbf{b}$   Omitting one substitution class",loc="left",pad=22)
    b.axvline(0,color="#667177",lw=.8)
    for i,(pop,col,mk) in enumerate([("ALL",TEAL,"o"),("AFR",ORANGE,"s")]):
        z=omit.loc[omit.population.eq(pop)].set_index("omitted").loc[["none",*sub]]
        y=np.arange(7)+(i-.5)*.22
        b.scatter(z.RD,y,c=col,s=25,marker=mk,label=POP_NAMES[pop],zorder=3)
    b.axhline(.5,color="#c9d0d2",lw=.8)
    b.set_yticks(range(7),["None",*sub])
    b.set_ylim(6.5,-.55)
    b.set_xlabel("Rate difference per 100,000 anchors")
    b.set_xlim(min(-.3,b.dataLim.xmin-.08),max(2.05,b.dataLim.xmax+.12))
    b.legend(loc="lower right",ncol=1)
    rule(b)
    save(fig,out,4)


def functional(root,out):
    weak=pd.read_table(root/"tables/weak_pairs.tsv")
    cal=pd.read_table(root/"tables/calibration.tsv")
    fig,(a,b)=plt.subplots(2,1,figsize=(7.1,5.75),layout="constrained")
    panel(a,"a","Distance between lower-frequency ALTs relative to the other ALT pairs")
    panel(b,"b","Preference for the reported extra base above the cross-fitted expectation")
    rows=[("PHRED","ALL"),("PHRED","AFR"),("SPLICE","ALL"),("SPLICE","AFR")]
    for axis in [a,b]:
        axis.axvline(0,lw=.85,color="#57656d")
        axis.axhline(1.5,lw=.7,color="#d8dfe1")
        axis.set_yticks(range(4),["AVI PHRED · pooled","AVI PHRED · AFR","Splicing · pooled","Splicing · AFR"])
        axis.set_ylim(3.55,-.55)
        rule(axis)
    for i,(score,pop) in enumerate(rows):
        for k,(target,name,col) in enumerate(COHORTS):
            z=weak.query("scale==@score and population==@pop and target==@target").iloc[0]
            mark(a,z.estimate*100,z.ci_low*100,z.ci_high*100,i+(k-.5)*.31,col,["o","s"][k])
        for k,(setting,col) in enumerate([("context_change",TEAL),("context_change_MAF_AN",ORANGE)]):
            z=cal.query("score==@score and population==@pop and strata==@setting").iloc[0]
            mark(b,z.excess*100,z.ci_low*100,z.ci_high*100,i+(k-.5)*.31,col,["o","s"][k])
    a.set_xlim(min(-4.15,a.dataLim.xmin-.1),max(2.0,a.dataLim.xmax+.1))
    a.set_xlabel("Mean difference (% of within-site score range)")
    b.set_xlim(min(-34,b.dataLim.xmin-1),max(34,b.dataLim.xmax+1))
    b.set_xlabel("Observed minus expected wins (percentage points)")
    for ax,labels in [(a,["gnomAD","All of Us"]),(b,["Context and substitution","Context, substitution, MAF and AN"])]:
        hs=[Line2D([],[],color=c,marker=m,lw=0,ms=5,label=lab) for c,m,lab in zip([TEAL,ORANGE],["o","s"],labels)]
        ax.legend(handles=hs,loc="lower center",bbox_to_anchor=(.5,-.39),ncol=2)
    save(fig,out,5)


SOURCES = [
        (1, "a", "tables/each/T1b_base_evidence.tsv", "Pooled counts by number of ALT identities with positive evidence."),
        (1, "b", "source_data/flow.tsv", "Count-qualified anchors and anchors passing cross-catalogue confirmation."),
        (2, "a,b", "tables/population/sampling.tsv", "Observed pool-only fraction and excess above the conservative finite-sampling bound."),
        (3, "a,b", "tables/hypotheses/dose/effects.tsv", "All-impacts any-extra rates on six-band common support; chromosome-jackknife intervals."),
        (3, "c,d", "tables/hypotheses/dose/effects.tsv", "All-impacts risk differences on two-band and six-band support; chromosome-jackknife intervals."),
        (4, "a", "tables/changes.tsv", "Crude both-extra counts by oriented anchor substitution and MAF band."),
        (4, "b", "tables/omissions.tsv", "Both-extra rate differences after substitution-only standardization and class omission."),
        (5, "a", "tables/weak_pairs.tsv", "Masked shared-frame frequency-ranked ALT score differences; genomic-block bootstrap intervals."),
        (5, "b", "tables/calibration.tsv", "Leave-one-chromosome-out choice probabilities, two calibration schemes; chromosome-jackknife intervals."),
    ]


SUPPLEMENT_SOURCES = [
    ("S1", "a,b", "tables/each/T1_scan_counts.tsv", "Multi-ALT site counts by ALT reporting threshold."),
    ("S2", "all", "tables/population/sampling.tsv", "Excess pool-only fractions and chromosome-jackknife intervals."),
    ("S3", "a,b", "tables/raw.tsv", "Counts before common-support filtering."),
    ("S3", "a,b", "tables/support.tsv", "Counts retained on common support."),
    ("S4", "a,b", "tables/dose.tsv", "Standardized both-extra rates divided by any-extra rates."),
    ("S4", "a,b", "tables/support.tsv", "Observed both-extra event counts."),
    ("S5", "a,b", "tables/calibration.tsv", "Calibration retention and interval width."),
    ("S6", "a", "tables/each/T8b_matched_alt_similarity.tsv", "Two reported ALTs and an unreported candidate."),
    ("S6", "b", "tables/weak_pairs.tsv", "Normalized lower-frequency pair contrast at three-ALT sites."),
    ("S7", "a,b", "tables/erv_support.tsv", "Endogenous retrovirus families in native and shared universes."),
    ("S8", "a", "tables/each/S1_pca_counts.tsv", "Ancient PCA sample across age bands."),
    ("S8", "b", "tables/each/S23_ancient_coverage.tsv", "Ancient ALT representation in selected ERV families."),
]


def missing_sources(root, sources=SOURCES):
    return unavailable_tables(root, {row[2] for row in sources})


def unavailable_tables(root, names):
    missing = []
    for name in sorted(names):
        path = root / name
        if not path.is_file():
            missing.append(name)
            continue
        with path.open("rb") as handle:
            handle.readline()
            if not any(line.strip() for line in handle):
                missing.append(name)
    return missing


def input_hashes(root, sources):
    files = sorted({row[2] for row in sources})
    return {name: hashlib.sha256((root / name).read_bytes()).hexdigest() for name in files}


def public_reanalyses(root, out):
    """Run the same estimators used for the manuscript without private cohort files."""
    cross = Path("tables/cross_cohort")
    rates = [str(cross / pop / "rates.tsv") for pop in POPS]
    targets = [str(cross / pop / "profile_targets.tsv") for pop in POPS]
    modules = [
        ("h1_codetection", "--paper-root", root,
         ["source_data/standardized_rates.tsv", "source_data/deletion.tsv", *rates]),
        ("anchor_chemistry", "--cross-root", root / cross, targets),
    ]
    rows = []
    for module, option, source_root, required in modules:
        missing = unavailable_tables(root, required)
        if missing:
            rows.append((module, "unavailable", ", ".join(missing)))
            print(f"[manuscript] {module} unavailable. Missing tables: " + ", ".join(missing), flush=True)
            continue
        destination = out / module
        program = Path(__file__).resolve().parent / "hypotheses" / (module + ".py")
        subprocess.run([sys.executable, str(program), option, str(source_root),
                        "--out", str(destination)], check=True)
        # The archive is published by renaming the staging directory. Preserve
        # stable paper/ng-relative provenance instead of recording its temporary path.
        settings = destination / "settings.json"
        metadata = json.loads(settings.read_text())
        if module == "h1_codetection":
            metadata["inputs"] = str(cross)
        else:
            metadata["input"] = {pop: str(cross / pop / "profile_targets.tsv") for pop in POPS}
        metadata["input_sha256_relative_to_ng"] = {
            name: hashlib.sha256((root / name).read_bytes()).hexdigest() for name in required
        }
        metadata["program_sha256"] = hashlib.sha256(program.read_bytes()).hexdigest()
        settings.write_text(json.dumps(metadata, indent=2) + "\n")
        outputs = sorted(str(p.relative_to(out)) for p in destination.glob("*.tsv"))
        rows.append((module, "complete", ", ".join(outputs)))
    pd.DataFrame(rows, columns=["module", "status", "outputs_or_missing_inputs"]).to_csv(
        out / "Analysis_availability.tsv", sep="\t", index=False
    )


def build(root, out):
    """Populate a fresh directory. Publication is handled by paper_workflow."""
    missing = missing_sources(root)
    if missing:
        raise FileNotFoundError("Missing manuscript figure sources under " + str(root) + ": " + ", ".join(missing))
    out.mkdir(parents=True, exist_ok=True)
    with plt.rc_context():
        plt.rcdefaults()
        plt.rcParams.update(MAIN_STYLE)
        for draw in (spectrum, pooling, frequency, substitutions, functional):
            draw(root, out)
    public_reanalyses(root, out)
    sources = list(SOURCES)
    absent = missing_sources(root, SUPPLEMENT_SOURCES)
    if not absent:
        from hypotheses import manuscript_supp_figures
        with plt.rc_context():
            plt.rcdefaults()
            manuscript_supp_figures.build(root, out)
        sources.extend(SUPPLEMENT_SOURCES)
    pd.DataFrame(sources, columns=["figure", "panel", "source_relative_to_paper_ng", "measure"]).to_csv(
        out / "Figure_sources.tsv", sep="\t", index=False
    )
    manifest = {"source_hashes": input_hashes(root, sources),
                "renderer_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                "supplementary_missing": absent}
    if not absent:
        manifest["supplementary_renderer_sha256"] = hashlib.sha256(Path(manuscript_supp_figures.__file__).read_bytes()).hexdigest()
    else:
        print("[manuscript] Supplementary series unavailable. Missing tables: " + ", ".join(absent), flush=True)
    (out / ".allele3-manuscript").write_text(json.dumps(manifest, indent=2) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--paper-root", type=Path, required=True, help="Path to allele3/paper/ng")
    p.add_argument("--out", type=Path, required=True, help="Fresh output directory")
    args = p.parse_args()
    if args.out.is_dir() and any(args.out.iterdir()):
        p.error("For atomic replacement use allele3.paper.sh manuscript, or supply a fresh --out.")
    build(args.paper_root, args.out)


if __name__ == "__main__":
    main()
