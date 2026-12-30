"""Draw and optionally verify the four main figures, seven supplements and graphical abstract."""

# Rebuild the four EHJ research figures and seven supplements, in manuscript order.
import math
import numpy as np
import pandas as pd
import ehj_revision_figures as v
import matplotlib as mpl
import matplotlib.pyplot as plt
from ehj_figure5 import figure5_data
from ehj_figure5 import panel

ASSAYS = ("NMR", "Routine blood")


def select_rows(s, inc):
    """Both tasks use fixed scores. The 10-y refitted models belong in Table S11 only."""
    h = s["window_auc"].query("window == 'Full follow-up'").set_index("panel", verify_integrity=True)
    t = inc["history_transfer"].query("metric == 'AUC'").set_index("model", verify_integrity=True)
    test = inc["split"].set_index("role", verify_integrity=True).loc["test"]
    rows = []
    for name in ASSAYS:
        a = h.loc[name]
        b = t.loc[name]
        rows.append(("History", name, a.prior+a.comparison, a.prior, a.auc, a.lower, a.upper))
        rows.append(("Ten-year", name, test.N, test.events, b.estimate, b.lower, b.upper))
    d = pd.DataFrame(rows, columns=["task", "model", "N", "events_or_prior", "auc", "lower", "upper"])
    if not ((0 <= d.lower) & (d.lower <= d.auc) & (d.auc <= d.upper) & (d.upper <= 1)).all():
        raise ValueError("Unusable AUC or confidence limits in Figure 2d")
    if not (d.groupby("task")[["N", "events_or_prior"]].nunique() == 1).all().all():
        raise ValueError("Mismatched assay denominators")
    return d


def timing(s):
    f = v.main1(s)
    first, flow = f.axes[:2]
    v.title(first, "a", "CAD records before and after baseline")
    first.set_xlabel("Time relative to baseline")
    for text in flow.texts:
        text.set_text({"Prior CAD to sampling": "Prior CAD to baseline",
                       "Sampling to hospital": "Baseline to hospital"}.get(text.get_text(), text.get_text()))
    return f


def discrimination(s, rows):
    # Keep the physical sizes of the original A-C axes and extend the same vector canvas.
    f = v.main2(s)
    f.canvas.draw()
    f.set_layout_engine("none")
    height = f.get_figheight()
    extra = 2.42
    total = height + extra
    f.set_figheight(total)
    for ax in f.axes:
        x, y, w, h = ax.get_position().bounds
        ax.set_position((x, (y*height+extra)/total, w, h*height/total))

    def label(x, y, text, **kwargs):
        f.text(x, y/total, text, va="center", **kwargs)
    label(.014, 2.285, "d", fontsize=15, weight="bold", color="black")
    label(.048, 2.285, "The same baseline scores in two clinical settings", fontsize=11.4, weight="bold")
    label(.741, 2.015, "AUC (95% CI)", fontsize=9.2, weight="bold")
    a = f.add_axes([.415, .545/total, .3, 1.37/total])
    a.set_xlim(min(.47, rows.lower.min()-.015), max(.84, rows.upper.max()+.015))
    a.set_ylim(0, 1.37)
    a.set_xticks([.50, .60, .70, .80])
    a.set_yticks([])
    a.spines["left"].set_visible(False)
    a.axvline(.5, ls="--", lw=1, color=v.GREY)
    a.set_xlabel("AUC (chance = 0.50)")
    for task, header, top in [("History", "CAD documented before baseline", 1.70),
                              ("Ten-year", "First hospital CAD within ten years", 1.00)]:
        group = rows[rows.task.eq(task)].set_index("model")
        first = group.loc["NMR"]
        text = (f"{first.events_or_prior:,.0f} prior histories in {first.N:,.0f} hospital cases"
                if task=="History" else f"{first.events_or_prior:,.0f} events in {first.N:,.0f} participants")
        label(.029, top-.06, header, fontsize=10, weight="bold")
        label(.029, top-.257, text, fontsize=8.5)
        for j, (model, color, marker) in enumerate([("NMR", v.TEAL, "o"), ("Routine blood", v.INDIGO, "s")]):
            r = group.loc[model]
            y = top-j*.216
            a.errorbar(r.auc, y-.545, xerr=[[r.auc-r.lower], [r.upper-r.auc]],
                       fmt=marker, color=color, ms=5.4, capsize=3, lw=1.45, capthick=1.05)
            label(.741, y, f"{model}   {r.auc:.2f} ({r.lower:.2f}–{r.upper:.2f})",
                  color=color, fontsize=8.5)
    return f


def ldl(s, out):
    original = figure5_data(s["bwas_priority"], s["bwas_sensitivity"])
    d = original.copy()
    # Scale estimates, both CI limits and the matched-random-exclusion limits together.
    cols = ["estimate", "lower95", "upper95", "random_p025", "random_p975"]
    d["scale"] = np.where(d.panel == "a", 1, 100)
    d[cols] = original[cols].mul(d.scale, axis=0)
    d.to_csv(out/"Figure4_source.csv", index=False)
    with mpl.rc_context():
        mpl.rcdefaults()
        mpl.rcParams.update({"font.family":"DejaVu Sans", "font.size":8.7, "pdf.fonttype":42, "axes.unicode_minus":True})
        f = plt.figure(figsize=(7.2,6.32), facecolor="white")
        panel(f,d,"a","Routine LDL cholesterol and subsequent hospital CAD",[.422,.792,.288,.143],
              (.956,1.077),[.96,1,1.04,1.07],[2,1,0],"Hazard ratio per SD")
        panel(f,d,"b","Change in the CAD association after excluding prior history",[.422,.467,.288,.220],
              (-1,9),[0,4,8],[4.2,3.2,2.2,.85,-.15],"Change in log hazard ratio × 100")
        panel(f,d,"c","Change in the LDL cholesterol association across six outcomes",[.422,.092,.288,.268],
              (-1.4,9),[0,4,8],list(range(5,-1,-1)),"Change in log hazard ratio × 100")
        labels = [t for t in f.texts if t.get_position()[0] == .734]
        if len(labels) != len(d):
            raise ValueError("Each LDL row must have exactly one annotation")
        for label, r in zip(labels, d.itertuples()):
            label.set_text(f"{r.estimate:.2f} ({r.lower95:.2f}–{r.upper95:.2f})")
        f.savefig(out/"Figure4.pdf")
        f.savefig(out/"Figure4.png", dpi=600)
        f.savefig(out/"Figure4.jpg", dpi=600, facecolor="white",
                  pil_kwargs={"quality":98,"subsampling":0,"optimize":True})
        plt.close(f)


def by_interval(s):
    f = v.supp4(s)
    f.axes[0].set_ylabel("AUC for history ≥5 years before baseline")
    return f


def six_outcomes(s):
    d = s["six_panels"].query("panel == 'met_bbc'")
    if len(d) != 6 or not ((d.lower <= d.auc) & (d.auc <= d.upper)).all():
        raise ValueError("Invalid six-outcome panel")
    f = v.supp5(s)
    # Ensure the whiskers remain visible if a revised outcome crosses the old boundaries.
    left = min(.48, math.floor(100*(d.lower.min()-.01))/100)
    right = max(.91, math.ceil(100*(d.upper.max()+.01))/100)
    f.axes[1].set_xlim(left, right)
    return f


def history_roc(s):
    # The submitted supplement shows full follow-up and >10 y (not the pipeline's S8 windows).
    f = v.fig(8.5,4.45)
    g = v.axes(f,1,2,wspace=.09)
    for j, (window, heading) in enumerate([("Full follow-up", "All first hospital CAD cases"),
                                          ("After ten years", "First code after ten years")]):
        a = f.add_subplot(g[j])
        v.title(a, "ab"[j], heading)
        scores = s["window_auc"].query("window == @window").set_index("panel", verify_integrity=True)
        for model, color, line in [("Combined", v.INK, "-"), ("NMR", v.PINK, "--"),
                                   ("Routine blood", v.TEAL, ":")]:
            curve = s["window_roc"].query("window == @window and panel == @model")
            score = scores.loc[model]
            if not curve.fpr.is_monotonic_increasing or not curve.tpr.is_monotonic_increasing:
                raise ValueError(f"Unordered ROC curve for {window}, {model}")
            area = (np.diff(curve.fpr.to_numpy()) * (curve.tpr.to_numpy()[:-1]+curve.tpr.to_numpy()[1:])/2).sum()
            np.testing.assert_allclose(area, score.auc, atol=1e-10, rtol=0)
            a.plot(curve.fpr,curve.tpr,color=color,ls=line,lw=1.5,label=f"{model}   {score.auc:.2f}")
        v.rocaxis(a)
        a.set(xlabel="False-positive rate (no earlier CAD evidence)", ylabel="Sensitivity for prior CAD")
        a.legend(loc="lower right", title=f"{score.prior:,.0f} prior / {score.comparison:,.0f} comparators",title_fontsize=8)
    return f


def render(s, rows, out):
    rows.to_csv(out/"Figure2d_source.csv", index=False)
    s["six_panels"].to_csv(out/"FigureS5_source.csv", index=False)
    for name, fn in [
        ("Figure1", timing), ("Figure2", lambda z: discrimination(z, rows)), ("Figure3", v.main3),
        ("FigureS1", v.supp1), ("FigureS2", v.supp2), ("FigureS3", v.supp3), ("FigureS4", by_interval),
        ("FigureS5", six_outcomes), ("FigureS6", v.supp7), ("FigureS7", history_roc),
    ]:
        print("Drawing", name, flush=True)
        v.save(fn(s), out, name)
    print("Drawing Figure4", flush=True)
    ldl(s, out)


# Data binding for two native PowerPoint layouts, with optional headless rendering.
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile, ZIP_DEFLATED
import shutil
import subprocess
import json
from lxml import etree as ET

SLIDE = "ppt/slides/slide1.xml"
ASSETS = Path(__file__).with_name("assets")
NS = {"p": "http://schemas.openxmlformats.org/presentationml/2006/main",
      "a": "http://schemas.openxmlformats.org/drawingml/2006/main"}


def bind(layout, target, data, rows, counts):
    with ZipFile(layout) as z:
        raw = z.read(SLIDE)
        tree = ET.fromstring(raw)
        shapes = defaultdict(list)
        for shape in tree.find("p:cSld/p:spTree", NS):
            prop = shape.find(".//p:cNvPr", NS)
            if prop is not None:
                shapes[prop.get("name")].append(shape)

        def label(name, text, index=0):
            node = shapes[name][index].find(".//a:t", NS)
            if node is None or node.text != "[data]":
                raise ValueError("Expected unpopulated field in layout: "+name)
            node.text = text

        def anchor(name, index=0):
            return shapes[name][index].find(".//a:xfrm/a:off", NS)

        def size(name, index=0):
            return shapes[name][index].find(".//a:xfrm/a:ext", NS)

        def move(name, x, centre=False):
            width = int(size(name).get("cx")) if centre else 0
            anchor(name).set("x", str(round(x-width/2)))

        windows = data["windows"].set_index("window", verify_integrity=True)
        full, first = windows.loc["Full follow-up"], windows.loc["First year"]
        hist = rows.query("task == 'History'").set_index("model")
        test = rows.query("task == 'Ten-year'").set_index("model")
        n, positive = int(hist.at["NMR","N"]), int(hist.at["NMR","events_or_prior"])
        label("Discordant cases", f"{full.prior:,.0f} of {full.N:,.0f}")
        label("Discordant proportion", f"hospital cases ({full.prior/full.N:.1%}) had CAD documented before baseline.")
        label("Years apart", f"In {full.prior-first.prior:,.0f} of these cases, the first hospital code came more than a year after baseline.")
        label("Window heading", f"Linked history in {n:,} test cases")
        for i, k in enumerate([positive, n-positive]):
            label("Fraction with earlier CAD", f"{k/n:.1%}", i)
            label("Number with earlier evidence", f"{k:,} of {n:,} cases", i)
            width = int(size("All hospital cases",i).get("cx"))
            size("Documented prior cases",i).set("cx",str(round(width*k/n)))

        ticks = [float(t.find(".//a:t", NS).text) for t in shapes["Score axis tick"]]
        x0 = int(anchor("AUC axis 1").get("x"))
        width = int(size("AUC axis 1").get("cx"))
        def coord(x):
            if not ticks[0] <= x <= ticks[-1]:
                raise ValueError("AUC confidence limit outside the graphical abstract axis")
            return x0 + width*(x-ticks[0])/(ticks[-1]-ticks[0])

        for i, name in enumerate(["Routine blood","NMR"]):
            r = hist.loc[name]
            lo, point, hi = map(coord, (r.lower, r.auc, r.upper))
            bar = f"AUC confidence interval {i+1}"
            move(bar,lo)
            size(bar).set("cx",str(round(hi-lo)))
            move(f"Confidence limit {2*i+1}",lo)
            move(f"Confidence limit {2*i+2}",hi)
            move(f"AUC estimate {i+1}",point,True)
            value = f"AUC and 95% CI {i+1}"
            move(value,point,True)
            label(value,f"{r.auc:.2f} ({r.lower:.2f}–{r.upper:.2f})")
        label("Combined discrimination 1",f"Same scores in {test.at['NMR','N']:,.0f} people without recorded CAD at baseline")
        label("Test cohort 1",f"Ten-year hospital CAD AUC: NMR {test.at['NMR','auc']:.2f}, routine blood {test.at['Routine blood','auc']:.2f}")
        n0 = counts.at["icd","cohort_N"]
        valid = n0 - counts.at["icd","invalid_followup"]
        label("TextBox 84",f"UK Biobank   •   {n0:,} participants   •   {valid:,} with valid follow-up")
        for i, (key, name) in enumerate([("icd","Hospital ICD-10"),("any","All linked sources")]):
            d = counts.loc[key]
            label(f"TextBox {89+2*i}",f"{name}     {d.control+d.incident:,}")
            label(f"TextBox {90+2*i}",f"{name}     {d.incident:,}")
        xml = raw[:raw.index(b"<p:sld ")] + ET.tostring(tree,encoding="UTF-8")
        if b"[data]" in xml:
            raise ValueError("Unbound PowerPoint field")
        with ZipFile(target,"w",compression=ZIP_DEFLATED) as result:
            for item in z.infolist():
                if not item.is_dir():
                    result.writestr(item,xml if item.filename==SLIDE else z.read(item))
        return [n.text for n in tree.findall(".//a:t",NS)]


def export_previews(out, decks, office):
    import fitz
    with TemporaryDirectory() as td:
        subprocess.run([office, "-env:UserInstallation="+Path(td).resolve().as_uri(),
                        "--headless","--convert-to","pdf","--outdir",str(out),
                        *[str(f) for f in decks]], check=True, timeout=150)
    for src in decks:
        pdf = src.with_suffix(".pdf")
        with fitz.open(pdf) as doc:
            if len(doc) != 1:
                raise ValueError("Expected exactly one slide for "+str(src))
            page = doc[0]
            pix = page.get_pixmap(dpi=330,alpha=False)
            pix.save(str(src.with_suffix(".png")))
            if src.stem == "graphic_abstract":
                scale = 256 / page.rect.width
                thumb = page.get_pixmap(matrix=fitz.Matrix(scale,scale),alpha=False).tobytes("jpeg",jpg_quality=93)
                preview(src,thumb)


def preview(src, thumb):
    new = src.with_suffix(".tmp")
    link = b'<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/package/2006/relationships/metadata/thumbnail" Target="docProps/thumbnail.jpeg"/>'
    with ZipFile(src) as z, ZipFile(new,"w",compression=ZIP_DEFLATED) as w:
        for item in z.infolist():
            b = z.read(item)
            if item.filename=="_rels/.rels":
                b = b.replace(b'<Relationship Id="rId3"',link+b'<Relationship Id="rId3"')
            w.writestr(item,b)
        from zipfile import ZipInfo
        w.writestr(ZipInfo("docProps/thumbnail.jpeg",date_time=(1980,1,1,0,0,0)),thumb,compress_type=ZIP_DEFLATED)
    new.replace(src)


def render_graphic(s, rows, counts, out, skip_preview=False, office=None):
    decks = []
    labels = {}
    for style, name in [("editable","graphic_abstract"),("inline","graphic_abstract_inline")]:
        deck = out/(name+".pptx")
        labels[name] = bind(ASSETS/("ehj_"+style+"_layout.pptx"),deck,s,rows,counts)
        decks.append(deck)
    (out/"graphic_abstract_labels.json").write_text(json.dumps(labels,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    if not skip_preview:
        office = office or shutil.which("soffice") or shutil.which("libreoffice")
        if not office:
            raise RuntimeError("LibreOffice is needed for the PowerPoint previews. Use --office /path/to/soffice or --skip-preview to generate the 11 figures and two editable layouts only.")
        export_previews(out, decks, office)


# Ehj submission
import argparse
import hashlib
import io
import importlib.util
import os
import sys

os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("SOURCE_DATE_EPOCH", "1797724800")

import matplotlib
import scipy
import PIL

HERE = Path(__file__).resolve().parent
RELEASE = HERE / "assets" / "ehj_final_20261220"
MAIN = {"image1.png":"graphic_abstract_inline.png", "image2.png":"Figure1.png",
        "image3.png":"Figure2.png", "image4.png":"Figure3.png","image5.jpeg":"Figure4.jpg"}
SUPP = {f"image{i}.png":f"FigureS{i}.png" for i in range(1,8)}
INPUTS = ["CAD_figure_data.xlsx","CAD_incident_glmnet.xlsx","source_runs.tsv","dx_counts.tsv"]


def sha(data):
    return hashlib.sha256(data).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def paths(args):
    if args.snapshot:
        if args.dx_counts:
            raise ValueError("--snapshot is frozen and cannot be combined with --dx-counts")
        items = [RELEASE / n for n in INPUTS]
        target = Path.cwd() / "ehj_figures"
        expected = json.loads((RELEASE/"inputs.sha256.json").read_text())
        for f in items:
            require(sha(f.read_bytes()) == expected[f.name], "Modified snapshot input: "+f.name)
    else:
        project = Path(os.environ.get("DIR_WORK", HERE.parents[2]))
        root = args.analysis_root or Path(os.environ.get("YY_ANALYSIS_ROOT",project/"analysis/yy"))
        paper = root/"paper"
        dx = args.dx_counts or root/"cvd_cad/aod/main/dx_counts.tsv"
        if not args.dx_counts and not dx.is_file():
            dx = RELEASE/"dx_counts.tsv"
            require(sha(dx.read_bytes()) == json.loads((RELEASE/"inputs.sha256.json").read_text())[dx.name],
                    "Modified archived dx_counts.tsv")
            print("Using the archived dx_counts.tsv subject to the current endpoint hashes.", flush=True)
        items = [paper/"ehj/cad_final"/INPUTS[0], paper/"ehj/incident_cad"/INPUTS[1],
                 paper/"cvd_cad/source"/INPUTS[2], dx]
        target = paper/"ehj/ehj_figures"
    for item in items:
        if not item.is_file():
            raise FileNotFoundError(f"Missing {item}. Use --snapshot to reproduce the packaged FINAL release.")
    out = (args.output_dir or target).resolve()
    require(out not in [p.resolve().parent for p in items], "Use a separate output directory")
    return items, out


def read_and_check(files):
    # Read each file once. The hashes in the manifest describe the exact bytes parsed.
    b = [p.read_bytes() for p in files]
    hashes = {n:sha(x) for n,x in zip(INPUTS,b)}
    s = pd.read_excel(io.BytesIO(b[0]),sheet_name=None,engine="openpyxl")
    inc = pd.read_excel(io.BytesIO(b[1]),sheet_name=None,engine="openpyxl")
    runs = pd.read_csv(io.BytesIO(b[2]),sep="\t")
    runs = runs.query("trait == 'cvd_cad'")
    dx = pd.read_csv(io.BytesIO(b[3]),sep="\t").query("trait == 'cvd_cad'").set_index("dx",verify_integrity=True)
    require(not runs.empty and {"icd","any","excl.any.b+1"}.issubset(dx.index), "Missing CAD run metadata")
    for col, records in [("icd_sha256",["icd","any"]),("excl.any.b+1_sha256",["excl.any.b+1"])]:
        for r in records:
            require(runs[col].eq(dx.at[r,"endpoint_sha256"]).all(),
                    "CAD source version mismatch for "+r+". Supply the matching dx_counts.tsv with --dx-counts.")
    require(len(inc["provenance"]) == 1, "Missing or multiple incident analysis snapshots")
    p = inc["provenance"].iloc[0]
    cad = s["bwas_runs"].set_index("trait",verify_integrity=True).loc["cvd_cad"]
    require(cad["Endpoint SHA-256"]==p.snapshot_sha256 and runs.phenotype_file_sha256.eq(p.snapshot_sha256).all()
            and runs.roster_sha256.eq(p.roster_sha256).all(), "CAD phenotype or test roster mismatch")
    require(p.history_transfer_status=="verified" and p.horizon_years==10, "Expected verified 10-year transfer")
    split = inc["split"]
    t = split.set_index("role",verify_integrity=True).loc["test"]
    require((split.N == split.events+split.event_free_past_10y+split.censored).all()
            and split.N.sum()==inc["eligibility"].iloc[-1].remaining, "Inconsistent CAD split")
    require(t.N==p.transfer_N and t.events==p.transfer_events and t.N-t.censored==p.transfer_known,
            "Transfer cohort does not match the incident test split")
    full = s["windows"].set_index("window",verify_integrity=True).loc["Full follow-up"]
    icd = dx.loc["icd"]
    require(runs.cohort_N.eq(icd.cohort_N).all() and
            icd.incident==full.N==inc["eligibility"].iloc[0].subsequent_hospital_events and
            icd.incident+icd.control==inc["eligibility"].iloc[0].remaining and
            s["history_paths"].N.sum()==full.prior, "Hospital flow does not reconcile")
    for key in ["icd","any"]:
        r = dx.loc[key]
        require(r.cohort_N == icd.cohort_N and r.invalid_followup==icd.invalid_followup
                and r.incident+r.control+r.prevalent+r.uncertain+r.invalid_followup==r.cohort_N,
                "Inconsistent full-cohort totals for "+key)
    history = s["window_auc"].query("window == 'Full follow-up'").set_index("panel",verify_integrity=True)
    six = s["six_panels"].query("endpoint == 'CAD'").set_index("panel",verify_integrity=True)
    verified = inc["history_verification"].set_index("panel",verify_integrity=True)
    for key, model in [("met_common","NMR"),("bbc_common","Routine blood"),("met_bbc","Combined")]:
        h, q = history.loc[model], six.loc[key]
        require((h.prior,h.comparison)==(q.positive,q.comparison), "CAD positive/comparison counts disagree")
        np.testing.assert_allclose(h.auc,q.auc,rtol=0,atol=1e-8)
        if model in verified.index:
            np.testing.assert_allclose(h.auc,verified.at[model,"reference_AUC"],rtol=0,atol=1e-8)
    print("CAD endpoint, phenotype, family split, source counts and fixed-score transfer verified.", flush=True)
    return s, inc, dx, hashes


def verify_submission(src, out):
    if src.is_dir():
        read = lambda name:(src/name).read_bytes()
    else:
        with ZipFile(src) as z:
            items = {Path(n).name:z.read(n) for n in z.namelist()
                     if Path(n).name in ["yy_Main.docx","yy_Supp.docx","graphic_abstract.pptx"]}
        read = items.__getitem__
    failures = []
    for doc, images in [("yy_Main.docx",MAIN),("yy_Supp.docx",SUPP)]:
        with ZipFile(io.BytesIO(read(doc))) as z:
            for part,name in images.items():
                match = z.read("word/media/"+part)==(out/name).read_bytes()
                if not match:
                    failures.append(name)
                print("MATCH" if match else "DIFF",doc,part,name)
    with ZipFile(io.BytesIO(read("graphic_abstract.pptx"))) as z, ZipFile(out/"graphic_abstract.pptx") as y:
        for part in [SLIDE,"ppt/presentation.xml","ppt/media/image1.png"]:
            if z.read(part)!=y.read(part):
                failures.append(part)
    require(not failures, "Byte differences: "+", ".join(failures)+". Check versions, fonts and input hashes.")
    print("MATCH all 12 Word images, PowerPoint slide XML, slide size and logo.",flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    src = parser.add_mutually_exclusive_group()
    src.add_argument("--analysis-root",type=Path,help="Path to analysis/yy")
    src.add_argument("--snapshot",action="store_true",help="Read the bundled, checksummed 2026-12-20 aggregate inputs")
    parser.add_argument("--dx-counts",type=Path,help="CAD dx_counts.tsv for a live run")
    parser.add_argument("--output-dir",type=Path)
    parser.add_argument("--office",help="LibreOffice soffice executable for rendering the graphical abstract")
    parser.add_argument("--skip-preview",action="store_true",help="Omit only the PowerPoint PNG and PDF previews")
    parser.add_argument("--verify-submission",type=Path,help="Compare with the published Word/PPTX directory or ZIP")
    args = parser.parse_args()
    if args.skip_preview and args.verify_submission:
        parser.error("Word verification requires the inline graphical abstract preview")
    if not args.skip_preview:
        has_office = args.office or shutil.which("soffice") or shutil.which("libreoffice")
        if not has_office or importlib.util.find_spec("fitz") is None:
            if args.verify_submission:
                parser.error("Full image verification requires LibreOffice and PyMuPDF for the inline preview.")
            print("LibreOffice or PyMuPDF unavailable. Exporting all 11 analysis figures and both "
                  "editable abstract layouts, skipping slide PNG/PDF previews.",file=sys.stderr)
            args.skip_preview = True
    inputs, out = paths(args)
    s, inc, dx, hashes = read_and_check(inputs)
    rows = select_rows(s,inc)
    out.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp)
        render(s, rows, stage)
        render_graphic(s, rows, dx, stage, args.skip_preview, args.office)
        files = {f.name:sha(f.read_bytes()) for f in sorted(stage.iterdir()) if f.is_file()}
        versions = {"python":sys.version.split()[0],"numpy":np.__version__,"pandas":pd.__version__,
                    "matplotlib":matplotlib.__version__,"scipy":scipy.__version__,"Pillow":PIL.__version__}
        with ZipFile(stage/"graphic_abstract.pptx") as deck:
            slide_hash = sha(deck.read(SLIDE))
        manifest = {"inputs":hashes,"versions":versions,"files":files,"slide_xml":slide_hash}
        (stage/"manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
        if args.verify_submission:
            verify_submission(args.verify_submission,stage)
        out.mkdir(parents=True,exist_ok=True)
        if args.skip_preview and any(out.glob("graphic_abstract*.png")):
            raise ValueError("Choose another --output-dir to avoid mixing earlier preview files with --skip-preview outputs.")
        for f in sorted(stage.iterdir()):
            os.replace(f,out/f.name)
    print("EHJ submission figures written to",out)


if __name__ == "__main__":
    main()
