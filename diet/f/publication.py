"""Build one manuscript from computed cohort outputs. Publish only a verified build."""

# Assemble numbered supplement tables from analysis outputs and fixed design definitions.
import argparse
import csv
import json
import os
import math
import shutil
import tempfile
from pathlib import Path

from openpyxl import Workbook, load_workbook
from openpyxl.styles import Font, PatternFill
from openpyxl.utils import get_column_letter

CONFIG = Path(__file__).resolve().parents[1] / "config"
UK = "main/dose/ygb/"
SC = UK + "04score/"
ML = UK + "03ml/"
ME = UK + "05mechanism/"
PAT = SC + "pattern/"
SENS = SC + "IS_sensitivity/"
M = "paper/maha/"
UWB = "main/maha/ygb/Fig2.prospective.out.xlsx"
NW = M + "Fig3.nhanes.mortality.out.xlsx"
CW = M + "Fig4.chns.mortality.out.xlsx"
UW = M + "Fig2.ygb.precision.out.xlsx"

# Each block has a source table, optional workbook sheet and optional row selector.
def src(path, sheet=None, subset=None):
    return (path, sheet, subset)

def definition(study,n):
    return src("@"+study+"_s"+str(n)+".tsv")

def blocks(*paths):
    return [src(p) for p in paths]

def mortality(row):
    return any(word in str(row.get("Outcome","")).lower() for word in ("mort","death"))

DOSE = [
    ("Food items and groups", [definition("dose",1),src(UK+"02foodwas/food_group_map.csv")]),
    ("ICD-10 definitions", [definition("dose",2)]),
    ("YGB covariate missingness", blocks(UK+"00data/covariate_missingness.csv")),
    ("YGB baseline by DOSE quartile", blocks("main/dose/outputs/ygb_table1/Table1_data.csv")),
    ("Food groups and incident ischemic stroke", blocks(UK+"02foodwas/group/Group_asso_stroke_i.csv")),
    ("ML feature prioritization", blocks(*[ML+f+".csv" for f in ("Food_Importance","SHAP_CrossModel_Ranks","RFE_Ranks","Selection_Methods_Summary")])),
    ("Cross-validated prediction by feature set", blocks(ML+"SelectionValidation_Summary.csv",ML+"SelectionValidation_ByFold.csv",ML+"Bootstrap_Performance_Summary.csv")),
    ("Dietary patterns and stroke", blocks(PAT+"Table_Pattern_Stroke_M1_M3.csv")),
    ("DOSE quartiles and stroke", blocks(PAT+"Table_DOSE_Quartiles_M1_M3.csv")),
    ("Ischemic stroke sensitivity analyses", blocks(SENS+"Table_S13_Sensitivity.csv")),
    ("Ischemic stroke subgroups", blocks(SENS+"Table_subgroups.csv")),
    ("Joint and stratified genetic risk analyses", blocks(SENS+"Table_S15_PRS_DOSE_joint.csv")),
    ("NHANES two-day 2003-2018 participants", blocks("main/dose/nhanes/NHANES_baseline.csv")),
    ("Other health outcomes", blocks(SC+"otherOutcomes/Table_DOSE_OtherOutcomes_M1_excluding_stroke.csv")),
    ("Metabolite signature and ischemic stroke", blocks(*[UK+"06signature/metabolite/association_mediation/metabolite_signature_IS_"+f+".csv" for f in ("continuous","quartiles")])),
    ("Metabolite associations", blocks(ME+"metabolite/M2/01_all_metabolite_associations.csv")),
    ("Metabolite mediation", blocks(ME+"metabolite/M2/Table_S17.csv")),
    ("Inflammatory marker associations", blocks(ME+"inflammation/M2/01_all_inflammation_associations.csv")),
    ("Inflammatory marker mediation", blocks(ME+"inflammation/M2/Table_S19.csv")),
    ("Plasma protein associations", blocks(ME+"protein/M2/01_all_protein_associations.csv")),
    ("Brain MRI associations", blocks(ME+"04mri/02_DOSE_MRI.csv")),
]
MAHA = [
    ("Cross-cohort design and primary sample sizes", [definition("maha",1),src(UWB,"Fig2_main_assoc","counts_mortality"),src(NW,"associations","counts"),src(CW,"primary_results","counts"),src(CW,"high_event_results","counts")]),
    ("Score construction", [definition("maha",2)]),
    ("YGB outcome definitions", [definition("maha",3)]),
    ("YGB baseline by adherence", [src("main/maha/ygb/Table1.out.xlsx")]),
    ("CHNS baseline by adherence", [src("main/maha/chns/Table1.out.xlsx","Table1")]),
    ("YGB six focus outcomes", [src(UWB,"Fig2_main_assoc")]),
    ("Cross-cohort mortality associations", [src(UWB,"Fig2_main_assoc","mortality"),src(NW,"associations"),src(CW,"primary_results"),src(CW,"high_event_results")]),
    ("Mutually adjusted mortality contrasts", [src(UW,"head2head","mortality"),src(NW,"head2head"),src(CW,"primary_head2head"),src(CW,"high_event_head2head")]),
    ("Equivalence, Bayes factors and precision", [src(UW,"MAHA_precision"),src(NW,"equivalence"),src(NW,"bayes"),src(NW,"power")]),
    ("CHNS high-event sensitivity", [src(CW,"high_event_results")]+[src(M+"FigS7.chns.high_event_sensitivity.out.xlsx",s) for s in ("model5_end_wave","model4_last_contact","model5_last_contact","maha_algorithms")]),
    ("Guideline definitions and implementation", [definition("maha",11)])]

def cell_value(x):
    if x in ("","NA","NaN"): return None
    if isinstance(x,str):
        try:
            return int(x) if x.lstrip("-").isdigit() and len(x)<16 else float(x)
        except ValueError:
            return x
    return x

def read_table(path, sheet, subset):
    if path.suffix == ".xlsx":
        wb = load_workbook(path, read_only=True, data_only=True)
        try:
            ws = wb[sheet] if sheet else wb.worksheets[0]
            rows = list(ws.values)
        finally:
            wb.close()
    else:
        with path.open(encoding="utf-8-sig",newline="") as inp:
            rows = [list(map(cell_value,row)) for row in csv.reader(inp, delimiter="\t" if path.suffix==".tsv" else ",")]
    if len(rows)<2: raise ValueError("No data rows")
    head,*body=rows
    if path.name=="Table1.out.xlsx" and "label" in head and "stat_0" in head:
        columns=[head.index(x) for x in ("label","stat_0","stat_1","stat_2","stat_3")]
        return [["Characteristic","Overall","Low adherence","Moderate adherence","High adherence"],
                *[[row[i] for i in columns] for row in body]]
    if subset:
        if "mortality" in subset:
            body=[row for row in body if mortality(dict(zip(head,row)))]
        if "counts" in subset:
            # Keep per-score rows where sample sizes differ across model fits.
            keep=[i for i,h in enumerate(head) if str(h).lower() in {"outcome","diet","score","model","n","n_total","n_event","n_events","events","deaths","cases","n_deaths","n_complete","n_unweighted","event"}]
            names={str(head[i]).lower() for i in keep}
            if not names.intersection({"n","n_total","n_complete","n_unweighted"}) or not names.intersection({"deaths","events","cases","n_event","n_events","n_deaths","event"}):
                raise ValueError("Missing sample-size or event columns: "+str(head))
            body=list(dict.fromkeys(tuple(row[i] for i in keep) for row in body))
            head=[head[i] for i in keep]
    if not body: raise ValueError("No matching rows")
    return [head,*body]

def run_metrics(root, study, scope):
    """Summarize fitted cohorts and effects from this analysis."""
    records = []

    def metric(label, path, calculate, sheet=None):
        if scope != "all" and not label.lower().startswith(scope):
            return
        table = root / path
        header, *body = read_table(table, sheet, None)
        value = calculate([dict(zip(header, row)) for row in body])
        if not math.isfinite(value):
            raise ValueError(f"{label}: nonfinite value in {path}")
        records.append([label, value, path, sheet])

    def measure(label, path, column, select, sheet=None):
        def single(rows):
            values = {float(row[column]) for row in rows if select(row)}
            if len(values) != 1:
                raise ValueError(f"{label}: expected one distinct {column} in {path}")
            return values.pop()
        metric(label, path, single, sheet)

    def count_rows(label, path, predicate, sheet=None):
        metric(label, path, lambda rows: sum(predicate(r) for r in rows), sheet)

    if study == "dose":
        qc = "main/dose/outputs/ygb_table1/Table1_cohort_QC.csv"
        total = lambda r: r["group"] == "Total"
        measure("YGB primary participants",qc,"N",total)
        measure("YGB incident ischemic strokes",qc,"Events",total)
        for column, contrast in (("HR","P90 versus P10"),("HR_Q4vsQ1","Q4 versus Q1")):
            measure("YGB DOSE M2 HR, "+contrast,PAT+"DOSE_IS_M2_summary.csv",column,lambda r:r["diet"]=="dose")
        events = UK + "00data/tab_event.csv"
        measure("YGB incident strokes (all types)",events,"case",lambda r:r["outcome"]=="Overall stroke")
        measure("YGB median follow-up (years)",events,"median_fu",lambda r:r["outcome"]=="Ischemic stroke")
        nh = "main/dose/nhanes/NHANES_M2_results.csv"
        def primary_nhanes(r):
            return all(r[k]==v for k,v in {"Analysis":"two_day_2003_2018","Score":"dose","Model":"M2","Contrast":"Per point"}.items())
        measure("NHANES primary participants",nh,"N",primary_nhanes)
        measure("NHANES prevalent stroke cases",nh,"Cases",primary_nhanes)
        def sig(r):
            return r["FDR_XM"] is not None and float(r["FDR_XM"]) < .05
        for domain in ("metabolite","protein"):
            assoc=ME+domain+"/M2/01_all_"+domain+"_associations.csv"
            count_rows("YGB DOSE-associated "+domain,assoc,sig)
            count_rows("YGB "+domain+" overlap with ischemic stroke",assoc,
                       lambda r:sig(r) and r["P_MY"] is not None and float(r["P_MY"])<.05)
        for family in ("ThicknessDK","FA27"):
            measure("YGB MRI "+family+" FDR < 0.05",ME+"04mri/06_summary_counts.csv","FDR05",
                    lambda r:r["exposure"]=="dose" and r["family"]==family)
    else:
        phe=M+"Fig1.ygb.phewas.out.xlsx"
        for score in ("MAHA","DASH"):
            count_rows("YGB significant phecodes, "+score,phe,
                       lambda r:r["Diet"]==score and r["significant"] in (True,1,"TRUE"),"plotted_tests")
        count_rows("YGB jointly tested phecodes",phe,lambda r:r["Diet"]=="MAHA","plotted_tests")
        for label,path,sheet,ncol,ecol in [
                ("YGB",UWB,"Fig2_main_assoc","N_total","N_event"),
                ("NHANES",NW,"associations","N_total","N_event"),
                ("CHNS fixed wave",CW,"primary_results","N","Events"),
                ("CHNS high-event",CW,"high_event_results","N","Events")]:
            def main(r):
                return str(r.get("Diet","")).upper()=="MAHA" and (label!="YGB" or any(k in str(r["Outcome"]).lower() for k in ("death","mort")))
            measure(label+" participants",path,ncol,main,sheet)
            measure(label+" mortality events",path,ecol,main,sheet)
    return records


def style_header(ws, row):
    for c in ws[row]:
        c.fill=PatternFill("solid",fgColor="235267")
        c.font=Font(color="FFFFFF",bold=True)

def write_book(root,study,scope):
    directory=root/"paper"/study
    directory.mkdir(parents=True,exist_ok=True)
    onto=directory/(study.upper()+".Supplementary.Tables"+("" if scope=="all" else "."+scope)+".xlsx")
    wb=Workbook()
    index=wb.active
    index.title="Contents"
    index.append(["Table","Title","Analysis source","Source sheet","Rows","Status"])
    issues=[]
    for i,(title,sources) in enumerate(DOSE if study=="dose" else MAHA,1):
        if scope!="all":
            sources=[b for b in sources if b[0].startswith("@") or scope in b[0].lower()]
            if not sources: continue
        title=title.replace("YGB","UK Biobank")
        ws=wb.create_sheet(f"Table S{i}")
        ws.append([title]); ws["A1"].font=Font(size=14,bold=True,color="20485A")
        ws.freeze_panes="B4"
        for loc,sheet,subset in sources:
            path=CONFIG/"manuscripts"/loc[1:] if loc.startswith("@") else root/loc
            if loc.startswith("main/"+study+"/"):
                local = loc.removeprefix("main/"+study+"/")
                if local.startswith("outputs/ygb_table1/"): local="ygb/table1/"+Path(local).name
                path=directory/local
            status="OK"
            try:
                data=read_table(path,sheet,subset)
            except (OSError,KeyError,ValueError) as e:
                status=str(e)
                issues.append(f"{ws.title}: {loc} {status}")
                index.append([ws.title,title,loc,sheet,0,status])
                ws.append(["Unavailable",loc,status]); continue
            # Technical paths and source sheet names are indexed on Contents.
            if len(sources)>1:
                heading=(sheet or Path(loc).stem).replace("_"," ").strip("@")
                ws.append([heading]);ws.cell(ws.max_row,1).font=Font(bold=True,color="365F71")
            else:
                ws.append([])
            ws.append(data[0])
            header_row=ws.max_row
            for row in data[1:]: ws.append(row)
            style_header(ws,header_row)
            if len(sources)==1:
                ws.auto_filter.ref=f"A{header_row}:{get_column_letter(len(data[0]))}{ws.max_row}"
                ws.freeze_panes=f"B{header_row+1}"
            index.append([ws.title,title,loc,sheet,len(data)-1,status])
        for col in ws.iter_cols():
            lengths=[len(str(c.value or "")) for c in col[:120] if c.row!=1]
            ws.column_dimensions[col[0].column_letter].width=min(65,max(14,max(lengths,default=10)+2))
    qa=wb.create_sheet("Current run")
    qa.append(["Metric","Current estimate or count","Source","Source sheet"])
    audit=directory/"_audit"
    audit.mkdir(exist_ok=True)
    with (audit/"run_metrics.tsv").open("w",newline="") as stream:
        writer=csv.writer(stream,delimiter="\t")
        writer.writerow([c.value for c in qa[1]])
        try:
            for record in run_metrics(root,study,scope):
                qa.append(record)
                writer.writerow(record)
        except (OSError, KeyError, ValueError, TypeError) as error:
            issues.append(f"Current-run summary: {error}")
    style_header(qa,1)
    for i,width in enumerate((44,24,80,28),1): qa.column_dimensions[get_column_letter(i)].width=width
    style_header(index,1)
    for k,v in enumerate((14,46,76,28,12,45),1): index.column_dimensions[get_column_letter(k)].width=v
    index.freeze_panes="C2"
    index.auto_filter.ref=index.dimensions
    with tempfile.NamedTemporaryFile(dir=directory,suffix=".xlsx",delete=False) as f: temp=Path(f.name)
    try:
        wb.save(temp); os.replace(temp,onto)
    finally: temp.unlink(missing_ok=True)
    print(onto,flush=True)
    return issues

def figures(root,study,scope):
    if scope!="all":
        if study == "maha":
            status=root/"paper/maha/_audit/publication.status.tsv"
            if not status.exists(): return [str(status)]
            with status.open() as f:
                return [r["reason"] for r in csv.DictReader(f,delimiter="\t") if r["status"]!="complete"]
        return []
    dest=root/"paper"/study
    missing=[]
    if study=="maha":
        status=dest/"_audit/publication.status.tsv"
        if status.is_file():
            with status.open() as f:
                for row in csv.DictReader(f,delimiter="\t"):
                    if row["status"] != "complete": missing.append(f"{row['item']}: {row['status']}")
        else: missing.append(str(status))
        for i in range(1,11):
            if not list(dest.glob(f"FigS{i}.*.png")): missing.append(f"FigS{i}")
    else:
        status=dest/"_audit/composite_status.tsv"
        if status.is_file():
            with status.open() as f:
                for row in csv.DictReader(f,delimiter="\t"):
                    if row["status"]!="complete": missing.append(f"{row['figure']}: {row['status']} {row['missing_panels']}")
        else: missing.append(str(status))
        for stem,source in [("FigS1.NHANES.flow","paper/dose/nhanes/Sfig1_nhanes_primary"),("FigS2.Diet.correlations","paper/dose/ygb/04score/pattern/figures/Fig_Pattern_Correlations_10patterns")]:
            for suffix in (".png",):
                path=root/(source+suffix)
                if path.is_file():
                    shutil.copyfile(path,dest/(stem+suffix))
                else:
                    missing.append(source+suffix)
    for spec in json.loads((CONFIG/"papers.json").read_text())[study]:
        if not (dest/spec["file"]).is_file(): missing.append(spec["file"])
    return missing


# Publication
import fcntl
import hashlib
import subprocess
import sys

from PIL import Image
from results import rows, write_rows, is_aggregate_table

ROOT = Path(__file__).resolve().parents[1]
COHORTS = {"maha": ("ygb", "nhanes", "chns"), "dose": ("ygb", "nhanes")}
FORMATS = {".pdf", ".png", ".svg"}
SUPPLEMENTS = {"maha": 10, "dose": 2}


def sha256(path):
    with path.open("rb") as stream:
        h=hashlib.sha256()
        for block in iter(lambda:stream.read(1024*1024),b""): h.update(block)
    return h.hexdigest()


def collect(source, dest, scope):
    catalog = []
    for cohort in COHORTS[dest.name]:
        if scope not in ("all", cohort):
            continue
        folder = source / cohort
        if not folder.is_dir():
            raise FileNotFoundError(f"Missing cohort analysis directory: {folder}")
        for p in sorted(folder.rglob("*")):
            rel = p.relative_to(source)
            if not p.is_file() or any(x.startswith(".") or x in ("inputs","cache") for x in rel.parts):
                continue
            if p.suffix.lower() not in FORMATS and not is_aggregate_table(p):
                continue
            # A PNG is the publication asset; do not copy its redundant PDF.
            if p.suffix.lower() == ".pdf" and p.with_suffix(".png").is_file():
                continue
            target = dest / rel
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(p, target)
            catalog.append([rel.as_posix(), str(p), sha256(target)])
        if dest.name == "dose" and cohort == "ygb":
            for p in sorted((source / "outputs/ygb_table1").glob("*")):
                if p.is_file() and is_aggregate_table(p):
                    target = dest / "ygb/table1" / p.name
                    target.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(p, target)
                    catalog.append([str(target.relative_to(dest)), str(p), sha256(target)])
    with (dest / "_audit/sources.tsv").open("w",newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["cohort_file","analysis_source","sha256"])
        writer.writerows(catalog)


def verify(dest, study):
    expected = [f"Fig{i}" for i in range(1, 6)] + [f"FigS{i}" for i in range(1, SUPPLEMENTS[study]+1)]
    for key in expected:
        pngs = list(dest.glob(key + ".*.png"))
        if len(pngs) != 1:
            raise ValueError(f"{key}: expected one numbered PNG, found {len(pngs)}")
        png = pngs[0]
        with Image.open(png) as im:
            im.verify()
        if study == "maha" and not png.with_suffix(".out.xlsx").is_file():
            raise FileNotFoundError(f"{key}: missing numerical source workbook")
    if study=="maha":
        map_book=next(dest.glob("Fig5.*.out.xlsx"))
        wb=load_workbook(map_book,read_only=True,data_only=True)
        try:
            if "map_source" not in wb.sheetnames:
                raise ValueError("MAHA Fig5 lacks the street-map source record. Rerun the YGB MAHA geography analysis.")
            it=iter(wb["map_source"].values)
            header=next(it)
            cities={r["city"] for values in it for r in [dict(zip(header,values))]
                    if r["provider"]=="OpenStreetMap" and r["zoom"]==11 and r["window_km"]==50}
            if cities!={"Croydon","Hounslow","Bristol","Edinburgh"}:
                raise ValueError("Incomplete MAHA Fig5 street-map panels")
        finally:
            wb.close()


def index_study(dest):
    specs=json.loads((ROOT / "config/papers.json").read_text())[dest.name]
    titles={s["file"]:s for s in specs}
    entries=[]
    for p in sorted(dest.rglob("*")):
        rel=p.relative_to(dest)
        if not p.is_file() or "_audit" in rel.parts: continue
        item=titles.get(str(rel),{})
        is_figure=p.suffix.lower() in FORMATS
        entries.append(dict(study=dest.name, kind="manuscript_item" if item else "figure" if is_figure else "table",
                            title=item.get("title",p.stem), file=str(Path("paper")/dest.name/rel),
                            source="manuscript" if len(rel.parts)==1 else rel.parts[0], status="available",
                            manuscript_id=item.get("id","")))
    write_rows(dest/"_audit/index.tsv",entries)


def replace_tree(source, target, previous):
    target.parent.mkdir(parents=True,exist_ok=True)
    previous.parent.mkdir(parents=True,exist_ok=True)
    if target.exists(): target.rename(previous)
    try: source.rename(target)
    except BaseException:
        if previous.exists(): previous.rename(target)
        raise


def build(args):
    out=args.output.resolve()
    study,scope=args.study,args.scope
    cache=out/"paper/.cache/publication"
    cache.mkdir(parents=True,exist_ok=True)
    destination=out/"paper"/study
    with (cache/"publish.lock").open("a") as lock, tempfile.TemporaryDirectory(dir=cache) as scratch:
        fcntl.flock(lock,fcntl.LOCK_EX)
        stage=Path(scratch)
        (stage/"main").symlink_to(out/"main", target_is_directory=True)
        dest=stage/"paper"/study
        (dest/"_audit").mkdir(parents=True)
        collect(out/"main"/study,dest,scope)
        env={**os.environ, "DIET_OUT":str(stage), "DIET_OUTDIR":str(stage),
             "DIET_CACHE":str(stage/"cache"),"DIET_PAPER_AGGREGATES":str(dest)}
        issues=[]
        command=None
        if study=="maha":
            command=[args.rscript,str(ROOT/"maha/run.R"),scope,"final"]
        elif scope=="all":
            command=[sys.executable,str(ROOT/"dose/final.py"),"--output",str(stage)]
        if command:
            result=subprocess.run(command,env=env)
            if result.returncode:
                issues.append(f"{study} figure renderer exited with {result.returncode}")
        issues.extend(write_book(stage,study,scope))
        issues.extend(figures(stage,study,scope))
        if issues:
            logs=out/"paper/logs"
            logs.mkdir(exist_ok=True)
            for name in ("run_metrics.tsv","publication.status.tsv","composite_status.tsv"):
                if (dest/"_audit"/name).is_file():
                    shutil.copy2(dest/"_audit"/name,logs/f"paper.{study}.{scope}.{name}")
            raise ValueError("\n".join(dict.fromkeys(issues)))
        if scope=="all":
            verify(dest,study)
            index_study(dest)
            replace_tree(dest,destination,stage/"replaced")
        else:
            # Scope-specific exports live together. The complete manuscript is rebuilt by --cohort all.
            scoped=dest/scope
            for p in list(dest.iterdir()):
                if p.is_file(): p.rename(scoped/p.name)
            (dest/"_audit").rename(scoped/"_audit")
            replace_tree(scoped,destination/scope,stage/"replaced")
            (destination/"_audit").mkdir(exist_ok=True)
            index_study(destination)
        index=[]
        for name in COHORTS:
            index.extend(rows(out/"paper"/name/"_audit/index.tsv"))
        write_rows(out/"paper/index.tsv",index)
        print(f"Published {study} ({scope}): {destination}",flush=True)


if __name__ == "__main__":
    import sys
    if sys.argv[1:2] == ["paper-tables"]:
        del sys.argv[1]
        p=argparse.ArgumentParser(description='Assemble numbered supplement tables from analysis outputs and fixed design definitions.')
        p.add_argument("--output",type=Path,required=True); p.add_argument("--study",choices=["maha","dose","all"],required=True)
        p.add_argument("--scope",default="all")
        a=p.parse_args()
        issues=[]
        for study in (["maha","dose"] if a.study=="all" else [a.study]):
            issues.extend(write_book(a.output,study,a.scope))
            issues.extend(figures(a.output,study,a.scope))
        if issues: raise SystemExit("Publication inputs pending:\n"+"\n".join(issues))
    else:
        p=argparse.ArgumentParser(description=__doc__)
        p.add_argument("--output",type=Path,required=True)
        p.add_argument("--rscript",default=str(Path(__file__).resolve().parents[2] / "0f/0os.sh"))
        p.add_argument("--study",choices=COHORTS,required=True)
        p.add_argument("--scope",default="all",choices=("all","ygb","chns","nhanes"))
        build(p.parse_args())
