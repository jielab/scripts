"""Build one manuscript from computed cohort outputs. Publish only a verified build."""
import argparse
import csv
import fcntl
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from openpyxl import load_workbook
from PIL import Image
from paper_tables import write_book, figures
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
    cache=out/".cache/publication"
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
            logs=out/"logs"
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


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--rscript",default=str(Path(__file__).resolve().parents[2] / "0f/0os.sh"))
    p.add_argument("--study",choices=COHORTS,required=True)
    p.add_argument("--scope",default="all",choices=("all","ygb","chns","nhanes"))
    build(p.parse_args())
