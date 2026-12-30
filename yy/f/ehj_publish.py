"""Produce one CAD-led EHJ manuscript from all six saved YY studies."""
import argparse
from contextlib import ExitStack
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import pandas as pd
from ehj_article import EXTRA,make_article
from ehj_article import CAD, TRAITS, collect_cross
from ehj_tables import SPEC, write_workbooks
from file_lock import file_lock

HERE=Path(__file__).resolve().parent


def publish(root,r_bin,reps,layers):
    paper=root/"paper";paper.mkdir(exist_ok=True)
    dest=paper/"ehj";dest.mkdir(exist_ok=True)
    with file_lock(paper/"jobs/ehj_article.lock"),tempfile.TemporaryDirectory(dir=paper) as temp:
        stage=Path(temp)/"article";stage.mkdir()
        from full_followup_paper import publish_cross,copy_supplements
        from full_followup import scope
        focus_dir=stage/"full_followup"/scope(layers)
        any_full=any((root/t/"main/full_followup"/(scope(layers)+".xlsx")).exists() for t in TRAITS)
        full_cad=publish_cross(root,layers,focus_dir) if "bbc" in layers or any_full or not {"prot","met"}.issubset(layers) else None
        if not {"prot","met"}.issubset(layers):
            target=dest/"full_followup"/scope(layers);target.parent.mkdir(parents=True,exist_ok=True)
            backup=Path(temp)/"old_focus"
            if target.exists():os.replace(target,backup)
            try:os.replace(focus_dir,target)
            except BaseException:
                if backup.exists():os.replace(backup,target)
                raise
            print("Six-outcome all-follow-up report:",target,flush=True)
            return
        # Regenerate the CAD artwork once from its original estimates. This also supports
        # running ehj alone before any 'each' reports have been made.
        subprocess.run([sys.executable,str(HERE/"ehj_tables.py"),"--trait-dir",str(root/CAD),"--bootstrap",str(reps),
              "--r-bin",r_bin,"--output-dir",str(stage)],check=True)
        with ExitStack() as locks:
            for t in sorted(TRAITS):locks.enter_context(file_lock(root/t/"qc/c1_timing_twins/study.lock"))
            tables=collect_cross(root,reps)
        cad={p.stem:pd.read_csv(p,sep="\t") for p in (stage/"source").glob('*.tsv')}
        meta=cad["source_runs"].set_index("layer")
        current=tables["source_runs"].set_index("trait").loc[CAD]
        if (meta.at["met","fit_signature"]!=current.met_signature or meta.at["prot_met","fit_signature"]!=current.paired_signature
              or meta.at["met","phenotype_file_sha256"]!=current.phenotype_file_sha256):
            raise ValueError("The CAD fit changed between preparing the CAD and cross-outcome analyses. Retry using the completed fits.")
        cs=stage/"six_outcomes";cs.mkdir()
        for k,z in tables.items():z.to_csv(cs/(k+".tsv"),sep="\t",index=False)
        write_workbooks(stage,tables,EXTRA,"Six cardiovascular outcomes")
        with pd.ExcelWriter(stage/"Six_outcomes.xlsx",engine="openpyxl") as writer:
            for k,z in tables.items():z.to_excel(writer,sheet_name=k,index=False,freeze_panes=(1,1))
        cmd=["bash",r_bin] if r_bin.endswith(".sh") else [r_bin]
        subprocess.run([*cmd,str(HERE/"ehj_cross_figures.R"),str(cs),str(stage)],check=True)
        legends={**SPEC,**EXTRA}
        if full_cad is not None and full_cad["provenance"].iloc[0].snapshot_sha256!=meta.at["met","snapshot_sha256"]:
            raise ValueError("Full-follow-up and early CAD estimates refer to different phenotype dates")
        make_article(stage,tables,cad,legends,full_cad)
        (stage/"Figure_legends.md").write_text("\n\n".join(f"## {k}. {v['title']}\n\n{v['legend']}" for k,v in legends.items())+"\n",encoding="utf-8")
        (stage/"paper_results.md").rename(stage/"CAD_results.md")
        for k in legends:
            if not all((stage/(k+ext)).is_file() for ext in (".png",".out.xlsx",".pdf")):raise RuntimeError("Incomplete figure "+k)
        from submission_paper import publish_submission
        artwork=Path(temp)/"submission"
        publish_submission(root,stage,artwork)
        if full_cad is not None:
            copy_supplements(focus_dir,artwork,stage)
            if {"met","bbc"}.issubset(layers) and (focus_dir/"CAD/CAD_history_duration.xlsx").is_file():
                from ehj_figure_plates import render_history as render
                render(focus_dir,artwork/"Clinical_history_figures")
                from ehj_figure_plates import render_paper
                render_paper(focus_dir,artwork)
        # Publish this run's files together under the paper lock, preserving unrelated files.
        backup=Path(temp)/"previous";backup.mkdir();written=[]
        try:
            items=[(src,Path(src.name)) for src in stage.iterdir() if src.name!="full_followup"]
            if full_cad is not None:items.append((focus_dir,Path("full_followup")/scope(layers)))
            items.extend((src,Path("submission")/src.name) for src in artwork.iterdir())
            for src,relative in items:
                target=dest/relative;old=backup/relative
                target.parent.mkdir(exist_ok=True,parents=True);old.parent.mkdir(exist_ok=True,parents=True)
                if target.exists():os.replace(target,old)
                written.append((src,target,old));os.replace(src,target)
        except BaseException:
            for src,target,old in reversed(written):
                if target.exists():os.replace(target,src)
                if old.exists():os.replace(old,target)
            raise
    print(f"Six-outcome EHJ article: {dest}",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--analysis-root",type=Path,required=True)
    p.add_argument("--r-bin",default=str(Path(__file__).resolve().parents[2] / "0f/0os.sh"));p.add_argument("--bootstrap",type=int,default=1000)
    p.add_argument("--layers",default="prot,met,bbc")
    a=p.parse_args()
    if a.bootstrap<20:p.error("Require at least 20 family draws")
    publish(a.analysis_root.resolve(),a.r_bin,a.bootstrap,a.layers.split(","))
