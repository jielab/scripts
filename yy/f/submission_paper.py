"""Render the CAD-led submission figures, with an aggregate-only redraw option."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copy2
import os

import pandas as pd
import matplotlib.pyplot as plt
import submission_figures as plots
from submission_data import audit_participants, lead_time, review_benchmark
from file_lock import file_lock

FIGURES = {
    "Fig1": (plots.fig1,"date_curve record_flow date_bins date_lag example_histories lead_time"),
    "Fig2": (plots.fig2,"history_curves score_timing score_bands review_strata review_distribution threshold_cells history_increment four_groups review_curve duration_scores"),
    "Fig3": (plots.fig3,"volcano cluster_effects pathway_nodes four_features"),
    "Fig4": (plots.fig4,"lasso_roc lasso_status lasso_performance lasso_differences lasso_coefficients lasso_path"),
    "Fig5": (plots.fig5,"twin_coverage density_gradient risk_by_count common_gradient density_contrast decomposition loss_forecast_test policy_pruning neighbor_models"),
    "FigS1": (plots.supplement1,"date_pairs endpoints history_centres history_subgroups history_pairs"),
    "FigS2": (plots.supplement2,"pathway_nodes conditional_auc history_contrasts"),
    "FigS3": (plots.supplement3,"paired_screens screen_counts"),
    "FigS4": (plots.supplement4,"common_gradient common_contrast common_population"),
    "GraphicalAbstract": (plots.graphical,"date_bins history_curves density_gradient")
}


def collect(root,report):
    source_names=set(" ".join(t for _,t in FIGURES.values()).split())|{"source_runs"}
    extra={"review_strata","review_distribution","lead_time","lasso_roc","duration_scores"}
    tables={}
    for key in sorted(source_names-extra):
        f=report/"source"/(key+".tsv")
        if not f.exists():f=report/"six_outcomes"/(key+".tsv")
        tables[key]=pd.read_csv(f,sep="\t")
    dates=pd.read_csv(report/"six_outcomes/dates.tsv",sep="\t")
    with pd.ExcelFile(root/"cvd_cad/main/c1_timing_twins/prot_met.xlsx") as book:
        signature=book.parse("provenance").iloc[0].fit_signature
        if signature!=tables["source_runs"].query("layer=='prot_met'").iloc[0].fit_signature:
            raise ValueError("ROC workbook and paper report refer to different fits")
        tables["lasso_roc"]=book.parse("lasso_roc")
    tables["duration_scores"]=audit_participants(root,tables)
    tables["lead_time"]=lead_time(root,dates)
    tables["review_strata"],tables["review_distribution"]=review_benchmark(tables["threshold_cells"])
    tables["six_source_runs"]=pd.read_csv(report/"six_outcomes/source_runs.tsv",sep="\t")
    return tables


def render(dest,tables,source_book=None):
    dest.mkdir(parents=True,exist_ok=True)
    with file_lock(dest.parent/"submission_artwork.lock"), TemporaryDirectory(dir=dest.parent) as tmp:
        stage=Path(tmp)
        for name,(draw,_) in FIGURES.items():
            fig=draw(tables)
            fig.savefig(stage/(name+".pdf"))
            fig.savefig(stage/(name+".png"),dpi=600)
            plt.close(fig)
        book_name="Figure_source_data.xlsx"
        if source_book is None:
            with pd.ExcelWriter(stage/book_name,engine="openpyxl") as writer:
                pd.DataFrame([{"figure":k,"sheets":names} for k,(_,names) in FIGURES.items()]).to_excel(writer,sheet_name="Index",index=False)
                for key,frame in tables.items():frame.to_excel(writer,sheet_name=key,index=False,freeze_panes=(1,1))
        else:
            copy2(source_book,stage/book_name)
        backup=stage/"previous";backup.mkdir();installed=[]
        try:
            for f in sorted(stage.glob("*.*")):
                target=dest/f.name;old=backup/f.name
                if target.exists():os.replace(target,old)
                installed.append((target,old));os.replace(f,target)
        except BaseException:
            for target,old in reversed(installed):
                target.unlink(missing_ok=True)
                if old.exists():os.replace(old,target)
            raise


def publish_submission(root,report,dest):
    render(dest,collect(root,report))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    fallback=Path(os.environ.get("DIR_WORK",Path(__file__).resolve().parents[3]))/"analysis"
    root_default=Path(os.environ.get("YY_ANALYSIS_ROOT",Path(os.environ.get("ANALYSIS_ROOT",fallback))/"yy"))
    p.add_argument("--analysis-root",type=Path,default=root_default)
    p.add_argument("--source-book",type=Path,help="Previously exported Figure_source_data.xlsx for participant-free redraw")
    p.add_argument("--output-dir",type=Path)
    a=p.parse_args()
    report=a.analysis_root/"paper/ehj"; dest=a.output_dir or report/"submission"
    if dest.resolve()==(report/"submission").resolve() and dest.is_dir():
        from keep_paper import preserve
        preserve(a.analysis_root,["ehj"])
    if a.source_book:
        with pd.ExcelFile(a.source_book) as book:
            tables={k:book.parse(k) for k in book.sheet_names if k!="Index"}
        render(dest,tables,a.source_book)
    else:
        with file_lock(a.analysis_root/"paper/jobs/ehj_article.lock"):
            publish_submission(a.analysis_root,report,dest)
            focus=report/"full_followup/prot_met_bbc"
            if (focus/"CAD/Figure_index.tsv").is_file():
                from full_followup_paper import copy_supplements
                copy_supplements(focus,dest,report if dest.resolve()==(report/"submission").resolve() else None)
                if (focus/"CAD/CAD_history_duration.xlsx").is_file():
                    from clinical_history_figures import render as render_history
                    render_history(focus,dest/"Clinical_history_figures")
                    from ehj_figure_plates import render_paper
                    render_paper(focus,dest)
    print(f"Submission artwork: {dest.resolve()}")
