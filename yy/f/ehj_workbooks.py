"""Write one illustrated result's numerical inputs and definitions to each workbook."""
import json
from pathlib import Path

import pandas as pd
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

SPEC = json.loads(Path(__file__).with_name("ehj_figure_sources.json").read_text(encoding="utf-8"))


def write_workbooks(dest, tables, specs=SPEC, outcome=None):
    for fig,info in specs.items():
        with pd.ExcelWriter(dest/(fig+".out.xlsx"),engine="openpyxl") as writer:
            definition = {"Figure":fig,"Outcome":outcome or tables["source_runs"].trait.iloc[0],
                          "Title":info["title"],"Legend":info["legend"],
                          "Tables":", ".join(info["tables"])}
            if fig=="Fig3":
                definition["Pathway annotations"]="KEGG hsa04979, hsa00010, M00088 and hsa00360. https://www.kegg.jp/pathway/hsa04979 | https://www.kegg.jp/pathway/hsa00010 | https://www.kegg.jp/module/M00088 | https://www.kegg.jp/pathway/hsa00360"
            pd.DataFrame(definition.items(),columns=["Field","Description"]).to_excel(writer,sheet_name="figure",index=False)
            sheet=writer.sheets["figure"]
            sheet.column_dimensions["A"].width=20
            sheet.column_dimensions["B"].width=110
            for cell in sheet["B"]:
                cell.alignment=Alignment(vertical="center",wrap_text=True)
                sheet.row_dimensions[cell.row].height=max(18,16*((len(str(cell.value))+98)//99))
            for name in [*info["tables"],"source_runs"]:
                frame=tables[name]
                frame.to_excel(writer,sheet_name=name,index=False,freeze_panes=(1,1))
                sheet=writer.sheets[name]
                sheet.auto_filter.ref=sheet.dimensions
                for col,field in enumerate(frame.columns,1):
                    sample=frame[field].iloc[:100].astype(str).str.len()
                    width=max(len(field),int(sample.max()) if len(sample) else 0)
                    sheet.column_dimensions[get_column_letter(col)].width=min(66,max(12,width+2))
            for sheet in writer.sheets.values():
                for cell in sheet[1]:
                    cell.font=Font(name="Calibri",size=11,bold=True,color="FFFFFF")
                    cell.fill=PatternFill("solid",fgColor="216057")


def result_text(tables):
    def pick(table, **filters):
        frame=tables[table]
        for col,value in filters.items():
            if col not in frame:return pd.DataFrame()
            frame=frame[frame[col].eq(value)]
        return frame

    def interval(row):
        if pd.isna(row["lower"]) or pd.isna(row["upper"]):return " (interval unavailable)"
        return f" (95% CI {row['lower']:+.5f} to {row['upper']:+.5f})"

    trait=tables["source_runs"].trait.iloc[0]
    bins=tables["date_bins"].iloc[:2]
    lines=[f"# {trait}", "## Timing and the first-year metabolic phenotype",
           f"Among {bins.N.sum():,} first-year ICD cases, {bins.prior.sum():,} had REF on or before baseline."]
    g=pick("four_groups",layer="met",group="REF_prior").iloc[0]
    ref=pick("four_groups",layer="met",group="no_prior_any_source").iloc[0]
    if pd.notna(g.get("AUC_vs_no_prior")):
        lines.append(f"In the held-out sample, {int(g.N_outer_test):,} cases had strictly pre-baseline REF and {int(ref.N_outer_test):,} had no prior record. The full-anchor AUC was {g.AUC_vs_no_prior:.3f} (95% CI {g.AUC_lower:.3f} to {g.AUC_upper:.3f}).")
    for row in pick("history_increment",metric="AUC").to_dict("records"):
        lines.append(f"Adding the frozen score to age, sex and lipid treatment changed first-year history-classification AUC by {row['difference']:+.4f}"+interval(row)+".")
    v=tables["volcano"]
    if v.q.notna().any():
        lines.append(f"In the full assayed first-year sample, {sum(v.q<.05)} of {v.q.notna().sum()} estimable metabolic features differed by REF history at FDR < 0.05. Source-specific definitions may share underlying records.")
    lines.append("## Clinical plus protein prediction over ten years")
    for cohort in ["All ICD eligible","REF baseline eligible"]:
        rows=pick("lasso_differences",layer="prot_met",arm="REF + metabolic screen",reference="ICD only",test_set=cohort)
        if not rows.empty:
            lines.append(f"**{cohort}.** The common test cohort comprised {int(rows.test_N.iloc[0]):,} participants with {int(rows.cases.iloc[0]):,} observed events.")
            for row in rows.to_dict("records"):
                lines.append(f"- Paired change in {row['metric']}, screened minus conventional, {row['difference']:+.5f}"+interval(row)+".")
    coef=tables["lasso_coefficients"].pivot(index="feature",columns="arm",values="coefficient")
    for feature in ["GDF15","NTPROBNP","PCSK9"]:
        if feature in coef.index and {"ICD only","REF + metabolic screen"}<=set(coef.columns):
            lines.append(f"{feature} coefficient changed from {coef.loc[feature,'ICD only']:.4f} to {coef.loc[feature,'REF + metabolic screen']:.4f}. Each arm selected its penalty by validation.")
    lines.append("## Matched twin count and prediction error")
    band=pick("density_gradient",layer="met")
    band=band[band.level>=0].sort_values("level")
    if len(band)>1:
        lo,hi=band.iloc[0],band.iloc[-1]
        lines.append(f"Average Brier scores were {lo.Brier:.5f} at {lo.count_range} twins and {hi.Brier:.5f} at {hi.count_range} twins. Case-specific error was {lo.case_Brier:.4f} and {hi.case_Brier:.4f}, respectively.")
    for row in pick("density_contrast",layer="met").to_dict("records"):
        lines.append(f"The risk-standardized high-minus-low Brier difference was {row['difference']:+.5f}"+interval(row)+".")
    z=tables["loss_forecast_test"].iloc[0]
    lines.append(f"Adding twin support to the baseline error forecast changed mean squared forecast error from {z.risk_only_MSE:.8f} to {z.twin_support_MSE:.8f} (paired difference {z.difference:+.8f}, 95% CI {z.lower:+.8f} to {z.upper:+.8f}). These forecasts target the realized squared error for each individual.")
    return "\n\n".join(lines)+"\n"


if __name__=="__main__":
    # A portable replay needs only the released aggregate tables and the drawing scripts.
    import argparse
    import os
    import subprocess
    import tempfile
    p=argparse.ArgumentParser(description="Redraw figures and workbooks from exported aggregate TSVs.")
    p.add_argument("source",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--r-bin",default=str(Path(__file__).resolve().parents[2] / "0f/0os.sh"))
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    inputs={k for v in SPEC.values() for k in v["tables"]}|{"source_runs"}
    tables={k:pd.read_csv(a.source/(k+".tsv"),sep="\t") for k in inputs}
    with tempfile.TemporaryDirectory(dir=a.output) as tmp:
        dest=Path(tmp)
        rcmd=["bash",a.r_bin] if a.r_bin.endswith(".sh") else [a.r_bin]
        subprocess.run([*rcmd,str(Path(__file__).with_name("ehj_figures.R")),str(a.source),str(dest)],check=True)
        write_workbooks(dest,tables)
        for k in SPEC:
            for suffix in [".pdf",".png",".out.xlsx"]:
                os.replace(dest/(k+suffix),a.output/(k+suffix))
