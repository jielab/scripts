"""Aggregate the validated per-trait PRSformer sheets without opening participant files."""
from pathlib import Path
import numpy as np
import pandas as pd

SHEETS = {
    "prsformer_comparison": ["trait","ancestry","n_evaluable","families","metric","comparator",
        "comparator_value","prsformer_value","comparator_minus_prsformer","low","high","valid_draws","ci_status","small_data_experiment"],
    "prsformer_status": ["trait","status","detail"],
    "prsformer_performance": ["trait","ancestry","method","n_evaluable","primary_loss","r2","auroc"],
    "prsformer_contrasts": ["trait","ancestry","method","reference","metric","difference","ci_low","ci_high"],
    "prsformer_curves": ["trait","ancestry","method","curve","x","y"]
}
FOCUS = ["single.regional","block.stack","csx.population","disco"]
LABELS = {"single.regional":"BRICS", "block.stack":"Block stack", "csx.population":"PRS-CSx", "disco":"DiscoDivas"}

def aggregate(root, traits, src, perf):
    groups={key:[] for key in SHEETS}
    for trait in traits:
        path=Path(root)/"paper"/trait/"Figs1.out.xlsx"
        with pd.ExcelFile(path) as book:
            if "prsformer_status" not in book.sheet_names:
                groups["prsformer_status"].append(pd.DataFrame([dict(trait=trait,status="not_assessed",
                    detail="Earlier workbook has no PRSformer section. Rebuild with brics.paper.sh run.")]))
                continue
            status=book.parse("prsformer_status")
            if len(status)!=1 or status.trait.iloc[0]!=trait:
                raise ValueError(f"Wrong PRSformer status for {trait}")
            groups["prsformer_status"].append(status)
            if status.status.iloc[0]!="evaluated":
                continue
            for name in SHEETS:
                if name=="prsformer_status":continue
                if name not in book.sheet_names:
                    raise ValueError(f"Rebuild {trait}/Figs1.out.xlsx. Missing {name}")
                d=book.parse(name)
                if d.empty or set(d.trait)!={trait} or {"id","eid","group_id","FID","IID"}.intersection(d.columns):
                    raise ValueError(f"Unexpected aggregate in {trait}/{name}")
                groups[name].append(d)
            diff=groups["prsformer_comparison"][-1]
            overall=diff.loc[diff.ancestry.eq("ALL")].set_index("comparator",verify_integrity=True)
            primary=perf[(perf.trait==trait)&(perf.ancestry=="ALL")].set_index("method",verify_integrity=True)
            metric="auroc" if trait=="t2dm" else "r2"
            needed=[ref for ref in FOCUS if ref in primary.index]
            if "single.regional" not in needed or not set(needed)<=set(overall.index):
                raise ValueError(f"Missing matched comparator in {trait}")
            for ref in needed:
                r=overall.loc[ref];b=primary.loc[ref]
                if int(b.n_evaluable)!=int(r.n_evaluable) or int(r.n_evaluable)!=int(status.test_evaluable.iloc[0]):
                    raise ValueError(f"Unequal TEST denominator in {trait}/{ref}")
                if not np.allclose([b[metric],r.comparator_value-r.prsformer_value],
                    [r.comparator_value,r.comparator_minus_prsformer],atol=1e-8,rtol=0,equal_nan=True):
                    raise ValueError(f"Paired estimate disagrees with the primary workbook in {trait}/{ref}")
    result={}
    for key,items in groups.items():
        # Write headers even when every trait is missing to prevent stale results after a rerun.
        frame=pd.concat(items,ignore_index=True) if items else pd.DataFrame(columns=SHEETS[key])
        frame.to_csv(src/(key+".csv"),index=False)
        result[key]=frame
    return result

def workbook(wr,frames):
    from openpyxl.styles import Font, PatternFill, Alignment
    from openpyxl.utils import get_column_letter
    for title,key in [("PRSformer_status","prsformer_status"),("PRSformer","prsformer_comparison"),
                      ("PRSformer_performance","prsformer_performance"),("PRSformer_contrasts","prsformer_contrasts")]:
        df=frames[key]
        df.to_excel(wr,sheet_name=title,index=False)
        sheet=wr.sheets[title]
        sheet.sheet_view.showGridLines=False
        sheet.freeze_panes="C2"; sheet.auto_filter.ref=sheet.dimensions
        for i,field in enumerate(df.columns,1):
            col=get_column_letter(i)
            sheet.column_dimensions[col].width=78 if field=="detail" else max(19,min(36,len(field)+4))
            c=sheet.cell(1,i);c.font=Font(color='FFFFFF',bold=True)
            c.fill=PatternFill('solid',fgColor='125E66')
            for row in range(2,len(df)+2):
                c=sheet.cell(row,i)
                if isinstance(c.value,str):c.data_type="s"
                if field=="detail":
                    c.alignment=Alignment(wrap_text=True,vertical='center')
                    sheet.row_dimensions[row].height=46
                if row%2==0:c.fill=PatternFill("solid",fgColor="EDF6F5")

def lines(src):
    info=pd.read_csv(src/"prsformer_status.csv")
    pairs=pd.read_csv(src/"prsformer_comparison.csv")
    summary=[]
    for r in info.itertuples():
        if r.status!="evaluated":
            summary.append(f"{r.trait} | {r.status} | {r.detail}")
            continue
        suffix=" | limited variant experiment" if str(r.small_data_experiment).lower()=="true" else ""
        pool=pairs[(pairs.trait==r.trait)&(pairs.ancestry=="ALL")].set_index("comparator")
        p=pool.loc["single.regional"]
        metric="AUROC" if r.trait=="t2dm" else "predictive R²"
        summary.append(f"{r.trait} | evaluated | n = {int(p.n_evaluable):,} | PRSformer {metric} = {p.prsformer_value:.5f}{suffix}")
        for ref in FOCUS:
            if ref not in pool.index:continue
            q=pool.loc[ref]
            interval=f"({q.low:+.5f}, {q.high:+.5f})" if np.isfinite([q.low,q.high]).all() else "(interval unavailable)"
            summary.append(f"{LABELS[ref]} {q.comparator_value:.5f}   |   Δ {q.comparator_minus_prsformer:+.5f} {interval}")
    return summary
