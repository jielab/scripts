"""Common paper scaffold for an outcome in the panel, using its own tested hypotheses."""
import json
from docx.shared import Inches
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from manuscript import doc, table

METHODS=[("rg","Genetic correlation","rg_q"),("forward_b","Food liking to outcome","forward_q"),
         ("reverse_b","Outcome to food liking","reverse_q"),("observational_b","Observed association","observational_q")]

def build(y, screen, status, out, sweet=None):
    x=screen.loc[screen.outcome.eq(y)].copy()
    if x.empty:raise ValueError("No screen for "+y)
    trait=str(x.outcome_label.iloc[0]);main=doc();supp=doc()
    for document,prefix in [(main,"Food liking and "+trait),(supp,"Supplementary information")]:
        document.add_heading(prefix,0)
    main.add_paragraph(f"We examined {len(x)} food-liking traits in relation to {trait.lower()} using the common analysis panel. The estimates below retain the direction of the original food-liking instruments.")
    main.add_heading("Results",1)
    counts=[]
    for i,(field,label,q) in enumerate(METHODS,1):
        z=x.dropna(subset=[field,q]).sort_values(q) if {field,q}<=set(x) else x.iloc[:0]
        counts.append([label,len(z),int(z[q].lt(.05).sum())])
        main.add_heading(f"Figure {i}. {label}",2)
        if z.empty:
            main.add_paragraph("No estimable results were available for this outcome and method.")
            continue
        fig,ax=plt.subplots(figsize=(6.4,3.1),layout="constrained")
        order=z.sort_values(field)
        ax.scatter(np.arange(len(z)),order[field],c=np.where(order[q].lt(.05),"#166a76","#a9afb2"),s=13)
        ax.axhline(0,lw=.7,color="grey");ax.set(xlabel="Food-liking traits ranked by estimate",ylabel=label)
        path=out/f"Figure{i}.png";fig.savefig(path,dpi=230);fig.savefig(path.with_suffix(".pdf"));plt.close(fig)
        main.add_picture(str(path),width=Inches(6.1))
        main.add_paragraph(f"Within-outcome q < 0.05 for {z[q].lt(.05).sum()} of {len(z)} tested traits. Highlighted points pass this threshold.")
        supp.add_heading("Leading estimates for "+label.lower(),2)
        cols=["food","food_label",field,q];table(supp,["ID","Food-liking trait","Estimate","q"],z[cols].head(10).itertuples(index=False,name=None))
    main.add_heading("Table 1. Analysis coverage",2)
    table(main,["Analysis","Tested","q < 0.05"],counts)
    if sweet:
        from publish import sweet_summary
        sweet_summary(main,sweet)
    main.add_heading("Interpretation",1)
    main.add_paragraph("[[Select a biological question and review outcome-specific locus, replication and cohort evidence before writing the discussion.]]")
    supp.add_paragraph("The accompanying workbook retains all screened traits and the available SMR decisions.")
    main.save(out/"flt_Main.docx");supp.save(out/"flt_Supp.docx")
    with pd.ExcelWriter(out/"flt_Source_Tables.xlsx",engine="openpyxl") as w:
        x.to_excel(w,sheet_name="Screen",index=False)
        if sweet:
            pd.DataFrame([json.loads((sweet/"provenance.json").read_text())]).to_excel(w,sheet_name="Cohort definition",index=False)
            paths=[sweet/"genetics/target_rg.csv",*sorted((sweet/"tables").glob("*.csv"))]
            for p in paths:
                pd.read_csv(p).to_excel(w,sheet_name=p.stem[:31],index=False)
        if not status.empty:status[status.Outcome.eq(y)].to_excel(w,sheet_name="SMR status",index=False)
