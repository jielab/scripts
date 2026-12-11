"""Insert the verified results in a copy of the EHJ supplement."""
from copy import deepcopy
from datetime import datetime, timezone
from pathlib import Path
import os
import tempfile
from uuid import uuid4
from zipfile import ZipFile

from lxml import etree as ET
import pandas as pd

W="{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
TITLE="Ten-year risk of a first hospital CAD record after baseline history exclusions"


def text_of(e):
    return "".join(t.text or "" for t in e.iter(W+"t"))


def copy_text(element,value):
    out=deepcopy(element)
    texts=list(out.iter(W+"t"))
    if not texts:raise ValueError("Missing template text")
    texts[0].text=value
    for t in texts[1:]:t.text=""
    return out


def ci(row):
    def fmt(x):
        return f"{x:.2f}".replace("-0.00","0.00").replace("-","−")
    return f"{fmt(row.estimate)} ({fmt(row.lower)} to {fmt(row.upper)})"


def render(template, output, tables, meta):
    with ZipFile(template) as src,ZipFile(output,"w") as dest:
        for entry in src.infolist():
            raw=src.read(entry)
            if entry.filename=="word/document.xml":
                tree=ET.fromstring(raw);body=tree.find(W+"body")
                def para(prefix):
                    found=[p for p in body.findall(W+"p") if text_of(p).startswith(prefix)]
                    if len(found)!=1:raise ValueError("Expected one template paragraph beginning "+prefix)
                    return found[0]
                if any(text_of(p).startswith(("Table S13.","Supplementary Table S13.")) for p in body.findall(W+"p")):
                    raise ValueError("Supplement template already contains Table S13")
                toc=para("Table S12.")
                toc.addnext(copy_text(toc,"Table S13. "+TITLE))
                head=para("Supplementary Table S12.")
                methods=para("Clinical and protein risk prediction")
                mbody=methods.getnext()
                marker=para("Baseline profile matching, local risk")
                marker.addprevious(copy_text(methods,"Metabolomic and routine blood profiles and incident hospital CAD"))
                marker.addprevious(copy_text(mbody,"We followed participants whose available records contained no evidence of CAD on or before baseline. We checked hospital diagnoses, baseline self-report, UK Biobank first occurrences, primary care, dated coronary procedures and local CAD phenotype records. Participants with unresolved CAD timing were excluded. A first hospital CAD diagnosis during the first year remained an eligible event. Linked records can miss earlier disease."))
                marker.addprevious(copy_text(mbody,"All models used the same participants with complete clinical measurements and both assay panels. Within each of three blocks (NMR, blood chemistry and blood counts), candidate measures required at least 70% coverage in the fitting partition, and each participant required at least 70% of eligible measures. We standardized measurements using the fitting data, imputed missing values with the fitting mean and limited standardized values to ±8 SD. Approximately 20% of families formed the held-out test set. Among development families, four fifths were allocated to fitting and one fifth to tuning. We selected the penalty for each binomial LASSO (glmnet, α = 1) by weighted log loss in the tuning set."))
                marker.addprevious(copy_text(mbody,"The endpoint was a first hospital CAD diagnosis within ten years of baseline. Death, loss to follow-up and administrative end of follow-up were censoring events. We used a reverse Kaplan–Meier curve from the fitting partition to weight observed ten-year outcomes. This analysis estimates risk under independent censoring of deaths. We estimated cumulative/dynamic AUC and Brier scores in the test set. Paired differences used the same family bootstrap draws for every model."))
                table0=para("REF-eligible (").getnext()
                if table0.tag!=W+"tbl":raise ValueError("Expected the four-column clinical prediction table")
                anchor=para("LDL cholesterol estimates use participants").getnext()
                def add(el):anchor.addprevious(el)
                note=para("LDL cholesterol estimates use participants")
                add(copy_text(head,"Supplementary Table S13. "+TITLE))
                n=tables["split"].set_index("role").loc["test"]
                add(copy_text(note,f"The common test set comprised {n.N:,} participants. Over ten years, {n.events:,} had a first hospital CAD record, {n.event_free_past_10y:,} remained under observation without hospital CAD through ten years and {n.censored:,} were censored before ten-year status could be established."))
                stats=tables["performance"].set_index(["model","metric"])
                delta=tables["paired_changes"].set_index(["model","metric"])
                clinical=stats.loc[("Clinical","AUC"),"estimate"]
                with_nmr=stats.loc[("Clinical + NMR","AUC"),"estimate"]
                with_blood=stats.loc[("Clinical + routine blood","AUC"),"estimate"]
                add(copy_text(note,f"The ten-year AUC was {clinical:.2f} with clinical predictors alone, {with_nmr:.2f} with clinical predictors and NMR, and {with_blood:.2f} with clinical predictors and routine blood tests."))
                rows=[["Model","Ten-year AUC (95% CI)","Change in AUC vs clinical (95% CI)","Brier × 100 (95% CI)"]]
                for model in tables["performance"].model.unique():
                    diff=ci(delta.loc[model,"AUC"]) if (model,"AUC") in delta.index else ("Reference" if model=="Clinical" else "—")
                    rows.append([model,ci(stats.loc[model,"AUC"]),diff,ci(stats.loc[model,"Brier x 100"])])
                tab=deepcopy(table0)
                originals=tab.findall(W+"tr")
                for tr in originals:tab.remove(tr)
                for i,row in enumerate(rows):
                    tr=deepcopy(originals[0 if i==0 else 1+(i-1)%min(2,len(originals)-1)])
                    cells=tr.findall(W+"tc")
                    if len(cells)!=len(row):raise ValueError("Unexpected number of columns in supplement template")
                    for tc,txt in zip(cells,row):
                        p=tc.find(W+"p");tc.replace(p,copy_text(p,txt))
                    tab.append(tr)
                add(tab)
                add(copy_text(note,f"The clinical model included age, sex, BMI, systolic and diastolic blood pressure, total cholesterol, HDL cholesterol and HbA1c. Shared routine blood measures entered a combined model once. Intervals are pointwise 95% intervals from {meta['bootstrap']:,} test-family bootstrap samples."))
                tr=tables["history_transfer"]
                if len(tr):
                    add(copy_text(methods,"Original baseline CAD history scores"))
                    scores=tr.set_index("model")
                    add(copy_text(note,f"We also applied the original NMR and routine blood history scores, with their original weights and direction, to {meta['transfer_N']:,} test participants, including {meta['transfer_events']:,} ten-year cases. For the subsequent hospital endpoint, the AUC was {ci(scores.loc['NMR'])} for NMR and {ci(scores.loc['Routine blood'])} for routine blood. These scores were developed to distinguish baseline histories. The LASSO models above were fitted to subsequent hospital CAD."))
                else:
                    add(copy_text(note,"The original baseline history scores could not be evaluated in this test set."))
                raw=ET.tostring(tree,encoding="UTF-8",xml_declaration=True,standalone=True)
            dest.writestr(entry,raw)


def publish(parent, template, tables, metadata):
    parent.mkdir(parents=True,exist_ok=True)
    run=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")+"-"+uuid4().hex[:8]
    with tempfile.TemporaryDirectory(dir=parent) as td:
        stage=Path(td)/"results";stage.mkdir()
        with pd.ExcelWriter(stage/"CAD_incident_glmnet.xlsx",engine="openpyxl") as xls:
            for name,frame in tables.items():
                frame.to_excel(xls,sheet_name=name,index=False,freeze_panes=(1,1))
        render(template,stage/"yy_Supp_FINAL.docx",tables,metadata)
        runs=parent/"runs";runs.mkdir(exist_ok=True)
        os.replace(stage,runs/run)
        link=Path(td)/"latest";link.symlink_to(Path("runs")/run,target_is_directory=True)
        os.replace(link,parent/"latest")
    return parent/"latest"
