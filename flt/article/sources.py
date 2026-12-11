"""Read either a completed run or the identically labelled exported FLT workbook."""
from pathlib import Path
import re
import pandas as pd
import zipfile
from lxml import etree as ET
from openpyxl import load_workbook
from openpyxl.utils.cell import column_index_from_string

HERE=Path(__file__).resolve().parent
FOODS=('G738','G855')
PATTERNS={
 1:['screen/pairs.tsv'],3:['cohort-associations/cross-sectional.csv'],
 4:['02uvmr/*/uvmr_results.csv'],5:['02uvmr/*/uvmr_sensitivity_table.csv','02uvmr/*/uvmr_snp_counts.csv'],
 8:['followup/edu/{food}/01intake/spearman_selected_actual_liking.csv','followup/edu/{food}/01lm/lm_results.csv'],
 11:['followup/edu/{food}/03placo/*_summary.tsv','followup/edu/{food}/03annotation/native/leadSNPs.txt','followup/edu/{food}/03annotation/native/GenomicRiskLoci.txt'],
 7:['02ldsc/*/ldsc_hdl_results.csv'],
 9:['followup/edu/{food}/01lm/mri/mri_lm_results.csv'],
 12:['followup/edu/{food}/04smr/matched.tsv','followup/edu/{food}/03annotation/MAGMA_GTEx54_all.csv','followup/edu/{food}/03annotation/gene_mapping/*gene_evidence.tsv'],
 13:['followup/edu/{food}/03placo/coloc-results.csv','followup/edu/{food}/03placo/expression-coloc.csv','followup/edu/{food}/03placo/credible-overlap.csv'],
 15:['followup/edu/{food}/overlap/overlap-mrlap.csv','education-discovery/edu/discovery-ivw.csv'],
 16:['instruments/brain/edu.tsv']}
def select(i,d):
    if d.empty or i==1:return d
    f={3:'food',7:'trait1',15:'gwas_id'}.get(i,'pair_food')
    if i==16:return d[(d['source']=='instruments/brain/edu.tsv') & d.SNP.eq('rs1620977')]
    if i in (4,5):
        mask=(d.exposure.isin(FOODS) & d.outcome.eq('edu')) | (d.outcome.isin(FOODS) & d.exposure.eq('edu'))
        return d[mask].dropna(axis=1,how='all').reset_index(drop=True)
    mask=d[f].isin(FOODS)
    if i==3:mask &= d.outcome.eq('edu')
    if i==7:mask &= d.trait2.eq('edu')
    if i in [8,9,11,12,13]:mask &= d.pair_outcome.eq('edu')
    if i==12:mask &= d.source.str.endswith(('/matched.tsv','/MAGMA_GTEx54_all.csv','gene_evidence.tsv'))
    if i==15:mask &= d.source.str.contains('education-discovery/edu/|followup/edu/')
    return d[mask].dropna(axis=1,how='all').reset_index(drop=True)
def live(root):
    frames={}
    for i,patterns in PATTERNS.items():
        files=sorted(set(p for pattern in patterns for food in FOODS for p in root.glob(pattern.format(food=food))))
        parts=[]
        for p in files:
            d=pd.read_csv(p,sep=',' if p.suffix=='.csv' else '\t',low_memory=False)
            r=p.relative_to(root);d['source']=r.as_posix()
            if r.parts[0]=='followup': d['pair_outcome'],d['pair_food']=r.parts[1:3]
            parts.append(d)
        frames[i]=select(i,pd.concat(parts,ignore_index=True)) if parts else pd.DataFrame()
    return frames
def from_workbook(book, screen_only=False):
    result={}
    wb=load_workbook(book,read_only=True,data_only=True)
    with zipfile.ZipFile(book) as z:
        shared='xl/sharedStrings.xml' in z.namelist()
        for idx in ([1] if screen_only else PATTERNS):
            pieces=[]
            for ws in wb:
                if not ws.title.startswith(f'S{idx:02d} '):continue
                if shared:
                    rows=ws.values;heads=next(rows);buf=[]
                    for row in rows:
                        if idx==1 or any(x in row for x in (*FOODS,'rs1620977')):buf.append(row)
                    pieces.append(pd.DataFrame(buf,columns=heads))
                    continue
                # Excel export uses inline strings. Reject non-target rows before parsing XML.
                with z.open(ws._worksheet_path.lstrip('/')) as fp:
                    tail=b'';heads=None;records=[]
                    while chunk:=fp.read(1<<20):
                        parts=(tail+chunk).split(b'</row>');tail=parts.pop()
                        for part in parts:
                            if heads and idx!=1 and not any(tag in part for tag in (b'>G738<',b'>G855<',b'>rs1620977<')):continue
                            row=ET.fromstring(part[part.index(b'<row '):]+b'</row>')
                            vals={column_index_from_string(re.match('[A-Z]+',c.get('r'))[0]): ''.join(c.itertext()) for c in row}
                            if heads is None:heads=vals;continue
                            records.append({heads[k]:v for k,v in vals.items() if k in heads})
                    pieces.append(pd.DataFrame(records,columns=list(heads.values()) if heads else []))
            d=pd.concat(pieces,ignore_index=True) if pieces else pd.DataFrame()
            for col in d:
                try:d[col]=pd.to_numeric(d[col])
                except (ValueError,TypeError):pass
            result[idx]=select(idx,d)
    wb.close()
    return result
def archived():
    return {i:pd.read_csv(HERE/'data'/f'S{i:02d}.csv.gz',low_memory=False) for i in PATTERNS}
