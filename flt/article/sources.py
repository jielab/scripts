"""Read only current, run-local FLT estimates."""
from pathlib import Path
import re
import pandas as pd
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
            if not p.resolve().is_relative_to(root.resolve()):raise ValueError("Results outside current run: "+str(p))
            if not p.stat().st_size:continue
            d=pd.read_csv(p,sep=',' if p.suffix=='.csv' else '\t',low_memory=False)
            if d.empty:continue
            r=p.relative_to(root);d['source']=r.as_posix()
            if r.parts[0]=='followup': d['pair_outcome'],d['pair_food']=r.parts[1:3]
            parts.append(d)
        frames[i]=select(i,pd.concat(parts,ignore_index=True)) if parts else pd.DataFrame()
    return frames
