"""Completion gate independent of the paper code."""
import os,json
from pathlib import Path
import pandas as pd
root=Path(os.environ['FLT_OUT'])
d=root/'nhb'
meta=dict(generation=os.environ['FLT_RUN_ID'],smr={},run_hdl=os.environ.get('FLT_RUN_HDL'))
for g in ['joint','edu','eduYcog','eduNcog']:
    one=json.loads((d/('run-'+g+'.json')).read_text())
    if one['generation']!=meta['generation']:raise ValueError('NHB generation mismatch')
    meta['smr'].update(one['smr'])
if len(pd.read_csv(d/'mr/planned_pairs.csv'))!=36 or len(pd.read_csv(d/'X15.csv'))!=18 or len(pd.read_csv(d/'X24.csv'))!=16:raise ValueError('Missing planned analyses')
if len(meta['smr'])!=6 or len(list(d.glob('*/overlap/overlap-mrlap.csv')))!=18:raise ValueError('Incomplete pair follow-up')
for k in meta['smr']:
    for n in ['native/GenomicRiskLoci.txt','native/magma.genes.out','native/genes.txt','03phewas/trait_class_locus_counts.tsv']:
        if not (d/k/n).is_file():raise FileNotFoundError(d/k/n)
(d/'run.json').write_text(json.dumps(meta,indent=2))
print('NHB stage complete. SMR panels:',meta['smr'])
