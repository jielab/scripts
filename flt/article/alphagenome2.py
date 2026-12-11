"""Score GRCh38 chr1:72263459 A>G in human brain conditions with AlphaGenome 2.
Requires Python >=3.11, alphagenome>=2.1 and ALPHA_GENOME_API_KEY.
Example: python alphagenome2.py --out brain_scores.tsv
"""
import argparse
import os
from pathlib import Path
import tempfile
import pandas as pd

def main():
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--out',required=True,type=Path)
    arg.add_argument('--condition',action='append',help='Explicit reference condition CURIE, repeatable')
    a=arg.parse_args()
    from alphagenome.data import genome
    from alphagenome.models.v2 import dna_client,variant_scorers
    key=os.environ.get('ALPHA_GENOME_API_KEY') or os.environ.get('ALPHAGENOME_API_KEY')
    if not key:arg.error('Set ALPHA_GENOME_API_KEY in the local environment')
    model=dna_client.create(key)
    human=dna_client.Organism.HOMO_SAPIENS
    conditions=model.supported_conditions(human)
    if a.condition:
        c=conditions[conditions.condition.isin(a.condition)]
        if set(a.condition)!=set(c.condition):arg.error('Unrecognised condition ID')
    else:
        brain=r'brain|cerebr|cerebell|cortical|hippocamp|hypothalam|striatu|accumbens|prefrontal|neocortex'
        glia=r'oligodendrocyt|astrocyt|microgli'
        c=conditions[(conditions.biosample_name.str.contains(brain+'|'+glia,case=False,na=False)) &
                     conditions.sc_gene_expression.eq('observed')]
    if c.empty:arg.error('No matching conditions with single-cell RNA tracks')
    v=genome.Variant(chromosome='chr1',position=72263459,reference_bases='A',alternate_bases='G')
    scorers=variant_scorers.RECOMMENDED_VARIANT_SCORERS
    a.out.parent.mkdir(parents=True,exist_ok=True)
    chunks=[]
    for row in c.itertuples():
        print(row.condition,row.biosample_name,flush=True)
        scores=model.score_variant(interval=v.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB),
                    variant=v,condition=row.condition,organism=human,
                    variant_scorers=[scorers['SC_GENE_EXPRESSION'],scorers['SC_GENE_EXPRESSION_ACTIVE']])
        effects,active=[variant_scorers.tidy_scores([s],filter_protein_coding=False,stringify_objects=True) for s in scores]
        keys=['gene_id','track_name','track_strand','imputation_mode']
        x=effects.merge(active[keys+['raw_score']].rename(columns={'raw_score':'active_score'}),on=keys,validate='one_to_one')
        x=x.loc[x.imputation_mode.eq('observed')].copy()
        if x.empty:continue
        x['condition_id']=row.condition;x['condition_label']=row.biosample_name
        x['model']='AlphaGenome 2';x['assembly']='GRCh38';x['pos']=72263459
        x['chrom']='chr1';x['ref']='A';x['alt']='G';x['rsid']='rs1620977'
        x['lnfc_A_vs_G']=-x.raw_score
        chunks.append(x)
    if not chunks:raise ValueError('No observed assay tracks for selected conditions')
    with tempfile.NamedTemporaryFile(dir=a.out.parent,delete=False,suffix='.part') as f:tmp=Path(f.name)
    try:
        pd.concat(chunks,ignore_index=True).to_csv(tmp,sep='\t',index=False)
        os.replace(tmp,a.out)
    finally:tmp.unlink(missing_ok=True)
if __name__=='__main__': main()
