"""Read-only postprocessing of completed legacy CSVs. M4 requires refitting."""
from pathlib import Path
from shutil import copyfile
import numpy as np
import pandas as pd
from pqtl_report import workbook,plt
from pathway import archived_edges,ora,gmt,concordance
from replication import save,theme
from submission import DISEASES,CV
from metrics import bh
from displays import LAB,CODES,comparison,routes

def summarize(src,out):
    theme()
    out.mkdir(exist_ok=True,parents=True)
    read=lambda k:pd.read_csv(src/(k+'.csv'))
    a=read('primary').dropna(subset=['test_AUC']).set_index('Y')
    order=[k for k in CV if k in a.index]+[k for k in a.adjusted_AUC.sort_values(ascending=False).index if k not in CV]
    t=read('risk_test').set_index(['Y','model'])
    c=read('risk_contrasts')
    values=[];deltas=[]
    for y,r in a.loc[order].iterrows():
        keys=['equal','adj_equal','adj_equal_pgs','adj_minus_pgs',r.winner,'adj_'+r.adjusted_winner]
        for i,k in enumerate(keys):
            rec=dict(Y=y,id=CODES[i],label=LAB[i],model=k,status='needs_refit')
            if i != 3 and (y,k) in t.index:
                rec.update(t.loc[(y,k)].to_dict(),status='available')
            values.append(rec)
        comp=c[(c.Y==y)&(c.model==keys[-1])&(c.reference=='adj_equal_pgs')].iloc[0].to_dict()
        deltas.append(dict(**comp,id='M6',versus='M3'))
    s=pd.DataFrame(values);contrast=pd.DataFrame(deltas)
    save(comparison(s,contrast,order,[DISEASES[k] for k in order],s.AUC.isna().any()),out,'AUC')
    absolute=read('interaction_adjusted')
    idx=['Y','family','x','z']
    def pick(role):
        return absolute[absolute.partition.eq(role)][idx+['risk_difference_product','p','q_across_requested']]
    v=pick('development').merge(pick('validation'),on=idx,suffixes=('_fit','_test'),validate='one_to_one')
    v=v.rename(columns={'risk_difference_product_fit':'beta_fit','risk_difference_product_test':'beta_test'})
    v['scale']='absolute'
    l=read('interaction_tests').rename(columns={'beta_step_fit':'beta_fit','beta_step_test':'beta_test'})
    l['scale']='logit'
    keys=idx+['scale','p_fit','p_test','beta_fit','beta_test']
    z=pd.concat([v[keys],l[keys]],ignore_index=True)
    z['same_sign']=z.beta_fit*z.beta_test>0
    z['p_conjunction']=np.where(z.same_sign,np.maximum(z.p_test,z.p_fit),1)
    z['q_conjunction']=bh(z.p_conjunction.fillna(1))
    z=z.sort_values('p_conjunction')
    z.to_csv(out/'Archived_interactions.csv',index=False)
    import linkage
    edges=[]
    for f in sorted((src.parent/'main').glob('*/prot/pillar_edges.csv')):
        edges.append(pd.read_csv(f).assign(Y=f.parents[1].name,platform='prot'))
    w=linkage.crosswalk(pd.concat(edges,ignore_index=True) if edges else pd.DataFrame(),read('module_members'),src.parent/'1.pQTL')
    fixed=pd.DataFrame()
    if len(w):
        w.to_csv(out/'protein_crosswalk.csv.gz',index=False)
        fixed=w[w.protein.isin(['LAMP3','CXCL17','WFDC2'])]
        fig=linkage.plot(w,'cvd_cad')
        if fig is not None:save(fig,out,'Smoking_proteins')
    paths=pd.read_csv(out/'pillar_pathways.csv.gz')
    for y in CV:
        if y in set(paths.Y):save(routes(paths,y),out,'Pathways_'+y)
    report=pd.DataFrame({'Methods':[
        'Aggregate reanalysis. M4 cannot be reconstructed without individual data.',
        'M1 mean. M2 mean plus covariates. M3 adds disease PGS. M4 requires eight component-specific PGSs and covariates.',
        'M5 core winner and M6 adjusted winner, both include the disease PGS. M6 minus M3 holds the adjustment set constant.',
        'Archived conjunction requires equal direction. P = maximum of the two P values, otherwise 1. BH over available terms across both scales.',
        'Only existing single-product tests are in the conjunction table. New hierarchical terms need a fresh run.',
        'Reactome terms with 5–300 observed proteins. Overrepresentation among discovery associations. No disease validation here.',
        'Tests include all terms even if overlap=0. Multiple cohorts overlap. Separate YS small module ORA uses both measurement and eligibility universes.',
        'No individual data, external validation, or causal mediation estimates.']})
    workbook(out/'Archive.xlsx',{'Methods':report,'Performance':s,'M6_vs_M3':contrast,
      'Candidates':fixed,'Interactions':z,'Absolute_original':absolute,'Logit_joint':read('interaction_joint'),
      'Significant_pillars':paths[paths.global_q<.05],'Tests':pd.read_csv(out/'pillar_tests.csv'),
      'Small_modules':pd.read_csv(out/'pathway_agreement.csv'),'Mapping':pd.read_csv(out/'pathway_mapping.csv')})
    print(z.groupby('scale').size(),z[z.q_conjunction.lt(.05)].groupby('scale').size())
    print(z[(z.Y.isin(CV))&(z.q_conjunction<.05)][idx+['q_conjunction']].head(8))

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('root',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--prepared',action='store_true',help='Reuse ORA tables already in the output directory')
    a=p.parse_args()
    if not a.prepared:
        from pathway import prior
        import sys
        sys.argv=sys.argv[:3]
        prior()
    summarize(a.root/'paper',a.out)

