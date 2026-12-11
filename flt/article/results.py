"""Orient published estimates to higher relative liking for the unsweetened preparation."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sources import HERE,FOODS
sys.path.insert(0,str(HERE.parent/'sweet'))
from bounds import evaluate
DRINK={'G738':'Coffee','G855':'Tea'}
ITEMS=['G741','G740','G858','G857','G738','G855']
ITEM_LABEL=['Coffee without sugar','Coffee with sugar','Tea without sugar','Tea with sugar','Coffee contrast','Tea contrast']
def panel_status(root, foods=FOODS):
    ledgers = []
    for food in foods:
        smr_dir = root / food / '04smr'
        ledger = smr_dir / 'panel-status.tsv'
        if not ledger.is_file():
            continue
        status = pd.read_csv(ledger, sep='\t').assign(pair_food=food)
        status['n_valid_smr'] = pd.array([pd.NA] * len(status), dtype='Int64')
        status['n_valid_heidi'] = pd.array([pd.NA] * len(status), dtype='Int64')
        tests = smr_dir / 'probe-tests.tsv'
        if tests.is_file():
            probes = pd.read_csv(tests, sep='\t', usecols=['Tissue','Trait','p_SMR','p_HEIDI'])
            for tissue, group in status.groupby('Tissue'):
                if set(group.Trait) != {food,'edu'} or not group.Status.eq('completed').all():
                    continue
                for idx, row in group.iterrows():
                    subset = probes[probes.Tissue.eq(tissue) & probes.Trait.eq(row.Trait)]
                    for col, dest in [('p_SMR','n_valid_smr'),('p_HEIDI','n_valid_heidi')]:
                        status.loc[idx, dest] = pd.to_numeric(subset[col], errors='coerce').between(0,1).sum()
        ledgers.append(status)
    return pd.concat(ledgers,ignore_index=True) if ledgers else pd.DataFrame()


def add_brain(t,run):
    if not (run/'COMPLETE').is_file() or (run/'COMPLETE').read_text().strip()!='brain':raise ValueError('Incomplete focal brain run')
    smr=[];expr=[]
    x=pd.read_csv
    for food in FOODS:
        base=run/food
        matched=base/'04smr/matched.tsv'
        if matched.exists():smr.append(x(matched,sep='\t').assign(pair_food=food,pair_outcome='edu'))
        e=x(base/'03placo/expression-coloc.csv')
        e=e[e.tissue.str.startswith(('BrainMeta','SingleBrain'),na=False) & e.gene.eq('NEGR1')].copy()
        e['pair_food']=food;e['pair_outcome']='edu';expr.append(e)
    def biological(frame,tissue_col):
        return frame[tissue_col].str.startswith(('BrainMeta','SingleBrain'),na=False)
    z=t['smr'];t['smr']=pd.concat([z[~biological(z,'Tissue')],*smr],ignore_index=True)
    z=t['expr_coloc'];raw=pd.concat(expr,ignore_index=True)
    if 'expression_sd' in raw and 'p12' in raw:
        raw=raw[raw.expression_sd.eq(1)&raw.p12.eq(1e-5)]
    t['expr_coloc']=pd.concat([z[~biological(z,'tissue')],raw],ignore_index=True)
    t['brain_panel_status']=panel_status(run)
def prepare(d,extras,ag):
    t={}
    x=d[1].query('outcome=="edu"').copy()
    if x.food.duplicated().any():raise ValueError('Duplicate food–education rows')
    t['screen']=x
    s=x.set_index('food').loc[ITEMS].reset_index()
    s['estimate']=s.rg*np.where(s.food.isin(FOODS),-1,1);s['label']=ITEM_LABEL;t['items']=s
    obs=d[3].query('direction=="measure_to_liking"').copy();obs['estimate']=-obs.beta;obs['drink']=obs.food.map(DRINK);t['observed']=obs
    cb=HERE.parent/'sweet/data';t['components']=evaluate(cb/'cog.csv',cb/'noncog.csv')
    m=d[9].copy();m['benefit']=-m.beta_standardized;m['drink']=m.pair_food.map(DRINK);t['mri']=m
    l=d[13];t['coloc']=l[l.shared_lead.eq('rs1620977') & l.comparison.str.endswith('/ edu',na=False)].copy()
    t['expr_coloc']=l[l.gene.eq('NEGR1') & l.expression_sd.eq(1)&l.p12.eq(1e-5)].copy()
    overlap=d[15].copy();t['overlap']=overlap[overlap.source.str.contains('overlap-mrlap')].copy()
    mr=[]
    for f in FOODS:
        row=x.set_index('food').loc[f]
        for prefix,title in [('reverse','EA4'),('ea2','EA2')]:
            mr.append((DRINK[f],title,-row[prefix+'_b'],row[prefix+'_se'],row['reverse_nsnp' if prefix=='reverse' else 'ea2_n_iv']))
    t['ivw']=pd.DataFrame(mr,columns=['drink','release','estimate','se','instruments'])
    t['ldsc_hdl']=d[7];t['smr']=d[12][d[12].source.str.endswith('/matched.tsv')].dropna(axis=1,how='all').copy();t['variant']=d[16]
    v=d[16].iloc[0]
    if (v.EA,v.NEA)!=('A','G') or v.BETA<=0:raise ValueError('Education-increasing allele changed; review orientation')
    from phenotype import deepen
    deepen(t,d)
    t['gtex']=pd.read_csv(HERE/'data/gtex.csv');t['gtex']['NES_A_vs_G']=-t['gtex'].nes
    t['singlebrain']=pd.read_csv(HERE/'data/singlebrain.csv')
    for spec in extras:
        if not (spec/'COMPLETE').is_file():raise ValueError(f'Incomplete extension run: {spec}')
        for p in sorted(list((spec/'tables').glob('*.csv'))+[p for p in (spec/'genetics/joint_rg.csv',spec/'genetics/target_rg.csv') if p.is_file()]):
            if p.stem in t:raise ValueError('Ambiguous results for '+p.stem)
            t[p.stem]=pd.read_csv(p)
    if ag:
        a=pd.read_csv(ag,sep='\t')
        valid=(a.model.eq('AlphaGenome 2')&a.assembly.eq('GRCh38')&a.chrom.eq('chr1')&a.pos.eq(72263459)&a.ref.eq('A')&a.alt.eq('G')&a.rsid.eq('rs1620977'))
        if a.empty or not valid.all() or not np.isfinite(a.raw_score).all() or not np.allclose(a.lnfc_A_vs_G,-a.raw_score):raise ValueError('Invalid AlphaGenome 2 score table or allele direction')
        t['ag2']=a
    return t
