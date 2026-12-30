"""Orient published estimates to higher relative liking for the unsweetened preparation."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sources import HERE,FOODS
sys.path.insert(0,str(HERE.parent/'sweet'))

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


def prepare(d,root,sweet,ag):
    import json
    for i in (1,3,4,7,8,9,11,12,13,15):
        if d[i].empty:raise ValueError(f"Missing current education table S{i:02d}. Inspect the analysis logs")
    t={}
    x=d[1].query('outcome=="edu"').copy()
    if x.food.duplicated().any():raise ValueError('Duplicate food–education rows')
    t['screen']=x
    from item_contrasts import screen_bounds
    t['item_screen_bounds'] = screen_bounds(d[1])
    s=x.set_index('food').loc[ITEMS].reset_index()
    s['estimate']=s.rg*np.where(s.food.isin(FOODS),-1,1);s['label']=ITEM_LABEL;t['items']=s
    obs=d[3].query('direction=="measure_to_liking"').copy();obs['estimate']=-obs.beta;obs['drink']=obs.food.map(DRINK);t['observed']=obs
    t["provenance"]=pd.DataFrame([json.loads((root/"design/provenance.json").read_text())])
    t["availability"]=pd.DataFrame()
    m=d[9].copy();m['benefit']=-m.beta_standardized;m['drink']=m.pair_food.map(DRINK);t['mri']=m
    l=d[13]
    win=l[l.source.str.endswith("/coloc-results.csv") & l.chr.astype(str).str.replace(r"\.0$","",regex=True).eq("1") &
          l.start.le(72263459) & l.end.ge(72263459) & l.status.eq("ok")].copy()
    t["coloc"]=win
    t["expr_coloc"]=l[l.gene.eq("NEGR1") & l.expression_sd.eq(1) & l.p12.eq(1e-5)].copy() if {"gene","expression_sd"}<=set(l) else pd.DataFrame()
    overlap=d[15].copy();t['overlap']=overlap[overlap.source.str.contains('overlap-mrlap')].copy()
    mr=[]
    for f in FOODS:
        row=x.set_index('food').loc[f]
        for prefix,title in [('reverse','EA4'),('ea2','EA2')]:
            mr.append((DRINK[f],title,-row[prefix+'_b'],row[prefix+'_se'],row['reverse_nsnp' if prefix=='reverse' else 'ea2_n_iv']))
    t['ivw']=pd.DataFrame(mr,columns=['drink','release','estimate','se','instruments'])
    t['ldsc_hdl']=d[7];t['smr']=d[12][d[12].source.str.endswith('/matched.tsv')].dropna(axis=1,how='all').copy();t['variant']=d[16]
    t["gtex"]=pd.DataFrame()
    t["singlebrain"]=pd.DataFrame()
    for key in ["gtex","singlebrain"]:
        path=root/"molecular"/(key+".csv")
        if path.is_file():t[key]=pd.read_csv(path)
    status=[]
    if (root/"molecular/coverage.json").is_file():
        status.extend((k,json.dumps(v,ensure_ascii=False)) for k,v in json.loads((root/"molecular/coverage.json").read_text()).items())
    for spec in ([sweet] if sweet else []):
        if not (spec/'COMPLETE').is_file():raise ValueError(f'Incomplete extension run: {spec}')
        for p in sorted(list((spec/'tables').glob('*.csv'))+[p for p in (spec/'genetics/joint_rg.csv',spec/'genetics/target_rg.csv') if p.is_file()]):
            if p.stem in t:raise ValueError('Ambiguous results for '+p.stem)
            t[p.stem]=pd.read_csv(p)
        detail=spec/"genetics/component_status.json"
        if not detail.is_file():raise ValueError("Missing education component status")
        state=json.loads(detail.read_text())
        status.append(("Cog/NonCog",state["status"]))
        if state["status"]=="complete":
            t["components"]=t.pop("component_bounds")
            for key in ("Cog","NonCog"):
                t[key]=pd.read_csv(spec/"genetics/components"/(key+"-pairs.csv"))
    from phenotype import deepen
    deepen(t,d)
    status.append(("AlphaGenome 2","computed" if ag else "not requested"))
    status.append(("rs1620977 in education instrument audit","present" if not d[16].empty else "absent"))
    t["availability"]=pd.DataFrame(status,columns=["source","status"])
    if ag:
        a=pd.read_csv(ag,sep='\t')
        valid=(a.model.eq('AlphaGenome 2')&a.assembly.eq('GRCh38')&a.chrom.eq('chr1')&a.pos.eq(72263459)&a.ref.eq('A')&a.alt.eq('G')&a.rsid.eq('rs1620977'))
        if a.empty or not valid.all() or not np.isfinite(a.raw_score).all() or not np.allclose(a.lnfc_A_vs_G,-a.raw_score):raise ValueError('Invalid AlphaGenome 2 score table or allele direction')
        t['ag2']=a
    return t
