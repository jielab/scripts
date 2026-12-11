"""Create figure data at the original observational, genetic and anatomical units."""
import pandas as pd
import numpy as np
from sources import FOODS,HERE

def subset(frame,suffix):
    return frame.loc[frame.source.str.endswith(suffix)].dropna(axis=1,how='all').copy()

def deepen(t,d):
    t['intake']=subset(d[8],'spearman_selected_actual_liking.csv')
    t['intake']['rho_unsweet']=-t['intake'].cor
    t['profiles']=subset(d[8],'lm_results.csv');t['profiles']['beta_unsweet']=-t['profiles'].beta
    c,n=[pd.read_csv(HERE.parent/'sweet/data'/f'{k}.csv') for k in ('cog','noncog')]
    cmp=c.merge(n,on=['trait1','method'],suffixes=('_c','_n'),validate='one_to_one')
    cmp=cmp.merge(t['screen'][['food','food_label','category']],left_on='trait1',right_on='food',validate='many_to_one')
    flip=np.where(cmp.trait1.isin(FOODS),-1,1)
    cmp['Cog']=flip*cmp.rg_c;cmp['NonCog']=flip*cmp.rg_n
    t['component_screen']=cmp
    mr=d[4].copy();mr['food']=mr.exposure.where(mr.outcome.eq('edu'),mr.outcome)
    mr['estimate']=-mr.b;t['methods']=mr
    t['diagnostics']=d[5].copy()
    t['ea2']=subset(d[15],'discovery-ivw.csv')
    t['scans']=subset(d[11],'_summary.tsv')
    t['leads']=subset(d[11],'leadSNPs.txt')
    t['mapped_loci']=subset(d[11],'GenomicRiskLoci.txt')
    t['all_regions']=subset(d[13],'/coloc-results.csv')
    t['regions_primary']=t['all_regions'].query('status=="ok" and p12==0.00001').copy()
    t['tissues']=subset(d[12],'MAGMA_GTEx54_all.csv')
    t['gene_evidence']=subset(d[12],'gene_evidence.tsv')
    r=t['mri'];key=['pair_food','field_id']
    if r.duplicated(key).any():raise ValueError('Repeated MRI food-field pair')
    merged=r[r.pair_food.eq(FOODS[0])][['field_id','family','label','benefit','FDR_exposure_all']].merge(
        r[r.pair_food.eq(FOODS[1])][['field_id','benefit','FDR_exposure_all']],on='field_id',suffixes=('_coffee','_tea'),validate='one_to_one')
    merged['both_q05']=(merged.FDR_exposure_all_coffee<.05)&(merged.FDR_exposure_all_tea<.05)
    merged['same_sign']=merged.benefit_coffee*merged.benefit_tea>0
    t['paired_mri']=merged

def read_scan(folder,food):
    """Display maxima in 250-kb windows; retain bin coverage. Do not substitute estimated p values."""
    scan=folder/f'{food}-edu_PLACOplus_all.tsv.gz'
    if not scan.is_file():return None
    fields=['CHR1','CHR2','POS1','POS2','P_PLACO']
    pieces=[]
    for chunk in pd.read_csv(scan,sep='\t',usecols=fields,chunksize=300000):
        chr_=pd.to_numeric(chunk.CHR1.fillna(chunk.CHR2),errors='coerce')
        pos=pd.to_numeric(chunk.POS1.fillna(chunk.POS2),errors='coerce')
        z=pd.DataFrame({'chr':chr_,'bin':(pos-1)//250000,'p':chunk.P_PLACO})
        z=z[z.chr.between(1,22)&z.bin.ge(0)&z.p.gt(0)&z.p.le(1)]
        pieces.append(z.groupby(['chr','bin']).p.agg(['min','size']).reset_index())
    if not pieces:return None
    b=pd.concat(pieces).groupby(['chr','bin']).agg(p=('min','min'),n=('size','sum')).reset_index()
    b['pos38']=b.bin*250000+125000;b['pair_food']=food
    return b

def local_tracks(t,root,brain=False):
    from concurrent.futures import ThreadPoolExecutor
    def folder(food):return (root/food if brain else root/'followup/edu'/food)/'03placo'
    if not brain:
        with ThreadPoolExecutor(max_workers=2) as pool:bins=list(pool.map(lambda f:read_scan(folder(f),f),FOODS))
        if all(z is not None for z in bins):t['genome_bins']=pd.concat(bins,ignore_index=True)
    pieces=[]
    for food in FOODS:
        f=folder(food)/'regional-tracks.csv'
        if not f.is_file():continue
        z=pd.read_csv(f);windows=t['coloc'][t['coloc'].pair_food.eq(food)]
        w=windows.iloc[0];z=z[z.POS.between(w.start,w.end)&z.P.between(0,1)].copy()
        # POS lacks chromosome in this file. Verify the window selected by the original exporter.
        if brain:
            regional_file=folder(food)/'coloc-results.csv'
            if not regional_file.is_file():continue
            reg=pd.read_csv(regional_file)
        else:reg=t['regions_primary'].query('pair_food==@food')
        reg=reg[reg.status.eq('ok')&reg.p12.eq(1e-5)].sort_values(['PP_H4','chr','start'],ascending=[False,True,True])
        if reg.empty or reg.iloc[0].chr!=1 or (reg.iloc[0].start,reg.iloc[0].end)!=(w.start,w.end):continue
        z=z[z.track.isin([food,'edu','eQTLGen NEGR1','Whole_Blood NEGR1','BrainMeta_Cortex NEGR1'])].copy()
        z['track']=z.track.replace({food:'Drink', 'edu':'Education'});z['pair_food']=food;pieces.append(z)
    if pieces and all(not z.empty for z in pieces):
        merged=pd.concat(pieces,ignore_index=True)
        if 'regional_tracks' in t:
            merged=pd.concat([t['regional_tracks'],merged],ignore_index=True).drop_duplicates(['pair_food','track','SNP'],keep='last')
        t['regional_tracks']=merged
