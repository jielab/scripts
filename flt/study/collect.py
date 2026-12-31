"""Adapters from the current main/ outputs. No estimates or images are shipped here."""
from pathlib import Path
import sys,os,json,shutil,subprocess,zipfile
import pandas as pd,numpy as np
from scipy.stats import hypergeom,false_discovery_control
from compute import foods,targets
from data.contrast_core import holm

def bh(d):
    v=d.fillna(1).to_numpy(float)
    return pd.Series(false_discovery_control(v),index=d.index).where(d.notna())
def archive(root,base,focus):
    x=base/'input'
    with zipfile.ZipFile(root/'paper/main/Source_Data.zip') as z:
        for name in z.namelist():
            p=Path(name)
            if p.is_absolute() or '..' in p.parts:raise ValueError(name)
            if name.startswith('Covariance/') and p.name in ('S.csv','V.csv'):z.extract(name,x)
            elif len(p.parts)==1 and name.startswith('D') and name.endswith('.csv'):
                (x/(name.split('_')[0]+'.csv')).write_bytes(z.read(name))
    for k in 'behaviour fields leads odor_genotypes rating_rg six_S six_V six_panel six_tests variant_qc variants GWAS_anchor_and_lead'.split():
        shutil.copyfile(focus/(k+'.csv'),x/(k+'.csv'))
    for n in ('behaviour_degree.csv','variants_degree.csv'):
        if (focus/n).is_file():shutil.copyfile(focus/n,x/n)
    z=pd.read_csv(x/'D06.csv').groupby(['drink','preference'])[['drinkers','drinkers_with_documented_sugar']].sum().reset_index()
    z['pct']=100*z.drinkers_with_documented_sugar/z.drinkers
    z.to_csv(x/'F3_recall_counts.csv',index=False)
    screen=pd.read_csv(x/'D01.csv').query("outcome=='edu'").set_index('food')[['food_label','rg','rg_se','rg_q']]
    for k in ['Cog','NonCog']:
        df=pd.read_csv(root/'main/sweet/edu/genetics/components'/(k+'-pairs.csv'))
        df=df[df.status=='ok'].copy()
        df.loc[df.trait1.isin(['G738','G855']),'rg']*=-1
        for m in ['hdl','ldsc']:
            b=df[df.method==m].set_index('trait1')
            screen[k+m]=b.rg
            screen[k+m+'_se']=b.rg_se
    screen.sort_values('rg').to_csv(x/'F2_S1_S2_screen.csv')

def mr(root,base):
    d=root/'mr'
    table=lambda n:pd.read_csv(d/('uvmr_'+n+'.csv'))
    x=table('results')
    m=x[x.primary.astype(str).str.lower().isin(['true','1'])].copy()
    z=table('snp_counts')[['pair_id','exposure','outcome','direction','status','message']]
    z=z.merge(m[['pair_id','nsnp','method','b','se','pval']],on='pair_id',how='left',validate='one_to_one')
    if len(z)!=36 or set(z.direction.value_counts())!={18}:raise ValueError('Planned 18 MR tests per direction')
    bad=z.b.isna() & ~z.message.fillna('').str.contains('No significant|No clumped|No exposure instruments|No SNPs remain|No exposure instruments matched')
    if bad.any():raise ValueError('Check MR failures: '+z[bad].to_string(index=False))
    z['q']=z.groupby('direction').pval.transform(bh)
    lab={**foods,**targets}
    q=table('sensitivity_table').set_index('pair_id').reindex(z.pair_id).reset_index()
    t=pd.DataFrame({'Exposure':z.exposure.map(lab),'Outcome':z.outcome.map(lab),'Method or status':z.method.fillna(z.message),
                    'SNPs':z.nsnp.fillna(0).astype(int),'Beta':z.b,'Lower 95% CI':z.b-1.96*z.se,'Upper 95% CI':z.b+1.96*z.se,
                    'P':z.pval,'BH-adjusted P':z.q,'Heterogeneity P':q.ivw_Q_pval,'Egger intercept P':q.egger_pval})
    if t[['Exposure','Outcome']].isna().any().any():raise ValueError('Check MR labels')
    t.to_csv(base/'xian/X03.csv',index=False)
    lap=pd.concat([pd.read_csv(p) for p in sorted(root.glob('*/overlap/overlap-mrlap.csv'))],ignore_index=True)
    if len(lap)!=36 or lap.duplicated(['exposure','outcome']).any():raise ValueError('MRlap grid')
    lap['corrected_q18']=lap.groupby('direction').corrected_effect_p.transform(bh)
    lap['difference_q18']=lap.groupby('direction').p_difference.transform(bh)
    lap.to_csv(base/'input/MRlap.csv',index=False)
    for k in ('results','snp_counts','sensitivity_table','heterogeneity','steiger','leave_one_out','egger'):
        shutil.copyfile(d/('uvmr_'+k+'.csv'),base/'input'/('MR_'+k+'.csv'))

def magma_file(path):
    df=pd.read_csv(path,sep=r'\s+',comment='#')
    df.columns=df.columns.str.upper()
    return df
def longterm(t):
    return t.replace('GOBP_','').replace('GOCC_','').replace('GOMF_','').replace('_',' ').capitalize()

def loci(root,base,env):
    meta=json.loads((root/'run.json').read_text())
    dest=base/'xian'
    for n in ('X15','X24'):shutil.copyfile(root/(n+'.csv'),dest/(n+'.csv'))
    for n in ('conditional_S','conditional_V','conditional_trait_manifest'):shutil.copyfile(root/(n+'.csv'),base/'input'/(n+'.csv'))
    q17=[];q18=[];q19=[];q20=[];q21=[];q22=[];q25=[];q26=[];q27=[]
    ref=Path(env['FLT_REFERENCE_CACHE'])
    universe=set(pd.read_csv(ref/'genes.tsv',sep='\t').GENE)
    for y in ['eduNcog','eduYcog','edu']:
        for food in ['G741','G858']:
            key=y+'__'+food;p=root/key;d=p/'native'
            pair=targets[y]+' × '+foods[food]
            read=lambda n:pd.read_csv(d/n,sep='\t')
            hits=pd.read_csv(p/'03placo'/(food+'-'+y+'_PLACOplus_hits.tsv'),sep='\t').set_index('SNP')
            leads=read('leadSNPs.txt')
            loci=read('GenomicRiskLoci.txt').set_index('GenomicLocus')
            genes=read('genes.txt')
            ma=read('magma.genes.out')
            mgenes=set(ma.loc[bh(ma.P)<.05,'GENE'])
            mapped=set(genes.ensg)
            n=0
            for i,r in loci.iterrows():
                h=hits.loc[r.rsID];sig=h.P_PLACO<5e-8
                n+=int(sig)
                mhc=h.CHR1==6 and 25000000<=r.pos<=34000000
                q18.append([pair,i,r.rsID,h.CHR1,int(h.POS1),h.EA,h.NEA,h.P_PLACO,'Yes' if sig else 'No','Yes' if mhc else 'No'])
            q17.append([pair,len(read('IndSigSNPs.txt')),len(leads),len(loci),n,len(mapped),sum(genes.posMapSNPs>0),sum(genes.eqtlMapSNPs>0),len(mgenes)])
            c=pd.read_csv(p/'03phewas/trait_class_locus_counts.tsv',sep='\t')
            for _,r in c[c.analysis_scope=='phenotype'].iterrows():q19.append([pair,r.trait_class,r.n_loci,r.n_records,r.n_traits,r.n_leads])
            links=read('mapping-links.tsv.gz')[['ensg','GenomicLocus']].drop_duplicates()
            symbols=dict(zip(genes.ensg,genes.symbol))
            for r in links.itertuples():
                top=loci.loc[r.GenomicLocus];h=hits.loc[top.rsID]
                if h.P_PLACO>=5e-8:continue
                q20.append([pair,f'{int(h.CHR1)}:{h.POS1/1e6:.1f} Mb',top.rsID,int(h.POS1),h.P_PLACO,symbols[r.ensg],r.ensg,'Yes'])
            # Apply BH to all probe tests within trait and tissue, never just selected probes.
            lookup={}
            if meta['smr'][key] not in ['frequency_qc_failed','unavailable']:
                probe=pd.read_csv(p/'04smr/probe-tests.tsv',sep='\t')
                probe['q']=probe.groupby(['Tissue','Trait']).p_SMR.transform(bh)
                a=probe.set_index(['Tissue','Trait','probeID']).q
                m=pd.read_csv(p/'04smr/matched.tsv',sep='\t')
                for r in m.itertuples():
                    fam='Brain' if r.Tissue=='BrainMeta_Cortex' else 'Blood'
                    val=max(a.loc[(r.Tissue,t,r.probeID)] for t in (food,y))
                    lookup[(r.Gene_id,fam)]=min(lookup.get((r.Gene_id,fam),1.),val)
                    q22.append([pair,r.Tissue,r.Gene_id,r.Gene,r.probeID,val,r.both_bonferroni_pass])
            genes=genes.set_index('ensg')
            ids=mapped|mgenes|set(k[0] for k in lookup)
            names=dict(zip(ma.GENE,ma.SYMBOL))
            for g in sorted(ids):
                row=genes.loc[g] if g in mapped else None
                yn=lambda v:'Yes' if v else 'No'
                q21.append([pair,symbols.get(g,names.get(g,g)),g,yn(row is not None and row.posMapSNPs>0),yn(row is not None and row.eqtlMapSNPs>0),yn(g in mgenes),lookup.get((g,'Blood')),lookup.get((g,'Brain'))])
            # Local MAGMA gene sets and over-representation in mapped protein-coding genes.
            sets=magma_file(d/'magma.gsa.out')
            for _,r in sets.iterrows():q25.append([pair,r.VARIABLE,r.P,min(1,r.P*len(sets)),min(1,r.P*len(sets)*6),len(sets)])
            rows=[]
            for line in (d/'magma/sets.txt').read_text().splitlines():
                term,*ids=line.split();gs=universe&set(ids);h=len(gs&mapped)
                if gs:rows.append([pair,term,h,hypergeom.sf(h-1,len(universe),len(gs),len(mapped&universe))])
            q26.extend(rows)
            for suffix,group in [('ts_general','General tissues'),('ts','Specific brain tissues')]:
                tests=magma_file(d/('magma_exp_gtex_v8_'+suffix+'_avg_log2TPM.gsa.out'))
                tests=tests[~tests.VARIABLE.str.lower().eq('average')]
                if suffix=='ts':tests=tests[tests.VARIABLE.str.contains('Brain',case=False)]
                if tests.empty:raise ValueError('Missing MAGMA tissue panel '+suffix)
                for _,r in tests.iterrows():
                    q27.append([pair,group,r.VARIABLE.replace('Brain_','').replace('_',' ').strip(),r.BETA,r.SE,r.P,min(1,len(tests)*r.P),min(1,len(tests)*r.P*6)])
    def write(i,rows,cols):
        frame=pd.DataFrame(rows,columns=('Trait pair|'+cols).split('|'))
        frame.to_csv(dest/f'X{i}.csv',index=False)
        return frame
    write(17,q17,'Independent SNPs|Lead SNPs|Screened loci|Genome-wide loci|Mapped genes|Positional genes|eQTL genes|MAGMA hits')
    write(18,q18,'Locus ID|Lead SNP|Chromosome|GRCh38 (bp)|Effect allele|Other allele|PLACO+ P|Genome-wide|Extended MHC')
    write(19,q19,'Phenotype category|Distinct loci|Records|Traits|Lead SNPs')
    write(20,q20,'Cytoband|Lead SNP|Position (bp)|PLACO+ P|Gene|Ensembl gene ID|In diagram')
    write(21,q21,'Gene|Ensembl gene ID|Positional mapping|eQTL mapping|MAGMA hit|Blood SMR q|Brain SMR q')
    write(22,q22,'Tissue|Ensembl|Gene|Probe|Max trait BH q|Both Bonferroni')
    z=write(25,q25,'Gene set|P|Bonferroni P per pair|Bonferroni P across pairs|Tests')
    t=write(26,q26,'Pathway|Hit genes|P')
    t['BH q']=t.groupby('Trait pair').P.transform(bh)
    for frame,k,i in [(z,'Gene set',25),(t,'Pathway',26)]:
        frame.to_csv(base/'input'/f'Full_{i}.csv.gz',index=False)
        keep=frame[~frame['Trait pair'].str.startswith('EA ')].groupby(k).P.min().nsmallest(11).index
        frame=frame[frame[k].isin(keep)].copy()
        frame[k]=frame[k].map(longterm)
        frame.to_csv(dest/f'X{i}.csv',index=False)
    write(27,q27,'Tissue group|Tissue|Beta|SE|P|Bonferroni P per pair|Bonferroni P across pairs')

def region(root,base,env,work):
    # Link GRCh38 variants by rsID. Only LD, never coordinates, comes from the EUR panel.
    def read(f):
        return pd.read_csv(root/('eduNcog__'+f)/'03placo'/(f+'-eduNcog_PLACOplus_5q.tsv'),sep='\t')
    x=read('G741').merge(read('G858'),on=['SNP','POS'],suffixes=('_c','_t'),validate='one_to_one')
    if not np.allclose(x.P2_c,x.P2_t,atol=0,rtol=1e-8):raise ValueError('NonCog mismatch')
    x.SNP.to_csv(work/'markers',index=False,header=False)
    command=[env['FLT_PLINK'],'--bfile',env['FLT_MR_LD_PREFIX'],'--extract',str(work/'markers'),'--r2','--ld-snp','rs6452792',
        '--ld-window-kb','2000','--ld-window','100000','--ld-window-r2','0','--out',str(work/'ld')]
    subprocess.run(command,cwd=work,check=True)
    a=pd.read_csv(work/'ld.ld',sep=r'\s+')
    ld=dict(zip(a.SNP_B,a.R2));ld['rs6452792']=1.
    z=pd.DataFrame({'SNP':x.SNP,'POS38':x.POS,'Effect allele':x.EA_c,'Other allele':x.NEA_c,'LD r²':x.SNP.map(ld),
                    'NonCogEA P':x.P2_c,'Coffee P':x.P1_c,'Tea P':x.P1_t,'PLACO+ coffee P':x.P_PLACO_c,'PLACO+ tea P':x.P_PLACO_t,'POS':x.POS}).dropna()
    if len(z)<100 or not {'rs6452792','rs10061788','rs72771860'}<=set(z.SNP):raise ValueError('Check chromosome 5, allele QC and EUR LD markers')
    z.to_csv(base/'xian/X23.csv',index=False)

def tracks(root,base):
    # Thin observed P > 1e-5 inside chromosome x 500 kb x 0.1 score bins.
    # All P <= 1e-5 markers remain individual points.
    spans=np.zeros(22);allsets={}
    folder=base/'tracks'
    for y,tag in [('eduNcog','noncog'),('eduYcog','cog'),('edu','edu')]:
        for food in ['G741','G858']:
            path=root/(y+'__'+food)/'03placo'
            file=lambda suf:path/(food+'-'+y+'_PLACOplus_'+suf)
            key=tag+'__'+food
            high=[];low=[];n=0
            ct=int(pd.read_csv(file('summary.tsv'),sep='\t').n_tested.item())
            for z in pd.read_csv(file('all.tsv.gz'),sep='\t',usecols=['SNP','CHR1','POS1','P_PLACO'],chunksize=400000):
                z=z.rename(columns={'CHR1':'CHR','POS1':'POS'});n+=len(z)
                if not (z.CHR.isin(range(1,23))&z.POS.gt(0)&z.P_PLACO.between(0,1)&z.P_PLACO.gt(0)).all():raise ValueError('Invalid scan '+key)
                spans=np.maximum(spans,z.groupby('CHR').POS.max().reindex(range(1,23),fill_value=0))
                high.append(z[z.P_PLACO<=1e-5])
                if tag=='edu':continue
                a=z.loc[z.P_PLACO>1e-5,['CHR','POS','P_PLACO']].copy()
                a['cell']=a.CHR*10**6+(a.POS//500000)*100+np.floor(-10*np.log10(a.P_PLACO))
                low.append(a.drop_duplicates('cell'))
            if n!=ct:raise ValueError('Truncated scan '+key)
            pd.concat(high).to_csv(folder/(key+'.csv.gz'),index=False)
            shutil.copyfile(file('summary.tsv'),folder/(key+'_summary.tsv'))
            if low:pd.concat(low).drop_duplicates('cell').drop(columns='cell').to_csv(folder/(key+'_thin.csv.gz'),index=False)
    if min(spans)<=0:raise ValueError('Incomplete autosomal coverage')
    offset=np.r_[0,np.cumsum(spans+5000000)[:-1]];length=sum(spans+5000000)
    pd.DataFrame({'chr':range(1,23),'mid':(offset+.5*spans)/length,'start':offset/length,'per_Mb':1e6/length}).to_csv(folder/'layout.csv',index=False)
