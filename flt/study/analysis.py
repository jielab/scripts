"""NHB figure analyses. Source inputs are immutable. Output is aggregate-only."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import norm
from data.contrast_core import holm,check_matrix
import os
base=Path(os.environ['FLT_RENDER_INPUT'])
def X(i):return pd.read_csv(base/'xian'/f'X{i:02d}.csv')
def I(k):return pd.read_csv(base/'input'/(k+'.csv'))
def D(k):return pd.read_csv(base/'derived'/(k+'.csv'))
drinks=['coffee','tea']
prefs=['Unsweetened coffee','Sweetened coffee','Unsweetened tea','Sweetened tea']
pairs=[e+' × Unsweetened '+b for e in ('NonCogEA','CogEA','EA') for b in drinks]
def interaction():
    s=I('six_S').set_index('Unnamed: 0')
    assert list(s.index)==list(s.columns)==['G741','G740','G858','G857','Cog','NonCog']
    s=s.values; v=pd.read_csv(base/'input/six_V.csv',header=None).values
    check_matrix(s,6);check_matrix(v,21)
    def contrasts(s):
        r=s/np.sqrt(np.outer(s.diagonal(),s.diagonal()))
        g=r[:4,5]-r[:4,4]
        a,b=g[0]-g[1],g[2]-g[3]
        return np.r_[a,b,g[2]-g[0],b-a,g]
    out=contrasts(s)
    def diff(h):
        cols=[]
        for j in range(6):
            for i in range(j,6):
                h0=h*np.sqrt(s[i,i]*s[j,j]);z=np.zeros_like(s)
                z[i,j]=z[j,i]=h0
                cols.append((contrasts(s+z)-contrasts(s-z))/(2*h0))
        return np.asarray(cols).T
    g=diff(1.e-5)
    np.testing.assert_allclose(g,diff(5.e-6),rtol=1e-7,atol=1e-8)
    se=np.sqrt(np.diag(g@v@g.T))
    np.testing.assert_allclose(np.c_[out[4:],se[4:]],D('six_estimates')[['estimate','se']].iloc[:4],atol=1e-9)
    y=out[:4];se=se[:4];p=2*norm.sf(abs(y/se))
    return pd.DataFrame(dict(contrast=['coffee gap U minus gap S','tea gap U minus gap S','tea minus coffee gap U','tea minus coffee interaction'],estimate=y,se=se,lower=y-1.96*se,upper=y+1.96*se,p=p,holm4=holm(p),holm40=holm(np.r_[p,D('genetic_36').p])[:4]))
def additional(out):
    interaction().to_csv(out/'Preparation_interactions.csv',index=False)
    s=I('F2_S1_S2_screen');s.loc[s.food.eq('G853'),'food_label']='Sweet coffee house drinks';s.loc[s.food.eq('G745'),'food_label']='Corn flakes';assert len(s)==s.food.nunique()==182
    for k in ('rg','Cogldsc','NonCogldsc'):
        if not np.isfinite(s[k]).all():raise ValueError("Missing genetic correlations in "+k+" for "+str(s.loc[~np.isfinite(s[k]),"food"].tolist()))
        s[k+'_ascending']=s[k].rank(method='min',ascending=True)
    s.to_csv(out/'Ranks.csv',index=False)
    z=I('D06').groupby(['drink','preference'])[['drinkers','drinkers_with_documented_sugar']].sum().reset_index()
    n=z.drinkers;r=z.drinkers_with_documented_sugar/n;w=1.959963984540054
    half=w*np.sqrt(n*r*(1-r)+w*w/4)/(n+w*w);cen=(n*r+w*w/2)/(n+w*w)
    z.assign(fraction=r,lower=cen-half,upper=cen+half).to_csv(out/'WebQ.csv',index=False)
    L=X(18);stats=[];cross=[]
    for j,pair in enumerate(pairs):
        f=L.loc[L['Trait pair']==pair]
        assert not f['Locus ID'].duplicated().any()
        t=X(17).set_index('Trait pair').loc[pair]
        assert len(f)==t['Screened loci'] and sum(f['PLACO+ P']<5e-8)==t['Genome-wide loci']
        for thr in [5e-8,5e-8/6]:
            a=f[f['PLACO+ P']<thr]
            stats.append(dict(pair=pair,cutoff=thr,screened=len(f),loci=len(a),outside_extended_MHC=sum(a['Extended MHC']=='No')))
        if j>=4:continue
        name=('noncog' if j<2 else 'cog')+'__G'+('741' if j%2==0 else '858')
        hits=pd.read_csv(base/'tracks'/(name+'.csv.gz')).set_index('SNP')
        assert hits.index.is_unique
        np.testing.assert_allclose(hits.loc[f['Lead SNP'],'P_PLACO'],f['PLACO+ P'],rtol=2e-5,atol=0)
        np.testing.assert_array_equal(hits.loc[f['Lead SNP'],'POS'],f['GRCh38 (bp)'])
        if j%2==0:left=hits
        else:
            a=left.join(hits,how='inner',lsuffix='_coffee',rsuffix='_tea')
            assert (a.POS_coffee==a.POS_tea).all() and (a.CHR_coffee==a.CHR_tea).all()
            a=a[(a.P_PLACO_coffee<5e-8)&(a.P_PLACO_tea<5e-8)].copy()
            a['component']=pair.split()[0];cross.append(a.reset_index())
    pd.DataFrame(stats).to_csv(out/'Loci_sensitivity.csv',index=False)
    pd.concat(cross).to_csv(out/'Matched_significant_markers.csv',index=False)
    mr=X(3).copy()
    m=mr.Exposure.str.endswith('difference') | mr.Outcome.str.endswith('difference')
    mr.loc[m,'Beta']*=-1
    mr.loc[m,['Lower 95% CI','Upper 95% CI']]=-mr.loc[m,['Upper 95% CI','Lower 95% CI']].values
    for k in ['Exposure','Outcome']:mr[k]=mr[k].str.replace(' difference',' U minus S',regex=False)
    mr.to_csv(out/'MR_U_minus_S.csv',index=False)
    if (base/'input/MRlap.csv').is_file():
        lap=I('MRlap').copy()
        for side in ['exposure','outcome']:
            m=lap[side].isin(['G738','G855'])
            for p in ['corrected_effect','observed_effect']:
                if p not in lap:continue
                lap.loc[m,p]*=-1
                lo,hi=p+'_lower',p+'_upper'
                if lo in lap and hi in lap:lap.loc[m,[lo,hi]]=-lap.loc[m,[hi,lo]].values
            lap.loc[m,side]=lap.loc[m,side].map({'G738':'Coffee U minus S','G855':'Tea U minus S'})
        lap.to_csv(out/'MRlap_U_minus_S.csv',index=False)
    raw=X(24);a=raw.Trait.str.endswith('difference')
    raw.loc[a,'Beta']*=-1
    raw.loc[a,['Lower 95% CI','Upper 95% CI']]=-raw.loc[a,['Upper 95% CI','Lower 95% CI']].values
    raw.to_csv(out/'Alleles_U_minus_S.csv',index=False)
    # Archived conditional models use a different shared marker set from marginal LDSC.
    pc=X(15);m=pc.Preference.str.endswith('difference')
    pc.loc[m,'Correlation']*=-1
    pc.loc[m,['Lower 95% CI','Upper 95% CI']]=-pc.loc[m,['Upper 95% CI','Lower 95% CI']].values
    pc.to_csv(out/'Partial_U_minus_S.csv',index=False)
    # The two EA4 rows occur in both sources. Use Jielab effects; report BH for
    # Xian's direction-specific 18-test MR family separately from the screen FDR.
    study=I('D01').query("outcome=='edu'").set_index('food')
    select=study.loc[['G741','G858']].copy()
    for k,label in zip(select.index,[prefs[0],prefs[2]]):
        table=X(3)
        r=table[(table.Exposure=='EA')&(table.Outcome==label)].iloc[0]
        np.testing.assert_allclose(r.Beta,select.loc[k,'reverse_b'],atol=1e-8,rtol=1e-5)
        assert r.SNPs==select.loc[k,'reverse_nsnp']
        select.loc[k,'q_18']=r['BH-adjusted P']
    select['ea2_lower']=select.ea2_b-1.96*select.ea2_se
    select['ea2_upper']=select.ea2_b+1.96*select.ea2_se
    select.to_csv(out/'Schooling_instruments.csv')
    z=X(20);rows=[]
    for i in (0,2,4):
        a,b=[set(z[z['Trait pair']==p].Gene) for p in pairs[i:i+2]]
        for g in sorted(a&b):
            rows.append({'component':pairs[i].split()[0],'gene':g,'cytobands':','.join(sorted(set(z[z['Trait pair'].isin(pairs[i:i+2])&z.Gene.eq(g)].Cytoband)))})
    pd.DataFrame(rows,columns=['component','gene','cytobands']).to_csv(out/'Both_drinks_mapped.csv',index=False)
