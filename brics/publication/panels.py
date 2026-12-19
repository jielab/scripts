from pathlib import Path
from functools import lru_cache
import argparse, json, string
import pandas as pd, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
from matplotlib.patches import Patch

from graphic import abstract,report,read
parser=argparse.ArgumentParser(description='Draw BRICS manuscript figures from analysis/brics/paper trait workbooks.')
parser.add_argument('--paper',type=Path,required=True,help='Directory containing height/, ldl/ and t2dm/ workbooks.')
parser.add_argument('--out',type=Path,required=True,help='Output directory for PNG, vector PDF, captions and CSV source data.')
parser.add_argument('--draft',action='store_true',help='Permit explicitly marked missing follow-up results in the historical snapshot')
args=parser.parse_args()
root=args.paper.parent
out=args.out; out.mkdir(exist_ok=True,parents=True)
src=out/'source_data'; src.mkdir(exist_ok=True)
traits=['height','ldl','t2dm']
names=['Height','LDL cholesterol','Type 2 diabetes']
tc=['#28638B','#98541F','#167A6B']
navy='#25445B'; teal='#13816C'; copper='#AA5C27'; subdued='#7891A5'
mc={'block.stack':teal,'disco':copper,'csx.population':'#38597C'}
refs={'csx.population':'PRS-CSx','disco':'DiscoDivas'}
tname=dict(zip(traits,names))
@lru_cache(None)
def rd(t,i,s):
    return read(root,t,i,s)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.labelsize':8,'axes.titlesize':9,'axes.labelcolor':'#28363E','axes.edgecolor':'#A8B4B9','axes.linewidth':.65,'xtick.labelsize':7,'ytick.labelsize':7,'xtick.color':'#364851','ytick.color':'#364851','xtick.major.size':3,'ytick.major.size':3,'xtick.major.width':.6,'ytick.major.width':.6,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','pdf.fonttype':42,'axes.unicode_minus':True,'legend.fontsize':7})
def clean(ax,grid='x'):
    ax.grid(True,axis=grid,color='#E4E8EA',linewidth=.55)
    ax.set_axisbelow(True)
def points(ax,x,y,lo,hi,c=teal,marker='o'):
    if np.isfinite(lo) and np.isfinite(hi):ax.plot([lo,hi],[y,y],color=c,linewidth=1.45,solid_capstyle='round',zorder=3)
    ax.plot(x,y,marker=marker,ms=4,linestyle='none',color=c,zorder=4)
def header(fig,ax,letter,title):
    ax.set_title(title,fontweight='bold',loc='left',pad=9)
    box=ax.get_position()
    fig.text(box.x0-.032,box.y1+.019,letter,weight='bold',size=11)
def finish(f,id):
    f.savefig(out/(id+'.pdf'),facecolor='white',bbox_inches='tight',pad_inches=.12)
    f.savefig(out/(id+'.png'),dpi=360,facecolor='white',bbox_inches='tight',pad_inches=.12)
    plt.close(f)
def source(id,records):
    d=records if isinstance(records,pd.DataFrame) else pd.DataFrame(records)
    d.to_csv(src/(id+'.csv'),index=False)
def leg(f,labels,colors):
    f.legend([Line2D([],[],ls='none',marker='o',color=c,markersize=5) for c in colors],labels,loc='upper center',frameon=False,bbox_to_anchor=(.53,1.015),ncol=len(labels))
caps={}
B=int(rd('height',2,'contrasts').valid_draws.max())
def caption(id,title,body):caps[id]={'title':title,'legend':body.replace('{B}',str(B))}
# Regional score variance
f,ax=plt.subplots(2,3,figsize=(7.25,3.95),gridspec_kw={'height_ratios':[1,1.04]})
f.subplots_adjust(left=.1,right=.986,top=.90,bottom=.14,wspace=.35,hspace=.65)
R=[]
for j,t in enumerate(traits):
    d=rd(t,1,'ranked_blocks').sort_values('rank').copy()
    d['rank']=d['rank'].astype('int64');d['share_pct']=100*d.variance_share
    R.append(d[['trait','rank','block_id','chrom38','start38','end38','share_pct','cumulative_share','n_train']])
    chroms=d.groupby('chrom38').end38.max().sort_index()
    offsets=chroms.cumsum().shift(fill_value=0);means=offsets+chroms/2
    a=ax[0,j];g=d.chrom38
    a.scatter((d.start38+g.map(offsets))/1e9,d.share_pct,s=2,color=[tc[j] if v%2 else '#8C9DA5' for v in g],linewidth=0,alpha=.88)
    a.set_yscale('symlog',linthresh=.04,linscale=.9)
    a.set_yticks([0,.1,1,10]);a.set_yticklabels(['0','0.1','1','10']);a.set_ylim(-.01,60)
    chr_ticks=[1,6,11,16,22]
    a.set_xticks(means[chr_ticks]/1e9,chr_ticks);a.set_xlabel('Chromosome');clean(a,'y')
    if j==0:a.set_ylabel('Block variance share (%)')
    header(f,a,string.ascii_lowercase[j],names[j])
    a=ax[1,j];a.plot(d['rank'],100*d.cumulative_share,color=tc[j],linewidth=1.8)
    h=d.iloc[9];a.scatter(10,100*h.cumulative_share,c=tc[j],s=15)
    a.annotate(f'Top 10   {100*h.cumulative_share:.1f}%',(10,100*h.cumulative_share),xytext=(4,7),textcoords='offset points',size=7,color=tc[j],fontweight='bold')
    a.set_xscale('log');a.set_xticks([1,10,100,1000],['1','10','100','1,000']);a.set_xlim(.8,2356);a.set_ylim(0,102);a.set_yticks([0,25,50,75,100]);a.set_xlabel('Number of ranked blocks');clean(a,'y')
    if j==0:a.set_ylabel('Cumulative share (%)')
    header(f,a,string.ascii_lowercase[j+3],'')
finish(f,'Figure1');source('Figure1',pd.concat(R));caption('Figure1','Concentration of regional polygenic score variance across 2,356 autosomal blocks.','a–c, Each point shows the TRAIN variance of a regional score derived from the single European-discovery PRS-CS weights as a percentage of the sum of all regional score variances. Alternating colours distinguish chromosomes. The ordinate is linear around zero and logarithmic above 0.04%. d–f, Blocks ranked by decreasing variance share for the same traits. Points identify the cumulative share of the first ten blocks. These shares describe the score distribution and do not estimate proportions of phenotype variance explained.')
# Benchmark relative comparisons, 3 facets, horizontal dots + numeric labels
f,ax=plt.subplots(1,3,figsize=(7.35,2.62));f.subplots_adjust(left=.185,right=.986,top=.80,bottom=.245,wspace=.28)
R=[];rs=[(2,'single.regional','single.global'),(3,'universal.auto','universal.global.auto'),(3,'block.stack','csx.population'),(3,'block.stack','disco')]
for j,(a,t) in enumerate(zip(ax,traits)):
    metric='AUROC' if t=='t2dm' else 'predictive_R2'
    for k,(fi,m,r) in enumerate(rs):
        d=rd(t,fi,'matched_META_contrasts' if m=='universal.auto' else 'contrasts');v=d[(d.metric==metric)&(d.method==m)&(d.reference==r)&(d.ancestry=='ALL')].iloc[0]
        R.append(v);color=teal if m=='block.stack' else navy
        points(a,v.difference,3-k,v.ci_low,v.ci_high,color)
        a.annotate(f'{v.difference:.4f}',(v.difference,3-k),xytext=(0,7),textcoords='offset points',ha='center',fontsize=7,color=color)
    labels=['BRICS − global (EUR)','BRICS − global (META)','Block stack − PRS-CSx','Block stack − DiscoDivas']
    a.set_yticks(range(4),labels[::-1] if j==0 else ['']*4);a.set_ylim(-.4,3.65);a.set_xlim(-.0005,[.018,.058,.0115][j]);a.tick_params(axis='y',length=0);clean(a);a.axhline(1.5,ls=':',color='#B6BFC5',lw=.7);a.axvline(0,color='#70818A',lw=.7);a.xaxis.set_major_locator(MaxNLocator(4))
    a.set_xlabel('Δ AUROC' if t=='t2dm' else 'Δ predictive R²')
    header(f,a,string.ascii_lowercase[j],names[j])
source('Figure2',pd.DataFrame(R));finish(f,'Figure2')
caption('Figure2','Paired performance differences on the full test roster.','a–c, Points show differences in predictive R² for height and LDL cholesterol and in AUROC for type 2 diabetes. Higher values favour the first method. The two upper rows compare regional versus global fitting using the same weight source within each row, either independent European-discovery PRS-CS weights (EUR) or the matched csx.auto META weights. The two lower rows compare the multichannel block stack with the project implementations of PRS-CSx and DiscoDivas. Horizontal lines show the reported 95% family-bootstrap intervals ({B} resamples). All estimates use the previously inspected TEST partition.')
# Stratified paired CIs
f,ax=plt.subplots(1,3,figsize=(7.35,3.0));f.subplots_adjust(left=.10,right=.985,top=.78,bottom=.19,wspace=.35)
R=[]
for j,(a,t) in enumerate(zip(ax,traits)):
    metric='AUROC' if t=='t2dm' else 'predictive_R2'
    d=rd(t,3,'contrasts');d=d.query('ancestry!="ALL" and metric==@metric');R.append(d)
    for k,g in enumerate(['EUR','AFR','SAS','EAS','OTH']):
        for idx,r in enumerate(refs):
            v=d[(d.ancestry==g)&(d.reference==r)].iloc[0];y=4-k+.12*(1-2*idx)
            if pd.isna(v.ci_low):continue
            points(a,v.difference,y,v.ci_low,v.ci_high,mc[r],['o','D'][idx])
    if t=='t2dm' and d.query("ancestry=='OTH'").ci_low.isna().all():a.text(.005,0,'CI unavailable',ha='left',va='center',fontsize=6.5,color='#687982')
    a.set_yticks(range(5),['OTH','EAS','SAS','AFR','EUR']);a.set_ylim(-.45,4.5);a.axvline(0,color='#566973',ls='--',lw=.8);a.xaxis.set_major_locator(MaxNLocator(5));a.tick_params(axis='y',length=0);clean(a)
    a.set_xlabel('Δ AUROC' if t=='t2dm' else 'Δ predictive R²')
    header(f,a,string.ascii_lowercase[j],names[j])
f.legend([Line2D([],[],ls='',marker=s,color=mc[r],ms=5) for r,s in zip(refs,['o','D'])],['Block stack − '+x for x in refs.values()],loc='upper center',bbox_to_anchor=(.53,1.035),ncol=2,frameon=False)
source('FigureS6',pd.concat(R));finish(f,'FigureS6')
caption('FigureS6','Block-stack performance relative to multichannel comparators by projected genetic ancestry.','a–c, Points and horizontal lines show paired differences and 95% family-bootstrap intervals ({B} resamples) for block stack minus each comparator. Test participants are grouped by their 1000 Genomes PCA assignment. EUR, European; AFR, African; SAS, South Asian; EAS, East Asian; OTH, other assignment. Strata lacking reportable intervals are omitted. Each panel has its own scale.')
# Refit and forecast tests
f,ax=plt.subplots(1,3,figsize=(7.4,2.5));f.subplots_adjust(left=.145,right=.98,top=.79,bottom=.24,wspace=.32)
titles=['Trimming vs random removal','Matched blend vs regional','Risk + count vs risk only']
R=[]
for j,a in enumerate(ax):
    for k,t in enumerate(traits):
        d=rd(t,5,'policies').query('ancestry=="ALL" and policy=="all"');fore=rd(t,'s3','forecast').query('ancestry=="ALL"').iloc[0]
        if j==0:v=d.query('method=="abm.trim"').iloc[0];prefix='trim_minus_random_loss';base=d.query('method=="abm.random"').iloc[0].primary_loss
        if j==1:v=d.query('method=="abm.match"').iloc[0];prefix='method_minus_reference_loss';base=d.query('method=="single.regional"').iloc[0].primary_loss
        if j==2:v=fore;prefix='added_count_forecast_mse';base=v.risk_only_forecast_mse
        x,lo,hi=[100*v[prefix+ix]/base for ix in ['','_low','_high']]
        points(a,x,2-k,lo,hi,tc[k]);R.append(dict(trait=t,comparison=titles[j],raw_estimate=v[prefix],raw_low=v[prefix+'_low'],raw_high=v[prefix+'_high'],denominator=base,scaled_estimate=x,scaled_low=lo,scaled_high=hi))
    a.set_yticks(range(3),names[::-1] if j==0 else ['']*3);a.set_ylim(-.42,2.42);a.axvline(0,color='#51636B',ls='--',lw=.8);clean(a);a.xaxis.set_major_locator(MaxNLocator(4));a.tick_params(axis='y',length=0);a.set_xlabel('Difference in loss (%)' if j!=2 else 'Difference in forecast MSE (%)')
    header(f,a,string.ascii_lowercase[j],['Trimmed refit','Matched blend','Count in error forecast'][j])
source('FigureS7',R);finish(f,'FigureS7')
caption('FigureS7','Tests of neighbourhood trimming, matched prediction and individual loss forecasting.','a, Difference in full-test prediction loss between a model refitted after support-based trimming and a control refitted after random removal matched on role and ancestry. b, Difference between the calibrated matched-residual blend and its single-source regional anchor. c, Difference in mean squared error (MSE) for forecasting individual loss when neighbour count is added to the risk-only forecast. Negative values favour the first method in each panel. Points and the reported 95% family-bootstrap intervals are divided by the observed full-roster reference loss (a,b) or reference forecast MSE (c) and expressed as a percentage. The weight on matched predictions was estimated in calibration participants.')
# Calibration
f,ax=plt.subplots(1,3,figsize=(7.2,2.9));f.subplots_adjust(left=.09,right=.985,top=.74,bottom=.21,wspace=.43);R=[]
for j,(a,t) in enumerate(zip(ax,traits)):
    d=rd(t,'s1','curves');d=d[(d.ancestry=='ALL')&(d.curve=='calibration')&d.method.isin(mc)].copy();R.append(d)
    low=d[['x','y']].min().min();high=d[['x','y']].max().max()
    a.plot([low,high],[low,high],ls='--',lw=.8,color='#7C858A')
    for m,sym in zip(['csx.population','disco','block.stack'],['o','s','^']):
        v=d[d.method==m].sort_values('x');a.plot(v.x,v.y,color=mc[m],marker=sym,ms=2.6,lw=1,alpha=.92)
    clean(a,'y');a.set_xlabel('Mean predicted value' if t!='t2dm' else 'Mean predicted probability');a.xaxis.set_major_locator(MaxNLocator(4));a.yaxis.set_major_locator(MaxNLocator(4));a.set_ylabel('Observed mean' if t!='t2dm' else 'Event fraction')
    header(f,a,string.ascii_lowercase[j],names[j])
leg(f,['PRS-CSx','DiscoDivas','Block stack'],[mc[i] for i in ['csx.population','disco','block.stack']]);finish(f,'FigureS1');source('FigureS1',pd.concat(R))
caption('FigureS1','Observed and predicted values by test score bin.','Panels a–c show the mean observed outcome against the mean prediction on the full test roster. Bin boundaries were obtained in the calibration partition. The dashed diagonal denotes equality. Individual bins, their sample sizes and the original axis coordinates are retained in the figure source data.')
# Source concentration
f,ax=plt.subplots(1,2,figsize=(6.7,2.55));f.subplots_adjust(left=.18,right=.985,top=.75,bottom=.22,wspace=.32);R=[]
for j,a in enumerate(ax):
    for k,t in enumerate(traits):
        d=rd(t,1,'concentration').copy();d['trait']=t
        if j==0:R.append(d)
        vals=[d.loc[d.source==m,['top1','top10'][j]].iloc[0]*100 for m in ['cs.EUR','csx.auto']]
        a.plot(vals,[2-k,2-k],color='#A1B0B7',lw=1)
        for v,c,m,shift in zip(vals,[navy,teal],['o','D'],[-.05,.05]):
            a.plot(v,2-k+shift,m,color=c,ms=4.6)
    a.set_yticks(range(3),names[::-1] if j==0 else ['']*3);a.set_xlabel('Share of summed variance (%)');a.set_xlim(0,[40,80][j]);a.set_ylim(-.42,2.42);clean(a);a.tick_params(axis='y',length=0)
    header(f,a,string.ascii_lowercase[j],['Largest block','Ten largest blocks'][j])
f.legend([Line2D([],[],marker=m,color=c,ls='') for m,c in [('o',navy),('D',teal)]],['Single source (cs.EUR)','Comparison source (csx.auto)'],loc='upper center',bbox_to_anchor=(.5,1.01),ncol=2,frameon=False)
finish(f,'FigureS2');source('FigureS2',pd.concat(R));caption('FigureS2','Sensitivity of regional concentration to the SNP-weight source.','a,b, Fraction of summed TRAIN regional score variances in the leading block or the leading ten blocks using the score sources labelled cs.EUR and csx.auto in the atlas. Ranks are determined separately for each trait and weight source.')
# Coverage per projected stratum
f,ax=plt.subplots(1,2,figsize=(7.15,3.1));f.subplots_adjust(left=.09,right=.99,top=.75,bottom=.21,wspace=.31);R=[]
for j,a in enumerate(ax):
    for k,t in enumerate(traits):
        v=rd(t,4,'coverage').query('role=="test"').copy();v['trait']=t;v['excluded_pct']=100*(1-v.kept/v.n)
        if j==0:R.append(v)
        for ix,g in enumerate(['EUR','AFR','SAS','EAS','OTH']):
            row=v[v.ancestry==g].iloc[0];a.plot(row[['median_count','excluded_pct'][j]],4-ix+(.17*(1-k)),marker=['o','D','^'][k],ls='',color=tc[k],ms=4)
    a.set_yticks(range(5),['OTH','EAS','SAS','AFR','EUR']);a.set_ylim(-.45,4.5);a.set_xlabel(['Median number of matching donors','Below fitted support cutoff (%)'][j]);a.tick_params(axis='y',length=0);clean(a);a.xaxis.set_major_locator(MaxNLocator(5));header(f,a,string.ascii_lowercase[j],['Neighbourhood size','Participants below cutoff'][j])
leg(f,names,tc);finish(f,'FigureS3');source('FigureS3',pd.concat(R));caption('FigureS3','Donor support across projected genetic ancestry groups.','a, Median number of matching donors per TEST profile. The algorithm excludes donors in the query family. b, Percentage of TEST profiles below the fitted support cutoff in each ancestry group and trait. Coverage denominators include people with available profiles, including those without an evaluable phenotype.')
# Stack fitted weights
f,ax=plt.subplots(1,2,figsize=(7.25,3.8));f.subplots_adjust(left=.14,right=.985,top=.9,bottom=.405,wspace=.22);R=[]
cols=[navy,teal,copper,'#9A8BAD']
for j,(a,fi) in enumerate(zip(ax,[2,3])):
    for k,t in enumerate(traits):
        d=rd(t,fi,'stack_weights').copy();d['trait']=t;d['model']=['single.stack','block.stack'][j];R.append(d)
        left=0
        for ix,(_,row) in enumerate(d.iterrows()):
            a.barh(2-k,100*row.weight,left=left,height=.47,color=cols[ix]);left+=100*row.weight
    labels=[['Global','Regional','Ridge'],['DiscoDivas','Block glmnet','Block glmnet + DiscoDivas','Block net + DiscoDivas']][j]
    a.legend([Patch(color=c) for c in cols[:len(labels)]],labels,loc='upper left',bbox_to_anchor=(-.02,-.33),ncol=1,frameon=False,fontsize=6.7,labelspacing=.45)
    a.set_yticks(range(3),names[::-1] if j==0 else ['']*3);a.set_yticklabels(names[::-1] if j==0 else ['']*3);a.set_ylim(-.5,2.5);a.set_xlim(0,100);a.set_xticks([0,25,50,75,100]);a.set_xlabel('Weight in fitted stack (%)');a.tick_params(axis='y',length=0);clean(a);header(f,a,string.ascii_lowercase[j],['Single-source stack','Multichannel block stack'][j])
finish(f,'FigureS4');source('FigureS4',pd.concat(R));caption('FigureS4','Contributions of fitted ensemble components.','a,b, Mixture weights for each component of the single-source and multichannel stacks. For each trait and stack the fitted weights sum to one. Labels identify the component models and do not measure the importance of individual LD blocks.')
# Coverage of weights assigned across chromosomes
f,ax=plt.subplots(2,1,figsize=(7,3.65),sharex=True);f.subplots_adjust(left=.15,right=.985,top=.82,bottom=.14,hspace=.55);R=[]
for j,a in enumerate(ax):
    for k,t in enumerate(traits):
        d=rd(t,'s2','counts').copy();d['trait']=t;d=d.query("map=='SINGLE'").sort_values('chromosome')
        if j==0:R.append(d)
        x=d.chromosome
        y=(100*d.n_unassigned/d.n_weight_snps) if j==0 else d.n_empty_blocks
        a.plot(x+.16*(k-1),y,marker=['o','D','^'][k],color=tc[k],ls='none',ms=3.0)
    a.set_ylabel(['Unassigned (%)','Empty blocks (n)'][j]);a.xaxis.set_major_locator(MaxNLocator(integer=True));clean(a,'y');header(f,a,string.ascii_lowercase[j],['Unassigned scoring variants','Catalogue blocks without assigned scoring variants'][j])
ax[1].set_xticks(range(1,23));ax[1].set_xlabel('Chromosome');leg(f,names,tc);finish(f,'FigureS5');source('FigureS5',pd.concat(R))
caption('FigureS5','Coverage of the autosomal block catalogue.','a, Fraction of scoring variants in the single-source map that were unassigned, by trait and chromosome. b, Number of catalogue blocks without an assigned scoring variant. Point positions are offset horizontally to distinguish traits with the same count.')
def ctrl(t,s):
    return pd.read_csv(report(root,t,s+'.tsv'),sep='\t')
def score(t):
    return 'AUROC' if t=='t2dm' else 'predictive_R2'
def single(t):
    return rd(t,2,'performance').query("ancestry=='ALL'").set_index('method')
def matched(t):
    a=rd(t,2,'contrasts').query("method=='single.regional' and reference=='single.global'")
    b=rd(t,3,'matched_META_contrasts').query("method=='universal.auto' and reference=='universal.global.auto'")
    return pd.concat([a,b],ignore_index=True)
def maps(t):
    d=ctrl(t,'map.paired')
    metric=score(t)
    return d.query("stratum=='ALL' and metric==@metric and not seed.str.startswith('mean')",engine='python').sort_values('seed')
def corrected(t):
    r=rd(t,1,'ranked_blocks')[['block_id','rank']].copy()
    d=rd(t,'s2','coefficients').merge(r,on='block_id',validate='one_to_one')
    if len(d)!=2356:raise ValueError('Incomplete correction table')
    d['signed']=d.score_sd*d.correction_coef_per_score_unit
    d['q']=d.signed**2/(d.signed**2).sum()
    d['correction_rank']=d.q.rank(method='first',ascending=False).astype(int)
    return d.sort_values('rank')
# Fig 3. The performance axis and the paired loss axis carry different estimands.
from evidence import refits,diagnostics
diagnostics(root,traits,args.draft,src)
all_refits=pd.concat([refits(root,t,args.draft) for t in traits],ignore_index=True)
source('ablation_by_group',all_refits)
primary=all_refits.query("ancestry=='ALL'")
f,ax=plt.subplots(2,3,figsize=(7.35,4.86))
f.subplots_adjust(left=.145,right=.98,top=.91,bottom=.12,wspace=.34,hspace=.76)
for j,t in enumerate(traits):
    d=primary.loc[primary.trait==t]
    v=d.gain.to_numpy();y=np.arange(4)[::-1]
    a=ax[0,j]
    a.barh(y,v,height=.52,color=[navy,subdued,tc[j],subdued])
    a.set_xlim(min(0,1.32*min(v)),max(v)*1.43)
    for i,(row,x) in enumerate(zip(y,v)):
        a.text(x+.025*max(v),row,f'{x:.4f}',ha='left',va='center',fontsize=7.1,color=navy)
    a.set_xlabel('Δ AUROC' if j==2 else 'Δ predictive R²')
    header(f,a,'abc'[j],names[j])
    a=ax[1,j];factor=[1,1000,100000][j]
    for i,r in enumerate(d.itertuples()):
        points(a,r.loss_reduction*factor,y[i],r.low*factor,r.high*factor,tc[j] if i==2 else navy)
    a.set_xlabel(['MSE decrease (cm²)','MSE decrease (×10⁻³)','Brier decrease (×10⁻⁵)'][j])
    header(f,a,'def'[j],'Paired loss reduction')
    for a in ax[:,j]:
        a.axvline(0,color=navy,lw=.6)
        a.set_yticks(y,['All blocks','Drop first','Drop top 10','Keep top 10'] if j==0 else ['']*4)
        a.set_ylim(-.52,3.52);a.tick_params(axis='y',length=0)
        a.xaxis.set_major_locator(MaxNLocator(3));clean(a)
finish(f,'Figure3');source('Figure3',primary)
caption('Figure3','Prediction gains after removing the highest-variance blocks.',
        'a–c, BRICS minus the matched global model for each set of blocks. We ranked blocks by training score variance, then removed the first block, removed the first ten or kept only those ten. Both arms used the same retained variants. d–f, Reduction in mean squared error (MSE) or Brier score, calculated as global minus BRICS. Points and bars show estimates and 95% intervals from '+str(int(primary.draws.max()))+' paired family bootstrap draws. LDL cholesterol MSE is in (mmol/l)². Positive values favour BRICS in all panels. Each comparison involved a separate refit.')
# Fig 4 decomposes the matched performance difference and the specificity of the boundaries.
f,ax=plt.subplots(3,3,figsize=(7.35,6.45),gridspec_kw={'height_ratios':[1,.91,.84]});f.subplots_adjust(left=.145,right=.977,top=.935,bottom=.08,wspace=.32,hspace=.84)
cut_data=pd.read_csv(src/'map.thresholds.csv').query("scope=='all_roster'")
R=[]
for j,t in enumerate(traits):
    d=maps(t).copy();m='auroc' if t=='t2dm' else 'r2'
    base=single(t).loc['single.global',m];native=single(t).loc['single.regional',m]
    if not np.allclose(d.native,native,rtol=0,atol=1e-8):raise ValueError('Mismatched stage or controls source')
    d['global_value']=base; d['retained_fraction']=(d.control-base)/(native-base) if native!=base else np.nan
    R.append(d);a=ax[0,j]; y=np.arange(len(d)+1)[::-1];v=np.r_[native,d.control]-base
    a.barh(y,v,height=.53,color=[teal]+[subdued]*len(d))
    a.set_yticks(y,['Consensus']+['Map '+str(i+1) for i in range(len(d))] if j==0 else ['']*len(y))
    a.axvline(0,linewidth=.6,color=navy);a.tick_params(axis='y',length=0)
    a.set_xlabel('Δ AUROC vs global' if j==2 else 'Δ R² vs global')
    a.xaxis.set_major_locator(MaxNLocator(4));clean(a);header(f,a,'abc'[j],names[j])
    a=ax[1,j];a.axvline(0,color=navy,ls='--',lw=.65)
    for k,r in enumerate(d.itertuples()):
        points(a,r.native_minus_control,len(d)-1-k,r.low,r.high,tc[j])
    a.set_yticks(range(len(d)),['Map '+str(i+1) for i in range(len(d))][::-1] if j==0 else ['']*len(d))
    a.set_ylim(-.5,len(d)-.5);a.tick_params(axis='y',length=0);clean(a)
    a.xaxis.set_major_locator(MaxNLocator(3));a.set_xlabel('Δ AUROC' if j==2 else 'Δ predictive R²')
    header(f,a,'def'[j],'Consensus − control')
    a=ax[2,j]
    z=cut_data[cut_data.trait==t].sort_values('upper_fraction')
    y=np.arange(len(z))[::-1]
    a.barh(y,100*z.intersection_over_union,height=.52,color=tc[j])
    for y0,x in zip(y,100*z.intersection_over_union):
        a.text(x+2,y0,f'{x:.1f}',ha='left',va='center',fontsize=7.2,color=navy)
    a.set_yticks(y,[f'Top {v:.0%}' for v in z.upper_fraction] if j==0 else ['']*len(y))
    a.set_xlabel('Intersection / union (%)');a.tick_params(axis='y',length=0)
    a.set_ylim(-.5,2.5);a.set_xlim(0,101);a.set_xticks([0,25,50,75,100]);clean(a)
    header(f,a,'ghi'[j],'Rank overlap')
finish(f,'Figure4');source('Figure4',pd.concat(R));source('Figure4_rank_overlap',cut_data)
caption('Figure4','Prediction after replacing the consensus boundaries.','a–c, Gain over the same genome-wide sum using the consensus intervals or contiguous control maps. Within each chromosome, control maps permute the order of block sizes measured in scored variants. d–f, Paired consensus-minus-control differences with two-sided 95% family-clustered intervals conditional on each fitted map. Map numbers follow ascending random seed. Positive differences favour consensus. g–i, Among people in the upper tail of predictions under any control map, the percentage selected under every control map. These descriptive comparisons use the entire roster across all study partitions. Panels a–f use evaluable test participants only.')
# Fig S8 compares two different rankings and resolves the chr19 region in LDL-C.
f,axes=plt.subplots(2,3,figsize=(7.4,4.95));f.subplots_adjust(left=.115,right=.97,top=.91,bottom=.135,hspace=.84,wspace=.46)
R=[]
for j,t in enumerate(traits):
    d=corrected(t);R.append(d);a=axes[0,j]
    a.scatter(100*d.variance_share,100*d.q,s=5,color='#A9B9C1',alpha=.6,lw=0)
    for key,co,sym in [('rank',teal,'o'),('correction_rank',copper,'+')]:
        u=d[d[key]<=10];a.scatter(u.variance_share*100,u.q*100,color=co,marker=sym,s=21,lw=.85)
    for axis in ['x','y']:
        getattr(a,'set_'+axis+'scale')('symlog',linthresh=.01)
        getattr(a,'set_'+axis+'ticks')([0,.01,.1,1,10],['0','.01','.1','1','10'])
    a.set_xlabel('Input share (%)');a.set_xlim(-.0007,55);a.set_ylim(-.0008,30)
    if j==0:a.set_ylabel('Correction share (%)')
    header(f,a,'abc'[j],names[j])
f.legend([Line2D([],[],color=c,marker=m,ls='') for c,m in [(teal,'o'),(copper,'+')]],
     ['Ten largest input variances','Ten largest absolute corrections'],ncol=2,loc='upper center',bbox_to_anchor=(.55,.535),frameon=False)
d=R[1].query('chrom38==19 and start38<46005096 and end38>43452809').sort_values('start38')
for j,(col,title,ylab) in enumerate(zip(['variance_share','signed','q'],['LDL-C input','LDL-C correction','Squared correction'],['Input share (%)','mmol/l per s.d.','Correction share (%)'])):
    a=axes[1,j];a.bar([0,1,2],d[col]*(1 if j==1 else 100),color=[subdued,teal,subdued],width=.62)
    a.set_xticks(range(3),['Left','Index','Right']);a.set_ylabel(ylab);a.set_xlabel('Chromosome 19 block');clean(a,'y')
    a.axhline(0,lw=.6,color=navy);header(f,a,'def'[j],title)
finish(f,'FigureS8');source('FigureS8',pd.concat(R));caption('FigureS8','Regional score variance and the size of the fitted correction.','a–c, Each point represents a block. Input share is the block variance divided by the sum of block variances. Correction share is the squared coefficient for a one-standard-deviation increase in a block score divided by the sum of such squares. Axes are linear to 0.01% and logarithmic thereafter. d–f, The highest-variance LDL cholesterol block on chromosome 19 (44.54–44.94 Mb, GRCh38) and its flanking blocks, in physical order. The three panels show input share, signed change per training standard deviation and correction share. Neither share estimates causal contribution or change in test performance.')
# Fig 5 matched comparisons within ancestry, with the SAME source in each pair.
f=plt.figure(figsize=(7.4,5.72))
grid=f.add_gridspec(2,6,left=.093,right=.981,top=.873,bottom=.12,wspace=1.65,hspace=.69)
ax=[f.add_subplot(grid[0,2*i:2*i+2]) for i in range(3)]
R=[]
for j,(a,t) in enumerate(zip(ax,traits)):
    m=score(t);d=matched(t).query("ancestry!='ALL' and metric==@m").copy();R.append(d)
    for k,g in enumerate(['EUR','AFR','SAS','EAS','OTH']):
        for i,r in enumerate(['single.global','universal.global.auto']):
            v=d[(d.ancestry==g)&(d.reference==r)].iloc[0]
            if np.isfinite(v.ci_low):points(a,v.difference,4-k+.125*(1-2*i),v.ci_low,v.ci_high,[teal,navy][i],['o','D'][i])
        if not d[d.ancestry==g].ci_low.notna().any():a.text(.52,(4-k+.5)/5,'CI unavailable',transform=a.transAxes,ha='center',va='center',size=6.4,color=subdued)
    a.set_yticks(range(5),['OTH','EAS','SAS','AFR','EUR']);a.set_ylim(-.5,4.5);clean(a)
    a.axvline(0,color='#70818A',ls='--',lw=.8);a.xaxis.set_major_locator(MaxNLocator(4));a.tick_params(axis='y',length=0)
    a.set_xlabel('Δ AUROC' if j==2 else 'Δ predictive R²');header(f,a,'abc'[j],names[j])
f.legend([Line2D([],[],ls='',marker=s,color=c,ms=5) for s,c in zip(['o','D'],[teal,navy])],
         ['PRS-CS (EUR)','PRS-CSx (META)'],loc='upper center',ncol=2,frameon=False)
from decomposition import decompose
dec=decompose(pd.concat([rd(t,2,'performance') for t in traits[:2]]))
dec.to_csv(src/'Figure5_decomposition.csv',index=False)
for j,t in enumerate(traits[:2]):
    a=f.add_subplot(grid[1,3*j:3*j+3])
    v=dec[dec.trait==t].set_index('ancestry').loc[['ALL','EUR','AFR','EAS','SAS']]
    for i,(key,co) in enumerate(zip(['delta_r2','delta_corr2','mean_gain','scale_gain'],[navy,teal,copper,'#9680A1'])):
        a.bar(np.arange(5)+(i-1.5)*.192,v[key],width=.18,color=co)
    a.set_xticks(range(5),v.index);a.axhline(0,color=navy,lw=.6);clean(a,'y')
    if j==0:a.set_ylabel('Change in R²')
    header(f,a,'de'[j],names[j]+' • PRS-CS')

f.legend([Patch(color=c) for c in [navy,teal,copper,'#9680A1']],['Total gain','Squared correlation','Mean error','Scale error'],loc='lower center',bbox_to_anchor=(.52,-.006),ncol=4,frameon=False)
finish(f,'Figure5');source('Figure5',pd.concat(R))
caption('Figure5','Matched regional gains by genetic reference group.','a–c, Regional minus global prediction with European PRS-CS weights or meta-analysed PRS-CSx weights. Dots and diamonds indicate point estimates and bars show paired 95% family-bootstrap intervals. EUR, AFR, SAS and EAS indicate European, African, South Asian and East Asian reference groups. OTH includes other assignments. Groups with unavailable intervals are left unplotted. d,e, Predictive R² gain decomposed into the change in squared correlation and the reductions in mean and scale penalties. ALL includes every assignment. The small OTH group is omitted from this decomposition plot.')
f,ax=plt.subplots(1,2,figsize=(7.2,2.85));f.subplots_adjust(left=.165,right=.987,top=.74,bottom=.22,wspace=.36)
R=[]
for j,a in enumerate(ax):
    for k,t in enumerate(traits):
        d=ctrl(t,'predictability.discrimination').query("stratum=='ALL'").set_index('score')
        if j==0:
            R.append(d.reset_index())
            for i,r in enumerate(['negative_count','risk_only','risk_plus_count']):
                v=d.loc[r];points(a,v.auc,2-k+.175*(1-i),v.auc_low,v.auc_high,[copper,navy,teal][i],['o','s','D'][i])
        else:
            v=d.loc['risk_plus_count'];points(a,v.delta_auc_vs_risk_only,2-k,v.delta_low,v.delta_high,tc[k])
    a.axvline([.5,0][j],color=navy,lw=.7,ls='--');clean(a)
    a.set_yticks(range(3),names[::-1] if j==0 else ['']*3);a.set_ylim(-.45,2.45);a.tick_params(axis='y',length=0)
    a.set_xlabel(['High-error AUROC','Δ high-error AUROC'][j]);a.xaxis.set_major_locator(MaxNLocator(4))
    header(f,a,'ab'[j],['Error discrimination','Increment from count'][j])
f.legend([Line2D([],[],ls='',marker=m,color=c,ms=4) for m,c in zip(['o','s','D'],[copper,navy,teal])],['Low count','Base forecast','Base forecast + count'],loc='upper center',ncol=3,frameon=False)
finish(f,'FigureS9');source('FigureS9',pd.concat(R));caption('FigureS9','Discrimination of large prediction errors.','a, Area under the receiver operating characteristic curve for identifying squared error above the calibration 80th percentile. b, Change on adding log-transformed count to an error forecast using the prediction and participant characteristics. Bars show 95% family-clustered intervals. In diabetes the error endpoint differs from disease status.')
f,ax=plt.subplots(1,3,figsize=(7.3,2.88));f.subplots_adjust(left=.11,right=.977,top=.756,bottom=.235,wspace=.42)
R=[]
for j,(a,t) in enumerate(zip(ax,traits)):
    d=ctrl(t,'predictability.coverage').query("stratum=='ALL'").copy();R.append(d)
    for i,sc in enumerate(['negative_count','risk_only','risk_plus_count']):
        v=d[d.score==sc].sort_values('target_coverage')
        a.plot(v.coverage*100,v.selected_loss/v.full_loss,marker=['o','s','D'][i],color=[copper,navy,teal][i],ms=4,lw=1.15,ls=['-','--',':'][i])
    a.set_xlabel('Coverage (%)');a.set_xticks([20,50,80]);a.axhline(1,lw=.6,ls='--',color=subdued)
    if j==0:a.set_ylabel('Selected / full loss')
    clean(a,'y');header(f,a,'abc'[j],names[j])
leg(f,['High count','Base forecast','Base forecast + count'],[copper,navy,teal])
finish(f,'FigureS10');source('FigureS10',pd.concat(R))
caption('FigureS10','Prediction loss at three target coverage levels.','a–c, Loss among selected participants divided by loss on the full test sample. The horizontal axis gives actual coverage on the roster under thresholds targeting 20%, 50% and 80% in calibration families. Loss is squared error for height and LDL cholesterol and Brier score for diabetes. Curves can overlap. Selection can alter the case fraction.')
(out/'captions.json').write_text(json.dumps(caps,indent=2))
abstract(root,out)
