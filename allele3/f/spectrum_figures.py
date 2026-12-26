"""Figure data and publication graphics for the two-catalogue study."""

# The observation plane is PC1 by PC2. The third coordinate is recorded age.
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Polygon, PathPatch
from matplotlib.path import Path as MPath
navy='#102E49'; dark='#154B60'; teal='#008578'; pink='#B33462'; gold='#D18126'
colors=[dark,teal,pink]
light='#D6E2E7'
plt.rcParams.update({'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,
                     'axes.labelcolor':navy,'text.color':navy,'axes.edgecolor':'#7B959E','xtick.color':navy,
                     'ytick.color':navy,'axes.titlecolor':navy,'pdf.fonttype':42,'ps.fonttype':42})
def counts(raw):
    a=raw[raw.population=='ALL'].copy().sort_values(['target','threshold'])
    a['R1']=a.sites_with_qualified_alt
    a['R2']=a.multi_alt_sites
    a['R3']=a.alt_qualified_total-a.R1-a.R2
    if not ((a.R1>=a.R2)&(a.R2>=a.R3)&(a.R3>=0)).all(): raise ValueError('Invalid SNV multiplicity')
    for _,g in a.groupby('target'):
        if g.threshold.duplicated().any() or (g[['R1','R2','R3']].diff()>0).any().any(): raise ValueError('Check threshold order or target duplication')
    return a
def snapshot(f,d,name):
    d=Path(d);d.mkdir(parents=True,exist_ok=True)
    for fmt in ('png','pdf'): f.savefig(d/(name+'.'+fmt),dpi=320,facecolor='white')
    plt.close(f)
def cloud(ax,pc,wind=True):
    ax.axis('off'); ax.set(xlim=(0,100),ylim=(0,100))
    a=pc[pc.cohort.eq('ancient')&pc.age_bp.between(0,10000)].sort_values('age_bp')
    m=pc[pc.cohort=='modern']
    def project(u,v,z):
        return 55+206*(u+.006)+66*v, 19+33*(v+.028)-23*u+z*.0064
    def loc(df):return project(df.pc1,df.pc2,df.age_bp)
    def edge(p,q,**kw):
        ax.plot(*zip(project(*p),project(*q)),**kw)
    corners=[(-.18,-.23,0),(.13,-.23,0),(.13,.14,0),(-.18,.14,0)]
    ax.add_patch(Polygon([project(*p) for p in corners],fc='#EDF7F6',ec='#ADCBCC',lw=.8))
    for u in [-.15,-.10,-.05,0,.05,.1]:edge((u,-.23,0),(u,.14,0),color='#D3E6E5',lw=.5)
    for v in [-.2,-.1,0,.1]:edge((-.18,v,0),(.13,v,0),color='#D3E6E5',lw=.5)
    for z in [0,2500,5000,7500,10000]:
        x,y=project(-.18,-.23,z)
        ax.text(x-1.5,y,f'{z:,}',ha='right',va='center',size=8.3)
        edge((-.18,-.23,z),(.13,-.23,z),color=light,lw=.6,ls='--')
    edge((-.18,-.23,0),(-.18,-.23,10000),lw=.8,color='#98ACB8')
    ax.text(x-2,95,'Years BP',ha='left',size=8.6,weight='bold')
    ax.text(37,1.5,'PC1',size=9,weight='bold')
    ax.text(88,7,'PC2',size=9,weight='bold')
    cm=LinearSegmentedColormap.from_list('date',['#07897D','#0F7E97','#4573AB','#B46B85','#EE9D32'])
    if wind:
        for off,c in [(0,'#E8AE71'),(-4,'#D39384'),(-8,'#7896B2')]:
            xy=np.array([[22,83],[39,97],[62,59],[81,83],[90,94],[71,91],[76,84]],float)
            xy[:,1]+=off
            ax.add_patch(PathPatch(MPath(xy,[1]+[4]*6),ec=c,fc='none',lw=1.05,alpha=.7))
        for s in a.iloc[::97].itertuples():
            edge((s.pc1,s.pc2,s.age_bp),(s.pc1,s.pc2,0),color=cm(s.age_bp/10000),alpha=.19,lw=.55)
    ax.scatter(*loc(a),s=3.4,c=a.age_bp,cmap=cm,vmin=0,vmax=10000,alpha=.50,lw=0,rasterized=True)
    ax.scatter(*loc(m),s=5.5,c=navy,lw=0,alpha=.63,rasterized=True)
    return len(a),len(m)
def graphic(pc,raw,times,d):
    t=counts(raw)
    g=t[t.target=='gnomad'].set_index('threshold')[['R1','R2','R3']]
    one=100*(1-g.loc[2]/g.loc[1])
    q=times.query("family=='ERV1' and partition=='tail' and membership_scope=='nonoverlap_main' and region=='all' and status=='estimated'").set_index('role')
    if not {'primary','secondary'}.issubset(q.index): return
    s=q.loc['secondary']
    f=plt.figure(figsize=(11.4,8.25))
    def tx(x,y,v,size=11,c=navy,b=False,**kw):f.text(x,y,v,fontsize=size,color=c,weight='bold' if b else 'normal',**kw)
    def rule(y,l=.04,r=.96):
        f.add_artist(plt.Line2D([l,r],[y,y],lw=.9,color='#B4CCD2'))
    tx(.04,.934,'The human multiallelic spectrum over 10,000 years',21,navy,True);rule(.906)
    na,nm=cloud(f.add_axes([.062,.437,.48,.447]),pc)
    tx(.56,.83,'ANCIENT DNA    /    WEST EURASIA',10,teal,True)
    tx(.56,.765,f'{na:,} ancient genomes',18,navy,True)
    tx(.56,.714,f'and {nm:,} modern comparators in genetic PC space',11)
    tx(.56,.633,'Where does the next allele sit?',14,navy,True)
    tx(.56,.579,'At a single base, up to three alternatives can occur.',10.5)
    tx(.56,.543,'We rank them in modern catalogues and track',10.5)
    tx(.56,.507,'the same nucleotides in dated genomes.',10.5)
    tx(.04,.402,'Each point is a genome. Colour marks age. Airflow and rain illustrate time, without implying measured climate or descent.',9,'#496573')
    rule(.377)
    tx(.04,.334,'MODERN CATALOGUE    /    gnomAD',9.8,teal,True)
    tx(.53,.334,'TEMPORAL CONTRAST    /    ERV1',9.8,teal,True)
    tx(.04,.289,'Later ranks contain more singletons',13,navy,True)
    tx(.53,.289,f'{int(s.n_fixed_pairs):,} matched pairs  ·  {int(s.n):,} ancient people',13,navy,True)
    ax=f.add_axes([.108,.133,.353,.126])
    for k,v in enumerate(one):
        ax.barh(2-k,v,color=colors[k],height=.59)
        ax.text(v+1.4,2-k,f'{v:.1f}%',va='center',fontsize=11,color=colors[k],weight='bold')
    ax.set(xlim=(0,103),yticks=[2,1,0],yticklabels=['ALT1','ALT2','ALT3'],xticks=[])
    ax.tick_params(length=0);ax.spines[['left','bottom']].set_visible(False)
    tx(.04,.085,'Share with one observed copy, ordered by allele count.',9.4)
    tx(.53,.197,f'{s.estimate*100:+.3f}',26,pink,True)
    tx(.698,.213,'percentage points',11,navy,True)
    tx(.698,.183,'per millennium toward the present',10.5)
    tx(.53,.138,f'95% CI  {s.ci_low*100:+.3f} to {s.ci_high*100:+.3f}',10.6,pink,True)
    tx(.53,.093,'Second ALT frequency at ERV1 tails minus matched',10)
    tx(.53,.062,'non-LTR controls. This estimate is specific to these loci.',10)
    snapshot(f,d,'allele3_GraphicalAbstract')


# Flat publication panels and a compact aggregate review archive.
import zipfile
from rank_analysis import COHORTS,OUTPUTS,VERSION
LABELS=['gnomAD','All of Us']
DESIGNS=['k2_ALT2_AF_sub','k2_ALT2_AF_tri','k2_ALT2_shared_order']
NAMES=['AF + base','AF + triplet','Shared order']

def pick(d,table,**filters):
    a=d.get(table,pd.DataFrame())
    for key,v in filters.items():
        if key not in a:return pd.DataFrame()
        a=a[a[key]==v]
    return a

def point(a,scale=1,chr_ci=False):
    if len(a)!=1:return [np.nan]*3
    v=a.iloc[0];prefix='chr_' if chr_ci else ''
    return [float(v.get(k,np.nan))*scale for k in ['estimate',prefix+'ci_low',prefix+'ci_high']]

def rank_forest(ax,labels,series,xlab):
    ax.clear()
    if not any(np.isfinite(z[0]) for _,vs in series for z in vs):
        ax.axis('off');ax.text(.5,.52,'Insufficient matched observations',ha='center',transform=ax.transAxes)
        return
    ax.axvline(0,ls='--',lw=.8,c='#93ADB9')
    for i,(tag,vs) in enumerate(series):
        first=True
        for j,(v,lo,hi) in enumerate(vs):
            if not np.isfinite(v):continue
            y=len(labels)-1-j+(.105 if i==0 else -.105)*(len(series)>1)
            color=[dark,pink][i]
            ok=np.isfinite([lo,hi]).all() and lo<=v<=hi
            ax.errorbar(v,y,xerr=[[v-lo],[hi-v]] if ok else None,fmt='os'[i],markersize=4.2,
                        markerfacecolor=color if ok else 'white',color=color,elinewidth=1.35,
                        capsize=2.5,label=tag if first else '_nolegend_')
            first=False
    ax.set(yticks=np.arange(len(labels))[::-1],yticklabels=labels,ylim=(-1.18,len(labels)-.48),xlabel=xlab)
    ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0,labelsize=8.2)
    ax.grid(axis='x',lw=.45,c=light);ax.locator_params(axis='x',nbins=4)
    if len(series)>1:ax.legend(loc='lower center',frameon=False,ncol=2,fontsize=8,columnspacing=.7,handlelength=1.1)
def rank_title(ax,s):
    ax.set_title(s,loc='left',weight='bold',fontsize=10,pad=10)
def modern(d,ax):
    low=min(a.get_ylim()[0] for a in ax[:2]);hi=max(a.get_ylim()[1] for a in ax[:2])
    for a in ax[:2]:a.set_ylim(low,hi);a.set_xlim(1e-6,1.)
    def panel(idx,labels,common,filters,name):
        series=[]
        for c,l in zip(COHORTS,LABELS):
            v=[point(pick(d,'rank_effects',cohort=c,**common,**x)) for x in filters]
            series.append((l,v))
        rank_forest(ax[idx],labels,series,'Matched PHRED difference')
        rank_title(ax[idx],name)
    panel(2,['Total','Site','Rank'],dict(variant='all',design='three_arm',measure='PHRED'),
          [dict(contrast=i) for i in ['total','site','rank']],'c   Partitioning the score gap')
    series=[]
    for c,l in zip(COHORTS,LABELS):
        v=[point(pick(d,'rank_effects',cohort=c,design='k2',contrast='ALT2_minus_ALT1',variant=i,measure=m))
           for i,m in [('all','PHRED'),('no_CpG','PHRED'),('shared_order','PHRED'),('all','PHRED_minus_unused')]]
        v.append(point(pick(d,'same_site',cohort=c,variant='all',ratio_bin='0.8_to_1',measure='PHRED')))
        series.append((l,v))
    rank_forest(ax[3],['All','No CpG','Shared','Residual','Same site'],series,'ALT2 − ALT1 (PHRED)')
    rank_title(ax[3],'d   Two-ALT positions only')

def ancient_panel(d,ax):
    ax.clear()
    x=d.get('age_capture_counts',pd.DataFrame())
    if 'targets' not in x:
        ax.axis('off');ax.text(.5,.6,'No coverage data',ha='center',transform=ax.transAxes);return
    v=x[x['rank']==2]
    data=[v.only_ALT1.sum()+v.both.sum(),v.only_later.sum()+v.both.sum(),v.both.sum()]
    if v.targets.sum()==0:return
    af=np.array(data)*100/v.targets.sum()
    ax.bar(['ALT1','ALT2','Both'],af,color=[dark,teal,pink],width=.62)
    for i,z in enumerate(af):ax.text(i,z+max(af)*.04,f'{int(data[i]):,}',ha='center',size=8.5)
    ax.set(ylabel='High-quality coverage (%)',ylim=(0,max(max(af)*1.24,.01)))
    rank_title(ax,'c   Same multi-ALT positions')
def time_figure(d,out):
    f,axs=grid(4)
    ax=axs[0]
    series=[(tag,[point(pick(d,'age_capture',match=matching,k=k,rank=r)) for k,r in [(2,2),(3,2),(3,3)]])
                for tag,matching in [('AF + base','AF_sub'),('AF + triplet','AF_tri')]]
    rank_forest(ax,['K2, ALT2','K3, ALT2','K3, ALT3'],series,'Coverage difference (pp)')
    rank_title(ax,'a   Coverage versus ALT1')
    ax=axs[1]
    series=[(tag,[point(pick(d,'age_pairs',design=x,arm=arm),100) for x in DESIGNS])
            for tag,arm in [('ALT1','first'),('ALT2','later')]]
    rank_forest(ax,NAMES,series,'Slope (pp per millennium)');rank_title(ax,'b   Matched component slopes')
    ax=axs[2]
    series=[(tag,[point(pick(d,'age_pairs',design=x,arm='difference'),100,q) for x in DESIGNS])
            for tag,q in [('HC3',False),('Chromosomes',True)]]
    rank_forest(ax,NAMES,series,'ALT2 − ALT1 (pp per millennium)');rank_title(ax,'c   Difference in mean slope')
    ax=axs[3]
    series=[('Cross-product',[point(pick(d,'age_magnitude',design=x)) for x in DESIGNS])]
    rank_forest(ax,NAMES,series,'Difference in slope products (pp² / kyr²)');rank_title(ax,'d   Split-sample comparison')
    snapshot(f,out,'Fig4')
def rank_graphic(d,out):
    f=plt.figure(figsize=(11.6,8.4))
    def txt(x,y,s,size=11,c=navy,b=False):
        f.text(x,y,s,fontsize=size,color=c,weight='bold' if b else 'normal')
    txt(.045,.934,'The human multiallelic spectrum across 10,000 years',21,navy,True)
    for y in [.905,.418]:f.add_artist(plt.Line2D([.044,.956],[y,y],c='#BBD0D6',lw=1))
    n,m=cloud(f.add_axes([.064,.469,.445,.425]),d['S1_pca_points'])
    txt(.535,.84,'ANCIENT GENOMES    /    WEST EURASIA',10,teal,True)
    txt(.535,.769,f'{n:,} ancient individuals',19,navy,True)
    txt(.535,.718,f'and {m:,} modern comparators in shared PC space')
    txt(.535,.633,'Which modern alternatives can we trace?',13,navy,True)
    txt(.535,.578,'Freeze the frequency order at each modern site.')
    txt(.535,.534,'Track the same base at each date, keeping')
    txt(.535,.490,'unmeasured alleles separate from observed zeros.')
    txt(.045,.438,'Height and colour encode age. Airflow illustrates time. PC1 and PC2 are the first two genetic principal components.',9,'#486578')
    txt(.045,.37,'MODERN SCORES    /    TWO-ALT POSITIONS',10,teal,True)
    txt(.045,.32,'ALT2 minus ALT1 after matching',13,navy,True)
    for j,(c,l) in enumerate(zip(COHORTS,LABELS)):
        v,lo,hi=point(pick(d,'rank_effects',cohort=c,variant='all',design='k2',contrast='ALT2_minus_ALT1',measure='PHRED'))
        a=f'{v:+.3f}   ({lo:+.3f} to {hi:+.3f})' if np.isfinite([v,lo,hi]).all() else 'Insufficient support'
        txt(.045,.252-j*.066,l,11,navy,True);txt(.183,.252-j*.066,a,11,[dark,pink][j],True)
    txt(.045,.12,'AVI PHRED units and 95% chromosome-deletion intervals.',9.6)
    txt(.045,.08,'Matching uses chromosome, triplet, focal ALT and AF band.',9.6)
    txt(.53,.37,'ANCIENT FREQUENCIES    /    TWO-ALT POSITIONS',10,teal,True)
    txt(.53,.32,'Difference in temporal slopes',13,navy,True)
    z=pick(d,'age_pairs',design=DESIGNS[0],arm='difference')
    est,lo,hi=point(z,100)
    if np.isfinite([est,lo,hi]).all():
        r=z.iloc[0]
        txt(.53,.252,f'{int(r.pairs):,} pairs in {int(r.n):,} individuals')
        txt(.53,.183,f'{est:+.4f}   ({lo:+.4f} to {hi:+.4f})',15,pink,True)
        txt(.53,.12,'Percentage points per millennium toward the present.',9.6)
        txt(.53,.08,'ALT2 minus ALT1, AF and base matched, 95% HC3 interval.',9.6)
    else:txt(.53,.236,'Insufficient matched temporal data')
    snapshot(f,out,'allele3_GraphicalAbstract')

def publish(d,out):
    # Archive replay retains legacy figures when the required new design was not run.
    if 'rank_effects' not in d:return
    lines=['# Allele rank and temporal measurement','',VERSION,'',
           'The first contrast compares the second and leading alternative at different two-ALT positions. Frequencies, centered reference triplet, focal ALT and chromosome are matched. The two catalogues share the same predictor.','',
           '| Catalogue | Design | Measure | Estimate | 95% CI | Weight | Chromosomes |',
           '|---|---|---|---:|---|---:|---:|']
    def val(t):
        return f'{t:+.5g}' if pd.notna(t) else 'NA'
    for c,label in zip(COHORTS,LABELS):
        for design,contrast,metric in [('k2','ALT2_minus_ALT1','PHRED'),('k2','ALT2_minus_ALT1','PHRED_minus_unused'),
           ('k2','ALT2_minus_ALT1','splice_abs'),('k2','ALT2_minus_ALT1','other_report_pp'),
           ('three_arm','total','PHRED'),('three_arm','site','PHRED'),('three_arm','rank','PHRED'),
           ('k3','ALT3_minus_ALT1','PHRED')]:
            z=pick(d,'rank_effects',cohort=c,variant='all',design=design,contrast=contrast,measure=metric)
            if len(z)==1:
                a=z.iloc[0]
                lines.append(f'| {label} | {design} {contrast} | {metric} | {val(a.estimate)} | {val(a.ci_low)} to {val(a.ci_high)} | {a.weight:,} | {a.chromosomes} |')
    lines+=['','Three-arm support holds all three sets of cells fixed. Total equals the site component plus the rank component. The k2 comparison uses maximal two-arm support. An open symbol means that no interval could be estimated.',
            '', '## Ancient data','',
            'Figure 3c uses the same positions with at least two modern alternatives. Figure 4a shows coverage differences against ALT1 at K = 2 or 3. Panels b–d use only K = 2. AF + base matches directed substitutions, chromosome and AF. AF + triplet also matches the two flanks. Shared order adds agreement between catalogues to AF + base.']
    same=['', '## Within-position comparison','',
          'At two-ALT sites compute ALT2 minus ALT1, then standardize the two orders of the same nucleotide pair to equal weight within chromosome, triplet and geometric AF bin. Ratio means the frequency of ALT2 divided by that of ALT1. Upper limits are excluded. A missing row indicates a lack of common support.']
    for c,l in zip(COHORTS,LABELS):
        for band in ['0.8_to_1','0.5_to_0.8']:
            z=pick(d,'same_site',cohort=c,ratio_bin=band,variant='all',measure='PHRED')
            if len(z)!=1:continue
            a=z.iloc[0]
            same.append(f'- {l}, ratio {band.replace("_"," ")}. Mean paired PHRED difference {val(a.estimate)} (95% CI {val(a.ci_low)} to {val(a.ci_high)}). {int(a.contributing_sites):,} sites in supported cells, total weight {int(a.weight):,}.')
    same+=['', 'Figure 2d uses the 0.8 to 1 group for Same site. Shared requires both catalogues to show the same bases in the same rank order. Residual subtracts the predicted score of the remaining unreported alternative at each position. Neither the rank comparison nor this adjustment establishes a causal effect.']
    lines=lines[:-3]+same+lines[-3:]
    v=d.get('age_capture_counts',pd.DataFrame())
    if 'targets' in v:
        v=v[v['rank']==2]
        lines+=['',f'Of {v.targets.sum():,} targets, {v.only_ALT1.sum():,} measured ALT1 only, {v.only_later.sum():,} ALT2 only, {v.both.sum():,} both and {v.neither.sum():,} neither of the pair.']
    for design in DESIGNS:
        z=pick(d,'age_pairs',arm='difference',design=design)
        if z.empty:continue
        a=z.iloc[0]
        if a.status!='estimated':continue
        lines+=['',f'- {design} across {int(a.pairs):,} pairs and {int(a.n):,} people. Difference {a.estimate*100:+.5g} pp per millennium. HC3 limits {a.ci_low*100:+.5g} to {a.ci_high*100:+.5g}. Chromosome limits {val(100*a.get("chr_ci_low",np.nan))} to {val(100*a.get("chr_ci_high",np.nan))}.']
    lines+=['','The split-sample slope product is an exploratory measure of reproducible variation in slopes. Estimates may be negative. Splits share loci and reuse individuals across repetitions. They do not constitute independent replication.','',
            '## Additional hypotheses','',
            'Use the two peak contrasts in balance_effects.tsv together. Check common support, both directions, event counts and threshold dependence. choice_transfer.tsv asks whether the extra nucleotide selected in a second catalogue has an unexpectedly similar scalar score. Only signed four-base profiles can address functional direction relative to REF.','',
            'Figure 5 separates matched ERV1 frequencies and controls. Figure S9 shows repeat families and archaic tracts. Context overlaps cannot identify introgression of a particular nucleotide.','',
            'See Availability.tsv for data gaps. Never infer a biological zero from a missing rank. All time-model table coefficients except columns labeled pp use frequency units. The age_magnitude file uses squared percentage points per millennium squared.']
    lines+=['','## Reciprocal tests at extra AF ≥ 0.0001','',
            'For each source catalogue, compare anchors at 40–60% with those at 30–40% and 60–70%. Values are extra detections per 100,000 eligible sites. Both contrasts must favour the centre to support a local peak. A positive choice estimate means smaller absolute PHRED distance than the chromosome-held-out expectation.']
    for c,l in zip(COHORTS,LABELS):
        for flank,label in [('lo','30–40%'),('hi','60–70%')]:
            z=pick(d,'balance_effects',source=c,cutoff=.0001,comparison='peak_vs_'+flank,measure='any_extra_per_100k')
            if len(z)!=1:continue
            a=z.iloc[0]
            lines.append(f'- {l} versus {label}. Difference {val(a.estimate)} (95% CI {val(a.ci_low)} to {val(a.ci_high)}), support {a.support_flag}.')
        z=pick(d,'choice_transfer',source=c,cutoff=.0001)
        if len(z)==1:
            a=z.iloc[0]
            lines.append(f'- {l} choice test across {int(a.n):,} supported sites. Excess similarity {val(a.estimate)} (95% CI {val(a.ci_low)} to {val(a.ci_high)}).')
    lines+=['','Intervals are pointwise. See the separate table families for adjusted q values. No product of split-sample slopes or score difference measures a selection coefficient.']
    if 'turnover_flow' in d:
        lines[4:4]=['**Start with Turnover.md.** Read the modern replication rates and the same-position ancient ranking tests before interpreting the score contrasts.','']
    (out/'RankReview.md').write_text('\n'.join(lines)+'\n')
    early=pd.read_table(out/'Availability.tsv')
    more=[]
    for name in [*OUTPUTS,'signed_estimates']:
        z=d.get(name,pd.DataFrame())
        status='available' if len(z) and ('status' not in z or z.status.isin(['estimated','descriptive_only','complete']).any()) else 'unavailable or not estimable'
        if name=='signed_estimates' and not z.empty:status='available'
        if name in ['turnover_loci','turnover_modern_blocks','turnover_flow','turnover_pc_balance','turnover_design','turnover_regions','turnover_pca'] and len(z) and 'reason' not in z:status='available'
        more.append(dict(figure='Audit',analysis=name,file_stem=name,status=status))
    early.loc[early.file_stem=='age_models','figure']='Legacy'
    pd.concat([early,pd.DataFrame(more)],ignore_index=True).to_csv(out/'Availability.tsv',sep='\t',index=False)
    with zipfile.ZipFile(out/'RankReview.zip','w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.iterdir()):
            if p.suffix in {'.md','.pdf','.tsv'} or p.name=='SourceData.zip':z.write(p,p.name)


# Spectrum figures
from scipy.stats import t as student
from matplotlib.ticker import PercentFormatter
coh=['gnomad','allofus'];lab=['gnomAD','All of Us']
C=[dark,pink];ranks=['R1','R2','R3']
def tables(d):
    a=counts(d['T1_scan_counts'])
    tab=a[['target','threshold_kind','threshold',*ranks,'alt_qualified_total']].copy()
    for k in ranks:tab[k+'_retention_pct']=100*tab[k]/tab.groupby('target')[k].transform('first')
    z=d['T1_scan_counts'].copy()
    z['R1']=z.sites_with_qualified_alt;z['R2']=z.multi_alt_sites;z['R3']=z.alt_qualified_total-z.R1-z.R2
    if not ((z.R1>=z.R2)&(z.R2>=z.R3)&(z.R3>=0)).all():raise ValueError('Bad site multiplicity')
    z['multi_pct']=100*z.R2/z.R1
    pop=d['S14_population_patterns'].copy()
    pop['classifiable']=pop.observed_within_population_multi_ALT_sites+pop.observed_between_population_only_sites
    pop['pool_only_pct']=100*pop.observed_between_population_only_sites/pop.classifiable
    pop['reversed_pct']=100*pop.af_rank_reversal_sites/pop.af_rank_comparable_sites
    h=pd.concat([d['threshold_'+p] for p in ('ALL','AFR')])
    f=pd.concat([d['functional_choice_'+p].assign(target=p) for p in coh])
    e=d['T8_matched_cohort_enrichment'].query("population=='ALL' and outcome=='multi_ALT'")
    arc=d['T2_region_enrichment'].query("population=='ALL' and reference=='archaic' and outcome=='multi_ALT'")
    ann=pd.concat([e.query("reference=='herv'"),arc])
    j=d['S13_joint_time']
    pivot=j[j.stage.isin(['catalog_ALT','mapped_GRCh37_ALT','exact_PVAR_REF_ALT','HQ_exact_ALT','fixed_epoch_callable_ALT']) & j.source.eq('herv_enrichment')].pivot(index=['family','partition','role'],columns='stage',values='n').reset_index()
    w=d['S8_allele_time'].query("family=='ERV1' and partition=='tail' and group=='case' and region=='all' and measurement_source=='all' and role in ['primary','secondary'] and source=='herv_enrichment'")
    q=d['S24_herv_time_models'].query("status=='estimated'").copy()
    for c in ['estimate','ci_low','ci_high']:q[c+'_pp']=q[c]*100
    ss=q.query("family=='ERV1' and partition=='tail' and membership_scope=='nonoverlap_main' and role=='secondary'")
    x=ss[ss.region!='all'];a=ss[ss.region=='all'].iloc[0]
    rows=[dict(analysis='pooled',estimate=a.estimate,ci_low=a.ci_low,ci_high=a.ci_high)]
    h0=student.ppf(.975,a.n_chromosome_sensitivity-1)*a.chromosome_jackknife_se
    rows.append(dict(analysis='chromosome deletion',estimate=a.estimate,ci_low=a.estimate-h0,ci_high=a.estimate+h0))
    for omit in ['none',*x.region]:
        y=x[x.region!=omit];s=y.estimate.mean();w0=1.959964*np.linalg.norm(y.se)/len(y)
        rows.append(dict(analysis='equal regions' if omit=='none' else 'omit '+omit,estimate=s,ci_low=s-w0,ci_high=s+w0))
    diag=pd.DataFrame(rows)
    if 'age_models' in d:diag=pd.concat([diag,d['age_models'].rename(columns={'contrast':'analysis'})],ignore_index=True)
    if 'erv1_arms' in d:diag=pd.concat([diag,d['erv1_arms'].rename(columns={'contrast':'analysis'})],ignore_index=True)
    return {'Table1':tab,'TableS1':z[['target','population','threshold_kind','threshold',*ranks,'multi_pct']],
            'TableS2':pop,'TableS3':h,'TableS4':f,'TableS5':e.query("reference=='alphagenome'"),
            'TableS6':w,'TableS7':ann,'TableS8':pivot,'TableS9':q,'TableS10':diag}
def grid(n=2,h=None):
    f,axs=plt.subplots(n//2,2,figsize=(8.5,h or (6.25 if n==4 else 3.95)),squeeze=False)
    f.subplots_adjust(left=.115,right=.976,bottom=.18 if n==2 else .12,top=.887 if n==2 else .929,wspace=.49,hspace=.57)
    return f,axs.ravel()
def title(a,s):
    a.set_title(s,loc='left',pad=10,fontsize=10.2,weight='bold')
    a.tick_params(labelsize=8.6,length=3,pad=3);a.set_axisbelow(True)
def legend(a,n=1):a.legend(frameon=False,fontsize=8.1,ncol=n,handlelength=1.5,columnspacing=.9,loc='best')
def pending(a,s):
    a.set(xticks=[],yticks=[]);a.spines[:].set_visible(False);a.set_facecolor('#F1F6F7')
    a.text(.5,.63,'PENDING',ha='center',va='center',color=gold,weight='bold',size=10,transform=a.transAxes)
    a.text(.5,.42,s,ha='center',va='center',size=9.2,linespacing=1.45,transform=a.transAxes)
def forest(a,labels,items,xname,ref=0,mult=1,cols=C):
    y=np.arange(len(labels))[::-1];a.axvline(ref,c='#8AA4B0',lw=1,ls='--')
    for i,(name,z) in enumerate(items):
        yy=y+(.11 if i==0 else -.11) if len(items)>1 else y
        z=np.asarray(z,float)*mult
        if not np.isfinite(z[:,0]).any():raise ValueError('No estimable rows for '+str(labels))
        a.errorbar(z[:,0],yy,xerr=np.abs(z[:,1:].T-z[:,0]),fmt=['o','s','D'][i],label=name,
                    ms=4.4,color=cols[i],capsize=2,lw=1.35)
    a.set_yticks(y,labels);a.set_ylim(-.62-(.78 if len(items)>1 else 0),len(y)-.40);a.set_xlabel(xname)
    if len(items)>1:a.legend(loc='lower center',ncol=2,frameon=False,fontsize=8,handlelength=1.3,borderpad=0)
    a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0);a.grid(axis='x',color=light,lw=.45)
def stats(x,key,order,col='estimate'):return x.set_index(key).reindex(order)[[col,'ci_low','ci_high']].values
def both(x,key,order,col='estimate'):return [(b,stats(x[x.target==c],key,order,col)) for c,b in zip(coh,lab)]
def draw(t,d,out):
    plt.rcParams.update({'axes.labelsize':9,'font.size':9,'xtick.labelsize':8.5,'ytick.labelsize':8.5})
    def done(name):snapshot(f,out,'Fig'+str(name))
    a=t['Table1'];p=t['TableS2'];h=t['TableS3'];v=t['TableS4'];avi=t['TableS5'];epoch=t['TableS6'];ann=t['TableS7'];support=t['TableS8'];q=t['TableS9'];diag=t['TableS10']
    pan=d['S1_pca_points'];pop=p[p.chrom=='all_chromosomes'].set_index('target').loc[coh]
    f,ax=grid(4)
    for i,c in enumerate(coh):
        z=a[a.target==c].sort_values('threshold')
        title(ax[i],['a   gnomAD by allele count','b   All of Us by allele frequency'][i])
        for j,r in enumerate(ranks):
            ax[i].plot(range(4),z[r],marker=['o','s','D'][j],label='ALT'+str(j+1),color=colors[j],lw=1.8,ms=4.5)
        ax[i].set(yscale='log',ylim=(4e3,2e9),xticks=range(4),xticklabels=[['≥1','≥2','≥5','≥10'],['>0','≥10⁻⁵','≥10⁻⁴','≥10⁻³']][i],ylabel='Positions supporting rank',xlabel=['Minimum AC','Minimum AF'][i]);ax[i].grid(axis='y',color=light,lw=.5)
        ax[i].legend(loc='lower left',frameon=False,ncol=3,fontsize=7.6,columnspacing=.9,handlelength=1)
    title(ax[2],'c   One copy in gnomAD')
    single=100-a[a.target=='gnomad'].sort_values('threshold').iloc[1][[r+'_retention_pct' for r in ranks]].to_numpy(float)
    ax[2].bar(['ALT1','ALT2','ALT3'],single,color=colors,width=.64);ax[2].set(ylim=(0,101),ylabel='Singleton share (%)')
    for j,r in enumerate(single):ax[2].text(j,r+3,f'{r:.2f}%',ha='center',size=9)
    title(ax[3],'d   Population dependence')
    for i,col in enumerate(['pool_only_pct','reversed_pct']):
        ax[3].bar(np.arange(2)+(i-.5)*.37,pop[col],width=.35,label=['Pooling only','Rank reversal'][i],color=[teal,pink][i])
    ax[3].set(xticks=range(2),xticklabels=lab,ylabel='Eligible sites (%)',ylim=(0,71));legend(ax[3],2);done(1)
    f,ax=grid(4)
    for i,c in enumerate(coh):
        title(ax[i],'ab'[i]+'   '+lab[i]+' frequency and impact')
        if 'af_avi' not in d or d['af_avi'].query("scope=='autosomes' and cohort==@c and scored>=20").empty:pending(ax[i],'Mean AVI PHRED by log AF\nfor ALT1, ALT2 and ALT3');continue
        for r in range(1,4):
            z=d['af_avi'];z=z[(z.cohort==c)&(z.scope=='autosomes')&(z['rank']==r)&(z.scored>=20)].sort_values('geo_af')
            if z.empty:continue
            ax[i].plot(z.geo_af,z.mean_PHRED,marker='o',ms=3,lw=1.3,label='ALT'+str(r),c=colors[r-1])
            ax[i].fill_between(z.geo_af.to_numpy(float),z.ci_low.to_numpy(float),z.ci_high.to_numpy(float),color=colors[r-1],alpha=.14)
        ax[i].set(xscale='log',xlabel='Allele frequency',ylabel='Mean AVI PHRED');legend(ax[i],3)
    title(ax[2],'c   Mean AVI in genomic windows')
    forest(ax[2],['Low','High'],both(avi.query("sensitivity=='exclude_mask'"),'region',['AVI_mean_avi_low','AVI_mean_avi_high'],'oe'),'Multi-ALT observed / expected',1)
    title(ax[3],'d   Similarity to ALT1')
    z=v.query("design=='two_observed_ALT' and readout=='PHRED'")
    forest(ax[3],['Direct','Calibrated'],both(z,'metric',['selected_minus_alternative','excess_selected_score_over_context_null']),'Difference in similarity × 1,000',mult=1000)
    if 'rank_effects' in d:
        modern(d,ax)
    done(2)
    f,ax=grid(4);title(ax[0],'a   Genetic coordinates and age');cloud(ax[0],pan,False)
    title(ax[1],'b   Ancient sampling through time')
    pc=d['S1_pca_counts'];pc=pc[(pc.cohort=='ancient')&(pc.age_from_bp<10000)]
    ax[1].bar(pc.age_from_bp/1000+.5,pc.n_plotted,width=.86,color=teal);ax[1].set(xlim=(10,0),xlabel='Millennia before present',ylabel='Genomes')
    title(ax[2],'c   ERV1 tail nucleotides')
    z=support.query("family=='ERV1' and partition=='tail'").set_index('role').loc[['primary','secondary','additional']]
    for j,r in enumerate(z.itertuples()):
        pct=r.HQ_exact_ALT/r.catalog_ALT*100
        ax[2].bar(j,pct,width=.63,color=colors[j]);ax[2].text(j,pct+.6,f'{int(r.HQ_exact_ALT):,}',ha='center',fontsize=9)
    ax[2].set(xticks=range(3),xticklabels=['ALT1','ALT2','ALT3'],ylim=(0,19),ylabel='High-quality match (%)')
    title(ax[3],'d   Autosomal temporal panel')
    if 'epoch_rank' not in d:pending(ax[3],'Fixed-panel frequency change\nby modern AF rank')
    else:
        u=d['epoch_rank'].copy();u['tot']=u.af*u.loci
        for rank,z in u.groupby('rank'):
            s=z.groupby('epoch').sum(numeric_only=True);v0=100*s.tot/s.loci
            ax[3].plot(9.5-np.arange(10),(v0-v0.loc[9]).values[::-1],marker='o',ms=3,label=f'ALT{rank}',color=colors[int(rank)-1])
        ax[3].set(xlim=(10,0),xlabel='Millennia before present',ylabel='Change since oldest bin (pp)');legend(ax[3])
    if 'rank_effects' in d:
        ancient_panel(d,ax[2])
    done(3)
    f,ax=grid()
    title(ax[0],'a   Endogenous retroviral repeats')
    families=['ERV1','ERVK','ERVL','ERVL-MaLR'];mz=ann.query("sensitivity=='exclude_mask'")
    forest(ax[0],families,both(mz,'region',families,'oe'),'Observed / expected',1)
    title(ax[1],'b   Archaic ancestry maps')
    maps=['Altai.2013','Denisova.2013','Altai','Chagyr','Denisova25','Denisova3','Vindija']
    forest(ax[1],['1KG Altai','1KG Denisova','YGB Altai','YGB Chagyr','YGB Den. 25','YGB Den. 3','YGB Vindija'],both(mz,'region',['archaic:'+k for k in maps],'oe'),'Observed / expected',1);done('S9' if 'rank_effects' in d else 4)
    q0=q.query("membership_scope=='nonoverlap_main'");e1=q0[q0.family=='ERV1'];u=e1.query("partition=='tail' and role=='secondary'")
    parts=['head','body','tail','short_element'];partlab=['Head','Body','Tail','Short']
    regions=['all','C','E','N','SE','SW'];score='Difference in slope (pp per 1,000 yr)'
    f,ax=grid(4);title(ax[0],'a   Matched ERV1 panels')
    forest(ax[0],partlab,[(label,stats(e1[(e1.region=='all')&(e1.role==k)],'partition',parts)) for label,k in [('ALT1','primary'),('ALT2','secondary')]],score,mult=100)
    title(ax[1],'b   ERV1 tail ALT2 by region')
    forest(ax[1],['Pooled',*regions[1:]],[('',stats(u,'region',regions))],score,mult=100,cols=[pink])
    title(ax[2],'c   Sources of uncertainty')
    forest(ax[2],['People','Chr. deletion','Equal regions'],[('',diag.iloc[:3][['estimate','ci_low','ci_high']].values)],score,mult=100)
    title(ax[3],'d   ERV1 and control slopes')
    if 'erv1_arms' not in d or not d['erv1_arms'].query('max_age==10000').status.eq('estimated').all():pending(ax[3],'Separate slopes in the same people\nat the same matched loci')
    else:
        z=d['erv1_arms'];forest(ax[3],['ERV1','Control','Difference'],[('',stats(z[z.max_age==10000],'contrast',['case_mean','control_mean','paired_difference']))],'Slope (pp per 1,000 yr)',mult=100)
    done(5)
    f,ax=grid()
    for i,c in enumerate(coh):
        title(ax[i],'ab'[i]+'   '+lab[i])
        z=t['TableS1'];z=z[(z.target==c)&(z.threshold==[1,0][i])].sort_values('multi_pct')
        ax[i].barh(z.population,z.multi_pct,color=[pink if k=='ALL' else teal for k in z.population]);ax[i].set_xlabel('Positions with ≥2 ALT alleles (%)')
    done('S1')
    f,ax=grid()
    for i,k in enumerate(['pool_only_pct','reversed_pct']):
        title(ax[i],['a   Pooling only','b   AF rank reversal'][i])
        for j,c in enumerate(coh):
            z=p[(p.target==c)&(p.chrom!='all_chromosomes')]
            ax[i].scatter(np.arange(len(z)),z[k],s=17,color=C[j],label=lab[j],marker=['o','s'][j])
        ix=[0,4,9,14,19,22,23];ax[i].set(xticks=ix,xticklabels=['1','5','10','15','20','X','Y'],xlabel='Chromosome',ylabel='Eligible positions (%)');ax[i].legend(loc='lower left',frameon=False)
    done('S2')
    f,ax=grid()
    for i,b in enumerate(['2-5','21+']):
        title(ax[i],['a   Partner AC of 2–5','b   Partner AC of 21 or more'][i])
        z=d['sampling'];z=z[(z.partner_AC_band==b)&(z.rarer_AC<=5)].sort_values('rarer_AC')
        for j,k in enumerate(['observed_fraction','expected_high']):
            ax[i].plot(z.rarer_AC,100*z[k],marker='o',color=[pink,teal][j],label=['Observed','Null upper bound'][j])
        ax[i].set(xlabel='Rarer allele count',xticks=range(1,6),ylabel='Pooling only (%)',ylim=(0,79));legend(ax[i])
    done('S3')
    f,ax=grid()
    for i,pp in enumerate(['ALL','AFR']):
        title(ax[i],'ab'[i]+'   '+pp+' anchors')
        z=h.query("design=='extremes' and measure=='RD_vs_first' and population==@pp")
        forest(ax[i],['0.01%','0.03%','0.1%'],[(l,stats(z[z.endpoint==k],'extra_AF_cutoff',[.0001,.0003,.001])) for l,k in [('One extra','exactly_one'),('Both extra','both')]],'Difference per 100,000 anchors')
    done('S4')
    f,ax=grid()
    for i,name in enumerate(['two_observed_ALT','three_observed_ALT']):
        title(ax[i],['a   ALT2 at two-ALT sites','b   ALT3 at three-ALT sites'][i])
        z=v[(v.design==name)&(v.metric=='excess_selected_score_over_context_null')]
        forest(ax[i],['PHRED','Raw AVI','Splicing'],both(z,'readout',['PHRED','RAW','SPLICE']),'Calibrated excess × 1,000',mult=1000)
    done('S5')
    f,ax=grid()
    for i,k in enumerate(['low','high']):
        title(ax[i],['a   Low windows','b   High windows'][i])
        keys=['mean_avi','sd_site_mean','mean_alt_range','mean_abs_gradient','high_fraction','low_fraction']
        forest(ax[i],['Mean','Site s.d.','ALT range','Gradient','High fraction','Low fraction'],both(avi.query("sensitivity=='exclude_mask'"),'region',['AVI_'+x+'_'+k for x in keys],'oe'),'Observed / expected',1)
    done('S6')
    f,ax=grid()
    for i,k in enumerate(['pc1','pc2']):
        title(ax[i],'ab'[i]+'   '+k.upper()+' by date')
        z=pan[(pan.cohort=='ancient')&(pan.age_bp<10000)]
        g=z.groupby(z.age_bp//1000)[k];x=np.arange(10)+.5
        ax[i].fill_between(x,g.quantile(.05).values,g.quantile(.95).values,alpha=.18,color=teal,label='5th–95th percentile')
        ax[i].plot(x,g.median().values,color=teal,marker='o',ms=4,label='Median')
        ax[i].set(xlim=(10,0),xlabel='Millennia before present',ylabel=k.upper());legend(ax[i])
    done('S7')
    f,ax=grid()
    for i,role in enumerate(['primary','secondary']):
        z=epoch[epoch.role==role];u=z[z.cohort=='ancient'].sort_values('start_bp');m=z[z.cohort=='modern'].iloc[0]
        title(ax[i],'ab'[i]+'   ERV1 tail ALT'+str(i+1)+f'  ·  {int(m.n_fixed_contrasts):,} nucleotides')
        x=u.start_bp/1000+.5
        ax[i].fill_between(x.values,100*u.ci_low.values,100*u.ci_high.values,color=C[i],alpha=.15)
        ax[i].plot(x,100*u.mean_AF,marker='o',ms=4,color=C[i])
        ax[i].scatter(-.65,100*m.mean_AF,c=gold,marker='D',s=24);ax[i].axvline(0,color=light)
        ax[i].set(xlim=(10,-1.25),xticks=[10,8,6,4,2,-.65],xticklabels=['10','8','6','4','2','Modern'],xlabel='Millennia before present',ylabel='Mean AF (%)')
    done('S8')
    if 'rank_effects' not in d:
        f,ax=grid()
        for i,k in enumerate(['ERV1','ERVK']):
            title(ax[i],'ab'[i]+'   '+k+' second ALT')
            z=q0.query("region=='all' and family==@k and role=='secondary'")
            order=[s for s in parts if s in set(z.partition)]
            forest(ax[i],[s.title().split('_')[0]+' ('+str(int(z[z.partition==s].n_fixed_pairs.iloc[0]))+')' for s in order],[('',stats(z,'partition',order))],score,mult=100,cols=[C[i]])
        done('S9')
    if 'turnover_flow' in d:
        from turnover import figure
        figure(d,out)
        return
    f,ax=grid();title(ax[0],'a   Equal weight across regions')
    forest(ax[0],['All five','Omit C','Omit E','Omit N','Omit SE','Omit SW'],[('',diag.iloc[2:8][['estimate','ci_low','ci_high']].values)],score,mult=100,cols=[pink])
    title(ax[1],'b   Regional sample sizes')
    z=e1.query("partition=='tail' and role=='secondary' and region!='all'").set_index('region').loc[regions[1:]]
    ax[1].bar(z.index,z.n,color=teal);ax[1].set_ylabel('Complete cases');ax[1].set_xlabel('Region');done('S10')


if __name__=='__main__':
    import sys
    graphic(*[pd.read_table(Path(sys.argv[1])/(x+'.tsv')) for x in ('S1_pca_points','T1_scan_counts','S24_herv_time_models')],sys.argv[2])
