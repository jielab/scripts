"""The observation plane is PC1 by PC2. The third coordinate is recorded age."""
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
if __name__=='__main__':
    import sys
    graphic(*[pd.read_table(Path(sys.argv[1])/(x+'.tsv')) for x in ('S1_pca_points','T1_scan_counts','S24_herv_time_models')],sys.argv[2])
