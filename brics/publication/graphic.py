"""Graphical abstract. The helix is an illustration. All quantities are regenerated."""
from pathlib import Path
from functools import lru_cache
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

TRAITS=('height','ldl','t2dm')
NAMES=('Height','LDL cholesterol','Type 2 diabetes')
NAVY='#123448'; TEAL='#00796F'; CLAY='#B64826'; GREY='#465E6C'
COLS=('#21668E',CLAY,TEAL)
def report(root,t,file):
    base=Path(root)/'controls'/t
    idx=pd.read_csv(base/'index.tsv',sep='\t')
    r=idx.loc[idx.filename.eq(file),'path']
    if len(r)!=1: raise ValueError(f'{t}: expected one {file} in controls index')
    return base/r.iloc[0]

@lru_cache(None)
def read(root,t,i,s):
    return pd.read_excel(Path(root)/'paper'/t/f'Fig{i}.out.xlsx',s)

def helix(ax):
    """Schematic of regional aggregation on a helix, built entirely from vector primitives.
    The rungs and segmented backbones use the same phase at each longitudinal coordinate.
    This is a schematic, not a physical model of DNA or the number/length of study blocks.
    """
    from matplotlib.patches import Polygon
    from matplotlib.colors import to_rgb
    ax.set(xlim=(-1.7,101.7),ylim=(-15.9,15.9));ax.set_aspect('equal');ax.axis('off')
    def phase(x):return 4*np.pi*x/100+.56
    def centre(x,s):return np.array([x,s*9.25*np.cos(phase(x))])
    def tint(c,k):return np.clip(np.array(to_rgb(c))*k,0,1)
    # Base-pair rungs. Each half meets at the axis.
    for x in np.arange(1.25,100,2.5):
        for s in (1,-1):
            y=centre(x,s)[1]
            ax.plot([x,x],[0,y],lw=1.25,color='#A7C8D1' if s==1 else '#C4D8DA',zorder=.05)
    colors=[['#0B6175','#128281','#108F8B','#0A7480','#319C93'],
            ['#C4542C','#D96C37','#E08A3C','#D56B32','#C95734']]
    for j,s in enumerate([1,-1]):
        for i in range(40):
            a=2.5*i+.07;b=2.5*(i+1)-.07;m=(a+b)*.5
            depth=s*np.sin(phase(m));order=5+depth*3
            w=1.56+.22*depth
            def end(x):
                slope=-s*9.25*np.sin(phase(x))*4*np.pi/100
                norm=np.array([-slope,1])/np.hypot(slope,1.)
                return centre(x,s)+norm*w,centre(x,s)-norm*w
            l,u=end(a);r,v=end(b)
            shift=np.array([.45,-.84])
            c=colors[j][i%5]
            def poly(pts,col,z,edge,lw=.32):
                ax.add_patch(Polygon(pts,closed=True,edgecolor=edge,facecolor=col,linewidth=lw,joinstyle='round',zorder=z))
            poly([u,v,v+shift,u+shift],tint(c,.60),order,'white',.25)
            poly([r,r+shift,v+shift,v],tint(c,.75),order+.001,'white',.25)
            poly([l,r,v,u],tint(c,1+.09*depth),order+.002,'white',.43)
            poly([l,r,.81*r+.19*v,.81*l+.19*u],tint(c,1.19),order+.003,'none',0)

def abstract(root,out,dpi=360):
    out=Path(out);out.mkdir(exist_ok=True,parents=True)
    plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'text.color':NAVY})
    f=plt.figure(figsize=(9,8.45),facecolor='white')
    def label(x,y,s,sz=10,c=NAVY,b=False,ha='left'):
        f.text(x,y,s,fontsize=sz,color=c,fontweight='bold' if b else 'normal',ha=ha,va='center')
    def line(x,y,u,v,c='#B9CBCF',w=.75):
        f.add_artist(Line2D([x,u],[y,v],linewidth=w,color=c,transform=f.transFigure))
    label(.045,.951,'BRICS',26,NAVY,True)
    label(.229,.954,'Block re-weighted continuous shrinkage',15,TEAL,True)
    line(.045,.913,.955,.913)
    a=f.add_axes([.034,.696,.56,.2]);a.axis('off')
    helix(a)
    label(.624,.864,'2,356 LD blocks',16,NAVY,True)
    for i,s in enumerate(['Keep the same PRS-CS weights.', 'Sum variant scores within blocks.', 'Learn a correction for each block.']):
        label(.625,.811-i*.039,s,10.2,GREY)
    line(.045,.677,.955,.677)
    label(.045,.643,'How concentrated are the regional scores?',13,NAVY,True)
    label(.045,.605,'Share of summed block-score variance in the ten largest blocks',10.4,GREY)
    data=[]
    for j,(t,title,col) in enumerate(zip(TRAITS,NAMES,COLS)):
        d=read(root,t,1,'ranked_blocks').sort_values('rank')
        if len(d)!=2356: raise ValueError('The paper requires the consensus 2,356-block map')
        x=.048+.313*j
        label(x,.559,title,10.8,NAVY,True)
        label(x+.268,.559,f'{100*d.iloc[9].cumulative_share:.1f}%',12,col,True,'right')
        a=f.add_axes([x,.428,.268,.101])
        a.plot(d['rank'],d.cumulative_share,color=col,lw=1.8)
        a.fill_between(d['rank'].values,0,d.cumulative_share.values,color=col,alpha=.09)
        a.scatter([10],[d.iloc[9].cumulative_share],color=col,s=21,zorder=4)
        a.vlines(10,0,d.iloc[9].cumulative_share,linestyle=':',color=col,linewidth=.8)
        a.set(xscale='log',xlim=(1,2356),ylim=(0,1.03))
        a.set_xticks([1,10,100,2356],['1','10','100','2,356'])
        a.set_yticks([]);a.minorticks_off()
        for k in ('left','right','top'):a.spines[k].set_visible(False)
        a.spines['bottom'].set_color('#BDD1D2');a.tick_params(labelsize=8,colors=GREY,length=2)
        p=read(root,t,2,'performance').query("ancestry=='ALL'").set_index('method')
        m='auroc' if t=='t2dm' else 'r2'
        scores=pd.read_csv(report(root,t,'predictability.discrimination.tsv'),sep='\t').query("stratum=='ALL'").set_index('score')
        data.append([t,'AUC' if t=='t2dm' else 'R²',p.loc['single.global',m],p.loc['single.regional',m],
                     scores.loc['negative_count','auc'],d.iloc[9].cumulative_share,p.loc['single.regional','n_evaluable']])
    label(.5,.364,'Cumulative share by number of blocks, ranked within each trait',9,GREY,False,'center')
    line(.045,.335,.955,.335);line(.574,.31,.574,.103)
    label(.045,.303,'Trait prediction',13,NAVY,True)
    label(.045,.268,'Compare predictions in the same UK Biobank participants.',9,GREY)
    label(.045,.241,'Trait and metric',9,GREY)
    label(.37,.241,'Global',9,GREY,True,'right');label(.533,.241,'BRICS',9,TEAL,True,'right')
    label(.614,.303,'Profile matching (ABM)',12.5,NAVY,True)
    label(.614,.268,'Count similar training profiles.',9,GREY)
    label(.614,.241,'Low count as a flag for high error (AUC)',8.7,GREY)
    for j,(_,metric,v0,v1,abm,*_) in enumerate(data):
        y=.204-j*.048
        label(.045,y,('Height','LDL-C','Diabetes')[j]+'  '+metric,10)
        label(.37,y,f'{v0:.4f}',10,GREY,False,'right')
        label(.408,y,'→',11,GREY)
        label(.533,y,f'{v1:.4f}',10.8,TEAL,True,'right')
        label(.614,y,NAMES[j],10)
        label(.955,y,f'{abm:.3f}',10.5,CLAY,True,'right')
    line(.045,.074,.955,.074)
    retained=pd.read_csv(out/'source_data/Figure3.csv').query("scenario=='drop_top10'").set_index('trait')
    pct=[f"{retained.loc[t,'retention']:.0%}" for t in TRAITS]
    label(.50,.038,f'After removing the top ten blocks, {pct[0]}, {pct[1]} and {pct[2]} of the gains remained.',10.8,TEAL,True,'center')
    f.savefig(out/'brics_GraphicalAbstract.pdf',dpi=dpi)
    f.savefig(out/'brics_GraphicalAbstract.png',dpi=dpi)
    plt.close(f)
    pd.DataFrame(data,columns=['trait','metric','global','BRICS','low_count_error_auc','top10_share','n']).to_csv(out/'brics_GraphicalAbstract.csv',index=False)
if __name__=='__main__':
    import sys
    abstract(Path(sys.argv[1]),Path(sys.argv[2]))
