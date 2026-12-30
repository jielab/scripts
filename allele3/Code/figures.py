"""Publication artwork. Coordinates for the page are in points from the upper left."""
from pathlib import Path
import sys, os
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt, colors as mc
from matplotlib.patches import Rectangle, Polygon, Circle, Wedge, PathPatch, FancyArrowPatch
from matplotlib.path import Path as MP
from matplotlib.collections import LineCollection
from matplotlib.ticker import FuncFormatter
from matplotlib import patheffects as pe
from matplotlib.font_manager import fontManager
mpl.rcdefaults()
font='Liberation Sans' if any(ff.name=='Liberation Sans' for ff in fontManager.ttflist) else 'DejaVu Sans'
mpl.rcParams.update({'font.family':font,'font.size':7.5,'axes.labelsize':8,'xtick.labelsize':7,'ytick.labelsize':7,'axes.linewidth':.58,'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#92A7B3','axes.labelcolor':'#1A364A','text.color':'#142C3B','xtick.color':'#3A5567','ytick.color':'#3A5567','xtick.major.size':2.2,'ytick.major.size':2.2,'xtick.major.width':.58,'ytick.major.width':.58,'text.parse_math':False,'figure.facecolor':'white','axes.axisbelow':True})
ink='#142C3B';gray='#436074';line='#CDDCE2';frost='#F1F6F7'
blue='#1067A0';red='#D64C26';green='#007F73';purple='#7447A1';gold='#D79410';ref='#497971'
roles=['REF','ALT1','ALT2','ALT3'];palette=[ref,blue,red,purple]
periods=['oldest','early','middle','recent','modern'];ages=['8–10','5–8','2–5','0–2','Today']
tc=['#66348C','#3959AB','#038984','#DA871B','#C33E49']
groups=['EUR–AFR','EUR–EAS','Ancient'];gc=['#156998','#008475','#CF5126'];bands=['1–2%','2–5%','>5%']
bc=['#CCE0EF','#5FADAD','#114D74'];freq=['<1%','1–<5%','5–<20%','20–<50%','≥50%']
def mix(c,p,d='white'):return (1-p)*np.array(mc.to_rgb(d))+p*np.array(mc.to_rgb(c))
def cmap(cols):return mc.LinearSegmentedColormap.from_list('x',cols)
sea=cmap(['#EDF5F4','#ABDCD5','#419C9F','#1D627E','#142F57'])
div=cmap(['#1D5696','#78B8DA','#F6F8F8','#F6AE7C','#C33D28'])
def nn(s):return str(s).replace('-','−')
def new(w,h):
 global F,L,W,H
 W,H=w,h;F=plt.figure(figsize=(w/72,h/72))
 L=F.add_axes([0,0,1,1]);L.set(xlim=(0,W),ylim=(H,0));L.axis('off')
 return F
def ax(x,y,w,h,g=''):
 a=F.add_axes([x/W,1-(y+h)/H,w/W,h/H])
 if g:a.grid(axis=g,c=line,lw=.45,alpha=.8)
 return a
def tx(x,y,v,sz=7.5,c=ink,b=0,ha='left',**kw):
 return L.text(x,y,v,fontsize=sz,color=c,fontweight='bold' if b else 'normal',ha=ha,va='center',zorder=18,**kw)
def title(x,y,k,v,sz=9.2):
 if k:tx(x,y,k,11.2,ink,1)
 tx(x+(14 if k else 0),y,v,sz,ink,1)
def seg(x,y,X,Y,c=line,lw=.68,**kw):L.plot([x,X],[y,Y],c=c,lw=lw,**kw)
def rect(x,y,w,h,c,ec='none',lw=.45,**kw):L.add_patch(Rectangle((x,y),w,h,fc=c,ec=ec,lw=lw,**kw))
def dot(x,y,r,c,ec='none',lw=.5,**kw):L.add_patch(Circle((x,y),r,fc=c,ec=ec,lw=lw,**kw))
def key(x,y,c,s,sz=7.4):
 dot(x,y,2.8,c);tx(x+6,y,s,sz,gray)
def arrow(x,y,X,Y,c=gray,lw=1.2,size=7):
 L.add_patch(FancyArrowPatch((x,y),(X,Y),arrowstyle='-|>',shrinkA=0,shrinkB=0,mutation_scale=size,fc=c,ec=c,lw=lw,zorder=5))
def curve(x,y,x1,y1,a=.45,vert=True):
 if vert:return [(x,y),(x,y+(y1-y)*a),(x1,y1-(y1-y)*a),(x1,y1)]
 return [(x,y),(x+(x1-x)*a,y),(x1-(x1-x)*a,y1),(x1,y1)]
def flow(x,y,X,Y,w,w1,c,v=True,al=1.,lw=0,ec='white',z=2):
 co=curve(x,y,X,Y,vert=v)+curve(X+(w1 if v else 0),Y+(0 if v else w1),x+(w if v else 0),y+(0 if v else w),vert=v)
 L.add_patch(PathPatch(MP(co+[co[0]],[1,4,4,4,2,4,4,4,79]),facecolor=c,edgecolor=ec,lw=lw,alpha=al,zorder=z))
def ring(x,y,r,thick,v,c,bg='#E3ECEF'):
 L.add_patch(Wedge((x,y),r,0,360,width=thick,fc=bg,ec='none'))
 L.add_patch(Wedge((x,y),r,-90,-90+v*3.6,width=thick,fc=c,ec='none'))
def axesOff(a):
 for sp in a.spines.values():sp.set_visible(False)
 a.tick_params(length=0)
def matrix(a,data,cmap0,lo,hi,rows,cols,fmt='.1f',size=7.1,txtvals=None):
 mat=np.asarray(data,dtype=float)
 a.imshow(mat,cmap=cmap0,aspect='auto',interpolation='nearest',vmin=lo,vmax=hi)
 a.set_xticks(np.arange(len(cols)),cols);a.set_yticks(np.arange(len(rows)),rows)
 a.xaxis.tick_top();axesOff(a)
 for j in np.arange(.5,len(rows),1):a.axhline(j,c='white',lw=1)
 for i in np.arange(.5,len(cols),1):a.axvline(i,c='white',lw=1)
 for (j,i),v in np.ndenumerate(mat):
  if not np.isfinite(v):continue
  co=cmap0(np.clip((v-lo)/(hi-lo),0.,1.))
  s=nn(format(v,fmt)) if txtvals is None else str(txtvals[j][i])
  a.text(i,j,s,ha='center',va='center',color=ink if np.dot(co[:3],[.28,.58,.14])>.61 else 'white',fontsize=size)
def pca(d,x,y,w,h):
 q=d['PCA']
 a=ax(x,y,w,h);a.set(xlim=(-.16,1.13),ylim=(-.20,1.13));a.axis('off')
 def pt(u,v,z):return np.array([.68*u+.33*v,.073-.174*u+.23*v+.769*z])
 def edge(p,r,cl='#CDDBE2',lw=.42):a.plot(*np.array([pt(*p),pt(*r)]).T,c=cl,lw=lw,zorder=0)
 for box,cl in [([(0,0,0),(1,0,0),(1,1,0),(0,1,0)],'#E9F1F3'),([(0,0,0),(0,1,0),(0,1,1),(0,0,1)],'#F2F6F8'),([(0,1,0),(1,1,0),(1,1,1),(0,1,1)],'#F8FAFB')]:
  a.add_patch(Polygon([pt(*r) for r in box],fc=cl,lw=.5,ec=line,zorder=-2))
 for t in [0,2,4,6,8,10]:
  edge((0,0,t/10),(0,1,t/10));edge((0,1,t/10),(1,1,t/10))
  a.annotate(str(t),pt(0,0,t/10),(-4,0),textcoords='offset points',va='center',ha='right',size=7,color=gray)
 for i in [-.15,-.05,.05]:
  u=(i+.18)/.31;edge((u,0,0),(u,1,0));edge((u,1,0),(u,1,1))
  a.annotate(nn(i),pt(u,0,0),(0,-6),textcoords='offset points',ha='center',va='center',fontsize=6.5,color=gray)
 for i in [-.2,-.1,0,.1]:
  v=(i+.23)/.37;edge((0,v,0),(1,v,0));edge((0,v,0),(0,v,1))
  a.annotate(nn(i),pt(1,v,0),(4,-2),textcoords='offset points',ha='left',va='center',fontsize=6.5,color=gray)
 a.text(-.135,.47,'Age (kyr BP)',rotation=90,va='center',ha='center',fontsize=7.8)
 a.text(.32,-.158,'PC1',rotation=-12,ha='center',fontsize=7.6)
 a.text(.982,-.090,'PC2',rotation=27,ha='center',fontsize=7.6)
 u=(q.pc1.values+.18)/.31;v=(q.pc2.values+.23)/.37;z=q.age_bp.values/10000
 gps=np.where(q.cohort.eq('modern'),4,3-np.searchsorted([.2,.5,.8],z,side='right'))
 for i in (4,3,2,1,0):
  j=gps==i; a.scatter(*pt(u[j],v[j],z[j]),s=[6.3,3.2,2.4,2.1,4.1][i]*(w/220)**1.2,fc=tc[i],alpha=[.95,.70,.45,.4,.65][i],lw=0,zorder=7-i)
 assert np.array_equal(np.bincount(gps),d['TimeOrder'].n_people)
def band_data(d):
 q=d['ModernFrequency'].query("subset=='band' and study=='cross'")
 return [q[q.peer==g].sort_values('cut') for g in ('AFR','EAS')]+[d['AncientFrequency'].query("subset=='band' and cut!='5minus1'").sort_values('cut')]
def example(d,x,y,w,h):
 data=d['ScreenedSites'].query("rsid1=='rs1146384'").iloc[0]
 z=np.array([[data[p+'_'+base+'_pct'] for base in ['ALT1','ALT2']] for p in ['early','middle','recent']])
 unit=h/48
 side=w*.196
 def loc(i):return x+i*(w-side)/2
 for i in range(3):
  ys=y+h-np.array([z[i].sum(),z[i,1],0])*unit;xx=loc(i)
  for j,c in enumerate([blue,red]):
   top=ys[j];ht=ys[j+1]-top
   rect(xx,top,side,ht,c,zorder=4)
   tx(xx+side/2,top+ht/2,f'{z[i,j]:.2f}',6.35 if ht<7 else 7.1,'white',1,'center')
   if i>0:flow(loc(i-1)+side,prev[j],xx,top,prev[j+1]-prev[j],ht,mix(c,.47),False)
  tx(xx+side/2,ys[0]-8,f'{z[i].sum():.2f}%',7.7,ink,1,'center')
  tx(xx+side/2,y+h+10,ages[i+1],7.4,gray,0,'center')
  prev=ys
from sankey import layout,col,pale
def skey(x,y,sz=8,step=52):
 for k,v in enumerate(['REF*','ALT1','ALT2']):
  rect(x+k*step,y-3.4,6.8,6.8,col[k])
  tx(x+k*step+10,y,v,sz,col[k],1)
def drawflow(g,panel,x,y,w,h,bh,gap,lean,inner,sz=7.2,nums=True,tag=False,side=False):
 n,e,block=layout(g['graphs'][panel],x,y,w,h,bh,gap,lean,inner)
 for i,k,r,u,a,b,c,d,v,cnt in e:
  cross=r!=u
  flow(a,b,c,d,v,v,col[k] if cross else pale[k],al=(.86 if cross else .83),lw=0,z=3 if cross else 1)
 for (i,r,k),(left,yy,ww,num) in n.items():
  if num:
   rect(left,yy-bh/2,ww,bh,col[k],zorder=7)
   if nums and ww>sz*(.56*len(f'{num:,}')+.4):tx(left+ww/2,yy,f'{num:,}',sz*.94,'white',1,'center')
 for i,r,a,b in block:
  if i==0:
   tx((a+b)/2,y-bh*.5-sz*1.32,['1st','2nd','3rd'][r]+('  ·  highest' if r==0 and tag else ''),sz*1.05,ink,1,'center')
 for i in range(5):
  xx=x+lean*i/4
  yy=y+h*i/4
  tx(xx-sz*.98,yy,ages[i],sz*1.04,tc[i],1,'right')
  if i==0:tx(xx-sz*.98,y-bh*.5-sz*1.32,'kyr BP',sz*.92,gray,0,'right')
  if side and i<4:
   a=g['summary'].loc[g['summary'].panel==panel].iloc[i]
   cx=x+w-lean+lean*(i+.5)/4+21
   cy=yy+h/8
   tx(cx,cy-4.8,str(int(a.any_pair_reverses_to_next)),11,ink,1,'center')
   tx(cx,cy+6.2,'sites',7.2,gray,0,'center')
def siteplot(g,idx,x,y,w,h,bh,sz=8.3):
 # Each node is one fixed identity, ordered by its frequency in this period.
 rank=g['rank'][idx];p=g['f'][idx];bases=g['t'].loc[idx,['ref','ALT1','ALT2']].tolist()
 gap=w*.074;bw=(w-2*gap)/3
 def loc(i,k):return x+rank[i,k]*(bw+gap)
 for i in range(4):
  for k in range(3):
   cross=rank[i,k]!=rank[i+1,k]
   flow(loc(i,k),y+i*h/4+bh/2,loc(i+1,k),y+(i+1)*h/4-bh/2,bw,bw,col[k] if cross else pale[k],al=.65 if cross else .82,z=2)
 for i in range(5):
  yy=y+i*h/4
  tx(x-8,yy,ages[i],sz,tc[i],1,'right')
  for k in range(3):
   st=loc(i,k)
   rect(st,yy-bh/2,bw,bh,col[k],zorder=5)
   tx(st+bw/2,yy,f'{bases[k]}  {p[i,k]:.1f}%',sz,'white',1,'center')
 for k in range(3):
  tx(x+bw/2+k*(bw+gap),y-bh/2-sz*1.25,['1st','2nd','3rd'][k],sz,ink,1,'center')
 tx(x-8,y-bh/2-sz*1.25,'kyr BP',sz*.92,gray,0,'right')
def example_index(g):
 v=g['t']
 return v.index[(v.chrom=='chr11')&(v.pos==6892926)][0]
def freqtable(g,x,y,w,dy,sz):
 s=g['summary'].query('panel=="all"')
 xx=[x+t*w for t in [.10,.31,.54,.75,.944]]
 for k,name in enumerate(['kyr BP','People','REF*','ALT1','ALT2']):tx(xx[k],y,name,sz,ink if k<2 else col[k-2],1,'center')
 for j,(_,q) in enumerate(s.iterrows()):
  yy=y+(j+1)*dy
  if j%2==0:rect(x,yy-.5*dy,w,dy,'#F2F6F8')
  for i,v in enumerate([ages[j],f'{q.people:,d}',f'{q.mean_REFstar_pct:.2f}',f'{q.mean_ALT1_pct:.2f}',f'{q.mean_ALT2_pct:.2f}']):
   tx(xx[i],yy,v,sz,tc[j] if i==0 else gray if i==1 else col[i-2],i>=2,'center')
def check_scope(g):
 counts=[len(g['t']),g['groups']['strict'].sum(),g['groups']['switch'].sum(),g['sites'].return_to_initial_order.sum()]
 if counts!=[3456,3381,659,167]:raise ValueError("The article annotations refer to the December 2026 panel. Check the input release before reusing them.")
 idx=example_index(g)
 if list(g['t'].loc[idx,['ref','ALT1','ALT2']])!=['G','C','A'] or not np.array_equal(g['rank'][idx,:,2],[0,2,2,2,2]):
  raise ValueError('Example site has changed. Check the release.')
def poster(d):
 g=d['sw']
 f=new(912,735)
 tx(20,27,'Allele rank changes over 10,000 years',22,ink,1)
 tx(21,53,'Each ribbon follows one nucleotide at the same genomic positions. Its width counts sites. Colour preserves identity as rank changes.',10,gray)
 skey(693,28,10,67)
 seg(20,71,891,71)
 title(19,92,'a','All 3,456 sites',12)
 tx(33,111,'Equal frequencies share a rank. Each site contributes three paths.',8.8,gray)
 drawflow(g,'all',58,147,305,143,10,13,27,.29,7.6,True)
 title(19,319,'b','Site means across the same 3,456 positions (%)',10.7)
 freqtable(g,19,341,343,16.8,8.7)
 seg(382,85,382,436)
 title(398,92,'c','Enlarged view of the 659 sites that changed order',12)
 tx(412,111,'Brighter ribbons cross ranks. Pale ribbons retain rank. Counts at right give sites that changed order.',8.6,gray)
 drawflow(g,'switch',442,147,414,277,13,19,66,.36,8.35,True,True,True)
 seg(19,452,891,452)
 title(19,473,'d','Three bases exchange ranks at rs1463177',11)
 tx(33,493,'GRCh38 chr11:6,892,926      G (REF*)     C (ALT1)     A (ALT2)',8.9,gray)
 siteplot(g,example_index(g),58,526,305,124,13,8.65)
 title(398,473,'e','Which changes would an endpoint comparison miss?',11)
 tx(412,494,'Among 3,381 sites with distinct frequencies in all five samples',9,gray)
 # Hierarchical flows. Begin with strict ordering at every sample.
 st=g['sites'];strict=st.unique_all_five.sum();zoom=st.strict_switch_panel.sum();back=st.return_to_initial_order.sum();stay=strict-zoom
 left=413;yt=516;ratio=433/strict
 for start,count,off,c in [(0,stay,0,'#56758C'),(stay,zoom,14,'#7B49A4')]:
  a=left+start*ratio;b=a+off
  rect(a,yt,count*ratio,6,c)
  flow(a,yt+6,b,yt+41,count*ratio,count*ratio,mix(c,.48))
  rect(b,yt+41,count*ratio,7,c)
 tx(left+6,yt+23,f'{stay:,} retained the same order',9.6,ink,1)
 tx(left+stay*ratio+21,yt+23,f'{zoom} switched',8.9,'#482961',1)
 for j,(v,desc,subv) in enumerate([(back,'returned to the starting order','An endpoint comparison misses these sites.'),(zoom-back,'ended in a different order','Their earliest and latest ranks differ.')]):
  a=left+j*241
  tx(a,594,str(v),19,'#73419D' if not j else ink,1)
  tx(a,616,desc,9.7,ink,1)
  tx(a,635,subv,8.6,gray)
 tx(412,657,f'At {st.unchanged_leader_among_switches.sum()} of the {zoom} sites, the most frequent base stayed the same throughout.',9.1,ink,1)
 seg(20,678,891,678)
 tx(20,695,'REF* is the residual 1 − ALT1 − ALT2. It represents REF if no other allele contributes. None of the nine measured ALT3 sites overlaps this panel.',9,gray)
 tx(20,713,'The 659-site view excludes 75 sites with equal frequencies in at least one period and 2,722 with constant order. These are cross-sectional comparisons.',9,gray)
 return f
def ga(d):
 g=d['sw']
 f=new(788,556)
 tx(17,24,'What a single allele frequency misses',21,ink,1)
 tx(17,48,'Allele frequencies and changes in rank across 10,000 years of human history',11,gray)
 seg(17,65,770,65)
 title(17,82,'','West Eurasian genetic variation',11.5)
 tx(17,100,'13,891 ancient and 503 present-day individuals',8.8,gray)
 pca(d,11,112,275,217)
 skey(36,347,9.1,70)
 tx(17,367,'REF* is the remainder after counting ALT1 and ALT2.',8.2,gray)
 tx(17,381,'It equals REF if no other allele contributes.',8.2,gray)
 title(311,82,'','Where do the same bases rank in each sample?',11.5)
 tx(311,100,'Of 3,456 sites, 3,381 had distinct frequencies at all five dates. The 659 that changed order are shown.',8.8,gray)
 drawflow(g,'switch',345,142,388,193,12,19,47,.32,8.1,True,True,True)
 tx(311,362,'Ribbon width counts sites. Brighter ribbons change rank. Counts at right give sites switching.',8.45,gray)
 tx(311,380,'167 of the 659 sites returned to their original order by the present day.',9.25,ink,1)
 seg(17,397,770,397)
 title(17,416,'','A falls from first to third at rs1463177',10.6)
 siteplot(g,example_index(g),54,446,219,93,10.5,7.55)
 title(311,416,'','Composition accounts for more variation at higher frequencies',10.6)
 tx(311,435,'Smallest frequency among both alternatives and the residual',8.3,gray)
 key(314,467,ink,'Outer ring    >5%',8.3);key(314,485,'#9FB5C4','Inner ring    1–2%',8.3)
 tx(311,510,'Coloured fractions give',8,gray);tx(311,522,'the composition share.',8,gray)
 for i,(a,c) in enumerate(zip(band_data(d),gc)):
  x=490+i*111;y=489
  ring(x,y,34,7,a.value.iloc[-1],c);ring(x,y,25,5,a.value.iloc[0],'#9FB5C4')
  tx(x,y-5,f'{a.value.iloc[-1]:.1f}%',10.2,c,1,'center')
  tx(x,y+7,f'{a.value.iloc[0]:.1f}%',8.2,gray,0,'center')
  tx(x,y+45,groups[i],8.7,c,1,'center')
 return f
def one(d):
 f=new(520,508)
 title(7,11,'a','Genetic coordinates and sample age')
 title(221,11,'b','Frequency ranks at 659 sites that changed order')
 pca(d,4,40,201,184)
 skey(250,30,7.5,54)
 drawflow(d['sw'],'switch',245,62,265,152,9.4,13,32,.22,7.1,True)
 tx(221,240,'Width counts sites. Brighter ribbons change rank.',7.55,gray)
 tx(221,254,'REF* is the residual after counting ALT1 and ALT2.',7.55,gray)
 for j,k in enumerate(ages):
  xx=14+j*40
  tx(xx,236,k,7.25,tc[j],1,'center')
  tx(xx,249,f"{d['TimeOrder'].n_people.iloc[j]:,}",7,ink,0,'center')
 tx(91,263,'Individuals by period (kyr BP)',7.2,gray,0,'center')
 seg(7,278,512,278)
 title(7,295,'c','Distributions at 3,456 paired sites')
 key(29,312,blue,'ALT1');key(81,312,red,'ALT2');tx(235,312,'log scale',7.2,gray,0,'right')
 a=ax(48,332,186,135)
 xx=np.linspace(-1.42,2.,240)
 for j,t in enumerate(periods):
  for k,c in enumerate((blue,red)):
   v=d['TimeFrequencies'].loc[d['TimeFrequencies'].role==roles[k+1],t+'_pct'].to_numpy()
   z=gaussian_kde(np.log10(v[v>0]),bw_method=.19)(xx)
   a.fill_between(xx,4-j,4-j+z*.8,color=mix(c,.54),alpha=.73,lw=0,zorder=j*4+k)
   a.plot(xx,4-j+z*.8,c=c,lw=.85,zorder=j*4+k+1)
  a.axhline(4-j,c=line,lw=.45,zorder=-1)
 a.set_yticks(range(5),ages[::-1]);a.set_xticks([-1,0,1,2],['0.1','1','10','100'])
 a.set(ylim=(-.1,5.05),xlim=(-1.45,2.07),xlabel='Nonzero allele frequency (%)')
 a.spines[['bottom','left']].set_visible(False);a.tick_params(length=0)
 title(264,295,'d','Modern frequency and early detection')
 tx(265,312,'Early support in both oldest samples',7.5,gray)
 co=d['Fig4_CarrierBasis'].query("rank==2 and support=='same_rank'").groupby('band').joint.agg(['sum','size'])
 for j,bn in enumerate(['1e-4','1e-3','1e-2','ge5e-2']):
  v=co.loc[bn];cent=292+j*61
  ring(cent,361,24,5.3,100*v['sum']/v['size'],red)
  tx(cent,361,f"{100*v['sum']/v['size']:.1f}%",8,ink,1,'center')
  tx(cent,327,['<0.1%','0.1–<1%','1–<5%','≥5%'][j],7.25,gray,1,'center')
  tx(cent,397,f"{v['sum']:,}/{v['size']:,}",7.0,gray,0,'center')
 title(264,423,'e','Detection at equal sample size')
 v=d['Fig4_Rarefaction'].query('AF_band=="all"').set_index('epoch').loc[periods]
 a=ax(339,449,170,37)
 matrix(a,100*v[['raw','equal_n']].values.T,sea,35,100,['Observed','143 people'],ages,'.1f',7.1)
 tx(389,499,'ALT2 bases with at least five carriers (%)',7.3,gray,0,'center')
 return f
def draw(source,derived,folder,dpi=450,only=None):
 folder.mkdir(exist_ok=True,parents=True)
 d={p.stem:pd.read_csv(p) for f in (source,derived) for p in f.glob('*.csv')}
 from sankey import compute,explorer
 d['sw']=compute(source,derived)
 check_scope(d['sw'])
 explorer(d['sw'],source,folder/'Sankey.html')
 for k,fn in plots.items():
  if only and k not in only:continue
  fig=fn(d)
  fig.savefig(folder/(k+'.png'),dpi=dpi,metadata={'Software':'allele3 | GRCh38'})
  plt.close(fig);print(k,flush=True)
plots={'Graphical_Abstract':ga,'Fig1':one}
def two(d):
 f=new(520,497)
 title(7,12,'a','Position counts and detection thresholds')
 title(274,12,'b','Two alternatives seen only after pooling')
 tx(21,29,'Positions with at least the indicated number of ALTs',7.5,gray)
 q=d['S1_Census']
 for g,(nm,lb,sel) in enumerate([('gnomad','gnomAD',['1','2','5','10']),('allofus','All of Us',['>0','0.001','0.01','0.1'])]):
  v=q[q.target==nm];n=v[['R1','R2','R3']].to_numpy(); yy=48+g*114
  tx(21,yy,lb,8.7,ink,1)
  tx(25,yy+14,['Copies','AF (%)'][g],7,gray)
  for j,clr in enumerate(palette[1:]):
   cx=96+60*j;tx(cx,yy,['ALT1','ALT2','ALT3'][j],7.7,clr,1,'center')
   tx(cx,yy+14,f'{n[0,j]/1e6:.2f} M',8,ink,1,'center')
   for k,nr in enumerate(n[:,j]):
    cy=yy+33+19*k
    if not j:tx(43,cy,sel[k],7.3,gray,0,'right')
    pc=100*nr/n[0,j]
    co=mix(clr,.055+np.log10(1+pc)*.465)
    rect(cx-29,cy-9,58,18,co)
    tx(cx,cy,('100' if k==0 else f'{pc:.2f}'.rstrip('0').rstrip('.'))+'%',7.35,'white' if pc>=14 else ink,k==0,'center')
  if g==0:seg(20,yy+103,248,yy+103)
 tx(288,29,'Observed minus upper expectation (pp)',7.5,gray)
 mat=d['Strata'].pivot(index='rarer_AC',columns='partner_AC_band',values='excess_over_upper')[['1','2-5','6-20','21+']].values*100
 a=ax(318,68,187,170)
 matrix(a,mat,sea,0,23,list(range(1,11)),['1','2–5','6–20','≥21'],'.1f',7.5)
 a.set_ylabel('Rarer ALT count')
 tx(410,45,'Partner ALT count',7.7,gray,1,'center')
 tx(295,253,'White space marks impossible count pairs.',7.2,gray)
 for j,v in enumerate([1,6,11,16,21]):
  rect(312+j*38,263,37,13,sea(v/23));tx(330+j*38,269,v,7.25,'white' if v>11 else ink,0,'center')
 seg(7,288,512,288)
 title(7,304,'c','Reversals at the same position in two catalogues')
 tx(21,321,'Both alternatives reach 0.1% in each group. A reversal requires a twofold lead in opposite groups.',7.7,gray)
 q=d['Fig1_Transfer'].query('fold==2 and cut==0.001').set_index('peer')
 for i,k in enumerate(['AFR','EAS']):
  v=q.loc[k]; xx=22+253*i;cl=gc[i]
  tx(xx,342,groups[i],8.7,cl,1)
  tx(xx+208,342,f'{int(v.shared):,} pairs assessed',7.4,gray,0,'right')
  pct=v.same/v.gnomad_flip;ht=79;X=xx+130
  flow(xx+6,359,X,353,ht*pct,ht*pct,mix(cl,.58),False)
  flow(xx+6,359+ht*pct,X,371+ht*pct,ht*(1-pct),ht*(1-pct),'#B9C9D1',False)
  rect(xx,359,6,ht,cl)
  rect(X,353,5,ht*pct,cl);rect(X,371+ht*pct,5,ht*(1-pct),'#8396A4')
  tx(xx+66,383,f'{100*pct:.1f}%',15,ink,1,'center')
  tx(xx+66,401,'same order change',7,ink,0,'center')
  tx(X+12,377,f'{int(v.same):,}',11,cl,1);tx(X+12,391,'Reproduced',7.6,gray)
  tx(X+12,439,f'{int(v.gnomad_flip-v.same):,}',9.5,ink,1);tx(X+12,451,'Other',7.4,gray)
  tx(xx,453,f'{int(v.gnomad_flip):,} reversals',8.1,ink,1)
  tx(xx,470,'gnomAD',7.9,gray);tx(X,470,'All of Us',7.9,gray)
  seg(xx+40,470,X-8,470)
 tx(20,487,'Stream widths are scaled within each comparison. Both group definitions and samples can differ across resources.',7.1,gray)
 return f
def three(d):
 f=new(520,480)
 title(7,12,'a','Composition across the frequency spectrum')
 tx(21,29,'Small dots show autosomes. Diamonds show pooled estimates with 95% intervals.',7.65,gray)
 b=band_data(d);ch=d['Chromosomes'].query("subset=='band'")
 for i in range(3):
  left=45+158*i;tx(left+65,47,groups[i],8.7,gc[i],1,'center')
  a=ax(left,59,132,162,'y')
  if i<2:
   p=['AFR','EAS'][i];cc=ch[ch.peer==p].pivot(index='chrom',columns='cut',values='share').values
  else:
   q=d['RankSites'].copy()
   val=np.minimum.reduce([q.middle_ALT1_pct,q.middle_ALT2_pct,100-q.middle_ALT1_pct-q.middle_ALT2_pct])
   q['bin']=np.searchsorted([2,5],val)
   r=q.groupby(['chrom','bin'])[['within','total']].sum()
   cc=(100*r.within/r.total).unstack('bin').values
  c=gc[i]
  for j,z in enumerate(b[i].itertuples()):
   vals=cc[:,j];gx=np.linspace(vals.min(),vals.max(),100);den=gaussian_kde(vals)(gx)
   a.fill_betweenx(gx,j-.065-den*.31/den.max(),j-.065,color=mix(c,.41),ec=c,lw=.65)
   xs=np.zeros(22)
   for u in np.argsort(vals,kind='stable'):
    for step in (.073,.153,.233,.313,.393):
     if not np.any((np.abs(vals-vals[u])<1.75)&(np.abs(xs-step)<.055)&(xs>0)):xs[u]=step;break
    if xs[u]==0:xs[u]=.4
   a.scatter(j+xs,vals,s=11,fc=c,alpha=.74,lw=.3,ec='white',zorder=3)
   a.errorbar(j,z.value,[[z.value-z.lo],[z.hi-z.value]],fmt='D',color=ink,ecolor=ink,lw=1.25,ms=5.1,mew=.5,mec='white',capsize=2.7,zorder=8)
   tx(left+22+j*44,246,f'{z.value:.1f}%',8.6,c,1,'center')
   tx(left+22+j*44,258,f'{int(z.n):,}',7.2,gray,0,'center')
  a.axhline(50,c=gray,ls=(0,(2,2)),lw=.75)
  a.set(ylim=(0,82),xlim=(-.5,2.5),xticks=range(3),xticklabels=bands,yticks=[0,20,40,60,80])
  if i==0:a.set_ylabel('Composition share (%)')
  else:a.set_yticklabels([]);a.tick_params(axis='y',length=0);a.spines['left'].set_visible(False)
  a.tick_params(axis='x',labelsize=7.5)
  assert (cc.min()>=0 and cc.max()<=82), (cc.min(),cc.max())
 tx(38,246,'Share',7.25,ink,1,'right');tx(38,258,'Sites',7.25,gray,0,'right')
 seg(7,273,511,273)
 title(7,290,'b','Consistency across autosomes')
 title(273,290,'c','What increases with frequency?')
 tx(21,307,'Highest minus lowest band (pp)',7.4,gray)
 tx(286,307,'Mean cross-product per site, by band',7.4,gray)
 v=d['ChromosomeDifferences'].pivot(index='chrom',columns='peer',values='difference').reindex(['chr'+str(i) for i in range(1,23)])
 a=ax(50,324,189,119,'both')
 a.plot([0,35],[0,35],c=gray,ls=':',lw=.8)
 a.scatter(v.AFR,v.EAS,fc=(*mc.to_rgb(blue),.15),s=54,ec=blue,lw=.85,zorder=4)
 a.set(xlim=(0,34),ylim=(0,42),ylabel='EUR–EAS (pp)',xlabel='EUR–AFR (pp)',xticks=[0,10,20,30])
 for j,(p,q0) in enumerate(zip(v.AFR,v.EAS)):
  if j+1 in [22,4]:
   a.annotate(str(j+1),(p,q0),xytext=(6,-2),textcoords='offset points',weight='bold',color=ink,size=7.3,zorder=6)
 tx(61,336,'22 / 22',11,green,1);tx(61,349,'positive in both',7.2,gray)
 a=ax(323,328,168,111,'both')
 for i,c in enumerate(gc[:2]):
  q=b[i];p=q.A_per_site.values;r=q.B_per_site.values
  for j in [0,1]:
   a.annotate('',(p[j+1],r[j+1]),(p[j],r[j]),arrowprops=dict(arrowstyle='-|>',color=c,lw=1.5,mutation_scale=8,shrinkA=2.5,shrinkB=4))
  for j,m in enumerate(['o','s','D']):
   a.scatter(p[j],r[j],marker=m,s=40,c=c,ec='white',lw=.7,zorder=4)
   a.annotate(bands[j],(p[j],r[j]),xytext=([(-1,-11),(4,-11),(-6,2)],[(5,-1),(-4,6),(4,6)])[i][j],textcoords='offset points',ha='right' if i==0 and j!=1 else 'left',size=7.2,c=c)
 a.set(xlim=(.14,.239),ylim=(.017,.206),xlabel='Sum product',ylabel='Composition product',xticks=[.14,.16,.18,.20,.22])
 key(334,318,gc[0],groups[0],7);key(407,318,gc[1],groups[1],7)
 return f
def four(d):
 f=new(520,459)
 title(7,12,'a','The frequency bands contribute unequal amounts of variation')
 tx(21,30,'Width gives the band’s weight in the total product. The darker area gives the composition component.',7.65,gray)
 b=band_data(d)
 for i,c in enumerate(gc[:2]):
  x=25+i*252;w=209;y=82;h=111;v=b[i]
  tx(x,49,groups[i],9,c,1);tx(x+w,49,f"Overall   {100*(v.B_per_site*v.n).sum()/(v.T_per_site*v.n).sum():.2f}%",8.3,ink,1,'right')
  width=(v.T_per_site*v.n).values; widths=width/width.sum()
  l=x
  for j,(p,r) in enumerate(zip(widths,v.itertuples())):
   ww=p*w;cx=l+ww/2
   rect(l,y,ww,h,mix(c,.12),ec='white',lw=.9)
   rect(l,y+h*(1-r.value/100),ww,h*r.value/100,mix(c,.8+.09*j),ec='white',lw=.9)
   tx(cx,y-18,bands[j],6.7 if p<.12 else 7.7,ink,1,'center')
   tx(cx,y-7,f'{100*p:.1f}%',6.7 if p<.12 else 7.45,gray,0,'center')
   tx(cx,y+h*(1-r.value/200),f'{r.value:.1f}',6.55 if p<.12 else 8.8,'white',1,'center')
   if j==2:tx(cx,y+26,'Sum',8,c,1,'center')
   l+=ww
  tx(x+w/2,206,'Numbers inside bands give composition share (%)',7.35,gray,0,'center')
 seg(7,220,512,220)
 title(7,237,'b','Standardizing both comparisons')
 title(291,237,'c','Catalogue agreement')
 tx(21,254,'EUR–EAS minus EUR–AFR (pp)',7.4,gray)
 tx(305,254,'Uncentred cosine above 1%',7.4,gray)
 v=d['BandDecomposition'].set_index('term')
 tot,mix0,rem=[v.loc[k] for k in ['overall','band_weights','within_bands']]
 ring(77,325,51,15,mix0.value/tot.value*100,green,purple)
 tx(77,318,f'{tot.value:.2f} pp',11,ink,1,'center')
 tx(77,333,'overall gap',7.6,gray,0,'center')
 for j,r in enumerate([mix0,rem]):
  y=283+j*58;c=[green,purple][j]
  key(148,y,c,['Band weights','Within bands'][j],8.2)
  tx(154,y+15,f'{r.value:.2f} pp',10.7,c,1)
  tx(154,y+29,nn(f'95% CI   {r.lo:.2f} to {r.hi:.2f}'),7.4,gray)
 tx(24,398,'Observed weights',7.6,gray,1);tx(164,398,'Common weights',7.6,gray,1)
 for i,p in enumerate(['AFR','EAS']):
  a=d['ModernFrequency'].query("cut==0.01 and peer==@p and subset=='cumulative' and study=='cross'").iloc[0]
  y=416+17*i;tx(24,y,groups[i],7.7,gc[i],1);tx(88,y,f'{a.value:.2f}%',9,ink,1)
  arrow(129,y,175,y,mix(gc[i],.65))
  tx(188,y,f"{v.at['common_weights_'+p,'value']:.2f}%",9,ink,1)
 a=ax(351,291,149,126,'x')
 con=d['CatalogueCosines'].query("cut==0.01 and subset=='cumulative'")
 for j,k in enumerate(['merged','within','total']):
  for i,p in enumerate(['AFR','EAS']):
   r=con.query('peer==@p and metric==@k').iloc[0]
   a.errorbar(r.value,2-j+.13-.26*i,xerr=[[r.value-r.lo],[r.hi-r.value]],fmt=['o','s'][i],ms=5,lw=1.4,color=gc[i],mec='white',mew=.55,capsize=2)
 a.set(yticks=[0,1,2],yticklabels=['Total','Composition','Sum'],xlim=(.958,1.002),ylim=(-.4,2.4),xlabel='Weighted cosine',xticks=[.96,.97,.98,.99,1.0])
 a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
 key(340,274,gc[0],groups[0]);key(427,274,gc[1],groups[1])
 return f
plots.update(Fig2=two,Fig3=three,Fig4=four)
def five(d):
 f=new(520,506)
 title(7,12,'a','Where the two alternatives sit in the spectrum')
 title(308,12,'b','A change without a rank switch')
 tx(21,29,'Middle-period frequencies at 2,793 sites',7.6,gray)
 q=d['RankSites'];v=d['FigS3_All'].query("pos==85454027 and chrom=='chr1'").iloc[0]
 a=ax(12,37,276,232)
 a.axis('off');a.set_aspect('equal');a.set(xlim=(-.06,1.06),ylim=(-.085,.95))
 def project(x,y):return np.array([x+.5*y,np.sqrt(.75)*y])
 a.add_patch(Polygon(np.array([project(0,0),project(0,1),project(1,0)]),fc='#F6F9FA',ec=gray,lw=.6))
 for h in np.arange(.2,1,.2):
  for u,vv in [((h,0),(h,1-h)),((0,h),(1-h,h)),((0,1-h),(1-h,0))]:
   a.plot(*np.array([project(*u),project(*vv)]).T,c=line,lw=.48)
  a.text(h,-.031,f'{h:.0%}',ha='center',va='center',fontsize=6.8,c=gray)
  a.text(.5*h-.018,.866*h,f'{h:.0%}',ha='right',va='center',fontsize=6.6,c=gray)
 p=q.middle_ALT1_pct.values/100;t=q.middle_ALT2_pct.values/100
 min0=np.minimum.reduce([p,t,1-p-t]);cl=np.searchsorted([.02,.05],min0)
 for j,c in enumerate(['#7B94AD','#318A91','#155080']):
  ix=cl==j;a.scatter(*project(p[ix],t[ix]),s=5,alpha=.47,fc=c,lw=0,zorder=3)
 a.plot([0,.75],[0,.4330127],ls=(0,(4,2)),lw=.8,c=gray,zorder=4)
 a.text(.489,.304,'Equal ALT frequencies',rotation=30,ha='center',fontsize=6.8,c=gray)
 a.text(.5,.905,'ALT2',size=8.2,weight='bold',color=red,ha='center')
 a.text(0,-.064,'Residual',size=8,weight='bold',color=ref,ha='center')
 a.text(1,-.064,'ALT1',size=8,weight='bold',color=blue,ha='center')
 u=project(v.middle_ALT1_pct/100,v.middle_ALT2_pct/100)
 a.scatter(*u,s=41,facecolor=red,edgecolor='white',lw=1,zorder=6)
 a.annotate('rs1146384',xy=u,xytext=(.202,.47),ha='right',fontsize=7.4,weight='bold',color=red,arrowprops=dict(arrowstyle='-',lw=.7,color=red),zorder=7)
 for j,c in enumerate(['#7B94AD','#318A91','#155080']):key(87+j*55,279,c,bands[j])
 tx(18,279,'Minimum AF',7.4,gray)
 tx(322,29,'rs1146384    /    chr1    /    G to C or A',7.6,gray)
 key(324,52,blue,'C  (ALT1)');key(393,52,red,'A  (ALT2)')
 example(d,325,77,171,104)
 tx(410,205,'Period (kyr BP)',7.45,gray,0,'center')
 for j,(tag,delta,c) in enumerate([('C',v.d1,blue),('A',v.d2,red),('Sum',v.net,ink)]):
  x=340+67*j
  tx(x,231,tag,8,c,1,'center');tx(x,248,nn(f'{delta:+.2f}'),11,c,1,'center')
 tx(405,267,'Change from early to recent (pp)',7.65,gray,0,'center')
 seg(7,294,512,294)
 title(7,311,'c','Changes in paired frequencies')
 title(275,311,'d','Composition within each subset')
 a=ax(47,349,190,121,'both')
 m=q.observed_order=='Order varies'
 for k,r,c in [(0,~m,blue),(1,m,red)]:
  a.scatter(q.d1[r],q.d2[r],s=[5,9][k],c=c,lw=0,alpha=[.22,.75][k],zorder=3+k)
 a.plot([-14,14],[14,-14],c=ink,lw=.7,ls='--',zorder=5)
 a.scatter(v.d1,v.d2,s=48,facecolor='none',ec=red,lw=1.3,zorder=6)
 a.set(xlabel='Change in ALT1 (pp)',ylabel='Change in ALT2 (pp)',xlim=(-20,20),ylim=(-14,14),xticks=[-20,-10,0,10,20])
 key(35,330,blue,'Same leader');key(109,330,red,'Both led');seg(163,330,178,330,ink,.8,ls='--');tx(182,330,'Fixed sum',7.05,gray)
 g=d['RankContribution'].query("metric=='composition_within_group'").set_index('group')
 a=ax(371,351,120,117,'x')
 keys=['All','Same order','Order varies','ALT1 leads by >5 pp','No screen']
 colors=[ink,blue,red,green,gray]
 for i,k in enumerate(keys):
  v0=g.loc[k];y=4-i;c=colors[i]
  a.plot([v0.lo,v0.hi],[y,y],lw=2.1,color=c)
  a.scatter(v0.estimate,y,s=30,fc=c,ec='white',lw=.6,zorder=4)
  a.text(71,y,f'{v0.estimate:.1f}',size=7.7,va='center',weight='bold',color=c)
 a.axvline(50,c=gray,ls='--',lw=.65)
 a.set(xlim=(35,77),ylim=(-.55,4.55),yticks=range(5),yticklabels=['No examples','ALT1 ahead >5 pp','Both led','Same leader','All sites'],xticks=[40,50,60,70],xlabel='Composition share (%)')
 a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
 tx(288,331,'The line marks equal expected components.',7.4,gray)
 return f
def six(d):
 f=new(520,499)
 title(7,12,'a','An observed ALT3 or an unused control')
 tx(21,29,'Example with G as the reference nucleotide',7.45,gray)
 for i,(ty,bases) in enumerate([('Three observed',['ALT1','ALT2','ALT3']),('Two observed',['ALT1','ALT2','Unused'])]):
  x=20+121*i;y=113
  tx(x+49,51,ty,8,ink,1,'center')
  dot(x+9,y,11,ref);tx(x+9,y,'G',10,'white',1,'center')
  for j,(s,c) in enumerate(zip(['C','A','T'],palette[1:])):
   yy=y+33*(j-1);miss=i==1 and j==2;clr=gray if miss else c
   arrow(x+20,y,x+44,yy,mix(clr,.75),.95,6)
   dot(x+56,yy,9.2,'white' if miss else c,clr,.8,linestyle='--' if miss else '-')
   tx(x+56,yy,s,9,clr if miss else 'white',1,'center');tx(x+70,yy,bases[j],7.6,clr,1)
 tx(20,174,'The unobserved candidate is scored in the same sequence.',7.25,gray)
 title(263,12,'b','Predicted impact by observed rank')
 tx(277,29,'Mean AVI PHRED at three-ALT sites',7.45,gray)
 t=d['Fig2_Gradient'].query("measure=='PHRED' and stratum=='all'")
 cvs=['gnomad','allofus'];lb=['gnomAD','All of Us']
 for j,(s,c) in enumerate(zip(roles[1:],palette[1:])):key(292+j*72,50,c,s)
 a=ax(333,63,163,91,'x')
 for i,k in enumerate(cvs):
  z=t.query("cohort==@k and design=='three_ALT'").set_index('contrast')
  vals=[z.loc['ALT2_minus_ALT1','right'],z.loc['ALT2_minus_ALT1','left'],z.loc['ALT3_minus_ALT1','left']]
  a.plot([min(vals),max(vals)],[1-i]*2,c=line,lw=2.1)
  for j,(m,c) in enumerate(zip(vals,palette[1:])):
   a.scatter(m,1-i,s=67,ec='white',lw=.8,c=c,zorder=3)
   a.text(m,1.23-i,f'{m:.3f}',fontsize=7.7,ha='center',color=c,weight='bold')
 a.set(yticks=[0,1],yticklabels=lb[::-1],xlim=(3.21,3.975),ylim=(-.32,1.6),xticks=[3.3,3.5,3.7,3.9])
 a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
 seg(7,189,512,189)
 title(7,207,'c','Do unused substitutions follow the score difference?')
 q=d['Fig2_Residual'].query("cohort in ['gnomad','allofus']")
 for i,k in enumerate(cvs):
  a=ax(47+i*160,249,123,83,'both')
  v=q.query('cohort==@k')
  a.plot([-.27,-.08],[-.27,-.08],c=gray,lw=.7,ls='--')
  for r in v.itertuples():
   prim=r.design=='clean'
   a.scatter(r.focal,r.unused,lw=.45,ec='white',s=57 if prim else 26,fc=red if prim else blue,zorder=6 if prim else 5)
  a.set(xlim=(-.26,-.08),ylim=(-.26,-.08),xticks=[-.25,-.2,-.15,-.1],yticks=[-.25,-.2,-.15,-.1],xlabel='Observed contrast')
  if not i:a.set_ylabel('Unused contrast')
  a.set_title(lb[i],fontsize=8,weight='bold',pad=6)
 key(23,222,red,'Primary');key(93,222,blue,'Alternative matching');seg(198,222,212,222,gray,.65,ls='--');tx(216,222,'Equality',7.3,gray)
 title(347,207,'d','Controlling for position')
 tx(360,223,'Remaining contrast (PHRED)',7.3,gray)
 for j,(lab,code) in enumerate([('Subtract unused','clean'),('Within position','paired')]):
  y=245+j*57;tx(360,y,lab,7.8,ink,1)
  for i,k in enumerate(cvs):
   v=(q if j==0 else t).query('cohort==@k and design==@code').iloc[0]
   tx(360,y+16+i*15,lb[i],7.1,gray)
   lo=411;fac=5200;yy=y+16+i*15
   seg(lo,yy,lo+65,yy,line,.7)
   seg(lo+fac*v.lo,yy,lo+fac*v.hi,yy,gc[i],1.55)
   dot(lo+fac*v.estimate,yy,2.9,gc[i],'white',.45);tx(510,yy,f'{v.estimate:.4f}',7.05,gc[i],1,'right')
 for j,n in enumerate(['0','.006','.012']):tx(411+31.2*j,346,n,6.8,gray,0,'center')
 seg(7,365,512,365)
 title(7,381,'e','Prevalence of additional bases in genomic contexts')
 tx(21,397,'Shared base at ≥0.01% in each catalogue',7.4,gray)
 v=d['Fig3_Context'].query("design in ['region','tract'] and measurement=='same_extra_1e4'").set_index('comparison')
 for i,k in enumerate(['ERVK','ERV1','ERVL-MaLR','ERVL','1kg_inside','ygb_inside']):
  r=v.loc[k+'_vs_outside'];x=52+81*i;pc=(r.ratio-1)*100
  c=red if pc>0 else blue
  tx(x,412,['ERVK','ERV1','ERVL-MaLR','ERVL','1KG tracts','YGB tracts'][i],7.8,ink,1,'center')
  dot(x,441,20.2,'#F3F6F8',line,.45)
  dot(x,441,np.sqrt(abs(pc))*4,mix(c,.46))
  tx(x,441,f'{r.ratio:.3f}',8.9,ink,1,'center')
  tx(x,472,nn(f'{pc:+.1f}%'),7.6,c,1,'center')
 tx(259,489,'Circle area gives the absolute departure from a matched rate ratio of 1. Ratios above 1 are orange.',7.1,gray,0,'center')
 return f
plots.update(Fig5=five,Fig6=six)
def sone(d):
 f=new(520,499)
 title(7,12,'a','Frequency agreement at 450 published leads')
 q=d['Reich_Windows'].dropna(subset=['local_pct']).copy()
 m=q.pivot(index='panel_id',columns='bp',values='error_pp')
 m=m.loc[m.abs().mean(axis=1).sort_values().index].iloc[:,::-1]
 tx(21,29,'Signed error in 4,050 windows (pp)',7.6,gray)
 a=ax(52,49,189,174)
 a.imshow(m.values,aspect='auto',interpolation='nearest',vmin=-.15,vmax=.15,cmap=div)
 a.set_xticks(range(9),[f'{t/1000:g}' for t in m.columns]);a.set_yticks([0,149,299,449],[1,150,300,450])
 a.set(xlabel='Window midpoint (kyr BP)',ylabel='Leads by mean absolute error')
 for j in range(1,9):a.axvline(j-.5,c='white',lw=.6)
 axesOff(a)
 for i in range(140):rect(67+i*1.11,257,1.15,5,div(i/139))
 for x,lb in zip([67,145,222],['≤−0.15','0','≥0.15']):tx(x,270,lb,6.9,gray,0,'center')
 title(264,12,'b','Recounted and published frequencies')
 a=ax(310,48,187,142,'both')
 x=q.published_approx_pct;y=q.local_pct
 a.scatter(x,y,s=5,alpha=.23,c=green,lw=0)
 a.plot([0,100],[0,100],ls=(0,(3,3)),color=ink,lw=.7)
 a.set(xlim=(-2,102),ylim=(-2,102),xticks=[0,25,50,75,100],yticks=[0,25,50,75,100],xlabel='Published estimate (%)',ylabel='Recounted frequency (%)')
 tx(320,68,f'{len(q):,} pairs',9,green,1);tx(320,81,'Same underlying resource',7.2,gray)
 tx(290,239,'Median of lead-specific errors¹',8.1,ink,1)
 tx(497,239,f'{m.abs().mean(axis=1).median():.3f} pp',10,green,1,'right')
 tx(290,253,'¹ Median over the 450 lead-specific mean absolute errors.',7.15,gray)
 tx(290,267,'Interquartile range    0.013–0.048 pp',7.4,gray)
 seg(7,282,512,282)
 title(7,297,'c','Examples from the published smoothed curves')
 key(311,297,blue,'Recounted AF');key(410,297,red,'Published curve')
 for i,r in enumerate(d['S3_Controls'].iloc[:6].itertuples()):
  z=d['FigS1_Comparison'].query('rsid==@r.rsid').sort_values('bp')
  a=ax(39+i%3*165,330+85*(i//3),121,55,'y')
  x=z.bp.to_numpy()/1000;y=z.local_pct.values;p=z.figure3_approx_pct.values
  a.fill_between(x,0,p,fc=mix(red,.17))
  a.plot(x,p,c=red,lw=1.2);a.scatter(x,y,c=blue,s=18,ec='white',lw=.45,zorder=3)
  a.set(xticks=[8,6,4,2,0],xlim=(9,0),ylim=(0,max(max(y),max(p))*1.15))
  a.set_title(r.display+'     '+r.rsid,fontsize=7.4,weight='bold',pad=4)
  if i%3==0:a.set_ylabel('AF (%)')
 tx(266,486,'Age (kyr BP)',7.4,gray,0,'center')
 return f
def stwo(d):
 f=new(520,465)
 title(7,12,'a','Paired selection statistics at 2,826 sites')
 keys=['chrom','pos','ref','ALT1','ALT2']
 z=d['Reich_PairAudit'].merge(d['Reich_JointTests'][keys+['both_testable']],on=keys,validate='1:1').query('both_testable==True')
 u,v=z.X1.abs().values,z.X2.abs().values
 a=ax(44,39,194,158)
 a.fill_between([0,5.45],5.45,13,color=mix(red,.085));a.fill_between([5.45,13],0,5.45,color=mix(blue,.09))
 a.hexbin(u,v,gridsize=32,bins='log',mincnt=1,cmap=cmap(['#BBCEDA','#6F9AAB','#165477',ink]),lw=.18,ec='white')
 for j,c in enumerate([blue,red]):
  m=(u>5.45) if j==0 else (v>5.45)
  a.scatter(u[m],v[m],s=26,fc=c,lw=.45,ec='white',zorder=5)
 a.axvline(5.45,ls='--',c=blue,lw=.8);a.axhline(5.45,ls='--',c=red,lw=.8)
 a.set(xlim=(-.15,13),ylim=(-.15,13),xlabel='ALT1 |X|',ylabel='ALT2 |X|')
 a.text(9.1,10.1,'0 both',size=9,weight='bold',ha='center')
 a.text(9.3,4,'8 ALT1 only',size=7.6,color=blue,weight='bold',ha='center')
 a.text(3.25,9.9,'4 ALT2\nonly',size=7.5,color=red,weight='bold',ha='center')
 title(265,12,'b','Sites above each threshold')
 tx(281,30,'Circle area gives the number of sites.',7.2,gray)
 t=d['Selection'].query("panel=='joint'")
 for j,(nm,c) in enumerate(zip(['ALT1 only','ALT2 only','Both'],[blue,red,purple])):
  tx(350+j*62,48,nm,7.6,c,1,'center')
  for i,vv in enumerate(t[['ALT1_only','ALT2_only','both']].iloc[:,j]):
   y=73+34*i;x=350+j*62
   if j==0:tx(312,y,'>'+str(t.threshold.iloc[i]).rstrip('0').rstrip('.'),7.5,gray,0,'right')
   dot(x,y,15.5*np.sqrt(vv/400),mix(c,.43))
   tx(x,y,f'{vv:,}',7.55,ink,1,'center')
 seg(7,235,512,235)
 title(7,252,'c','Temporal composition across filters')
 a=ax(103,283,144,143,'x')
 keys=['primary','no_chr6','joint_X_lt_3','no_screen','under95','all_nonMHC','midpoint','Hellinger_raw']
 z=d['Architecture'].query("metric=='within_share'").set_index('panel').loc[keys]
 a.axvspan(z.lo.iloc[0],z.hi.iloc[0],color=mix(green,.09));a.axvline(50,color=gray,ls=':',lw=.9)
 for j,r in enumerate(z.itertuples()):
  c=green if j<1 else blue
  a.plot([r.lo,r.hi],[j]*2,lw=1.5,c=c)
  a.scatter(r.estimate,j,marker='D' if j==0 else 'o',s=28,fc=c,ec='white',lw=.6,zorder=4)
 a.set(yticks=range(8),yticklabels=['Primary','No chr6','Both |X| <3','No examples','Sum <95%','Any order','Midpoint','Hellinger'],ylim=(7.5,-.6),xlim=(39.4,51),xlabel='Composition share (%)')
 a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
 title(266,252,'d','Support in the oldest sample')
 key(357,274,blue,'ALT1');key(421,274,red,'ALT2')
 v=d['Fig4_AncientMatched'].query('rank==2 and measure=="oldest_support"').set_index('design').loc[['gnomad','concordant_both','NFE_EUR','pooled_plus_NFE_EUR']]
 a=ax(350,292,149,134,'x')
 for j,r in enumerate(v.itertuples()):
  x,y=r.ALT1*100,r.later*100
  a.plot([y,x],[j]*2,c=gray,lw=1.4)
  for h,c,dx,ha in [(x,blue,1.35,'left'),(y,red,-1.35,'right')]:
   a.scatter(h,j,c=c,s=30,ec='white',lw=.65,zorder=4)
   a.text(h+dx,j,f'{h:.1f}',ha=ha,va='center',size=7.2,color=c,weight='bold')
 a.set(xlim=(43,77),ylim=(3.5,-.55),yticks=range(4),yticklabels=['gnomAD','Both pooled','NFE and EUR','All four'],xticks=[45,55,65,75],xlabel='Sites with early support (%)')
 a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
 return f
def sthree(d):
 f=new(520,490)
 title(7,12,'a','Opposing changes at 19 selected positions')
 title(301,12,'b','How precisely is the sum known?')
 key(99,31,blue,'ALT1');key(165,31,red,'ALT2')
 tx(318,31,'Shading marks the ±1 pp interval.',7.45,gray)
 z=d['ScreenedSites'].sort_values('max_sum',ascending=False)
 a=ax(87,49,149,243,'x');b=ax(319,49,177,243,'x')
 b.axvspan(-1,1,fc=mix(green,.14));b.axvline(0,c=gray,lw=.7)
 a.axvline(0,c=gray,lw=.7)
 for j,r in enumerate(z.itertuples()):
  y=49+(j+.5)*243/19
  tx(77,y,r.chrom[3:]+':'+str(r.pos),7,ink,r.pos==85454027,'right')
  tx(276,y,f'{r.max_sum:.2f}',7.2,green if r.max_sum>=95 else ink,j<5,'right')
  for v,c in [(r.d1,blue),(r.d2,red)]:
   a.annotate('',(v,j),(0,j),arrowprops=dict(arrowstyle='-|>',color=c,lw=1.1,shrinkA=0,shrinkB=0,mutation_scale=6.2))
  co=green if r.sum_95CI_inside_1pp else gray
  b.plot([r.sum_lo95,r.sum_hi95],[j,j],c=co,lw=1.05)
  b.scatter(r.net,j,fc=co,edgecolor='white',s=23,lw=.55,zorder=4)
 for v in (a,b):
  v.set(yticks=[],ylim=(18.5,-.5));v.spines['left'].set_visible(False);v.axhline(4.5,c=gray,lw=.65,ls='--')
 tx(270,36,'Max. sum (%)',7,gray,1,'center')
 a.set(xlim=(-14,14),xlabel='Frequency change (pp)',xticks=[-10,-5,0,5,10]);b.set(xlim=(-3.1,3.1),xlabel='Change in sum with 95% interval (pp)')
 seg(7,329,512,329)
 title(7,345,'c','The screen in the full panel')
 a=ax(47,370,181,88,'both')
 q=d['FigS3_All']
 a.axhspan(-1,1,color=mix(green,.14));a.axvline(5,ls='--',c=gray,lw=.75)
 for j,m in enumerate([~q.screen,q.screen]):
  a.scatter(np.minimum(q.d1[m].abs(),q.d2[m].abs()),q.net[m],s=[4,14][j],c=[blue,red][j],alpha=[.26,.9][j],lw=0,zorder=3+j)
 a.set(xlabel='Smaller absolute change (pp)',ylabel='Net change (pp)',xlim=(-.2,13),ylim=(-19,19))
 title(265,345,'d','Geometric expectation')
 x=d['Geometry'];x=x[(x.floor_pct==x.floor_pct.min())&(x.angles==x.angles.max())&(x.margin_pp<3)]
 for j,(l,c) in enumerate(zip(['Tolerance','Observed','Expected'],[gray,red,blue])):
  tx(306+77*j,370,l,7.7,c,1,'center')
 for j,r in enumerate(x.itertuples()):
  y=395+j*31
  tx(306,y,f'±{r.margin_pp:g} pp',7.8,gray,0,'center')
  for k,(v,c) in enumerate([(r.observed,red),(r.expected,blue)]):
   xx=383+77*k
   dot(xx,y,13*np.sqrt(v/33),mix(c,.34));tx(xx,y,(f'{int(v)}' if not k else f'{v:.1f}'),8,ink,1,'center')
 return f
plots.update(FigS1=sone,FigS2=stwo,FigS3=sthree)
def sfour(d):
 f=new(520,530)
 z=d['FrequencyLinks'];u=d['FrequencyMoves']
 for i,k in enumerate(['ALT1','ALT2']):
  x=7+257*i
  row=u.query("start=='oldest' and end=='modern' and role==@k").iloc[0]
  title(x,12,'ab'[i],k+' across frequency bands')
  tx(x+14,29,f"{int(row.different):,} of {int(row.n):,} sites ({100*row.different/row.n:.1f}%) changed band",7.8,palette[i+1],1)
  vals=z.query("start=='oldest' and end=='modern' and role==@k").pivot(index='band_from',columns='band_to',values='n').values
  a=ax(x+65,71,175,122)
  matrix(a,np.log10(vals+1),cmap([frost,mix(palette[i+1],.45),palette[i+1]]),0,3.25,freq,freq,txtvals=vals,size=7.7)
  a.set_ylabel('8–10 kyr BP')
  tx(x+154,47,'Present-day frequency',7.5,gray,1,'center')
  tx(x+64,206,f"{row.higher:,} higher",7.65,palette[i+1],1);tx(x+172,206,f"{row.lower:,} lower",7.65,gray,1)
 seg(7,220,511,220)
 title(7,237,'c','Both alternatives led at 375 sites')
 title(261,237,'d','All nine measurable ALT3 bases')
 tx(21,255,'Frequency gap at each observation (pp)',7.45,gray)
 q=d['TimeOrderSites'].query("order_class=='Both led'")
 vals=q[['oldest_unadjusted_pp','early_unadjusted_pp','middle_unadjusted_pp','recent_unadjusted_pp','modern_gap_pp']].values
 vals=vals[np.lexsort((vals[:,4],vals[:,0],-(np.sign(vals)@np.array([81,27,9,3,1]))))]
 a=ax(29,288,205,137)
 cmg=cmap([blue,'#92BBD5','#FAFAFA','#F3B790',red])
 a.imshow(vals,cmap=cmg,vmin=-8,vmax=8,aspect='auto',interpolation='nearest')
 a.set_xticks(range(5),ages);a.xaxis.tick_top();a.set_yticks([]);axesOff(a)
 for j in range(4):a.axvline(j+.5,c='white',lw=1.05)
 for j in range(180):rect(42+j,435,1.05,6,cmg(j/179))
 tx(42,452,'≤−8',7.25,blue,1);tx(132,452,'0',7.2,gray,0,'center');tx(222,452,'≥8',7.25,red,1,'right')
 tx(42,466,'ALT1 higher',7.2,blue,1);tx(222,466,'ALT2 higher',7.2,red,1,'right')
 tx(273,255,'Frequency (%) by GRCh38 position and alternative',7.4,gray)
 v=d['TimeFrequencies'].query("role=='ALT3'").sort_values('chrom',key=lambda col:col.str[3:].astype(int));vals=v[[w+'_pct' for w in periods]].values
 a=ax(337,288,170,154)
 labs=[f'{v.chrom[3:]}:{v.pos} {v.base}' for v in v.itertuples()]
 matrix(a,np.log10(1+vals),cmap([frost,'#C7B4D7',purple,'#40206B']),0,1.23,labs,ages,size=7.1,txtvals=[[f'{v:.2f}' for v in row] for row in vals])
 a.get_yticklabels()[3].set_fontweight('bold')
 a7=d['Fig4_ALT3'].query("chrom=='chr7' and pos==12509958").iloc[0]
 assert (a7.ref,a7.base,a7['rank'],a7.peer_rank,a7.NFE_rank,a7.EUR_rank)==('C','A',3,3,2,2)
 tx(278,461,'chr7:12,509,958   C to A',7.9,purple,1)
 tx(278,475,'Rank 3 in both pooled catalogues',7.4,gray)
 tx(278,487,'Rank 2 in their European groups',7.4,gray)
 seg(7,500,511,500)
 tx(12,514,'Periods are in kyr BP. The present-day comparator comprises 503 people. The panels have different ascertainment.',7.4,gray)
 return f
def sfive(d):
 f=new(520,489)
 q=d['RegionPairs']
 reg=['N','E','SE','SW','C']
 for i,k in enumerate(['early_middle','middle_recent']):
  v=q[q.period==k];xx=131+i*254;yy=119
  title(7+254*i,12,'ab'[i],['5–8 to 2–5 kyr BP','2–5 to 0–2 kyr BP'][i])
  tx(xx,31,'Median r = '+f'{v.r.median():.3f}',8,ink,1,'center')
  pts={lab:np.array([xx+81*np.sin(2*np.pi*j/5),yy-69*np.cos(2*np.pi*j/5)]) for j,lab in enumerate(reg)}
  for r in v.sort_values('r',key=abs).itertuples():
   a=pts[r.first];b=pts[r.second];col=green if r.r>=0 else red
   seg(*a,*b,mix(col,min(.94,.28+abs(r.r)*.9)),max(.45,abs(r.r)*8.5),solid_capstyle='round',ls='-' if r.r>=0 else (0,(2,1)),zorder=2)
  for s,(x,y) in pts.items():
   dot(x,y,11,ink,'white',1,zorder=10);tx(x,y,s,8,'white',1,'center')
 key(74,206,green,'Positive');key(129,206,red,'Negative')
 for i,mag in enumerate([.1,.4,.7]):
  x=237+64*i;seg(x,206,x+23,206,green,mag*8.5);tx(x+28,206,f'{mag:.1f}',7.4,gray)
 tx(424,206,'Absolute r',7.4,gray)
 seg(7,222,511,222)
 title(7,240,'c','Correlations for each region pair')
 v=q.pivot(index=['first','second'],columns='period',values='r')
 v=v.sort_values('early_middle',ascending=False)
 a=ax(52,281,127,157)
 matrix(a,v.values, cmap([red,'#F4C2AE','white','#88C4C0',green]),-.8,.8,[i+'–'+j for i,j in v.index],['First','Second'],'.3f',7.65)
 tx(19,259,'Change in the ALT2 minus ALT1 gap',7.2,gray)
 tx(20,452,'C, central     E, eastern     N, northern',7.1,gray)
 tx(20,465,'SE, southeastern     SW, southwestern',7.1,gray)
 title(207,240,'d','Composition shared across regions')
 tx(223,259,'Products with 95% intervals (standardized pp²)',7.3,gray)
 v=d['RegionalPartition'].query("floor==0.01 and metric=='composition'")
 for j,k in enumerate(['early_middle','middle_recent','early_recent']):
  v1=v[v.period==k].set_index('panel').loc[['primary','equal']+['omit_'+r for r in ['C','E','N','SE','SW']]]
  a=ax(277+j*81,285,65,142,'x')
  a.set_title(['First','Second','Full'][j],fontsize=7.8,weight='bold')
  for i,r in enumerate(v1.itertuples()):
   c=ink if i==0 else (red if r.estimate<0 else green)
   a.plot([r.lo,r.hi],[i,i],lw=1.65,c=c)
   a.scatter(r.estimate,i,s=25,fc=c,ec='white',lw=.5,zorder=4)
  if j==1:a.axvline(0,ls='--',lw=.75,c=gray)
  else:a.axvline(v1.estimate.iloc[0],ls=':',c=gray,lw=.6)
  a.set(ylim=(6.5,-.5),yticks=range(7),yticklabels=['Primary','Equal','Omit C','Omit E','Omit N','Omit SE','Omit SW'] if j==0 else [])
  a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
 tx(221,453,'Each interval uses its own horizontal scale.',7.1,gray)
 tx(221,466,'Full interval    5–8 to 0–2 kyr BP',7.1,gray)
 return f
plots.update(FigS4=sfour,FigS5=sfive)

plots["Sankey"]=poster
