"""Allele3 figure layouts. All read published numeric tables. No external styles or network."""
from pathlib import Path
import pandas as pd,numpy as np,os
from scipy.stats import t
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt, colors as mc
from matplotlib.patches import Polygon,Rectangle,PathPatch,Patch,Circle
from matplotlib.path import Path as MPath
from matplotlib.lines import Line2D

INK='#132D44';GRAY='#496075';LIGHT='#DBE5EB';BLUE='#20639C';TEAL='#008579';GOLD='#E5982B';ORANGE='#CB532E';PLUM='#87538E'
A='#2B70A3';B='#DE7038';DARK='#9F402C'
TIME=['#653C87','#3C65AC','#008C91','#D98429','#A5264A']
AGES=['8–10','5–8','2–5','0–2','Modern']
REG=['C','E','N','SE','SW']
CO=['gnomad','allofus']; LABEL=['gnomAD','All of Us']
KEY=['chrom','pos','ref','ALT1','ALT2']
def style():
 mpl.rcParams.update(mpl.rcParamsDefault)
 mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.labelsize':8,'xtick.labelsize':7.2,'ytick.labelsize':7.2,'axes.titlesize':9,'axes.titleweight':'bold','axes.edgecolor':'#90A4B4','text.color':INK,'axes.labelcolor':INK,'xtick.color':GRAY,'ytick.color':GRAY,'axes.linewidth':.65,'axes.spines.top':False,'axes.spines.right':False,'xtick.major.size':2.5,'ytick.major.size':2.5,'xtick.major.width':.55,'ytick.major.width':.55,'legend.frameon':False,'legend.fontsize':7,'figure.facecolor':'white','savefig.facecolor':'white','text.parse_math':False,'axes.unicode_minus':True})
def fig(h=6.8,w=7.15):
 return plt.figure(figsize=(w,h))
def ax(f,x,y,w,h,grid=False):
 a=f.add_axes([x,y,w,h])
 if grid:a.grid(axis='y',color=LIGHT,lw=.55);a.set_axisbelow(True)
 return a
def label(f,x,y,l,t):
 f.text(x,y,l,fontsize=12.5,fontweight='bold',va='center',ha='left')
 f.text(x+.035,y-.001,t,fontsize=8.9,fontweight='bold',va='center',ha='left')
def save(f,folder,name,dpi):
 f.savefig(folder/(name+'.png'),dpi=dpi,metadata={'Software':'Allele3 | Data figures'})
 plt.close(f)
def fmt(s):return (s[1:] if s.startswith('-') and float(s)==0 else s).replace('-','−')
def cm(cs):return mc.LinearSegmentedColormap.from_list('map',cs)
def matrix(a,z,rows,cols,cmap,vmin,vmax,form='.2f',font=7,diag=False):
 a.imshow(z,cmap=cmap,vmin=vmin,vmax=vmax,aspect='auto')
 a.set_xticks(range(len(cols)),cols);a.set_yticks(range(len(rows)),rows)
 a.tick_params(length=0,pad=4)
 for p in a.spines.values():p.set_visible(False)
 for i,row in enumerate(z):
  for j,item in enumerate(row):
   if not np.isfinite(item): continue
   col=cmap(np.clip((item-vmin)/(vmax-vmin),.0001,.9999))
   txt=fmt(format(item,form))
   c='white' if col[0]*.27+col[1]*.6+col[2]*.13<.56 else INK
   a.text(j,i,txt,va='center',ha='center',size=font,color=c)
 for v in np.arange(.5,len(rows)-.5):a.axhline(v,color='white',lw=1)
 for v in np.arange(.5,len(cols)-.5):a.axvline(v,color='white',lw=1)
def plain(a):
 a.set(xlim=(0,1),ylim=(0,1));a.axis('off')
def ribbon(a,x1,x2,y0,y1,h0,h1,color,alpha=.75):
 d=(x2-x1)*.47
 p=[(x1,y0),(x1+d,y0),(x2-d,y1),(x2,y1),(x2,y1+h1),(x2-d,y1+h1),(x1+d,y0+h0),(x1,y0+h0),(x1,y0)]
 a.add_patch(PathPatch(MPath(p,[1,4,4,4,2,4,4,4,79]),fc=color,ec='none',alpha=alpha))
def pca(a,d,small=False):
 # Parallel projection of PC1, PC2, and age in kyr BP. Original coordinates are neither clipped nor jittered.
 a.axis('off');a.set_xlim(-.06,1.07);a.set_ylim(-.135,1.035)
 def proj(x,y,t):
  u=(x+.18)/.31;v=(y+.23)/.37
  return .025+.645*u+.32*v,.103-.162*u+.226*v+.65*t/10
 def pt(x,y,t):return np.array(proj(x,y,t))
 def line(p,q,c='#CFDEE6',w=.53):
  a.plot(*np.array([pt(*p),pt(*q)]).T,color=c,lw=w,zorder=0)
 def face(ps,c):
  a.add_patch(Polygon([pt(*p) for p in ps],closed=True,ec=LIGHT,lw=.55,facecolor=c,zorder=-3))
 x0,x1=-.18,.13;y0,y1=-.23,.14
 face([(x0,y0,0),(x1,y0,0),(x1,y1,0),(x0,y1,0)],'#F0F5F7')
 face([(x0,y0,0),(x0,y1,0),(x0,y1,10),(x0,y0,10)],'#F6F9FA')
 face([(x0,y1,0),(x1,y1,0),(x1,y1,10),(x0,y1,10)],'#F2F6FA')
 fs=7.0 if not small else 8
 for z in [0,2,4,6,8,10]:
  line((x0,y0,z),(x0,y1,z));line((x0,y1,z),(x1,y1,z))
  a.annotate(str(z),pt(x0,y0,z),xytext=(-3,0),textcoords='offset points',va='center',ha='right',size=fs,color=GRAY)
 for x in [-.15,-.05,.05]:
  line((x,y0,0),(x,y1,0));line((x,y1,0),(x,y1,10))
  a.annotate(fmt(f'{x:g}'),pt(x,y0,0),xytext=(-1,-6),textcoords='offset points',ha='center',va='center',size=fs,color=GRAY)
 for y in [-.2,-.1,0,.1]:
  line((x0,y,0),(x1,y,0));line((x0,y,0),(x0,y,10))
  a.annotate(fmt(f'{y:g}'),pt(x1,y,0),xytext=(4,-4),textcoords='offset points',va='center',size=fs,color=GRAY)
 a.text(-.072,.434,'Age (kyr BP)',rotation=90,ha='center',va='center',size=fs+1)
 a.text(.32,-.112,'PC1',rotation=-12,ha='center',size=fs+1)
 a.text(.943,-.061,'PC2',rotation=26,ha='center',size=fs+1)
 x=d.pc1.values;y=d.pc2.values;z=d.age_bp.values/1000
 k=np.where(d.cohort=='modern',4,3-np.searchsorted([2,5,8],z,side='right'))
 for l,n in enumerate([4,3,2,1,0]):
  j=k==n
  a.scatter(*proj(x[j],y[j],z[j]),s=([3.1,1.7,1.85,3.3,6.0][l])*(1.22 if small else 1),alpha=[.65,.31,.37,.61,.84][l],linewidths=0,c=TIME[n],zorder=3+l)
def order_stats(z):
 d=z['Partition'].merge(z['FigS3_All'][KEY+['early_gap_pp','middle_gap_pp','recent_gap_pp','screen']],on=KEY,validate='1:1')
 if len(d)!=len(z['Partition']) or d.chrom.nunique()!=22:
  raise ValueError('Missing dated sites or chromosomes. Check Partition and FigS3_All.')
 if not pd.api.types.is_bool_dtype(d.screen): raise ValueError('Invalid screen flag')
 if not np.allclose(d.merged+d.within,d.total,atol=1e-5): raise ValueError('Frequency components disagree')
 gaps=d[['early_gap_pp','middle_gap_pp','recent_gap_pp']].to_numpy()
 if not np.isfinite(gaps).all():raise ValueError('Missing rank gaps')
 d['observed_order']=np.where((gaps<0).all(1),'ALT1 leads',np.where((gaps>0).all(1),'ALT2 leads','Order varies'))
 groups=[]
 allb=d.groupby('chrom').within.sum()
 for key,idx in [('All',np.ones(len(d),bool)),('Same order',d.observed_order!='Order varies'),('ALT1 leads',d.observed_order=='ALT1 leads'),('ALT2 leads',d.observed_order=='ALT2 leads'),('Order varies',d.observed_order=='Order varies'),('No screen',~d.screen),('Without top 1%',d.total<d.total.quantile(.99)),('ALT1 leads by >5 pp',(gaps< -5).all(1))]:
  g=d[idx].groupby('chrom')[['within','total']].sum().reindex(allb.index,fill_value=0)
  for label,den in [('share_of_all_composition',allb),('composition_within_group',g.total)]:
   if den.sum()<=0 or (den.sum()-den<=0).any():
    groups.append(dict(group=key,n=len(d[idx]),metric=label,estimate=np.nan,lo=np.nan,hi=np.nan))
    continue
   v=100*g.within.sum()/den.sum()
   loo=100*(g.within.sum()-g.within)/(den.sum()-den)
   delta=t.ppf(.975,len(den)-1)*np.sqrt(len(den)-1)*loo.std(ddof=0)
   groups.append(dict(group=key,n=len(d[idx]),metric=label,estimate=v,lo=v-delta,hi=v+delta))
 stat=pd.DataFrame(groups)
 geo=z['RegionalPartition'].pivot(index=['period','floor','panel','n'],columns='metric',values='estimate').reset_index()
 if not np.allclose(geo.composition+geo.combined,geo.total):raise ValueError('Regional components disagree')
 geo['share_pct']=np.where((geo.composition>=0)&(geo.combined>=0)&(geo.total>0),100*geo.composition/geo.total,np.nan)
 return d,stat,geo
def flow_age(a,z):
 plain(a)
 c=z['Fig4_CarrierBasis'].query('rank==2 and support=="same_rank"')
 group=['1e-4','1e-3','1e-2','ge5e-2']
 counts=pd.crosstab(c.band,c.joint).reindex(group,fill_value=0).iloc[::-1]
 x,y=.305,.662
 sh=counts.sum(axis=1).values/len(c)*.78
 start=.90;rr=[.935,.797-counts[True].sum()/len(c)*.78]
 a.text(x-.03,1.012,'Modern ALT2 AF',weight='bold',size=7.3,ha='right')
 a.text(y+.035,1.012,'Early support',weight='bold',size=7.3,ha='left')
 t0=[.935,.797-counts[True].sum()/len(c)*.78]
 for i,(row,s) in enumerate(zip(counts.values,sh)):
  lo=start-s;cc=[BLUE,TEAL,'#76ADA8','#9FAAAE'][i]
  a.add_patch(Rectangle((x-.017,lo),.017,s,color=cc,ec='none'))
  a.text(x-.04,lo+s*.5,['≥5%','1–5%','0.1–1%','<0.1%'][i],va='center',ha='right',size=7.3)
  for j,num in enumerate(row[::-1]):
   h=num*.78/len(c)
   if h>0:ribbon(a,x,y,start-h,rr[j]-h,h,h,[TEAL,'#B1C4D1'][j],.67)
   start-=h;rr[j]-=h
  start-=.043
 for i,k in enumerate([True,False]):
  h=t0[i]-rr[i];color=[TEAL,GRAY][i]
  a.add_patch(Rectangle((y,rr[i]),.016,h,color=color,ec='none'))
  a.text(y+.037,rr[i]+h/2+.041,['Both bins','Other'][i],size=7.1,color=color)
  a.text(y+.037,rr[i]+h/2-.065,f'{counts[k].sum():,}',size=9,weight='bold',color=color)
def one(z):
 f=fig(6.3)
 label(f,.018,.96,'a','West Eurasian genomes through time')
 a=ax(f,.050,.426,.537,.486);pca(a,z['PCA'])
 label(f,.607,.96,'b','Sampling by period')
 a=ax(f,.715,.567,.253,.297)
 n=z['Fig4_Epochs'].set_index('scope').loc[['oldest','early','middle','recent','modern'],'n'].to_numpy()
 a.barh(range(5),n,.68,color=TIME)
 for i,v in enumerate(n):a.text(v+155,i,f'{v:,}',size=7.2,va='center',weight='bold')
 a.set_yticks(range(5),AGES);a.set_xlim(0,n.max()*1.31);a.set_xticks([0,3000,6000],['0','3,000','6,000'])
 a.invert_yaxis();a.set_xlabel('Individuals');a.set_ylabel('kyr BP');a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
 label(f,.018,.35,'c','Modern frequency and early detection')
 flow_age(ax(f,.014,.03,.474,.252),z)
 label(f,.515,.35,'d','Effect of sample size')
 a=ax(f,.582,.102,.393,.18,True)
 r=z['Fig4_Rarefaction'].query('AF_band=="all"');x=np.arange(len(r))
 for i,(col,c,txt) in enumerate([('raw',BLUE,'Observed'),('equal_n',GOLD,'143 sampled')]):
  a.bar(x+.18*(2*i-1),r[col]*100,.34,color=c,label=txt)
 a.set(ylim=(0,105),ylabel='≥5 carriers (%)',xlabel='Period (kyr BP)');a.set_xticks(x,AGES,fontsize=6.9);a.legend(loc='lower center',bbox_to_anchor=(.5,1.005),ncol=2,handlelength=1,columnspacing=1)
 return f
def two(z):
 f=fig(6.1)
 label(f,.018,.956,'a','Reported alternatives')
 label(f,.51,.956,'b','Retention as thresholds rise (%)')
 for j,(key,n) in enumerate(zip(CO,LABEL)):
  q=z['S1_Census'].query('target==@key')
  v=q.iloc[0][['R1','R2','R3']].astype(float).values/1e6
  a=ax(f,.106,.735-.17*j,.337,.106)
  a.barh([2,1,0],v,.78,color=[A,B,PLUM],left=0)
  a.set_yticks([2,1,0],['ALT1','ALT2','ALT3']);a.tick_params(axis='y',length=0)
  a.set_xlim(0,1190);a.set_xticks([])
  for y,h in zip([2,1,0],v):a.text(h+14,y,f'{h:.2f} M',size=7.1,va='center')
  a.set_title(n,loc='left',size=8,pad=3)
  for sp in a.spines.values():sp.set_visible(False)
  a=ax(f,.613,.735-.17*j,.355,.105)
  val=q[['R1_retention_pct','R2_retention_pct','R3_retention_pct']].to_numpy().T
  matrix(a,np.log10(1+val),['ALT1','ALT2','ALT3'],['1','2','5','10'] if j==0 else ['>0','0.001%','0.01%','0.1%'],cm(['#edf5f5','#78bfbe','#144e77']),0,2.01)
  for t0,x in zip(a.texts,val.flat):t0.set_text('100' if x==100 else f'{x:.2f}')
  a.set_title(['gnomAD   /   Minimum count','All of Us   /   Minimum frequency'][j],loc='left',size=7.7,pad=4)
 label(f,.018,.441,'c','Pairs seen only after pooling')
 label(f,.517,.441,'d','Rank reversal across populations')
 a=ax(f,.1,.1,.345,.265,True);q=z['Pooling'];q=q[q.AC.astype(str)!='all'];x=q.AC.astype(int).values
 a.fill_between(x,q.upper*100,q.observed*100,color='#DAE9EE')
 for col,c,txt in [('observed',BLUE,'Observed'),('upper',TEAL,'Upper expectation')]:
  a.plot(x,q[col]*100,'o-',ms=4,color=c,lw=1.55,label=txt)
 a.set(xlim=(.7,10.3),ylim=(0,65),xlabel='Count of the rarer ALT',ylabel='Pool-only pairs (%)');a.set_xticks([1,2,4,6,8,10]);a.legend(loc='upper right',handlelength=1.2,borderaxespad=.1,fontsize=6.8)
 a=ax(f,.6,.102,.363,.264,True)
 q=z['Fig1_Transfer'].query('fold==2 and cut==.001').set_index('peer').loc[['AFR','EAS']]
 for i,v in enumerate(q.itertuples()):
  h=100*v.same/v.gnomad_flip
  a.bar(i,100,.5,color='#DAE5EB');a.bar(i,h,.5,color=[TEAL,BLUE][i])
  a.text(i,h-18,f'{h:.1f}%',size=10,weight='bold',ha='center',color='white')
  a.text(i,9,f'{int(v.same):,} / {int(v.gnomad_flip):,}',size=6.6,ha='center',color='white')
 a.set(ylim=(0,103),xlim=(-.65,1.65),ylabel='Reproduced in All of Us (%)')
 a.set_xticks([0,1],['EUR vs AFR','EUR vs EAS'])
 a.set_xlabel('Population comparison')
 return f
def fork(a,z,big=False):
 plain(a)
 s=z['RankContribution'].set_index(['group','metric']).estimate
 b=s['All','composition_within_group']/100
 k=s['Same order','share_of_all_composition']/100
 x1,x2,x3=.03,.389,.688
 h=.65;lo=.177;low=.099;hi=.88-h*(1-b)
 def node(x,y,hh,c):a.add_patch(Rectangle((x-.011,y),.022,hh,facecolor=c,edgecolor='none'))
 node(x1,lo,h,INK)
 for y1,y2,w,c in [(lo+h*b,hi,h*(1-b),A),(lo,low,h*b,B)]:
  ribbon(a,x1+.011,x2-.011,y1,y2,w,w,c,.38)
  node(x2,y2,w,c)
 l1=low+.062+h*b*(1-k);l2=low-.025
 for y1,y2,w,c in [(low+h*b*(1-k),l1,h*b*k,B),(low,l2,h*b*(1-k),PLUM)]:
  ribbon(a,x2+.011,x3-.011,y1,y2,w,w,c,.5);node(x3,y2,w,c)
 fs=9 if big else 7.5
 a.text(.035,.94,'Standardized change',size=fs,weight='bold',ha='left')
 a.text(.44,hi+.17,'Combined frequency',color=A,weight='bold',size=fs)
 a.text(.44,hi+.028,f'{100*(1-b):.1f}%',color=A,size=fs+3,weight='bold')
 a.text(.185,.345,'Composition',ha='center',weight='bold',size=fs-.6,color=DARK)
 a.text(.186,.228,f'{b*100:.1f}%',size=fs+3,weight='bold',ha='center',color=DARK)
 for start,txt,num,c in [(l1+.14,'Same order',k,B),(l2+.042,'Order varies',1-k,PLUM)]:
  a.text(.726,start+.012,txt,color=c,weight='bold',size=fs-.5)
  a.text(.723,start-.092,f'{num*100:.1f}%',color=c,weight='bold',size=fs+1.2)
def three(z):
 f=fig(6.95)
 label(f,.016,.96,'a',f"Endpoint changes at {len(z['RankSites']):,} sites" )
 a=ax(f,.104,.608,.336,.28)
 d=z['RankSites'];m=d.observed_order.eq('Order varies')
 lim=np.ceil(max(abs(d.d1).max(),abs(d.d2).max())/5)*5
 a.axhline(0,color=LIGHT,lw=.8);a.axvline(0,color=LIGHT,lw=.8)
 a.plot([-lim,lim],[lim,-lim],lw=.8,ls='--',color=GRAY)
 for mask,col,txt in [(~m,A,'Same order'),(m,PLUM,'Order varies')]:
  a.scatter(d.d1[mask],d.d2[mask],s=5 if col==A else 10,alpha=.32 if col==A else .8,c=col,label=txt,lw=0)
 a.set(xlim=(-lim,lim),ylim=(-lim,lim),xlabel='Change in ALT1 (pp)',ylabel='Change in ALT2 (pp)')
 a.legend(loc='upper right',fontsize=6.7,handlelength=1,handletextpad=.3,markerscale=1.4)
 label(f,.505,.96,'b','Where the change occurs')
 fork(ax(f,.507,.595,.482,.306),z)
 f.text(.752,.537,'Right-hand percentages divide the composition component.',ha='center',size=6.2,color=GRAY)
 label(f,.016,.465,'c','Composition by ALT2 frequency')
 a=ax(f,.103,.102,.335,.29,True)
 w=z['Architecture'];w=w[w.panel.str.startswith('ALT2_')]
 x=np.arange(5);a.axhline(50,lw=.85,ls='--',color=GRAY,zorder=.7)
 a.bar(x,w.estimate,color=['#F4C69E','#F2A574','#E6824C','#D5632E','#AB431D'],width=.7)
 a.errorbar(x,w.estimate,yerr=[w.estimate-w.lo,w.hi-w.estimate],fmt='none',lw=.9,capsize=2,color=INK)
 for j,u in enumerate(w.itertuples()):a.text(j,u.hi+2,f'{u.estimate:.1f}',ha='center',va='bottom',size=7,bbox=dict(fc='white',ec='none',pad=.45))
 a.set_xticks(x,['1–2','2–5','5–10','10–20','>20'],fontsize=6.7)
 a.set(ylim=(0,79),xlabel='Middle-period ALT2 frequency (%)',ylabel='Composition share (%)')
 label(f,.51,.465,'d','Composition persists without reversals')
 a=ax(f,.532,.063,.444,.339);plain(a)
 stat=z['RankContribution'].query("metric=='composition_within_group'").set_index('group')
 for i,(key,lab) in enumerate([('All','All sites'),('Same order','Same order in all three periods'),('ALT1 leads by >5 pp','ALT1 leads by >5 pp throughout'),('No screen','Exclude opposing-change examples'),('Without top 1%','Exclude largest 1% of total change')]):
  v=stat.loc[key];y=.835-.19*i
  a.text(0,y+.089,lab,fontsize=7.25);a.text(1,y+.089,f'n = {int(v.n):,}',size=6.6,ha='right',color=GRAY)
  a.add_patch(Rectangle((0,y-.012),1,.072,color='#DAE5EF',lw=0))
  a.add_patch(Rectangle((0,y-.012),v.estimate/100,.072,color=B,lw=0))
  a.text(.02,y+.023,f'{v.estimate:.1f}%',size=6.6,weight='bold',color='white',va='center')
 return f
def four(z):
 f=fig(6.5);reg=z['RegionPairs'];cols=cm(['#BC4A2A','#F4DCCB','#F6F8FA','#C7E7E4','#72BDB5','#268E90','#155A78','#143553'])
 for j,(k,tit) in enumerate([('early_middle','5–8 to 2–5 kyr BP'),('middle_recent','2–5 to 0–2 kyr BP')]):
  label(f,.022+.49*j,.954,'ab'[j],tit)
  a=ax(f,.089+.492*j,.597,.369,.291)
  mat=np.full((5,5),np.nan)
  for v in reg[reg.period==k].itertuples():
   u,t0=REG.index(v.first),REG.index(v.second);mat[u,t0]=mat[t0,u]=v.r
  matrix(a,mat,REG,REG,cols,-.32,.8,'.2f',7.4)
  for u in range(5):a.text(u,u,'—',va='center',ha='center',color=GRAY)
 cbar=f.colorbar(mpl.cm.ScalarMappable(norm=mc.Normalize(-.32,.8),cmap=cols),cax=ax(f,.351,.518,.312,.015),orientation='horizontal',ticks=[-.3,0,.4,.8])
 cbar.outline.set_visible(False);cbar.ax.tick_params(labelsize=6.6,pad=1)
 f.text(.325,.526,'Pearson r',size=7.5,ha='right',va='center')
 label(f,.021,.422,'c','Cross-region change')
 label(f,.514,.422,'d','Regional sensitivity of composition')
 geo=z['GeographicShare'];p=geo[(geo.floor==.01)&(geo.panel=='primary')].set_index('period').loc[['early_middle','middle_recent','early_recent']]
 a=ax(f,.118,.117,.327,.226,True)
 x=np.arange(3)
 a.bar(x,p.combined,color=A,width=.62,label='Combined')
 a.bar(x,p.composition,bottom=p.combined,color=B,width=.62,label='Composition')
 a.set_xticks(x,['Early to\nmiddle','Middle to\nrecent','Early to\nrecent'])
 a.set_ylim(0,max(183,p.total.max()*1.16));a.set_ylabel('Mean product (pp²)')
 for j,v in enumerate(p.itertuples()):a.text(j,v.total+5,fmt(f'{v.total:.1f}'),ha='center',size=7.2)
 a.legend(ncol=2,loc='lower center',bbox_to_anchor=(.5,1.0),columnspacing=.8,handlelength=1,fontsize=6.6)
 a=ax(f,.639,.1,.33,.249)
 s=geo[geo.floor==.01].pivot(index='panel',columns='period',values='composition').loc[['primary','equal']+['omit_'+r for r in REG],['early_middle','middle_recent','early_recent']]
 matrix(a,s.values,['All regions','Equal weight']+['Omit '+r for r in REG],['First','Second','Full'],cm(['#e2c8e1','#fcf5ec','#F4CF9B','#E58E54','#BC552E','#893320']),-20,90,'.1f')
 f.text(.805,.036,'Mean product (pp²)',size=7.7,ha='center')
 return f
def five(z):
 f=fig(6.45);q=z['Fig2_Gradient'];t0=q[(q.stratum=='all')&(q.measure=='PHRED')]
 label(f,.018,.96,'a','Scores at three-ALT sites')
 a=ax(f,.101,.619,.338,.262,True)
 for i,co in enumerate(CO):
  v=t0.query("cohort==@co and design=='three_ALT'").set_index('contrast')
  y=[v.loc['ALT2_minus_ALT1','right'],v.loc['ALT2_minus_ALT1','left'],v.loc['ALT3_minus_ALT1','left']]
  a.plot(np.arange(3),y,'o-',lw=1.9,ms=5,color=[A,TEAL][i],label=LABEL[i],mec='white',mew=.6)
  for j,r in enumerate(y):a.text(j,r+[-.065,.034][i],f'{r:.2f}',ha='center',size=7.1,color=[A,TEAL][i])
 a.set(ylim=(3.19,3.99),xlim=(-.32,2.32),ylabel='Matched mean AVI PHRED')
 a.set_xticks(range(3),['ALT1','ALT2','ALT3']);a.legend(loc='upper right',fontsize=6.5,handlelength=1.2)
 label(f,.508,.96,'b','Focal and unused substitutions')
 a=ax(f,.619,.623,.35,.259)
 r=z['Fig2_Residual'].query('cohort!="joint"')
 v=r.pivot(index='design',columns='cohort',values='focal');u=r.pivot(index='design',columns='cohort',values='unused')
 o=['clean','fine_AF','partner','five_mer','seven_mer','local_1Mb','mirror']
 arr=np.c_[v.gnomad[o],u.gnomad[o],v.allofus[o],u.allofus[o]]
 matrix(a,arr,['Primary','Fine AF','Partner','5-mer','7-mer','Local','AF ratio'],['Focal','Unused','Focal','Unused'],cm(['#12466A','#2C80A4','#8CD0C6','#ECF6F5']),-.25,-.095,'.3f',6.65)
 for i,c in enumerate(LABEL):a.text(.25+.5*i,1.053,c,transform=a.transAxes,ha='center',weight='bold',size=7.4)
 label(f,.018,.462,'c','Contrasts after controlling for position')
 a=ax(f,.112,.122,.333,.25,True)
 for i,co in enumerate(CO):
  d=r[(r.design=='clean')&(r.cohort==co)].iloc[0];v=t0.query("cohort==@co and design=='paired'").iloc[0]
  for j,row in enumerate([d,v]):
   x=j+(i-.5)*.34;col=[A,TEAL][i]
   a.bar(x,row.estimate,.31,color=col,label=LABEL[i] if j==0 else None)
   a.errorbar(x,row.estimate,[[row.estimate-row.lo],[row.hi-row.estimate]],color=INK,capsize=2,fmt='none',lw=.9)
 a.set_xticks([0,1],['Focal minus\nunused','Within\nposition']);a.set_ylim(0,.013);a.set_ylabel('ALT2 − ALT1 (AVI PHRED)')
 a.legend(loc='lower center',bbox_to_anchor=(.5,.98),ncol=2,handlelength=1,fontsize=6.6)
 label(f,.511,.462,'d','Genomic context of extra bases')
 a=ax(f,.64,.125,.331,.241)
 v=z['Fig3_Context'].query("design in ['region','tract']").pivot(index='comparison',columns='measurement',values='ratio')
 m=['gnomad_extra_1e4','allofus_extra_1e4','same_extra_1e4','same_extra_1e3']
 v=v.loc[[k+'_vs_outside' for k in ['ERVK','ERV1','ERVL-MaLR','ERVL','1kg_inside','ygb_inside']],m]
 matrix(a,v.values,['ERVK','ERV1','ERVL-MaLR','ERVL','1KG tracts','YGB tracts'],['gnomAD','All of Us','Shared','Shared'],cm(['#1F66A1','#F6F8FA','#CB572C']),.72,1.28,'.2f',7.2)
 for i,t in enumerate(['0.01%','0.01%','0.01%','0.1%']):a.text((i+.5)/4,-.177,t,transform=a.transAxes,ha='center',va='center',size=6.7,color=GRAY)
 f.text(.804,.038,'Matched rate ratio',ha='center',size=7.6)
 return f
def sone(z):
 f=fig(6.95)
 label(f,.018,.96,'a','Reconstruction of six published examples')
 q=z['FigS1_Comparison']
 v=z['S3_Controls'].iloc[:6]
 for i,u in enumerate(v.itertuples()):
  a=ax(f,.083+.326*(i%3),.69-.258*(i//3),.228,.166,True)
  r=q[q.rsid==u.rsid].sort_values('bp')
  a.plot(r.bp/1000,r.figure3_approx_pct,'-',color=ORANGE,lw=1.55)
  a.scatter(r.bp/1000,r.local_pct,s=16,color=A,edgecolor='white',lw=.48,zorder=3)
  a.invert_xaxis();a.set_xticks([8,6,4,2,0]);a.set_title(u.display+'   '+u.rsid,size=7.1,pad=4)
  a.set_ylim(0,max(r.figure3_approx_pct.max(),r.local_pct.max())*1.18)
  if i%3==0:a.set_ylabel('Frequency (%)')
  if i>=3:a.set_xlabel('kyr BP')
 f.legend(handles=[Line2D([0],[0],color=ORANGE,lw=1.5,label='Published curve (approximate)'),Line2D([0],[0],color=A,lw=0,marker='o',ms=4,label='Genotype estimate')],loc='center',bbox_to_anchor=(.5,.912),ncol=2)
 label(f,.018,.294,'b',f"Frequency agreement in {z['Reich_Windows'][['published_approx_pct','local_pct']].notna().all(axis=1).sum():,} windows" )
 label(f,.539,.294,'c','Absolute error per lead')
 r=z['Reich_Windows']
 a=ax(f,.105,.082,.332,.16,True)
 a.scatter(r.published_approx_pct,r.local_pct,s=7,c=TEAL,lw=0,alpha=.18)
 a.plot([0,100],[0,100],color=INK,lw=.65,ls='--')
 a.set(xlim=(-1,101),ylim=(-1,101),xlabel='Published (%)',ylabel='Genotype (%)')
 a=ax(f,.628,.082,.337,.16,True)
 q=z['Reich_Leads'].mae_pp.dropna()
 a.hist(q,bins=np.arange(0,.106,.005),color=A,rwidth=.87)
 a.axvline(q.median(),color=ORANGE,lw=1.5)
 a.text(.98,.91,'Median '+f'{q.median():.3f} pp',va='top',ha='right',transform=a.transAxes,size=7.3)
 a.set(xlabel='Mean absolute error (pp)',ylabel='Leads',xlim=(0,.101))
 return f
def stwo(z):
 f=fig(6.25)
 label(f,.016,.955,'a','Paired selection statistics')
 a=ax(f,.108,.587,.329,.292)
 h=z['Reich_PairAudit'].merge(z['Reich_JointTests'][KEY+['both_testable']],on=KEY,validate='1:1')
 h=h[h.both_testable]
 col=np.where(h.X1.abs()>5.45,A,np.where(h.X2.abs()>5.45,B,'#729EAF'))
 a.scatter(h.X1.abs(),h.X2.abs(),c=col,s=np.where(h[['X1','X2']].abs().max(axis=1)>5.45,24,6),lw=0,alpha=.64)
 a.axvline(5.45,ls='--',color=A,lw=.9);a.axhline(5.45,ls='--',color=B,lw=.9)
 a.set(xlabel='ALT1 |X|',ylabel='ALT2 |X|',xlim=(-.25,13),ylim=(-.25,13))
 a.text(.97,.94,f'{len(h):,} pairs',size=7.4,ha='right',va='top',transform=a.transAxes)
 label(f,.513,.955,'b','Thresholds for both alternatives')
 a=ax(f,.609,.59,.355,.29)
 v=z['Selection'].query('panel=="joint"')
 arr=v[['ALT1_only','ALT2_only','both']].values
 matrix(a,np.log10(arr+1),[f'>{x:g}' for x in v.threshold],['ALT1 only','ALT2 only','Both'],cm(['#f0f6f8','#64B4BD','#154E70']),0,2.65)
 for t0,val in zip(a.texts,arr.flat):t0.set_text(str(int(val)))
 a.set_ylabel('|X|')
 label(f,.016,.429,'c','Loss of change across site filters')
 v=z['Architecture'].query("metric=='within_share'").set_index('panel')
 keys=['primary','no_chr6','joint_X_lt_3','no_screen','under95','all_nonMHC','midpoint','Hellinger_raw']
 v=v.loc[keys];y=np.arange(len(v))
 a=ax(f,.201,.089,.24,.278)
 a.axvspan(43,46,color='#EDF1F5')
 a.axvline(50,color=GRAY,lw=.8,ls='--')
 a.errorbar(v.estimate,y,xerr=[v.estimate-v.lo,v.hi-v.estimate],fmt='o',color=A,capsize=1.8,ms=4,lw=1)
 a.set_yticks(y,['Primary','No chr6','Both |X| <3','No examples','Sum <95%','Any order','Midpoint','Hellinger'],fontsize=7.2)
 a.set_xlim(40,51.5);a.set_ylim(7.5,-.5);a.set_xlabel('Composition share (%)')
 label(f,.516,.429,'d','Detection at matched frequencies')
 a=ax(f,.63,.104,.325,.246,True)
 r=z['Fig4_AncientMatched'].query('rank==2 and measure=="oldest_support"')
 x=np.arange(len(r))
 for j,(col,c) in enumerate([('ALT1',A),('later',B)]):
  a.bar(x+(j-.5)*.36,100*r[col],.345,color=c,label=['ALT1','ALT2'][j])
 a.set(ylim=(0,82),ylabel='Support at 8–10 kyr BP (%)')
 a.set_xticks(x,['G','G + A','N + E','All'])
 a.set_xlabel('Frequency matching')
 a.legend(loc='lower center',bbox_to_anchor=(.5,1.),ncol=2,handlelength=1)
 return f
def sthree(z):
 f=fig(6.8)
 label(f,.014,.957,'a',f"Opposing changes at {len(z['FigS3_PairedIntervals']):,} sites" )
 label(f,.53,.957,'b','Change in the sum')
 q=z['FigS3_PairedIntervals'].sort_values('max_sum',ascending=False)
 a=ax(f,.193,.49,.288,.406)
 tags=[str(v.chrom)[3:]+':'+str(v.pos) for v in q.itertuples()]
 arr=q[['d1','d2','sum_change_pp']].to_numpy()
 matrix(a,arr,tags,['ALT1','ALT2','Sum'],cm(['#144984','#79B6D1','#F5F7FA','#EB9A64','#9B321B']),-12,12,'.1f',6.5)
 a.tick_params(axis='y',labelsize=6.6)
 a=ax(f,.586,.49,.373,.406)
 a.axvspan(-1,1,color='#DAEEE9')
 a.axvline(0,color=GRAY,lw=.65)
 for i,v in enumerate(q.itertuples()):
  color=PLUM if v.max_sum>=95 else A
  a.plot([v.sum_lo95,v.sum_hi95],[i,i],lw=1.08,c=color)
  a.scatter(v.sum_change_pp,i,c=color,s=14,linewidths=0,zorder=3)
 a.axhline(4.5,color=GRAY,lw=.75,ls=':')
 a.set(ylim=(18.5,-.5),xlim=(-3.3,3.3),xlabel='Recent minus early (pp)',yticks=[])
 a.spines['left'].set_visible(False)
 label(f,.014,.372,'c','One pair at rs1146384')
 a=ax(f,.103,.092,.332,.205,True)
 u=q.query("RSID=='rs1146384'").iloc[0];x=np.arange(3)
 y,v=[np.array([u[t+'_'+k+'_pct'] for t in ['early','middle','recent']]) for k in ['ALT1','ALT2']]
 a.bar(x,y,.56,color=A,label='C');a.bar(x,v,.56,bottom=y,color=B,label='A')
 for i,r in enumerate(y+v):a.text(i,r+2,f'{r:.1f}',ha='center',size=7)
 a.set_xticks(x,['5–8','2–5','0–2']);a.set(ylim=(0,55),xlabel='Period (kyr BP)',ylabel='Frequency (%)')
 a.legend(loc='lower center',bbox_to_anchor=(.5,1.),ncol=2,handlelength=1)
 label(f,.515,.372,'d','Conditional geometric comparison')
 a=ax(f,.622,.092,.343,.205,True)
 u=z['Geometry'];u=u[(u.floor_pct==u.floor_pct.min())&(u.angles==u.angles.max())&(u.margin_pp<3)]
 a.bar(x-.19,u.observed,.37,color=A,label='Observed');a.bar(x+.19,u.expected,.37,color=GOLD,label='Expected')
 a.set_xticks(x,[f'{n:g}' for n in u.margin_pp]);a.set(ylabel='Sites',xlabel='Maximum absolute change in sum (pp)',ylim=(0,38))
 a.legend(loc='lower center',bbox_to_anchor=(.5,1.),ncol=2,handlelength=1)
 return f
def abstract(z):
 s=z['RankContribution'].set_index(['group','metric']).estimate
 pct=s['All','composition_within_group']
 same=s['Same order','share_of_all_composition']
 geo=z['GeographicShare'].query('period=="early_recent" and panel=="primary" and floor==.01').share_pct.item()
 if not np.isfinite(geo):raise ValueError('Signed regional components do not define a share')
 n=z['PCA'].cohort.value_counts()
 f=fig(5.85,10.1)
 f.text(.043,.915,f'Merging alternatives hides {pct:.1f}% of standardized squared change',fontsize=15.0,weight='bold')
 f.text(.044,.857,'West Eurasia over 10,000 years',size=10.4,color=GRAY)
 f.text(.522,.857,f'{len(z["RankSites"]):,} sites compared from 5–8 to 0–2 kyr BP',size=10.4,color=GRAY)
 a=ax(f,.046,.255,.44,.536);pca(a,z['PCA'],True)
 a=ax(f,.519,.297,.446,.49);fork(a,z,True)
 for i,(c,t0) in enumerate(zip(TIME,AGES)):
  f.text(.056+.086*i,.211,'●',c=c,size=11)
  f.text(.073+.086*i,.213,t0,c=INK,size=8.2)
 f.text(.065,.173,'Age in thousands of years before present',fontsize=8.1,color=GRAY)
 f.text(.529,.211,'Sites with the same order in three time bins account for',fontsize=9.0)
 f.text(.529,.172,f'{same:.1f}% of the change in composition.',fontsize=9.4,color=DARK,weight='bold')
 f.add_artist(Line2D([.043,.957],[.122,.122],transform=f.transFigure,lw=.9,color=LIGHT))
 f.text(.045,.059,f'{n["ancient"]:,} ancient individuals  +  {n["modern"]:,} modern comparators',fontsize=8.8,weight='bold')
 f.text(.522,.059,f'Cross-region products give a similar share ({geo:.1f}%)',fontsize=8.8,weight='bold')
 return f


# Fixed nucleotide names use modern frequency rank. A change of leader is
# defined across site-level observations, never as a lineage transition.
PERIODS = ('oldest','early','middle','recent','modern')
TYPE_COLOURS = {'REF':'#5D687D','ALT1':'#16669B','ALT2':'#C64C22','ALT3':'#733C8D'}
AGE_COLS = ['8_10','5_8','2_5','0_2','modern']
GAP_COLS = [w+'_unadjusted_pp' for w in PERIODS[:-1]]+['modern_gap_pp']

def integer_copies(values, denominator, name):
    ac = np.asarray(values,dtype=float)*denominator/100
    if not np.all(np.isfinite(ac)) or np.any(np.abs(ac-np.rint(ac))>2e-4):
        raise ValueError('Allele counts not recoverable for '+name)
    ac = np.rint(ac).astype(np.int64)
    if np.any(ac<0) or np.any(ac>denominator):
        raise ValueError('Invalid frequency for '+name)
    return ac

def count_orders(gap):
    same1=(gap<0).all(1)
    same2=(gap>0).all(1)
    ever=(gap.min(1)<0)&(gap.max(1)>0)
    return np.select([same1,same2,ever],['ALT1 throughout','ALT2 throughout','Both led'],'Tie without reversal')

def make_time_tables(folder, later, put, repeats=2000):
    z=read_data(folder,['FigS3_All','Reich_Leads','Fig4_ALT3','Fig4_Epochs'])
    q=z['FigS3_All'].copy().sort_values(KEY).reset_index(drop=True)
    if q.duplicated(KEY[:2]).any() or not q.coding.eq('split_ALT_records').all():
        raise ValueError('Check unique split positions before using this design')
    g=q[GAP_COLS].to_numpy()
    if not np.isfinite(g).all():raise ValueError('Five complete time bins required')
    n=z['Fig4_Epochs'].set_index('scope').loc[list(PERIODS),'n'].to_numpy(int)
    if not q.modern_n.eq(n[-1]).all():raise ValueError('Modern denominator differs')
    for i,m in enumerate(n):
        a=g[:,i]*m/50
        if not np.allclose(a,np.rint(a),rtol=0,atol=2e-4):raise ValueError('Check gap denominator')
    sites=q[KEY+GAP_COLS].copy()
    sites['order_class']=count_orders(g)
    put('TimeOrderSites',sites)
    orders=[];switches=[];links=[]
    for i,w in enumerate(PERIODS):
        h=g[:,i]
        orders.append(dict(period=w,n_people=n[i],sites=len(h),ALT1_leads=(h<0).sum(),ties=(h==0).sum(),
                           ALT2_leads=(h>0).sum(),ALT2_gt2pp=(h>2).sum(),ALT2_gt5pp=(h>5).sum()))
        if not i:continue
        x=g[:,i-1]
        for lim in (0,1,2,5):
            u=((x < -lim)&(h > lim)).sum()
            v=((x > lim)&(h < -lim)).sum()
            switches.append(dict(start=PERIODS[i-1],end=w,margin_gt_pp=lim,sites=len(x),
                                 ALT1_to_ALT2=u,ALT2_to_ALT1=v,switches=u+v))
        for subset,idx in [('all',np.ones(len(h),bool)),('both_led',sites.order_class.eq('Both led').to_numpy())]:
            for a,aa in [(-1,'ALT1'),(0,'tie'),(1,'ALT2')]:
                for b,bb in [(-1,'ALT1'),(0,'tie'),(1,'ALT2')]:
                    links.append(dict(panel=subset,start=PERIODS[i-1],end=w,leader_from=aa,leader_to=bb,
                                      sites=int(np.sum(idx & (np.sign(x)==a) & (np.sign(h)==b)))))
    put('TimeOrder',pd.DataFrame(orders))
    put('TimeSwitches',pd.DataFrame(switches))
    put('TimeLinks',pd.DataFrame(links))
    columns=[w+'_pct' for w in PERIODS]
    denoms=[w+'_called' for w in PERIODS]
    # Include only the exact same base, position, REF, build and pooled rank.
    two=later.loc[(later['rank']==2)&(later.k==2)&later.support.eq('same_rank')].rename(columns={'base':'ALT2'})
    t=q.merge(two[KEY[:3]+['ALT2','AF']+columns+denoms],on=KEY[:3]+['ALT2'],validate='1:1')
    if t.empty or not np.allclose(t.AF2,t.AF,atol=1e-8,rtol=0) or not (t[denoms].to_numpy()==n).all():
        raise ValueError('AncientLaterBases and the raw paired gaps are incompatible')
    y=integer_copies(t[columns],2*n,'ALT2')
    x=integer_copies(t[columns].to_numpy()-t[GAP_COLS].to_numpy(),2*n,'ALT1')
    if (x+y>2*n).any():raise ValueError('Paired counts exceed called chromosomes')
    if not np.allclose((y-x)*50/n,t[GAP_COLS].to_numpy(),rtol=0,atol=1e-6):raise ValueError('Gap mismatch')
    pair=t[KEY].copy()
    for i,w in enumerate(PERIODS):
        pair[w+'_ALT1_AC']=x[:,i];pair[w+'_ALT2_AC']=y[:,i]
        pair[w+'_AN']=2*n[i]
    put('TimePairCounts',pair)
    # A selected, separate set of directly counted REF controls only.
    # Never label 1 - ALT1 - ALT2 as REF at a split position.
    r=z['Reich_Leads'].query("counted_idx==0 and match=='measured'").copy()
    a3=z['Fig4_ALT3'].copy()
    if not (r[[w+'_called' for w in AGE_COLS]].to_numpy()==n).all() or not (a3[denoms].to_numpy()==n).all():
        raise ValueError('Unmatched sample sizes in the separate control panels')
    panels=[]
    def slot(role,d,base,values,scope):
        out=d[['chrom','pos']].copy()
        out['role']=role;out['base']=d[base];out['panel']=scope
        out[columns]=np.asarray(values)
        if out.duplicated(['chrom','pos']).any():raise ValueError('Duplicate '+role)
        panels.append(out)
    slot('REF',r.rename(columns={'pos38':'pos'}),'to_base',r[[k+'_pct' for k in AGE_COLS]],'Selected lead controls only')
    slot('ALT1',t,'ALT1',50*x/n,'Paired K2 subset')
    slot('ALT2',t,'ALT2',50*y/n,'Paired K2 subset')
    slot('ALT3',a3,'base',a3[columns],'All measurable K3 ALT3')
    spec=pd.concat(panels,ignore_index=True)
    put('TimeFrequencies',spec)
    bands=[];edges=[]
    for role,part in spec.groupby('role',sort=False):
        v=part[columns].to_numpy()
        integer_copies(v,2*n,role)
        cat=np.searchsorted([1,5,20,50],v,side='right')
        for i,w in enumerate(PERIODS):
            bands.append(dict(role=role,period=w,sites=len(v),mean_pct=v[:,i].mean(),median_pct=np.median(v[:,i]),
                         **{'band_'+str(j):int((cat[:,i]==j).sum()) for j in range(5)}))
            if i:
                for a in range(5):
                    for b in range(5):
                        edges.append(dict(role=role,start=PERIODS[i-1],end=w,band_from=a,band_to=b,
                                     sites=int(((cat[:,i-1]==a)&(cat[:,i]==b)).sum())))
    put('TimeBands',pd.DataFrame(bands));put('TimeBandLinks',pd.DataFrame(edges))
    put('TimeRarefaction',time_rarefaction(x,y,n,repeats))

def time_rarefaction(x,y,n,repeats):
    # Independent copy-level draws per site, conditional on aggregate hard calls.
    # This is a sample-size check, not a model of drift or individual resampling.
    rng=np.random.Generator(np.random.PCG64(104729))
    m=2*int(min(n));out=[]
    prev=delta=None
    for i,w in enumerate(PERIODS):
        a=x[:,i];b=y[:,i];raw=b-a
        if 2*n[i]==m:
            sim=np.broadcast_to(raw,(repeats,len(raw)))
        else:
            s=rng.hypergeometric(a+b,2*n[i]-a-b,m,size=(repeats,len(a)))
            sim=(2*rng.hypergeometric(b,a,s)-s).astype(np.int16)
        for threshold in (0,5):
            check=(sim>m*threshold/100).sum(1)
            row=dict(period=w,sites=len(raw),n_people=int(n[i]),drawn_copies=m,replicates=repeats,
                     margin_gt_pp=threshold,observed_leads=int((raw*100>2*n[i]*threshold).sum()),
                     expected_leads=check.mean(),MCSE_leads=check.std(ddof=1)/np.sqrt(repeats))
            if i:
                rr=((delta*raw<0)&(abs(raw)*100>2*n[i]*threshold)&(abs(delta)*100>2*n[i-1]*threshold))
                both=((np.sign(prev)*np.sign(sim)<0)&(np.abs(sim)>m*threshold/100)&(np.abs(prev)>m*threshold/100)).sum(1)
                row.update(observed_switches=rr.sum(),expected_switches=both.mean(),MCSE_switches=both.std(ddof=1)/np.sqrt(repeats))
            out.append(row)
        prev,delta=sim,raw
    return pd.DataFrame(out)

def time_ribbons(f, data, keys, field, colours, x, width, shift, y, gap, labels=False):
    # All coordinates are figure fractions. Stacked incoming and outgoing
    # widths must agree for each node, even where the count is zero.
    blocks=[]
    for start,end in zip(PERIODS,PERIODS[1:]):
        d=data[(data.start==start)&(data.end==end)]
        block=d.pivot(index=field+'_from',columns=field+'_to',values='sites').loc[keys,keys].to_numpy()
        if not np.isfinite(block).all() or (block<0).any():raise ValueError('Invalid Sankey data')
        blocks.append(block)
    nodes=np.vstack([blocks[0].sum(1)]+[v.sum(0) for v in blocks])
    if not np.array_equal(nodes[:-1],np.array([v.sum(1) for v in blocks])):
        raise ValueError('Unbalanced site counts')
    n=nodes[0].sum()
    if not n:raise ValueError('No sites to track')
    scale=(width-(len(keys)-1)*gap)/n
    bounds=(nodes.cumsum(axis=1)-nodes)*scale+np.arange(len(keys))*gap+x
    bounds+=np.arange(len(y))[:,None]*shift
    for r,b in enumerate(blocks):
        src=bounds[r].copy();dst=bounds[r+1].copy()
        hi=y[r];lo=y[r+1];mid=(hi+lo)/2
        for i,j in np.ndindex(b.shape):
            w=b[i,j]*scale
            if not w:continue
            a,c=src[i],dst[j]
            verts=[(a,hi),(a,mid),(c,mid),(c,lo),(c+w,lo),(c+w,mid),(a+w,mid),(a+w,hi),(a,hi)]
            f.add_artist(PathPatch(MPath(verts,[1,4,4,4,2,4,4,4,79]),fc=colours[i],lw=0,
                         alpha=.50 if i==j else .78,zorder=.6,transform=f.transFigure))
            src[i]+=w;dst[j]+=w
    for i,j in np.ndindex(nodes.shape):
        w=scale*nodes[i,j]
        if not w:continue
        left=bounds[i,j]
        f.add_artist(Rectangle((left,y[i]-.009),w,.018,facecolor=colours[j],lw=0,
                       transform=f.transFigure,zorder=2))
        if labels and w>.021:
            f.text(left+w/2,y[i],str(nodes[i,j]),color='white',weight='bold',ha='center',va='center',size=7)
    return nodes

def time_abstract(z):
    q=z['TimeOrder'].set_index('period').loc[list(PERIODS)]
    links=z['TimeLinks']
    sub=links[links.panel=='both_led']
    n=int(q.sites.iat[0]);sw=int(sub.loc[sub.start=='oldest','sites'].sum())
    f=fig(6.5,10.4)
    f.text(.04,.925,'Alternative allele frequencies across 10,000 years',size=17.5,weight='bold')
    f.text(.04,.872,f'ALT1 and ALT2 each led at different times at {sw:,} of {n:,} paired sites ({100*sw/n:.1f}%).',size=11.7)
    f.add_artist(Line2D([.04,.958],[.839,.839],lw=.8,color=LIGHT,transform=f.transFigure))
    f.text(.04,.79,'Genetic variation and sample age',size=11,weight='bold')
    f.text(.04,.752,f'{q.n_people.iloc[:-1].sum():,} ancient and {q.n_people.iloc[-1]:,} present-day individuals',size=8.8,color=GRAY)
    pca(ax(f,.037,.306,.366,.419),z['PCA'],True)
    f.text(.04,.245,f'All {n:,} sites',size=9,weight='bold')
    for j,k in enumerate(['Age (kyr BP)','Individuals','ALT2 leads']):
        yy=.196-.046*j
        f.text(.04,yy,k,va='center',size=8.3,color=GRAY)
        for i,name in enumerate(AGES):
            v=[name,f'{q.n_people.iloc[i]:,}',str(q.ALT2_leads.iloc[i])][j]
            f.text(.156+i*.058,yy,v,va='center',ha='center',size=8.2,color=TIME[i] if j==0 else INK,weight='bold' if j!=1 else 'regular')
    f.text(.465,.79,f'Which ALT was more frequent at the {sw:,} sites?',size=11,weight='bold')
    cols=[TYPE_COLOURS['ALT1'],'#8797A6',TYPE_COLOURS['ALT2']]
    for i,k in enumerate(['ALT1','Tie','ALT2']):
        f.text(.466+i*.071,.747,'■ '+k,size=9.3,color=cols[i],weight='bold')
    f.text(.708,.747,'Ribbon width shows site count',color=GRAY,size=8.5)
    y=np.linspace(.667,.145,5)
    shift=(y[0]-y[-1])/4*f.get_figheight()/f.get_figwidth()/np.tan(np.deg2rad(70))
    x=.534
    nodes=time_ribbons(f,sub,['ALT1','tie','ALT2'],'leader',cols,x,.281,shift,y,.004,True)
    for i,u in enumerate(y):
        f.text(x+i*shift-.013,u,AGES[i]+(' kyr' if i<4 else ''),weight='bold',va='center',ha='right',color=TIME[i],size=9.3)
        if nodes[i,1]:f.text(x+i*shift+.290,u,f'{nodes[i,1]} tied',size=7.7,va='center',color=GRAY)
    f.text(.04,.033,'Labels follow pooled modern ranks. Ribbons connect observations at the same sites. Sample size and ancestry vary across periods.',size=8.4,color=GRAY)
    return f

def time_spectrum(z):
    f=fig(6.8,10.4)
    f.text(.04,.93,'Frequency spectra of four allele classes through time',size=16,weight='bold')
    f.text(.04,.88,'Each column tracks the same sites across periods. Widths are normalized separately within each column.',size=10,color=GRAY)
    y=np.linspace(.673,.238,5)
    for i,u in enumerate(y):
        f.text(.04,u,AGES[i],size=10,weight='bold',va='center',color=TIME[i])
        f.text(.04,u-.033,f'{z["TimeOrder"].set_index("period").at[PERIODS[i],"n_people"]:,} people',size=7.9,color=GRAY)
    f.text(.04,.756,'kyr BP',size=9,color=GRAY)
    tones=[.27,.45,.64,.82,1.]
    def shade(c,v):return 1-(1-np.asarray(mc.to_rgb(c)))*v
    for i,(k,c) in enumerate(TYPE_COLOURS.items()):
        x=.154+i*.205;w=.174
        b=z['TimeBandLinks'];q=z['TimeBands'];q=q[q.role==k].set_index('period').loc[list(PERIODS)]
        nodes=time_ribbons(f,b[b.role==k],list(range(5)),'band',[shade(c,v) for v in tones],x,w,0.,y,.0017)
        if not np.array_equal(nodes,q[['band_'+str(j) for j in range(5)]].values):raise ValueError('Bands differ from links')
        f.text(x+w/2,.799,k,ha='center',weight='bold',color=c,size=13)
        kind=['lead controls','paired sites','paired sites','sites'][i]
        f.text(x+w/2,.755,f'{int(q.sites.iat[0]):,} {kind}',ha='center',size=8.9)
        for j,h in enumerate(y):
            f.text(x+w/2,h+.022,f'{q.median_pct.iloc[j]:.2f}%',ha='center',size=8.4,weight='bold',color=c,
                   bbox=dict(facecolor='white',edgecolor='none',alpha=.91,pad=1))
    f.text(.04,.15,'Frequency band',weight='bold',size=9)
    for j,k in enumerate(['<1%','1 to <5%','5 to <20%','20 to <50%','≥50%']):
        x=.179+.151*j
        for i,c in enumerate(TYPE_COLOURS.values()):
            f.add_artist(Rectangle((x+i*.008,.148),.0075,.018,color=shade(c,tones[j]),lw=0,transform=f.transFigure))
        f.text(x+.039,.15,k,size=8.7)
    f.text(.04,.092,'Numbers above the bands give median allele frequency. Ribbons inherit their starting band colour.',size=8.6,color=GRAY)
    f.text(.04,.05,'Only ALT1 and ALT2 use the same paired panel. REF and ALT3 have separate ascertainment, so these four columns cannot be added.',size=8.6,color=GRAY)
    return f

TIME_PANELS={
    "Graphical_Abstract": (time_abstract, "PCA TimeOrder TimeLinks"),
    "FigS4": (time_spectrum, "TimeOrder TimeBands TimeBandLinks"),
}

PANELS = {
    "Fig1": (one, "PCA Fig4_Epochs Fig4_CarrierBasis Fig4_Rarefaction"),
    "Fig2": (two, "S1_Census Pooling Fig1_Transfer"),
    "Fig3": (three, "Partition FigS3_All Architecture"),
    "Fig4": (four, "RegionPairs RegionalPartition"),
    "Fig5": (five, "Fig2_Gradient Fig2_Residual Fig3_Context"),
    "FigS1": (sone, "FigS1_Comparison S3_Controls Reich_Windows Reich_Leads"),
    "FigS2": (stwo, "Reich_PairAudit Reich_JointTests Selection Architecture Fig4_AncientMatched"),
    "FigS3": (sthree, "FigS3_PairedIntervals Geometry"),
    "Graphical_Abstract": (abstract, "PCA Partition FigS3_All RegionalPartition"),
}

def read_data(folder, names):
    out = {}
    for name in sorted(set(names)):
        p = folder / (name + '.csv')
        if not p.is_file():
            raise FileNotFoundError(f'{p} missing. Use the complete new Source_Data directory. '
                                    'If RegionalPartition is missing, run ./allele3.sh reich, then ./allele3.paper.sh run.')
        out[name] = pd.read_csv(p)
    return out

def verify_points(z):
    p = z['PCA']
    if not np.isfinite(p[['pc1','pc2','age_bp']].values).all() or not p.age_bp.between(0,10000).all():
        raise ValueError('Invalid PCA coordinates or ages')
    if not p.cohort.isin(['ancient','modern']).all():
        raise ValueError('Unknown PCA cohort')
    groups = np.where(p.cohort.eq('modern'), 'modern',
                      np.array(['recent','middle','early','oldest'])[np.searchsorted([2000,5000,8000],p.age_bp,side='right')])
    expected = z['Fig4_Epochs'].set_index('scope').n
    for group in ('oldest','early','middle','recent','modern'):
        if (groups==group).sum() != expected[group]:
            raise ValueError(f'PCA and the dated analysis disagree in {group}')

def export_support(folder, put, points, modern):
    points=points.loc[points.age_bp.between(0,10000),['cohort','pc1','pc2','age_bp']].copy()
    put('PCA',points)
    z=read_data(folder,['Partition','FigS3_All','RegionalPartition','PCA','Fig4_Epochs'])
    verify_points(z)
    sites,stats,geo=order_stats(z)
    for name,frame in [('RankSites',sites),('RankContribution',stats),('GeographicShare',geo)]:
        put(name,frame)
    with (folder/'Readme.txt').open('w',encoding='utf-8') as out:
        out.write("""Multiallelic spectra and predicted effects across 10,000 years of human evolution
Source data | GRCh38 | Comma-separated UTF-8 | NA = unavailable

Map of final figures to input tables (CSV stems). We retained historical table
names for compatibility. Their numeric prefixes may differ from figure numbers.
""")
        for name,(_,keys) in {**PANELS,**TIME_PANELS}.items():
            out.write(name+'  '+keys+'\n')
        out.write("""
TimeOrder tracks unadjusted ALT2 minus ALT1 frequency gaps at fixed sites.
TimeLinks counts positions in each adjacent pair of periods. The both_led
subset requires each ALT to lead strictly in at least one period. Ties
are separate. TimeSwitches requires both gaps to exceed the stated margin.
The REF panel comprises directly assayed lead controls. ALT3 uses measurable
four-allele sites. Only ALT1 and ALT2 are paired. TimeRarefaction samples
chromosome copies at each paired site without replacement, conditional on
imputed calls. It does not control ancestry, ascertainment or relatedness.

Use ./allele3.paper.sh figures /path/to/Source_Data --out /path/to/Figures
in the allele3 directory. The renderer recomputes the following exports.
RankSites joins Partition and FigS3_All by chromosome, position, REF and both
alternatives. The same nucleotide must lead strictly in all three bins for an
unchanged order. RankContribution gives both the share of the entire composition
term and the share of standardized squared change within a group. The intervals
use a 22-autosome delete-one jackknife and t(21) quantile. GeographicShare
contains signed cross-region products and their ratios. No fraction is assigned
when a component is negative or the total is nonpositive. These are checks in
overlapping data. Omit-one-region ranges are not confidence intervals.

PCA contains genetic PC1, PC2 and age in years BP, without individual IDs.
Early, middle and recent denote 5–8, 2–5 and 0–2 kyr BP. Oldest is 8–10 kyr BP.
The 503 modern comparators are a separate group. Fractional rates run from 0 to 1.
Percentages are marked pct and differences in percentage points are marked pp.
A weight in the score tables sums minimum matched counts across cells.
Residual = focal minus unused in the same cells. Pooling and Strata contain
bounds on expectations, not confidence limits. Fig1_Transfer describes rank
reversals across modern population groups. Weighted modern comparisons are
a separate analysis. See Inputs.csv for the run receipts used for this export.

Akbari et al., Nature 654, 419–428 (2026), doi 10.1038/s41586-026-10358-1.
FigS1_Comparison uses interpolated approximate percentages from their Fig. 3a–f.
The statistics in FigS2_Published are rounded values from their Supplementary
Figs. S5.1–80, with a reciprocal chain remap. FigS2_WindowWeights and
FigS2_FrequencyCheck compare the approximate black trace of panel 386 of
Supplementary Fig. S5.33 after reweighting by the project window counts.
These are checks on shared data. No selection model was refitted.

FigS3 tables use recent minus early changes. Gap is ALT2 minus ALT1.
Sum is the total of the two measured marginal frequencies. The exploratory
screen does not test equivalence. Gap tests use Holm correction over eligible
non-MHC pairs. Reich_PairAudit gives pointwise normal intervals accounting for
within-person covariance. Missing tests do not establish null effects.
Geometry conditions on midpoint and distance. A margin of 100 pp accepts
any opposing pair. Stability counts precision at a specified margin.
""")
        out.write('\nWeighted modern comparison included = '+('yes' if modern else 'no')+'\n')

def plot(source, folder):
    source,folder=Path(source),Path(folder)
    if source.resolve()==folder.resolve(): raise ValueError('Use a separate figure directory')
    panels=PANELS.copy()
    if (source/'TimeOrder.csv').is_file():panels.update(TIME_PANELS)
    z=read_data(source,[k for _,keys in panels.values() for k in keys.split()])
    verify_points(z)
    z['RankSites'],z['RankContribution'],z['GeographicShare']=order_stats(z)
    style()
    folder.mkdir(parents=True,exist_ok=True)
    for name,(draw,_) in panels.items():
        save(draw(z),folder,name,450)
        print('Wrote',folder/(name+'.png'),flush=True)

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description='Redraw the article figures using the accompanying numeric tables.')
    parser.add_argument('source',type=Path,help='Directory containing the exported Source_Data CSVs')
    parser.add_argument('--out',type=Path,help='Destination, defaults to Figures next to Source_Data')
    args=parser.parse_args()
    plot(args.source,args.out or args.source.resolve().parent/'Figures')
