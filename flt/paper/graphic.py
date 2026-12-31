"""Graphical abstract. Every number comes from the current aggregate tables."""
from pathlib import Path
import numpy as np
import pandas as pd
def draw(source,dest):
 import matplotlib as mpl
 mpl.use('Agg')
 import matplotlib.pyplot as plt
 import matplotlib.patches as pat
 from matplotlib.path import Path as MPath
 mpl.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'ps.fonttype':42,'lines.solid_capstyle':'round'})
 def read(i):
  return pd.read_csv(next(Path(source).glob(f'D{i:02d}_*.csv')))
 screen=read(1);overlap=read(20);component=read(13);diff=read(14);ratings=read(2)
 fig=plt.figure(figsize=(15.0,10.0),facecolor='#FCFBF7')
 x=fig.add_axes([0,0,1,1]);x.set_xlim(0,1500);x.set_ylim(1000,0);x.axis('off')
 navy='#142F43';ink='#30495F';muted='#53697B';coffee='#B24B2A';tea='#047970';line='#CAD6D8';orchid='#774F91'
 def txt(a,b,s,fs=14,c=navy,bold=False,ha='left',**kw):
  import re
  s=re.sub(r'\b(NonCog|Cog)\b(?! EA\b)',r'\1 EA',str(s))
  x.text(a,b,s,fontsize=fs,color=c,weight='bold' if bold else 'normal',ha=ha,va='center',**kw)
 def ln(a,b,c,d,col=line,lw=1,**kw):
  x.plot([a,c],[b,d],color=col,lw=lw,**kw)
 def cup(a,b,clr,drink):
  x.add_patch(pat.Ellipse((a+7,b+36),127,11,fc='#E6E6DD'))
  x.add_patch(pat.Ellipse((a+44,b-4),37,39,fc='none',ec=clr,lw=5))
  vertices=[(a-44,b-21),(a-43,b+25),(a-20,b+31),(a+18,b+31),(a+39,b+26),(a+43,b-21),(a-44,b-21)]
  path=MPath(vertices,[1,3,3,2,3,3,2]);x.add_patch(pat.PathPatch(path,fc=clr,ec=clr,lw=2))
  x.add_patch(pat.Ellipse((a,b-21),87,24,fc='white',ec=clr,lw=2))
  x.add_patch(pat.Ellipse((a,b-19),73,15,fc='#743417' if drink=='coffee' else '#BD7B2E'))
  x.add_patch(pat.Arc((a-2,b-10),66,62,theta1=117,theta2=164,lw=2,color='#FFEDDA'))
  if drink=='tea':
   ln(a+17,b-15,a+25,b+5,'#F7D779',1.6)
   x.add_patch(pat.Rectangle((a+18,b+4),14,14,angle=-9,fc='#F7D779',ec=clr))
  else:
   x.add_patch(pat.Ellipse((a-2,b+6),11,18,angle=33,fc='#FFE8C6'))
   ln(a-7,b+12,a+2,b,'#B24B2A',1.15)
 def signed(z,k=2):return f'{z:+.{k}f}'.replace('-','−')
 def fmt(z):return f'{z:.3f}'.replace('-','−')
 e=screen[screen.outcome=='edu'].set_index('food')
 flip=all(e.loc[a].rg<0<e.loc[b].rg for a,b in [('G740','G741'),('G857','G858')])
 stronger=component[component.contrast=='NonCog_minus_Cog']
 strong=len(stronger)==2 and (stronger.estimate>0).all() and (stronger.p_holm_family<.05).all()
 close=diff.loc[diff.drink=='coffee_minus_tea','estimate'].abs().iloc[0]<.02
 mr=overlap[overlap.analysis.eq('Education to liking')].set_index('pair_food')
 n_edu=int(read(12).set_index('id').loc['edu','N_min'])
 txt(50,40,f'EDUCATIONAL ATTAINMENT GWAS   (n = {n_edu:,})       /       {len(e)} FOOD-LIKING TRAITS',13,tea,True)
 txt(1450,40,'XIAN AND HUANG',12,muted,True,'right')
 txt(48,94,'Shared genetic influences on educational attainment',30,navy,True)
 txt(48,146,'and preference for unsweetened coffee and tea',30,navy,True)
 ln(50,192,1450,192,navy,1.45)
 ln(786,221,786,535,line)
 txt(50,235,'01',15,coffee,True)
 txt(98,235,'Opposite signs for the same drink' if flip else 'With and without sugar',19,navy,True)
 txt(50,276,'Genetic correlation with education and 95% CI',14,ink)
 txt(826,235,'02',15,coffee,True)
 txt(875,235,'Similar correlations for both drinks' if close else 'Within-person rating differences',18,navy,True)
 txt(826,276,'GWAS of liking without sugar minus liking with sugar',13.4,ink)
 red='#B74960';green='#007B77';blue='#2A6897'
 def dot(a,b,c,r=116):
  x.scatter(a,b,c=c,s=r,edgecolors='#FCFBF7',linewidths=1.2,zorder=4)
 def f(r):
  return 390+656*r
 for t in [-.2,0,.2,.4]:
  ln(f(t),327,f(t),511,muted if t==0 else line,.9 if t==0 else .65)
  txt(f(t),532,f'{t:g}'.replace('-','−'),12.5,muted,ha='center')
 for j,(lab,co) in enumerate([('With sugar',red),('Without sugar',green)]):
  dot(210+277*j,308,co,87)
  txt(226+277*j,308,lab,13.7,co,True)
 for i,(d,c,ids) in enumerate([('coffee',coffee,('G740','G741','G738')),('tea',tea,('G857','G858','G855'))]):
  y=374+i*111
  cup(110,y-6,c,d);txt(110,y+45,d.title(),13.5,c,True,'center')
  a,b,k=ids
  ln(f(e.loc[a].rg),y,f(e.loc[b].rg),y,'#AEBFC2',2.6)
  for q,cl in [(a,red),(b,green)]:
   r=e.loc[q]
   ln(f(r.rg-1.96*r.rg_se),y,f(r.rg+1.96*r.rg_se),y,cl,3.0)
   dot(f(r.rg),y,cl,135)
   txt(f(r.rg),y-28,fmt(r.rg),15,cl,True,'center')
  r=diff[diff.drink==d].iloc[0]
  n=int(ratings[ratings.food==k].N_min.iloc[0])
  txt(826,y-13,d.title(),16,c,True)
  txt(826,y+17,f'n = {n:,}',12.5,muted)
  txt(1004,y-12,fmt(r.estimate),23,c,True)
  txt(1004,y+19,'Genetic correlation',12.3,muted)
  txt(1220,y-13,fmt(r.lower)+' to '+fmt(r.upper),16,navy,True)
  txt(1220,y+17,'95% confidence interval',12.3,muted)
 alt=read(16)
 alt=alt[alt.method.eq('hdl') & alt.status.eq('ok')].set_index('trait1')
 if {'G738','G855'}<=set(alt.index):
  txt(826,532,'Same data, HDL estimates     Coffee  '+fmt(alt.loc['G738','rg'])+'      Tea  '+fmt(alt.loc['G855','rg']),12.5,muted)
 ln(50,566,1450,566,line,1.2)
 txt(50,602,'03',15,coffee,True)
 txt(98,602,'Stronger sharing with NonCog' if strong else 'Cog and NonCog',18,navy,True)
 txt(826,602,'04',15,coffee,True)
 txt(875,602,'Sensitivity to sample overlap',18,navy,True)
 txt(50,639,'Genetic correlations by component of educational attainment',13.1,ink)
 txt(826,639,'Education to preference, standardised MR estimates',13.1,ink)
 ln(786,589,786,849,line)
 for a,s,c in [(234,'Cog',blue),(374,'NonCog',orchid),(563,'Difference',ink),(970,'Observed',ink),(1111,'MRlap',tea),(1334,'95% CI, MRlap',ink)]:
  txt(a,684,s,13.2,c,True,'center')
 for i,(d,c) in enumerate([('coffee',coffee),('tea',tea)]):
  y=728+i*54
  txt(50,y,d.title(),15,c,True)
  cg=component[component.drink==d].set_index('contrast')
  for j,k in enumerate(['Cog','NonCog']):
   a=[178,318][j];cl=[blue,orchid][j]
   ln(a,y+15,a+112,y+15,'#DFE6E5',5)
   ln(a,y+15,a+cg.loc[k,'estimate']*295,y+15,cl,5)
   txt(a+56,y-6,fmt(cg.loc[k,'estimate']),15,cl,True,'center')
  r=cg.loc['NonCog_minus_Cog']
  txt(563,y,signed(r.estimate,3),16,ink,True,'center')
  val=r.p_holm_family
  txt(651,y,'P = '+f'{val:.2g}',12,muted)
  g=mr.loc[('G738','G855')[i]]
  txt(826,y,d.title(),14.2,c,True)
  if g.status=='ok' and np.isfinite([g.observed_effect,g.corrected_effect,g.corrected_effect_se]).all():
   b,se=g.corrected_effect,g.corrected_effect_se
   txt(970,y,fmt(g.observed_effect),15.3,ink,True,'center')
   txt(1111,y,fmt(b),15.3,tea,True,'center')
   txt(1334,y,fmt(b-1.96*se)+' to '+fmt(b+1.96*se),14,navy,ha='center')
  else:
   txt(1111,y,'Unavailable',13.5,muted,ha='center')
 txt(50,835,'Cog captures measured cognitive performance shared with education.',12.35,muted)
 txt(50,858,'NonCog is the residual component. P values use Holm correction.',12.35,muted)
 txt(826,835,'MRlap accounts for overlap under model assumptions.',12.35,muted)
 txt(826,858,'MR estimates and genetic correlations have different scales.',12.35,muted)
 x.add_patch(pat.Rectangle((0,889),1500,111,fc=navy))
 txt(50,927,'The sign of genetic sharing with education changes with preparation.' if flip else 'Genetic correlations with education by drink and preparation.',18,'#FFFFFF',True)
 txt(50,968,'Ratings do not directly measure active sugar avoidance. Population genetic correlations cannot establish the effect of more schooling.',13.1,'#C5E4E1')
 for ext in ('pdf','png'):
  fig.savefig(Path(dest)/('FLT_Graphical_Abstract.'+ext),dpi=260,facecolor=fig.get_facecolor())
 plt.close(fig)
if __name__=='__main__':
 import sys
 draw(*sys.argv[1:])
