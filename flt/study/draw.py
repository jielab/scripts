"""NHB panels with page coordinates in inches."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle,PathPatch,Polygon
from matplotlib.path import Path as MPath
from analysis import *
import argparse,textwrap,re
from matplotlib import font_manager as fm
# Prefer the same font as the original R figures. One face for the whole run.
if os.getenv('FLT_FONT_DIR'):
 for fp in fm.findSystemFonts([os.environ['FLT_FONT_DIR']]):fm.fontManager.addfont(fp)
available={x.name for x in fm.fontManager.ttflist}
font=next((x for x in ('Times New Roman','Liberation Serif','Nimbus Roman','STIXGeneral','DejaVu Serif') if x in available),None)
if not font:raise RuntimeError('Install a Times-compatible font or specify FLT_FONT_DIR')
ink=black='#000000';mut='#505050';line='#d5d5d5';pale='#e5edf3';blue='#00639d';red='#cc391b';sea='#007969';gold='#e18813';purple='#7b4ca0';gray='#94a6b1'
cm=LinearSegmentedColormap.from_list('corr',['#2058a0','#93bede','#ffffff','#f4a48b','#ae261f'])
mpl.rcParams.update({'font.family':font,'font.size':7,'axes.linewidth':.55,'axes.edgecolor':mut,'xtick.major.width':.5,'ytick.major.width':.5,'xtick.major.size':2,'ytick.major.size':2,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none','text.color':ink,'axes.labelcolor':ink,'ytick.color':ink,'xtick.color':ink,'mathtext.fontset':'custom','mathtext.cal':font,'mathtext.rm':font,'mathtext.it':font+':italic','mathtext.bf':font+':bold'})
W=7.25
shift=0
def start(h):
 global f,H
 H=h;f=plt.figure(figsize=(W,H))
def box(x,y,w,h,**kw):return f.add_axes([x/W,1-(y+h+shift)/H,w/W,h/H],**kw)
def text(x,y,t,size=7,c=ink,b=False,ha='left',**kw):
 return f.text(x/W,1-(y+shift)/H,t,va='center',ha=ha,fontsize=size,color=ink,weight='bold' if b else 'normal',**kw)
def rule(x,y,x2,y2,c=line,lw=.55):
 f.add_artist(Line2D([x/W,x2/W],[1-(y+shift)/H,1-(y2+shift)/H],color=c,lw=lw,transform=f.transFigure))
def band(x,y,w,h,t,col=pale,size=7):
 f.add_artist(Rectangle((x/W,1-(y+h+shift)/H),w/W,h/H,fc=col,ec='none',zorder=-1))
 if t:text(x+w/2,y+h/2,t,size,ink,True,'center')
def head(x,y,a,t):
 text(x,y,a,11,black,True);text(x+.21,y,t,8.4,black,False)
def key(x,y,lab,co,mark='o',s=6.6):
 f.add_artist(Line2D([x/W],[1-(y+shift)/H],marker=mark,ms=4.6,markeredgewidth=0,color=co,transform=f.transFigure))
 text(x+.075,y,lab,s,ink,False)
def save(name):
 for obj in f.findobj(mpl.text.Text):
  if mpl.colors.to_hex(obj.get_color())!='#ffffff':obj.set_color(ink)
  obj.set_fontfamily(font)
  label=obj.get_text()
  revised=re.sub(r'\b(NonCog|Cog)(?:EA\b|\b(?! EA\b))',r'\1 EA',label)
  if label!=revised:obj.set_text(revised)
  if obj.get_fontsize()<6.05:obj.set_fontsize(6.05)
 for ext in formats:f.savefig(fig/(name+'.'+ext),dpi=dpi,facecolor='white')
 plt.close(f)
def num(x,n=3):return f'{x:.{n}f}'.replace('-','−')
def pc(x):
 if pd.isna(x):return '–'
 if x>=.001:return num(x)
 return ('%.1e'%x).replace('e-0','e−').replace('e-','e−')
def intervals(a,l,h,ticks,xlab,yr,zero=True):
 a.set(xlim=(l,h),ylim=(yr-.5,-.5),xticks=ticks,yticks=[])
 a.set_xlabel(xlab,labelpad=2)
 a.spines['left'].set_visible(False);a.tick_params(axis='x',labelsize=6.5,pad=2)
 if zero:a.axvline(0,c=mut,lw=.65,ls=(0,(3,2)),zorder=1)
def ci(a,y,x,lo,hi,c,mark='s',s=4):
 a.errorbar(x,y,xerr=[[x-lo],[hi-x]],fmt=mark,ms=s,mec='white',mew=.4,c=c,capsize=1.9,lw=1.15,zorder=4)
def cq(n):
 d=X(n);cols=list(d.iloc[:,1].unique())
 def mat(v):return d.pivot(index=d.columns[0],columns=d.columns[1],values=v).loc[prefs,cols].replace('<1E-300','0').astype(float).values
 return mat('Correlation'),mat('BH-adjusted P')
def bare(a):
 for sp in a.spines.values():sp.set_visible(False)
 a.set(xticks=[],yticks=[])
def fig1():
 start(8.48)
 src=I('F2_S1_S2_screen')
 labels={'G853':'Sweet coffee house drinks','G745':'Corn flakes','G852':'Strong vegetables (group)'}
 focus={'G857':'Tea with sugar','G740':'Coffee with sugar','G858':'Tea without sugar','G741':'Coffee without sugar'}
 for i,(col,title) in enumerate(zip(['rg','Cogldsc','NonCogldsc'],['EA','Cog EA','NonCog EA'])):
  y=.045+i*1.515
  text(.025,y+.071,'abc'[i],11,black,True)
  a=box(.671,y+.025,6.488,1.385)
  t=src.loc[src[col].notna()].sort_values([col,'food']).reset_index(drop=True)
  n=len(t)
  lim=max(.67,abs(t[col]).max()*1.08)
  a.set(xlim=(-2.8,n+1.8),ylim=(-lim,lim),yticks=[-.5,-.25,0,.25,.5],xticks=[])
  a.tick_params(length=2,pad=2,labelsize=6.5)
  a.spines['bottom'].set_visible(False)
  a.set_ylabel(title+'  ($r_g$)',labelpad=2.6,fontsize=7.95,fontweight='bold')
  a.axhline(0,lw=.57,c=mut)
  a.vlines(t.index,0,t[col],lw=1.7,colors=np.where(t[col]<0,'#e19b85','#78b9ae'))
  for right in (False,True):
   co=sea if right else red
   for j in range(3):
    idx=n-1-j if right else j
    row=t.iloc[idx]
    label=labels.get(row.food,row.food_label)
    v=row[col]
    a.vlines(idx,0,v,color=co,lw=2.04,zorder=3,alpha=.48)
    a.plot(idx,v,'o',ms=2.6,color=co,mec='white',mew=.32,zorder=5)
    yc=(.548-j*.166)*(-1 if right else 1)
    x=n-12 if right else 11
    # The right-angle leader follows the exact column down to its estimate.
    a.annotate(label+' ('+num(v)+')',(idx,v),(x,yc),fontsize=7.1,zorder=7,ha='right' if right else 'left',va='center',
               arrowprops=dict(arrowstyle='-|>',mutation_scale=6.2,lw=.57,color='#0b584e' if right else '#9c331f',shrinkA=1.8,shrinkB=1.46,
                               relpos=(1 if right else 0,.5),connectionstyle='angle,angleA=0,angleB=90,rad=3.0'))
  for plus in (False,True):
   rows=t[t.food.isin(focus)&((t[col]>=0)==plus)]
   for j,(idx,row) in enumerate(rows.iterrows()):
    co=sea if plus else red
    # Order the annotations by each trait's observed rank in this panel.
    x=([99,144] if plus else [19,63])[j]
    v=([.407,.558] if plus else [-.566,-.425])[j]
    a.vlines(idx,0,row[col],color=co,lw=1.91)
    a.plot(idx,row[col],'o',c=co,ms=4.1,mec='white',mew=.49,zorder=5)
    a.annotate(focus[row.food]+' ('+num(row[col])+')',(idx,row[col]),(x,v),
        ha='center',va='center',fontsize=6.84,weight='bold',arrowprops=dict(arrowstyle='-|>',lw=.68,
        color=co,mutation_scale=6.8,shrinkB=2.15,shrinkA=1.2))
 text(3.89,4.66,'Genetic correlation with educational attainment',8.5,black,True,'center')
 head(.022,4.976,'d','Behavioural and health correlates of the four ratings')
 text(3.24,5.279,'Partial Spearman ρ',7.25,ink,False,'right')
 bar=box(3.431,5.212,1.867,.096)
 mpl.colorbar.ColorbarBase(bar,cmap=cm,norm=Normalize(-.14,.14),orientation='horizontal',ticks=[-.14,-.07,0,.07,.14]).ax.tick_params(labelsize=6.7,pad=1)
 p,q=cq(12);labels=['Sleep duration','Television','Computer use','Physical activity','Moderate / vigorous','Walking time','Liking gym','Liking stairs','Liking sweating','Current smoking','Alcohol frequency','BMI','Body fat (%)','Waist / hip','Reasoning','Reaction time','Number memory','Task completion','Mental effort','Life satisfaction','Well-being','PHQ-4','GAD-7']
 x=1.035;k=0;w=.256;dy=.32
 for label,n in [('Lifestyle',11),('Adiposity',3),('Cognition',3),('Tasks',2),('Mental health',4)]:
  band(x,5.61,n*w,.245,label,size=6.9)
  a=box(x,5.897,w*n,4*dy);bare(a);a.set(xlim=(-.5,n-.5),ylim=(3.5,-.5))
  for j in range(n+1):a.axvline(j-.5,c=line,lw=.46)
  for j in range(5):a.axhline(j-.5,c=line,lw=.46)
  for i,j in np.ndindex(4,n):
   val=p[i,j+k]/.14
   if q[i,j+k]>=.05:a.plot(j,i,'x',ms=3.46,mew=.69,c=mut)
   else:a.scatter(j,i,c=[cm(.5+val/2)],s=274*max(.047,min(1,abs(val))),marker='s',edgecolors='none')
  for j in range(n):f.text((x+(j+.535)*w)/W,1-7.246/H,labels[k+j],ha='right',va='top',rotation=62,rotation_mode='anchor',fontsize=7.05)
  x+=w*n+.062;k+=n
 for j,t in enumerate(['Coffee, no sugar','Coffee with sugar','Tea, no sugar','Tea with sugar']):text(.995,5.897+(j+.5)*dy,t,6.95,ink,False,'right')
 save('Fig1')
def fig2():
 start(6.786);live=(out/'Years_as_outcome.csv').exists()
 head(.02,.135,'a','Years of schooling and liking' if live else 'Task ratings and relative preference')
 head(3.79,.135,'b','Sugar reported on dietary recalls')
 if live:
  z=pd.read_csv(out/'Years_as_outcome.csv');z=z[z.model=='YGB'].set_index('exposure').loc[['coffee_without','coffee_with','coffee','tea_without','tea_with','tea']];rows=['Coffee, no sugar','Coffee + sugar','Coffee U − S','Tea, no sugar','Tea + sugar','Tea U − S'];e=z.beta.values;se=z.se.values
 else:
  z=D('task_slopes');rows=['Coffee, completion','Coffee, effort','Tea, completion','Tea, effort'];e=z.pref.values;se=z.se_pref.values
 n=len(e);y=.655;h=1.38
 band(.085,.346,3.49,.24,'');text(.13,.468,'Rating' if live else 'Drink and task',6.7,ink,True)
 text(2.942,.468,'β (95% CI)',6.7,ink,True,'center')
 a=box(1.27,y,1.0,h)
 if live:
  scale=max(abs(e)+1.96*se)*1.13;intervals(a,-scale,scale,[-round(scale*.75,2),0,round(scale*.75,2)],'β (years)',n)
 else:intervals(a,-.004,.059,[0,.025,.05],'β (s.d.)',n)
 for j,l in enumerate(rows):
  co=blue if j<n/2 else sea;yy=y+h*(j+.5)/n
  text(.1,yy,l,6.35);ci(a,j,e[j],e[j]-1.96*se[j],e[j]+1.96*se[j],co)
  places=2 if live else 3
  text(2.95,yy,num(e[j],places)+' ('+num(e[j]-1.96*se[j],places)+', '+num(e[j]+1.96*se[j],places)+')',6.05 if live else 5.8,co,False,'center')
 rule(.09,y+h/2,3.55,y+h/2)
 z=pd.read_csv(out/'WebQ.csv')
 for j,d in enumerate(drinks):
  band(4.22+j*1.47,.346,1.4,.24,d.title());a=box(4.22+j*1.47,.68,1.4,1.355)
  a.set(ylim=(0,82),yticks=[0,20,40,60,80],xticks=[0,1,2],xticklabels=['S > U','Tie','U > S'])
  a.spines['left'].set_visible(False);a.set_axisbelow(True);a.grid(axis='y',color=line,lw=.55);a.tick_params(labelsize=6.4,length=0,pad=3)
  if j:a.set_yticklabels([])
  else:a.set_ylabel('Drinkers (%)',labelpad=1)
  for t,k in enumerate(['sweetened','tie','unsweetened']):
   r=z[(z.drink==d)&(z.preference==k)].iloc[0]
   a.bar(t,100*r.fraction,width=.64,color=[red,'#A8BAC6',sea][t]);a.errorbar(t,100*r.fraction,yerr=[[100*(r.fraction-r.lower)],[100*(r.upper-r.fraction)]],color=ink,lw=.65,capsize=2)
   a.text(t,100*r.upper+2.0,num(100*r.fraction,1),ha='center',fontsize=7,weight='bold')
 text(5.65,2.351,'Higher-rated preparation',7,ink,False,'center')
 head(.02,2.747,'c','Reported intake and liking (Spearman ρ)');head(3.811,2.747,'d','Diet at the highest liking score')
 p,q=cq(10)
 expected=['Coffee total','Tea total','Coffee sugar dose','Tea sugar dose','Alcoholic Beverages','Non-alcoholic Beverages','Dairy','Eggs','Fats and Oils','Fruits','Vegetables','Soybean Products','Nuts and Seeds','Grains','Red and Processed Meat','Poultry','Seafood and Fish','Meat Substitutes','Sweets and Desserts','Savoury Foods and Condiments']
 labels=['Coffee intake','Tea intake','Sugar per coffee','Sugar per tea','Alcoholic drinks','Non-alcoholic drinks','Dairy','Eggs','Fats and oils','Fruit','Vegetables','Soya products','Nuts and seeds','Grains','Red / processed meat','Poultry','Fish and seafood','Meat substitutes','Sweets and desserts','Savoury foods']
 order=np.argsort(-np.nanmax(abs(p),axis=0),kind='stable')[:10]
 intake=X(10);traits=intake.iloc[:,1].unique()
 intake=intake.rename(columns={intake.columns[0]:'Preference',intake.columns[1]:'Trait'})
 labels=[dict(zip(expected,labels)).get(k,k) for k in traits]
 selected=list(traits[order])
 subset=intake.loc[intake.Preference.isin(prefs)&intake.Trait.isin(selected)].copy()
 subset.insert(0,'Display rank',subset.Trait.map({k:v+1 for v,k in enumerate(selected)}))
 subset.sort_values('Display rank',kind='stable').to_csv(out/'Fig2c_top10.csv',index=False)
 for i,t in enumerate(['Coffee','Tea']):band(1.28+1.177*i,3.015,1.155,.23,t,size=7.22)
 for i,t in enumerate(['U','S','U','S']):text(1.28+(i+.5)*.5885,3.379,t,7.4,ink,True,'center')
 a=box(1.28,3.493,2.354,2.715);bare(a);a.set(xlim=(-.5,3.5),ylim=(9.5,-.5))
 for i,k in enumerate(order):
  text(.04,3.493+(i+.5)*2.715/10,labels[k],6.93 if len(labels[k])<19 else 6.23)
  for j in range(4):
   val=p[j,k]/.40
   a.add_patch(Rectangle((j-.491,i-.473),.982,.946,fc=cm(.5+val/2),ec='none'))
   a.text(j,i,num(p[j,k],2).replace('−0.00','0.00'),fontsize=7.55,va='center',ha='center',color='white' if abs(val)>.61 else ink,weight='bold' if abs(val)>.44 else 'normal')
   if q[j,k]>=.05:a.plot(j+.389,i-.265,'x',ms=2.65,mew=.58,c=mut)
 
 bar=box(1.292,6.425,2.323,.084)
 mpl.colorbar.ColorbarBase(bar,cmap=cm,norm=Normalize(-.4,.4),orientation='horizontal',ticks=[-.4,0,.4]).ax.tick_params(labelsize=6.5,pad=1.4)
 a=box(4.303,3.677,2.52,2.52,projection='polar');a.set_theta_offset(np.pi/2);a.set_theta_direction(-1)
 th=np.linspace(0,2*np.pi,16,endpoint=False);a.set_xticks(th,[]);a.set_ylim(0,.92)
 a.set_yticks([.2,.4,.6,.8,.9],[]);a.grid(color=line,lw=.48,ls='--');a.spines['polar'].set_visible(False)
 a.plot(np.linspace(0,2*np.pi,150),np.repeat(.4,150),color=mut,lw=.65,ls='--')
 z=X(11);cols=[blue,'#CA522D',sea,purple];short=['Alcohol','Other\ndrinks','Dairy','Eggs','Fats, oils','Fruit','Vegetables','Soya','Nuts, seeds','Grains','Red meat','Poultry','Fish','Meat\nsubstitutes','Sweets,\ndesserts','Savoury']
 for i,l in enumerate(short):a.text(th[i],1.087,l,ha='center',va='center',fontsize=6.1,clip_on=False)
 for i,l in enumerate(prefs):
  v=z[z.Preference==l]['Difference (SD)'].values
  a.plot(np.r_[th,0],np.r_[v,v[0]]+.4,c=cols[i],lw=1.05,marker='o',ms=1.8,mec='none')
  key(4.01+i%2*1.69,3.063+i//2*.203,l,cols[i],'o',6.2)
 text(5.51,6.692,'Dashed ring, reference mean  •  Steps of 0.2 s.d. to +0.4',6.03,mut,False,'center')
 save('Fig2')
def fig3():
 global shift
 start(9.456);head(.02,.13,'a','Genetic correlations with education by preparation')
 key(5.14,.14,'LDSC',blue)
 s=I('F2_S1_S2_screen').set_index('food');r=I('rating_rg').set_index(['trait1','trait2'])
 hh=I('D16').query("method=='hdl'").set_index('trait1')
 ids=['G741','G740','G738','G858','G857','G855']
 nh=int(hh.rg.reindex(ids).notna().sum()+s.loc[ids,['Coghdl','NonCoghdl']].notna().sum().sum())
 if nh:key(5.99,.14,'HDL' if nh==18 else f'HDL ({nh}/18)',gold,'D')
 else:text(6.02,.14,'HDL unavailable',6.4)

 for i,t in enumerate(['Coffee','Tea']):
  band(1.05+i*3.067,.32,3.02,.215,t)
  for j,u in enumerate(['Unsweetened','Sweetened','U − S']):text(1.55+i*3.067+j*1.022,.657,u,6.95,[sea,red,ink][j],True,'center')
 for i,(l,lab) in enumerate(zip(['edu','Cog','NonCog'],['EA','Cog EA','NonCog EA'])):
  y=.805+i*1.008;a=box(1.05,y,6.13,.942)
  text(.02,y+.46,lab,6.86,ink,True)
  a.set(xlim=(-.5,5.5),ylim=(-.403,.589),xticks=[],yticks=[-.3,0,.3]);a.tick_params(labelsize=6.2,length=0,pad=2)
  a.spines['bottom'].set_visible(False);a.spines['left'].set_visible(False);a.axhline(0,c=mut,lw=.6)
  for j,k in enumerate(ids):
   a.axvspan(j-.488,j+.488,color=['#e8f3f8','#fbedeb','#f7f2df'][j%3],lw=0,zorder=-3)
   v=r.loc[(k,l)];est=v.rg;hdl=hh.rg.get(k,np.nan) if i==0 else s.loc[k,l+'hdl']
   for m,val in enumerate([est,hdl]):
    if not np.isfinite(val):continue
    xx=j+(-.115 if m==0 else .115) if np.isfinite(hdl) else j;co=[blue,gold][m]
    a.vlines(xx,0,val,color=co,lw=.82)
    if m==0:a.errorbar(xx,val,yerr=v.rg_se*1.96,lw=1.1,c=co,capsize=1.7)
    a.plot(xx,val,'o' if m==0 else 'D',ms=4.6,c=co,mec='white',mew=.45)
   a.text(j,.510 if est>0 else .115,num(est),ha='center',va='center',fontsize=6.8,c=blue,weight='bold')
 head(.02,3.925,'b','Genetic correlations between coffee and tea')
 z=D('joint').set_index('contrast').loc[['cross_drink_sweetened_rg','cross_drink_unsweetened_rg','cross_drink_item_preference_rg','cross_drink_item_general_rg']]
 a=box(.491,4.175,6.608,1.174)
 a.set(xticks=range(4),xticklabels=['Sweetened','Unsweetened','Difference (U − S)','Sum (U + S)'],ylabel='$r_g$',ylim=(0,1.245),yticks=[0,.25,.5,.75,1])
 a.tick_params(labelsize=7.05,pad=1.8)
 a.set_axisbelow(True);a.grid(axis='y',color=line,lw=.48)
 for j,(_,v) in enumerate(z.iterrows()):
  a.bar(j,v.estimate,color=[red,sea,purple,blue][j],width=.57)
  a.errorbar(j,v.estimate,yerr=[[v.estimate-v.lower],[v.upper-v.estimate]],fmt='none',capsize=2.45,color=ink,lw=.88)
  a.text(j,v.upper+.067,num(v.estimate),ha='center',va='bottom',size=7.05,weight='bold')
 shift=1.708
 head(.02,4.085,'c','Change across preparations');head(3.17,4.085,'d','NonCog minus Cog')
 key(.38,4.39,'Cog',blue);key(1.584,4.39,'NonCog',red)
 six=D('six_estimates').set_index('contrast');test=interaction();direct=I('D33').set_index('contrast')
 for j,d in enumerate(drinks):
  x=.40+1.385*j;band(x,4.58,1.215,.214,d.title())
  a=box(x,4.935,1.215,1.47);a.set(xlim=(-.32,1.32),ylim=(-.29,.48),yticks=[-.2,0,.2,.4],xticks=[0,1],xticklabels=['S','U']);a.axhline(0,c=mut,lw=.55,ls='--');a.tick_params(labelsize=6.5)
  if j:a.set_yticklabels([])
  for e,co in zip(['Cog','NonCog'],[blue,red]):
   z=six.loc[[ids[j*3+v]+'_'+e for v in [1,0]]]
   a.plot([0,1],z.estimate,'o-',ms=4.5,mec='white',mew=.45,c=co,lw=1.25)
  t=test.iloc[j]
  text(x+.607,6.813,'Δ gap  '+num(t.estimate),6.8,ink,True,'center')
  text(x+.607,7.03,num(t.lower)+' to '+num(t.upper),6.5,ink,False,'center')
  text(x+.607,7.249,'Holm P  '+num(t.holm4,4),6.6,mut,False,'center')
 text(1.63,7.543,'S, sweetened     U, unsweetened',6.5,mut,False,'center')
 y=4.555;dy=.222
 text(3.21,4.397,'Rating',6.5,ink,True);text(5.83,4.397,'Gap (95% CI)',6.5,ink,True,'center');text(7.13,4.397,'Holm P',6.5,ink,True,'right')
 a=box(4.183,y,1.14,dy*11);intervals(a,-.23,.44,[-.2,0,.2,.4],'Difference in $r_g$',11)
 for i,label in [(0,'Coffee'),(4,'Tea'),(8,'Combined')]:
  band(3.2,y+i*dy,3.97,dy-.011,'');text(3.25,y+(i+.5)*dy,label,6.8,ink,True)
 for i,k,l in zip([1,2,3,5,6,7,9,10],['G741','G740','coffee','G858','G857','tea','common','overall'],['Unsweetened','Sweetened','U − S']*2+['U − S','Sum']):
  b=k in ['coffee','tea','common'];r=direct.loc[k+'_NonCog_minus_Cog'] if b else six.loc[k]
  c=sea if i==9 else blue if i!=10 else purple;yy=y+(i+.5)*dy
  text(3.23,yy,l,6.47,c if i>=9 else ink,i>=9)
  if i==9:a.fill([r.lower,r.estimate,r.upper,r.estimate],[i,i-.31,i,i+.31],color=sea)
  else:ci(a,i,r.estimate,r.lower,r.upper,c)
  text(5.99,yy,f'{num(r.estimate)} ({num(r.lower)}, {num(r.upper)})',5.95,ink,i==9,'center')
  text(7.14,yy,pc(r.p_holm_all if b else r.holm10),6.05,c,True,'right')
 text(5.27,7.563,'Single ratings and sum, 10 tests      Direct U − S, 24 tests',6.25,mut,False,'center')
 save('Fig3');shift=0
def mr():
 z=X(3)
 for j in range(2):
  x=.02+j*3.66
  head(x,.126,'ab'[j],['Unsweetened liking → education','Education → unsweetened liking'][j])
  band(x+.04,.345,3.46,.23,'')
  for xx,l in zip([.07,.834,1.5,2.48,3.292],['EA trait','SNPs','IVW','β (95% CI)','BH q']):text(x+xx,.46,l,6.35,ink,True,'left' if l=='EA trait' else 'center')
  a=box(x+1.015,.64,.943,1.827)
  if not j:intervals(a,-.16,.27,[-.1,0,.2],'β',8)
  else:intervals(a,-.08,.84,[0,.4,.8],'β',8)
  for b,d in enumerate(drinks):
   band(x+.04,.64+4*b*1.827/8,3.46,.198,'','#f0f5f6');text(x+.07,.74+4*b*1.827/8,d.title(),6.5,ink,True)
   for i,k in enumerate(['EA','CogEA','NonCogEA']):
    u='Unsweetened '+d;e,o=(k,u) if j else (u,k);r=z[(z.Exposure==e)&(z.Outcome==o)].iloc[0]
    t=b*4+1+i;y=.64+(t+.5)*1.827/8
    text(x+.07,y,k,6.27);text(x+.834,y,str(int(r.SNPs)),6.5,ink,False,'center')
    if r.SNPs==0:
     text(x+2.391,y,'No eligible instruments',6.2,mut,False,'center');continue
    q=r['BH-adjusted P'];c=blue if q<.05 else gray
    a.plot([0,r.Beta],[t,t],lw=5,c=c,alpha=.2)
    lo,hi=r['Lower 95% CI'],r['Upper 95% CI'];ci(a,t,r.Beta,lo,hi,c,'o')
    text(x+2.538,y,num(r.Beta)+' ('+num(lo)+', '+num(hi)+')',5.62,ink,False,'center')
    text(x+3.498,y,pc(q),5.8,c,True,'right')
def miami(cog,y):
 t='cog' if cog else 'noncog';b=2 if cog else 0;pos=(out.parent/'Layers' if (out.parent/'Layers/layout.csv').is_file() else base/'tracks');scale=pd.read_csv(pos/'layout.csv').set_index('chr')
 head(.02,y,'a',('Cog' if cog else 'NonCog')+' and unsweetened liking')
 key(4.38,y,'Lead at P < 5 × $10^{-8}$',red,'o',6.4);key(6.01,y,'Other lead',gold,'o',6.4)
 labels=[{'TMEM161B':.188,'HIST1H4H':.446,'CELF4':.874},{'TMEM161B':.189,'HIST1H4H':.424,'MAD1L1':.61}] if not cog else [{'NEGR1':.109,'FOXP1':.243,'FOXO3':.561,'CEP57':.722},{'NEGR1':.1,'DPP4':.236,'MED27':.659,'ATXN2L':.861}]
 z=X(20);L=X(18)
 for i,d in enumerate(drinks):
  name=t+'__G'+('741' if not i else '858');v=pd.read_csv(base/'tracks'/(name+'.csv.gz')).set_index('SNP')
  starty=y+.348+i*1.196;axes=box(.487,starty,6.642,1.042);a=axes;mx=max(16 if cog else 14,2+np.ceil(-np.log10(v.P_PLACO.min())))
  a.set(xlim=(0,1),ylim=(mx,0) if i else (0,mx),yticks=[0,5,10,15] if cog else [0,5,10],xticks=[])
  a.tick_params(labelsize=6.1,pad=1.5);a.set_ylabel('−log₁₀ P',labelpad=3,fontsize=6.6)
  a.spines['bottom'].set_visible(not i);a.spines['top'].set_visible(bool(i))
  # Embedded background layer only. All tests, points at P <= 1e-5 and labels are tabular.
  if (pos/(name+'_thin.csv.gz')).is_file():
   thin=pd.read_csv(pos/(name+'_thin.csv.gz'))
   xthin=thin.CHR.map(scale.start)+thin.POS/1e6*scale.per_Mb.iloc[0]
   a.scatter(xthin,-np.log10(thin.P_PLACO),c=np.where(thin.CHR%2, '#334f77','#7196b2'),lw=0,s=.26,rasterized=True)
  else:a.imshow(plt.imread(pos/(name+'.png')),extent=[0,1,0,5],origin='upper',aspect='auto',interpolation='none')
  a.axhline(-np.log10(5e-8),ls=(0,(4,2)),lw=.67,c=red);a.axhline(5,ls=':',lw=.53,c=mut)
  p=pairs[b+i];l=L[L['Trait pair']==p].set_index('Lead SNP');h=-np.log10(v.P_PLACO)
  xx=v.CHR.map(scale.start)+v.POS/1e6*scale.per_Mb.iloc[0]
  a.scatter(xx,h,s=2.2,color='#517597',lw=0,alpha=.68)
  hits=l.index;sig=l['PLACO+ P']<5e-8
  for k,clr in [(False,gold),(True,red)]:
   w=hits[sig==k];a.scatter(xx.loc[w],h.loc[w],c=clr,s=15 if k else 7,edgecolor='white',lw=.3,zorder=4)
  for gene,xfrac in labels[i].items():
   obj=z[(z['Trait pair']==p)&(z.Gene==gene)].sort_values('PLACO+ P')
   if obj.empty:continue
   snp=obj.iloc[0]['Lead SNP']
   if snp not in hits or h.loc[snp]<=-np.log10(5e-8):continue
   a.annotate(gene,(xx.loc[snp],h.loc[snp]),(xfrac,mx-.90),ha='center',va='center',fontsize=7.05,style='italic',weight='bold',color=ink,arrowprops=dict(arrowstyle='-',color=mut,lw=.65,shrinkB=2))
  text(.49,y+(.204 if not i else 2.713),d.title()+'     '+str(int(sig.sum()))+' loci',7.1,blue if not i else sea,True)
  if not i:
   for j,r in scale.iterrows():text(.487+6.642*r.mid,y+1.464,str(j),5.7,mut,False,'center')
 text(3.8,y+2.713,'Chromosome (GRCh38)',7,ink,False,'center')
def extra_loci():
 global shift
 start(8.73)
 miami(True,.13)
 head(.02,3.092,'b','Phenotype associations at screened loci')
 key(5.39,3.092,'Coffee',blue,'s');key(6.3,3.092,'Tea',sea,'s')
 short={'Activity / lifestyle / environment':'Activity and lifestyle','Blood cells / haematology':'Blood cells','Body size / composition':'Body composition','Education / socioeconomic':'Education and SES','Glycaemia / lipids / metabolites':'Metabolic traits','Psychiatric / mental health':'Mental health','Gastrointestinal / liver':'Digestive and liver','Other clinical phenotypes':'Other clinical traits','Diet / food preference':'Diet and liking','Immune / inflammation':'Immune traits'}
 for j,lab in enumerate(['NonCog EA','Cog EA']):
  b=j*2
  ph=X(19).pivot(index='Phenotype category',columns='Trait pair',values='Distinct loci').reindex(columns=pairs[b:b+2]).fillna(0)
  ph=ph.loc[ph.sum(axis=1).nlargest(10).index]
  x=.386+3.565*j
  band(x,3.29,3.177,.216,lab)
  a=box(x,3.63,3.177,1.001)
  xx=np.arange(len(ph))
  a.set_axisbelow(True);a.grid(axis='y',color=line,lw=.4)
  for k in range(2):
   bars=a.bar(xx+(.19 if k else -.19),ph.iloc[:,k],width=.36,color=[blue,sea][k])
   a.bar_label(bars,fmt='%d',padding=.8,fontsize=6.05)
  a.set_ylim(0,max(1,ph.values.max())*1.25)
  if not j:a.set_ylabel('Distinct loci',labelpad=.6,fontsize=6.5)
  sub={'Activity and lifestyle':'Activity','Gastrointestinal / liver':'Digestion','Education and SES':'Education','Other clinical traits':'Other traits','Body composition':'Body size','Metabolic traits':'Metabolic','Diet and liking':'Diet','Immune traits':'Immune','Mental health':'Mental health','Cardiovascular':'Cardiovascular'}
  labs=[sub.get(short.get(l,l),short.get(l,l)) for l in ph.index]
  a.set_xticks(xx,labs,rotation=46,ha='right',rotation_mode='anchor')
  a.tick_params(labelsize=6.05,pad=1.1,length=1);a.margins(x=.024)
 head(.02,5.462,'c','Mapping and expression evidence across loci')
 z=X(21);z=z[z['Trait pair'].isin(pairs[:4])].copy()
 cols=[blue,sea,gold,purple,red];ms=['Position','eQTL','MAGMA','Blood','Brain']
 smr={}
 if (base/'run.json').exists():
  import json
  smr=json.loads((base/'run.json').read_text())['smr']
 absent=set()
 for j in range(4):
  track=smr.get(('eduYcog' if j>=2 else 'eduNcog')+'__'+('G741' if j%2==0 else 'G858'))
  if track is not None:
   if not set(track.split())&{'eQTLGen','Whole_Blood'}:absent.add(5*j+3)
   if 'BrainMeta_Cortex' not in track.split():absent.add(5*j+4)
 z=z.drop_duplicates(['Gene','Trait pair']).set_index(['Gene','Trait pair']);genes=z.index.get_level_values(0).unique().tolist()
 z=z.reindex(pd.MultiIndex.from_product([genes,pairs[:4]],names=z.index.names))
 def marks(g):
  return sum(pd.notna(v) and v!='No' for v in z.loc[g].iloc[:,1:].values.flatten())
 genes=sorted([g for g in genes if marks(g)],key=lambda g:(g not in ('TMEM161B','NEGR1'),-marks(g),g))[:28]
 ny=len(genes);top=6.248;h=2.405;x=1.536;w=5.633
 a=box(x,top,w,h);bare(a);a.set(xlim=(-.5,ny-.5),ylim=(19.5,-.5))
 for i,g in enumerate(genes):
  if i%2==0:a.axvspan(i-.5,i+.5,fc='#EFF4F6',ec='none')
  text(x+w*(i+.5)/ny,5.975,g,6.05,ink,i<2,'center',style='italic',rotation=90)
  for j,pair in enumerate(pairs[:4]):
   rr=z.loc[(g,pair)]
   for k,v in enumerate(rr.iloc[1:]):
    if 5*j+k in absent:continue
    positive=(v=='Yes') if k<3 else pd.notna(v)
    a.plot(i,j*5+k,'o',ms=3.42 if positive else 1.07,mec='none',c=cols[k] if positive else '#BACBD1')
    if k>=3 and pd.notna(v) and v<.05:a.plot(i,j*5+k,'o',mfc='none',ms=5.3,mec=ink,mew=.57)
 for col in absent:a.axhspan(col-.47,col+.47,facecolor='white',edgecolor=line,hatch='///',lw=.38)
 for j in range(4):
  band(.04,top+h*j/4,.846,h/4-.012,'',col=['#ebf4f4',pale][j//2])
  text(.46,top+h*(j+.39)/4,['NonCog EA','Cog EA'][j//2],6.73,ink,True,'center')
  text(.46,top+h*(j+.64)/4,['Coffee','Tea'][j%2],6.69,ink,False,'center')
  for k,l in enumerate(ms):text(x-.063,top+h*(j*5+k+.5)/20,l,6.2,ink,False,'right')
  if j:a.axhline(j*5-.5,c=mut,lw=.55)
 for j,t in enumerate(ms):key(.128+(j%2)*.667,5.764+.157*(j//2),t,cols[j],'o',6.22)
 save('FigS6')
def fig4():
 start(7.21);mr()
 head(.02,2.975,'c','Estimates by preparation and direction of analysis')
 z=pd.read_csv(out/'MR_U_minus_S.csv').set_index(['Exposure','Outcome'])
 for u in range(2):
  x=.926+u*3.161
  band(x,3.205,3.05,.235,['Liking → education','Education → liking'][u])
  a=box(x,3.753,3.05,1.478);bare(a);a.set(xlim=(-.5,5.5),ylim=(2.5,-.5))
  for b,drink in enumerate(drinks):
   text(x+.7625+b*1.525,3.60,drink.title(),7.35,ink,True,'center')
   for k,p in enumerate(['Unsweetened '+drink,'Sweetened '+drink,drink.title()+' U minus S']):
    j=3*b+k
    text(x+(j+.5)*3.05/6,5.349,['U','S','U − S'][k],7.15,ink,True,'center')
    for i,m in enumerate(['EA','CogEA','NonCogEA']):
     row=z.loc[(p,m) if not u else (m,p)]
     if not j and not u:text(.859,3.753+(i+.5)*1.478/3,m,7.35,ink,True,'right')
     missing=not np.isfinite(row.Beta)
     col='#f2f3f4' if missing else cm(.5+np.clip(row.Beta/2.1,-.5,.5))
     a.add_patch(Rectangle((j-.488,i-.487),.976,.974,fc=col,lw=0))
     a.text(j,i,('–' if missing else num(row.Beta)),ha='center',va='center',fontsize=7.19,color='white' if not missing and abs(row.Beta)>.65 else ink,weight='bold' if row['BH-adjusted P']<.05 else 'normal')
     if row['BH-adjusted P']<.05:a.plot(j+.38,i-.33,marker='*',color='white' if abs(row.Beta)>.65 else ink,ms=3.1,mew=.5)
  a.axvline(2.5,lw=.66,c=mut)
 head(.02,5.746,'d','Schooling instruments from two GWAS')
 u=pd.read_csv(out/'Schooling_instruments.csv').set_index('food')
 for j,k in enumerate(['G741','G858']):
  r=u.loc[k];x=1.289+j*3.025
  a=box(x,6.179,2.72,.592)
  a.set(xlim=(min(-.05,r.reverse_b-2.25*r.reverse_se,r.ea2_lower-.03),max(1.01,r.reverse_b+2.25*r.reverse_se,r.ea2_upper+.03)),ylim=(1.5,-.5),yticks=[],xticks=[0,.25,.5,.75,1]);a.tick_params(labelsize=6.5,pad=1.1)
  a.axvline(0,c=mut,lw=.55,ls='--');a.spines['left'].set_visible(False)
  text(x+1.36,6.055,['Unsweetened coffee','Unsweetened tea'][j],7.15,ink,True,'center')
  for i,prefix in enumerate(['reverse','ea2']):
   v=r[prefix+'_b'];se=r[prefix+'_se'];yy=6.179+(i+.5)*.592/2
   if j==0:text(.137,yy,['EA4','EA2'][i],7.03,ink,True)
   ci(a,i,v,v-1.96*se,v+1.96*se,[blue,sea][i],['o','D'][i],4.53)
   text(x-.083,yy,num(v),ha='right',size=6.86)
 text(4.17,7.113,'Instrumental-variable estimate (β)',7.0,ink,False,'center')
 save('Fig4')
def fig5():
 global shift
 start(9.386)
 miami(False,.116)
 shift=2.97
 head(.02,.125,'b','Genes mapped to significant loci in each drink')
 z=X(20)
 for j,lab in enumerate(['NonCog','Cog']):
  col=[red,blue][j]
  a=box(.015+j*3.626,.195,3.592,2.742);bare(a);a.set(xlim=(-1.72,1.72),ylim=(-1.56,1.56),aspect='equal')
  lists=[z[z['Trait pair']==k].sort_values(['PLACO+ P','Gene']).drop_duplicates('Gene') for k in pairs[2*j:2*j+2]]
  common=set(lists[0].Gene)&set(lists[1].Gene)
  a.text(0,.213,lab,ha='center',va='center',weight='bold',fontsize=7.58)
  a.text(0,-.183,str(len(common))+' shared',va='center',ha='center',fontsize=6.3)
  for k,S in enumerate(lists):
   # Keep priority genes, then rotate through the loci so one gene-rich interval cannot fill the plot.
   S=S.copy();S['tier']=S.groupby('Lead SNP').cumcount();S['priority']=~S.Gene.isin(common)
   S['highlight']=~S.Gene.isin(['TMEM161B','MEF2C','NEGR1','MAD1L1','CELF4','FOXP1'])
   S=S.sort_values(['highlight','tier','priority','PLACO+ P','Gene']).head(19).sort_values(['Position (bp)','Gene'])
   side=[-1,1][k]
   a.text(side*.429,.006,['Coffee','Tea'][k],size=6.95,ha='center',va='center',weight='bold')
   theta=np.linspace(-1.39,1.39,len(S))
   for (l,sub) in S.assign(angle=theta).groupby('Lead SNP'):
    centre=sub.angle.mean()
    anchor=np.array([side*.684*np.cos(centre),.684*np.sin(centre)])
    a.plot(*anchor,'o',ms=2.8,c=col,zorder=4)
    a.add_patch(PathPatch(MPath([(side*.49,.081*np.sign(centre)),(side*.55,anchor[1]*.67),anchor],[1,3,3]),lw=.43,ec=col,fc='none',alpha=.62))
    for v in sub.itertuples():
     u=v.angle;pt=np.array([side*np.cos(u),np.sin(u)])
     a.add_patch(PathPatch(MPath([anchor,anchor*1.18,pt*.85,pt*.983],[1,4,4,4]),lw=.55,ec=col,fc='none',alpha=.76))
     a.plot(*pt,'o',c=col,ms=2.6,mec='none')
     a.text(*(pt*1.035),v.Gene,ha='left' if k else 'right',va='center',rotation=side*np.rad2deg(u),rotation_mode='anchor',style='italic',fontsize=6.25,weight='bold' if v.Gene in common else 'normal')
 shift=3.66
 head(.02,2.427,'c','Regional associations at 5q14.3')
 head(3.789,2.427,'d','Associations per G allele of rs6452792')
 z=X(23);snps=['rs6452792','rs10061788','rs72771860'];cl=LinearSegmentedColormap.from_list('ld',['#9DAEC3','#428AC2','#099C92','#E39B34','#B72F31'])
 xx=z.POS/1e6;ld=z['LD r²'];order=ld.argsort()
 for j,k in enumerate(z.columns[5:10]):
  a=box(.84,2.988+.448*j,2.719,.405)
  a.set(xlim=(88,89.01),ylim=(0,max(8.9,-np.log10(z[k].min())+.7)),yticks=[0,4,8],xticks=[]);a.tick_params(labelsize=5.7,pad=1,length=1)
  a.axhline(-np.log10(5e-8),ls=(0,(3,2)),lw=.5,color=red);a.axhline(4,c=line,lw=.34)
  a.scatter(xx.iloc[order],-np.log10(z[k].iloc[order]),s=2.55,c=ld.iloc[order],vmin=0,vmax=1,cmap=cl,lw=0)
  for t,s in enumerate(snps):
   ix=z.SNP==s
   if not ix.any():continue
   v=xx[ix].item();hh=-np.log10(z.loc[ix,k].item())
   a.axvline(v,ls=':',lw=.5,c=mut);a.plot(v,hh,'D',c=cl(ld[ix].item()),ms=3.7,mec=ink,mew=.6)
   if j==0:a.annotate(s,(v,8.65),([88.17,88.566,88.904][t],12.85 if t!=1 else 14.45),ha='center',va='center',fontsize=6.07,weight='bold' if not t else 'normal',arrowprops=dict(arrowstyle='-',color=mut,lw=.51),annotation_clip=False)
  text(.616,3.169+.448*j,['NonCog','Coffee','Tea','NonCog ×\ncoffee','NonCog ×\ntea'][j],5.95,ink,True,'right')
  if j==4:a.set_xticks([88,88.2,88.4,88.6,88.8,89]);a.tick_params(axis='x',pad=2,labelsize=6.0)
 text(2.187,5.455,'Chromosome 5 (Mb, GRCh38)',6.6,ink,False,'center')
 text(.07,5.515,'−log₁₀ P',6.4,ink);text(3.764,5.494,'LD $r^2$ with rs6452792',6.47,mut)
 mpl.colorbar.ColorbarBase(box(4.985,5.451,1.864,.076),cmap=cl,norm=Normalize(0,1),orientation='horizontal',ticks=[0,.5,1]).ax.tick_params(labelsize=5.8,pad=1)

 z=pd.read_csv(out/'Alleles_U_minus_S.csv').query("SNP=='rs6452792'")
 a=box(4.7,3.071,1.116,1.824);intervals(a,-.112,.082,[-.1,0,.05],'β',8)
 band(3.705,2.702,3.456,.244,'');text(3.73,2.824,'Trait',6.2,ink,True);text(5.29,2.824,'Effect',6.2,ink,True,'center');text(6.14,2.824,'β',6.2,ink,True,'center');text(7.11,2.824,'Holm P',6.2,ink,True,'right')
 for i,(_,r) in enumerate(z.iterrows()):
  yy=3.071+(i+.5)*1.824/8;co=[ink,ink,sea,red,sea,red,blue,blue][i]
  text(3.736,yy,['NonCog','Cog','Coffee U','Coffee S','Tea U','Tea S','Coffee U − S','Tea U − S'][i],6.15,ink,i<2)
  ci(a,i,r.Beta,r['Lower 95% CI'],r['Upper 95% CI'],co,'s',3.2);text(6.138,yy,num(r.Beta),6.22,co,True,'center');text(7.12,yy,pc(r['Holm P']),6.22,ink,False,'right')
 save('Fig5');shift=0
def supp():
 start(8.12);head(.02,.135,'a','MAGMA gene sets');head(3.82,.135,'b','Mapped-gene enrichment' if (base/'input/Full_26.csv.gz').exists() else 'Metascape pathways')
 cs=[sea,'#7ABEB5',blue,'#8BA9D3'];names=['NonCog, coffee','NonCog, tea','Cog, coffee','Cog, tea']
 for j,l in enumerate(names):key(.18+1.78*j,.446,l,cs[j],'s')
 z=X(25);z=z[z['Trait pair'].isin(pairs[:4])]
 terms=z['Gene set'].unique();n=len(terms);a=box(1.845,.764,1.698,4.01);intervals(a,0,8.5,[0,2,4,6,8],'−log₁₀ P',n,False)
 ntests=int(z.Tests.max()) if 'Tests' in z else int(round((z[z['Bonferroni P per pair']<1]['Bonferroni P per pair']/z[z['Bonferroni P per pair']<1].P).median()))
 a.axvline(-np.log10(.05/ntests),ls='--',c=mut,lw=.6)
 for j,t in enumerate(terms):
  txt=t.replace('Calcium-dependent cell-cell adhesion via plasma membrane cell adhesion molecules','Calcium-dependent cell–cell adhesion').replace('Regulation of catecholamine uptake involved in synaptic transmission','Regulation of synaptic catecholamine uptake').replace('Catecholamine uptake involved in synaptic transmission','Synaptic catecholamine uptake')
  text(1.78,.764+(j+.5)*4.01/n,textwrap.fill(textwrap.shorten(txt,width=75,placeholder='…'),29),6.15,ink,False,'right')
  for m,r in z[z['Gene set']==t].iterrows():
   k=pairs.index(r['Trait pair']);v=-np.log10(r.P);a.barh(j+(k-1.5)*.185,v,height=.154,color=cs[k])
   if r['Bonferroni P across pairs']<.05:a.text(v+.07,j+(k-1.5)*.185,'*',size=8,va='center')
 z=X(26);z=z[z['Trait pair'].isin(pairs[:4])];terms=z.Pathway.unique();n=len(terms);a=box(5.702,.764,1.393,4.01);bare(a);a.set(xlim=(-.5,3.5),ylim=(n-.5,-.5))
 for j in range(4):
  a.axvline(j,c=line,lw=.56,zorder=0);text(5.702+(j+.5)*1.393/4,.669,['N-C','N-T','C-C','C-T'][j],6.1,cs[j],True,'center')
 for j,t in enumerate(terms):
  text(5.635,.764+(j+.5)*4.01/n,textwrap.fill(textwrap.shorten(t,width=72,placeholder='…'),29),6.1,ink,False,'right')
  a.axhline(j,c=line,lw=.44,zorder=0)
  for _,r in z[z.Pathway==t].iterrows():
   k=pairs.index(r['Trait pair']);q=r['BH q']
   if pd.isna(q):a.text(k,j,'–',ha='center',va='center',size=6.4)
   else:a.scatter(k,j,s=min(125,r['Hit genes']*2.83),color=mpl.colormaps['PuBuGn'](.28+.7*min(1,-np.log10(q)/9)) if q<.05 else 'white',edgecolors=mut,lw=.38)
 text(5.5,4.988,'Area, gene count     •     Filled, q < 0.05',6.43,mut,False,'center')
 head(.02,5.344,'c','MAGMA tissue enrichment')
 cb=box(5.685,5.291,1.28,.081);cmap=mpl.colormaps['PuBuGn']
 mpl.colorbar.ColorbarBase(cb,cmap=cmap,norm=Normalize(0,12),orientation='horizontal',ticks=[0,4,8,12]).ax.tick_params(labelsize=6,pad=1)
 text(5.51,5.327,'−log₁₀ P',6.65,mut,False,'right');z=X(27)
 x=1.068
 for i,k in enumerate(['General tissues','Specific brain tissues']):
  q=z[z['Tissue group']==k];cols=q.Tissue.unique();w=len(cols)*.139
  band(x,5.675,w,.21,k, size=6.45)
  a=box(x,5.922,w,.742);bare(a);a.set(xlim=(-.5,len(cols)-.5),ylim=(3.5,-.5))
  for j,v in enumerate(cols):
   f.text((x+(j+.5)*.139)/W,1-6.73/H,textwrap.shorten(v,width=25,placeholder='…'),fontsize=5.56,ha='right',va='top',rotation_mode='anchor',rotation=66)
   for u,p in enumerate(pairs[:4]):
    r=q[(q['Trait pair']==p)&(q.Tissue==v)].iloc[0];val=-np.log10(r.P)
    a.add_patch(Rectangle((j-.5,u-.5),1,1,fc=cmap(min(1,val/12)),ec='white',lw=.38))
    stars='**' if r.iloc[7]<.05 else '*' if r.iloc[6]<.05 else ''
    a.text(j,u+.08,stars,ha='center',va='center',fontsize=6.04,color='white' if val>6.8 else ink)
    if i==0 and j==0:text(x-.042,5.922+(u+.5)*.742/4,names[u],6.05,ink,False,'right')
  x+=w+.083
 save('FigS7')
def draw(folder,ext=('png','pdf'),resolution=375):
 global fig,out,dpi,formats
 out=folder/'Results';fig=folder/'Figures';fig.mkdir(parents=True,exist_ok=True)
 dpi=resolution;formats=ext
 print('Typeface:',font)
 (out/'Typeface.txt').write_text(font+'\n')
 fig1();fig2();fig3();fig4();fig5();extra_loci();supp();graphical();extras()
def graphical():
 start(4.095)
 text(.095,.209,'Educational attainment and liking for coffee and tea',13,ink,True)
 text(.106,.515,'Genetic correlations with years of schooling change sign when the same drink is rated with sugar.',8.45,mut)
 rule(.1,.739,7.12,.739,ink,.9)
 r=I('rating_rg').set_index(['trait1','trait2']);h=D('joint').set_index('contrast')
 for i,(k,c) in enumerate([('Coffee',blue),('Tea',sea)]):
  x=.125+i*2.18;band(x,.91,2.1,.285,k)
  a=box(x+.295,1.405,1.584,1.575);a.set(xlim=(-.32,1.32),ylim=(-.36,.506),xticks=[0,1],xticklabels=['Sweetened','Unsweetened'],yticks=[-.2,0,.2,.4]);a.tick_params(labelsize=7.1)
  a.axhline(0,color=mut,lw=.6,ls='--')
  u=[r.loc[(m,'edu')].rg for m in [['G740','G741'],['G857','G858']][i]]
  a.plot(range(2),u,c=mut,lw=1.1)
  for j,v in enumerate(u):
   a.plot(j,v,'o',c=[red,sea][j],ms=7);a.text(j,v+[-.084,.069][j],num(v),ha='center',size=8.22,color=[red,sea][j],weight='bold')
 band(4.644,.91,2.457,.285,'Combined preference')
 text(5.85,1.478,'Unsweetened − sweetened',7.3,mut,False,'center')
 a=box(5.35,1.634,1.684,1.34);intervals(a,0,.465,[0,.2,.4],'Genetic correlation',2,False)
 for j,k in enumerate(['NonCog','Cog']):
  z=h.loc['common_'+k];co=[sea,blue][j];a.barh(j,z.estimate,color=co,height=.46)
  text(5.306,1.634+1.34*(j+.5)/2,k,6.8,ink,True,'right')
  a.text(z.estimate+.018,j,num(z.estimate),va='center',fontsize=7.4,color=co,weight='bold')
 rule(.1,3.537,7.12,3.537,line)
 text(.12,3.798,'Coffee–tea preference   '+num(h.loc['coffee_tea_rg','estimate']),8.3,ink,True)
 t=h.loc['common_NonCog_minus_Cog'];text(7.082,3.798,'NonCog − Cog   '+num(t.estimate)+'  (95% CI '+num(t.lower)+' to '+num(t.upper)+')',8.05,ink,True,'right')
 save('Graphical_Abstract')

def tile(a,Z,rows,cols,cap,fmt='.2f',size=6.6,mark=None,div=True):
 Z=np.asarray(Z,float)
 n,m=Z.shape
 bare(a);a.set(xlim=(-.5,m-.5),ylim=(n-.5,-.5))
 a.set_xticks(range(m),cols);a.set_yticks(range(n),rows);a.tick_params(length=0,pad=3,labelsize=6.9)
 for i,j in np.ndindex(Z.shape):
  v=Z[i,j]
  if not np.isfinite(v):continue
  u=np.clip(v/cap,-1,1)
  a.add_patch(Rectangle((j-.495,i-.49),.99,.98,fc=cm(.5+.345*u) if div else mpl.colormaps['Blues'](.04+.52*u),ec='white',lw=.5))
  a.text(j,i,format(v,fmt).replace('-','−')+('*' if mark is not None and mark[i,j] else ''),size=size,ha='center',va='center')
def axes(a,ylabel=None):
 a.tick_params(labelsize=6.9,pad=2);a.set_axisbelow(True);a.grid(axis='y',color=line,lw=.42)
 if ylabel:a.set_ylabel(ylabel)
def extras():
 start(6.48)
 d=I('D01')
 # Labels are a display aid, never a filter on the outcomes in the actual run.
 ys=list(d.outcome.drop_duplicates())
 if 'edu' not in ys or d.outcome.isna().any() or d.duplicated(['outcome','food']).any():
  raise ValueError('S1 requires a unique food by outcome grid including edu')
 if not d.groupby('outcome').food.nunique().eq(182).all() or d.food.nunique()!=182:
  raise ValueError('S1 requires the same 182 food IDs for every outcome')
 short={'ad':'AD','asthma':'Asthma','dementia':'Dementia','edu':'Education','mdd':'MDD',
        'anxiety':'Anxiety','depress':'Depression','bald0':'Baldness','bmi':'BMI'}
 if set(ys)=={'anxiety','mdd','bald0','bmi','edu'}:
  ys=['anxiety','mdd','bald0','bmi','edu']
  short['mdd']='Depression'
 names={k:short.get(k,k) for k in ys}
 print('S1 outcomes:',', '.join(ys))
 head(.02,.15,'a','Distribution of genetic correlations');head(3.85,.15,'b','Discoveries at 5% FDR')
 a=box(.49,.57,3.01,2.02);axes(a,'$r_g$');a.axhline(0,c=mut,ls=':',lw=.6)
 b=box(4.35,.57,2.74,2.02);axes(b,'Liking traits')
 for i,k in enumerate(ys):
  r=d[d.outcome==k];vals=r.rg.dropna().values
  if len(vals)>1 and np.ptp(vals)>0:
   a.violinplot(vals,[i],widths=.84,showextrema=False)['bodies'][0].set(facecolor=blue,alpha=.18)
  a.scatter(i+.16*np.sin(np.arange(len(vals))*4.13),vals,s=3.7,c=np.where(vals>=0,sea,red),alpha=.77,lw=0)
  if len(vals):a.plot(i,np.median(vals),'_',ms=10,mew=1.4,c=ink)
  else:a.text(i,.5,'NA',transform=a.get_xaxis_transform(),ha='center',size=6.5)
  for ix,m in enumerate([r.rg.lt(0),r.rg.gt(0)]):
   ct=(m&r.rg_q.lt(.05)).sum()
   b.bar(i+(ix-.5)*.38,ct,width=.372,color=[red,sea][ix]);b.text(i+(ix-.5)*.38,ct+1.2,str(ct),size=6.8,ha='center')
 for axis in [a,b]:
  axis.set_xticks(range(len(ys)),[names[t] for t in ys],rotation=22,ha='right');axis.set_xlim(-.57,len(ys)-.43)
 b.set_ylim(0,b.get_ylim()[1]*1.15)
 key(4.92,.39,'Negative',red,'s');key(6.05,.39,'Positive',sea,'s')
 head(.02,3.355,'c','Food-liking traits ordered by their correlation with schooling')
 mat=d.pivot(index='outcome',columns='food',values='rg').loc[ys,I('F2_S1_S2_screen').sort_values('rg').food]
 a=box(.91,3.745,6.176,.98);bare(a);a.imshow(mat,aspect='auto',cmap=cm,vmin=-.55,vmax=.55,interpolation='none')
 a.set_yticks(range(len(ys)),[names[t] for t in ys]);a.tick_params(length=0)
 for v in range(len(ys)):a.axhline(v+.5,color='white',lw=.65)
 mpl.colorbar.ColorbarBase(box(5.62,3.29,1.36,.068),cmap=cm,norm=Normalize(-.55,.55),orientation='horizontal',ticks=[-.5,0,.5]).ax.tick_params(labelsize=6.2,pad=1)
 head(.02,5.00,'d','Individual ratings and direct preference contrasts')
 ids=['G741','G740','G738','G858','G857','G855']
 z=mat[ids];q=d.pivot(index='outcome',columns='food',values='rg_q').loc[ys,ids]
 tile(box(.91,5.24,6.176,.88),z,[names[t] for t in ys],['Coffee U','Coffee S','Coffee U − S','Tea U','Tea S','Tea U − S'],.42,'.2f',6.7,q.values<.05)
 text(5.89,5.008,'*   BH q < 0.05',6.6)
 save('FigS1')
 start(5.97)
 head(.02,.14,'a','Agreement between estimators')
 s=I('F2_S1_S2_screen');h=I('D16').query("method=='hdl'").set_index('trait1')
 for j,k in enumerate(['Overall','Cog','NonCog']):
  if j:
   z=s.set_index('food')[[k+'ldsc',k+'hdl']].dropna()
  else:z=s.set_index('food')[['rg']].join(h.rg.rename('hdl')).dropna()
  x=.47+2.378*j;band(x,.39,1.86,.228,'EA' if j==0 else k)
  a=box(x,.729,1.86,1.816);axes(a,'HDL' if j==0 else None)
  a.set(xlim=(-.62,.66),ylim=(-.62,.66),xticks=[-.5,0,.5],yticks=[-.5,0,.5],xlabel='LDSC')
  a.plot([-.6,.6],[-.6,.6],ls='--',lw=.7,c=mut)
  a.axvline(0,c=line,lw=.43)
  for v in [False,True]:
   b=z[z.index.isin(ids)==v]
   a.scatter(b.iloc[:,0],b.iloc[:,1],s=24 if v else 9,c=red if v else blue,lw=.28,ec='white',alpha=.88)
  a.text(-.55,.512,f'{len(z)} paired fits' if len(z) else 'HDL unavailable',size=6.8)
 head(.02,3.17,'b','Partial genetic correlations with years of schooling')
 u=pd.read_csv(out/'Partial_U_minus_S.csv')
 for j,title in enumerate(['Coffee','Tea']):
  x=1.102+3.014*j;band(x,3.467,2.947,.23,title)
  c=u.pivot(index='Adjustment',columns='Preference',values='Correlation').loc[['Unadjusted','CogEA','NonCogEA'],['Unsweetened '+title.lower(),'Sweetened '+title.lower(),title+' difference']]
  q=u.pivot(index='Adjustment',columns='Preference',values='P').loc[c.index,c.columns].values
  tile(box(x,3.777,2.947,1.125),c,['Marginal','Given Cog EA','Given NonCog EA'] if not j else ['']*3,['Unsweetened','Sweetened','U − S'],.42,'.3f',7.8,q<.05/18)
 text(.173,5.49,'Red points identify the six drink traits. The dashed line denotes equality.',7)
 text(.173,5.747,'*   P < 0.05/18. Conditioning uses a common variant panel. The marginal fits in a use pair-specific panels.',7)
 save('FigS2')
 start(6.13)
 z=I('D06');dist=I('D03');s=D('decomposition')
 labels=['S > U','Tie','U > S'];order=['sweetened','tie','unsweetened'];cols=[red,'#b7c3ce',sea]
 head(.02,.154,'a','Preference distribution');head(3.78,.154,'b','Drinkers reporting added sugar')
 for i,t in enumerate(labels):key(.55+i*.94,.492,t,cols[i],'s')
 key(4.27,.492,'No degree',blue,'s');key(5.705,.492,'Degree',gold,'s')
 a=box(.476,.756,2.965,1.626);axes(a,'Participants (%)')
 a.set(ylim=(0,101),xticks=[0,1,2.35,3.35],xticklabels=['No degree','Degree']*2)
 for j,d in enumerate(drinks):
  for g in (0,1):
   r=dist[(dist.drink==d)&(dist.degree==g)].set_index('group').loc[order]
   y=0
   for t,v in enumerate(r.fraction*100):
    a.bar(j*2.35+g,v,bottom=y,color=cols[t],width=.73)
    a.text(j*2.35+g,y+v*.5,num(v,1),ha='center',va='center',color='white' if t!=1 else ink,fontsize=6.5);y+=v
  text(1.16+1.58*j,2.789,d.title(),7,b=True,ha='center')
  b=box(4.172+j*1.545,.756,1.41,1.626);axes(b,'Drinkers (%)' if not j else None)
  b.set(ylim=(0,82),xticks=[0,1,2],xticklabels=labels)
  if j:b.set_yticklabels([])
  for g in (0,1):
   v=z[(z.drink==d)&(z.degree==g)].set_index('preference').loc[order]
   pct=v.drinkers_with_documented_sugar/v.drinkers
   b.bar(np.arange(3)+(g-.5)*.36,100*pct,color=[blue,gold][g],width=.346,yerr=196*np.sqrt(pct*(1-pct)/v.drinkers),capsize=1.5,error_kw={'lw':.68})
  text(4.886+j*1.545,2.789,d.title(),7,b=True,ha='center')
 head(.02,3.216,'c','Composition and within-group differences');head(3.78,3.216,'d','Recall coverage and reporting')
 for j,d in enumerate(drinks):
  b=box(.45+1.633*j,3.794,1.478,1.58);axes(b,'Percentage points' if not j else None);b.axhline(0,c=ink,lw=.55)
  r=s[s.drink==d].set_index('term').estimate
  vals=r.loc[['composition','within','gap']].values
  bot=[0,vals[0],0]
  b.bar(range(3),vals,bottom=bot,color=[sea,gold,blue],width=.76)
  for i,v in enumerate(vals):
   b.text(i,bot[i]+v-.23,num(v,2),ha='center',va='top',size=6.5)
  b.set_ylim(min(-9.,min(vals)-1.5),.25);b.set_xticks(range(3),['Mix','Within','Total'])
  band(.45+j*1.633,3.492,1.47,.206,d.title(),size=6.7)
  m=z[z.drink==d].groupby('preference').sum(numeric_only=True).loc[order]
  arr=np.c_[m.drinkers/1000,m.drinking_days/1000,100*m.positive_sugar_days/m.drinking_days]
  tile(box(4.36,3.727+j*.982,2.72,.625),arr,labels,['Drinkers (k)','Days (k)','Sugar (%)'] if j else ['']*3,180,'.1f',7,div=False)
  band(4.36,3.492+j*.982,2.72,.195,d.title(),size=6.6)
 text(.13,5.92,'Mix, preference composition. Within, degree difference at fixed preference. Sugar (%), drinking days with documented sugar.',6.75)
 save('FigS3')
 start(6.35)
 z=I('behaviour')
 head(.02,.155,'a','Task scores and liking ratings');head(3.794,.155,'b','Paired contrasts in the same individuals')
 key(.58,.49,'Unsweetened',sea,'s');key(2.031,.49,'Sweetened',red,'s')
 key(4.251,.49,'U − S',blue,'s');key(5.47,.49,'Mean rating',gold,'s')
 c=D('task_slopes');labs=['Coffee\ncompletion','Coffee\neffort','Tea\ncompletion','Tea\neffort']
 for j in (0,1):
  a=box(.51+3.677*j,.746,2.94,1.714);axes(a,'Rating points' if not j else 'Effect (s.d.)')
  a.set_xticks(range(4),labs);a.axhline(0,lw=.62,c=ink)
  for k in (0,1):
   if j:v=c[['pref','mean'][k]];se=c[['se_pref','se_mean'][k]]
   else:
    u=z[z.model=='rating_points'].set_index(['outcome','exposure']).loc[[(r.drink+['_without','_with'][k],r.predictor) for r in c.itertuples()]]
    v=u.beta;se=u.se
   a.bar(np.arange(4)+(k-.5)*.36,v,width=.349,yerr=1.96*se,capsize=2,error_kw={'lw':.72},color=[[sea,red],[blue,gold]][j][k])
 head(.02,3.184,'c','Sample size and model sensitivity')
 b=z[z.model.isin(['available','conditional','common_sample'])&z.outcome.isin(drinks)]
 edu='edu' if z.exposure.eq('edu').any() else 'degree'
 idx=[(d,t) for d in drinks for t in ['completion','effort','reasoning',edu]]
 fields=['available','conditional','common_sample']
 for i,lab in enumerate(['Number of respondents','Standardised slope']):
  a=box(1.296+2.953*i,3.846,2.85,1.77)
  m=b.pivot(index=['outcome','exposure'],columns='model',values='n' if not i else 'beta').loc[idx,fields]
  band(1.296+2.953*i,3.523,2.85,.242,lab)
  tile(a,m,[d.title()+' · '+('years' if t=='edu' else t) for d,t in idx] if not i else ['']*8,['Available','Conditional','Matched'],m.max().max() if not i else np.max(abs(m.values)),',.0f' if not i else '.3f',7.1,div=bool(i))
 text(.21,6.126,'Effects are per s.d. of task score, reasoning or years of schooling. Error bars show 95% confidence intervals.' if edu=='edu' else 'Effects are per s.d. of task score or reasoning. Degree status is binary. Error bars show 95% confidence intervals.',6.9)
 save('FigS4')
 start(6.74)
 lead=I('leads');q=I('variant_qc');v=I('variants')
 head(.02,.16,'a','Lead variants on chromosome 16')
 a=box(.582,.502,6.46,1.461);axes(a,'−log₁₀ P')
 names={'G738':'Coffee U − S','G855':'Tea U − S','G741':'Coffee U','G740':'Coffee S','G858':'Tea U','G857':'Tea S'}
 r=lead[(lead.CHR.astype(str)=='16')&lead.trait.isin(names)].copy()
 if len(r):
  for t in r.itertuples():
   x=t.POS/1e6;y=-np.log10(t.P);c=blue if names[t.trait].startswith('Coffee') else sea
   a.vlines(x,0,y,lw=1.02,color=c,ls=':' if t.trait in ('G738','G855') else '-')
   a.plot(x,y,'D' if '−' in names[t.trait] else 'o',ms=5.2,color=c)
   a.annotate(names[t.trait],(x,y),xytext=(0,6),textcoords='offset points',ha='center',size=6.7)
  a.margins(x=.13,y=.22);a.set_ylim(bottom=0);a.ticklabel_format(useOffset=False);a.set_xlabel('Chromosome 16 (Mb, GRCh38)')
 else:a.text(.5,.5,'No chromosome 16 leads',ha='center',transform=a.transAxes)
 head(.02,2.659,'b','Association statistics for selected variants')
 edu='edu' if v.outcome.eq('edu').any() else 'degree'
 targets=['coffee_without','coffee_with','coffee','tea_without','tea_with','tea',edu,'completion','effort','reasoning']
 q=q[q.SNP.isin(v.exposure)].sort_values(['chrom','position'],key=lambda z:z.astype(float))
 arr=v.assign(Z=v.beta/v.se).pivot(index='exposure',columns='outcome',values='Z').loc[q.SNP,targets]
 sig=v.pivot(index='exposure',columns='outcome',values='p_holm').loc[q.SNP,targets].values<.05
 top=3.16;h=2.483
 for i,t in enumerate(['Coffee','Tea','Education and behaviour']):
  band(1.206+(.581*3)*i,2.90,.581*(3 if i<2 else 4)-.024,.208,t)
 a=box(1.206,top,5.808,h)
 tile(a,arr,[r.SNP+' ('+r.alt+')' for r in q.itertuples()],['U','S','U − S']*2+['Years' if edu=='edu' else 'Degree','Task','Effort','Reasoning'],5,'.1f',6.6,sig)
 text(.11,6.146,'Z score per alternate allele',7);text(.11,6.427,'*   Holm P < 0.05 across 130 planned tests',6.95)
 mpl.colorbar.ColorbarBase(box(4.827,6.197,2.055,.101),cmap=cm,norm=Normalize(-7.25,7.25),orientation='horizontal',ticks=[-5,0,5]).ax.tick_params(pad=1)
 save('FigS5')
