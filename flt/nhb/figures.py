"""Regenerate the paper's figures. Aggregate data only. Uses no old figure as an input."""
from pathlib import Path
import numpy as np, pandas as pd
import io, sys, json, zipfile, tarfile, hashlib, math, argparse
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt, patches as P, colors as C, font_manager
from matplotlib.path import Path as Pt
from scipy.stats import chi2, norm
fonts={f.name for f in font_manager.fontManager.ttflist}
font='Liberation Sans' if 'Liberation Sans' in fonts else 'DejaVu Sans'
mpl.rcParams.update({'font.family':font,'font.size':9.4,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'FLT_NHB','axes.unicode_minus':True,'lines.solid_capstyle':'round','axes.linewidth':.65,'axes.labelcolor':'#1e3541','xtick.color':'#405761','ytick.color':'#405761','text.color':'#172F3C','mathtext.fontset':'dejavusans'})
ink='#152D3D';grey='#46606C';rule='#C9D6DA';faint='#EFF4F4';white='#FFFFFF'
teal='#00796E';blue='#326BA6';red='#B6424D';rust='#A9572B';plum='#7955A0';gold='#D69730';green='#267558'
sug='#BC4749';uns='#00796F'
def mix(col,v=0.15,bg='white'):
    return C.to_hex((1-v)*np.array(C.to_rgb(bg))+v*np.array(C.to_rgb(col)))
def fmt(v,n=3):return f'{v:.{n}f}'.replace('-','−')
def interval(t):return fmt(t.lower)+' to '+fmt(t.upper)
def hd(x,y,k,title):
    T(x,y,k,13.8,ink,1)
    T(x+23,y+.3,title,11.1,ink,1)
def T(x,y,s,fs=9.3,col=ink,b=0,ha='left',**kw):
    return ax.text(x,y,s,fontsize=fs,c=col,ha=ha,va='center',fontweight='bold' if b else 'normal',zorder=kw.pop('zorder',8),**kw)
def ctr(x,y,s,*args,**kw):return T(x,y,s,*args,ha='center',**kw)
def L(x,y,u,v,col=rule,w=.8,z=1,**kw):
    ax.plot([x,u],[y,v],lw=w,c=col,zorder=z,**kw)
def box(x,y,w,h,col,ec='none',lw=.6,z=2):
    ax.add_patch(P.Rectangle((x,y),w,h,facecolor=col,edgecolor=ec,linewidth=lw,zorder=z))
def ellipse(x,y,w,h,col,ec='none',lw=.9,z=3,ang=0):
    ax.add_patch(P.Ellipse((x,y),w,h,angle=ang,fc=col,ec=ec,lw=lw,zorder=z))
def point(x,y,col,r=4,shape='o',ec='white',ew=.75,z=5):
    ax.scatter([x],[y],s=(r*1.52)**2,c=[col],marker=shape,edgecolors=ec,linewidths=ew,zorder=z)
def arrow(x,y,u,v,c=grey,sty='-|>',lw=1.25,rad=0,ms=10):
    ax.add_patch(P.FancyArrowPatch((x,y),(u,v),arrowstyle=sty,linewidth=lw,mutation_scale=ms,connectionstyle='arc3,rad='+str(rad),color=c,zorder=2))
def canvas(h):
    global fig,ax,H
    H=h
    fig=plt.figure(figsize=(7.5,h/100),facecolor='white')
    ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,750),ylim=(h,0));ax.axis('off')
def save(name):
    import re
    for item in fig.findobj(mpl.text.Text):
        old=item.get_text()
        new=re.sub(r'\b(NonCog|Cog)(?:EA\b|\b(?! EA\b))',r'\1 EA',old)
        if new!=old:item.set_text(new)
    fig.canvas.draw()
    for z in ax.texts:
        r=z.get_window_extent(fig.canvas.get_renderer())
        if r.x0<0 or r.x1>fig.bbox.x1+.01 or r.y0<0 or r.y1>fig.bbox.y1:print("Figure boundary",name,z.get_text())
    for ext in ['pdf','png','svg']:
        f=dest/(name+'.'+ext)
        fig.savefig(f,dpi=dpi,facecolor='white',metadata={'Creator':'FLT study'} if ext!='png' else None)
    plt.close(fig)
def sub(x,y,w,h):
    a=fig.add_axes([x/750,1-(y+h)/H,w/750,h/H])
    for o in ['top','right']:a.spines[o].set_visible(False)
    for o in ['bottom','left']:a.spines[o].set_color('#95A9B0')
    a.tick_params(length=2.5,pad=3,labelsize=8.2,width=.6)
    a.set_axisbelow(True)
    return a
def heat(x,y,w,h,val,scale=1,dec=3,withtext=True,pair=(red,teal),fs=9.4,label=None,divide=1):
    col=pair[int(val>=0)];t=min(abs(val)/scale,1)
    fill=mix(col,.04+.96*t)
    box(x+divide/2,y+divide/2,w-divide,h-divide,fill)
    if withtext:ctr(x+w/2,y+h/2,fmt(val,dec) if label is None else label,fs,white if t>.68 else ink,1)
def cbar(x,y,w,lim,pair=(red,teal),flabel=None):
    for j in range(100):
        v=(j-49.5)/49.5;box(x+w*j/100,y,w/100+.15,7,mix(pair[int(v>=0)],abs(v)))
    for i,t in enumerate(['−'+str(lim),'0',str(lim)]):ctr(x+i*w/2,y+17,t,7.9,grey)
    if flabel:T(x-9,y+3,flabel,8.6,grey,0,'right')
def cup(x,y,s=1,tea=False):
    c=green if tea else rust
    def tr(u,v):return x+s*u,y+s*v
    ellipse(x,y+18*s,68*s,6*s,'#DEE6E6')
    ellipse(x+21*s,y-1*s,18*s,19*s,'white',c,2.7*s)
    ax.add_patch(P.PathPatch(Pt([tr(*uv) for uv in [(-23,-10),(-22,14),(-8,16),(8,16),(22,14),(23,-10),(-23,-10)]],[1,3,3,2,3,3,2]),fc=c,ec=c,lw=s,zorder=4))
    ellipse(x,y-10*s,46*s,13*s,'white',c,1*s,5)
    ellipse(x,y-9*s,40*s,8*s,'#C88734' if tea else '#622D19',z=6)
    if tea:
        L(*tr(7,-9),*tr(12,3),'#F7DC91',1*s,7)
        box(*tr(9,2),7*s,7*s,'#FFDC82',z=7)
    else:
        ellipse(x,y+5*s,6*s,10*s,'#F7DEB1',z=7,ang=32);L(*tr(-2,8),*tr(2,2),rust,s*.65,8)
    for i in (-6,5):
        ax.add_patch(P.PathPatch(Pt([tr(i,-21),tr(i+6,-27),tr(i-5,-27),tr(i,-33)],[1,4,4,4]),ec=mix(c,.64),lw=s,fc='none',zorder=3))
def load_data(src):
    global B,ea,items,N,R,Q,E,co,j,dr,drinks,comp,idx,gp,kw
    with zipfile.ZipFile(src/'Source_Data.zip') as z:
        B={int(n[1:3]):pd.read_csv(io.BytesIO(z.read(n)),float_precision='round_trip') for n in z.namelist() if n.startswith('D') and n.endswith('.csv')}
        S=pd.read_csv(io.BytesIO(z.read('Covariance/items/S.csv')),index_col=0)
        assert list(S.index)==['G741','G740','G858','G857','edu']
        R=S.values/np.sqrt(np.outer(S.values.diagonal(),S.values.diagonal()))
        state=json.loads(z.read('status.json'))
        assert not state['gwas_adjustments'] and not state['mvmr_used'] and set(state['joint'].values())=={'ok'}
    ea=B[1].query("outcome=='edu'").sort_values('rg').set_index('food')
    N=B[12].set_index('id').N_min.astype(int)
    Q=B[33].set_index('contrast'); E=B[35].set_index('contrast')
    assert len(Q)==24 and Q.status.eq('ok').all() and len(ea)==182
    items=['G740','G741','G857','G858','G738','G855','G739','G856']
    idx=dict(zip(items,['Coffee + sugar','Coffee, no sugar','Tea + sugar','Tea, no sugar','Coffee preference','Tea preference','Coffee maximum','Tea maximum']))
    drinks=['coffee','tea']
    dr={'coffee':rust,'tea':green,'common':ink}
    with tarfile.open(src/'flt_sweet_edu.tar.gz') as a:
        comp=pd.DataFrame(index=ea.index)
        for typ in ('Cog','NonCog'):
            data=pd.read_csv(a.extractfile('genetics/components/'+typ+'-pairs.csv'))
            for meth in ('ldsc','hdl'):
                vals=data[(data.method==meth)&(data.status=='ok')].set_index('trait1').rg.copy()
                vals.loc[['G738','G855']]*=-1
                comp[typ+meth]=vals
    assert comp.shape==(182,4) and comp.notna().all().all()
    gp=B[6].groupby(['drink','preference'],sort=False)[['drinkers','drinkers_with_documented_sugar']].sum()
    gp['pct']=100*gp.drinkers_with_documented_sugar/gp.drinkers
    kw=['unsweetened','tie','sweetened']
    ea[['food_label','rg','rg_se','rg_q']].join(comp).to_csv(data_dir/'F2_S1_S2_screen.csv')
    pd.DataFrame(R,index=S.index,columns=S.index).to_csv(data_dir/'F2_item_correlations.csv')
    gp.to_csv(data_dir/'F3_recall_counts.csv')
    for k in [1,2,3,4,5,6,9,10,12,13,14,15,16,17,19,20,30,33,34,35,36]:
        B[k].to_csv(data_dir/f'D{k:02d}.csv',index=False)
def component_scatter(a,meth):
    u='Cog'+meth;v='NonCog'+meth
    m=comp.drop(index=['G738','G855'])
    a.scatter(m[u],m[v],s=17,facecolors='#B1C5CE',edgecolors='white',lw=.4)
    a.set_xlim(-.55,.6);a.set_ylim(-.55,.6)
    a.set_xticks([-.5,-.25,0,.25,.5]);a.set_yticks([-.5,-.25,0,.25,.5])
    a.set_xlabel('Genetic correlation with Cog',labelpad=3);a.set_ylabel('Genetic correlation with NonCog',labelpad=3)
    a.plot([-.55,.6],[-.55,.6],color=grey,lw=.95,ls=(0,(4,4)))
    a.axhline(0,color=rule,lw=.8,zorder=0);a.axvline(0,color=rule,lw=.8,zorder=0)
    for k,name,xy,cl in [('G738','Coffee',(.355,.22),rust),('G855','Tea',(-.10,.50),green)]:
        xx,yy=comp.loc[k,[u,v]]
        a.scatter(xx,yy,c=cl,edgecolors='white',lw=.65,zorder=6,s=49)
        a.annotate(name,(xx,yy),xy,fontsize=9.5,color=cl,ha='center',weight='bold',bbox=dict(fc='white',ec='none',pad=.6),arrowprops=dict(arrowstyle='-',color=cl,lw=1),zorder=7)
def flow(drink,X,y):
    g=B[3].query('drink==@drink').set_index(['degree','group'])
    mat=np.array([[int(g.loc[(d,k),'n']) for k in kw] for d in [1,0]])
    colors=[uns,'#B39A62',sug];x1=X+81;x2=X+257;mass=191
    sf=mass/177463
    height=mat*sf; row=height.sum(axis=1);col=height.sum(axis=0)
    a=np.r_[y,y+row[0]+30];b=np.r_[y,y+col[0]+15,y+col[:2].sum()+30]
    for i,lab in enumerate(['Degree','No degree']):
        c=[blue,'#879BAB'][i]
        box(x1-8,a[i],8,row[i],c)
        T(x1-13,a[i]+row[i]/2-10,lab,8.65,ink,1,'right')
        T(x1-13,a[i]+row[i]/2+8,f'{mat[i].sum():,}',8.5,grey,0,'right')
        for k in range(3):
            y1=a[i]+height[i,:k].sum();y2=b[k]+height[:i,k].sum();h=height[i,k]
            xx=(x1+x2)*.5
            pp=Pt([(x1,y1),(xx,y1),(xx,y2),(x2,y2),(x2,y2+h),(xx,y2+h),(xx,y1+h),(x1,y1+h),(x1,y1)],[1,4,4,4,2,4,4,4,2])
            ax.add_patch(P.PathPatch(pp,fc=colors[k],alpha=.52 if i==0 else .34,ec='white',lw=.3,zorder=2))
            if k==0:
                T(x1+9,y1+h*.5,f'{mat[i,k]/mat[i].sum():.1%}',9.65,ink,1)
    for k,lab in enumerate(['No sugar','Equal','Sugar']):
        box(x2,b[k],8,col[k],colors[k])
        T(x2+14,b[k]+col[k]/2-7,lab,8.7,ink,1)
        T(x2+14,b[k]+col[k]/2+9,f'{mat[:,k].sum():,}',8.3,grey)
def fig3():
    canvas(686)
    for j,d in enumerate(drinks):
        X=8+j*377
        hd(X,17,'ab'[j],d.title()+' ratings by degree status')
        n=int(B[3].query('drink==@d').n.sum())
        T(X+3,45,f'{n:,} participants',9,grey)
        flow(d,X+3,71)
        g=B[30].iloc[j]
        T(X+3,317,'Gap in unsweetened preference',8.9,ink)
        T(X+343,317,'+'+fmt(g.unadjusted_gap_pp,1)+' pp',10,dr[d],1,'right')
    L(8,339,740,339)
    hd(8,362,'c','Reported sugar use by stated preference')
    T(9,388,'Drinkers with at least one report of added sugar',9.3,grey)
    for j,name in enumerate(['No sugar','Equal','Sugar']):ctr(150+j*106,421,name,9.4,ink,1)
    for i,d in enumerate(drinks):
        T(9,459+60*i,d.title(),9.55,ink,1)
        for k,lab in enumerate(kw):
            a=gp.loc[(d,lab)];t=a.pct/75
            x=98+106*k;y=434+i*60
            box(x,y,104,58,mix('#9E364D',.05+.95*t))
            clr=white if t>.56 else ink
            ctr(x+52,y+19,f'{a.pct:.1f}%',11,clr,1)
            ctr(x+52,y+40,f'{int(a.drinkers_with_documented_sugar):,}/{int(a.drinkers):,}',8.15,clr)

    behaviour_panel()
    save("Fig3")
def s1():
    canvas(533)
    hd(8,17,'a','The complete screen ordered by genetic correlation with education')
    order=['edu']+[k for k in B[1].outcome.unique() if k!='edu']
    if set(order)=={'edu','anxiety','mdd','bmi','bald0'}:
        order=['edu','anxiety','mdd','bmi','bald0']
    z=B[1].pivot(index='outcome',columns='food',values='rg').loc[order,ea.index]
    short={'edu':'Education','ad':'AD','asthma':'Asthma','dementia':'Dementia',
           'mdd':'MDD','anxiety':'Anxiety','bmi':'BMI','bald0':'Hair loss'}
    labels=[short.get(k,k) for k in order]
    for i,k in enumerate(order):
        y=62+27*i;T(8,y+13,labels[i],9,ink,int(i==0))
        for j,v in enumerate(z.loc[k]):heat(109+j*3.41,y,3.41,26,v,.60,withtext=False,divide=0)
    for k in [1,30,60,90,120,150,182]:ctr(109+(k-.5)*3.41,210,str(k),8,grey)
    ctr(416,234,'Trait rank, lowest to highest correlation with education',9,ink)
    for lab,ids,c in [('With sugar',['G740','G857'],sug),('Without sugar',['G741','G858'],uns)]:
        Xs=[109+(ea.index.get_loc(k)+.5)*3.41 for k in ids]
        for x in Xs:L(x,52,x,61,c,1.05)
        ctr(np.mean(Xs)-int('Without' in lab)*16,42,lab,8.65,c,1)
    L(8,254,740,254)
    hd(8,279,'b','Beverage ratings and derived scores')
    names=['Coffee, sugar','Coffee, no sugar','Tea, sugar','Tea, no sugar','Coffee preference','Tea preference','Coffee maximum','Tea maximum']
    for i,lab in enumerate(labels):
        ctr(196+i*70,312,lab,8.55,ink,1)
    for i,k in enumerate(items):
        T(9,341+i*24,names[i],9,ink)
        for j,v in enumerate(z[k]):heat(161+j*70,329+i*24,70,24,v,.60,fs=8.9)
    hd(532,279,'c','Screen results')
    T(532,312,'BH-adjusted P < 0.05',9,grey)
    for i,code in enumerate(order):
        t=B[1].query('outcome==@code'); n=int((t.rg_q<.05).sum())
        y=347+i*26
        T(534,y,labels[i],8.9,ink)
        T(728,y,f'{n} / {len(t)}',9,ink,1,'right')
    ctr(635,480,'Genetic correlation',8.9,grey)
    cbar(546,495,175,.6)
    save('FigS1')
def s2():
    canvas(518)
    hd(8,17,'a','Agreement between estimators')
    hd(386,17,'b','Component correlations using HDL')
    z=B[16].pivot(index='trait1',columns='method',values='rg')
    a=sub(68,58,273,261)
    a.plot([-.33,.45],[-.33,.45],color=grey,ls='--',lw=.9)
    a.axvline(0,lw=.7,c=rule,zorder=0);a.axhline(0,lw=.7,c=rule,zorder=0)
    for i,k in enumerate(items):
        x,y=z.loc[k,['ldsc','hdl']]; color=[sug,uns,sug,uns,blue,blue,gold,gold][i]
        dx,dy=[(.10,.047),(-.055,.041),(.054,-.050),(-.19,.019),(-.073,-.066),(.048,-.060),(.09,-.011),(-.08,.028)][i]
        if i in [0,1,4,6]:mark='o'
        else:mark='s'
        if i in [0,1,4,6]:lab='C'
        else:lab='T'
        if i in [0,1,2,3]:lab='C' if i<2 else 'T';mark='o' if i<2 else 's'
        a.annotate(lab,(x,y),(x+dx,y+dy),ha='center',va='center',color=color,fontsize=8.1,weight='bold',arrowprops=dict(arrowstyle='-',color=color,lw=.8))
        a.scatter(x,y,c=color,marker=mark,s=31,edgecolor=ink,linewidth=.35,zorder=4)
    a.set(xlim=(-.33,.46),ylim=(-.33,.46),xticks=[-.3,-.15,0,.15,.3,.45],yticks=[-.3,-.15,0,.15,.3,.45],xlabel='LDSC correlation with education',ylabel='HDL correlation with education')
    component_scatter(sub(449,58,275,261),'hdl')
    for x,col,n in zip([26,113,222,328],[sug,uns,blue,gold],['Sugar','No sugar','Preference','Maximum']):
        point(x,384,col,3.8);T(x+10,384,n,8.5,ink)
    T(463,384,'C, coffee      T, tea',8.7,grey)
    L(8,405,740,405)
    hd(8,428,'c','NonCog minus Cog under conservative uncertainty bounds')
    for j,method in enumerate(['ldsc','hdl']):
        T(8,463+32*j,method.upper(),9.55,ink,1)
        for i,(k,name) in enumerate([('G738','Coffee'),('G855','Tea')]):
            z=B[17].query('method==@method and trait1==@k').iloc[0]
            x=88+i*325;y=448+32*j;box(x,y,318,30,mix(plum,.05+z.delta))
            ctr(x+159,y+15,name+'   '+fmt(z.delta)+'  ('+fmt(z.lower_bound95)+' to '+fmt(z.upper_bound95)+')',9.3,ink,1)
    save('FigS2')
def s3():
    canvas(520)
    hd(8,16,'a','Years of schooling and preference')
    hd(394,16,'b','Instrument heterogeneity')
    T(9,46,'Conventional inverse-variance weighting',9.1,grey)
    for x,name in [(158,'EA4'),(296,'EA2 discovery')]:ctr(x,81,name,9.5,ink,1)
    for i,k in enumerate(['G738','G855']):
        y=127+i*88;r=ea.loc[k]
        T(9,y,['Coffee','Tea'][i],9.6,ink,1)
        for x,pre,count,col in [(158,'reverse','reverse_nsnp',blue),(296,'ea2','ea2_n_iv',teal)]:
            v,sd=r[pre+'_b'],r[pre+'_se']
            box(x-68,y-41,135,83,mix(col,.13))
            ctr(x,y-21,fmt(v),11.7,col,1)
            ctr(x,y+1,fmt(v-1.96*sd)+' to '+fmt(v+1.96*sd),8.6)
            ctr(x,y+23,f'{int(r[count])} variants',8.7,grey)
    T(394,46,'Cochran’s Q for EA4 instruments',9.1,grey)
    a=sub(451,80,274,133)
    xx=np.linspace(295,740,600)
    assert B[19].query('exposure=="edu"').ivw_Q_df.eq(403).all()
    a.fill_between(xx,0,chi2.pdf(xx,403),color='#BCD3E0');a.plot(xx,chi2.pdf(xx,403),lw=1.1,color=blue)
    for k,name,col,f in [('G738','Coffee',rust,.0096),('G855','Tea',green,.0060)]:
        r=B[19].query('exposure=="edu" and outcome==@k').iloc[0]
        assert r.ivw_Q_df==403
        a.plot([r.ivw_Q]*2,[0,f],c=col,lw=1.1)
        a.scatter([r.ivw_Q],[f],c=col,s=23)
        a.text(r.ivw_Q,f+.0019,name+'\n'+fmt(r.ivw_Q,1),ha='center',va='bottom',fontsize=8.7,color=col,weight='bold')
    a.set(xlim=(295,740),ylim=(0,.0175),yticks=[],xticks=[300,400,500,600,700],xlabel='Q under homogeneity (403 d.f.)')
    a.spines['left'].set_visible(False)
    L(8,277,740,277)
    hd(8,301,'c','Standardised MRlap estimates in both directions')
    for x,lab in zip([59,228,401,576,710],['Drink','Direction','Before correction','After correction','Variants']):ctr(x,342,lab,9.3,ink,1)
    for i,r in B[20].iterrows():
        y=373+37*i;nm='Coffee' if r.pair_food=='G738' else 'Tea'
        f=r.analysis.startswith('Education')
        ctr(59,y,nm,9.5,dr[nm.lower()],1)
        ctr(228,y,'Education to preference' if f else 'Preference to education',9)
        for x,k in [(401,'observed'),(576,'corrected')]:
            v=r[k+'_effect'];sd=r[k+'_effect_se']
            box(x-86,y-17,172,34,mix(blue,.04+v*.95))
            ctr(x,y,fmt(v)+' ('+fmt(v-1.96*sd)+' to '+fmt(v+1.96*sd)+')',8.7,ink,k=='corrected')
        ctr(710,y,str(int(r.m_IVs)),9.3)
    save('FigS3')
def s4():
    canvas(520)
    hd(8,18,'a','Eligibility for the higher school-leaving age in England')
    T(8,47,'Birth month relative to September 1957',9.3,grey)
    for x,y,c,s in [(18,94,blue,'Earlier cohorts'),(731,94,teal,'Later cohorts')]:
        sign=(1 if x==18 else -1)
        ax.add_patch(P.Polygon([(x,y+32),(x+sign*351,y-22),(x+sign*351,y+32)],fc=mix(c,.23),ec='none'))
        ctr(x+sign*177,80,s,9.6,c,1)
    L(18,126,731,126,ink);L(374,60,374,137,ink,1.1)
    for t in [-36,-24,-12,0,12,24,36]:
        xx=374+t*9.88
        L(xx,126,xx,132,ink)
        ctr(xx,149,'Cutoff' if t==0 else f'{t:+}'.replace('-','−'),8.9,grey)
    L(8,172,740,172)
    hd(8,195,'b','Primary window and bandwidth checks')
    hd(470,195,'c','Placebo cutoffs')
    T(8,224,'Estimated change at the cutoff and 95% CI',9,grey)
    T(471,224,'Same 36-month window',9,grey)
    combos=[('1957-09',24),('1957-09',36),('1957-09',48),('1951-09',36),('1963-09',36)]
    for j,(yr,bw) in enumerate(combos):
        x=106+117*j+(13 if j>=3 else 0)
        ctr(x+58,257,str(bw)+' months' if j<3 else yr[:4],8.9,ink,int(j==1))
        for i,(k,label) in enumerate([('stayed_to_16','Stayed to 16'),('coffee','Coffee'),('tea','Tea')]):
            r=B[9].query("cutoff==@yr and bandwidth==@bw and outcome==@k").iloc[0]
            y=276+i*68
            if not j:
                T(9,y+21,label,9.3,ink,1)
                T(9,y+42,'Percentage pts' if i==0 else 'Rating pts',8.4,grey)
            mul=100 if i==0 else 1;dc=1 if i==0 else 3
            col=teal if r.beta>0 else red
            box(x,y,115,66,mix(col,.04+min(.47,abs(r.beta)*(4.4 if i==0 else 1.1))))
            ctr(x+57,y+21,fmt(r.beta*mul,dc),10.4,ink,1)
            ctr(x+57,y+44,fmt(r.lower*mul,dc)+' to '+fmt(r.upper*mul,dc),8.0,ink)
        if j==1:box(x-1.2,272,117,209,'none',ink,1.2)
    T(8,501,'Positive rating changes indicate a shift towards the unsweetened preparation. The outlined column is the primary window.',8.6,grey)
    save('FigS4')
def s5():
    canvas(462)
    hd(8,17,'a','What the dietary recalls recorded')
    hd(398,17,'b','Reports of sugar by degree status')
    T(9,47,'Confirmed drinking days over up to five recalls',8.95,grey)
    T(398,47,'At least one documented report per drinker',8.95,grey)
    for i,d in enumerate(drinks):
        z=B[6].query('drink==@d')
        a,b,c=z.quantified_days.sum(),z.varied_sugar_days.sum(),z.unclassified_sugar_days.sum()
        assert a+b+c==z.drinking_days.sum()
        xx=92+i*178
        pie=sub(xx-64,85,128,128)
        pie.pie([a,b,c],colors=[teal,gold,'#DBE3EA'],startangle=90,counterclock=False,wedgeprops=dict(width=.28,edgecolor=white,linewidth=.45))
        pie.text(0,.15,d.title(),ha='center',weight='bold',fontsize=9.4,color=ink)
        pie.text(0,-.23,f'{a+b+c:,}',ha='center',fontsize=9.1,color=ink)
    for i,(txt,c) in enumerate([('Quantified',teal),('Varied',gold),('Unclassified','#DBE3EA')]):
        box(13+i*111,234,11,11,c)
        T(29+i*111,240,txt,8.6)
    for i,d in enumerate(drinks):
        ctr(526+142*i,80,d.title(),9.4,ink,1)
        for j,k in enumerate(kw):
            for t in range(2):
                x=457+i*142+68*t
                if not j:ctr(x+33,106,'Degree' if t else 'No degree',8.2,grey)
                g=B[6].query("drink==@d and preference==@k and degree==@t").iloc[0]
                val=g.lower_bound_fraction_drinkers_ever_added_sugar
                y=124+j*40
                if i==0 and t==0:T(450,y+20,['No sugar','Equal','Sugar'][j],8.45,ink,0,'right')
                heat(x,y,67,40,val,.75,pair=(red,teal),label=f'{val:.1%}',fs=9.5)
    L(8,274,740,274)
    hd(8,300,'c','At least two teaspoons on occasions with a reported amount')
    T(8,326,'Each circle shows the mean of individual fractions among drinkers reporting a quantity.',9.15,grey)
    for i,d in enumerate(drinks):
        T(9,388+i*48,d.title(),9.6,ink,1)
        for j,k in enumerate(kw):
            xx=167+202*j
            if i==0:ctr(xx,357,['Prefer no sugar','Equal liking','Prefer sugar'][j],9.2,ink,1)
            for t in range(2):
                v=B[6].query("drink==@d and preference==@k and degree==@t").iloc[0].high_dose_fraction_person_mean
                X=xx-76+93*t;Y=390+i*47;col=blue if not t else plum
                ellipse(X,Y,34*np.sqrt(v/.26),34*np.sqrt(v/.26),mix(col,.80))
                T(X+20,Y,f'{v:.1%}',9,ink,1)
    for i,(n,c) in enumerate([('No degree',blue),('Degree',plum)]):
        point(674,383+i*33,c,4);T(684,383+i*33,n,8.2)
    save('FigS5')

def rating_matrix(x,y,h=40,w=77):
    for i,(k,c) in enumerate([('Schooling',ink),('Cog',blue),('NonCog',plum)]):
        ctr(x+131+w*(i+.5),y-17,k,9.35,c,1)
    for i,(k,t) in enumerate(zip(items[:4],['With sugar','No sugar']*2)):
        v=y+i*h+(i//2)*9
        if i%2==0:
            cup(x+23,v+h-7,.59,i==2)
            ctr(x+23,v+h+16,('Tea' if i else 'Coffee'),8.7,green if i else rust,1)
        T(x+124,v+h/2,t,9.0,ink,0,'right')
        for j,m in enumerate([ea.loc[k].rg,comp.loc[k,'Cogldsc'],comp.loc[k,'NonCogldsc']]):
            heat(x+131+j*w,v,w,h,m,.40,fs=11,divide=2)
def bridge(x,y,w=340):
    for i,(lab,k,co) in enumerate([('Coffee','G738',rust),('Tea','G855',green)]):
        xx=x+55+i*(w-110)
        cup(xx,y+7,.94,i==1)
        ctr(xx,y+45,lab,10.3,co,1)
        ctr(xx,y+64,f'n = {N[k]:,}',8.9,grey)
    arrow(x+91,y+1,x+w-91,y+1,ink,'<->',1.5)
    r=Q.loc['coffee_tea_rg']
    ctr(x+w/2,y-18,fmt(r.estimate),17,ink,1)
    ctr(x+w/2,y+16,interval(r),8.5,grey)
def ga():
    canvas(585)
    T(9,23,'Preference for unsweetened coffee and tea',18.2,ink,1)
    T(10,55,'The genetic correlation with educational attainment is stronger for its NonCog component',11.2,plum,1)
    L(9,78,742,78,ink,1.25)
    hd(9,101,'a','Each rating and three education measures')
    hd(404,101,'b','Genetic correlation across drinks')
    T(10,128,'Liking was rated from 1 to 9 for each version.',9.35,grey)
    rating_matrix(9,169,34,76)
    L(389,95,389,316)
    T(405,127,'Preference = rating without sugar − rating with sugar',9.25,grey)
    bridge(400,185,342)
    box(405,267,335,45,faint)
    ctr(572,280,'Genetic correlation with years of schooling',8.9,grey)
    for i,d in enumerate(drinks):
        ctr(489+166*i,299,d.title()+'   '+fmt(Q.loc[d+'_EA'].estimate),10.6,dr[d],1)
    L(9,330,742,330,rule,1.2)
    hd(9,354,'c','Both drinks combined')
    T(10,381,'Genetic correlation with each education component',9.2,grey)
    for i,(t,c) in enumerate([('NonCog',plum),('Cog',blue)]):
        x=91+177*i;z=Q.loc['common_'+t]
        box(x-80,400,160,90,mix(c,.095))
        ctr(x,418,t,11,c,1);ctr(x,448,fmt(z.estimate),20,c,1);ctr(x,476,interval(z),9,ink)
    r=Q.loc['common_NonCog_minus_Cog']
    ctr(181,511,'Difference   '+fmt(r.estimate)+'   ('+interval(r)+')',10,plum,1)
    L(377,347,377,524)
    hd(397,354,'d','Sugar in earlier dietary recalls')
    T(398,381,'Drinkers who reported adding sugar at least once',9.3,grey)
    for j,d in enumerate(drinks):
        y=446+j*54;T(397,y,d.title(),9.5,ink,1)
        for i,k in enumerate(['unsweetened','sweetened']):
            x=459+i*146;c=[teal,red][i];v=gp.loc[(d,k)].pct
            if not j:ctr(x+65,409,['Prefer no sugar','Prefer sugar'][i],9.3,c,1)
            for m in range(100):ellipse(x+(m%20)*4.2,y+(m//20-2)*6,3.5,3.5,c if m<round(v) else '#DCE4E7')
            T(x+132,y,f'{v:.1f}%',11,c,1,'right')
    L(9,534,741,534)
    T(10,550,'Cog captures genetic variation shared with cognitive test performance. NonCog captures residual variation in attainment.',8.8,grey)
    T(10,570,'Intervals are 95% CIs. Recall percentages are lower bounds grouped by later preference. Each dot is one percentage point.',8.8,grey)
    save('Graphical_Abstract')

def block(x,y,w,h,label,lines,c):
    box(x,y,w,h,mix(c,.073));box(x,y,3.2,h,c)
    T(x+13,y+18,label,10,c,1)
    for i,t in enumerate(lines):T(x+13,y+42+18*i,t,9,ink)
def fig1():
    canvas(598)
    hd(8,18,'a','Education GWAS')
    hd(382,18,'b','Coffee and tea GWAS')
    block(9,45,341,95,'Years of schooling    ·    EA4',
        [f'{N["edu"]:,} participants, including UK Biobank','Public release excluding 23andMe','Used for the four preparation ratings'],ink)
    block(9,152,341,80,'GWAS by subtraction    ·    Demange et al.',
        ['Schooling and cognitive performance GWAS','A separate study from EA4'],plum)
    for j,k in enumerate(['Cog','NonCog']):
        x=9+175*j;c=[blue,plum][j]
        arrow(x+83,234,x+83,255,c)
        block(x,258,166,94,k,['Test-linked variation' if j==0 else 'Residual attainment','Effective sample size',f'{N[k]:,}'],c)
    L(365,42,365,352)
    T(384,57,'UK Biobank    ·    Food liking in 2019',10.4,ink,1)
    T(384,81,'Separate GWAS for each rating, from 1 to 9',9.1,grey)
    for j,(d,a,b,diff) in enumerate([('Coffee','G740','G741','G738'),('Tea','G857','G858','G855')]):
        y=128+62*j
        cup(406,y+14,.62,bool(j));T(436,y+14,d,9.2,dr[d.lower()],1)
        for i,k in enumerate([a,b]):
            x=501+121*i;c=[red,teal][i]
            if j==0:ctr(x+58,108,['With sugar','No sugar'][i],9.4,c,1)
            box(x,y-6,115,41,mix(c,.105))
            ctr(x+57,y+14,f'{N[k]:,}',10.8,c,1)
    arrow(555,229,555,254,teal)
    block(382,258,358,94,'Two GWAS of individual rating differences',
        ['Score = rating without sugar − rating with sugar',
         f'Coffee    {N["G738"]:,} participants',f'Tea         {N["G855"]:,} participants'],teal)
    for x in (172,555):L(x,352,x,371,grey,1)
    L(125,371,622,371,grey,1)
    T(9,372,'c',13.8,ink,1); T(29,372,'Analyses',11,ink,1)
    for x in (125,374,622):arrow(x,371,x,392,grey)
    block(9,396,232,121,'Figure 2    ·    GWAS',
        ['Rating × education correlations','Coffee–tea genetic correlation','NonCog versus Cog','Paired uncertainty estimates'],plum)
    block(257,396,232,121,'Figure 3    ·    Participants',
        ['Degree and paired ratings','Earlier reports of sugar use','Reasoning test scores','Task completion and effort'],teal)
    block(505,396,235,121,'Figure 4    ·    Genotypes',
        ['Education and drink GWAS leads','Taste, caffeine and odour loci','Individual allele dosages','Trait-specific associations'],blue)
    T(10,540,'Participant analyses use UK Biobank records. The GWAS share participants, so these analyses cannot provide independent replication.',8.6,grey)
    T(10,560,'The behaviour and genotype tests were designed after inspecting the genetic correlations.',8.6,grey)
    save('Fig1')

def fig2():
    canvas(620)
    hd(8,19,'a','Genetic correlations by preparation')
    T(9,46,'Four separate GWAS of liking for each version',9.4,grey)
    rating_matrix(9,91,39,77)
    L(389,12,389,269)
    hd(404,19,'b','Coffee versus tea preference')
    T(406,46,'Higher scores indicate a preference for no sugar.',9.2,grey)
    bridge(398,110,344)
    for i,d in enumerate(drinks):
        r=Q.loc[d+'_EA']
        T(405,219+i*30,d.title()+' and schooling',9.5,ink,1)
        T(739,219+i*30,fmt(r.estimate)+'  ('+interval(r)+')',9.5,dr[d],1,'right')
    L(9,278,741,278)
    hd(8,301,'c','The wider food-liking screen')
    component_scatter(sub(67,341,258,202),'ldsc')
    hd(362,301,'d','Preference and components of schooling')
    for j,(t,c) in enumerate([('Cog',blue),('NonCog',plum),('Difference',teal)]):
        ctr(493+98*j,341,t,9.6,c,1)
    for j,d in enumerate(['coffee','tea','common']):
        y=386+69*j
        T(361,y-2,['Coffee','Tea','Both'][j],9.6,ink,1)
        for i,(k,col) in enumerate([('Cog',blue),('NonCog',plum),('NonCog_minus_Cog',teal)]):
            x=446+98*i;r=Q.loc[d+'_'+k]
            box(x,y-30,96,62,mix(col,.065+.60*r.estimate))
            ctr(x+48,y-8,fmt(r.estimate),12,col,1)
            ctr(x+48,y+13,interval(r),8,ink)
    T(361,574,'Difference = NonCog minus Cog. Intervals are 95% CIs.',8.85,grey)
    t=Q.loc['common_NonCog_minus_Cog']
    T(361,598,f'Both drinks combined     Holm P = {t.p_holm_all:.6f}  (24 tests)',9.15,plum,1)
    save('Fig2')

def behaviour_panel():
    L(428,358,428,566)
    hd(443,362,'d','Measured traits and preference')
    T(445,388,'Conditional associations in UK Biobank',9.1,grey)
    for j,k in enumerate(['Coffee','Tea']):ctr(615+83*j,417,k,9.4,ink,1)
    for i,(k,t) in enumerate([('degree','Degree'),('reasoning','Reasoning'),('completion','Task completion'),('effort','Sustained effort')]):
        T(445,446+i*33,t,9.1,ink,1)
        for j,d in enumerate(drinks):
            x=575+j*83;y=431+i*33
            r=None if beh is None else beh[(beh.model=='conditional')&(beh.exposure==k)&(beh.outcome==d)&beh.status.eq('ok')]
            if r is None or r.empty:
                box(x,y,81,31,faint);ctr(x+40,y+15,'Pending' if r is None else 'NA',8.7,grey)
            else:
                v=r.iloc[0]
                heat(x,y,82,32,v.beta,.20,fs=9.3,label=fmt(v.beta)+('*' if v.p_holm<.05 else ''))
    L(9,585,742,585)
    T(9,609,'The first two panels show observed group sizes. Equal means both versions received the same rating.',9,grey)
    T(9,630,'Recall percentages show documented sugar use among drinkers grouped by later preference. Missing amounts remain unknown.',9,grey)
    T(9,651,('Panel d awaits individual records. No coefficients are imputed.' if beh is None else
        'Panel d gives SDs per degree or predictor SD. * Holm P < 0.05 within family. NA indicates insufficient data.'),9,grey)
def fig4():
    canvas(718)
    hd(8,18,'a','Choose loci before fitting the participant models')
    block(9,42,344,100,'GWAS leads    ·    up to eight distinct variants',
        ['One lead each for Cog and NonCog','One per preparation and one per drink preference','Lowest eligible P below 5 × 10$^{-8}$ per GWAS'],plum)
    block(375,42,365,100,'Five literature candidates',
        ['Education    rs9320913       Quinine    rs10772420','Caffeine      rs4410790 and rs2472297','Odour        rs1953558  ·  isovaleric acid'],blue)
    hd(9,170,'b','Allele dosage and measured traits')
    T(10,196,'Each cell tests one variant and one trait. Colour shows the signed effect per alternate allele in outcome SDs.',9.2,grey)
    groups=[('Coffee',3,rust),('Tea',3,green),('Education and behaviour',4,plum)]
    x=191
    for lab,n,c in groups:
        box(x,218,n*55-2,26,mix(c,.10));ctr(x+n*27.5,231,lab,9.4,c,1);x+=n*55
    traits=['coffee_with','coffee_without','coffee','tea_with','tea_without','tea','degree','reasoning','completion','effort']
    for i,t in enumerate(['With','Without','Diff.']*2+['Degree','Test','Finish','Effort']):
        ctr(218+i*55,261,t,8.6,ink,1)
    if qc is None:
        rows=[('rs1953558','Odour'),('rs10772420','Quinine'),('rs4410790','AHR'),('rs2472297','CYP1A1/2'),('rs9320913','Education'),
                ('Cog, NonCog','Leads'),('Four items','Leads'),('Two scores','Leads')]
    else:rows=[(v.SNP,v.source) for v in qc.itertuples()]
    stride=247/len(rows)
    for i,(k,t) in enumerate(rows):
        y=278+i*stride;mid=y+stride/2
        T(11,mid,k,8.6,ink,1);T(185,mid,t[:13],8.2,grey,0,'right')
        for j,d in enumerate(traits):
            x=191+j*55
            f=None if var is None else var[var.exposure.eq(k)&var.outcome.eq(d)&var.status.eq('ok')]
            if f is None or f.empty:
                box(x,y,53,stride-2,faint)
                ctr(x+26,mid,'·' if qc is None else 'NA',8,grey)
            else:
                v=f.iloc[0];heat(x,y,54,stride-1,v.beta,.04,fs=7.65,label=fmt(v.beta)+('*' if v.p_holm<.05 else ''))
    L(9,538,741,538)
    hd(9,560,'c','rs1953558 and self-rated task performance')
    T(9,585,'This locus has been linked to detection of isovaleric acid. Each estimate refers to one additional alternate allele.',9.1,grey)
    for j,(t,label) in enumerate([('completion','Task completion'),('effort','Sustained effort')]):
        f=None if var is None else var[var.exposure.eq('rs1953558')&var.outcome.eq(t)&var.status.eq('ok')]
        v=('Awaiting genotypes' if qc is None else 'Unavailable') if f is None or f.empty else fmt(f.iloc[0].beta)+' ('+interval(f.iloc[0])+')'
        x=9+j*369
        box(x,600,361,32,faint)
        T(x+8,616,label,9,ink,1)
        T(x+352,616,v,9,plum,1,'right')
    T(9,645,('All cells await genotype analysis. Dots are placeholders and carry no numerical value.' if qc is None else
        'Red and teal indicate negative and positive effects. * Holm P < 0.05 over 130 tests. NA indicates an unavailable estimate.'),8.8,grey)
    T(9,662,'With and without refer to sugar. Diff. is the paired difference. Test, Finish and Effort refer to reasoning and the two task ratings.',8.55,grey)
    results=read(dest.parent,'odor_genotypes')
    for j,k in enumerate(['completion','effort']):
        txt='Awaiting data' if qc is None else 'NA'
        if results is not None:
            row=results[(results.outcome==k)&results.status.eq('ok')]
            if len(row):
                v=row.iloc[0]
                txt=f'{v.ref}{v.alt}  {fmt(v.beta_het)}    {v.alt}{v.alt}  {fmt(v.beta_alt_alt)}    P = {v.p_holm:.3g}'
        ctr(190+369*j,702,txt,9,ink,1)
    ctr(375,681,'Three-genotype sensitivity test, relative to REF/REF    ·    Two degrees of freedom, Holm adjustment across both tasks',8.9,grey)
    save('Fig4')
def read(source,k):
    f=source/(k+'.csv')
    return pd.read_csv(f) if f.exists() else None
def render(src,folder,resolution):
    global dest,dpi,data_dir,beh,qc,var
    dpi=resolution
    dest=folder/'Figures';dest.mkdir(exist_ok=True)
    data_dir=folder/'Source_data';data_dir.mkdir(exist_ok=True)
    load_data(src)
    beh=read(folder,'behaviour');qc=read(folder,'variant_qc');var=read(folder,'variants')
    for fun in (ga,fig1,fig2,fig3,fig4,s1,s2,s3,s4,s5):fun()
