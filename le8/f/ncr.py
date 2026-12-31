"""Standalone manuscript plates. Usage: python figures.py SourceData Figures
Needs numpy, matplotlib and pandas. Uses only aggregate data. No patient data.
"""
import os,sys
from pathlib import Path
from functools import lru_cache
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import Wedge, PathPatch, Circle, Rectangle
from matplotlib.path import Path as MPath
from matplotlib.colors import LinearSegmentedColormap as Map
from matplotlib.lines import Line2D
B='#3478bb';T='#009c91';O='#ee7741';R='#d84b65';Yel='#efb949';V='#8266b1';I='#273c6a';L='#8abfd9'
P=[B,T,O,R,V,Yel,'#65aa63','#bd7399']
CV=['cvd_cad','cvd_afib','stroke_i'];CS=['CAD','AF','Stroke']
Y=CV+' t2dm gout mdd ra asthma dementia ad bip uc cd poag ca_breast ca_prostate'.split()
names=['Coronary disease','Atrial fibrillation','Ischaemic stroke','Type 2 diabetes','Gout','Major depression','Rheumatoid arthritis','Asthma','Dementia','Alzheimer disease','Bipolar disorder','Ulcerative colitis','Crohn disease','Glaucoma','Breast cancer','Prostate cancer']
S='diet pa smoke sleep bmi nonhdl hba1c bp'.split()
N=['Diet','Activity','Nicotine','Sleep','BMI','Lipids','Glucose','BP']
cold=Map.from_list('sea',['#edf6fd','#99d9df','#4099c2','#365aa2'])
hot=Map.from_list('heat',['#fff7d9','#fbc773','#f68052','#d44269'])
div=Map.from_list('sign',['#4ca1d1','#d2edf5','#f7f8fa','#ffdb98','#f1785b'])
def style():
    mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':7.7,'axes.titlesize':8.6,
     'axes.labelsize':7.7,'axes.labelcolor':'black','text.color':'black','xtick.color':'black','ytick.color':'black',
     'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#596778','axes.grid':False,
     'axes.linewidth':.55,'xtick.labelsize':7.2,'ytick.labelsize':7.2,'xtick.major.size':2.5,
     'ytick.major.size':2.5,'axes.facecolor':'white','pdf.fonttype':42,'svg.fonttype':'none','legend.frameon':False,
     'legend.fontsize':7.2,'savefig.facecolor':'white','axes.unicode_minus':True})
@lru_cache(None)
def t(key):return pd.read_csv(D/(key+'.csv'),low_memory=False)
def new(h=5.5):
    global F
    F=plt.figure(figsize=(7.2,h))
def panel(loc,k,title,off=.045):
    x,y,w,h=loc
    F.text(x-off,y+h+.039,k,fontsize=11,weight='bold',va='bottom')
    F.text(x-off+.038,y+h+.041,title,fontsize=8.7,weight='bold',va='bottom')
    return F.add_axes(loc)
def save(k):
    F.canvas.draw()
    # Check the rendered text, excluding locator ticks outside the plotted range.
    outside_ticks={l for a in F.axes for v in (a.xaxis,a.yaxis) for tick in v.get_major_ticks() if not min(v.get_view_interval())<=tick.get_loc()<=max(v.get_view_interval()) for l in (tick.label1,tick.label2)}
    for item in F.findobj(mpl.text.Text):
        if item in outside_ticks:continue
        if item.get_visible() and item.get_text():
            e=item.get_window_extent()
            if e.x0 < -1 or e.y0 < -1 or e.x1>F.bbox.width+1 or e.y1>F.bbox.height+1:
                print('Outside',k,item.get_text()[:40])
    for ext in ('pdf','svg','png'):
        F.savefig(Ou/(k+'.'+ext),dpi=int(os.environ.get('NCR_DPI',600)))
    plt.close(F)
def bartexts(a,bs,fmt='%.2f',size=7):
    a.bar_label(bs,fmt=fmt,padding=2,fontsize=size)
def dotlegend(ax,labels,cols,**kw):
    ax.legend(handles=[Line2D([],[],lw=0,marker='o',ms=6,color=c,label=s) for s,c in zip(labels,cols)],
        handletextpad=.15,columnspacing=.7,borderpad=.2,**kw)
def tiles(a,z,cols,rows,cmap,lo,hi,fmt='%.2f',fs=7.2,mark=None,labels=None):
    a.set(xlim=(-.5,len(cols)-.5),ylim=(len(rows)-.5,-.5),xticks=np.arange(len(cols)),yticks=np.arange(len(rows)))
    a.set_xticklabels(cols);a.set_yticklabels(rows)
    a.tick_params(length=0,pad=3)
    for s in a.spines.values():s.set_visible(False)
    for (j,i),v in np.ndenumerate(np.asarray(z,float)):
        flag=mark is not None and mark[j,i]
        a.add_patch(Rectangle((i-.488,j-.472),.976,.944,facecolor=cmap(float(np.clip((v-lo)/(hi-lo),0,1))) if np.isfinite(v) else '#f3f3f4',ec='black' if flag else 'none',lw=.9))
        val=labels[j,i] if labels is not None else ((fmt%v) if np.isfinite(v) else '–')
        a.text(i,j,val,va='center',ha='center',size=fs,weight='bold' if flag else 'normal',linespacing=1.42)
def fig1():
    new(5.9)
    a=panel([.087,.59,.39,.295],'a','Coronary risk at each LE8 mean',.069)
    d=t('equal_score_strata').query('Y=="cvd_cad"')
    for i,c in enumerate([B,Yel,R]):
        z=d[d.n_zero_capped_at_2==i]
        a.scatter(z['mean'],100*z.risk_ipcw,s=13+.072*z.N,alpha=.79,c=c,edgecolor='white',lw=.35,marker=['o','s','^'][i],label=['None','One','Two or more'][i])
    a.set(xlabel='LE8 mean',ylabel='10-year CAD risk (%)',ylim=(0,max(21.7,105*d.risk_ipcw.max())),xticks=[45,55,65,75,85])
    a.legend(title='Zero scores',loc='upper right',title_fontsize=7,labelspacing=.25,handletextpad=.25,borderpad=.2,markerscale=.85)
    a=panel([.646,.59,.328,.295],'b','Risk by health and genetic score',.098)
    g=t('health_pgs_grid').query('Y=="cvd_cad" and component=="mean"')
    p=g.set_index(['health_group','PGS_group']).reindex(pd.MultiIndex.from_product([['low','intermediate','high'],['bottom20','middle60','top20']]))
    vals=np.array([(f'{100*r.observed_risk:.2f}%\n{r.events:,.0f}/{r.N:,.0f}' if np.isfinite(r.N) else '–') for r in p.itertuples()]).reshape(3,3)
    tiles(a,100*p.observed_risk.values.reshape(3,3),['Low','Middle','High'],['<50','50–<80','≥80'],hot,0,18,labels=vals,fs=7.2)
    a.set(xlabel='CAD polygenic score',ylabel='LE8 mean')
    a=panel([.087,.125,.39,.292],'c','Matched coronary risk',.069)
    q=t('within_score_composition').query('Y=="cvd_cad"').set_index('contrast').loc[['any_zero_vs_none','two_zero_vs_none']]
    for j,(v,c,n) in enumerate([('risk0',L,'No zeros'),('risk1',R,'With zeros')]):
        bars=a.bar(np.arange(2)+(j-.5)*.33,q[v]*100,width=.31,color=c,label=n)
        bartexts(a,bars)
    a.set(xticks=[0,1],xticklabels=['≥1 zero score','≥2 zero scores'],ylabel='10-year CAD risk (%)',ylim=(0,12.3))
    a.legend(ncol=2,loc='upper left',borderpad=.1,columnspacing=.7,handlelength=1)
    a=panel([.608,.125,.366,.292],'d','Ranking within equal scores',.06)
    s=t('within_score_auc')
    for j,(code,c,n) in enumerate([('total',T,'Total'),('total_sex_age5_ownPGS',V,'Total + strata')]):
        z=s.query('restrict_to==@code').set_index('Y').loc[CV]
        a.bar(np.arange(3)+(j-.5)*.35,z.delta_AUC,.32,color=c,label=n,yerr=[z.delta_AUC-z.lower,z.upper-z.delta_AUC],error_kw={'lw':.85,'capsize':1.8,'capthick':.8})
    a.set(xticks=range(3),xticklabels=CS,ylabel='Paired change in AUC',ylim=(-.034,.093))
    a.legend(ncol=2,loc='upper right',handlelength=1,borderpad=0,columnspacing=.7)
    save('Fig1')
def fig2():
    new(6.1)
    m=t('six_models').pivot(index='Y',columns='id',values='AUC').loc[Y,['M1','M2','M3','M5','M6']]
    a=panel([.217,.483,.421,.41],'a','Test AUC across 16 diseases',.2)
    tiles(a,m,m.columns,names,Map.from_list('a',['#faf2ce','#fed185','#91d9c4','#59bacc']),.5,.9,'%.3f',7.2)
    a.xaxis.tick_top()
    a=panel([.732,.483,.245,.41],'b','M6 versus M3',.062)
    v=t('six_contrasts').query('id=="M6" and versus=="M3"').set_index('Y').loc[Y]
    # Absolute gain on one linear scale, one disc per disease.
    a.axvline(0,lw=.6,color='#9da4ad',ls=':')
    a.scatter(v.delta_AUC,np.arange(16),s=np.where(v.lower>0,44,29),c=np.where(v.lower>0,T,'#b7bfd0'),edgecolor='white',lw=.5)
    for j,r in enumerate(v.itertuples()):
        a.annotate(f'{r.delta_AUC:+.4f}',(r.delta_AUC,j),xytext=((-6 if r.delta_AUC>.04 else 6),0),textcoords='offset points',va='center',ha='right' if r.delta_AUC>.04 else 'left',fontsize=6.9)
    a.set(ylim=(15.5,-.5),xlim=(-.016,.074),yticks=[],xticks=[0,.03,.06])
    a.spines['left'].set_visible(False)
    a=panel([.049,.108,.393,.228],'c','Fitted component weights',.032)
    a.set(xlim=(0,3),ylim=(0,1));a.axis('off')
    v=t('weights').query('scope=="adjusted"')
    for j,y in enumerate(CV):
        w=v.query('Y==@y').set_index('component').loc[S].weight.to_numpy()
        ia=a.inset_axes([j/3,.28,.333,.78])
        ia.pie(w,colors=P,startangle=90,counterclock=False,radius=1.2,wedgeprops=dict(width=.54,edgecolor='white',lw=.6))
        ia.text(0,0,CS[j],size=7.4,ha='center',va='center',weight='bold')
    for j,n in enumerate(N):
        x=j%4*.78+.015;yy=.19-.195*(j//4)
        a.scatter(x,yy,s=32,color=P[j],clip_on=False)
        a.text(x+.075,yy,n,va='center',size=6.9)
    a=panel([.705,.098,.265,.247],'d','Alternative scoring rules',.176)
    r=t('risk_test').pivot(index='model',columns='Y',values='AUC')[CV]
    z=r.loc[['adj_'+k for k in ['flex_total','weighted','components','additive','additive_penalty','pairs','gxe','full']]]-r.loc['adj_equal_pgs']
    tiles(a,z,CS,['Flexible mean','Weighted','Separate','Additive','Additive + severity','Score pairs','Score × PGS','Full'],div,-.012,.012,'%+.4f',6.6)
    save('Fig2')
def fig3():
    new(5.55)
    a=panel([.137,.611,.825,.25],'a','Change in absolute risk per SD of deficit and genetic susceptibility',.117)
    v=t('interaction_screen').query('scale=="absolute" and family=="GxLE8"')
    z=v.pivot(index='Y',columns='term',values='beta').loc[CV,[k+'*G' for k in S]].to_numpy()*100
    q=v.pivot(index='Y',columns='term',values='replicate_q').loc[CV,[k+'*G' for k in S]].to_numpy()
    tiles(a,z,N,CS,div,-.7,.7,'%+.3f',7.95,mark=q<.05)
    a.set_xlabel('Percentage points per SD × SD')
    a=panel([.095,.13,.357,.295],'b','AF risk by blood pressure score',.075)
    p=t('interaction_excess').query("Y=='cvd_afib' and component=='bp'").iloc[0]
    z=np.array([[p.risk00,p.risk10],[p.risk01,p.risk11]])*100
    a.fill_between([0,1],*z,color='#e9e4f6')
    for j,c in enumerate([B,R]):
        a.plot([0,1],z[j],color=c,lw=2.6,marker='o',ms=8,mec='white',mew=.9)
        for i,v in enumerate(z[j]):
            a.text(i,v+.79,f'{v:.2f}%',size=8,ha='center',weight='bold')
        a.text(.51,z[j].mean()+.68,['Low PGS','High PGS'][j],fontsize=7.6,ha='center',rotation=[4,23][j])
    a.set(xlim=(-.2,1.2),ylim=(0,12.1),xticks=[0,1],xticklabels=['≥80','<50'],xlabel='Blood pressure score',ylabel='10-year AF risk (%)')
    a=panel([.612,.13,.345,.295],'c','Absolute interaction in AF',.077)
    bars=a.bar([0,1,2],np.array([p.observed,p.additive_logit,p.excess])*100,color=[V,T,Yel],width=.68)
    bartexts(a,bars,'%.2f',8)
    a.errorbar([2],[p.excess*100],yerr=[[100*(p.excess-p.lower)],[100*(p.upper-p.excess)]],color='black',fmt='none',capsize=3,lw=.9)
    a.texts[-1].set_visible(False)
    a.text(2,100*p.upper+.4,f'{100*p.excess:.2f}',ha='center',size=8)
    a.set(ylabel='Risk difference of differences (pp)',xticks=[0,1,2],xticklabels=['Observed','Expected','Excess'],ylim=(-1.25,5.5))
    save('Fig3')
def fig4():
    new(6.35)
    a=panel([.025,.525,.495,.372],'a','Which components explain each module?',.008)
    a.set(xlim=(-1.28,1.28),ylim=(-1.26,1.26),aspect='equal');a.axis('off')
    u=t('module_ablations').query("Y=='cvd_cad' and model=='full'").set_index(['platform','module','reference']).sort_index()
    q=t('proxy_fidelity').query("Y=='cvd_cad'").set_index(['platform','module'])
    cols=[T,O]
    for j in range(12):
        pl=['prot','met'][j//6];k='YS_'+str(j%6+1)
        theta=75-30*j
        for i,field in enumerate(S):
            r=u.loc[(pl,k,'without_'+field)]
            radius=.33+i*.083
            a.add_patch(Wedge((0,0),radius+.079,theta-14,theta+14,width=.076,
                 fc=div(.5+np.sign(r.delta_R2)*.499*min(1,np.sqrt(abs(r.delta_R2)/.22))),lw=0))
            if r.q_across_requested<.05:
                a.scatter((radius+.038)*np.cos(np.radians(theta)),(radius+.038)*np.sin(np.radians(theta)),s=3.2,color='black')
        a.add_patch(Wedge((0,0),1.043,theta-14.4,theta+14.4,width=.039,fc=cols[j//6]))
        a.text(1.15*np.cos(np.radians(theta)),1.15*np.sin(np.radians(theta)),('P' if j<6 else 'N')+k[-1],ha='center',va='center',size=8,weight='bold')
    a.text(0,0,'ΔR²',size=12,ha='center',va='center',weight='bold')
    for j,key in enumerate(N):
        F.text(.05+.108*(j%4),.483-.029*(j//4),f'{j+1}  {key}',fontsize=7.1,va='center')
    F.text(.05,.513,'Rings from centre',fontsize=7.15,weight='bold',va='center')
    a=panel([.622,.558,.344,.33],'b','Recovering plasma profiles',.074)
    z=np.arange(6)
    for j,(k,n,c,marker) in enumerate([('prot','Protein',T,'o'),('met','NMR',O,'s')]):
        x=q.loc[k].loc[['YS_'+str(i) for i in range(1,7)]]
        for m,label in enumerate(['mean_pgs_to_module_R2','distal_to_module_test_R2']):
            a.scatter(z+(j-.5)*.4+(m-.5)*.175,x[label],marker=marker,s=29 if m else 19,
             facecolor=c if m else 'white',edgecolor=c,lw=1.15,label=n+[' mean',' profile'][m])
    a.set(xticks=z,xticklabels=range(1,7),ylim=(-.04,.77),ylabel='Test R²',xlabel='Module number')
    a.legend(loc='upper right',ncol=1,handletextpad=.25,borderpad=.1,fontsize=7)
    a=panel([.095,.087,.371,.245],'c','P3 and N4 component contributions',.078)
    for j,(pl,k,n,c) in enumerate([('prot','YS_3','P3',T),('met','YS_4','N4',O)]):
        v=u.loc[(pl,k)].loc[['without_'+s for s in S]]
        a.bar(np.arange(8)+.36*(j-.5),v.delta_R2,.345,color=c,label=n)
    a.set(xticks=range(8),xticklabels=N,ylabel='Drop in R²',ylim=(-.009,.236))
    a.tick_params(axis='x',rotation=40,labelsize=6.55)
    a.legend(loc='upper right',handlelength=1)
    a=panel([.605,.087,.363,.245],'d','Two profiles with equal totals',.06)
    v=t('matched_profiles').query("Y=='cvd_cad' and platform=='met' and contrast=='PA100_smoker_vs_BMI0_sleep100'").set_index('module').loc[['YS_'+str(i) for i in range(1,7)]]
    a.bar(z,v.difference_sd,color=np.where(v.q_across_requested<.05,O,'#b4cbd8'),width=.64,yerr=[v.difference_sd-v.lower,v.upper-v.difference_sd],error_kw={'capsize':2,'lw':.8})
    a.set(xticks=z,xticklabels=['N'+str(k+1) for k in z],ylabel='Difference (SD)',ylim=(-.4,.92))
    save('Fig4')
def joined():
    return t('pillar_pathways').merge(t('pathway_validation'),on=['Y','term','pillar','pathway'],validate='one_to_one',suffixes=('_discovery','_test'))
def fig5():
    new(6)
    a=panel([.026,.548,.935,.353],'a','Coronary disease pathways supported in discovery and held-out families',.009)
    a.set(xlim=(0,1),ylim=(-.05,1.05));a.axis('off')
    v=joined().query("Y=='cvd_cad' and global_q<.05 and q_across_requested<.05")
    paths=['R-HSA-381426','R-HSA-6798695','R-HSA-8957275']
    pn=['IGF transport and uptake','Neutrophil degranulation','Post-translational phosphorylation']
    c=['bmi','hba1c','bp'];lab=['BMI','Glycaemia','Blood pressure']
    # Each arc connects an observed component to an enriched pathway. Counts are not additive.
    for j,s in enumerate(c):
        y=.86-.36*j
        a.scatter(.204,y,s=275,c=P[j],edgecolors='white',zorder=4)
        a.text(.169,y,lab[j],ha='right',va='center',weight='bold')
    for j,(s,n) in enumerate(zip(paths,pn)):
        y=.86-.36*j
        a.text(.704,y+.065,n,ha='left',va='center',size=7.65,weight='bold')
        a.scatter(.674,y,s=150,c=I,marker='D',zorder=4)
        i=0
        for k in c:
            z=v[(v.term==s)&(v.pillar==k)]
            if z.empty:continue
            r=z.iloc[0];idx=c.index(k);start=.86-idx*.36
            a.add_patch(PathPatch(MPath([(.205,start+.032*(1-j)),(.392,start+.055*(1-j)),(.472,y+.045*(1-idx)),(.671,y+.023*(1-idx))],[1,4,4,4]),lw=1.1+r.k/22,edgecolor=P[idx],facecolor='none',alpha=.77))
            a.scatter(.718+.093*i,y-.063,s=19,color=P[idx])
            a.text(.727+.093*i,y-.063,f'{r.k}/{r.K}',size=6.8,va='center')
            i+=1
    a=panel([.103,.108,.434,.295],'b','Nicotine alignment and residual CAD risk',.085)
    v=t('marker_residual').query("Y=='cvd_cad'").merge(t('protein_alignment').query("Y=='cvd_cad' and pillar=='smoke'"),on='feature',suffixes=('','_gate'))
    offsets={'ALPP':(3,6),'CXCL17':(-23,-10),'WFDC2':(-29,-4),'LAMP3':(5,-6),'MSLN':(6,5),'PIGR':(-5,7),'CEACAM5':(4,4),'RSPO1':(-17,-12),'GDF15':(5,0),'ADM':(-5,8)}
    for r in v.itertuples():
        active=r.feature in offsets
        c=R if r.q_across_requested<.05 else (T if r.module=='YS_3' else '#bfcad6')
        a.scatter(r.alignment,r.covariance*1000,c=c,s=47 if active else 15,edgecolor='white',lw=.4,zorder=3 if active else 1)
        if active:a.annotate(r.feature,(r.alignment,r.covariance*1000),xytext=offsets[r.feature],textcoords='offset points',size=6.6,weight='bold' if c==R else 'normal')
    a.set(xlabel='Nicotine alignment',ylabel='Residual moment (×1,000)',xlim=(-.066,.461),ylim=(min(-7.5,v.covariance.min()*1000-1),max(17.5,v.covariance.max()*1000+1)))
    a=panel([.707,.108,.261,.295],'c','Residual tests',.09)
    d=t('marker_residual')
    proteins=['ADM','GDF15','ALPP','CXCL17','LAMP3','MSLN','PIGR','WFDC2','CEACAM5','RSPO1']
    z=d.pivot(index='feature',columns='Y',values='q_across_requested').reindex(index=proteins,columns=CV)
    p=-np.log10(z.to_numpy())
    tiles(a,p,CS,proteins,Map.from_list('r',['#f8f7f5','#f6d8cc','#ed7b86']),0,1.9,labels=np.array([[('%.3f'%q if q<.05 else '%.2f'%q) if np.isfinite(q) else '–' for q in row] for row in z.values]),fs=6.8,mark=z.values<.05)
    a.xaxis.tick_top()
    save('Fig5')
def s1():
    new(5.15)
    colors=['#8595a9',B,V,Yel,T];mods=['M1','M2','M3','M5','M6']
    for i,y in enumerate(CV):
        a=panel([.082+.322*i,.636,.238,.263],chr(97+i),CS[i],.065)
        a.plot([0,1],[0,1],':',lw=.8,color='gray')
        for c,k in zip(colors,mods):
            z=t('six_ROC').query('Y==@y and id==@k')
            a.plot(z.FPR,z.TPR,lw=1.4,c=c)
        a.set(xlabel='False positive rate',xlim=(0,1),ylim=(0,1.02),xticks=[0,.5,1])
        if i==0:a.set_ylabel('True positive rate')
        a=panel([.082+.322*i,.12,.238,.271],chr(100+i),CS[i]+' calibration',.065)
        v=t('validation_strata').query("Y==@y and stratum=='decile'")
        limit=0
        for j in [2,4,3]:
            k=mods[j];model=t('six_models').query('Y==@y and id==@k').model.iloc[0]
            z=v[v.model==model].sort_values('predicted')
            if z.empty:continue
            a.scatter(z.predicted*100,z.observed*100,c=colors[j],s=20,lw=.35,edgecolor='white',marker={2:'s',4:'o',3:'^'}[j])
            limit=max(limit,z.observed.max(),z.predicted.max())
        hi=max(1,limit*108)
        a.plot([0,hi],[0,hi],':',c='gray',lw=.9,zorder=0)
        a.set(xlabel='Predicted risk (%)',xlim=(0,hi),ylim=(0,hi))
        if not i:a.set_ylabel('Observed risk (%)')
    F.legend(handles=[Line2D([],[],lw=2.2,marker=['','','s','^','o'][j],ms=4,color=c,label=k) for j,(c,k) in enumerate(zip(colors,mods))],ncol=5,loc='upper center',bbox_to_anchor=(.5,.535))
    save('FigS1')
def s2():
    new(5.8)
    v=t('interaction_screen')
    families=['GxLE8','GxLE8_tensor','LE8xLE8','targeted','LE8xLE8xG','targeted_G']
    for i,sc in enumerate(['absolute','logit']):
        a=panel([.099,.608-i*.454,.861,.276],chr(97+i),['Absolute risk','Log odds'][i],.077)
        for j,y in enumerate(Y):
            group=v[(v.Y==y)&(v.scale==sc)]
            for l,fa in enumerate(families):
                z=group[group.family==fa].sort_values('term')
                x=j-.435+l*.148+np.linspace(.008,.13,len(z))
                height=-np.log10(z.replicate_q.clip(lower=1e-80))
                a.scatter(x,height,c=P[l],s=np.where(z.replicated,17,6),alpha=np.where(z.replicated,.97,.53),lw=0)
        a.axhline(-np.log10(.05),c='#888888',lw=.6,ls=':')
        a.set(xlim=(-.5,15.5),xticks=np.arange(16),xticklabels=['CAD','AF','Stroke','T2D','Gout','MDD','RA','Asthma','Dementia','AD','Bipolar','UC','Crohn','POAG','Breast','Prostate'],ylabel='−log₁₀(directional q)')
        a.tick_params(axis='x',rotation=37,labelsize=6.95)
        a.set_ylim(bottom=-.22,top=max(a.get_ylim()[1],2.1))
    F.legend(handles=[Line2D([],[],lw=0,marker='o',ms=6,color=c,label=l) for c,l in zip(P,['PGS × score','Joint test','Score pair','Targeted pair','Pair × PGS','Targeted × PGS'])],loc='lower center',ncol=6,handletextpad=.12,columnspacing=1)
    save('FigS2')
def members():
    a=t('module_members').query("panel=='YS' and platform=='prot'")
    ks=['ALPP','CXCL17','LAMP3','MSLN','PIGR','WFDC2','CEACAM5','RSPO1']
    g=a[a.feature.isin(ks)].groupby(['Y','module']).size().reset_index(name='hits').sort_values(['hits','module'],ascending=[False,True]).drop_duplicates('Y').set_index('Y')
    for y in Y:
        v=a[(a.Y==y)&(a.module==g.loc[y,'module'])]
        g.loc[y,'size']=len(v)
        for k in ks:g.loc[y,k]=int(k in set(v.feature))
    return g.loc[Y],ks
def s3():
    new(5.05)
    v=t('paired_recovery').query("family=='single' and panel=='YS' and reference=='NS'")
    a=panel([.101,.18,.274,.688],'a','Recovery of eight scores',.084)
    for i,(k,c) in enumerate([('prot',V),('met',T)]):
        d=v[v.platform==k].set_index('Y').loc[Y].mean_delta_R2.to_numpy()
        violin=a.violinplot(d,positions=[i],widths=.88,showextrema=False)
        for b in violin['bodies']:b.set_facecolor(c);b.set_edgecolor('none');b.set_alpha(.33)
        x=np.random.default_rng(9).uniform(-.135,.135,len(d))
        a.scatter(i+x,d,color=c,s=28,edgecolor='white',lw=.6)
        a.text(i,np.max(d)+.011,f'{np.median(d):+.3f}',ha='center',weight='bold')
    a.set(xticks=[0,1],xticklabels=['Protein','NMR'],ylabel='Mean ΔR², guided versus unsupervised',ylim=(-.006,.207),xlim=(-.58,1.58))
    a=panel([.603,.155,.365,.693],'b','Co-clustering with the CAD nicotine module',.182)
    g,ks=members()
    for j,y in enumerate(Y):
        for i,k in enumerate(ks):
            a.scatter(i,j,marker='o',s=54,c=(T if g[k].sum()==len(g) else V) if g.loc[y,k] else '#e6e7ed',lw=0)
    a.set(xlim=(-.5,7.5),ylim=(15.5,-.5),xticks=range(8),yticks=range(16),xticklabels=ks,yticklabels=names)
    a.tick_params(axis='x',rotation=49,labelsize=7);a.tick_params(length=0)
    for s in a.spines.values():s.set_visible(False)
    save('FigS3')
def s4():
    new(5.25)
    v=t('protein_adjustment').query("status=='ok'")
    a=panel([.105,.619,.346,.259],'a','Protein PGS performance',.085)
    a.hist(v.held_R2,bins=np.linspace(-.005,.34,42),color=V,edgecolor='white',lw=.45)
    a.set(xlabel='Test R²',ylabel='Protein–outcome pairs')
    a.text(.43,.74,'Median  %.3f'%v.held_R2.median(),transform=a.transAxes,size=8)
    a=panel([.604,.619,.352,.259],'b','Genetic adjustment',.079)
    a.scatter(v.raw*1000,v.adjusted*1000,s=9,alpha=.57,c=np.where(v.stronger_abs_cov,T,O),lw=0)
    a.plot([-13,39],[-13,39],color='#555555',ls=':',lw=.65)
    a.set(xlabel='Original moment (×1,000)',ylabel='Adjusted (×1,000)')
    a=panel([.105,.17,.85,.253],'c','Change in residual association by outcome',.085)
    data=[(v[v.Y==k].delta.to_numpy())*1000 for k in Y]
    for j,vals in enumerate(data):
        if not len(vals):
            a.text(j,0,'n/a',ha='center',size=6.6);continue
        x=np.random.default_rng(j).uniform(-.26,.26,len(vals))
        a.scatter(x+j,vals,c=P[j%8],s=8,lw=0,alpha=.65)
        a.scatter(j,np.median(vals),color='black',marker='D',s=12)
    a.set(xlim=(-.55,15.55),xticks=range(16),xticklabels=['CAD','AF','Stroke','T2D','Gout','MDD','RA','Asthma','Dementia','AD','Bipolar','UC','Crohn','POAG','Breast','Prostate'],ylabel='Change (×1,000)')
    a.tick_params(axis='x',rotation=42)
    save('FigS4')
def s5():
    new(5.7)
    v=t('health_pgs_grid').query("Y=='cvd_cad' and health_group=='low'").set_index(['component','PGS_group'])
    a=panel([.105,.586,.851,.302],'a','Coronary risk when a component or the mean scores below 50',.085)
    for i,(g,c) in enumerate(zip(['bottom20','middle60','top20'],[T,Yel,R])):
        z=v.xs(g,level=1).reindex(S+['mean'])
        bars=a.bar(np.arange(9)+.27*(i-1),100*z.observed_risk,.25,color=c,label=['Bottom 20%','Middle 60%','Top 20%'][i])
    a.set(xticks=range(9),xticklabels=N+['Mean'],ylabel='10-year CAD risk (%)',ylim=(0,max(17,115*v.observed_risk.max())))
    a.legend(loc='upper left',ncol=3,title='Coronary PGS',title_fontsize=7,handlelength=1,columnspacing=1)
    a=panel([.105,.136,.851,.274],'b','Population coverage and event yield in the highest genetic fifth',.085)
    z=v.xs('top20',level=1).reindex(S+['mean'])
    p=t('six_models').query("Y=='cvd_cad' and id=='M6'").iloc[0]
    for i,(f,den,k,c) in enumerate([('N',p.N,'Share of participants',B),('events',p.events,'Share of recorded cases',V)]):
        vals=z[f]/den*100
        a.scatter(np.arange(9)+(i-.5)*.3,vals,s=56,marker=['o','D'][i],color=c,label=k,edgecolor='white',lw=.5)
        for j,r in enumerate(vals):a.text(j+(i-.5)*.38,r+(1.15 if i else -1.15),f'{r:.1f}',fontsize=6.9,ha='center',va='center')
    a.set(xticks=range(9),xticklabels=N+['Mean'],ylabel='Share (%)',ylim=(-1.2,21.4))
    a.legend(ncol=2,loc='upper left',handletextpad=.2,columnspacing=1)
    save('FigS5')
def render(src,out):
    global D,Ou
    D=Path(src);Ou=Path(out);Ou.mkdir(exist_ok=True,parents=True)
    t.cache_clear();style()
    for fn in [fig1,fig2,fig3,fig4,fig5,s1,s2,s3,s4,s5]:fn()
if __name__=='__main__':
    render(sys.argv[1] if len(sys.argv)>1 else 'SourceData',sys.argv[2] if len(sys.argv)>2 else 'Figures')

def publish(out):
    """Render the current study configuration only. Never attach named pathway
    or module labels to an analysis with different discoveries."""
    global D,Ou
    import tempfile
    D=out;t.cache_clear()
    if not (out/'six_models.csv').exists() or not set(Y)<=set(t('six_models').Y):return []
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        Ou=Path(tmp)
        style()
        names=[]
        for fn,k in zip([fig1,fig2,fig3,fig4,fig5,s1,s2,s3,s4,s5],
                        ['Fig1','Fig2','Fig3','Fig4','Fig5','FigS1','FigS2','FigS3','FigS4','FigS5']):
            try:
                cad=t('six_models').query("Y=='cvd_cad' and id=='M6'")
                if cad.empty or cad.iloc[0].N<5000:continue
                if k in ['Fig4','Fig5','FigS3']:
                    a=t('module_members').query("Y=='cvd_cad' and platform=='prot' and panel=='YS' and module=='YS_3'")
                    if set(a.feature)!=set('ALPP CXCL17 RSPO1 LAMP3 MSLN PIGR WFDC2 CEACAM5'.split()):
                        print('NCR',k,'skipped: different protein module');continue
                if k=='Fig5':
                    v=joined().query("Y=='cvd_cad' and global_q<.05 and q_across_requested<.05")
                    if set(zip(v.pillar,v.term))!={(p,'R-HSA-'+c) for p,ids in [('bmi',['381426','6798695','8957275']),('hba1c',['6798695','8957275']),('bp',['8957275'])] for c in ids}:
                        print('NCR',k,'skipped: changed pathway set');continue
                if k=='FigS4' and t('protein_adjustment').query("status=='ok'").empty:continue
                fn()
                for ext in ['pdf','svg','png']:
                    (Ou/(k+'.'+ext)).replace(out/('NCR_'+k+'.'+ext))
                names.append('NCR_'+k)
            except (KeyError,FileNotFoundError,IndexError,ValueError,pd.errors.EmptyDataError) as e:
                print('NCR',k,'unavailable for this result set:',e)
                plt.close('all')
    return names
