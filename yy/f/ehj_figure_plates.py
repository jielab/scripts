"""Five CAD manuscript plates from saved aggregate workbooks. No individual data required."""

# Ehj figure plates
import argparse
import json
from pathlib import Path
import shutil
import tempfile
from zipfile import ZipFile, ZIP_DEFLATED
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.path import Path as MPath
from matplotlib.patches import Rectangle, PathPatch
from matplotlib.transforms import Bbox
import numpy as np
import pandas as pd

INK="#182f40"; MUTED="#4c6370"; TEAL="#007e78"; BLUE="#33679a"; GOLD="#cf8625"
RUST="#af492e"; PLUM="#805385"; GRAY="#91a5b0"; LIGHT="#e2eaeb"
HEAT=LinearSegmentedColormap.from_list("sea",["#f0f5ee","#afd9c6","#51afa3","#147a79","#19485d"])
DIV=LinearSegmentedColormap.from_list("effects",["#306284","#a2cbd9","#f6f3e9","#e6ac85","#ad482f"])
OUTCOMES=["cvd_cad","mi","cvd_afib","cvd_hfail","cvd_pad","stroke_i"]
ARMS=["ICD only","REF screen","REF + metabolic screen"]
ASSAYS={"met":"NMR metabolites","bb":"Blood chemistry","bc":"Blood counts","bb+bc":"Routine blood","met+bb+bc":"Combined"}
W,H=9,7.3

class Plate:
    def __init__(self,n):
        self.fig=plt.figure(figsize=(W,H),facecolor="white")
        self.n=n; self.tiles=[]

    def panel(self,ltr,title,sub,rect,margins):
        """Use top-origin plate fractions. Margins are inches within each panel."""
        x,y,w,h=rect
        self.tiles.append((ltr,rect))
        self.fig.text(x+.008,1-y-.014,ltr,color=TEAL,fontsize=13,weight="bold",va="top")
        self.fig.text(x+.039,1-y-.014,title,color=INK,fontsize=11.2,weight="bold",va="top")
        if sub:self.fig.text(x+.039,1-y-.054,sub,color=MUTED,fontsize=8.1,va="top")
        left,right,top,bottom=margins
        return self.fig.add_axes([x+left/W,1-y-h+bottom/H,w-(left+right)/W,h-(top+bottom)/H])

    def export(self,folder):
        root=folder/"Panels";root.mkdir(exist_ok=True)
        stem=f"Fig{self.n}"
        for ext in ("pdf","png"):self.fig.savefig(folder/f"{stem}.{ext}",dpi=360,facecolor="white")
        for letter,(x,y,w,h) in self.tiles:
            bounds=Bbox.from_bounds(x*W,(1-y-h)*H,w*W,h*H)
            opts=dict(bbox_inches=bounds,pad_inches=0,facecolor="white")
            for ext in ("png","svg"):self.fig.savefig(root/f"{stem}{letter}.{ext}",dpi=330,**opts)
        plt.close(self.fig)
        return [{'name':stem+l,'rect':r} for l,r in self.tiles]

def grid(ax,axis="y"):
    ax.grid(axis=axis,color=LIGHT,lw=.65);ax.set_axisbelow(True)

def heat(ax,values,xlabels,ylabels,labels,cmap,low,high):
    norm=Normalize(low,high,clip=True)
    ax.imshow(values,cmap=cmap,norm=norm,aspect='auto',interpolation='nearest')
    ax.set_xticks(range(len(xlabels)),xlabels);ax.set_yticks(range(len(ylabels)),ylabels)
    ax.set_xticks(np.arange(-.5,len(xlabels)),minor=True);ax.set_yticks(np.arange(-.5,len(ylabels)),minor=True)
    ax.grid(which='minor',color="white",lw=1.9);ax.tick_params(which='both',length=0,pad=4)
    for (i,j),v in np.ndenumerate(values):
        if not np.isfinite(v):continue
        rgb=cmap(norm(v))[:3];dark=np.dot(rgb,[.2126,.7152,.0722])<.53
        ax.text(j,i,labels[i][j],ha='center',va='center',color="white" if dark else INK,fontsize=8.8)
    for sp in ax.spines.values():sp.set_visible(False)

def legend(ax,entries,**kwargs):
    artists=[Line2D([],[],color=c,marker=m,lw=lw,ms=5,label=l) for l,c,m,lw in entries]
    ax.legend(handles=artists,frameon=False,fontsize=8,handlelength=1.5,columnspacing=1.2,**kwargs)

def years(cut,clock):
    rows=cut[cut.clock.eq(clock)].sort_values("band")
    return [f"{(r.min_day-1)/365.25:.1f}–{r.max_day/365.25:.1f}" if pd.notna(r.max_day) else f">{(r.min_day-1)/365.25:.1f}" for r in rows.itertuples()]

def ribbons(ax,z):
    cols=["rx","history","hospital"]
    levels=[["No prior Rx recorded","Prior lipid Rx"],["Other REF status","Baseline REF"],["Days 91–365","Days 1–90"]]
    pretty=[["No earlier Rx","Earlier lipid Rx"],["Other REF status","Prior CAD by REF"],["Days 91–365","Days 1–90"]]
    xpos=[.12,.5,.88];n=z.N.sum();starts=[]
    for j,c in enumerate(cols):
        y=0;table={}
        for i,key in enumerate(levels[j]):
            count=z.loc[z[c].eq(key),"N"].sum();height=count/n
            table[key]=y
            ax.add_patch(Rectangle((xpos[j]-.008,y),.016,height,facecolor=TEAL if (j==1 and i==1) else INK,lw=0,zorder=2))
            ax.text(xpos[j],y+height/2,pretty[j][i]+f"   {count:,}",fontsize=8.4,ha='center',va='center',zorder=3,
                    bbox=dict(facecolor="white",edgecolor="none",alpha=.94,pad=2))
            y+=height+.08
        starts.append(table)
    for j in [0,1]:
        L,R=starts[j].copy(),starts[j+1].copy()
        for a in levels[j]:
            for b in levels[j+1]:
                h=z.loc[z[cols[j]].eq(a)&z[cols[j+1]].eq(b),'N'].sum()/n
                l,r=xpos[j]+.008,xpos[j+1]-.008;m=(l+r)/2
                p,q=L[a],R[b]
                pts=[(l,p),(m,p),(m,q),(r,q),(r,q+h),(m,q+h),(m,p+h),(l,p+h),(l,p)]
                color=TEAL if (b if j==0 else a)=="Baseline REF" else "#a5b9c8"
                ax.add_patch(PathPatch(MPath(pts,[1,4,4,4,2,4,4,4,79]),facecolor=color,edgecolor="white",lw=.6,alpha=.82))
                L[a]+=h;R[b]+=h
    for x,tag in zip(xpos,["GP lipid prescription","UKB first occurrence","First hospital CAD"]):
        ax.text(x,1.14,tag,ha="center",fontsize=8.3,color=MUTED,weight="bold")
    ax.set(xlim=(0,1),ylim=(-.02,1.21));ax.axis('off')

def dates(s):
    p=Plate(1)
    a=p.panel('a','Six record sources around enrollment','Cumulative percentage of first-year hospital CAD cases with a dated record',(.01,0,.98,.34),(.63,.22,.64,.36))
    def pos(day):
        day=np.asarray(day);return np.arcsinh(day/90)/np.where(day<0,np.arcsinh(3652/90),np.arcsinh(365/90))
    cats=[("SRD",PLUM,"-"),("GP",GOLD,"-"),("Lipid Rx",RUST,"-"),("ICD-10",INK,"-"),("UKB REF",TEAL,"--"),("Mapped FOD",BLUE,":")]
    a.axvspan(-1,0,color="#edf5f2");a.axvspan(0,1,color="#faf2e4")
    for name,col,ls in cats:
        z=s['date_curve'].query('source==@name').sort_values('day');a.step(pos(z.day),100*z.recorded/z.N,where="post",color=col,ls=ls,lw=1.8,label=name)
    a.axvline(0,color=INK,lw=1.0);ticks=[-3652,-1826,-365,-90,0,90,365]
    a.set(xticks=pos(ticks),xticklabels=['−10 y','−5 y','−1 y','−90 d','Baseline','90 d','1 y'],ylabel='Cases (%)',ylim=(-1,102),xlim=(-1,1))
    a.legend(loc="upper left",ncol=3,fontsize=7.8,frameon=True,facecolor="white",edgecolor="none",handlelength=1.8)
    b=p.panel('b','How prior records and hospital timing intersect',f"All {s['record_flow'].N.sum():,} first-year cases. Ribbon width represents people.",(.01,.34,.98,.31),(.13,.13,.62,.05))
    ribbons(b,s['record_flow'])
    c=p.panel('c','Prior CAD by time to hospital record','Earlier or same-day REF among CAD cases in each interval',(.01,.66,.48,.34),(.65,.21,.66,.48))
    z=s['date_bins'];x=np.arange(len(z));pct=100*z.prior/z.N;c.bar(x,pct,color=TEAL,width=.68)
    for i,v in enumerate(pct):c.text(i,v+.65,f'{v:.1f}',ha="center",fontsize=8)
    c.set(xticks=x,xticklabels=["1–90\nd","91–365\nd","Year\n2","Years\n3–5","Years\n6–10",">10\ny"],ylabel='Cases (%)',ylim=(0,36),yticks=[0,10,20,30]);grid(c)
    ax=p.panel('d','How long before baseline?','Earlier or same-day REF among first-year cases of each disease',(.50,.66,.49,.34),(.55,.13,.68,.48))
    z=s['lead_time'];low=np.zeros(6)
    for group,color,label in zip(['Day 0','1–30 d','31–365 d','366–1826 d','>1826 d'],['#e7d9c3','#e5b76e','#78b7b3','#28928c','#155c65'],['Day 0','≤30 d','31–365 d','1–5 y','>5 y']):
        v=z[z.band.eq(group)].set_index('trait').loc[OUTCOMES].pct_first_year.to_numpy()
        ax.bar(np.arange(6),v,bottom=low,color=color,width=.68,label=label);low+=v
    ax.set(xticks=range(6),xticklabels=['CAD','MI','AF','HF','PAD','IS'],yticks=[0,10,20,30],ylim=(0,36));grid(ax)
    ax.legend(loc='upper center',ncol=3,fontsize=6.8,handlelength=.8,columnspacing=.7,frameon=False,bbox_to_anchor=(.53,1.10))
    return p

def history(e,f):
    p=Plate(2)
    a=p.panel('a','Where does the blood draw fall?','Patients with a strictly pre-baseline CAD record',(.01,0,.48,.49),(.72,.17,.77,.59))
    z=f['All cases'].iloc[:-1];v=z.iloc[:,5:].to_numpy().T.astype(float)
    heat(a,v,['≤1','>1–<5','5–<10','≥10'],['<2','2–<5','5–<10','≥10'],[[f'{i:,.0f}' for i in r] for r in v],HEAT,0,v.max())
    a.set(xlabel='Blood draw to first hospital CAD (years)',ylabel='Prior record to draw (years)')
    b=p.panel('b','History discrimination by time band','Combined-panel AUC. Circle area shows history-positive test cases.',(.50,0,.49,.49),(.88,.17,.78,.59))
    g=e['history_auc'].query("panel=='met_bbc' and hospital_band>0 and history_band>0 and not within_treatment")
    bounds=e['cutpoints'];xb=years(bounds,'hospital_after');yb=years(bounds,'REF_before')
    b.set(xticks=np.arange(len(xb)),xticklabels=xb,yticks=np.arange(len(yb)),yticklabels=yb,xlim=(-.56,len(xb)-.44),ylim=(len(yb)-.43,-.57))
    b.set(xlabel='Blood draw to first hospital CAD (years)',ylabel='Prior record to draw (years)');b.grid(color=LIGHT,lw=.55);b.set_axisbelow(True)
    for r in g.itertuples():
        x,y=r.hospital_band-1,r.history_band-1
        b.scatter(x-.16,y,s=12*r.positive,color=HEAT(.20+.77*(r.auc-.65)/.25),edgecolor='white',lw=1,zorder=2)
        b.text(x+.12,y,f'{r.auc:.2f}',ha='left',va='center',fontsize=7.7,color=INK,weight='bold')
    c=p.panel('c','Remote history across admission intervals','NMR score for a history recorded ≥5 years before the draw',(.01,.50,.52,.49),(.65,.32,.8,.59))
    raw=f['Remote history AUC'];x=np.arange(4)
    for flag,col,name,marker in [(False,TEAL,'Overall','o'),(True,RUST,'Within lipid-treatment strata','D')]:
        z=raw[raw.contrast.str.contains(' | prior ≥5 y',regex=False)&raw.lipid_treatment_stratified.eq(flag)]
        val=z.auc.to_numpy(float);c.fill_between(x,z.lower.to_numpy(float),z.upper.to_numpy(float),color=col,alpha=.16)
        c.plot(x,val,color=col,marker=marker,lw=2,label=name,ms=5)
    c.axhline(.5,color=GRAY,ls=':',lw=1);c.set(ylim=(.45,.89),yticks=[.5,.6,.7,.8],xticks=x,xticklabels=['≤1','>1–<5','5–<10','≥10'],ylabel='History AUC',xlabel='Blood draw to first hospital CAD (years)');grid(c);c.legend(loc='upper left',fontsize=7.4,frameon=False)
    d=p.panel('d','Remote history by assay panel','Same held-out patients in all five model comparisons',(.53,.50,.46,.49),(1.22,.09,.82,.55))
    z=f['Combined panels'];v=z[['auc','within_treatment_AUC']].to_numpy()
    labs=[[f'{r.auc:.3f}\n{r.lower:.3f}–{r.upper:.3f}',f'{r.within_treatment_AUC:.3f}\n{r.within_treatment_lower:.3f}–{r.within_treatment_upper:.3f}'] for r in z.itertuples()]
    heat(d,v,['Overall','Within treatment'],z.model.map(ASSAYS),labs,HEAT,.48,.86)
    for t in d.texts:t.set_fontsize(7.8)
    d.set_xlabel("AUC and 95% family-bootstrap CI")
    return p

def molecules(e,f):
    p=Plate(3);v=f['Individual markers']
    z=v[v.post.eq('≥5 y')&v.lipid_treatment_adjusted].copy()
    colors={'NMR':TEAL,'Chemistry':GOLD,'Counts':PLUM}
    z['assay']=np.select([z.marker.str.startswith('met/'),z.marker.str.startswith('bb_')],['NMR','Chemistry'],default='Counts')
    desc=[('a','Remote history versus no prior record','Prior REF ≥5 years versus no earlier evidence','≥5 y'),('b','Longer versus shorter CAD history','Direct comparison of prior REF ≥10 years versus <2 years','≥10 y minus <2 y')]
    for j,(letter,heading,sub,contrast) in enumerate(desc):
        ax=p.panel(letter,heading,sub,(.01+.49*j,0,.485,.49),(.66,.12,.78,.57))
        g=z[z.history.eq(contrast)];n=int((g.q_BH<.05).sum());maximum=max(.55,z[z.history.isin([d[3] for d in desc])].beta_SD.abs().max()*1.06)
        for tag,col in colors.items():
            r=g[g.assay.eq(tag)];ax.scatter(r.beta_SD,-np.log10(r.q_BH),s=14,color=col,alpha=.68,edgecolors='none')
        ax.axvline(0,color=GRAY,lw=.7);ax.axhline(-np.log10(.05),color=MUTED,ls='--',lw=.85)
        ax.set(xlim=(-maximum,maximum),ylim=(-.08,4.65),xticks=[-.5,-.25,0,.25,.5],xlabel='Difference in baseline concentration (SD)',ylabel='−log₁₀(FDR q)');grid(ax)
        ax.text(.98,.96,f'{n} / {len(g)} at q < 0.05',transform=ax.transAxes,ha='right',va='top',weight='bold',fontsize=8.5)
        if j==0:legend(ax,[(l,c,'o',0) for l,c in colors.items()],loc='upper right',bbox_to_anchor=(1,.86))
        else:ax.text(.97,.31,'q = 0.05',transform=ax.transAxes,ha='right',fontsize=7,color=MUTED)
    ax=p.panel('c','Which markers distinguish patients with earlier CAD?','Held-out groups by time since prior REF. Positive values indicate higher concentrations with recorded CAD.',(.01,.49,.98,.50),(1.98,.25,.68,.43))
    fields={'IDL_PL':'IDL phospholipids','Remnant_C':'Remnant cholesterol','Gln':'Glutamine','Phe':'Phenylalanine','Tyr':'Tyrosine','Total_BCAA':'Branched-chain amino acids','bb_TC':'Routine total cholesterol','bb_LDL':'Routine LDL cholesterol','bb_APOA':'Apolipoprotein A','bb_IGF1':'IGF-1','bc_IRF':'Immature reticulocyte fraction'}
    m=e['markers'].query('history_band>0');v=m.pivot(index='field',columns='history_band',values='beta_SD').reindex(fields)
    q=m.pivot(index='field',columns='history_band',values='q_BH').reindex_like(v)
    labs=[[f'{a:+.2f}'+('*' if b<.05 else '') for a,b in zip(one,two)] for one,two in zip(v.to_numpy(),q.to_numpy())]
    heat(ax,v.to_numpy(),years(e['cutpoints'],'REF_before'),fields.values(),labs,DIV,-.38,.38)
    ax.set_xlabel('Years from prior record to baseline blood draw');ax.tick_params(axis='y',labelsize=8)
    return p

def prediction(s):
    p=Plate(4)
    a=p.panel('a','Which training events were removed?','Ten-year CAD events under successive eligibility rules',(.01,0,.47,.48),(.23,.22,.8,.3))
    stats=s['lasso_status'].set_index('arm').loc[ARMS]
    n0,n1,n2=stats.train_events.to_numpy()
    a.set(xlim=(0,1),ylim=(0,1));a.axis('off');left=0
    for n,col in [(n2,TEAL),(n0-n1,GOLD),(n1-n2,RUST)]:
        w=n/n0;a.add_patch(Rectangle((left,.71),w,.14,facecolor=col,edgecolor='none'));left+=w
    for y,n,label,col in zip([.53,.34,.15],[n2,n0-n1,n1-n2],['Retained after both screens','Removed by linked history','Removed by the subsequent NMR screen'],[TEAL,GOLD,RUST]):
        a.scatter(.025,y,s=45,c=col,marker='s');a.text(.071,y,f'{n:,}',weight='bold',va='center',size=13);a.text(.245,y,label,va='center',size=8.5)
    a.text(0,.94,f'{n0:,} events in {int(stats.train_N.iloc[0]):,} training participants',color=MUTED,fontsize=8.8)
    b=p.panel('b','Discrimination in the same patients','Ten-year, censoring-weighted ROC curves',(.49,0,.50,.48),(.68,.17,.72,.54))
    roc=s['lasso_roc'];perf=s['lasso_performance'];test='REF baseline eligible'
    for arm,col,ls,lab in [(ARMS[0],BLUE,'-','ICD only'),(ARMS[2],RUST,'--','Both screens')]:
        g=roc[(roc.test_set==test)&(roc.arm==arm)]
        auc=perf.query("test_set==@test and arm==@arm and metric=='AUC'").iloc[0].estimate
        b.plot(g.FPR,g.TPR,color=col,ls=ls,lw=2.0,label=f'{lab}   {auc:.5f}')
    b.plot([0,1],[0,1],ls=':',lw=1,color=GRAY);b.set(xlim=(0,1),ylim=(0,1.02),ylabel='Sensitivity',xlabel='False-positive rate');grid(b);b.legend(loc='lower right',frameon=False,fontsize=8)
    c=p.panel('c','Calibration in two test populations','Mean predicted minus observed ten-year risk',(.01,.49,.48,.51),(.72,.16,.81,.71))
    pf=perf.query("metric=='Calibration bias'");labels=['ICD only','REF screen','Both screens'];x=np.arange(3)
    for offset,cohort,col,label in [(-.16,'REF baseline eligible',TEAL,'REF eligible'),(.16,'All ICD eligible',GOLD,'ICD eligible')]:
        sel=pf[pf.test_set.eq(cohort)].set_index('arm').loc[ARMS].estimate*100
        c.bar(x+offset,sel,width=.30,color=col,label=label)
        for xx,yy in zip(x+offset,sel):c.text(xx,yy+(.035 if yy>=0 else -.045),f'{yy:+.2f}',ha='center',va='bottom' if yy>=0 else 'top',fontsize=7)
    c.axhline(0,color=INK,lw=.8);c.set(xticks=x,xticklabels=labels,ylabel='Calibration bias (percentage points)',ylim=(-.91,1.14));grid(c);c.legend(loc='upper right',frameon=False,ncol=2,fontsize=7.3)
    d=p.panel('d','Which protein coefficients moved?','Proteins selected by either model. Dashed line denotes equality.',(.50,.49,.49,.51),(.74,.19,.82,.63))
    raw=s['lasso_coefficients'];selected=raw[~raw.feature.isin(['(Intercept)','age','bmi','sbp','dbp','bb_TC','bb_HDL','bb_HBA1C','sex'])]
    table=selected.pivot(index='feature',columns='arm',values='coefficient')[[ARMS[0],ARMS[2]]]
    t=table.loc[table.abs().max(axis=1)>0];x,y=t.to_numpy().T
    limits=[min(x.min(),y.min())-.016,max(x.max(),y.max())+.035]
    d.plot(limits,limits,ls='--',color=GRAY,lw=1);d.scatter(x,y,color=TEAL,s=14,alpha=.62)
    for k,label,offset in [('PCSK9','PCSK9',(10,-12)),('GDF15','GDF15',(-37,12)),('NTPROBNP','NT-proBNP',(-48,10))]:
        if k not in t.index:continue
        xx,yy=t.loc[k];d.scatter(xx,yy,s=27,color=RUST);d.annotate(label,(xx,yy),xytext=offset,textcoords='offset points',fontsize=8.1,color=INK,arrowprops=dict(arrowstyle='-',lw=.65,color=RUST))
    d.set(xlim=limits,ylim=limits,xlabel='ICD-only training coefficient',ylabel='Screened training coefficient');grid(d)
    return p

def matches(s,t):
    p=Plate(5)
    a=p.panel('a','Coverage as the match count rises','NMR matches. Coverage of participants and observed events.',(.01,0,.49,.49),(.71,.15,.79,.54))
    g=s['twin_coverage'].sort_values('min_twins');xx=np.arange(len(g))
    a.fill_between(xx,100*g.case_coverage.to_numpy(),100*g.coverage.to_numpy(),color='#e3c297',alpha=.52)
    for k,col,l in [('coverage',TEAL,'Participants'),('case_coverage',RUST,'CAD events')]:
        a.plot(xx,100*g[k],lw=2,marker='o',ms=4,color=col,label=l)
    a.set(xlabel='Minimum matched reference families',ylabel='Retained (%)',xticks=xx,xticklabels=g.min_twins.astype(str),ylim=(0,75));grid(a);a.legend(fontsize=8,frameon=False)
    b=p.panel('b','Error across all patients and in cases','NMR + routine blood. Each point is one match-count quartile.',(.51,0,.48,.49),(.73,.25,.80,.56))
    r=t['density_gradient'].query("panel=='met_bbc' and level>=0").sort_values('level')
    x=r.Brier.to_numpy();y=r.case_Brier.to_numpy()
    b.plot(x,y,color='#9eafab',lw=1.6)
    for i,(xx,yy) in enumerate(zip(x,y)):
        b.scatter(xx,yy,s=105+42*i,facecolor=HEAT(.35+.18*i),edgecolor='white',zorder=2)
        b.annotate('Q'+str(i+1),(xx,yy),xytext=(6,6),textcoords='offset points',weight='bold',size=8)
    b.set(xlim=(min(x)-.008,max(x)+.012),ylim=(min(y)-.02,max(y)+.028),xlabel='Brier error across all participants',ylabel='Brier error among eventual cases');grid(b)
    c=p.panel('c','Error at the same level of predicted risk','Metabolic matching. Rows show quartiles of matched-family count.',(.01,.505,.52,.485),(.82,.13,.78,.65))
    r=s['risk_by_count'].query('level>=0').pivot(index='level',columns='risk_bin',values='brier').sort_index()
    im=c.imshow(r.to_numpy(),cmap=HEAT,aspect='auto',vmin=0,vmax=r.max().max())
    c.set(xticks=np.arange(10),xticklabels=np.arange(1,11),yticks=range(4),yticklabels=['Q1','Q2','Q3','Q4'],xlabel='Molecular risk decile',ylabel='Match count');c.tick_params(length=0)
    c.set_xticks(np.arange(-.5,10),minor=True);c.set_yticks(np.arange(-.5,4),minor=True);c.grid(which='minor',color='white',linewidth=1);c.tick_params(which='minor',length=0)
    cb=p.fig.colorbar(im,ax=c,orientation='horizontal',pad=.29,fraction=.09,aspect=34);cb.set_label('Ten-year Brier error',labelpad=1);cb.ax.tick_params(labelsize=7)
    d=p.panel('d','Does selecting by count help?','Equal coverage within each predicted-risk decile',(.54,.505,.45,.485),(.72,.16,.78,.64))
    v=t['policy_value'].query("panel=='met_bbc' and task=='post_assay_error' and policy=='family_count' and comparator=='risk_only' and metric=='Brier'").sort_values('budget')
    x=100*v.budget.to_numpy();y=1000*v.difference.to_numpy()
    d.fill_between(x,1000*v.lower.to_numpy(),1000*v.upper.to_numpy(),color=RUST,alpha=.17);d.plot(x,y,color=RUST,marker='o',lw=2)
    d.axhline(0,ls=':',color=INK);d.set(xlabel='Fraction selected within each decile (%)',ylabel='Excess Brier error × 1,000',xticks=x,ylim=(min(-.55,1000*v.lower.min()-.5),1000*v.upper.max()+1));grid(d)
    for xx,yy in zip(x,y):d.annotate(f'{yy:+.1f}',(xx,yy),xytext=(0,8),textcoords='offset points',ha='center',fontsize=8,weight='bold')
    return p

def assemble_deck(folder):
    template = Path(__file__).with_name("figure_plate_template.pptx")
    with ZipFile(template) as source, ZipFile(folder / "Fig.pptx", "w", ZIP_DEFLATED) as deck:
        for name in source.namelist():
            if name.startswith("ppt/media/Fig") and name.endswith(".png"):
                deck.writestr(name, (folder / "Panels" / Path(name).name).read_bytes())
            else:
                deck.writestr(name, source.read(name))


def render_paper(report, submission):
    cad=report/"CAD"
    inputs=[submission/"Figure_source_data.xlsx", cad/"Followup.xlsx",
            cad/"CAD_history_duration.xlsx", cad/"BBC_twins.xlsx"]
    if all(path.is_file() for path in inputs):
        models=pd.read_excel(inputs[2],sheet_name="Combined panels")
        if "model" in models and set(ASSAYS).issubset(models.model):
            render(*inputs,submission/"Manuscript_figures")
            return
    print("The five CAD plates need the completed remote-history and BBC matching reports.")


def read(path,sheets):
    with pd.ExcelFile(path) as book:return {name:book.parse(name) for name in sheets}

def render(legacy,empirical,fixed,twins,output):
    source=read(legacy,['date_curve','record_flow','date_bins','lead_time','lasso_roc','lasso_status','lasso_performance','lasso_coefficients','risk_by_count','twin_coverage'])
    e=read(empirical,['cutpoints','history_auc','markers'])
    f=read(fixed,['All cases','Remote history AUC','Combined panels','Individual markers'])
    t=read(twins,['density_gradient','policy_value'])
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp, plt.rc_context({'font.family':'DejaVu Sans','font.size':8.6,'text.color':INK,'axes.labelcolor':INK,'axes.edgecolor':'#a5b3ba','legend.frameon':False,'axes.spines.top':False,'axes.spines.right':False,'xtick.color':MUTED,'ytick.color':MUTED,'xtick.labelsize':8,'ytick.labelsize':8,'axes.labelsize':8.6,'pdf.fonttype':42,'svg.fonttype':'none','axes.linewidth':.7}):
        dest=Path(tmp);manifest={}
        for plot,args in [(dates,(source,)),(history,(e,f)),(molecules,(e,f)),(prediction,(source,)),(matches,(source,t))]:
            plate=plot(*args);manifest[f'Fig{plate.n}']=plate.export(dest)
        (dest/'layout.json').write_text(json.dumps({'width':W,'height':H,'figures':manifest},indent=2))
        assemble_deck(dest)
        shutil.copytree(dest,output,dirs_exist_ok=True)


# Draw the CAD manuscript panels from the published aggregate workbooks.
matplotlib.use("Agg")

HISTORY_INK = "#183546"
HISTORY_TEAL = "#007c78"
AMBER = "#aa5127"
PALE = "#e6ecee"
HISTORY_HEAT = LinearSegmentedColormap.from_list("history", ["#f4f5ed","#b6d8c7","#5baf9e","#116a69","#164853"])
DIVERGE = LinearSegmentedColormap.from_list("analyte", ["#1f6688","#a8d1df","#f5f2ea","#ebbb92","#b65332"])
MARKERS = {
    "IDL_PL":"IDL phospholipids", "Remnant_C":"Remnant cholesterol", "ApoB":"Apolipoprotein B (NMR)",
    "Gln":"Glutamine","Phe":"Phenylalanine","Tyr":"Tyrosine","Total_BCAA":"Branched-chain amino acids",
    "bb_TC":"Total cholesterol","bb_HDL":"HDL cholesterol","bb_LDL":"LDL cholesterol","bb_APOA":"Apolipoprotein A",
    "bb_IGF1":"IGF-1","bb_HBA1C":"Glycated hemoglobin","bc_IRF":"Immature reticulocyte fraction",
}
MODEL_NAMES = {"met":"NMR", "bb":"Chemistry","bc":"Blood counts","bb+bc":"Routine blood","met+bb+bc":"Combined"}

def sheet(book, name):
    return pd.read_excel(book, sheet_name=name)

def save(fig, folder, name):
    for fmt in ("pdf","png"):
        fig.savefig(folder/(name+"."+fmt),dpi=300,facecolor="white",bbox_inches="tight",pad_inches=.13)
    plt.close(fig)

def title(ax, label, text):
    ax.set_title(label+"   "+text,loc="left",fontweight="bold",color=HISTORY_INK,pad=11,fontsize=11)

def intervals(ax, x, lo, hi, y, color, marker="o", label=None):
    ax.hlines(y,lo,hi,color=color,lw=1.6)
    ax.scatter(x,y,s=30,marker=marker,c=color,edgecolors="white",linewidths=.45,zorder=3,label=label)

def format_auc(ax):
    ax.axvline(.5,color="#839398",ls=":",lw=1)
    ax.set_xlabel("History classification AUC")
    ax.grid(axis="x",color=PALE,linewidth=.65)
    ax.set_axisbelow(True)

def year_labels(bounds, clock):
    rows=bounds[bounds.clock.eq(clock)].sort_values("band")
    out=[]
    for r in rows.itertuples():
        low=(r.min_day-1)/365.25
        out.append(f">{low:.1f}" if pd.isna(r.max_day) else f"{low:.1f}–{r.max_day/365.25:.1f}")
    return out

def timing(fixed, empirical, folder):
    counts=sheet(fixed,"All cases").iloc[:-1]
    hist=sheet(empirical,"history_auc")
    dates=sheet(empirical,"cutpoints")
    grid=hist.query("panel=='met_bbc' and hospital_band>0 and history_band>0 and not within_treatment")
    fig,axes=plt.subplots(2,2,figsize=(10,7.6),layout="constrained")
    ax=axes[0,0]
    z=counts.iloc[:,5:].to_numpy().T
    ax.imshow(z,cmap=HISTORY_HEAT,vmin=0,aspect="auto")
    for (i,j),v in np.ndenumerate(z):
        ax.text(j,i,f"{int(v):,}",ha="center",va="center",weight="bold",color="white" if v>z.max()*.52 else HISTORY_INK)
    ax.set_xticks(range(len(counts)),counts.post.str.replace(" y",""));ax.set_yticks(range(z.shape[0]),counts.columns[5:].str.replace(" y",""))
    ax.set_ylabel("Prior record to baseline (years)");ax.set_xlabel("Baseline to first hospital CAD (years)")
    title(ax,"a","Hospital cases with documented prior CAD")
    ax=axes[0,1]
    bands=list(range(1,len(year_labels(dates,"REF_before"))+1));after=list(range(1,len(year_labels(dates,"hospital_after"))+1))
    values=grid.pivot(index="history_band",columns="hospital_band",values="auc").reindex(index=bands,columns=after)
    n=grid.pivot(index="history_band",columns="hospital_band",values="positive").reindex_like(values)
    ax.imshow(values,cmap=HISTORY_HEAT,vmin=.55,vmax=.9,aspect="auto")
    for (i,j),v in np.ndenumerate(values.to_numpy()):
        lab="—" if not np.isfinite(v) else f"{v:.2f}\n(n={n.iloc[i,j]:.0f})"
        ax.text(j,i,lab,ha="center",va="center",fontsize=9,color="white" if v>.75 else HISTORY_INK)
    ax.set_xticks(range(len(after)),year_labels(dates,"hospital_after"));ax.set_yticks(range(len(bands)),year_labels(dates,"REF_before"))
    ax.set_xlabel("Baseline to first hospital CAD (years)");ax.set_ylabel("Prior record to baseline (years)")
    title(ax,"b","Combined-panel AUC in held-out families")
    ax=axes[1,0];auc=sheet(fixed,"Remote history AUC")
    for adjusted,offset,c,m,lab in [(False,-.11,HISTORY_TEAL,"o","Overall"),(True,.11,AMBER,"D","Within treatment")]:
        v=auc[auc.contrast.str.contains("prior ≥5 y",regex=False)&auc.lipid_treatment_stratified.eq(adjusted)]
        intervals(ax,v.auc,v.lower,v.upper,np.arange(len(v))+offset,c,m,lab)
    ax.set_yticks(range(len(counts)),counts.post);ax.invert_yaxis();ax.set_xlim(.43,.9);format_auc(ax)
    ax.set_ylabel("Baseline to first hospital CAD");ax.legend(loc="lower right",bbox_to_anchor=(1,-.37),ncol=2)
    title(ax,"c","Remote history by time to hospitalization")
    ax=axes[1,1];c=sheet(fixed,"Combined panels")
    intervals(ax,c.auc,c.lower,c.upper,np.arange(len(c))-.11,HISTORY_TEAL)
    intervals(ax,c.within_treatment_AUC,c.within_treatment_lower,c.within_treatment_upper,np.arange(len(c))+.11,AMBER,"D")
    ax.set_yticks(range(len(c)),c.model.map(MODEL_NAMES));ax.invert_yaxis();ax.set_xlim(.43,.9);format_auc(ax)
    title(ax,"d","Five models in the same remote-history test set")
    save(fig,folder,"Fig2")

def history_molecules(fixed, empirical, folder):
    hist=sheet(empirical,"markers")
    order=[key for key in MARKERS if key in set(hist.field)]
    fig,axes=plt.subplots(1,2,figsize=(10,5.7),layout="constrained",width_ratios=[1.35,1])
    ax=axes[0]
    sel=hist[hist.field.isin(order)&hist.history_band.gt(0)]
    vals=sel.pivot(index="field",columns="history_band",values="beta_SD").reindex(order)
    qs=sel.pivot(index="field",columns="history_band",values="q_BH").reindex_like(vals)
    ax.imshow(vals,cmap=DIVERGE,aspect="auto",vmin=-.37,vmax=.37)
    for (i,j),v in np.ndenumerate(vals.to_numpy()):
        ax.text(j,i,"—" if not np.isfinite(v) else f"{v:+.2f}"+("*" if qs.iloc[i,j]<.05 else ""),
                va="center",ha="center",fontsize=8,color="white" if abs(v)>.285 else HISTORY_INK)
    ax.set_yticks(range(len(order)),[MARKERS[k] for k in order])
    ax.set_xticks(range(len(vals.columns)),year_labels(sheet(empirical,"cutpoints"),"REF_before"))
    ax.set_xlabel("Prior record to blood draw (years)");title(ax,"a","History contrasts in four duration groups")
    ax=axes[1];markers=sheet(fixed,"Individual markers")
    keys=["met/IDL_PL","met/Remnant_C","bb_TC","bb_HDL","bb_HBA1C","met/Gln","met/Phe","bc_IRF"]
    names=[k for k in keys if k in set(markers.marker)]
    for flag,off,col,mark,lab in [(False,-.13,HISTORY_TEAL,"o","Base adjustment"),(True,.13,AMBER,"D","+ lipid treatment")]:
        z=markers.query("post=='≥5 y' and history=='≥5 y' and lipid_treatment_adjusted==@flag").set_index("marker").reindex(names)
        intervals(ax,z.beta_SD,z.lower,z.upper,np.arange(len(z))+off,col,mark,lab)
    ax.set_yticks(range(len(names)),[MARKERS[k.removeprefix("met/")] for k in names],fontsize=8)
    ax.invert_yaxis();ax.axvline(0,color="#899ba0",ls=":");ax.grid(axis="x",color=PALE);ax.set_axisbelow(True)
    ax.set_xlabel("Prior minus no-prior group (SD)");ax.legend(loc="lower center",bbox_to_anchor=(.5,-.23),ncol=2,fontsize=8)
    title(ax,"b","Both record intervals ≥5 years")
    save(fig,folder,"Fig3")

def summary_figure(fixed, empirical, folder):
    counts=sheet(fixed,"All cases").set_index("post");r=counts.loc["All"];after=r.REF_prior-counts.iloc[0].REF_prior
    c=sheet(fixed,"Combined panels").set_index("model")
    fig=plt.figure(figsize=(18/2.54,11/2.54))
    ax=fig.add_axes([0,0,1,1]);ax.set_axis_off()
    fig.text(.045,.925,"Recognizing coronary history before a first hospital diagnosis",color=HISTORY_INK,size=12.5,weight="bold")
    fig.text(.045,.85,f"{int(r.hospital_cases):,} first post-baseline hospital cases; {int(r.REF_prior):,} had pre-baseline records.",size=10,color=HISTORY_INK)
    fig.text(.045,.79,f"{int(after):,} of those with prior records first appeared in hospital data after year one.",size=9.5,color=HISTORY_INK)
    ax.plot([.155,.5,.84],[.60]*3,transform=ax.transAxes,color="#91b7b6",lw=3)
    for x,l,sub in [(.155,"Prior CAD record","≥5 years before"),(.5,"Blood draw","baseline"),(.84,"First hospital CAD code","≥5 years after")]:
        ax.scatter(x,.60,transform=ax.transAxes,c=HISTORY_TEAL if x!=.5 else AMBER,s=80,zorder=3)
        ax.text(x,.665,l,ha="center",transform=ax.transAxes,fontsize=9.5,weight="bold",color=HISTORY_INK)
        ax.text(x,.52,sub,ha="center",transform=ax.transAxes,fontsize=9,color=HISTORY_INK)
    anchor=sheet(fixed,"Target comparisons").set_index("contrast").loc["Both ≥5 y"]
    fig.text(.045,.415,f"{int(anchor.ref_prior_qualifying):,} patients had this remote history. Classification in held-out families:",size=9.5,color=HISTORY_INK)
    for x,model,lab in [(.47,"bb+bc","Routine blood"),(.75,"met","NMR metabolites")]:
        fig.text(x,.31,lab,weight="bold",size=10,color=HISTORY_TEAL)
        fig.text(x,.227,f"{c.at[model,'auc']:.3f}",weight="bold",size=13,color=HISTORY_INK)
        fig.text(x,.14,f"{c.at[model,'within_treatment_AUC']:.3f}",size=11,color=AMBER)
    fig.text(.045,.23,"History AUC",size=10,color=HISTORY_INK)
    fig.text(.045,.14,"AUC within lipid-treatment strata",size=9.5,color=HISTORY_INK)
    cohort=c.loc["met"]
    fig.text(.045,.045,f"Same test sample: {int(cohort.positive):,} with remote prior history and {int(cohort.comparison):,} with no earlier record.",size=8.5,color=HISTORY_INK)
    for fmt in ("pdf","png"):
        fig.savefig(folder/("GraphicalAbstract."+fmt),dpi=330,facecolor="white")
    plt.close(fig)


def secondary(report, folder):
    labels={"cvd_cad":"CAD","mi":"MI","cvd_afib":"Atrial fibrillation","cvd_hfail":"Heart failure","cvd_pad":"Peripheral artery disease","stroke_i":"Ischemic stroke"}
    scores=sheet(report/"Six_outcomes_full_followup.xlsx","paired_auc")
    left=scores[scores.reference.eq("met_common")].set_index("outcome").reindex(labels)
    right=scores[scores.reference.eq("bbc_common")].set_index("outcome").reindex(labels)
    fig,axes=plt.subplots(1,2,figsize=(8.3,3.8),layout="constrained",width_ratios=[1.15,1])
    ax=axes[0];y=np.arange(len(labels));ax.set_yticks(y,[(f"{l}  ({int(n):,})" if pd.notna(n) else f"{l}  (NA)") for l,n in zip(labels.values(),left.positive)])
    for v,col,off,mark,lab in [(left,HISTORY_TEAL,-.09,"o","vs NMR"),(right,AMBER,.09,"D","vs routine blood")]:
        intervals(ax,v.difference,v.lower,v.upper,y+off,col,mark,lab)
    ax.axvline(0,color="#899ba0",ls=":");ax.invert_yaxis();ax.set_xlabel("Paired AUC difference")
    ax.legend(loc="upper center",bbox_to_anchor=(.48,-.16),ncol=2)
    title(ax,"a","Adding the second assay")
    ax=axes[1];v=sheet(report/"Six_outcomes_full_followup.xlsx","counts").query("hospital_band==0").set_index("outcome").reindex(labels)
    ax.barh(y,v.prior_pct,color=HISTORY_TEAL,alpha=.86);ax.set_yticks(y,labels.values());ax.invert_yaxis();ax.set_xlim(0,max(v.prior_pct)*1.25)
    for i,pct in enumerate(v.prior_pct):ax.text(pct+.12,i,f"{pct:.1f}%",va="center",size=8)
    ax.set_xlabel("Prior REF among first hospital cases (%)");title(ax,"b","Documented history by endpoint")
    save(fig,folder,"FigS7")
    twin=report/"CAD/BBC_twins.xlsx"
    if not twin.is_file():return
    grad=sheet(twin,"density_gradient")
    fig,axes=plt.subplots(1,3,figsize=(9.5,3.1),layout="constrained")
    for ax,(label,variable,ylab) in zip(axes,[("a","observed_risk","Ten-year event risk (%)"),("b","Brier","Overall Brier score"),("c","case_Brier","Brier score among cases")]):
        for key,col,m,lab in [("bbc",HISTORY_TEAL,"o","Routine blood"),("met_bbc",AMBER,"D","NMR + routine blood")]:
            z=grad[(grad.panel==key)&grad.level.ge(0)].sort_values("level")
            ax.plot(z.level+1, z[variable]*(100 if variable=="observed_risk" else 1),label=lab,color=col,marker=m,lw=2)
        ax.set_xticks([1,2,3,4]);ax.set_xlabel("Match-count quartile");ax.grid(axis="y",color=PALE)
        title(ax,label,ylab)
    axes[1].legend(loc="upper center",bbox_to_anchor=(.5,-.23),ncol=2,fontsize=8)
    save(fig,folder,"FigS8")


def render_history(report, output):
    fixed=report/"CAD/CAD_history_duration.xlsx";empirical=report/"CAD/Followup.xlsx"
    with pd.ExcelFile(fixed) as book:
        if "Combined panels" not in book.sheet_names or "model" not in book.parse("Combined panels").columns:
            print("No estimated remote-history panel comparison. Skipping clinical-history artwork.")
            return
    output.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as temp, plt.rc_context({
            "font.family":"DejaVu Sans","font.size":9,"axes.spines.top":False,
            "axes.spines.right":False,"axes.labelcolor":HISTORY_INK,"text.color":HISTORY_INK,
            "axes.edgecolor":"#a8b7bb","legend.frameon":False,"pdf.fonttype":42}):
        folder=Path(temp)
        timing(fixed,empirical,folder)
        history_molecules(fixed,empirical,folder)
        summary_figure(fixed,empirical,folder)
        secondary(report,folder)
        for path in folder.iterdir():
            path.replace(output/path.name)


if __name__ == "__main__":
    import sys
    if sys.argv[1:2] == ["clinical-history-figures"]:
        del sys.argv[1]
        p=argparse.ArgumentParser(description='Draw the CAD manuscript panels from the published aggregate workbooks.')
        p.add_argument("--report",required=True,type=Path,help="paper/ehj/full_followup/prot_met_bbc")
        p.add_argument("--output",required=True,type=Path)
        a=p.parse_args();render_history(a.report,a.output)
    else:
        p=argparse.ArgumentParser(description=__doc__)
        p.add_argument('--source-data',required=True,type=Path,help='Source_data directory in the submission bundle')
        p.add_argument('--output',required=True,type=Path)
        args=p.parse_args();d=args.source_data
        render(d/'Figure_source_data.xlsx',d/'CAD_full_followup.xlsx',d/'CAD_history_duration.xlsx',d/'CAD_BBC_twins.xlsx',args.output)
