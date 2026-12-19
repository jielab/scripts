"""Render the CAD manuscript figures from the aggregate workbook (no participant data required)."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import PathPatch,Rectangle
from matplotlib.path import Path as MPath
from matplotlib.lines import Line2D
from matplotlib import patheffects
from scipy.cluster.hierarchy import linkage,leaves_list

INK='#192C3A'; TEAL='#087F80'; INDIGO='#514477'; PINK='#A13C62'; BLUE='#326998'; GOLD='#AA6925'; PALE='#D9E8E8'; GREY='#637681'
COLOR=[TEAL,INDIGO,PINK,BLUE,GOLD,'#5F8564']
SEQ=LinearSegmentedColormap.from_list('water',['#f5f8f6','#b6d9d2','#60a7a4','#17696d','#163d52'])
DIV=LinearSegmentedColormap.from_list('contrast',['#226F87','#99c8c9','#faf9f5','#dfaec0','#963451'])
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':12,'axes.labelsize':9.3,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#91a1a7','axes.labelcolor':INK,'axes.titlecolor':INK,'xtick.color':INK,'ytick.color':INK,'text.color':INK,'xtick.labelsize':8.5,'ytick.labelsize':8.5,'legend.fontsize':8.4,'legend.frameon':False,'pdf.fonttype':42,'axes.axisbelow':True,'svg.fonttype':'none'})
def title(ax,letter,s):
    # Reserve a title row before placing headings on shared physical column guides.
    ax.set_title(' ', loc='left', pad=14, fontsize=11.5)
    ax._yy_heading = (letter, s)
def grid(ax,axis='y'):ax.grid(axis=axis,color='#dce3e3',lw=.6)
def axes(fig,r,c,**kw):return fig.add_gridspec(r,c,**kw)
def fig(w,h):
    f=plt.figure(figsize=(w,h),layout='constrained')
    f.get_layout_engine().set(w_pad=.105,h_pad=.09)
    return f
def save(f,out,name):
    f.canvas.draw()
    f.set_layout_engine('none')
    panels = [a for a in f.axes if hasattr(a, '_yy_heading')]
    height = f.get_figheight()
    for ax in panels:
        pos = ax.get_position()
        same_row = [p.get_position().y1 for p in panels if abs(p.get_position().y1 - pos.y1) < .035]
        y = min(max(same_row) + .11 / height, 1 - .23 / height)
        x = .014 if pos.x0 < .48 else .522
        letter, heading = ax._yy_heading
        f.text(x, y, letter, fontsize=15, weight='bold', color='black', va='bottom')
        f.text(x + .034, y, heading, fontsize=11.4, weight='bold', va='bottom')
    for ext in ['png','pdf']:
        f.savefig(out / (name + '.' + ext), dpi=600, facecolor='white', pad_inches=0)
    plt.close(f)
def dotci(a,d,y,col,marker='o'):
    v,lo,hi=(d[k].to_numpy(dtype=float) for k in ['auc','lower','upper'])
    a.errorbar(v,y,xerr=np.vstack([v-lo,hi-v]),fmt=marker,color=col,capsize=2.6,ms=5,lw=1.5,zorder=4)
def rocaxis(a):
    a.plot([0,1],[0,1],ls=':',lw=.9,color=GREY);a.set(xlim=(0,1),ylim=(0,1.02),xlabel='False-positive rate',ylabel='True-positive rate');grid(a)
def ribbon(a,x1,x2,b0,b1,t0,t1,color):
    mid=(x1+x2)/2
    pts=[(x1,b0),(mid,b0),(mid,t0),(x2,t0),(x2,t1),(mid,t1),(mid,b1),(x1,b1),(x1,b0)]
    a.add_patch(PathPatch(MPath(pts,[1,4,4,4,2,4,4,4,79]),fc=color,alpha=.67,ec='white',lw=.35))
def main1(s):
    f=plt.figure(figsize=(8.55,9.65))
    a=f.add_axes([.089,.746,.892,.201]);title(a,'a','Records around the blood draw')
    tr=lambda x:np.arcsinh(np.asarray(x)/100)
    d=s['date_curve'];a.axvspan(tr(-3652),0,color='#f0f6f3');a.axvline(0,color=GREY,lw=1)
    for (name,v),c,ls in zip(d.groupby('source',sort=False),COLOR,['-','-','--','-','--',':']):
        a.plot(tr(v.day),100*v.recorded/v.N,label=name.replace('Mapped ','').replace('UKB ',''),color=c,lw=1.65,ls=ls)
    a.set(xlim=(tr(-3652),tr(365)),ylim=(0,101),xticks=tr([-3652,-730,-90,0,90,365]),xticklabels=['−10 y','−2 y','−90 d','0','90 d','1 y'],xlabel='Time relative to blood sampling',ylabel='First-year cases (%)');grid(a);a.legend(loc='upper left',ncol=3,columnspacing=.95,handlelength=1.7)
    a=f.add_axes([.025,.329,.95,.340]);title(a,'b','From pre-baseline CAD to the first hospital code')
    a.set(xlim=(-.004,1.020),ylim=(-.03,1.11));a.axis('off')
    p=s['history_paths'].assign(cohort='Prior CAD')
    levels=[('cohort',['Prior CAD']),('evidence',['Self-report only','Both','GP/procedure only','Neither']),
            ('before',['<5 y','5–<10 y','≥10 y']),('after',['Year 1','Years 2–10','After 10 y'])]
    xs=[.002,.29,.646,.998]
    periods=levels[-1][1]
    colors={'Year 1':PINK,'Years 2–10':'#539DA6','After 10 y':INDIGO}
    positions=[]
    total=p.N.sum()
    scale=.76/total
    gap=.067
    bar=.009
    for x,(column,labels),heading in zip(xs,levels,['All cases','Earlier evidence','Prior CAD to sampling','Sampling to hospital']):
        sums=p.groupby(column).N.sum().reindex(labels,fill_value=0)
        height=.76 + gap*(len(labels)-1)
        top=(.96+height)/2
        loc={}
        for label,n in sums.items():
            loc[label]=(top-n*scale,top)
            top-=n*scale+gap
        positions.append(loc)
        ha='left' if x<.01 else 'right' if x>.97 else 'center'
        a.text(x,1.055,heading,va='center',ha=ha,fontsize=9.2,fontweight='bold')
    # The admission-window colour is retained across the three links. Separate
    # offsets for each window keep the same stratum contiguous through every node.
    for level in range(3):
        src,ls=levels[level]
        dst,ld=levels[level+1]
        left={k:positions[level][k][1] for k in ls}
        right={k:positions[level+1][k][1] for k in ld}
        for period in periods:
            cells=p[p.after==period].pivot_table(index=src,columns=dst,values='N',aggfunc='sum',fill_value=0)
            cells=cells.reindex(index=ls,columns=ld,fill_value=0)
            for k in ls:
                for v in ld:
                    h=cells.loc[k,v]*scale
                    if h:
                        ribbon(a,xs[level]+bar,xs[level+1],left[k]-h,left[k],right[v]-h,right[v],colors[period])
                        left[k]-=h
                        right[v]-=h
        for k in ls:
            if not np.isclose(left[k],positions[level][k][0]):raise ValueError('Sankey source total differs')
        for k in ld:
            if not np.isclose(right[k],positions[level+1][k][0]):raise ValueError('Sankey destination total differs')
    display={'Both':'Both sources','Neither':'Neither source','Prior CAD':'Prior CAD'}
    for level,((col,labels),x,loc) in enumerate(zip(levels,xs,positions)):
        for label in labels:
            bottom,top=loc[label]
            n=round((top-bottom)/scale)
            a.add_patch(Rectangle((x,bottom),bar,top-bottom,fc=colors[label] if level==3 else INK,zorder=4))
            name=display.get(label,label)
            tag=f'{name}  {n:,}' if level else f'Prior CAD\n{n:,}'
            a.text(x-.007 if level==3 else x+bar+.006,(top+bottom)/2,tag,
                   fontsize=8.1 if level==1 else 8.7,ha='right' if level==3 else 'left',
                   va='center',weight='semibold',zorder=5,bbox=dict(fc='white',alpha=.91,ec='none',pad=1.3))
    a=f.add_axes([.099,.083,.354,.195]);title(a,'c','Agreement between sources')
    d=s['source_pairs'];labs=['SRD','GP','Lipid Rx','ICD-10','REF','FOD'];a.set(xlim=(-.55,5.55),ylim=(5.58,-.55),aspect='auto')
    for i,row in enumerate(labs):
        for j,col in enumerate(labs):
            r=d[(d.row==row)&(d.col==col)].iloc[0]
            if i==j:a.text(j,i,f'{int(r.n):,}',ha='center',va='center',fontsize=7.6,weight='bold');continue
            if i>j:
                a.add_patch(Rectangle((j-.46,i-.46),.92,.92,fc=SEQ(r.discord_pct/100)))
                a.text(j,i,f'{r.discord_pct:.0f}%',ha='center',va='center',fontsize=7.4,color='white' if r.discord_pct>60 else INK)
            else:
                a.scatter(j,i,s=240*abs(r.rho)+22,color=DIV((r.rho+1)/2),edgecolor='#b5c1c5',lw=.45)
                a.text(j,i,f'{r.rho:.2f}',ha='center',va='center',fontsize=7.1,color='white' if abs(r.rho)>.7 else INK)
    a.set(xticks=range(6),xticklabels=labs,yticks=range(6),yticklabels=labs,xlabel='Lower, dates straddling baseline (%)\nUpper, Spearman ρ     Diagonal, dated cases')
    a.tick_params(length=0);plt.setp(a.get_xticklabels(),fontsize=7.7);a.spines[:].set_visible(False)
    a=f.add_axes([.620,.083,.350,.195]);title(a,'d','Prior CAD by hospital interval')
    d=s['date_bins'];y=np.arange(len(d));pct=100*d.prior/d.N
    a.hlines(y,0,pct,color='#bbd6d3',lw=4);a.scatter(pct,y,s=48,color=TEAL,zorder=3)
    for j,val in enumerate(pct):a.text(val+1.2,j,f'{val:.1f}%',va='center',fontsize=8.4)
    a.set(xlim=(0,41),ylim=(5.6,-.6),yticks=y,yticklabels=['1–90 d','91–365 d','Year 2','Years 3–5','Years 6–10','After 10 y'],xlabel='Cases with a pre-baseline REF (%)');grid(a,'x')
    return f
def main2(s):
    f=fig(8.6,6.65);g=axes(f,2,2,height_ratios=[1,1.15],hspace=.16,wspace=.1)
    a=f.add_subplot(g[0,0]);title(a,'a','First-year NMR score distributions')
    for i,(key,c) in enumerate([('No prior evidence',BLUE),('Prior CAD',PINK)]):
        v=s['score_density'].query('history==@key');r=v.iloc[0];h=v.density.to_numpy()*.215
        a.fill_between(v.score,i,i+h,color=c,alpha=.27);a.plot(v.score,i+h,color=c,lw=1.8)
        a.plot([r.q25,r.q75],[i,i],lw=4,color=c);a.scatter(r['median'],i,s=30,color='white',edgecolor=c,lw=1.5,zorder=4)
        a.text(.02,i+.50,f"{key}: median {r['median']:.2f} (n = {int(r.N)})",fontsize=8.8,color=c,weight='bold')
    a.set(xlim=(0,1),ylim=(-.14,1.68),yticks=[],xlabel='NMR history score');a.spines['left'].set_visible(False)
    a=f.add_subplot(g[0,1]);title(a,'b','Prior CAD across score bands')
    v=s['score_bands'];x=(v.left+v.right)/2;y=100*v.fraction
    a.fill_between(x,100*v.lower,100*v.upper,color='#ead3dc',alpha=.65);a.plot(x,y,color=PINK,lw=1.8);a.scatter(x,y,s=18+v.N/3,color=PINK,edgecolor='white',zorder=3)
    for xi,yi,p,n in zip(x,y,v.positive,v.N):a.annotate(f'{p}/{n}',(xi,yi),xytext=(0,9),textcoords='offset points',ha='center',fontsize=8.2)
    a.set(xlim=(0,1),ylim=(0,82),xlabel='NMR history score (band midpoint)',ylabel='Patients with prior CAD (%)');grid(a)
    d=s['Combined panels'].set_index('model').loc[['met','bb','bc','bb+bc','met+bb+bc']].reset_index()
    labs=['NMR','Chemistry','Blood counts','Routine blood','NMR + routine']; y=np.arange(5)[::-1]
    for j,(prefix,c,head) in enumerate([('',TEAL,'All pairs'),('within_treatment_',INDIGO,'Same lipid-treatment status')]):
        a=f.add_subplot(g[1,j]);title(a,'c' if j==0 else '',head)
        a.axvspan(.48,.50,color='#f4f3ef');a.axvline(.50,color=GREY,ls='--',lw=1)
        df=d[[prefix+'auc' if j==0 else 'within_treatment_AUC',prefix+'lower',prefix+'upper']].copy();df.columns=['auc','lower','upper'];dotci(a,df,y,c)
        for k,r in enumerate(df.itertuples()):a.text(.868,y[k],f'{r.auc:.2f}',ha='right',va='center',fontsize=8.7,color=c,weight='bold')
        a.set(xlim=(.48,.88),ylim=(-.65,4.65),yticks=y,yticklabels=labs if j==0 else [],xticks=[.5,.6,.7,.8],xlabel='AUC for remote prior CAD');grid(a,'x')
    return f
def main3(s):
    f=fig(8.5,6.85);g=axes(f,2,1,height_ratios=[1,1.06],hspace=.11)
    a=f.add_subplot(g[0]);title(a,'a','Blood measurements associated with remote prior CAD')
    v=s['Individual markers'].query("post=='≥5 y' and history=='≥5 y' and lipid_treatment_adjusted").copy()
    v['block']=np.select([v.marker.str.startswith('met/'),v.marker.str.startswith('bb_')],['NMR','Chemistry'],default='Blood counts');v['logq']=-np.log10(v.q_BH)
    for code,c,m in [('NMR',TEAL,'o'),('Chemistry',PINK,'D'),('Blood counts',GOLD,'s')]:
        z=v[v.block==code];a.scatter(z.beta_SD,z.logq,s=np.where(z.q_BH<.05,21,12),c=c,marker=m,alpha=.72,edgecolor='white',lw=.3,label=f'{code} ({(z.q_BH<.05).sum()}/{len(z)})')
    a.axhline(-np.log10(.05),color=GREY,ls=':',lw=1);a.axvline(0,color='#aebabb',lw=.8)
    for k,label,xy in [('bb_TC','Total cholesterol',(.22,.82)),('met/Gln','Glutamine',(.80,.72)),('met/IDL_PL','IDL phospholipids',(.25,.67)),('met/Phe','Phenylalanine',(.74,.55))]:
        r=v[v.marker==k]
        if len(r):a.annotate(label,(r.beta_SD.iloc[0],r.logq.iloc[0]),xytext=xy,textcoords='axes fraction',fontsize=8.4,arrowprops=dict(arrowstyle='-',lw=.6,color=GREY))
    a.set(xlabel='Treatment-adjusted difference from comparators (SD)',ylabel='−log₁₀(FDR q)');a.legend(loc='upper left',bbox_to_anchor=(.38,1),ncol=3,fontsize=7.6);grid(a)
    a=f.add_subplot(g[1]);title(a,'b','Baseline metabolic profile by duration of prior CAD')
    d=s['markers'].query("block=='met' and history_band>0")
    names={'Total_C':'Total cholesterol','Clinical_LDL_C':'LDL cholesterol','Remnant_C':'Remnant chol.','IDL_PL':'IDL phospholipids','Gln':'Glutamine','Phe':'Phenylalanine','Tyr':'Tyrosine','Total_BCAA':'Total BCAAs','Leu':'Leucine','Val':'Valine'}
    m=d.pivot(index='field',columns='history_band',values='beta_SD').loc[list(names)]
    order=leaves_list(linkage(m,method='average',optimal_ordering=True));m=m.iloc[order]; mat=m.to_numpy().T[::-1]
    vmax=np.max(np.abs(mat));im=a.imshow(mat,cmap=DIV,vmin=-vmax,vmax=vmax,aspect='auto')
    for i,j in np.ndindex(mat.shape):a.text(j,i,f'{mat[i,j]:+.2f}',ha='center',va='center',fontsize=8.2,color='white' if abs(mat[i,j])>.72*vmax else INK)
    bounds=s['cutpoints'].query("clock=='REF_before'").sort_values('band')
    edges=[f'{d/365.25:.1f}' for d in bounds.max_day.dropna()]
    labels=[f'<{edges[0]} y',*[f'{lo}–<{hi} y' for lo,hi in zip(edges,edges[1:])],f'≥{edges[-1]} y'] if edges else ['All durations']
    a.set(xticks=range(len(m)),xticklabels=[names[k] for k in m.index],yticks=range(len(labels)),yticklabels=labels[::-1],ylabel='Time since prior record');plt.setp(a.get_xticklabels(),rotation=37,ha='right',rotation_mode='anchor');a.tick_params(length=0)
    cb=f.colorbar(im,ax=a,pad=.016,aspect=17);cb.set_label('Difference (SD)')
    return f
def main4(s):
    f=fig(8.65,7.85);outer=axes(f,3,2,height_ratios=[.64,1.08,1],wspace=.11,hspace=.12)
    a=f.add_subplot(outer[0,:]);title(a,'a','Identifying exposure twins at blood sampling')
    a.set_xlim(0,1);a.set_ylim(0,1);a.axis('off')
    a.text(.018,.88,'Index participant',weight='bold',fontsize=10)
    a.text(.018,.69,'Baseline profile',color=GREY,fontsize=8.5)
    a.scatter(.051,.43,s=117,marker='o',c=INK);a.plot([.051,.051],[.29,.19],c=INK,lw=3)
    for j,(height,c) in enumerate(zip([.24,.34,.18,.27],[TEAL,INDIGO,PINK,GOLD])):
        a.add_patch(Rectangle((.09+j*.016,.23),.011,height,color=c,lw=0))
    a.annotate('',xy=(.21,.42),xytext=(.173,.42),arrowprops=dict(arrowstyle='-|>',color=GREY,lw=1))
    a.text(.222,.88,'Reference participants',weight='bold',fontsize=10)
    a.text(.222,.69,'One per roster group',color=GREY,fontsize=8.5)
    for i in range(12):
        match=i in (1,4,6,10);x=.239+.029*(i%4);y=.46-.104*(i//4)
        a.scatter(x,y,s=46,marker='o' if match else 'x',color=TEAL if match else '#b1bdc1',lw=1.3)
    a.text(.365,.48,'Same sex, age ±5 y',fontsize=8.7)
    a.text(.365,.32,'Clinical + NMR within 1.5 SD',fontsize=8.7)
    a.text(.365,.16,'Lifestyle within 35 points',fontsize=8.7)
    a.annotate('',xy=(.63,.42),xytext=(.584,.42),arrowprops=dict(arrowstyle='-|>',color=GREY,lw=1))
    a.text(.644,.88,'Match count',weight='bold',fontsize=10,color=TEAL)
    a.text(.644,.67,'At baseline',color=GREY,fontsize=8.5)
    for j in range(4):a.scatter(.66+.021*j,.39,s=49,c=TEAL)
    a.text(.644,.15,'Count all matches',fontsize=8.6)
    a.plot([.804,.804],[.10,.93],ls=':',color='#9caeb2')
    a.text(.83,.88,'After follow-up',weight='bold',fontsize=10)
    a.text(.83,.48,'Compare observed',fontsize=8.7)
    a.text(.83,.32,'prediction error',fontsize=8.7)
    a.text(.83,.16,'across counts',fontsize=8.7)
    d=s['density_gradient'].query("layer=='met' and level>=0").sort_values('level');v=s['count_curve'];labs=d.count_range.str.replace(' ','',regex=False).tolist()
    a=f.add_subplot(outer[1,0]);title(a,'b','Error by number of baseline matches')
    x=np.log2(v.median_count+1)
    for field,c,label,mark in [('risk',PINK,'Observed CAD (%)','s'),('brier',TEAL,'Brier score × 100','o')]:
        a.plot(x,100*v[field],color=c,lw=1.6);a.scatter(x,100*v[field],s=12+48*np.sqrt(v.known/v.known.max()),c=c,marker=mark,edgecolor='white',lw=.6,label=label,zorder=3)
    a.set(xticks=np.log2(np.array([0,4,16,64,256,1024])+1),xticklabels=['0','4','16','64','256','1,024'],xlabel='Matched reference participants (log₂[count + 1])',ylabel='Censoring-weighted mean',ylim=(0,17.7));grid(a);a.legend(loc='upper right')
    a=f.add_subplot(outer[1,1]);title(a,'c','Error within outcome groups')
    for field,c,m,label in [('case_Brier',PINK,'s','Cases'),('Brier',TEAL,'o','All'),('noncase_Brier',BLUE,'^','Noncases')]:
        vals=100*(d[field].to_numpy()/d[field].iloc[0]-1)
        a.plot(range(4),vals,marker=m,color=c,lw=1.8,ms=5.5);a.text(3.14,vals[-1],f'{label}\n{vals[-1]:+.0f}%',color=c,va='center',fontsize=8.4,weight='bold')
    a.axhline(0,color=GREY,ls=':',lw=1);a.set(xlim=(-.12,4.28),ylim=(-81,23),xticks=range(4),xticklabels=['Q1','Q2','Q3','Q4'],xlabel='Baseline match count (Q1 to Q4)',ylabel='Change in Brier score from Q1 (%)');grid(a)
    a=f.add_subplot(outer[2,0]);title(a,'d','Mean error by predicted-risk decile')
    mat=s['risk_by_count'].query('level>=0').pivot(index='level',columns='risk_bin',values='brier').to_numpy()*100
    im=a.imshow(mat,cmap=SEQ,aspect='auto',vmin=0,vmax=np.max(mat))
    for i,j in np.ndindex(mat.shape):a.text(j,i,f'{mat[i,j]:.1f}',ha='center',va='center',fontsize=6.9,color='white' if mat[i,j]>.6*mat.max() else INK)
    a.set(xticks=range(10),xticklabels=range(1,11),yticks=range(4),yticklabels=labs,xlabel='Predicted-risk decile',ylabel='Match count');a.tick_params(length=0)
    a.set_xlabel('Predicted-risk decile (cells show Brier score × 100)')
    a=f.add_subplot(outer[2,1]);title(a,'e','Sources of the error difference')
    v=s['decomposition'].copy();adj=s['density_contrast'].query("layer=='met'").iloc[0]
    v.loc[len(v)]=['Fixed predicted-risk mix',adj.difference,adj.lower,adj.upper,np.nan];y=np.arange(len(v))[::-1]
    for j,r in enumerate(v.itertuples()):
        c=TEAL if j in (0,1) else PINK if j==2 else BLUE if j==3 else INK
        a.plot([0,100*r.estimate],[y[j]]*2,color=c,lw=3,alpha=.35)
        a.errorbar(100*r.estimate,y[j],xerr=[[100*(r.estimate-r.lower)],[100*(r.upper-r.estimate)]],fmt='D' if j in (0,4,5) else 'o',capsize=2.5,color=c,ms=5)
    a.axvline(0,ls=':',lw=1,color=GREY);a.set(ylim=(-.6,5.65),yticks=y,yticklabels=['Total','Event frequency','Error in cases','Error in noncases','Fixed event mix','Fixed risk deciles'],xlabel='Highest minus lowest band (Brier × 100)');grid(a,'x')
    return f
def supp1(s):
    f=fig(8.4,4.3);g=axes(f,1,2,wspace=.12);a=f.add_subplot(g[0]);title(a,'a','Source dates relative to admission')
    for (src,z),c in zip(s['lag_quantiles'].groupby('source',sort=False),COLOR):
        if src=='ICD-10':continue
        a.plot(z.gap,100*z.q,color=c,lw=1.6,label=src)
    a.set(xlim=(-25,3),ylim=(0,101),xlabel='Source date minus hospital date (years)',ylabel='Cumulative proportion dated (%)');a.axvline(0,color=GREY,ls=':');grid(a);a.legend(loc='upper left',ncol=2)
    a=f.add_subplot(g[1]);title(a,'b','Sources supporting earlier CAD')
    w=['First year','Years 2–10','After ten years'];y=np.arange(3)
    d=s['corroboration'];total=d.groupby('window').N.sum().loc[w].to_numpy();left=np.zeros(3)
    for sr,gp,c,label in [(1,0,TEAL,'Self-report only'),(1,1,INDIGO,'Both'),(0,1,PINK,'GP/procedure only'),(0,0,'#b7c2c3','Neither')]:
        z=d[(d.self_report==sr)&(d.gp_procedure==gp)].set_index('window').loc[w];pct=100*z.N.to_numpy()/total
        a.barh(y,pct,left=left,height=.53,color=c,label=label);left+=pct
    for j,n in enumerate(total):a.text(101,j,f'{n:,}',va='center',fontsize=8)
    a.set(xlim=(0,118),ylim=(2.98,-.65),yticks=y,yticklabels=w,xlabel='Patients with strictly prior REF (%)');a.legend(loc='lower left',ncol=2,fontsize=7.7,columnspacing=.8);return f
def supp2(s):
    f=fig(8.45,4.3);g=axes(f,1,2,wspace=.12)
    a=f.add_subplot(g[0]);title(a,'a','Yield of first-year record review')
    z=s['review_curve']
    n=int(z.total_N.iloc[0]); prior=int(z.total_positive.iloc[0])
    selected=s['threshold_cells'].query("treatment=='All' and flag==1").iloc[0]
    found=int(selected.positive); flagged=int(selected.N); yield_pct=found/prior*100
    a.plot(z.N,100*z.positive/z.total_positive,color=TEAL,lw=2.4,label='Ranked by NMR screen')
    a.plot([0,n],[0,100],color=GREY,ls='--',label='Random selection')
    a.scatter([flagged],[yield_pct],color=PINK,s=48,zorder=4)
    a.annotate(f'Frozen cutoff\n{found} of {prior} histories',(flagged,yield_pct),xytext=(150,25),arrowprops=dict(arrowstyle='-',color=PINK),fontsize=8)
    a.set(xlabel=f'Records reviewed (of {n})',ylabel='Prior histories recovered (%)',xlim=(0,n),ylim=(0,104));a.legend(loc='lower right');grid(a)
    a=f.add_subplot(g[1]);title(a,'b','History discrimination by subgroup')
    g0=s['history_contrasts'];d=g0.query("panel=='All analytes' and comparison=='REF prior'").copy()
    d=d.rename(columns={'estimate':'auc'}); y=np.arange(len(d))[::-1];dotci(a,d,y,INDIGO)
    a.set(yticks=y,yticklabels=['All','No lipid therapy','Lipid therapy','Prior lipid Rx','Days 1–90','Days 91–365'],xlabel='NMR screen AUC (95% CI)',xlim=(.38,.94));a.axvline(.5,color=GREY,ls=':');grid(a,'x');return f
def supp3(s):
    f=fig(8.55,5.55);g=axes(f,1,2,width_ratios=[1.05,1],wspace=.09)
    a=f.add_subplot(g[0]);title(a,'a','First-year NMR differences')
    d=s['volcano']
    for lab,c in [('Other','#b5c4c7'),('Lower',TEAL),('Higher',PINK)]:
        z=d[d.direction==lab];a.scatter(z.mean_z_vs_no_prior,z.minus_log10_q,s=16,alpha=.78,color=c,label=f'{lab} ({len(z)})')
    a.axvline(0,color=GREY,lw=.8);a.axhline(-np.log10(.05),color=GREY,ls=':');a.set(xlabel='Prior CAD minus comparator (SD)',ylabel='−log₁₀(FDR q)');grid(a);a.legend(loc='upper right')
    a=f.add_subplot(g[1]);title(a,'b','Profiles across record definitions')
    d=s['cluster_effects'];m=d[['REF_prior','GP_prior','SRD_prior']].to_numpy();im=a.imshow(m,aspect='auto',cmap=DIV,vmin=-.8,vmax=.8)
    a.set(xticks=range(3),xticklabels=['REF','GP','Self-report'],yticks=range(len(d)),yticklabels=d.display,xlabel='Source of prior CAD');a.tick_params(length=0,labelsize=7.3)
    cb=f.colorbar(im,ax=a,shrink=.96,pad=.025,aspect=32);cb.set_label('Standardized difference',fontsize=8);return f
def supp4(s):
    f=fig(8.5,4.4);g=axes(f,1,2,wspace=.12)
    a=f.add_subplot(g[0]);title(a,'a','Admission interval and NMR AUC')
    z=s['Remote history AUC'];w=z.contrast.drop_duplicates().tolist()[:4]
    for tr,c,dy,label in [(False,TEAL,-.08,'All pairs'),(True,INDIGO,.08,'Same treatment')]:
        v=z[z.lipid_treatment_stratified.eq(tr)].set_index('contrast').loc[w]; y=np.arange(4)+dy
        a.errorbar(y,v.auc,yerr=np.vstack((v.auc-v.lower,v.upper-v.auc)),fmt='o-',color=c,capsize=2.5,label=label)
    a.set(xticks=np.arange(4),xticklabels=['≤1','>1–<5','5–<10','≥10'],xlabel='Time to hospital CAD (years)',ylabel='AUC for history ≥5 years before sampling',ylim=(.4,.95));a.axhline(.5,color=GREY,ls=':');a.legend();grid(a)
    a=f.add_subplot(g[1]);title(a,'b','Remote history by record source')
    z=s['Source checks'];d=z[z.contrast=='Both ≥5 y'].copy();y=np.arange(len(d))[::-1]
    for j,r in enumerate(d.itertuples()):
        a.plot([r.within_treatment_AUC,r.auc],[y[j]]*2,color='#c4cacf',lw=3)
        for x,lo,hi,c,dy in [(r.auc,r.lower,r.upper,TEAL,.08),(r.within_treatment_AUC,r.within_lower,r.within_upper,INDIGO,-.08)]:
            a.errorbar(x,y[j]+dy,xerr=[[x-lo],[hi-x]],fmt='o',color=c,capsize=3)
    a.set(yticks=y,yticklabels=[f'{r.record_source}\n(n = {r.positive})' for r in d.itertuples()],xlim=(.45,.95),ylim=(-.55,1.55),xlabel='History discrimination (AUC)');a.axvline(.5,color=GREY,ls=':');grid(a,'x');return f
def supp5(s):
    f=fig(8.55,4.7);g=axes(f,1,2,wspace=.1,width_ratios=[.95,1.05])
    allp=s['six_panels'];order=['CAD','MI','AF','HF','PAD','Ischemic stroke'];cols=['met_common','bbc_common','met_bbc'];a=f.add_subplot(g[0]);title(a,'a','Common-assay discrimination')
    mat=allp.pivot(index='endpoint',columns='panel',values='auc').loc[order,cols].to_numpy()
    a.imshow(mat,aspect='auto',cmap=SEQ,vmin=.55,vmax=.9)
    for i,j in np.ndindex(mat.shape):a.text(j,i,f'{mat[i,j]:.2f}',ha='center',va='center',weight='bold',color='white' if mat[i,j]>.75 else INK)
    a.set(xticks=range(3),xticklabels=['NMR','Routine','Combined'],yticks=range(6),yticklabels=order);a.tick_params(length=0)
    a=f.add_subplot(g[1]);title(a,'b','Precision of combined-panel AUC')
    d=allp[allp.panel=='met_bbc'].set_index('endpoint').loc[order];y=np.arange(6)[::-1];dotci(a,d,y,TEAL)
    a.set(xlim=(.48,.91),yticks=y,yticklabels=[f'{n:,} / {m:,}' for n,m in zip(d.positive,d.comparison)],ylabel='Prior / comparison patients',xlabel='Combined-panel AUC (95% CI)');a.axvline(.5,color=GREY,ls=':');grid(a,'x');return f
def supp6(s):
    f=fig(8.5,4.3);g=axes(f,1,2,wspace=.09);v=s['twin_coverage'];x=np.arange(len(v))
    a=f.add_subplot(g[0]);title(a,'a','Coverage by minimum match count')
    for k,c,label in [('coverage',TEAL,'All participants'),('case_coverage',PINK,'Observed cases')]:a.plot(x,v[k]*100,'o-',color=c,label=label)
    a.fill_between(x,v.case_coverage*100,v.coverage*100,color='#d9e3e4',alpha=.6);a.set(xticks=x,xticklabels=v.min_twins.astype(int),xlabel='Minimum number of matches',ylabel='Eligible population retained (%)',ylim=(0,70));grid(a);a.legend()
    a=f.add_subplot(g[1]);title(a,'b','Prediction error at equal thresholds')
    for k,c,m,style,label in [('molecular_Brier',TEAL,'o','-','Molecular model'),('twin_Brier',PINK,'s','--','Local donor risk'),('blend_Brier',INDIGO,'+','none','Blended risk')]:
        a.plot(x,100*v[k],marker=m,ls=style,color=c,label=label,ms=5.8)
    a.set(xticks=x,xticklabels=v.min_twins.astype(int),xlabel='Minimum number of matches',ylabel='Censoring-weighted Brier score × 100');grid(a);a.legend();return f
def supp7(s):
    f=fig(8.6,4.65);g=axes(f,1,2,wspace=.12)
    a=f.add_subplot(g[0]);title(a,'a','Protein weights after exclusions')
    m=s['lasso_coefficients'].pivot(index='feature',columns='arm',values='coefficient')
    # Only protein predictors (exclude eight unpenalized clinical variables and intercept).
    omit={'(Intercept)','age','sex','bmi','sbp','dbp','bb_TC','bb_HDL','bb_HBA1C'}
    m=m.loc[~m.index.isin(omit)]
    x=m['ICD only'];y=m['REF + metabolic screen']
    if m.empty:raise ValueError('No protein coefficients in the paired LASSO fits')
    for mask,c,label in [(x.ne(0)&y.ne(0),TEAL,'Retained'),(x.ne(0)&y.eq(0),GREY,'Dropped'),(x.eq(0)&y.ne(0),PINK,'Added')]:
        a.scatter(x[mask],y[mask],c=c,s=17,alpha=.7,label=f'{label} ({mask.sum()})')
    lo=min(x.min(),y.min())-.02;hi=max(x.max(),y.max())+.025;a.plot([lo,hi],[lo,hi],ls=':',color=GREY)
    for key,offset in [('PCSK9',(12,-15)),('GDF15',(-32,15))]:
        match=m.index[m.index.str.upper().str.replace('PROT_','').eq(key)] if hasattr(m.index.str.upper(),'eq') else [i for i in m.index if i.upper().removeprefix('PROT_')==key]
        if len(match):a.annotate(key,(x[match[0]],y[match[0]]),xytext=offset,textcoords='offset points',fontsize=8,arrowprops={'arrowstyle':'-','color':GREY})
    a.set(xlabel='Hospital-only training coefficient',ylabel='Screened training coefficient');grid(a);a.legend(loc='upper left')
    a=f.add_subplot(g[1]);title(a,'b','Calibration on fixed test populations')
    order=['ICD only','REF screen','REF + metabolic screen','REF + random screen']
    for group,c,dy in [('REF baseline eligible',TEAL,-.08),('All ICD eligible',INDIGO,.08)]:
        d=s['lasso_performance'];d=d[(d.metric=='Calibration bias')&(d.test_set==group)].set_index('arm').loc[order];y=np.arange(4)[::-1]+dy
        a.errorbar(d.estimate*100,y,xerr=100*np.vstack([d.estimate-d.lower,d.upper-d.estimate]),fmt='o',capsize=2.8,color=c,label=group)
    a.axvline(0,ls=':',color=GREY);a.set(yticks=np.arange(4)[::-1],yticklabels=['Hospital only','REF','REF + NMR','REF + random'],xlabel='Predicted minus observed risk (pp)',ylim=(-.65,3.95));a.legend(loc='upper left',ncol=2,fontsize=7.3,columnspacing=.7);grid(a,'x');return f
def supp8(s):
    f=fig(8.5,4.45);g=axes(f,1,2,wspace=.09)
    for j,k in enumerate(['First year','First ten years']):
        a=f.add_subplot(g[j]);title(a,'ab'[j],['First-year hospital cases','Hospital CAD within ten years'][j])
        for panel,c,ls in [('Combined',INK,'-'),('NMR',PINK,'--'),('Routine blood',TEAL,':')]:
            v=s['window_roc'].query('window==@k and panel==@panel');z=s['window_auc'].query('window==@k and panel==@panel').iloc[0]
            a.plot(v.fpr,v.tpr,color=c,ls=ls,lw=1.5,label=f'{panel}   {z.auc:.2f}')
        rocaxis(a);a.legend(loc='lower right',title=f'{z.prior:,} prior / {z.comparison:,} comparators',title_fontsize=8)
    return f
def render(book,out):
    out.mkdir(parents=True,exist_ok=True)
    with pd.ExcelFile(book) as wb:
        missing={'history_paths','first_year_effects'}.difference(wb.sheet_names)
        if missing:
            raise ValueError('Use the revised CAD_figure_data.xlsx or rebuild it with ./yy.paper.sh cad from existing study outputs. Missing sheets: '+', '.join(sorted(missing)))
        s={n:wb.parse(n) for n in wb.sheet_names}
    for name,fn in [(f'Figure{i}',p) for i,p in enumerate([main1,main2,main3,main4],1)]+[(f'FigureS{i}',p) for i,p in enumerate([supp1,supp2,supp3,supp4,supp5,supp6,supp7,supp8],1)]:
        save(fn(s),out,name)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();render(a.source,a.output)
