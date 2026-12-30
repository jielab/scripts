"""Descriptive crosswalk. Optional archived pQTL data never enter individual-level fits."""
import pandas as pd
import numpy as np
from pathlib import Path
from pqtl_report import plt,blue,deep,orange,teal,muted

def crosswalk(edges,mem,qdir):
    if edges.empty or mem.empty:return pd.DataFrame()
    s=edges.loc[edges.platform.eq('prot')].copy()
    if s.empty:return s
    data=mem[mem.platform.eq('prot')&mem.panel.eq('YS')][['Y','feature','module','loading']]
    s=s.merge(data,how='left',on=['Y','feature'],validate='many_to_one')
    s['protein']=s.feature.str.replace('^prot[.]','',regex=True).str.upper()
    s['mean_r']=(s.r1+s.r2)*.5
    qfile=qdir/'R2.tsv.gz'
    if qfile.is_file():
        q=pd.read_csv(qfile,sep='\t')
        q=q[q.source.eq('COJO')][['protein','R2','n']].rename(columns={'R2':'cojo_R2','n':'cojo_n'})
        s=s.merge(q,how='left',on='protein',validate='many_to_one')
    f=qdir/'PGS_protein.tsv.gz'
    if f.is_file():
        q=pd.read_csv(f,sep='\t')
        q=q.rename(columns={'trait':'Y','beta':'disease_pgs_beta','partial_R2':'disease_pgs_partial_R2',
          'q_all':'disease_pgs_q','n':'association_n'})
        s=s.merge(q[['Y','protein','association_n','disease_pgs_beta','disease_pgs_partial_R2','disease_pgs_q']],
                   on=['Y','protein'],how='left',validate='many_to_one')
    return s

def plot(s,y):
    target=['CXCL17','LAMP3','WFDC2']
    v=s[s.Y.eq(y)&s.pillar.eq('smoke')&s.protein.isin(target)].set_index('protein')
    if len(v)<2 or 'cojo_R2' not in s or 'disease_pgs_partial_R2' not in s:return
    v=v.sort_values('mean_r')
    fig,axes=plt.subplots(1,3,figsize=(11.2,3.85))
    fig.subplots_adjust(top=.70,bottom=.26,left=.094,right=.95,wspace=.35)
    a,b,c=axes;idx=np.arange(len(v))
    a.hlines(idx,v.r1,v.r2,color=muted,lw=3)
    a.scatter(v.r1,idx,color=teal,s=30,label='Split A')
    a.scatter(v.r2,idx,color=orange,s=28,label='Split B')
    a.legend(loc='lower center',bbox_to_anchor=(.5,-.49),frameon=False,ncol=2,fontsize=8)
    a.set_yticks(idx,v.index);a.set_xlabel('Partial correlation')
    for ax,key,cl,label in [(b,'cojo_R2',blue,'Measured variance (%)'),(c,'disease_pgs_partial_R2',teal,'Partial variance (%)')]:
        val=v[key]*100
        ax.barh(idx,val,color=cl,height=.45)
        ax.set_yticks(idx,[])
        ax.set_xlim(0,max(.00001,1.4*val.max()) if val.notna().any() else 1)
        for j,z in enumerate(val):
            ax.annotate(f'{z:.3f}%' if np.isfinite(z) else 'Unavailable',(z if np.isfinite(z) else 0,j),xytext=(4,0),textcoords='offset points',va='center',fontsize=8.2)
        ax.set_xlabel(label)
    for ax,title in zip(axes,['a    Smoking deficit','b    Own protein PGS','c    Disease PGS']):
        ax.set_title(title,loc='left',weight='bold',fontsize=10,pad=12)
        ax.set_ylim(-.6,len(v)-.4)
    fig.text(.028,.91,'Three smoking-related proteins    /    '+y,weight='bold',fontsize=15)
    fig.text(.028,.838,'LE8 discovery halves and YGB genetic associations. The axes and adjustment sets differ.',fontsize=9)
    fig.text(.028,.036,'Selected candidates. Panels b and c use separate aggregate analyses. Same-cohort discovery overlap is possible. Associations do not establish mediation.',fontsize=8)
    return fig

