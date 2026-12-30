"""Aggregate-only exports for YGB. XLSX cells contain the numbers behind each panel."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from openpyxl import Workbook
from openpyxl.cell import WriteOnlyCell
from openpyxl.styles import Font,PatternFill
from openpyxl.utils import get_column_letter

blue='#31679B';orange='#C35625';deep='#14384F';muted='#B6C7D2';teal='#087E73'
def workbook(path,tables):
    w=Workbook(write_only=True)
    for k,v in tables.items():
        s=w.create_sheet(k[:31]);s.freeze_panes='B2'
        if not len(v.columns):v=pd.DataFrame({'Availability':['No estimates available. See analysis record and input QC.']})
        if len(v)>1048575:raise ValueError('Excel row limit '+k)
        s.auto_filter.ref=f'A1:{get_column_letter(len(v.columns))}{len(v)+1}'
        head=[]
        for i,name in enumerate(v.columns,1):
            s.column_dimensions[get_column_letter(i)].width=min(100 if len(v.columns)==1 else 49,
                max(15,len(str(name))+3,3+max([len(str(a)) for a in v[name].head(100)] or [0])))
            c=WriteOnlyCell(s,value=str(name));c.font=Font(bold=True,color='FFFFFF')
            c.fill=PatternFill('solid',fgColor='184862');head.append(c)
        s.append(head)
        for row in v.itertuples(index=False,name=None):
            s.append([None if pd.isna(x) or (isinstance(x,float) and not np.isfinite(x)) else
                     "'"+x if isinstance(x,str) and x.startswith(('=','+','-','@')) else x for x in row])
    w.save(path)

def or_row(r,key):
    b,s=r['beta_'+key],r['se_'+key]
    return dict(endpoint=r['endpoint'],protein=r['protein'],model=key,N=r['n'],cases=r['cases'],
                beta=b,se=s,OR=np.exp(b),lo=np.exp(b-1.96*s),hi=np.exp(b+1.96*s),p=r['p_'+key])

def empty(a,label='No estimable pairs'):
    a.set_axis_off();a.text(.5,.5,label+'\nSee workbook for coverage',ha='center',va='center',transform=a.transAxes,color=deep)
def scatter(a,t,b=False):
    if t.empty:return empty(a,'No pairs passing both input and FDR criteria')
    x,y=('abs_z_diff','abs_z_pPGS') if b else ('z_raw','z_adjusted')
    t=t.dropna(subset=[x,y]).sort_values('p_diff',ascending=False)
    if t.empty:return empty(a)
    a.scatter(t[x],t[y],s=13,alpha=.76,c=np.where(t.p_diff<.05,blue,muted),lw=0,rasterized=len(t)>5000)
    if not b:
        m,M=t[[x,y]].min().min(),t[[x,y]].max().max()
        a.plot([m,M],[m,M],ls='--',lw=.8,color=deep)
        if len(t)>2 and t[x].std()>1e-9:
            u=np.linspace(t[x].min(),t[x].max())
            a.plot(u,np.polyval(np.polyfit(t[x],t[y],1),u),lw=1,color=teal)
    placed=[]
    a.margins(y=.12)
    for i,r in enumerate(t[t.p_diff<.05].nsmallest(8,'p_diff').to_dict('records')):
        if len(placed)>=3:break
        point=a.transLimits.transform((r[x],r[y]))
        if any(abs(point[1]-t0[1])<.12 and abs(point[0]-t0[0])<.4 for t0 in placed):continue
        placed.append(point)
        a.annotate(str(r['protein'])+' · '+str(r['endpoint'])[:20],(r[x],r[y]),fontsize=7,
            ha='right' if r[x]>t[x].median() else 'left',xytext=(0,6 if i%2==0 else -10),textcoords='offset points')
    a.set_xlabel('|z| for coefficient difference' if b else 'Unadjusted protein, z')
    a.set_ylabel('Protein PGS, |z|' if b else 'Genetically adjusted protein, z')
    a.legend(handles=[Line2D([],[],marker='o',ls='',color=blue,label='Difference P < 0.05')],frameon=False)
def forest(a,v):
    if v.empty:return empty(a,'Required example unavailable')
    a.axvline(1,ls='--',lw=.8,color=muted)
    pos=np.arange(len(v))[::-1]
    labels=[]
    for j,r in zip(pos,v.itertuples()):
        color={'raw':blue,'adjusted':orange,'pPGS':deep,'ADfiltered':teal}.get(r.model,deep)
        a.hlines(j,r.lo,r.hi,color=color,lw=1.8);a.scatter(r.OR,j,color=color,s=34)
        labels.append(f'{r.endpoint} · {r.model}')
    a.set_yticks(pos,labels);a.set_ylim(-.6,len(v)-.4);a.set_xlabel('Odds ratio (95% CI)')
def plot(n,t,out,status):
    plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,
                         'axes.edgecolor':'#9DAEB9','text.color':deep,'axes.labelcolor':deep,'svg.fonttype':'none'})
    fig,ax=plt.subplots(1,3 if n==4 else 2,figsize=(15 if n==4 else 11,6.5 if n==5 else 4.7),layout='constrained')
    if n in (2,6):
        for i,a in enumerate(ax):
            if t['All_pairs'].empty:empty(a,'FinnGen results unavailable' if n==6 else 'Primary pPGS results unavailable')
            else:scatter(a,t['Plotted'],i==1)
    if n==3:
        for a,y in zip(ax,['ckd','ad']):
            v=t['Examples'];forest(a,v[v.endpoint==y] if len(v) else v)
    if n==4:
        scatter(ax[0],t['Plotted']);forest(ax[1],t['CCL15']);forest(ax[2],t['Triangle'])
    if n==5:
        v=t['Performance']
        if 'auc_raw' in v and v[['auc_raw','auc_adjusted']].notna().any().any():
            v=v.loc[v[['auc_raw','auc_adjusted']].max(axis=1).sort_values().index]
            a,b=ax;y=np.arange(len(v))
            for arm,d,c in [('raw',-.13,blue),('adjusted',.13,orange)]:
                a.hlines(y+d,v['lo_'+arm],v['hi_'+arm],color=c)
                a.scatter(v['auc_'+arm],y+d,color=c,s=22,label=arm)
            a.set_yticks(y,[r.endpoint+(' *' if r.p_one_sided<.05 else '') for r in v.itertuples()])
            a.legend(frameon=False,ncol=2,loc='upper center',bbox_to_anchor=(.5,-.105),fontsize=8);a.set_xlabel('Test AUC (95% CI)     * one-sided P < 0.05')
            start=np.zeros(len(y))
            for k,c in zip(['raw_only','shared','adjusted_only'],[blue,deep,orange]):
                b.barh(y,v[k],left=start,color=c,height=.62,label=k.replace('_',' '));start+=v[k].fillna(0)
            b.set_yticks(y,[]);b.set_xlabel('Selected proteins');b.legend(frameon=False,ncol=3,loc='upper center',bbox_to_anchor=(.5,-.105),fontsize=8)
        else:
            for a in ax:empty(a,'No stable multi-protein model')
    titles={2:['Protein–disease associations','Effect changes and protein PGS'],3:['CKD and CCL15','Alzheimer disease and MAN2B2'],
            4:['Exposome scan','CCL15 and exposures','Smoking, CCL15 and CKD'],5:['Multi-protein discrimination','Feature overlap'],
            6:['FinnGen-weighted panel','Effect changes and protein PGS']}
    if n==2 and len(t['Plotted']):
        v=t['Plotted']
        titles[2]=[f"{(abs(v.z_adjusted)>abs(v.z_raw)).sum()}/{len(v)} stronger after adjustment",
                   f"Median theoretical N saved {(1-v.R_raw_over_adjusted_sq).median():.1%}"]
    if n==4 and t['CCL15'].empty and len(t['Plotted']):
        v=t['Plotted'].copy()
        v['gain']=abs(v.z_adjusted)>abs(v.z_raw)
        v['delta']=abs(v.z_adjusted)-abs(v.z_raw)
        for a in ax[1:]:a.clear();a.set_axis_on()
        m=v.groupby('endpoint').gain.agg(['size','sum']).nlargest(10,'size').iloc[::-1]
        ax[1].barh(m.index,m['size'],color=muted,label='All significant')
        ax[1].barh(m.index,m['sum'],color=teal,label='Stronger')
        ax[1].set_xlabel('Number of protein associations')
        ax[1].legend(loc='upper center',bbox_to_anchor=(.5,-.13),frameon=False,ncol=2)
        m=v.nlargest(9,'delta').iloc[::-1]
        ax[2].barh(m.protein+' / '+m.endpoint,m.delta,color=blue)
        ax[2].set_xlabel('Change in absolute z')
        titles[4]=['Exposure scan','Most associated exposures','Largest observed gains']
    for j,(a,k) in enumerate(zip(ax,titles[n])):a.set_title(chr(97+j)+'   '+k,loc='left',fontweight='bold',fontsize=11,pad=14)
    fig.suptitle(f'YGB     /     Fig. {n}     /     '+status.replace('_',' '),x=.01,ha='left',fontsize=10,color=teal)
    for ext in ['pdf','svg','png']:fig.savefig(out/f'Fig{n}.{ext}',dpi=210)
    plt.close(fig)
