"""Published benchmarks, score QC and REFRESHABLE displays. No participant export."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from pqtl_report import plt,teal,blue,deep,orange,muted,workbook,forest,or_row,empty

REF=Path(__file__).resolve().parents[1]/'ref/NG2026_ST1.tsv'

def coverage(o,inv):
    if inv.empty:return inv
    rows=[]
    qcd=o.score_qc
    for r in inv.itertuples():
        k=r.protein
        src=o.cojo_root/k/'gwas'/f'{k}.jma.cojo'
        a=dict(protein=k)
        if src.is_file():
            with src.open() as z:
                h=next(z,'').split()
                a['joint_schema']={'refA','bJ'}.issubset(h)
                records=[line.split() for line in z if line.strip()]
                a['joint_rows']=len(records)
                if records and a['joint_schema']:
                    try:
                        j=h.index('bJ')
                        bj=np.array([float(v[j]) for v in records])
                        a['bJ_max_abs']=np.max(np.abs(bj))
                        a['bJ_invalid']=int((~np.isfinite(bj)).sum())
                        if 'b' in h:
                            beta=np.array([float(v[h.index('b')]) for v in records])
                            a['joint_marginal_flips']=int((bj*beta<0).sum())
                        if 'freq' in h:
                            freq=np.array([float(v[h.index('freq')]) for v in records])
                            if np.isfinite(freq).all() and np.all((freq>=0)&(freq<=1)):
                                power=2*freq*(1-freq)*bj*bj
                                if power.sum()>0:
                                    a['top_variance_share_ignoring_LD']=power.max()/power.sum()
                                    a['sum_variance_ignoring_LD']=power.sum()
                                    if 'SNP' in h:a['leading_by_variance']=records[np.argmax(power)][h.index('SNP')]
                    except (IndexError,ValueError):
                        a['weight_parse_error']=True
                if pd.notna(getattr(r,"file",np.nan)):
                    target=o.cojo_root/k/'pgs/cojo'/r.file
                    if target.is_file():a['weight_newer_than_score']=src.stat().st_mtime_ns>target.stat().st_mtime_ns
        f=qcd/k/'qc'/f'{k}.cojo.match.tsv'
        if f.is_file():
            j=pd.read_csv(f,sep='\t')
            for col in ['INPUT','MATCHED','UNMATCHED','CONFLICT']:
                if col in j:a[col]=j[col].sum()
            if 'MATCHED' in a and a.get('INPUT',0):a['match_rate']=a['MATCHED']/a['INPUT']
        if a.get('joint_rows',0) and pd.notna(getattr(r,'median_allele_ct',np.nan)):
            a['autosomal_count_proxy']=r.median_allele_ct/(2*a['joint_rows'])
        rows.append(a)
    return inv.merge(pd.DataFrame(rows),on='protein',validate='one_to_one')

def same_ids(scores,x,disjoint):
    """Compare sources on mutually observed individuals, retain ALL platform models."""
    from pqtl_r2 import estimates
    if 'COJO' not in scores:return pd.DataFrame()
    a=scores['COJO']
    rows=[]
    for key,b in scores.items():
        if key not in ('OmicsPred','OOF','FinnGen'):continue
        for col in b:
            k=col.split('@')[0].upper()
            if k not in x or k not in a:continue
            z=pd.concat([a[k],b[col],x[k]],axis=1).dropna()
            if z.empty:continue
            for tag,t in [('shared',z)]+([('user_disjoint',z.loc[z.index.isin(x.index[disjoint])])] if disjoint is not None else []):
                u,v,y=t.to_numpy(float).T
                rows.append(dict(protein=k,source=key,model=col,sample=tag,n=len(t),
                    cojo_R2=estimates(u,y)['R2'],external_R2=estimates(v,y)['R2'],
                    score_r=estimates(u,v)['r']))
    return pd.DataFrame(rows)

def examples(x):
    if x.empty:return pd.DataFrame()
    v=x[x.selected & x.status.eq('ok') & (x.z_adjusted.abs()>x.z_raw.abs())].copy()
    v['gain']=v.z_adjusted.abs()-v.z_raw.abs()
    opposite=(v.z_raw*v.z_pPGS<0)&(v.p_pPGS<.05)
    cases=[('A','Gain, weak score signal',v[(v.p_pPGS>=.05)&(v.p_diff<.05)].sort_values(['p_diff','protein'])),
           ('B','Opposing score signal',v[opposite&(v.q_raw>=.05)&(v.q_adjusted<.05)].sort_values(['p_pPGS','protein'])),
           ('C','Cardiovascular example',v[v.endpoint.isin(['cvd_cad','cvd_afib','stroke_i'])].sort_values(['p_paired','protein']))]
    rows=[];seen=set()
    for code,title,c in cases:
        for r in c.to_dict('records'):
            k=(r['protein'],r['endpoint'])
            if k in seen:continue
            seen.add(k)
            for model in ['raw','adjusted','pPGS']:
                rows.append(dict(example=code,title=title,**or_row(r,model),z=r['z_'+model],q=r['q_'+model],
                    p_diff=r['p_diff'],q_diff=r['q_diff'],p_paired=r['p_paired'],q_paired=r['q_paired']))
            break
    return pd.DataFrame(rows)

def save(fig,out,key):
    for ext in ['png','svg','pdf']:fig.savefig(out/(key+'.'+ext),dpi=205,bbox_inches='tight')
    plt.close(fig)

def theme():
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,
      'axes.edgecolor':muted,'text.color':deep,'axes.labelcolor':deep,'pdf.fonttype':42,'svg.fonttype':'none',
      'xtick.color':deep,'ytick.color':deep,'axes.titlecolor':deep})

def make(out,q,x,main,status,anchors=None):
    theme()
    ref=pd.read_csv(REF,sep='\t').rename(columns={'R2':'NG_R2','platform':'NG_platform'})
    a=q.loc[q.source.eq(main)].sort_values('R2',ascending=False).drop_duplicates('protein') if len(q) else pd.DataFrame(columns=['protein','reason','R2','n'])
    hit=a[a.reason.eq('selected')]
    m=ref.merge(a[['protein','R2','n','reason']],how='left',on='protein')
    m['gap']=m.R2-m.NG_R2
    z=x.loc[x.selected & x.status.eq('ok')].copy() if len(x) else pd.DataFrame()
    if not len(hit) or not len(z):
        fig,ax=plt.subplots(figsize=(8,3));empty(ax,'No qualifying primary panel or FDR pairs')
        save(fig,out,'Replication')
        return {'NG94':m}
    z['gain']=z.z_adjusted.abs()>z.z_raw.abs()
    z['n_saved']=1-z.R_raw_over_adjusted_sq
    r=z.n_saved.median()
    f=z.gain.mean()
    def block(v,k):
        return dict(group=k,n=len(v),larger=int(v.gain.sum()),fraction=v.gain.mean(),
             median_saved=v.n_saved.median(),finite_ratios=int(v.n_saved.notna().sum()),
             p_diff_lt05=int((v.p_diff<.05).sum()),q_diff_lt05=int((v.q_diff<.05).sum()))
    summary=pd.DataFrame([block(z,'all')]+[block(v,k) for k,v in z.groupby('endpoint')])
    fig,ax=plt.subplots(1,3,figsize=(12.3,4.75))
    fig.subplots_adjust(left=.065,right=.974,top=.72,bottom=.2,wspace=.37)
    fig.text(.035,.935,'Protein genetic adjustment',weight='bold',fontsize=17)
    fig.text(.035,.883,f'YGB  /  {main}    •    {len(hit)} proteins    •    {len(z):,} significant protein–disease associations    •    {status.replace("_"," ")}',fontsize=9.3,color=teal)
    h=ax[0];refv=ref.NG_R2.sort_values(ascending=False).to_numpy()
    for v,c,l in [(refv,muted,'NG 2026'),(hit.R2.to_numpy(),teal,'YGB')]:
        h.plot(np.linspace(0,100,len(v)),100*v,color=c,lw=2,marker='.',ms=3,label=l)
    h.set(xlim=(-2,102),ylim=(0,100),xlabel='Percentile among retained proteins',ylabel='Variance explained (%)')
    h.legend(frameon=False)
    h.axhline(20,ls=':',lw=1,color=deep)
    titles=['a    Selected protein R²','b    Larger absolute z','c    Median N saved']
    numbers=[f'{hit.R2.min():.1%} – {hit.R2.max():.1%}',f'{f:.1%}   ({z.gain.sum()}/{len(z)})',f'{r:.1%}']
    v=summary.iloc[1:].sort_values('fraction')
    h=ax[1];h.barh(np.arange(len(v)),100*v.fraction,color=[teal if k in ['cvd_cad','cvd_afib','stroke_i'] else blue for k in v.group],height=.65)
    h.set_yticks(np.arange(len(v)),v.group,fontsize=7.8);h.set_xlim(0,102);h.axvline(88,color=orange,ls='--',lw=1.5)
    h.set_xlabel('Stronger after adjustment (%)')
    h=ax[2]; values=100*z.n_saved.dropna().to_numpy()
    if len(values):
        h.hist(np.clip(values,-100,100),bins=np.arange(-100,101,10),color=blue,edgecolor='white')
        h.axvline(30,color=orange,lw=1.5,ls='--')
        h.axvline(100*r,color=teal,lw=2)
    h.set(xlabel='Theoretical reduction (%)',ylabel='Protein–disease pairs')
    for i,h in enumerate(ax):
        h.text(0,1.16,titles[i],transform=h.transAxes,weight='bold',fontsize=10)
        h.text(0,1.035,numbers[i],transform=h.transAxes,color=teal,fontsize=14,weight='bold')
    fig.text(.034,.079,'NG 2026 benchmarks    •    94 proteins, 20–81% R²    /    88% stronger    /    30% median theoretical reduction in sample size',color=orange,weight='bold')
    fig.text(.034,.035,'Different panels and endpoints. FDR < 0.05 in either model. N saved = 1 − (z raw / z adjusted)². Values below −100% share the first bin. '+('Discovery overlap possible.' if main=='COJO' else ''),fontsize=8)
    save(fig,out,'Replication')
    a1=m.dropna(subset=['R2'])
    if len(a1):
        fig,h=plt.subplots(figsize=(5.8,5.4),layout='constrained')
        h.plot([0,1],[0,1],ls=':',color=deep)
        for k,c in [('olink',blue),('somalogic',teal)]:
            t=a1[a1.NG_platform.eq(k)]
            if len(t):h.scatter(t.NG_R2,t.R2,label=k,s=24,color=c)
        h.axhline(.20,color=orange,ls='--',lw=1)
        for k in ['LILRB5','KLK12','CCL15','MAN2B2','SIRPA']:
            t=a1[a1.protein.eq(k)]
            if len(t):h.annotate(k,(t.NG_R2.iloc[0],t.R2.iloc[0]),xytext=(3,4),textcoords='offset points',fontsize=8)
        h.set(xlim=(0,1),ylim=(0,1),xlabel='Published OmicsPred R²',ylabel=f'YGB {main} R²')
        h.set_title(f'NG panel   /   {len(a1)} matched, {(a1.R2>.2).sum()} above 20%',loc='left',weight='bold')
        h.legend(loc='upper left',frameon=False)
        save(fig,out,'R2_matched')
    cases=examples(x)
    if len(cases):
        n=cases.example.nunique()
        fig,axs=plt.subplots(1,n,figsize=(4.1*n,3.95),squeeze=False)
        fig.subplots_adjust(left=.095 if n==3 else .17,right=.974,top=.68,bottom=.32,wspace=.64)
        for h,(k,v) in zip(axs.flat,cases.groupby('example')):
            row=v.iloc[0]
            forest(h,v);h.set_yticks([2,1,0],['Measured','Residual','pPGS'])
            h.text(0,1.30,k+'   '+row.title,transform=h.transAxes,weight='bold',fontsize=9.5)
            h.text(0,1.08,row.protein+'  /  '+row.endpoint,transform=h.transAxes,fontsize=12,weight='bold',color=teal)
            h.text(0,-.49,f'P difference {row.p_diff:.3g}    •    paired q {row.q_paired:.3g}',transform=h.transAxes,fontsize=8.2)
        fig.text(.025,.955,'YGB    /    Exploratory examples selected after screening',weight='bold',fontsize=13)
        fig.text(.025,.028,'Post-selection estimates. Nominal P for a pPGS is not proof of pleiotropy. See Replication.xlsx for selection rules.',fontsize=8)
        save(fig,out,'Fig3_YGB' if anchors is not None and len(anchors) else 'Fig3')
    return {'Benchmarks':pd.DataFrame([dict(source='Fusco 2026',selected=94,min_R2=.20,max_R2=.81,larger=.88,median_saved=.30),
            dict(source=main,selected=len(hit),min_R2=hit.R2.min(),max_R2=hit.R2.max(),larger=f,median_saved=r)]),
        'By_endpoint':summary,'NG94':m,'Local_cases':cases,'Pairs':z,
        'Rules':pd.DataFrame({'Selection':['A. Lowest P difference among stronger pairs with P difference < 0.05 and pPGS P >= 0.05.',
        'B. Lowest nominal pPGS P < 0.05 opposing the raw signal among newly significant stronger pairs.',
        'C. Lowest paired P among stronger CAD, AF or stroke pairs. Each pair appears once.',
        'Cases are exploratory. No evidence of mediation or independent confirmation.',
        'NG comparison uses ST1, doi 10.1038/s41588-026-02822-5. Selection favours the published training source.',
        'Theoretical N reduction is not observed savings or individual risk reduction.']})}

def refresh(root,out):
    from pqtl_report import plot
    meta=json.loads((root/'run.json').read_text())
    def read(n,name):
        a=pd.read_excel(root/f'Fig{n}.xlsx',sheet_name=name)
        return a if 'Availability' not in a else pd.DataFrame()
    x=read(2,'All_pairs')
    q=read(2,'Protein_QC')
    cases=read(3,'Examples')
    if len(q[q.source.eq(meta['primary_source']) & q.reason.eq('selected')])!=meta['primary']:
        raise ValueError('Inconsistent run record and Fig2.xlsx')
    for n,keys in [(2,['All_pairs','Plotted']),(4,['Plotted','CCL15','Triangle']),(5,['Performance']),(6,['All_pairs','Plotted'])]:
        plot(n,{k:read(n,k) for k in keys},out,meta['status'])
    plot(3,{'Examples':cases},out,meta['status'])
    sheets=make(out,q,x,meta['primary_source'],meta['status'],cases)
    workbook(out/'Replication.xlsx',sheets)
    print('Refreshed displays from the existing run. Original workbooks retained.')

