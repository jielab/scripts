"""Protein score evaluation on measured baseline pairs, before any imputation or use of Y."""
from pathlib import Path
import gzip, concurrent.futures as cf
from score_paths import score_file
import numpy as np, pandas as pd
from scipy.stats import t
from pqtl_report import plt,workbook,blue,orange,deep,teal,muted

def paths(root,names=None):
    if not root.is_dir():return {}
    out={}
    for p in sorted(root.iterdir()):
        k=p.name.upper()
        if not p.is_dir() or (names and k not in names):continue
        f=score_file(root,p.name,'cojo',compressed=True)
        if f.is_file():
            if k in out:raise ValueError('Ambiguous protein symbol '+k)
            out[k]=f
    return out

def read_one(pair,ids):
    k,f=pair
    label=f.name.removesuffix('.gz').removesuffix('.cojo.pgs')
    cols=['#IID',label+'.ALLELE_CT',label+'.SCORE_SUM']
    with (gzip.open if f.suffix=='.gz' else open)(f,'rt',encoding='utf-8-sig') as h:
        if h.readline().split()!=cols:raise ValueError('Expected '+' '.join(cols)+' in '+str(f))
    z=pd.read_csv(f,sep=r'\s+',dtype={'#IID':str},keep_default_na=False,na_values={c:['.','NA','nan',''] for c in cols[1:]})
    if list(z)!=cols:raise ValueError('Wrong fields '+str(f))
    v=z.set_index('#IID')
    if not v.index.is_unique or v.index.isin(['','.']).any():raise ValueError('Bad IID '+str(f))
    a,b=v.reindex(ids).apply(pd.to_numeric,errors='raise').to_numpy(float).T
    if np.isinf(a).any() or np.isinf(b).any() or (a<0).any() or (a[np.isfinite(a)]%1!=0).any():raise ValueError('Invalid COJO values '+str(f))
    b=np.where(a>0,b,np.nan)
    return k,b,dict(protein=k,file=f.name,file_n=len(z),id_join=int(ids.isin(v.index).sum()),
                      score_n=int(np.isfinite(b).sum()),median_allele_ct=np.nanmedian(a) if np.isfinite(a).any() else np.nan)

def cojo(root,m,cores,proteins):
    files=paths(root,proteins)
    use=[(k,f) for k,f in files.items() if k in m]
    rows=[];scores={}
    if not files and not proteins:return None,pd.DataFrame()
    m.index.get_indexer(m.index[:1])
    with cf.ThreadPoolExecutor(max_workers=min(6,cores)) as pool:
        for i,(k,v,r) in enumerate(pool.map(lambda pair:read_one(pair,m.index),use),1):
            if i%100==0:print('Read COJO',i,'/',len(use),flush=True)
            scores[k]=v;rows.append(dict(**r,status='loaded' if r['score_n'] else 'no_scored_ID'))
    for k in sorted((set(proteins or m.columns)|set(files))-set(scores)):
        rows.append(dict(protein=k,status='no_assay_after_QC' if k not in m else 'missing_pgs',file=files[k].name if k in files else ''))
    return (pd.DataFrame(scores,index=m.index) if scores else None),pd.DataFrame(rows)

def estimates(x,y):
    # lm(protein ~ score) with intercept. The F-test is the square of the t statistic.
    ok=np.isfinite(x)&np.isfinite(y)
    n=int(ok.sum());row=dict(n=n,r=np.nan,R2=np.nan)
    if n<3:return row
    x=np.asarray(x[ok],float);y=np.asarray(y[ok],float)
    u=x-x.mean();v=y-y.mean()
    xx=u@u;yy=v@v
    if min(xx,yy)<1e-18:return row
    b=u@v/xx
    r=np.clip((u@v)/np.sqrt(xx*yy),-1.,1.)
    se=np.sqrt(max(0.,yy*(1-r*r)/(n-2)/xx))
    return dict(n=n,r=r,R2=r*r,adj_R2=1-(1-r*r)*(n-1)/(n-2),beta=b,intercept=y.mean()-b*x.mean(),
        se=se,pvalue=2*t.sf(abs(b/se),n-2) if se else 0.,negative_slope=b<0)

def evaluate(src,scores,m,o,disjoint=None):
    rows=[]
    if scores is None:return pd.DataFrame()
    for col,x in scores.items():
        k=col.split('@')[0].upper()
        y=m.get(k)
        x=x.to_numpy(float)
        info=dict(source=src,protein=k,model=col,measured_n=int(y.count()) if y is not None else 0,
                  provenance={'COJO':'YGB discovery overlap possible','OOF':'user supplied out-of-fold',
                      'FinnGen':'external FinnGen','OmicsPred':'external INTERVAL'}[src])
        if y is None:
            rows.append(dict(**info,n=0,r=np.nan,R2=np.nan,reason='unmatched'));continue
        y=y.to_numpy(float)
        est=estimates(x,y)
        if disjoint is not None:
            valid=estimates(x[disjoint],y[disjoint])
            info.update({'disjoint_'+k:v for k,v in valid.items()})
        reason='low_R2' if est['n']>=o.min_pairs and np.isfinite(est['R2']) else 'insufficient_or_constant'
        rows.append(dict(**info,**est,reason=reason))
    return pd.DataFrame(rows)

def summarize(q):
    rows=[]
    for source,tab in q.groupby('source',sort=False):
        for name,z in [('all_estimable',tab[tab.R2.notna()]),('best_per_protein',tab.sort_values('R2',ascending=False).drop_duplicates('protein')),
                       ('above_0.20',tab[tab.reason.isin(['selected','correlated','overlap_primary'])]),
                       ('after_pruning',tab[tab.reason=='selected'])]:
            v=z.R2.dropna()
            rows.append(dict(source=source,stage=name,proteins=z.loc[z.R2.notna(),'protein'].nunique(),models=len(v),
                 minimum=v.min(),median=v.median(),maximum=v.max(),mean=v.mean(),above_081=(v>.81).sum(),
                 max_protein=z.loc[v.idxmax(),'protein'] if len(v) else ''))
    return pd.DataFrame(rows)

def export(o,out,q,inventory,audit,notes,source):
    summary=summarize(q)
    a=q[q.reason=='selected'].sort_values(['source','R2'],ascending=[True,False])
    b=q.dropna(subset=['R2']).sort_values('R2',ascending=False).drop_duplicates(['source','protein'])
    mat=b.pivot(index='protein',columns='source',values='R2').reset_index()
    for key in ('OmicsPred','OOF'):
        if key in mat and 'COJO' in mat:mat['COJO_minus_'+key]=mat.COJO-mat[key]
    ref=o.inputs/'published_R2.tsv'
    if not ref.exists():
        from replication import REF as ref
    if ref.is_file():
        v=pd.read_csv(ref,sep='\t',usecols=['protein','R2'])
        v.protein=v.protein.str.upper()
        if v.protein.duplicated().any() or not v.R2.between(0,1).all():raise ValueError('Verify published R² table')
        mat=mat.merge(v.rename(columns={'R2':'published_R2'}),how='outer',on='protein',validate='one_to_one')
        for k in q.source.unique():
            if k in mat:mat[k+'_minus_published']=mat[k]-mat.published_R2
    meta=['Downstream primary source '+source]+notes+['R² = cor(measured baseline protein, SCORE_SUM)². Intercept included. No imputation for this step.',
        'Compare 0.20–0.81 only after R² > 0.20, best platform and correlation filtering. No upper bound is imposed.',
        'Reference: Fusco et al., Nat Genet, 10.1038/s41588-026-02822-5, Supplementary Table 1. 1,108 unique candidates, 94 retained.',
        'Same-cohort COJO is exploratory. Even a new train/test split of these fixed scores cannot remove upstream overlap.',
        'User-provided disjoint IDs and OOF generation must be audited independently. Model selection still uses the main evaluation set.']
    sheets={'Readme':pd.DataFrame({'Protein prediction':meta}),'Summary':summary,'Selected':a,'All_models':q,
            'Comparison':mat,'COJO_files':inventory,'Weight_QC':audit}
    prefix=('Subset_' if o.proteins else '')+'R2'
    workbook(out/(prefix+'.xlsx'),sheets)
    q.to_csv(out/(prefix+'.tsv.gz'),index=False,sep='\t')
    summary.to_csv(out/(prefix+'.summary.tsv'),index=False,sep='\t')
    fig,(ax,c)=plt.subplots(1,2,figsize=(10,4.5),layout='constrained')
    for k,cl in [('COJO',orange),('OmicsPred',teal),('FinnGen',blue),('OOF','#81398c')]:
        if k not in set(q.source):continue
        u=b.loc[b.source==k,'R2'].sort_values(ascending=False)
        if len(u):ax.plot(np.arange(1,len(u)+1),u,'.-',color=cl,ms=3,lw=1,label=f'{k} ({len(u)})')
        v=a.loc[a.source==k,'R2']
        if len(v):c.plot(np.arange(1,len(v)+1),v,'.-',color=cl,ms=4,lw=1,label=f'{k} ({len(v)})')
    for ax0,title in [(ax,'a   All measured protein scores'),(c,'b   After selection and pruning')]:
        ax0.axhspan(.20,.81,color=muted,alpha=.17)
        ax0.axhline(.20,color=deep,lw=.7,ls='--')
        ax0.axhline(.81,color=deep,lw=.7,ls=':')
        ax0.set_ylim(0,1.01);ax0.set_ylabel('Protein variance explained (R²)')
        ax0.set_xlabel('Protein rank within source');ax0.set_title(title,loc='left',color=deep,fontsize=11)
        if ax0.get_legend_handles_labels()[1]:ax0.legend(frameon=False,fontsize=8)
        else:ax0.text(.5,.5,'No qualifying scores',transform=ax0.transAxes,ha='center')
    fig.suptitle('YGB    /    Baseline protein prediction     •     Shading shows the published 20–81% range',fontsize=11,color=deep)
    for ext in ('.pdf','.svg','.png'):fig.savefig(out/(prefix+ext),dpi=240)
    plt.close(fig)
    print(summary.to_string(index=False),flush=True)
    return sheets
