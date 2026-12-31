"""Phenotype definitions and HC1 models. No participant record is published."""
from pathlib import Path
import gzip,os,re,subprocess,tempfile
import numpy as np
import pandas as pd
from scipy.stats import norm
from scipy.linalg import qr

PC=['PC'+str(i) for i in range(1,11)]
COV=['age','sex','center','edu.raw','ethnic.c','gen_batch']+PC
FIELDS={'20643':'coffee_with','20644':'coffee_without','20734':'tea_with','20735':'tea_without',
        '20016':'reasoning','32229':'completion','32231':'effort','22021':'kin','22006':'ancestry'}
DRINKS=['coffee','tea']
BEHAV=['reasoning','completion','effort']
EDUCATION='edu' if os.getenv('FLT_TABLES_ONLY')=='1' else 'degree'
if EDUCATION=='edu':COV.append('edu')
TARGETS=DRINKS+['coffee_with','coffee_without','tea_with','tea_without',EDUCATION]+BEHAV
def read_ids(p):
    d=pd.read_csv(p,sep='\t',dtype={'eid':str},keep_default_na=False,low_memory=False)
    if 'eid' not in d or d.eid.isin(['','NA']).any() or d.eid.duplicated().any():
        raise ValueError('Missing or duplicate participant identifier')
    return d[~d.eid.str.startswith('-')].set_index('eid').replace({'':np.nan,'NA':np.nan})

def which(h,wanted):
    out={}
    for k in h:
        m=re.fullmatch(r'p?(\d+)(?:_i0)?(?:_a0)?',k)
        if m and m[1] in wanted:
            if m[1] in out:raise ValueError('Ambiguous baseline field '+m[1])
            out[m[1]]=k
    return out

def read_fields(path,wanted,tmp):
    gz=str(path).endswith('.gz')
    with (gzip.open if gz else open)(path,'rt',encoding='utf-8-sig') as f:
        h=f.readline().rstrip('\r\n').replace('"','').split('\t')
    keys=which(h,wanted)
    if not keys or 'eid' not in h:return None,{}
    cols=sorted(h.index(k)+1 for k in ['eid']+list(keys.values()))
    # RAP exports are unwrapped TSV. Stream only the required columns into private scratch.
    with tempfile.TemporaryFile(dir=tmp) as fp:
        with subprocess.Popen(['gzip','-dc',path] if gz else ['cat',path],stdout=subprocess.PIPE) as z:
            subprocess.run(['cut','-f',','.join(map(str,cols))],stdin=z.stdout,stdout=fp,check=True)
            if z.wait(): raise ValueError('Incomplete phenotype stream')
        fp.seek(0)
        return read_ids(fp).rename(columns={v:FIELDS[k] for k,v in keys.items()}),keys

def cohort(a,work,out,run_r):
    if a.cohort:
        df=read_ids(a.cohort)
    else:
        f=work/'covariates.tsv'
        run_r('covariates.R',a.ygb/'Rdata/all.rds',f)
        df=read_ids(f)
    if not set(COV)<=set(df): raise ValueError('Missing YGB variables '+str(set(COV)-set(df)))
    have=which(df.columns,FIELDS)
    df=df.rename(columns={v:FIELDS[k] for k,v in have.items()})
    src={k:'cohort' for k,v in FIELDS.items() if v in df}
    rap=a.ygb/'rap'
    small=sorted(rap.glob('*.tab.gz')) if not a.cohort else []
    sources=list(a.fields or [])+small
    if not a.cohort:sources+=[Path(os.getenv('FLT_RAW',rap/'raw/pheno.tab.gz'))]
    for path in dict.fromkeys(sources):
        if len(src)==len(FIELDS):break
        if not path.is_file():
            if path in (a.fields or []):raise FileNotFoundError(path)
            continue
        values,keys=read_fields(path,set(FIELDS)-set(src),work)
        if keys:
            if not len(df.index.intersection(values.index)):raise ValueError('YGB ID mismatch in '+path.name)
            df=df.join(values,how='left',validate='one_to_one')
            src.update({k:path.name for k in keys})
    rows=[]
    for k,v in FIELDS.items():
        z=pd.to_numeric(df[v],errors='coerce') if v in df else pd.Series(np.nan,index=df.index)
        bounds=(1,9) if k.startswith('20') and v!='reasoning' else {'reasoning':(0,13),'kin':(-1,10),'ancestry':(1,1)}.get(v,(1,7))
        df[v]=z.where(z.between(*bounds)&z.mod(1).eq(0))
        rows.append(dict(field=k,name=v,source=src.get(k,'absent'),valid=int(df[v].count())))
    pd.DataFrame(rows).to_csv(out/'fields.csv',index=False)
    for k in ('age','sex',*PC):df[k]=pd.to_numeric(df[k],errors='coerce')
    if EDUCATION=='edu':
        df['edu']=pd.to_numeric(df.edu,errors='raise')
        if df.edu.nunique()<3 or not set(df.edu.dropna().unique())<={7,10,13,15,19,20}:
            raise ValueError("Expected mapped YGB education years.")
    df['age2']=(df.age-55)**2
    if not df.sex.dropna().isin([0,1]).all():raise ValueError('Expected YGB binary sex codes')
    edu=df['edu.raw'].astype(str).str.replace(r'\.0$','',regex=True)
    valid=edu.str.contains(r'(?:^|\|)(?:[1-7]|-7)(?:\||$)')
    df['degree']=edu.str.contains(r'(?:^|\|)1(?:\||$)').astype(float).where(valid)
    for d in DRINKS:
        df[d]=df[d+'_without']-df[d+'_with']
        df[d+'_mean']=(df[d+'_without']+df[d+'_with'])/2
        if df[d].count()<100:raise ValueError('Missing paired ratings for '+d+'. Check YGB rap/flt.tab.gz or --fields.')
    return df

def holm(d,col='p',family=None):
    v=d[col].fillna(1).to_numpy(float)
    o=np.argsort(v)
    m=len(v) if family is None else family
    ans=np.empty(len(o));ans[o]=np.minimum(1,np.maximum.accumulate(v[o]*(m-np.arange(len(o)))))
    d['p_holm']=np.where(d[col].isna(),np.nan,ans)
    return d

def fit(df,y,x,extra=(),snp=False,raw=False,mask=None):
    # Within-batch transform avoids building a large dummy matrix. Use HC1
    # with the absorbed degrees of freedom and Frisch-Waugh-Lovell residuals.
    controls=['age','age2','sex','center']+list(extra)+(PC+['gen_batch'] if snp else [])
    f=df[[x,y]+controls].dropna()
    if mask is not None:f=f.loc[mask.reindex(f.index).fillna(False)]
    n=len(f)
    ans=dict(outcome=y,exposure=x,n=n,beta=np.nan,se=np.nan,lower=np.nan,upper=np.nan,p=np.nan)
    if n<100:return dict(ans,status='n_below_100_or_missing')
    Z=pd.get_dummies(f[controls].drop(columns=['gen_batch'],errors='ignore'),columns=['center'],drop_first=True,dtype=float)
    xy=f[[x,y]].astype(float).to_numpy()
    sd=xy.std(axis=0,ddof=1)
    if np.any(sd==0):return dict(ans,status='constant')
    if not snp and x!='degree':xy[:,0]/=sd[0]
    if not raw:xy[:,1]/=sd[1]
    A=np.column_stack((xy,Z.values.astype(float)))
    if not np.isfinite(A).all(): raise ValueError('Non-finite data in fitted model')
    if snp:
        b=pd.factorize(f.gen_batch)[0];ng=int(b.max())+1
        sums=np.zeros((ng,A.shape[1]));np.add.at(sums,b,A)
        A-=(sums/np.bincount(b)[:,None])[b]
    else:ng=1;A-=A.mean(axis=0)
    q,r,_=qr(A[:,2:],mode='economic',pivoting=True,check_finite=False)
    rank=np.linalg.matrix_rank(r);q=q[:,:rank]
    x0,y0=(A[:,:2]-q@(q.T@A[:,:2])).T
    xx=x0@x0; dof=n-ng-rank-1
    if xx<1e-9 or dof<30:return dict(ans,status='rank_or_df')
    beta=x0@y0/xx
    s=np.linalg.norm(x0*(y0-x0*beta))*np.sqrt(n/dof)/xx
    if not np.isfinite(s) or s<=1e-14:return dict(ans,status='invalid_se')
    return dict(ans,beta=beta,se=s,lower=beta-1.959964*s,upper=beta+1.959964*s,
                p=2*norm.sf(abs(beta/s)),status='ok')

def behaviour(df,out,education=EDUCATION):
    if education=='edu':
        behaviour(df,out,'degree')  # Matched secondary model for the previous manuscript.
    rows=[]
    for d in DRINKS:
        # Same people for within-drink comparisons. Also report unrestricted models.
        same=df[[d,education,*BEHAV]].notna().all(axis=1)
        for x in [education,*BEHAV]:
            rows.append(dict(model='available',**fit(df,d,x)))
            others=[t for t in [education,'reasoning'] if t!=x]
            rows.append(dict(model='conditional',**fit(df,d,x,others)))
            rows.append(dict(model='common_sample',**fit(df,d,x,others,mask=same)))
            rows.append(dict(model='general_liking',**fit(df,d+'_mean',x,others,mask=same)))
            for y in [d+'_with',d+'_without']:
                rows.append(dict(model='rating_points',**fit(df,y,x,others,raw=True,mask=same)))
            rows.append(dict(model='preference_points',**fit(df,d,x,others,raw=True,mask=same)))
    z=pd.DataFrame(rows)
    z['family']=np.where((z.model=='conditional') & z.exposure.isin(['completion','effort']),'follow_through_4','context_52')
    z=pd.concat([holm(f.copy()) for _,f in z.groupby('family')],ignore_index=True)
    z.to_csv(out/('behaviour.csv' if education==EDUCATION else 'behaviour_degree.csv'),index=False)
    for _,f in z[z.model.isin(['rating_points','preference_points'])].groupby(['exposure',z.outcome.str.split('_').str[0]]):
        if f.status.eq('ok').all():
            v=f.set_index('outcome').beta;d=next(t for t in DRINKS if t in v)
            if not np.isclose(v[d],v[d+'_without']-v[d+'_with'],atol=1e-8):raise ValueError('Rating sign audit failed')
    return sorted(set(z.loc[z.status.ne('ok'),'exposure']))

def genotype_test(frame,k,y):
    """Two-df Wald test without assuming a monotonic dosage effect."""
    from scipy.stats import chi2
    cols=['age','age2','sex','center']+PC
    f=frame[[k,y,'gen_batch']+cols].dropna()
    g=f[k].round()
    f=f.loc[(f[k]-g).abs()<=.10].copy()
    g=g.loc[f.index]
    n=len(f)
    a=dict(outcome=y,n=n,p=np.nan)
    counts=[int(g.eq(i).sum()) for i in range(3)]
    if min(counts)<100 or f[y].std()<=0:return dict(a,status='small_or_constant')
    Z=pd.get_dummies(f[cols],columns=['center'],drop_first=True,dtype=float)
    A=np.column_stack((g.eq(1),g.eq(2),f[y]/f[y].std(),Z)).astype(float)
    b=pd.factorize(f.gen_batch)[0];ng=int(b.max())+1
    m=np.zeros((ng,A.shape[1]));np.add.at(m,b,A)
    A-=(m/np.bincount(b)[:,None])[b]
    q,r,_=qr(A[:,3:],mode='economic',pivoting=True,check_finite=True)
    rank=np.linalg.matrix_rank(r);q=q[:,:rank]
    u=A[:,:3]-q@(q.T@A[:,:3])
    X=u[:,:2];y0=u[:,2]
    if np.linalg.matrix_rank(X)<2 or n-ng-rank<32:return dict(a,status='low_rank')
    inv=np.linalg.solve(X.T@X,X.T)
    beta=inv@y0
    scores=inv*(y0-X@beta)
    V=scores@scores.T*n/(n-ng-rank-2)
    if np.linalg.matrix_rank(V)<2:return dict(a,status='singular_variance')
    a.update(n_ref_ref=counts[0],n_het=counts[1],n_alt_alt=counts[2],
             beta_het=beta[0],beta_alt_alt=beta[1],se_het=np.sqrt(V[0,0]),se_alt_alt=np.sqrt(V[1,1]),
             covariance=V[0,1],p=chi2.sf(beta@np.linalg.solve(V,beta),2),status='ok')
    return a
