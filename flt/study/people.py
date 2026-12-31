"""Phenotype definitions and HC1 models. No participant record is published."""
from pathlib import Path
import gzip,os,re,subprocess,tempfile
import numpy as np
import pandas as pd
from scipy.stats import norm
from scipy.linalg import qr

PC=['PC'+str(i) for i in range(1,11)]
COV=['age','sex','center','edu.raw','edu']
FIELDS={'20643':'coffee_with','20644':'coffee_without','20734':'tea_with','20735':'tea_without',
        '20016':'reasoning','32229':'completion','32231':'effort','845':'age_edu'}
DRINKS=['coffee','tea']
BEHAV=['reasoning','completion','effort']
TARGETS=DRINKS+['coffee_with','coffee_without','tea_with','tea_without','degree']+BEHAV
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
    df=df.rename(columns={v:FIELDS[k] for k,v in have.items() if FIELDS[k] not in df})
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
        bounds=(1,9) if k.startswith('20') and v!='reasoning' else {'reasoning':(0,13),'age_edu':(5,90)}.get(v,(1,7))
        df[v]=z.where(z.between(*bounds)&z.mod(1).eq(0))
        rows.append(dict(field=k,name=v,source=src.get(k,'absent'),valid=int(df[v].count())))
    pd.DataFrame(rows).to_csv(out/'fields.csv',index=False)
    for k in ('age','sex','edu'):df[k]=pd.to_numeric(df[k],errors='coerce')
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

def mapped_years(raw):
    # A sensitivity analysis using the largest mapped duration, never the largest raw code.
    lookup={'1':20,'2':13,'3':10,'4':10,'5':19,'6':15,'7':7,'-7':7}
    def decode(s):
        values=set(re.split(r'[|,;]',re.sub(r'\.0$','',str(s))))
        if not values.issubset(lookup) or (len(values)>1 and values&{'7','-7'}):return np.nan
        return max(lookup[k] for k in values)
    return raw.map({k:decode(k) for k in raw.dropna().unique()})

def years(a,work,out):
    from data.contrast_core import holm
    def run_r(name,src,dest):
        exe=os.getenv('FLT_RSCRIPT') or os.getenv('WORKFLOW_RSCRIPT') or 'Rscript'
        if Path(exe).name=='R':exe=str(Path(exe).with_name('Rscript'))
        subprocess.run((['bash'] if exe.endswith('.sh') else [])+[exe,str(Path(__file__).with_name(name)),str(src),str(dest)],check=True)
    df=cohort(a,work,out,run_r)
    df.loc[df[['coffee_without','coffee_with','tea_without','tea_with']].notna().any(axis=1),['age','sex','center','edu','coffee_without','coffee_with','tea_without','tea_with','completion','effort']].to_csv(work/'ratings.tsv',sep='\t',index_label='eid',na_rep='NA')
    if df.edu.nunique()<3 or not set(df.edu.dropna().unique())<={7,10,13,15,19,20}:
        raise ValueError('Expected YGB edu in mapped years. Refusing binary status or raw codes.')
    df['highest']=mapped_years(df['edu.raw'])
    df['age_edu']=df.age_edu.where(df.degree.eq(0)&df.age_edu.le(df.age))
    df['has_ratings']=df.coffee.notna()|df.tea.notna()
    q=df.loc[df.has_ratings,['edu','highest','degree']].dropna()
    if len(q)<100:raise ValueError('Check edu.raw coding, ID overlap and rating fields')
    qc={'n_rated':int(df.has_ratings.sum()),'n_with_both_years':len(q),'different_years':int((q.edu!=q.highest).sum()),
        'degree_below_20':int((q.degree.eq(1)&q.edu.lt(20)).sum()),'mean_edu':q.edu.mean(),'sd_edu':q.edu.std()}
    pd.DataFrame([qc]).to_csv(out/'Years_QC.csv',index=False)
    print('YGB years check',qc)
    rows=[];profile=[];delta=[];reverse=[]
    for d in DRINKS:
        yp=[d+'_without',d+'_with',d,d+'_mean']
        for year,model,cov in [('edu','YGB',()),('highest','Max_duration',()),('edu','Reasoning',('reasoning',)),('age_edu','Leaving_age_no_degree',())]:
            mask=df[d].notna()
            for y in yp:
                m=fit(df,y,year,cov,mask=mask)
                if model=='YGB' and m['status']!='ok':raise ValueError('Cannot estimate primary '+y)
                rows.append(dict(model=model,**m))
                reverse.append(dict(model=model,**fit(df,year,y,cov,raw=True,mask=mask)))
            # Same person and covariates for U-S and mean; HC1 for the paired standardized difference.
            sub=df.loc[mask, [d,d+'_mean',year,'age','sex','center',*cov]].dropna()
            if len(sub)>=100:
                y0=sub[d];y1=sub[d+'_mean']
                df['paired']=((y0-y0.mean())/y0.std()-(y1-y1.mean())/y1.std()).reindex(df.index)
                delta.append(dict(drink=d,model=model,**fit(df,'paired',year,cov,raw=True)))
        for val,g in df.loc[df[d].notna()&df.edu.notna()].groupby('edu'):
            if len(g)<100:continue
            profile.append(dict(drink=d,years=val,n=len(g),U=g[d+'_without'].mean(),S=g[d+'_with'].mean(),D=g[d].mean(),se_D=g[d].sem(),prefer_U=(g[d]>0).mean(),tie=(g[d]==0).mean(),prefer_S=(g[d]<0).mean()))
    def export(rows,name,n):
        t=pd.DataFrame(rows)
        for _,g in t.groupby('model'):
            t.loc[g.index,'p_Holm']=holm(g.p.fillna(1).values)
        if len(t.query("model=='YGB' & status=='ok'"))!=n: raise ValueError('Primary analysis incomplete')
        t.to_csv(out/name,index=False)
    export(reverse,'Years_as_outcome.csv',8);export(rows,'Years_models.csv',8);export(delta,'Years_paired.csv',2)
    pd.DataFrame(profile).to_csv(out/'Years_profile.csv',index=False)
