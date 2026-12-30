"""YGB adaptation of Fusco et al. Nat Genet 2026. No network access or participant-level publication."""
from pathlib import Path
import argparse,os,sys,subprocess,json,tempfile,shlex,shutil,datetime
from main import DEFAULT_TRAITS,csv,WORK,DATA
from score_paths import gwas_root, score_file
from trait_runner import publication_lock
from importlib.metadata import version,PackageNotFoundError
HERE=Path(__file__).resolve().parent
CONT=['edu','height']

def options():
    p=argparse.ArgumentParser(prog="1.pQTL.sh",allow_abbrev=False)
    p.add_argument('cmd',choices=['run','r2','check','plot'])
    p.add_argument('--traits','--Y',type=csv,default=DEFAULT_TRAITS)
    gw=gwas_root(DATA)
    gen=Path(os.environ.get('DIR_GEN',DATA/'gen'))
    for key,val in [('data',os.environ.get('DIR_YGB',WORK/'phe/ygb')),('dir-pgs',gw/'main/common'),
                    ('inputs',gw/'prot/pQTL'),('pfile',gen/'ygb/38/imp'),
                    ('analysis-root',Path(os.environ.get('DIR_ANALYSIS',WORK/'analysis'))/'le8')]:
        p.add_argument('--'+key,type=Path,default=Path(val))
    p.add_argument('--score-qc',type=Path,default=Path(os.environ.get('DIR_ANALYSIS',WORK/'analysis'))/'gen/pgs/cojo')
    p.add_argument('--cojo-root' ,type=Path,default=gw/'prot/common')
    p.add_argument('--primary',choices=['auto','OmicsPred','cojo','OOF'],default='cojo')
    p.add_argument('--proteins','--protein',type=csv,help='Limit r2 to a comma-separated set of protein names')
    p.add_argument('--min-pairs',type=int,default=20)
    p.add_argument('--disjoint-ids',type=Path,help='Optional eid TSV outside the original discovery GWAS')
    p.add_argument('--ad-gwas',type=Path,help='GRCh38 AD GWAS for MAN2B2 variant exclusion')
    p.add_argument('--engine',choices=['R','python'],default='R',help='R stabs + glmnet (default), or Python sensitivity')
    p.add_argument('--impute',choices=['forest','provided','complete','median'],default='forest')
    p.add_argument('--cv',choices=['auc','deviance'],default='auc')
    p.add_argument('--history',choices=['icd','linked'],default='icd')
    p.add_argument('--cutoff',default='2023-04-01')
    p.add_argument('--strict',action='store_true',help='Require external scores, sex QC, anchor results and complete figures')
    p.add_argument('--min-measured',type=int,default=2500)
    p.add_argument('--min-match',type=float,default=.8)
    p.add_argument('--batch',type=int,default=32)
    p.add_argument('--plink',default=os.environ.get('PLINK2','plink2'))
    p.add_argument('--B',type=int,default=100)
    p.add_argument('--seed',type=int,default=1234)
    p.add_argument('--submit',choices=['auto','local','hpc'],default='auto')
    p.add_argument('--queue',default='38')
    p.add_argument('--cores',type=int,default=24)
    p.add_argument('--plan-only',action='store_true')
    p.add_argument('--_worker',action='store_true',help=argparse.SUPPRESS)
    o=p.parse_args()
    if o.proteins:
        if o.cmd!='r2':p.error('--proteins is for r2 only')
        o.proteins=sorted({k.upper() for k in o.proteins})
    if o.min_pairs<3:p.error('min-pairs must be at least 3')
    if min(o.B,o.cores,o.batch,o.min_measured)<1 or not 0<o.min_match<=1:p.error('Invalid numerical setting')
    for k,v in vars(o).items():
        if isinstance(v,Path):setattr(o,k,v.expanduser().resolve())
    o.out=o.analysis_root/'1.pQTL'
    o.hpc=(os.environ.get('submit')=='hpc' if o.submit=='auto' else o.submit=='hpc')
    if o.plan_only:
        print(json.dumps(vars(o),default=str,indent=2));sys.exit()
    if o.hpc and o.cmd in ('run','r2','plot') and not o._worker:
        logs=o.out;logs.mkdir(exist_ok=True,parents=True)
        subprocess.run(['bsub','-q',o.queue,'-n',str(o.cores),'-R','span[hosts=1]','-J','le8.pQTL.'+o.cmd,
            '-o',str(logs/'pQTL.%J.out'),'-e',str(logs/'pQTL.%J.err'),
            shlex.join(['bash',str(HERE.parent/'1.pQTL.sh'),*sys.argv[1:],'--_worker'])],check=True)
        sys.exit()
    return o

def load_modules():
    global np,pd,st,find_file,rcmd,tsv,classify,load_biom
    import numpy as np,pandas as pd,pqtl_stats as st
    from cohort import find_file,rcmd,tsv,classify,load_biom

def readwide(path):
    import csv as csvlib,gzip
    with (gzip.open if str(path).endswith('.gz') else open)(path,'rt',encoding='utf-8-sig') as h:
        cols=next(csvlib.reader(h,delimiter='\t'))
        if len(set(cols))!=len(cols):raise ValueError('Duplicate columns '+str(path))
    x=pd.read_csv(path,sep='\t',dtype={'eid':str,'#IID':str,'IID':str},keep_default_na=False,na_values=['NA',''])
    x=x.rename(columns={'#IID':'eid','IID':'eid'})
    if 'eid' not in x or x.eid.duplicated().any() or x.eid.isna().any() or x.eid.str.strip().isin(['','.']).any():
        raise ValueError('Bad ID column '+str(path))
    return x.set_index('eid')

def locate(o,stem):
    return next((f for f in (o.inputs/(stem+'.tsv.gz'),o.inputs/(stem+'.tsv')) if f.is_file()),None)

def check(o):
    from pqtl_r2 import paths
    cc=paths(o.cojo_root)
    print('COJO protein scores',len(cc),o.cojo_root)
    if 'ABO' in cc:print('ABO',cc['ABO'])
    missing=[]
    for k in ('all','prot.raw'):
        f=find_file(o.data,k)
        print(k,f or 'MISSING')
        if not f:missing.append(k)
    print('Output',o.out)
    for k in ['OmicsPred','OOF','FinnGen','ADfiltered','exposures','genetic_sex','imputed','eur','rsid38']:
        print(k,locate(o,k) or 'not provided')
    print('Weights manifest', (o.inputs/'weights.tsv').is_file(), 'PLINK',shutil.which(o.plink))
    if (o.inputs/'weights.tsv').is_file():
        w=pd.read_csv(o.inputs/'weights.tsv',sep='\t',dtype=str,keep_default_na=False)
        if not {'source','protein','platform','file','build'}<=set(w):raise ValueError('Check manifest header')
        if not w.build.isin(['38','GRCh38']).all():missing.append('build must be GRCh38')
        if 'format' in w and w.format.eq('rsid3').any() and not locate(o,'rsid38'):missing.append('rsid38')
        if o.primary=='OmicsPred' and not w.source.eq('OmicsPred').any() and not locate(o,'OmicsPred'):missing.append('primary protein weights')
        missing.extend(str(o.inputs/file) for file in w.file if not (o.inputs/file).is_file())
        if not any(o.pfile.glob('chr*.pgen')):missing.append(str(o.pfile/'chr*.pgen'))
    if o.primary=='cojo' and not cc:missing.append('COJO')
    if o.primary=='OOF' and not locate(o,'OOF'):missing.append('OOF')
    if o.primary=='OmicsPred' and not ((o.inputs/'weights.tsv').is_file() or locate(o,'OmicsPred')):missing.append('OmicsPred')
    files=[score_file(o.dir_pgs,y) for y in o.traits]
    absent=[str(f) for f in files if not f.is_file() or not f.stat().st_size]
    print('Endpoint CSx scores',len(files)-len(absent),'of',len(files),o.dir_pgs)
    if absent:missing.extend(absent)
    for pkg in ['numpy','pandas','scipy','scikit-learn','matplotlib','openpyxl']:
        try:print(pkg,version(pkg))
        except PackageNotFoundError:missing.append(pkg)
    if not cc and not locate(o,'OOF') and not locate(o,'OmicsPred') and not (o.inputs/'weights.tsv').exists():
        print('No primary protein pPGS. Only YGB endpoint PGS-to-protein scan can run.')
        missing.append('COJO, OOF, OmicsPred or weights.tsv')
    if (o.inputs/'weights.tsv').exists() and not shutil.which(o.plink):missing.append('PLINK2')
    if o.impute=='provided' and not locate(o,'imputed'):missing.append('imputed')
    if o.ad_gwas and not o.ad_gwas.exists():missing.append('AD GWAS')
    if o.engine=='R' and subprocess.call(rcmd()+[str(st.R),'check']):missing.append('R packages')
    if missing:raise SystemExit('Check failed: '+', '.join(missing))

def cohort(o,tmp,notes):
    f=find_file(o.data,'all');p=find_file(o.data,'prot.raw')
    if not p or not f:raise FileNotFoundError('Require all and prot.raw in '+str(o.data))
    if p.suffix=='.rds':
        subprocess.run(rcmd()+[str(HERE/'biom.R'),str(p),str(tmp)],check=True)
        ids=(tmp/'ids').read_text().splitlines();names=(tmp/'features').read_text().splitlines()
        x=pd.DataFrame(np.memmap(tmp/'biom.bin',dtype='<f4',mode='r',order='F',shape=(len(ids),len(names))),columns=names,index=ids)
    else:
        x=readwide(p)
        (tmp/'ids').write_text('\n'.join(x.index)+'\n')
    x.columns=x.columns.str.upper()
    if x.columns.has_duplicates or not x.index.is_unique:raise ValueError('Repeated protein/ID')
    x=x.apply(pd.to_numeric,errors='raise').replace([np.inf,-np.inf],np.nan)
    if f.suffix=='.rds':
        subprocess.run(rcmd()+[str(st.R),'fields',str(f),str(tmp/'fields.tsv'),','.join(dict.fromkeys(o.traits+['ckd'])),str(tmp/'ids')],check=True)
        f=tmp/'fields.tsv'
    d=readwide(f).reindex(x.index)
    def sex(v):
        return pd.to_numeric(v.astype(str).str.lower().replace({'female':'0','male':'1','f':'0','m':'1'}),errors='coerce')
    d['sex']=sex(d.sex);d['age']=pd.to_numeric(d.age,errors='coerce')
    ok=d.sex.isin([0,1]) & d.age.between(18,79.999) & x.notna().sum(axis=1).ge(o.min_measured)
    if locate(o,'eur'):
        ok &=d.index.isin(readwide(locate(o,'eur')).index)
        notes.append('Ancestry restricted by supplied eur file')
    else:
        ok &=d['ethnic.c'].astype(str).str.lower().isin(['white','1','1.0'])
        notes.append('YGB White category used as proxy for European ancestry')
    s=next((k for k in ('genetic_sex','sex.genetic','p22001','p22001_i0','22001') if k in d),None)
    if locate(o,'genetic_sex'):d['genetic_sex']=readwide(locate(o,'genetic_sex')).genetic_sex;s='genetic_sex'
    if s:ok &=sex(d[s]).eq(d.sex)
    else:notes.append('Missing field 22001. No genetic sex concordance filter.')
    cols=x.isna().mean().le(.2)&x.std().gt(1e-10)
    notes.append(f'{len(x)} assayed, {ok.sum()} eligible, {cols.sum()} proteins after missingness and variance QC')
    if ok.sum()<30 or not cols.any():raise ValueError('Insufficient cohort. Check IDs, ancestry and protein coverage.')
    return d.loc[ok].copy(),x.loc[:,cols],bool(s)

def outcomes(d,o):
    outputs={};counts=[]
    for name in dict.fromkeys(o.traits+['ckd']):
        extra=name not in o.traits
        if name in CONT:
            v=pd.to_numeric(d[name],errors='raise')
            if name=='edu' and v.max()<=7:raise ValueError('Expected education in years')
            events=np.nan
        else:
            if name+'.t2e' not in d:
                if extra:continue
                raise ValueError('Missing disease pair '+name)
            ep,_=classify(d.reset_index(),name,o.cutoff,o.history)
            ep.index=d.index
            t=ep.time
            if 'birth_date' in d:
                end80=pd.to_datetime(d.birth_date,errors='coerce')+pd.DateOffset(years=80)
                limit=((end80-pd.to_datetime(d.date_attend,errors='coerce')).dt.days/365.25).fillna(80-d.age)
            else:limit=80-d.age
            good=t.gt(.5)&limit.gt(.5)
            if name in ('ca_breast','ca_prostate'):good &=d.sex.eq(int(name=='ca_prostate'))
            v=(ep.event.eq(1)&t.le(limit)).astype(float).where(good)
            events=int(v.sum())
        outputs[name]=v
        counts.append(dict(endpoint=name,n=v.count(),cases=events,role='anchor' if extra else 'continuous' if name in CONT else 'incident'))
    return outputs,pd.DataFrame(counts)

def exposure_data(d,o):
    extra=locate(o,'exposures')
    x=readwide(extra).reindex(d.index) if extra else d[[k for k in [
       'bmi','smoke.c','alcohol.c','alcohol_units','pa_mins','sleep_duration','tdi','sbp','dbp',
       'bb_CRE','bb_CREA','bb_PLT','creatinine','platelet_count','center'] if k in d]].copy()
    names={'1239':'tobacco','6146':'allowance','1538':'diet_change','680':'housing','1558':'drinking','30080':'platelet_count','30700':'creatinine'}
    special={}
    for code,name in names.items():
        ks=[k for k in list(x.columns) if k in (name,code,code+'-0.0','p'+code,'p'+code+'_i0')]
        if ks:v=pd.to_numeric(x[ks[0]],errors='coerce')
        else:
            ks=[k for k in d if k in ('p'+code,'p'+code+'_i0') or k.startswith('p'+code+'_i0_a')]
            if not ks:continue
            vals=d[ks].apply(pd.to_numeric,errors='coerce')
            v=vals.iloc[:,0] if len(ks)==1 else vals.where(vals.isin([1,2,3,-7])).max(axis=1)
            x[name]=v
        if code in ('1239','6146','1538','680','1558'):
            yes,no={'1239':([1,2],[0]),'6146':([1,2,3],[-7]),'1538':([1],[0,2]),
                '680':([3],[1,2,4,5,6,-7]),'1558':([1,2,3],[4,5,6])}[code]
            special[name]=v.isin(yes).astype(float).where(v.isin(yes+no))
    if 'tobacco' not in special and 'smoke.c' in d:
        sm=d['smoke.c'].astype(str).str.lower()
        special['current_status']=sm.isin(['current','2','2.0']).astype(float).where(sm.isin(['current','2','2.0','never','previous','0','0.0','1','1.0']))
    out={}
    for k,v in x.items():
        if k in ('sex','age','target','case','outcome') or k.endswith(('.t2e','.Yt2e','.pgs')):raise ValueError('Invalid exposure '+k)
        if v.isna().sum()>=1000 and k not in ('bmi','creatinine','platelet_count','bb_CRE','bb_CREA','bb_PLT'):continue
        if v.nunique()<20 or k in ('center','testing_site') or not pd.api.types.is_numeric_dtype(v):
            valid=v.value_counts();v=v.where(v.isin(valid[valid>=100].index))
            if v.nunique()<2:continue
            for cls in v.dropna().unique():
                out[f'{k}={cls}']=(v.eq(cls).astype(float).where(v.notna()).to_numpy(),True)
        else:out[k]=(st.std(v),False)
    return out,special

def endpoint_scores(o,d,notes):
    g={}
    for y in o.traits:
        f=score_file(o.dir_pgs,y)
        if not f.exists():notes.append('Missing endpoint CSx '+y);continue
        v=readwide(f)
        if list(v)!=[y+'.ALLELE_CT',y+'.SCORE_SUM']:raise ValueError('Check genotype score format '+str(f))
        v=v.apply(pd.to_numeric,errors='raise')
        if not np.isfinite(v.values).all() or (v.iloc[:,0]<0).any() or (v.iloc[:,0]%1!=0).any():raise ValueError('Invalid CSx')
        a=v.iloc[:,1].where(v.iloc[:,0]>0).reindex(d.index)
        if a.count()<20 or a.std()<1e-12:raise ValueError('No usable CSx '+y)
        g[y]=a
    return g

def read_scores(o,d,tmp):
    scores={};audit=pd.DataFrame()
    if o.cmd=='r2' and o.primary=='cojo':
        return scores,audit
    if (o.inputs/'weights.tsv').exists():
        from pqtl_score import make_scores
        scores,audit=make_scores(o,d,tmp,o.inputs/'weights.tsv')
    for key in ['OmicsPred','OOF','FinnGen','ADfiltered']:
        f=locate(o,key)
        if not f:continue
        if key in scores:raise ValueError('Duplicate input for '+key)
        z=readwide(f).reindex(d.index)
        z.columns=z.columns.str.replace(r'[.]SCORE_SUM$','',regex=True)
        if z.columns.has_duplicates:raise ValueError('Repeated model ID')
        z=z.apply(pd.to_numeric,errors='raise')
        if not z.notna().any().any() or np.isinf(z.values).any():raise ValueError('Check pPGS IDs and scores')
        scores[key]=z
    return scores,audit

def select(src,z,m,ref,o,tmp,disjoint=None):
    if z is None:return {},pd.DataFrame()
    from pqtl_r2 import evaluate
    q=evaluate(src,z,m,o,disjoint).sort_values('R2',ascending=False,kind='stable')
    candidates=q[q.R2.gt(.2)&q.reason.eq('low_R2')]
    q.loc[candidates.index,'reason']='lower_platform'
    ix=candidates.drop_duplicates('protein').set_index('protein').model.to_dict()
    issue={}
    if ref and ix:
        for k in list(ix):
            if k in ref or m[list(ref)].corrwith(m[k]).abs().max()>.5:issue[k]='overlap_primary';del ix[k]
    names=sorted(ix)
    if len(names)>1:
        x=m[names]
        if o.engine=='R':
            x.to_csv(tmp/'cor.tsv',sep='\t',index=False,na_rep='NA')
            subprocess.run(rcmd()+[str(st.R),'prune',str(tmp/'cor.tsv'),str(tmp/'pruned')],check=True)
            removed=(tmp/'pruned').read_text().splitlines()
        else:
            C=x.corr().abs();np.fill_diagonal(C.values,0)
            removed=[]
            while C.size and C.max().max()>.5:
                i,j=np.unravel_index(np.nanargmax(C.to_numpy()),C.shape)
                k=C.columns[i if C.iloc[:,i].mean()>C.iloc[:,j].mean() else j]
                removed.append(k);C=C.drop(index=k,columns=k)
        for k in removed:issue[k]='correlated';del ix[k]
    for k,j in candidates.drop_duplicates('protein').set_index('protein').model.items():
        q.loc[q.model.eq(j),'reason']=issue.get(k,'selected')
    return {k:ix[k] for k in sorted(ix)},q

def impute(o,d,x,names):
    from sklearn.ensemble import RandomForestRegressor
    if not names:return pd.DataFrame(index=d.index)
    raw=x.loc[d.index,names].copy()
    if o.impute=='provided':
        z=readwide(locate(o,'imputed')).reindex(d.index);z.columns=z.columns.str.upper()
        raw=raw.fillna(z[names])
        if raw.isna().any().any():raise ValueError('Incomplete imputation')
    elif o.impute=='median':raw=raw.fillna(raw.median())
    elif o.impute=='forest' and raw.isna().any().any():
        # Fit on up to 10k array participants before ancestry filtering. Other assay columns
        # are auxiliary predictors only. Refit selected targets, never train on outcomes.
        full=x.fillna(x.median()).to_numpy(dtype=np.float32)
        ids=x.index.get_indexer(d.index)
        rng=np.random.default_rng(o.seed)
        tr=rng.choice(len(x),min(10000,len(x)),replace=False)
        for step in range(5):
            for k in sorted(names,key=lambda v:x[v].isna().sum()):
                j=x.columns.get_loc(k)
                missing=x[k].isna().to_numpy()
                if not missing[ids].any():continue
                fit=tr[~missing[tr]]
                cols=np.delete(np.arange(x.shape[1]),j)
                if not len(cols) or len(fit)<20:raise ValueError('Insufficient forest predictors')
                reg=RandomForestRegressor(n_estimators=100,max_features='sqrt',n_jobs=o.cores,random_state=o.seed+step)
                reg.fit(full[np.ix_(fit,cols)],full[fit,j])
                full[missing,j]=reg.predict(full[np.ix_(np.flatnonzero(missing),cols)])
        raw=pd.DataFrame(full[np.ix_(ids,x.columns.get_indexer(names))],columns=names,index=d.index)
    return raw

def panel_data(sel,scores,measured):
    p={}
    for key in ['raw','adjusted','pPGS']:p[key]=pd.DataFrame(index=measured.index)
    if not sel:return p
    use=measured[list(sel)].notna().all(axis=1)&scores[list(sel.values())].notna().all(axis=1)
    if use.sum()<30:raise ValueError('Insufficient common protein pPGS sample')
    for k,col in sel.items():
        y=st.std(measured.loc[use,k]);g=st.std(scores.loc[use,col])
        r=st.std(y-g*(g@y)/(g@g))
        if not np.isfinite(r).all() or abs(g@r/len(r))>1e-6:raise ValueError('Invalid adjustment '+k)
        for key,v in zip(p,[y,r,g]):p[key].loc[use,k]=v
    return p

def run(o,tmp,out):
    import pqtl_report as report
    notes=['YGB GRCh38 adaptation. Endpoint ascertainment and assay panels can differ from the publication.',
        'Assay screening and projection use the whole assay cohort as in the reference. Fig5 is internal validation.',
        'p_diff uses the authors’ unpaired denominator. p_paired is a sensitivity analysis.',
        'Engine '+o.engine+' | imputation '+o.impute+' | CV '+o.cv+' | B '+str(o.B)]
    if o.cmd=='r2':
        notes=[notes[0], 'R² only. Raw measurements, no disease endpoints. Pruning engine '+o.engine]
    d,x,sexqc=cohort(o,tmp,notes)
    scores,audit=read_scores(o,d,tmp)
    import pqtl_r2 as rc
    measured=x.loc[d.index]
    cojo,inventory=rc.cojo(o.cojo_root,measured,o.cores,o.proteins)
    import replication
    inventory=replication.coverage(o,inventory)
    if cojo is not None:
        scores['COJO']=cojo
        notes.append('COJO was computed from YGB protein GWAS. Discovery overlap is possible. R² is apparent.')
    if o.proteins:
        scores={s:t.loc[:,[k for k in t if k.split('@')[0].upper() in o.proteins]] for s,t in scores.items()}
        scores={s:t for s,t in scores.items() if t.shape[1]}
    disjoint=d.index.isin(readwide(o.disjoint_ids).index) if o.disjoint_ids else None
    if disjoint is not None and disjoint.sum()<o.min_pairs:raise ValueError('Insufficient disjoint IDs')
    sources=['OmicsPred','OOF','COJO']
    # Preserve the published table labels while recording the literal CLI value in options.
    main = 'COJO' if o.primary == 'cojo' else o.primary
    if main == 'auto':
        main = next((s for s in sources if s in scores), 'OmicsPred')
    if o.primary!='auto' and main not in scores:
        if len(inventory):report.workbook(o.out/'R2_failed.xlsx',{'COJO_files':inventory})
        raise ValueError('Unavailable primary source '+main+' under '+str(o.cojo_root)+' or '+str(o.inputs))
    selections={};audits=[]
    for s in sources+['FinnGen']:
        selections[s],table=select(s,scores.get(s),measured,selections.get(main,{}) if s=='FinnGen' else {},o,tmp,disjoint)
        if not table.empty:audits.append(table)
    sel=selections[main];fg=selections['FinnGen']
    qc=pd.concat(audits,ignore_index=True) if audits else pd.DataFrame()
    notes.append('Primary source '+main+('. Exploratory same-cohort analysis.' if main=='COJO' else '.'))
    if not sel:notes.append('No eligible primary scores. FinnGen overlap with primary panel cannot be checked.')
    if not fg:notes.append('No eligible independent FinnGen scores for Fig6.')
    notes.append(f'Selected {len(sel)} primary and {len(fg)} FinnGen proteins. Never force 94 or 7.')
    sheets={}
    if len(qc):
        sheets=rc.export(o,out,qc,inventory,audit,notes,main)
        matched=replication.same_ids(scores,measured,disjoint)
        if len(matched):
            matched.to_csv(out/(('Subset_' if o.proteins else '')+'R2.shared.tsv'),sep='\t',index=False)
            sheets['Matched_IDs']=matched
            report.workbook(out/(('Subset_' if o.proteins else '')+'R2.xlsx'),sheets)
        if not qc.R2.notna().any():
            report.workbook(o.out/'R2_failed.xlsx',sheets)
            raise ValueError('No protein score is estimable. Check R2_failed.xlsx, #IID and protein names.')
    if sheets:
        rec=dict(status='protein_R2',primary_source=main,options=vars(o),notes=notes,models=len(qc),selected=len(sel))
        (out/(('Subset_' if o.proteins else '')+'R2.json')).write_text(json.dumps(rec,indent=2,default=str))
    if o.cmd=='r2':
        if not sheets:raise ValueError('No matched protein scores. Check --cojo-root and --inputs.')
        return True
    # Avoid mixing R2 from a new panel with a previously completed run.
    if sheets and not (o.out/'run.json').is_file():
        for f in out.glob('R2.*'):
            shutil.copyfile(f,tmp/'publishing')
            (tmp/'publishing').replace(o.out/f.name)
    ys,counts=outcomes(d,o)
    g=endpoint_scores(o,d,notes)
    if not scores and not g:raise ValueError('Missing protein scores and trait scores. Run check.')
    print('Endpoint CSx association scan',len(g),flush=True)
    links=st.bridge(d,measured,g,o.cores)
    axes,special=exposure_data(d,o)
    if not locate(o,'exposures'):notes.append('Fig4 uses YGB baseline fields. Full external exposome file absent.')
    print('Primary source',main,'retained',len(sel),'proteins',flush=True)
    z=impute(o,d,x,sorted(set(sel)|set(fg)))
    books={}
    primary=panel_data(sel,scores.get(main),z)
    independent=panel_data(fg,scores.get('FinnGen'),z)
    def vector(panel,k,include=True):
        return {a:t[k].to_numpy() for a,t in panel.items() if include or a!='pPGS'}
    def scan(panel):
        tests=[];controls=[]
        for y in o.traits:
            continuous=y in CONT
            v=st.std(ys[y]) if continuous else ys[y].to_numpy()
            for k in panel['raw']:
                row=st.compare_models(d,v,not continuous,vector(panel,k),y,k)
                (controls if continuous else tests).append(row)
        a=st.finish(tests)
        return {'Plotted':a[a.selected] if len(a) else a,'All_pairs':a,'Enrichment':st.enrichment(a),
                'Quantitative_controls':st.finish(controls)}
    books[2]=scan(primary)
    books[6]=scan(independent)
    rows=[];anchor=[]
    for y,k in [('ckd','CCL15'),('ad','MAN2B2')]:
        if y not in ys or k not in sel:
            notes.append('Missing example '+y+' / '+k)
            continue
        models=vector(primary,k)
        if y=='ad':
            a=scores.get('ADfiltered') if main=='OmicsPred' else None
            key=sel[k]
            if a is not None and (key in a or k in a):
                v=a[key if key in a else k]
                u=v.notna()&primary['raw'][k].notna()
                if u.sum()>=30:
                    h=st.std(v[u]);b=primary['raw'].loc[u,k].values
                    if np.isfinite(h).all() and np.std(b-h*(h@b)/(h@h))>1e-10:
                        value=np.full(len(d),np.nan);value[u]=st.std(b-h*(h@b)/(h@h))
                        models['ADfiltered']=value
            if 'ADfiltered' not in models:notes.append('No matched AD-filtered MAN2B2 pPGS. Supply ADfiltered or --ad-gwas with raw weights.')
        r=st.compare_models(d,ys[y].values,True,models,y,k)
        for key in models:
            rows.append(report.or_row(r,key))
        if y=='ckd':anchor.extend(rows[-3:])
    books[3]={'Examples':pd.DataFrame(rows)}
    print('Exposome scan',len(axes),flush=True)
    a=st.finish([st.compare_models(d,v,binary,vector(primary,k,False),h,k)
        for h,(v,binary) in axes.items() for k in sel])
    examples=[]
    if 'CCL15' in sel:
        for h,v in special.items():
            r=st.compare_models(d,v.values,True,vector(primary,'CCL15',False),h,'CCL15')
            for key in ('raw','adjusted'):
                row=report.or_row(r,key)
                if h!='drinking':examples.append(row)
                if h in ('tobacco','current_status'):anchor.append(row)
            if h in ('tobacco','current_status') and 'ckd' in ys:
                smoke=v.where(primary['raw']['CCL15'].notna())
                r=st.compare_models(d,ys['ckd'].values,True,{'smoking':smoke.values},'ckd',h)
                anchor.append(report.or_row(r,'smoking'))
    books[4]={'Plotted':a[a.selected] if len(a) else a,'CCL15':pd.DataFrame(examples),
              'Triangle':pd.DataFrame(anchor),'All_pairs':a,'Enrichment':st.enrichment(a)}
    result=[];features=[]
    if sel:
        usable=primary['raw'].notna().all(axis=1)
        for i,y in enumerate(o.traits,1):
            if y in CONT:continue
            print('Fig5',y,flush=True)
            row,coef=st.lasso(d,ys[y].where(usable),primary,i,o,tmp)
            result.append(dict(endpoint=y,**row))
            if len(coef):coef.insert(0,'endpoint',y);features.append(coef)
    perf=pd.DataFrame(result)
    if 'p_one_sided' in perf:perf['q_one_sided']=st.bh(perf.p_one_sided)
    books[5]={'Performance':perf,'Features':pd.concat(features,ignore_index=True) if features else pd.DataFrame()}
    complete=bool(main=='OmicsPred' and sel and fg and sexqc and len(rows)==7 and len(examples)==8 and len(anchor)==6 and
        len(g)==len(o.traits) and o.engine=='R' and locate(o,'exposures') and
        o.impute in ('provided','forest') and len(perf) and 'auc_raw' in perf and
        len(books[2]['All_pairs']) and len(books[6]['All_pairs']) and len(a) and
        perf[['auc_raw','auc_adjusted']].notna().all(axis=1).any() and
        books[3]['Examples'].OR.notna().all() and books[4]['CCL15'].OR.notna().all() and
        books[4]['Triangle'].OR.notna().all() and len(links) and
        books[2]['All_pairs'].status.eq('ok').any() and books[6]['All_pairs'].status.eq('ok').any())
    status=main+'_'+('covered_adaptation' if complete else 'partial_adaptation')
    if o.engine=='python':notes.append('Python selection and pruning are sensitivity methods only, different from stabs/caret.')
    if o.impute=='forest':notes.append('Five forest passes on selected targets. This is an approximation to the original full matrix imputation.')
    if not sel:notes.append('For Fig2–5 provide external OmicsPred scores or a weights manifest. Endpoint CSx cannot replace pPGS.')
    def summary(n):
        tab=books[n]['All_pairs']
        rows=[]
        if len(tab):
            for name,group in [('all',tab)]+list(tab.groupby('endpoint')):
                use=group[group.selected & group.z_raw.notna() & group.z_adjusted.notna()]
                rows.append(dict(figure=n,endpoint=name,attempted=len(group),estimable=(group.status=='ok').sum(),
                    selected=len(use),larger_abs_z=(use.z_adjusted.abs()>use.z_raw.abs()).sum(),
                    changed=(use.p_diff<.05).sum(),larger_changed=use.stronger.sum(),
                    median_sample_reduction=(1-use.R_raw_over_adjusted_sq).median()))
        return pd.DataFrame(rows)
    for n in (2,4,6):books[n]['Summary']=summary(n)
    if 'p_one_sided' in perf:
        books[5]['Summary']=pd.DataFrame([dict(attempted=len(perf),paired=perf.delta_auc.count(),
            higher=(perf.delta_auc>0).sum(),nominal_gain=(perf.p_one_sided<.05).sum(),
            FDR_gain=(perf.q_one_sided<.05).sum(),median_delta_AUC=perf.delta_auc.median())])
    notes.extend(['Fig2/4/6 summaries count larger absolute z among FDR-selected pairs. Sample reduction is 1 − squared z ratio.',
           'Original publication benchmarks only (different outcomes): 94 primary, 37 diseases, 1,312 selected, 95/96 stronger among changed pairs, 7 FinnGen, 59 selected. DOI 10.1038/s41588-026-02822-5.'])
    manifest=dict(status=status,primary_source=main,notes=notes,options=vars(o),source_commit='8f0c7545a3c312c7c45daa68b811f65cc1c70b4c',
                  primary=len(sel),independent=len(fg),completed=datetime.datetime.now(datetime.timezone.utc).isoformat())
    meta=pd.DataFrame({'Analysis record':[status]+notes})
    all_sheets={'Readme':meta,'Cohorts':counts,'Protein_QC':qc,'Weight_QC':audit,'Trait_PGS_protein':links}
    if sheets:
        for name in ['Summary','Comparison','COJO_files']:all_sheets['R2_'+name]=sheets[name]
    for num,tables in books.items():
        report.plot(num,tables,out,status)
        report.workbook(out/f'Fig{num}.xlsx',{'Readme':meta,**tables,'Cohorts':counts,'Protein_QC':qc,'Weight_QC':audit})
        all_sheets.update({f'Fig{num}_{k}':v for k,v in tables.items()})
    highlights=replication.make(out,qc,books[2]['All_pairs'],main,status,books[3]['Examples'])
    report.workbook(out/'Replication.xlsx',highlights)
    all_sheets.update({'Repl_'+k:v for k,v in highlights.items()})
    if 'Local_cases' in highlights:
        report.workbook(out/'Fig3.xlsx',{'Readme':meta,**books[3],'Local_cases':highlights['Local_cases'],
                         'Rules':highlights['Rules'],'Cohorts':counts,'Protein_QC':qc,'Weight_QC':audit})
    report.workbook(out/'Fig2-6.xlsx',all_sheets)
    links.to_csv(out/'PGS_protein.tsv.gz',sep='\t',index=False)
    (out/'run.json').write_text(json.dumps(manifest,indent=2,default=str))
    return complete

def execute(o):
    load_modules()
    if o.cmd=='check':return check(o)
    o.out.mkdir(parents=True,exist_ok=True)
    with publication_lock(o.analysis_root,'le8','1.pQTL'):
        with tempfile.TemporaryDirectory(dir=o.out,prefix='.work-') as t:
            tmp=Path(t);out=tmp/'release';out.mkdir()
            if o.cmd=='plot':
                import replication
                replication.refresh(o.out,out)
                for f in out.iterdir():f.replace(o.out/f.name)
                return
            ok=run(o,tmp,out)
            dest=o.out;prefix=''
            if not ok and (o.strict or ((dest/'run.json').is_file() and json.loads((dest/'run.json').read_text()).get('status','').endswith('covered_adaptation'))):
                prefix='partial_'
            for f in sorted(out.iterdir(),key=lambda x:x.name=='run.json'):f.replace(dest/(prefix+f.name))
            print('Results:',dest,'coverage:', 'covered' if ok else 'partial, see '+prefix+'run.json')
            if not ok and o.strict:raise SystemExit(3)

if __name__=='__main__':execute(options())
