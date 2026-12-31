"""Focused NonCog follow-up. Reuse the archived marginal study, never old participant fits."""
import os,sys,shutil,tempfile,shlex,json,subprocess,zipfile,tarfile,argparse,fcntl,gzip
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(1,str(ROOT/'paper'))
import pandas as pd
import numpy as np
import people,loci,joint,contrast_audit
home=Path('/work/sph-huangj')
def env(k,d):return Path(os.environ.get(k) or d)
def args():
    p=argparse.ArgumentParser(description=__doc__)
    path=lambda name,default=None,**kw:p.add_argument('--'+name,type=Path,default=default,**kw)
    path('dir-output',env('ANALYSIS_ROOT',home/'analysis')/'flt')
    path('source');path('out')
    path('ygb',env('FLT_YGB',env('DIR_YGB',home/'phe/ygb')))
    path('geno',env('DIR_GEN',home/'data/gen')/'ygb/38/imp')
    g=env('DIR_GWAS',home/'data/gwas')
    path('food',env('FLT_EXPOSURE_COMMON',g/'flt/common'))
    path('edu',env('FLT_OUTCOME_COMMON',g/'main/common'))
    path('keep');path('fields',action='append');path('cohort')
    path('ld');path('scratch')
    p.add_argument('--plink2',default=os.getenv('PLINK2_BIN') or os.getenv('PLINK2') or shutil.which('plink2') or str(home/'software/bin/plink2'))
    p.add_argument('--submit',choices=['auto','local','hpc'],default='auto')
    p.add_argument('--queue',default='38')
    p.add_argument('--cores',type=int,default=8)
    p.add_argument('--figures-only',action='store_true',help='Reproduce submission figures and paired tests from the two complete exports. No raw data.')
    p.add_argument('--dpi',type=int)
    p.add_argument('--plan-only','--dry-run',action='store_true')
    p.add_argument('--summary-only',action='store_true')
    p.add_argument('--remunge',action='store_true')
    p.add_argument('--joint-items',choices=['required','auto','off'],default='auto')
    p.add_argument('--skip-genetics',action='store_true')
    a=p.parse_args()
    if a.dpi is None:a.dpi=420 if a.figures_only else 400
    if not 1<=a.cores<=64 or not 60<=a.dpi<=800:p.error('Check cores and dpi')
    for key in ['dir_output','ygb','geno','food','edu','scratch','ld','keep','cohort']:
        if getattr(a,key) is not None:setattr(a,key,getattr(a,key).expanduser().resolve())
    if a.fields:a.fields=[f.expanduser().resolve() for f in a.fields]
    if '/' in a.plink2:a.plink2=str(Path(a.plink2).expanduser().resolve())
    if a.figures_only and (a.summary_only or a.skip_genetics or a.remunge or a.out or a.source or a.joint_items!='auto'):
        p.error('For --figures-only use --dir-output DIR with paper/main and paper/noncog. No analysis or path overrides.')
    a.source=(a.source or a.dir_output/'paper/main').resolve()
    stem='noncog_figures' if a.figures_only else ('noncog_preview' if a.summary_only else 'noncog')
    a.out=(a.out or a.dir_output/'paper'/stem).resolve()
    if a.figures_only and a.out.parent!=(a.dir_output/'paper').resolve():
        p.error('The figures directory must be a direct child of the paper directory.')
    if a.figures_only and a.out!=(a.dir_output/'paper').resolve()/'noncog_figures':
        p.error('Refusing a linked figures destination.')
    if a.out in [a.source,*a.source.parents] or a.source in a.out.parents:p.error('Use a separate output folder')
    if not a.ld and not a.figures_only:
        paths=[env('FLT_LDSC_REF','/absent/ldsc')] + [Path(z)/'ldsc/hm3' for z in
          [os.getenv('FLT_LDREF'),os.getenv('DIR_LD'),home/'data/LD',home/'data/ldref',home/'data/ld',home/'files/ldref'] if z]
        a.ld=next((z for z in paths if z.is_dir()),None)
    return a

def rcall(script,*parts):
    run=os.getenv('FLT_RSCRIPT') or os.getenv('WORKFLOW_RSCRIPT') or 'Rscript'
    if Path(run).name=='R':run=str(Path(run).with_name('Rscript'))
    cmd=(['bash'] if run.endswith('.sh') else [])+[run,str((ROOT/'nhb'/script).resolve()),*map(str,parts)]
    e=os.environ.copy();e.setdefault('FLT_R_LIBRARY',str(env('DIR_SOFTWARE',home/'software')/'flt/R-library'))
    subprocess.run(cmd,env=e,check=True)

def summary(src,out):
    book=src/'Supplementary_Tables.xlsx'
    contrast_audit.analyse(src/'Source_Data.zip',out/'audit',book if book.exists() else None)
    with zipfile.ZipFile(src/'Source_Data.zip') as z:
        d=pd.read_csv(z.open('D16_method_comparison.csv'))
        q=pd.read_csv(z.open('D33_joint_genetics.csv')).set_index('contrast')
    def take(x,t):
        x=x[(x.method=='ldsc') & x.trait1.isin(loci.TRAITS[2:]) & x.status.eq('ok')].copy()
        if len(x)!=6 or x.trait1.nunique()!=6 or not x.trait2.eq(t).all():raise ValueError('Incorrect component input '+t)
        # D16 has already been oriented by the main workflow. Component files are raw.
        if t!='edu':x.loc[x.trait1.isin(['G738','G855']),'rg']*=-1
        for k,drink in [('G738','coffee'),('G855','tea')]:
            if not np.isclose(x.loc[x.trait1==k,'rg'].item(),q.loc[drink+'_'+('EA' if t=='edu' else t),'estimate'],atol=.02):
                raise ValueError('Difference-GWAS direction or release mismatch in '+t)
        if t=='edu':x['h2_out']=np.nan;x['h2_out_se']=np.nan
        return x[['trait1','trait2','rg','rg_se','rg_p','h2_out','h2_out_se']]
    chunks=[take(d,'edu')]
    with tarfile.open(src/'flt_sweet_edu.tar.gz') as z:
        for k in ['Cog','NonCog']:
            chunks.append(take(pd.read_csv(z.extractfile('genetics/components/'+k+'-pairs.csv')),k))
    s=pd.concat(chunks,ignore_index=True)
    s['lower']=s.rg-1.959964*s.rg_se;s['upper']=s.rg+1.959964*s.rg_se
    s.to_csv(out/'rating_rg.csv',index=False)
    from people import holm
    x=s.query("trait2=='NonCog' and trait1 not in ['G738','G855']").set_index('trait1')
    y=s.query("trait2=='Cog'").set_index('trait1').loc[x.index]
    delta=x.rg-y.rg;bound=x.rg_se+y.rg_se
    from scipy.stats import norm
    b=pd.DataFrame(dict(nonCog_minus_Cog=delta,se_upper=bound,lower=delta-1.959964*bound,
                        upper=delta+1.959964*bound,p=2*norm.sf(np.abs(delta/bound))))
    holm(b).to_csv(out/'conservative_items.csv')
    return q

def compute(a,tmp,out):
    print('[1/4] Checking marginal covariance matrices and rating directions',flush=True)
    q=summary(a.source,out)
    st=dict(aggregate='verified',gwas_adjustments=[],six='not_run',behaviour='not_run',variants={'status':'not_run'})
    if not a.summary_only:
        print('[2/4] Joint item tests',flush=True)
        st['six']=joint.six(a,tmp,out,rcall,loci.files(a))
        print('[3/4] YGB data and measured behaviour',flush=True)
        df=people.cohort(a,tmp,out,rcall)
        missing=people.behaviour(df,out)
        st['behaviour']='partial' if missing else 'ok'
        st['incomplete_behaviour_predictors']=missing
        if not a.skip_genetics:
            print('  Reading eight GWAS and matching dosages',flush=True)
            st['variants']=loci.analysis(a,df,tmp,out,loci.files(a))
        del df
    print('[4/4] Exporting aggregate results',flush=True)
    st['complete']=st['six']==st['behaviour']==st['variants']['status']=='ok' and not st['variants'].get('missing_leads')
    odor=out/'odor_genotypes.csv'
    st['odor_genotypes']=pd.read_csv(odor).status.to_list() if odor.exists() else 'not_available'
    st['complete']=st['complete'] and st['odor_genotypes']==['ok','ok']
    st['mode']='summary_only' if a.summary_only else 'individual'
    (out/'status.json').write_text(json.dumps(st,indent=2)+'\n')
    if os.getenv('FLT_TABLES_ONLY')=='1':
        if not st['complete']: raise RuntimeError('Incomplete YGB or six-trait results: '+str(st))
        return
    import figures
    figures.render(a.source,out,a.dpi)
    from openpyxl.styles import Font,PatternFill,Alignment
    with pd.ExcelWriter(out/'Supplementary_Tables.xlsx',engine='openpyxl') as book:
        guide=[('Stage',st['mode']),('Joint estimates','24 estimates checked against archived matrices'),
               ('Item comparisons','NonCog minus Cog. Conservative bounds use the sum of marginal standard errors.'),
               ('Six-trait comparison',st['six']),('Participant models',st['behaviour']),('Genotypes',st['variants']['status']),
               ('Missing analyses','No effect is assigned when a test is unavailable. Consult status.json.'),
               ('Scale','Positive coffee and tea differences favour the unsweetened version.'),
               ('Component definitions','Cog is test-linked. NonCog is residual genetic variation in educational attainment.'),
               ('Multiplicity','Holm adjustment is applied separately to the test families in the methods.')]
        pd.DataFrame(guide,columns=['Analysis','Description']).to_excel(book,sheet_name='Guide',index=False)
        for name in ['rating_rg','conservative_items','six_tests','behaviour','leads','GWAS_anchor_and_lead','variant_qc','variants','odor_genotypes','fields','six_panel']:
            if (out/(name+'.csv')).is_file():
                pd.read_csv(out/(name+'.csv')).to_excel(book,sheet_name=name,index=False)
        q.to_excel(book,sheet_name='GWAS_joint')
        for ws in book.sheets.values():
            ws.sheet_view.showGridLines=False
            for i,row in enumerate(ws.rows):
                for c in row:
                    if i==0:
                        c.font=Font(name='Calibri',color='FFFFFF',bold=True)
                        c.fill=PatternFill('solid',fgColor='163647')
                    elif i%2==1:c.fill=PatternFill('solid',fgColor='EBF5F4')
                    if i and isinstance(c.value,float):
                        c.number_format='0.000E+00' if c.value!=0 and abs(c.value)<.001 else '0.000000'
                    c.alignment=Alignment(vertical='center',wrap_text=ws.title=='Guide')
                ws.row_dimensions[i+1].height=30 if ws.title=='Guide' else 19
            ws.freeze_panes='B2';ws.auto_filter.ref=ws.dimensions
            for col in ws.columns:ws.column_dimensions[col[0].column_letter].width=min(40,max(13,max(len(str(c.value)) for c in col)+2))
        book.sheets['Guide'].column_dimensions['B'].width=86
    with zipfile.ZipFile(out/'Source_Data_NonCog.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.rglob('*')):
            if p.is_file() and p.suffix in ('.csv','.txt','.json'):z.write(p,p.relative_to(out))
    with zipfile.ZipFile(out/'NonCog_review.zip','w',zipfile.ZIP_DEFLATED) as z:
        for k in ['status.json','Supplementary_Tables.xlsx','Source_Data_NonCog.zip']:
            z.write(out/k,k)
        for p in sorted((out/'Figures').glob('*.pdf')):z.write(p,p.relative_to(out))
    print(json.dumps(st,indent=2))

def figures_from_archives(a,out):
    import plot
    archive=a.dir_output/'paper/noncog/Source_Data_NonCog.zip'
    plot.render(a.source,archive,out,a.dpi,None)
    if len(list((out/'Figures').glob('*.pdf')))!=10:
        raise ValueError('Expected ten publication figures')
    audit=json.loads((out/'Source_data/Audit.json').read_text())
    if audit['missing_info']:
        print('[QC] Imputation quality unavailable for',audit['missing_info'],'variants. Check the original imputation metadata.')
    with zipfile.ZipFile(out/'Figures_and_checks.zip','w',zipfile.ZIP_DEFLATED) as z:
        for folder in ['Source_data','Figures']:
            for f in sorted((out/folder).rglob('*')):
                if f.is_file():z.write(f,f.relative_to(out))

def main():
    a=args()
    if a.figures_only:
        archive=a.dir_output/'paper/noncog/Source_Data_NonCog.zip'
        print('Reproducing from',a.source,archive,'into',a.out)
        if not archive.is_file():raise FileNotFoundError(archive)
    else:print('Source',a.source,'\nOutput',a.out,'\nYGB',a.ygb,'\nPGEN',a.geno,'\nLD',a.ld,'\nQueue',a.queue,'slots',a.cores)
    if a.plan_only:
        for name in ('Source_Data.zip','flt_sweet_edu.tar.gz'):
            print(name,'present' if (a.source/name).exists() else 'not found')
        if not a.summary_only and not a.figures_only:
            print('GWAS',sum(p.is_file() for p in loci.files(a).values()),'of 8 files. PLINK 2',shutil.which(a.plink2))
            print('Autosomal PGEN files',sum((a.geno/('chr'+str(c)+'.pgen')).is_file() for c in range(1,23)))
            print('Covariates',bool(a.cohort or (a.ygb/'Rdata/all.rds').is_file()))
            seen=set()
            rap=a.ygb/'rap'
            for f in ([a.cohort] if a.cohort else [])+list(a.fields or [])+sorted(rap.glob('*.tab.gz'))+[env('FLT_RAW',rap/'raw/pheno.tab.gz')]:
                if f.is_file():
                    with (gzip.open if f.suffix=='.gz' else open)(f,'rt',encoding='utf-8-sig') as z:
                        cols=z.readline().strip().replace(chr(34),'').split(chr(9))
                    got=people.which(cols,set(people.FIELDS)-seen)
                    if got:print(f.name,' '.join(got.values()))
                    seen.update(got)
            if set(people.FIELDS)-seen:print('No matching raw header',sorted(set(people.FIELDS)-seen))
        return
    active=a.dir_output/'main/active.json';manifest=a.source/'FLT_manifest.json'
    if not a.figures_only and not a.summary_only and active.is_file() and manifest.is_file():
        first=json.loads(active.read_text()).get('run')
        second=json.loads(manifest.read_text()).get('generation')
        if first and second and first!=second:raise ValueError('Archive and active run differ. Regenerate paper/main for the current run first.')
    for name in ('Source_Data.zip','flt_sweet_edu.tar.gz'):
        if not (a.source/name).is_file():raise FileNotFoundError(a.source/name)
    if a.submit=='hpc' or (a.submit=='auto' and shutil.which('bsub') and not os.getenv('LSB_JOBID')):
        dest=a.dir_output/'paper/jobs';dest.mkdir(exist_ok=True,parents=True)
        cmd=[sys.executable,str(Path(__file__).resolve()),*sys.argv[1:],'--submit','local']
        script='#!/bin/bash\nset -euo pipefail\numask 077\ncd '+shlex.quote(os.getcwd())+'\nexec '+shlex.join(cmd)+'\n'
        subprocess.run(['bsub','-J','flt-noncog','-q',a.queue,'-n',str(a.cores),'-R','span[hosts=1]',
            '-oo',str(dest/'noncog-%J.out'),'-eo',str(dest/'noncog-%J.err')],input=script,text=True,check=True)
        return
    os.umask(0o077)
    a.out.parent.mkdir(parents=True,exist_ok=True)
    scratch=a.scratch or a.dir_output/'tmp'
    scratch.mkdir(parents=True,exist_ok=True)
    with (a.out.parent/('.'+a.out.name+'.lock')).open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        marker='.flt-figures' if a.figures_only else '.flt-focus'
        if a.out.exists() and not (a.out/marker).is_file():raise ValueError('Unmanaged destination '+str(a.out))
        with tempfile.TemporaryDirectory(dir=scratch,prefix='private-') as tmp, tempfile.TemporaryDirectory(dir=a.out.parent,prefix='.new-') as td:
            stage=Path(td)/'results';stage.mkdir()
            if a.figures_only:figures_from_archives(a,stage)
            else:compute(a,Path(tmp),stage)
            (stage/marker).touch()
            previous=Path(td)/'old'
            if a.out.exists():a.out.rename(previous)
            try:stage.rename(a.out)
            except BaseException:
                if previous.exists():previous.rename(a.out)
                raise
    print('Results published to',a.out)
if __name__=='__main__':main()
