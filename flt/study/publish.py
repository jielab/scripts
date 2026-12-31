"""Build the article figures and tables using only the selected run, or replot an explicit archive."""
import os,sys,json,subprocess,shutil,tempfile,zipfile,datetime,argparse,fcntl
from pathlib import Path
import pandas as pd
import numpy as np
sys.path.insert(1,str(Path(__file__).resolve().parents[1]/'f'))
from preparations import table_one, label as display_label
here=Path(__file__).resolve().parent
code=here.parent
def read(p):return json.loads(p.read_text())
def source(a,base,r,tmp):
    import collect
    from people import years
    root=a.dir_output
    active=read(root/'main/active.json')
    env=read(Path(active['plan']))['env']
    study=root/'main/nhb'
    if read(study/'run.json')['generation']!=active['run'] or active['run']!=a.generation or read(root/'paper/main/FLT_manifest.json')['generation']!=a.generation:
        raise ValueError('Mixed generations. Use both run commands on the same FLT project.')
    os.environ.update({k:str(v) for k,v in env.items() if k.startswith('FLT_') and v})
    os.environ['FLT_TABLES_ONLY']='1'
    # Use the launcher selected by f/entry.sh. Re-entering the wrapper would recurse locally.
    if not os.environ.get('FLT_RSCRIPT'):
        os.environ['FLT_RSCRIPT']=os.environ.get('WORKFLOW_RSCRIPT') or 'Rscript'
    os.environ['WORKFLOW_CORES']=str(a.cores)
    ygb=Path(env['FLT_YGB'])
    geno=a.geno or Path(os.environ.get('FLT_GENO',str(Path(os.environ.get('DIR_GEN','/work/sph-huangj/data/gen'))/'ygb/38/imp')))
    ld=Path(env.get('FLT_LDSC_REF') or Path(env['FLT_LDREF'])/'ldsc/hm3')
    # Run independently to avoid mixing the two people's data adapters.
    cmd=[sys.executable,code/'nhb/run.py','--submit','local','--dir-output',root,'--ygb',ygb,'--geno',geno,'--ld',ld,'--cores',str(a.cores),'--joint-items','required','--out',tmp/'focus']
    subprocess.run(cmd,check=True)
    collect.archive(root,base,tmp/'focus')
    a.ygb=ygb;a.cohort=None;a.fields=[]
    if not (ygb/'rap/vip.tab.gz').exists():raise FileNotFoundError(ygb/'rap/vip.tab.gz')
    years(a,tmp,r)
    subprocess.run(['bash',code/'f/r_runtime.sh','--vanilla',here/'profiles.R',ygb,env['FLT_PREP'],tmp/'ratings.tsv',base/'xian'],check=True)
    collect.mr(study,base)
    collect.tracks(study,base)
    collect.loci(study,base,env)
    collect.region(study,base,env,tmp)
    shutil.copyfile(study/'run.json',base/'run.json')
    (base/'run.json').chmod(0o600)
    if active!=read(root/'main/active.json'):raise RuntimeError('Run changed during export')

def workbook(pub):
    from openpyxl import Workbook
    from openpyxl.styles import Font,PatternFill,Alignment
    from openpyxl.utils import get_column_letter
    from analysis import I,D,X
    r=pub/'Results';res=lambda k:pd.read_csv(r/(k+'.csv'))
    d=I('D33').set_index('contrast')
    main=table_one(I('rating_rg'),I('D12'))
    main.to_csv(r/'Table1.csv',index=False)
    book=Workbook();book.remove(book.active)
    def tab(title,*frames):
        ws=book.create_sheet(title)
        ws.freeze_panes='B2';ws.sheet_view.showGridLines=False
        sizes={}
        for frame in frames:
            if ws.max_row>1:ws.append([])
            frame=frame.copy()
            ws.append([display_label(c) for c in frame.columns])
            h=ws.max_row
            for row in frame.itertuples(index=False,name=None):
                ws.append([None if pd.isna(x) else display_label(x) for x in row])
            for row in ws.iter_rows(min_row=h,max_row=ws.max_row):
                for c in row:
                    if c.data_type=='f':c.data_type='s'
                    c.font=Font(name='Times New Roman',size=10,bold=c.row==h)
                    if c.row==h:c.fill=PatternFill('solid',fgColor='DBE7EF')
                    if isinstance(c.value,float):c.number_format='0.000E+00' if 0<abs(c.value)<.001 else '0.0000'
                    sizes[c.column]=max(sizes.get(c.column,13),min(56,len(str(c.value))+3))
        for k,v in sizes.items():ws.column_dimensions[get_column_letter(k)].width=v
    tab('Table 1',pd.DataFrame(main))
    tab('S01 Measures',I('D12'),I('fields'),I('six_panel'))
    tab('S02 Marginal fits',I('rating_rg'),I('D15'),I('D16'),I('D17'))
    tab('S03 Preference',d[d.model=='education'].reset_index())
    tab('S04 Reconstructed',d[d.model=='items'].reset_index(),I('D35'))
    tab('S05 Components',d[d.model=='component'].reset_index())
    tab('S06 Six traits',D('six_estimates'),D('genetic_36'))
    tab('S07 Ratings',I('D03'),I('D04'))
    tab('S08 WebQ',I('D06'),res('WebQ'))
    tab('S09 Decomposition',D('decomposition'),D('sugar_strata'),D('interaction'),D('day_sensitivity'))
    tab('S10 Behaviours',I('behaviour'))
    tab('S11 Paired slopes',D('task_slopes'))
    tab('S12 Instruments',I('D19'),I('D20'),I('D01').query("outcome=='edu' and food in ['G738','G855']"))
    tab('S13 Reform',I('D09'))
    tab('S14 Variants',I('leads'),I('variant_qc'),I('variants'),I('odor_genotypes'))
    tab('S15 Interaction',res('Preparation_interactions'))
    tab('S16 Bidirectional MR',X(3),res('Schooling_instruments'))
    tab('S17 Shared signals',X(17),res('Loci_sensitivity'),res('Matched_significant_markers'))
    tab('S18 Region',X(23)[X(23).SNP.isin(['rs6452792','rs10061788','rs72771860'])],res('Alleles_U_minus_S'))
    tab('Screen',I('D01'));tab('Ranks',res('Ranks'));tab('Partial',res('Partial_U_minus_S'))
    for n,lab in [(10,'Intake'),(11,'Diet'),(12,'Traits'),(18,'Loci'),(19,'Catalog'),(20,'Mapping'),(21,'Evidence'),(22,'SMR'),(25,'MAGMA'),(26,'Enrichment'),(27,'GTEx')]:tab(lab,X(n))
    for k in ['Years_as_outcome','Years_models','Years_paired','Years_profile','Years_QC']:
        if (r/(k+'.csv')).exists():tab(k,res(k))
    if (pub/'Data/input/MRlap.csv').exists():tab('MRlap 36',I('MRlap'))
    for k in ['behaviour_degree','variants_degree']:
        if (pub/'Data/input'/(k+'.csv')).is_file():tab(k,I(k))
    if (r/'MR_U_minus_S.csv').exists():tab('MR U minus S',res('MR_U_minus_S'))
    if (r/'MRlap_U_minus_S.csv').exists():tab('MRlap U minus S',res('MRlap_U_minus_S'))
    tab('Coverage',res('Coverage'))
    book.save(pub/'FLT_Tables.xlsx')

def publish(pub,a):
    base=pub/'Data';r=pub/'Results'
    os.environ['FLT_RENDER_INPUT']=str(base)
    subprocess.run([sys.executable,here/'data/reproduce.py'],check=True)
    from analysis import additional,I,X
    additional(r)
    from draw import draw
    draw(pub,['pdf','png']+(['svg'] if a.svg else []),a.dpi)
    names=['Fig'+str(k) for k in range(1,6)]+['FigS'+str(k) for k in range(1,8)]+['Graphical_Abstract']
    for e in ['pdf','png']+(['svg'] if a.svg else []):
        if set(p.stem for p in (pub/'Figures').glob('*.'+e))!=set(names):raise ValueError('Missing or extra figures')
    h=I('D16').query("method=='hdl' and status=='ok' and trait1 in ['G741','G740','G738','G858','G857','G855']")
    screen=I('F2_S1_S2_screen')
    hd=len(h)+screen[screen.food.isin(['G741','G740','G738','G858','G857','G855'])][['Coghdl','NonCoghdl']].notna().sum().sum()
    live=(base/'run.json').exists()
    status='current run' if live else 'explicit historical archive'
    rows=[('1a–c','LDSC',len(screen),182),('1d','Traits',len(X(12)),138),('2a','Years of education',len(pd.read_csv(r/'Years_as_outcome.csv').query("model=='YGB' and status=='ok'")) if (r/'Years_as_outcome.csv').exists() else 0,8),
          ('2b','WebQ',len(pd.read_csv(r/'WebQ.csv')),6),('2c–d','Intake and diet',len(X(10))+len(X(11)),184),('3b–d','Genetic tests',len(I('D33')),24),
          ('3a','LDSC',len(I('rating_rg')),18),('3a','HDL',int(hd),18),('4a–c','MR planned rows',len(X(3)),36),
          ('4d','Schooling instruments',len(pd.read_csv(r/'Schooling_instruments.csv')),2),('5a, S6a','PLACO+ scans',len(X(17)),6),('5b, S6c','Mapped genes',len(X(20)),None),('5c','Regional markers',len(X(23)),None),('5d','Allele coefficients',len(X(24)),16),
          ('S1','LDSC across outcomes',int(I('D01').rg.notna().sum()),182*I('D01').outcome.nunique()),('S2','Conditional fits',len(X(15)),18),('S3','Recall cells',len(I('D06')),12),('S4','Task comparisons',len(pd.read_csv(base/'derived/task_slopes.csv')),4),
          ('S5','Genotype associations',len(I('variants')),None),('S7','GTEx tests',len(X(27)),258)]
    if live:
        if not (I('behaviour').exposure.eq('edu').any() and I('variants').outcome.eq('edu').any()):
            raise ValueError('Integrated behavioural and genotype models require YGB years.')
        l=I('MRlap')
        rows.append(('S16','MR estimable directions',int(X(3).Beta.notna().sum()),36))
        rows.append(('S16','MRlap estimable directions',sum(l.status=='ok'),36))
        for k,v in read(base/'run.json')['smr'].items():rows.append(('S6c',k+' SMR '+v,len(set(v.split())&{'eQTLGen','Whole_Blood','BrainMeta_Cortex'}),3))
    a0=pd.DataFrame(rows,columns=['Display','Analysis','Observed','Planned'])
    a0['Status']=np.where(a0.Planned.isna(),'count',np.where(a0.Observed.eq(a0.Planned),'ok','review'))
    a0.to_csv(r/'Coverage.csv',index=False)
    (r/'STATUS.txt').write_text(status+'\n'+('Offline LD clumping and gene mapping, local MAGMA and MSigDB over-representation. No website results imported.\n' if live else 'Archived FUMA and Metascape results. Fig. 2a shows task effects, not new YGB schooling estimates.\n')+a0.to_string(index=False)+'\n')
    workbook(pub)
    for folder in (r,base):
        for p in folder.rglob('*.csv'):
            if set(pd.read_csv(p,nrows=0).columns.str.lower())&{'eid','iid','fid','participant_id'}:raise ValueError('Private record refused: '+p.name)
    with zipfile.ZipFile(pub/'FLT_results.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(pub.rglob('*')):
            if p.is_file() and p.suffix not in ['.zip','.svg'] and not (p.parent.name=='Figures' and p.suffix=='.png'):z.write(p,p.relative_to(pub))
    print(a0.to_string(index=False))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dir-output',type=Path,default=Path(os.environ.get('ANALYSIS_ROOT','/work/sph-huangj/analysis'))/'flt')
    parser.add_argument('--redraw',action='store_true')
    parser.add_argument('--source',type=Path,help='Explicit previously exported FLT_results.zip for redraw only')
    parser.add_argument('--out',type=Path);parser.add_argument('--geno',type=Path)
    parser.add_argument('--generation');parser.add_argument('--cores',type=int,default=8)
    parser.add_argument('--dpi',type=int,default=420);parser.add_argument('--svg',action='store_true')
    a=parser.parse_args()
    if not a.redraw and not a.generation:parser.error('Use ./flt.paper.sh run')
    if not __debug__ or not 90<=a.dpi<=900:parser.error('Use standard Python and 90–900 dpi')
    if a.source and not a.redraw:parser.error('Archive input only on explicit redraw')
    os.umask(0o077)
    a.dir_output=a.dir_output.resolve()
    paper=a.dir_output/'paper'
    dest=(a.out or (paper/('redraw' if a.redraw else 'nhb'))).absolute()
    if dest.is_symlink() or (dest.exists() and not (dest/'.article').is_file()):raise ValueError('Select a new destination: '+str(dest))
    dest.parent.mkdir(parents=True,exist_ok=True)
    with (dest.parent/('.'+dest.name+'.lock')).open('a') as lock,tempfile.TemporaryDirectory(dir=dest.parent,prefix='.nhb-') as tmp:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        pub=Path(tmp)/'pub';r=pub/'Results';base=pub/'Data'
        for p in (r,base/'input',base/'tracks',base/'xian'):p.mkdir(parents=True)
        if a.redraw:
            archive=a.source or paper/'nhb/FLT_results.zip'
            with zipfile.ZipFile(archive) as z:
                for n in z.namelist():
                    if n.startswith(('Data/input/','Data/xian/','Data/tracks/','Results/Years_')) or n=='Data/run.json':
                        if '..' in Path(n).parts:raise ValueError(n)
                        z.extract(n,pub)
        else:source(a,base,r,Path(tmp))
        publish(pub,a)
        if not a.redraw and read(a.dir_output/'main/active.json')['run']!=a.generation:raise ValueError('Active run changed')
        (pub/'.article').touch()
        old=dest.with_name(dest.name+'.previous.'+datetime.datetime.now().strftime('%Y%m%d%H%M%S%f'))
        if dest.exists():dest.rename(old)
        try:pub.rename(dest)
        except BaseException:
            if old.exists():old.rename(dest)
            raise
        print('Published',dest/'FLT_results.zip',flush=True)
if __name__=='__main__':main()
