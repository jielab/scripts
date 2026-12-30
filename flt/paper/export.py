"""Small publication tables, compressed extended results and the sweet/edu transfer."""
from pathlib import Path
import csv, json, tarfile, zipfile
import pandas as pd
import numpy as np
from openpyxl import Workbook, load_workbook
from openpyxl.cell import WriteOnlyCell
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

F = ['G738','G855']
ITEMS = F + ['G740','G741','G739','G857','G858','G856']
# The workbook centres on the GWAS contrasts. Less central diagnostics stay in the ZIP.
FILES = {
    12:'GWAS samples',1:'Beverage screen',10:'Item contrasts',15:'Selection bounds',
    14:'Relative liking',34:'Paired GWAS summary',16:'LDSC and HDL',
    13:'Cog and NonCog',17:'Component bounds',
    33:'Joint genetic tests',19:'MR diagnostics',20:'MRlap',
    2:'Paired ratings',29:'Exact ratings',31:'Joint rating tests'
}
def data(src,i):
    return pd.read_csv(next(src.glob(f'D{i:02d}_*.csv')), float_precision='round_trip')

def summarize(src):
    from scipy.stats import norm
    groups=data(src,3)
    rows=[]
    for drink in ['coffee','tea']:
        g=groups[(groups.drink==drink)&(groups.group=='unsweetened')].set_index('degree')
        p=g.fraction
        se=100*np.sqrt((p*(1-p)/g.denominator).sum())
        b=(p[1]-p[0])*100
        rows.append(dict(drink=drink,without_degree_pct=100*p[0],degree_pct=100*p[1],
            unadjusted_gap_pp=b,lower_pp=b-1.96*se,upper_pp=b+1.96*se,se_pp=se,
            p=2*norm.sf(abs(b/se))))
    pd.DataFrame(rows).to_csv(src/'D30_preference_gaps.csv',index=False)
def sheet(book,name,d):
    ws=book.create_sheet(name)
    if len(d)>1048575 or len(d.columns)>16384:raise ValueError("Excel limits exceeded for "+name)
    ws.freeze_panes='B2'
    ws.auto_filter.ref=f'A1:{get_column_letter(len(d.columns))}{len(d)+1}'
    ws.sheet_view.showGridLines=False
    ws.sheet_properties.tabColor='007B77' if name.startswith('D') else '20455B'
    ws.row_dimensions[1].height=27
    header=[]
    for j,col in enumerate(d.columns,1):
        size=max(len(str(col))+4,max([len(str(z))+2 for z in d[col].iloc[:50] if isinstance(z,str)]+[15]))
        ws.column_dimensions[get_column_letter(j)].width=min(70,size)
        c=WriteOnlyCell(ws,value=str(col))
        c.fill=PatternFill('solid',fgColor='17374C')
        c.font=Font(bold=True,color='FFFFFF')
        c.alignment=Alignment(vertical='center')
        header.append(c)
    ws.append(header)
    for row in d.itertuples(index=False,name=None):
        cells=[]
        for val in row:
            if pd.isna(val):val=None
            if isinstance(val,str) and len(val)>32767:raise ValueError("Overlong field in "+name)
            if isinstance(val,str) and val.startswith('='):
                c=WriteOnlyCell(ws,value=val)
                c.data_type='s'
                val=c
            cells.append(val)
        ws.append(cells)

def write_book(path,tables):
    book=Workbook(write_only=True)
    for title,d in tables:sheet(book,title,d)
    book.save(path)
    wb=load_workbook(path,read_only=True)
    try:
        if wb.sheetnames!=[name for name,_ in tables]:raise RuntimeError('Excel validation failed')
    finally:wb.close()
    if path.stat().st_size>=90_000_000:raise RuntimeError('Unexpected workbook size, check selection rules')

def table1(src,out):
    rg=data(src,1).query("outcome=='edu'").set_index('food')
    size=data(src,12).set_index('id')
    gap=data(src,10).set_index('contrast')
    within=data(src,14).set_index('drink')
    cog=data(src,13).set_index(['drink','contrast'])
    def interval(b,l,u):
        return f'{b:.3f} ({l:.3f} to {u:.3f})'.replace('-','−')
    def rel(r):
        return interval(r.estimate,r.lower,r.upper)
    def values(drink,sw,un):
        def item(k):
            r=rg.loc[k]
            return interval(r.rg,r.rg-1.96*r.rg_se,r.rg+1.96*r.rg_se)
        return [item(sw),item(un),rel(gap.loc[drink]),rel(within.loc[drink]),rel(cog.loc[drink,'Cog']),
                rel(cog.loc[drink,'NonCog']),rel(cog.loc[drink,'NonCog_minus_Cog'])]
    comparisons=['EA and sweetened item','EA and unsweetened item','Difference between item correlations',
                 'EA and relative liking','Cog and relative liking','NonCog and relative liking',
                 'NonCog minus Cog']
    main=pd.DataFrame({'Comparison':comparisons,
          'Coffee, estimate (95% CI)':values('coffee','G740','G741'),
          'Tea, estimate (95% CI)':values('tea','G857','G858'),
          'Source':['D01','D01','D10','D14','D13','D13','D13']})
    guide=pd.DataFrame([
        ('EA','Educational attainment measured in years of schooling.'),
        ('Relative liking','Within-person rating without sugar minus rating with sugar.'),
        ('Item difference','Joint fit on common SNPs. Marginal SNP sets can differ.'),
        ('Cog','Genetic component shared with measured cognitive performance.'),
        ('NonCog','Residual genetic component of educational attainment.'),
        ('Estimand','Marginal genetic correlations. No other GWAS is used as a covariate.'),
        ('Confidence intervals','Nominal 95% intervals. Multiplicity results are in the supplement.')
        ],columns=['Term','Definition'])
    write_book(out/'Table1.xlsx',[('Genetic correlations',main),('GWAS sample sizes',size.reset_index()),('Reading guide',guide)])

def supplement(src,out):
    summary=[]
    tables=[]
    for i,name in FILES.items():
        if not list(src.glob(f'D{i:02d}_*.csv')):continue
        d=data(src,i)
        scope='Complete exported table'
        if i==1:
            d=d[d.outcome.eq('edu')&d.food.isin(ITEMS)]
            scope='Eight beverage traits with education. Full screen in Source_Data.zip'
        if i==33 and 'focus_test' in d:
            d=d.sort_values('focus_test',ascending=False,kind='stable')
        key=f'D{i:02d} {name}'
        summary.append([key,len(d),scope])
        tables.append((key,d))
    guide=pd.DataFrame(summary,columns=['Table','Rows','Inclusion'])
    notes=pd.DataFrame([
        ['Rating direction','G738 and G855 use unsweetened minus sweetened.'],
        ['D01 reverse_b','Education or other outcome to food, original GWAS units.'],
        ['D02','Degree and liking. Age, sex and centre on the original common sample.'],
        ['GWAS','No external GWAS adjustment. No multivariable MR estimates.'],
        ['D16 and D17','Same-sample HDL sensitivity check. D17 uses conservative SE bounds.'],
        ['D20','Standardized MRlap estimates. Unavailable results remain blank.'],
        
        ['Missing values','Blank does not imply zero or absence of an association.'],
        ['D10 and D14','Difference in item correlations and correlation with the rating difference are separate estimands.'],
        ['D33','Joint LDSC when available. The three focus tests use Holm correction.'],
        ['D34','Mean of two dependent estimates, using their sampling covariance.'],
        ['D31','Equal-weight mean and difference with shared-person robust covariance.'],
        ['Extra tables','See the data dictionary and optional analyses in Source_Data.zip.']
    ],columns=['Reading guide','Definition'])
    write_book(out/'Supplementary_Tables.xlsx',[('Contents',guide),('Definitions',notes)]+tables)

def archive_sweet(sw,out):
    # An allow-list prevents legacy model results from entering the new archive.
    tables = ('groups','between_drinks','liking_choice_coverage','liking_choice_groups',
              'reform','item_joint_contrasts','component_bounds')
    paths = [sw/'tables'/(k+'.csv') for k in tables]
    paths += [sw/'genetics'/k for k in ('joint_rg.csv','target_rg.csv')]
    paths += [sw/'genetics/components'/(k+'-pairs.csv') for k in ('Cog','NonCog')]
    paths += [sw/'provenance.json']
    manifest=sw/'genetics/trait_manifest.csv'
    if manifest.is_file() and pd.read_csv(manifest).trait.tolist()==['G738','G855','edu']:
        paths.append(manifest)
    # Store covariance matrices for verification. Never stage munged GWAS or individual records.
    for folder in ['preparation_items']:
        paths.extend(p for p in (sw/'genetics'/folder/'S.csv',sw/'genetics'/folder/'V.csv') if p.exists())
    def normalize(meta):
        meta.uid=meta.gid=meta.mtime=0
        meta.uname=meta.gname=''
        return meta
    path=out/'flt_sweet_edu.tar.gz'
    with tarfile.open(path,'w:gz',compresslevel=5) as tar:
        for p in paths:
            if p.is_symlink() or not p.is_file() or not p.resolve().is_relative_to(sw.resolve()):
                raise ValueError("Unexpected file in sweet tables: "+str(p))
            if p.suffix=='.csv':
                with p.open(encoding='utf-8-sig',newline='') as f:
                    if set(k.strip().lower() for k in next(csv.reader(f)))&{'eid','participant_id','iid','fid'}:
                        raise ValueError("Individual-level file refused: "+str(p))
            tar.add(p,arcname=p.relative_to(sw).as_posix(),recursive=False,filter=normalize)
    with tarfile.open(path,'r:gz') as tar:
        if len(tar.getnames())!=len(paths):raise IOError('Incomplete transfer archive')

def zipped(src,target):
    with zipfile.ZipFile(target,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=5) as z:
        for p in sorted(src.rglob('*')):
            if p.is_file():z.write(p,p.relative_to(src).as_posix())
    with zipfile.ZipFile(target) as z:
        if z.testzip():raise IOError('CRC check failed for '+str(target))

def paired(src):
    """Averages of dependent estimates. These are not correlations with composite phenotypes."""
    rows=[]
    for i,key,name in [(10,'contrast','difference between item correlations'),
                       (14,'drink','correlation with within-drink difference')]:
        z=data(src,i).set_index(key).loc[['coffee','tea','coffee_minus_tea']]
        b,t,d=z.estimate.to_numpy()
        vc,vt,vd=z.se.to_numpy()**2
        if not np.isclose(b-t,d,atol=1e-8):
            raise ValueError('Paired estimates are incompatible')
        cov=(vc+vt-vd)/2
        if abs(cov)>np.sqrt(vc*vt)+1e-10:
            raise ValueError('Invalid sampling covariance')
        se=np.sqrt((vc+vt+2*cov)/4)
        mean=(b+t)/2
        rows.append(dict(estimand=name,coffee=b,tea=t,covariance=cov,
                         mean=mean,se=se,lower=mean-1.96*se,upper=mean+1.96*se,
                         coffee_minus_tea=d,difference_se=np.sqrt(vd),difference_p=z.p.iloc[2]))
    pd.DataFrame(rows).to_csv(src/'D34_paired_gwas.csv',index=False)
