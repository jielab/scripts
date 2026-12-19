"""One publication route. All public figure and table files live directly in paper/main."""
import json, sys, zipfile, io, csv, hashlib
from pathlib import Path
import pandas as pd
from integrated_modules import locked
import paper
from spectrum_graphic import counts,graphic
from spectrum_figures import draw,tables
CORE=['T1_scan_counts','S1_pca_points','S1_pca_counts','S14_population_patterns','T8_matched_cohort_enrichment',
      'T2_region_enrichment','S13_joint_time','S24_herv_time_models','S8_allele_time','S23_ancient_coverage']
NEW=['af_avi','af_contrasts','age_models','age_support','epoch_rank','erv1_arms','spectrum_qc','age_audit']

def add_inputs(data,root,archive=False):
    h=root/'hypotheses'
    status=pd.read_table(h/'status.tsv',keep_default_na=False)
    available=set(status[status.status.isin(['complete','reused'])].module)
    data['analyses']=status
    for name in ('functional_choice_allofus','functional_choice_gnomad','threshold_ALL','threshold_AFR'):
        if name not in available:raise ValueError('Required analysis missing or stale: '+name)
        data[name]=pd.read_table(h/name/('estimates.tsv' if name.startswith('functional') else 'threshold_effects.tsv'))
        if name.startswith('threshold'):data[name+'_rates']=pd.read_table(h/name/'threshold_rates.tsv')
    data['sampling']=pd.read_table(root/'population/sampling.tsv')
    if not archive:
        s=root/'spectrum'
        info=json.loads((s/'workflow.json').read_text())
        if info['status']!='complete':raise RuntimeError('Run the spectrum analysis before building the paper')
        data['run_status']=pd.DataFrame([{k:info.get(k) for k in ['status','age','erv1','sampling','measurement']}])
        for name in NEW:
            if (s/(name+'.tsv')).is_file():data[name]=pd.read_table(s/(name+'.tsv'))
        if 'af_avi' not in data:raise ValueError('Incomplete new spectrum result')
    return data

def legacy(path):
    return add_inputs({n:pd.read_table(path/'main'/(n+'.tsv')) for n in CORE},path/'ng/tables',True)

def read_bundle(path):
    with zipfile.ZipFile(path) as z:
        return {p[:-4]:pd.read_table(io.BytesIO(z.read(p))) for p in z.namelist() if p.endswith('.tsv')}

def collect(a,stage):
    a.numeric_only=True
    root,sources,notes=paper.discover(a)
    for src in sources.values():
        if a.out.is_relative_to(src.root) or src.root.is_relative_to(a.out/'main'):
            raise ValueError('Publication and input trees overlap')
    r=paper.Report(a,stage,sources)
    # Numerical tables are built with the original product/receipt checks.
    # Limit computation to evidence used in the paper.
    original=r.table
    def want(key,*args,**kw):
        if key in CORE:return original(key,*args,**kw)
    r.table=want
    r.calculate()
    pd.DataFrame(r.coverage).to_csv(stage/'qc/coverage.tsv',sep='\t',index=False)
    data={}
    for name in CORE:
        if not r.tables.get(name):raise ValueError('Incomplete input '+name+'. Inspect scan and study receipts.')
        data[name]=pd.read_table(io.StringIO(pd.DataFrame(r.tables[name]).to_csv(sep='\t',index=False)))
    for name in ('hypotheses','population','spectrum'):
        if not (root/name).is_dir():raise FileNotFoundError(str(root/name))
    return add_inputs(data,root)

def render(data,out):
    out.mkdir(parents=True,exist_ok=True)
    index=[]
    with zipfile.ZipFile(out/'SourceData.zip','w',compression=zipfile.ZIP_DEFLATED) as z:
        for name,x in sorted(data.items()):
            b=x.to_csv(sep='\t',index=False,na_rep='NA').encode()
            z.writestr(name+'.tsv',b)
            index.append([name,len(x),hashlib.sha256(b).hexdigest()])
    pd.DataFrame(index,columns=['source','rows','sha256']).to_csv(out/'SourceIndex.tsv',sep='\t',index=False)
    t=tables(data)
    for name,x in t.items():
        x.to_csv(out/(name+'.tsv'),sep='\t',index=False,na_rep='NA')
    graphic(data['S1_pca_points'],data['T1_scan_counts'],data['S24_herv_time_models'],out)
    draw(t,data,out)
    for key in NEW:
        if key in data:data[key].to_csv(out/(key+'.tsv'),sep='\t',index=False,na_rep='NA')
    status=[['Fig2','AF and PHRED by modern rank','af_avi'],['Fig3','Fixed dated panel by rank','epoch_rank'],
            ['Fig3','Adjusted matched time contrasts','age_models'],['Fig5','ERV1 arm decomposition','erv1_arms']]
    for row in status:
        x=data.get(row[2]);use=x is not None and len(x)
        if use and 'status' in x:use=x.status.eq('estimated').any()
        row.append('available' if use else 'pending or not estimable')
    # The matching analysis is interpretable only on common support.
    if 'af_avi' in data:
        a=data['af_avi']
        if any(a[(a.scope=='autosomes')&(a.cohort==c)&(a.scored>=20)].empty for c in ['gnomad','allofus']):
            status[0][3]='insufficient scored sites'
    if 'age_models' in data:
        a=data['age_models']
        status[2][3]='available' if (a.contrast.str.contains('_minus_ALT1_AF_matched') & a.status.eq('estimated')).any() else 'insufficient matched support'
    if 'erv1_arms' in data:
        x=data['erv1_arms'];x=x[x.max_age==10000]
        if len(x)!=3 or not x.status.eq('estimated').all():status[-1][3]='insufficient support'
    pd.DataFrame(status,columns=['figure','analysis','file_stem','status']).to_csv(out/'Availability.tsv',sep='\t',index=False)
    lines=['# Modern rank and ancient representation','']
    for c in ['gnomad','allofus']:
        z=t['Table1'].query('target==@c').sort_values('threshold').iloc[0]
        lines.append(f"- {c} reports {int(z.R1):,} ALT1, {int(z.R2):,} ALT2 and {int(z.R3):,} ALT3 observations at the lowest threshold.")
    lines+=['','## Rank-specific AF and impact','']
    if 'af_contrasts' not in data:lines.append('No matched AF and impact estimates in this archive.')
    if 'af_contrasts' in data:
        a=data['af_contrasts']
        if 'bin' in a:
            for row in a[a.bin=='all'].itertuples():
                lines.append(f'- {row.cohort} {row.contrast} mean PHRED difference {row.estimate:.4f} (95% CI {row.ci_low:.4f} to {row.ci_high:.4f}). Common weight {row.matched_weight:,}.')
    lines+=['','## Ancient analyses','']
    for f,n,key,flag in status:lines.append(f'- {f} {n} — {flag}')
    if 'erv1_arms' in data:
        arms=data['erv1_arms']
        arm=arms[(arms.max_age==10000)&(arms.contrast=='paired_difference')&(arms.status=='estimated')]
        if not arm.empty:
            row=arm.iloc[0];base=t['TableS9'].query("family=='ERV1' and partition=='tail' and role=='secondary' and region=='all' and membership_scope=='nonoverlap_main'").iloc[0]
            if (int(row.loci),int(row.n))!=(int(base.n_fixed_pairs),int(base.n)) or abs(row.estimate-base.estimate)>1e-8:
                raise ValueError('Recomputed ERV1 arms differ from the original matched panel. Check HERV inputs before publication.')
    for key in ('age_models','erv1_arms'):
        if key in data:
            for row in data[key].itertuples():
                cond=' '+str(row.max_age)+' BP' if key=='erv1_arms' else ''
                if row.status=='estimated':
                    lines.append(f'- {row.contrast}{cond} {row.estimate*100:+.4f} percentage points per millennium (95% CI {row.ci_low*100:+.4f} to {row.ci_high*100:+.4f}), n = {row.n:,}, loci or sets = {row.loci:,}.')
                else:lines.append(f'- {row.contrast}{cond} unavailable. See {key}.tsv.')
    lines+=['','Do not treat an unobserved rank as frequency zero. Rank counts at AC thresholds use count order. AF curves use frequency order. The temporal panel is stratified by modern multiplicity. AVI is a predicted magnitude.']
    (out/'Results.md').write_text('\n'.join(lines)+'\n')
    names=['Fig'+i+ext for i in [*map(str,range(1,6)),*('S'+str(j) for j in range(1,11))] for ext in ('.png','.pdf')]
    if len(t)!=11 or not all((out/n).is_file() for n in names) or not (out/'allele3_GraphicalAbstract.pdf').is_file():
        raise RuntimeError('Incomplete publication set')
    if any(p.is_dir() for p in out.iterdir()):raise RuntimeError('Unexpected nested publication directory')
    print('5 main figures + 10 supplementary figures, 1 main table + 10 supplementary tables. See Availability.tsv.',flush=True)

def main(argv):
    if argv[0]=='archive':
        p=Path(argv[1]);dest=Path(argv[2])
        if dest.exists() and any(dest.iterdir()):raise ValueError('Use a new empty output directory')
        render(read_bundle(p) if p.is_file() else legacy(p),dest);return
    if argv[0]!='run':raise ValueError('Use allele3.paper.sh run')
    a=paper.options(argv[1:])
    if a.out.resolve()!=(a.analysis_root/'paper').resolve():raise ValueError('Expected analysis-root/paper')
    import contextlib
    with paper.publication(a.out) as stage,contextlib.ExitStack() as locks:
        root=a.result_root or paper.envdir('ALLELE_RESULT_ROOT',a.analysis_root/'main')
        for name in ('hypotheses','population','spectrum'):
            locks.enter_context(locked(root/('.'+name+'.lock'),shared=True))
        render(collect(a,stage),stage/'main')
    print('Published '+str(a.out/'main'))
if __name__=='__main__':main(sys.argv[1:])
