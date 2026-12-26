"""One publication route. All public figure and table files live directly in paper/main."""

# Paper workflow
import json, sys, zipfile, io, csv, hashlib
from pathlib import Path
import pandas as pd
from integrated_modules import locked
import paper
import rank_analysis, spectrum_figures as rank_report, turnover
from spectrum_figures import graphic
from spectrum_figures import draw,tables
CORE=['T1_scan_counts','S1_pca_points','S1_pca_counts','S14_population_patterns','T8_matched_cohort_enrichment',
      'T2_region_enrichment','S13_joint_time','S24_herv_time_models','S8_allele_time','S23_ancient_coverage']
NEW=['af_avi','af_contrasts','age_models','age_support','epoch_rank','erv1_arms','spectrum_qc','age_audit',*rank_analysis.OUTPUTS,'signed_estimates']

def add_inputs(data,root,archive=False):
    h=root/'hypotheses'
    status=pd.read_table(h/'status.tsv',keep_default_na=False)
    available=set(status[status.status.isin(['complete','reused'])].module)
    data['analyses']=status
    for name in ('functional_choice_allofus','functional_choice_gnomad','threshold_ALL','threshold_AFR'):
        if name not in available:raise ValueError('Required analysis missing or stale: '+name)
        data[name]=pd.read_table(h/name/('estimates.tsv' if name.startswith('functional') else 'threshold_effects.tsv'))
        if name.startswith('threshold'):data[name+'_rates']=pd.read_table(h/name/'threshold_rates.tsv')
    if 'signed' in available:
        data['signed_estimates']=pd.read_table(h/'signed'/'signed_estimates.tsv')
    data['sampling']=pd.read_table(root/'population/sampling.tsv')
    if not archive:
        s=root/'spectrum'
        info=json.loads((s/'workflow.json').read_text())
        if info['status']!='complete':raise RuntimeError('Run the spectrum analysis before building the paper')
        if info.get('version')!=rank_analysis.VERSION:
            raise ValueError('Old spectrum result detected. Complete ./allele3.sh run before publication.')
        checks=info.get('hashes',{})
        for name in ['same_site.tsv','same_blocks.tsv','rank_effects.tsv','rank_yield.tsv','rank_blocks.tsv','anchor_curve.tsv','choice_transfer.tsv','balance_effects.tsv','af_avi.tsv']:
            if name not in checks:raise ValueError('Missing spectrum receipt for '+name)
        if info.get('age')=='estimated':
            for name in (*turnover.OUTPUTS,'age_pairs','age_capture','age_magnitude','age_capture_counts','age_models','age_sensitivity','age_pair_blocks'):
                if name+'.tsv' not in checks:raise ValueError('Missing age receipt for '+name)
        for name,expected in checks.items():
            if Path(name).name!=name or hashlib.sha256((s/name).read_bytes()).hexdigest()!=expected:
                raise ValueError('Stale spectrum result '+name)
        data['run_status']=pd.DataFrame([{k:info.get(k) for k in ['status','age','erv1','sampling','measurement']}])
        for name in NEW:
            if name+'.tsv' in checks:data[name]=pd.read_table(s/(name+'.tsv'))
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
    if 'rank_effects' in data:rank_report.rank_graphic(data,out)
    else:graphic(data['S1_pca_points'],data['T1_scan_counts'],data['S24_herv_time_models'],out)
    draw(t,data,out)
    if 'rank_effects' in data:rank_report.time_figure(data,out)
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
    turnover.document(data,out)
    rank_report.publish(data,out)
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


# Manuscript figures, drawn only for endpoints with finite estimates.
from collections import Counter

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from research_common import number

COLORS = ('#116768', '#ad5331', '#585486')
VARIABLES = {'sd_site_mean':'Between-position SD', 'mean_abs_gradient':'Adjacent-position gradient',
             'mean_alt_range':'Within-position ALT range'}
GEOMETRY = {'normalized_weak_pair_distance_minus_other_pairs':'Lower-AF pair vs both top-AF pairs',
            'normalized_least_ALT_distance_to_middle_minus_top':'Lowest to middle vs highest AF',
            'normalized_extra_ALT_distance_to_top_minus_unreported':'Second vs unreported ALT, relative to top'}


def save(fig, root, name):
    fig.savefig(root / f'{name}.png', dpi=300, bbox_inches='tight')
    plt.close(fig)


def point(ax, x, y, lo, hi, color, horizontal):
    if lo is not None and hi is not None:
        if horizontal:
            ax.hlines(y, lo, hi, color=color, linewidth=1.6)
        else:
            ax.vlines(x, lo, hi, color=color, linewidth=1.6)
    ax.plot(x, y, 'o', color=color, ms=4)


def series(rows):
    return sorted({r['target'] for r in rows})


def legend(ax, groups):
    ax.legend([Line2D([],[],ls='',marker='o',color=COLORS[i]) for i in range(len(groups))],
              groups, frameon=False, fontsize=9)


def forest(root, filename, rows, labels, field, xlabel, null):
    rows = [r for r in rows if number(r.get(field)) is not None and r['key'] in labels]
    if not rows:
        return False
    keys = [k for k in labels if any(r['key']==k for r in rows)]
    groups = series(rows)
    fig, ax = plt.subplots(figsize=(8, 1.65+0.48*len(keys)), layout='constrained')
    for r in rows:
        i = groups.index(r['target'])
        y = keys.index(r['key']) + (i-(len(groups)-1)/2)*.19
        point(ax, number(r[field]), y, number(r.get('ci_low')), number(r.get('ci_high')), COLORS[i], True)
    ax.set_yticks(range(len(keys)), [labels[k] for k in keys])
    ax.axvline(null, color='.55', ls='--', lw=1)
    ax.invert_yaxis()
    ax.set_xlabel(xlabel)
    ax.grid(axis='x', alpha=.16)
    legend(ax, groups)
    save(fig, root, filename)
    return True


def figures(root, tables):
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    output = {}
    regions = [r for r in tables.get('T2_region_enrichment',[]) if r['sensitivity']=='all' and r['outcome']=='multi_ALT']
    outcomes = {'multi_ALT':'At least two ALTs','two_ALT':'Exactly two ALTs','three_ALT':'Exactly three ALTs'}
    labels = {(outcome,tail):f'{title} · {tail} gradient' for outcome,title in outcomes.items() for tail in ('low','high')}
    gradient = [dict(r,key=(r['outcome'],r['region'].rsplit('_',1)[1])) for r in tables.get('T2_region_enrichment',[])
                if r['reference']=='alphagenome' and r['sensitivity']=='all' and r['outcome'] in outcomes
                and r['region'] in ('AVI_mean_abs_gradient_low','AVI_mean_abs_gradient_high')]
    if forest(root, 'F1_avi_windows', gradient, labels, 'oe','Observed / expected sites (95% CI)',1):
        output['F1_avi_windows'] = 'Gradient tails in scored windows. Outcomes count qualifying nonreference ALTs. Each O/E has its own fitted expectation. The combined group includes the two component groups.'
    distance = [r for r in tables.get('T3_distance_profile',[]) if r['metric'] in VARIABLES and number(r['case_minus_control']) is not None]
    if distance:
        groups = series(distance)
        fig, axs = plt.subplots(1,3,figsize=(12.4,3.9),layout='constrained')
        bands = sorted({(int(r['inner_bp']),int(r['outer_bp'])) for r in distance})
        for (metric,title),ax in zip(VARIABLES.items(),axs):
            for r in distance:
                if r['metric'] != metric:
                    continue
                i = groups.index(r['target'])
                x = bands.index((int(r['inner_bp']),int(r['outer_bp']))) + (i-(len(groups)-1)/2)*.12
                point(ax,x,number(r['case_minus_control']),number(r.get('ci_low')),number(r.get('ci_high')),COLORS[i],False)
            ax.set_xticks(range(len(bands)), [f'{lo/1000:g}–{hi/1000:g}' for lo,hi in bands],rotation=35,ha='right')
            ax.axhline(0,color='.6',ls='--',lw=.9)
            ax.set(xlabel='Distance band (kb)',title=title)
        axs[0].set_ylabel('Multi-ALT case minus matched controls')
        legend(axs[-1],groups)
        save(fig,root,'F2_distance_profile')
        output['F2_distance_profile'] = 'Matched case minus control within each distance band. Bars show upstream chromosome-bootstrap 95% intervals. Available cases can differ by band.'
    # Metrics have different units, so each paired comparison has its own axis.
    paired = [r for r in tables.get('T4_paired_near_far',[]) if r['metric'] in VARIABLES and number(r['estimate']) is not None]
    if paired:
        fig, axs = plt.subplots(1,3,figsize=(11.2,3.2),layout='constrained')
        groups = series(paired)
        for ax,(metric,title) in zip(axs,VARIABLES.items()):
            for r in paired:
                if r['metric']==metric:
                    i=groups.index(r['target'])
                    point(ax,i,r['estimate'],r.get('ci_low'),r.get('ci_high'),COLORS[i],False)
            ax.axhline(0,color='.6',ls='--',lw=.9)
            ax.set_xticks(range(len(groups)),groups)
            ax.set(xlim=(-.55,len(groups)-.45),title=title)
        axs[0].set_ylabel('Case near−far minus control near−far')
        save(fig,root,'F3_paired_near_far')
        output['F3_paired_near_far'] = 'Near-versus-far contrast within the same focal sites and the same weighted controls. Positive estimates indicate a larger near-to-far difference in cases. T4 reports both component changes and coverage.'
    sensitivities = {'all_available':'All eligible','equal_reported_AN':'Equal AN'}
    allele = [dict(r,key=(r['metric'],r['sensitivity'])) for r in tables.get('T5_within_site',[])
              if r['scale']=='PHRED' and r['sensitivity'] in sensitivities and r['metric'] in GEOMETRY]
    labels = {(m,s):f'{label} · {group}' for m,label in GEOMETRY.items() for s,group in sensitivities.items()}
    if forest(root,'F4_af_geometry',allele,labels,'estimate','Normalized PHRED distance contrast (95% CI)',0):
        output['F4_af_geometry'] = 'AF ranks use the selected population. Equal AN restricts to ALTs with the same reported allele number. The last contrast compares the second observed ALT and the unreported substitution, each against the top observed ALT. RAW results are in T5.'
    family = [dict(r,key=r['label'],target='AC ≥ '+r['threshold']) for r in tables.get('T6b_common_support',[])
              if r.get('sensitivity')=='exclude_combined' and r.get('threshold') in ('5','10')]
    family_labels = {k:k.removeprefix('family:').replace('_',' ') for k in
                     ('family:ERV1','family:ERVK','family:ERVL','family:ERVL-MaLR','inside_erv_core','inside_any_ltr')}
    if forest(root,'F5b_herv_families',family,family_labels,'oe','Observed / expected on common support (95% CI)',1):
        output['F5b_herv_families'] = 'HERV families and pooled repeat annotations after combined exclusions. T6b reports excluded counts and the fraction with supported backgrounds.'
    peaks = [dict(r,key=(r['family'],r['boundary']),target='Held-out chromosomes',
                  ci_low=r['validation_ci_low'],ci_high=r['validation_ci_high'])
             for r in tables.get('T6c_boundary_validation',[]) if r.get('validation_threshold')=='5'
             and number(r.get('validation_local_ratio')) is not None]
    labels = {r['key']:f"{r['family']} {r['boundary']} · {r['start_bp']} to {r['end_bp']} bp" for r in peaks}
    if forest(root,'F5c_herv_boundaries',peaks,labels,'validation_local_ratio','Local enrichment ratio in frozen window (95% CI)',1):
        output['F5c_herv_boundaries'] = 'AC ≥ 5. Windows were chosen on discovery chromosomes and evaluated on held-out chromosomes. Distances follow aligned repeat orientation. T6c retains exploratory thresholds and status.'
    overlaps = [dict(r,key=(r['reference'],r['region'])) for r in regions if r['reference']=='herv' or (r['reference']=='archaic' and r.get('gu_cohort')=='1kg')]
    labels = {k:f'{k[0]} · {k[1]}' for k in sorted({r['key'] for r in overlaps})}
    if forest(root,'F5_region_overlap',overlaps,labels,'oe','Observed / expected multi-ALT sites',1):
        output['F5_region_overlap'] = 'Conditional O/E in annotated HERV families and 1KG IBDmix tracts. See T2 for each YGB batch separately. Each reference retains its original analysis and multiplicity adjustment. A tract overlap alone does not identify which allele is introgressed.'
    matched = []
    for row in tables.get('T8_matched_cohort_enrichment',[]):
        region = row.get('region','')
        if row['sensitivity']!='all' or row['outcome']!='multi_ALT':continue
        if region in ('AVI_mean_abs_gradient_low','AVI_mean_abs_gradient_high') or row['reference']=='herv':
            matched.append(dict(row,key=row['population']+' · '+region))
    labels = {s:s for s in sorted({r['key'] for r in matched})}
    if forest(root,'F8_matched_cohorts',matched,labels,'oe','Observed / expected (95% CI)',1):
        output['F8_matched_cohorts']='gnomAD and All of Us on shared eligible positions, by population. Points are cohort-specific estimates; intervals use genomic blocks.'
    splice=[dict(r,key='direct') for r in tables.get('T5b_direct_splicing',[])
            if r['metric']=='normalized_weak_pair_distance_minus_other_pairs' and r['sensitivity']=='all_available']
    if forest(root,'F8b_direct_splicing',splice,{'direct':'Lower-AF pair vs remaining pairs'},'estimate','Normalized splicing-score distance contrast (95% CI)',0):
        output['F8b_direct_splicing']='Direct AG_SPLICE score among three qualifying ALT sites with ranked AF and complete, variable splicing predictions.'
    stratified=[dict(r,key=str(r['qualifying_alts'])+' ALTs · '+VARIABLES[r['metric']])
                for r in tables.get('T4b_paired_near_far_by_alt_count',[]) if r['metric'] in VARIABLES]
    labels={s:s for s in sorted({r['key'] for r in stratified})}
    if forest(root,'F3b_distance_by_alt_count',stratified,labels,'estimate','Matched near-minus-far difference (metric-specific units)',0):
        output['F3b_distance_by_alt_count']='Separate paired contrasts for two and three qualifying ALTs. Each metric retains its scoring units.'
    return output


def pca_figure(root, points):
    cleaned = []
    for row in points:
        x, y, age = (number(row.get(k)) for k in ('pc1','pc2','age_bp'))
        cohort = row.get('cohort')
        if None not in (x,y,age) and age >= 0 and cohort in ('ancient','modern'):
            cleaned.append((cohort,x,y,age))
    if not cleaned:
        return []
    fig = plt.figure(figsize=(7.4,5.7),layout='constrained')
    ax = fig.add_subplot(projection='3d')
    counts = Counter()
    for cohort, color in [('ancient',COLORS[0]),('modern',COLORS[1])]:
        subset = [(x,y,a/1000) for c,x,y,a in cleaned if c==cohort]
        if subset:
            xs,ys,ages = zip(*subset)
            ax.scatter(xs,ys,ages,s=4,alpha=.32,color=color,rasterized=True,label=f'{cohort} (n={len(subset):,})')
        for age in (a for c,_,_,a in cleaned if c==cohort):
            counts[(cohort,int(age//1000))] += 1
    ax.set(xlabel='PC1',ylabel='PC2',zlabel='Sample age (ka BP)')
    ax.legend(frameon=False)
    save(fig,root,'S1_pca_time')
    return [dict(cohort=c,age_from_bp=e*1000,age_to_bp_exclusive=(e+1)*1000,n_plotted=n)
            for (c,e),n in sorted(counts.items())]


if __name__=='__main__':main(sys.argv[1:])
