"""Build the shareable findings index and collect compact step-5 outputs."""
import csv
import fcntl
import html
import json
import re
import shutil
from collections import defaultdict
from contextlib import ExitStack

from paper_tables import rows
from research_common import number, write_tsv

CORE = {
    'estimates.tsv': 'endpoint contrast scale estimate ci_low ci_high n_sites n_chromosomes',
    'rates.tsv': 'MAF_bin impact tested extra_one extra_two risk_any risk_both',
    'eligibility.tsv': 'chrom MAF_bin reason n',
    'profile_targets.tsv': 'chrom pos ref anchor extra rival population eligible_on_chrom sampled_on_chrom',
}
SIGNED = {
    'signed_summary.tsv': 'metric estimate ci_low ci_high complete requested chromosomes',
    'signed_sites.tsv': 'chrom pos ref anchor extra rival population status weight',
}
ALT_DISTANCE = 'normalized_extra_ALT_distance_to_top_minus_unreported'
LOW_PAIR = 'normalized_weak_pair_distance_minus_other_pairs'
FIELDS = ('section result cohort population analysis estimate unit ci_low ci_high p q '
          'numerator denominator n note table').split()
STATUS = 'population component status chromosome_scope detail files'.split()


def read_tables(root, schema):
    return {name: list(rows(root/name, columns.split())) for name, columns in schema.items()}


def check_signed(targets, sites, summary):
    def key(row):
        return tuple(row[k] for k in ('chrom','pos','ref','anchor','extra','rival','population'))
    weights = {key(r): int(r['eligible_on_chrom']) / int(r['sampled_on_chrom']) for r in targets}
    if len(weights)!=len(targets) or len(sites)!=len(targets) or {key(r) for r in sites}!=weights.keys():
        raise ValueError('Signed profiles and the current step-5 target panel differ')
    complete = [r for r in sites if r['status']=='complete']
    if any(number(r['weight']) is None or abs(number(r['weight'])-weights[key(r)]) >
           1e-7 * max(1,weights[key(r)]) for r in complete):
        raise ValueError('Signed-profile weights differ from the current target panel')
    if not summary or any(int(r['requested'])!=len(sites) or int(r['complete'])!=len(complete) for r in summary):
        raise ValueError('Signed summary and site counts disagree')
    if complete:
        for row in summary:
            metric=row['metric']
            values=[(number(r.get(metric)),number(r['weight'])) for r in complete]
            published=number(row['estimate'])
            if published is None or any(x is None for x,_ in values):
                raise ValueError('Signed metric missing from the complete-site table')
            observed=sum(x*w for x,w in values)/sum(w for _,w in values)
            scale=sum(abs(x)*w for x,w in values)/sum(w for _,w in values)
            if abs(published-observed)>1e-7*max(1,scale):
                raise ValueError('Signed estimate differs from the site table')


def collect_cross(source, dest):
    """Copy complete datasets under a producer read lock. Keep missing analyses distinct."""
    dest.mkdir(parents=True)
    populations = ['ALL','AFR']
    if source.is_dir():
        populations += sorted(p.name for p in source.iterdir() if p.is_dir() and
                              re.fullmatch('[A-Z][A-Z0-9]*',p.name) and p.name not in populations)
    available, status = {}, []
    for pop in populations:
        root=source/pop
        def record(component,state,detail='',files=()):
            status.append(dict(population=pop,component=component,status=state,chromosome_scope=scope,detail=detail,files=','.join(files)))
        scope='unknown'
        with ExitStack() as stack:
            if (root/'run.lock').is_file():
                lock=stack.enter_context((root/'run.lock').open('r'))
                fcntl.flock(lock,fcntl.LOCK_SH)
            settings=root/'settings.json'
            if not settings.is_file():
                record('cross_cohort','incomplete' if root.is_dir() else 'unavailable','Awaiting step 5 outputs')
                record('signed_profiles','unavailable','No published target panel')
                continue
            try:
                meta=json.loads(settings.read_text())
                if not isinstance(meta,dict) or meta.get('population')!=pop:
                    raise ValueError('Population label differs from directory')
                chroms=meta.get('chromosomes')
                if not isinstance(chroms,list) or not chroms or not all(isinstance(c,str) for c in chroms):
                    raise ValueError('Missing chromosome scope')
                scope=('22 autosomes' if set(chroms)=={'chr'+str(i) for i in range(1,23)}
                       else ','.join(chroms))
            except (OSError,ValueError,csv.Error) as ex:
                record('cross_cohort','incomplete',str(ex))
                record('signed_profiles','unavailable','No validated target panel')
                continue
            out=dest/pop
            out.mkdir()
            data,issues={},[]
            for name,columns in CORE.items():
                try:
                    table=list(rows(root/name,columns.split()))
                    if name=='profile_targets.tsv' and any(r['population']!=pop for r in table):
                        raise ValueError('Target panel population differs from settings')
                except (OSError,ValueError,csv.Error) as ex:
                    issues.append(f'{name}: {ex}')
                    continue
                data[name]=table
                shutil.copyfile(root/name,out/name)
            shutil.copyfile(settings,out/'settings.json')
            record('cross_cohort','partial' if issues else 'available',' | '.join(issues),(*data,'settings.json'))
            available[pop]=dict(data=data,settings=meta,scope=scope)
            folder=root/'signed'
            if not folder.is_dir() or 'profile_targets.tsv' not in data:
                record('signed_profiles','unavailable','Requires signed molecular profiles and the current target panel')
                continue
            try:
                signed=read_tables(folder,SIGNED)
                check_signed(data['profile_targets.tsv'],signed['signed_sites.tsv'],signed['signed_summary.tsv'])
            except (OSError,ValueError,ZeroDivisionError,csv.Error) as ex:
                record('signed_profiles','incomplete',str(ex))
                continue
            (out/'signed').mkdir()
            # Publish the validated snapshot, also when the independent signed writer is active.
            for name,table in signed.items():
                fields=list(table[0]) if table else SIGNED[name].split()
                write_tsv(out/'signed'/name,fields,table)
            available[pop]['signed']=signed['signed_summary.tsv']
            record('signed_profiles','available',files=SIGNED)
    write_tsv(dest/'status.tsv',STATUS,status)
    return available,status


def findings(tables, cross):
    result=[]
    def add(section, label, row, file, estimate, unit, *, analysis='', note='', cohort=None,
            population=None, n=None, numerator=None, denominator=None, ci=('ci_low','ci_high'), p='p', q='fdr'):
        result.append(dict(section=section,result=label,cohort=cohort or row.get('target',''),
            population=population or row.get('population',''),analysis=analysis,estimate=estimate,unit=unit,
            ci_low=row.get(ci[0]),ci_high=row.get(ci[1]),p=row.get(p),q=row.get(q),
            numerator=numerator,denominator=denominator,n=n,note=note,table=file))
    for pop,run in cross.items():
        base='cross_cohort/'+pop+'/'
        meta=run['settings']
        design=f"{run['scope']}; gnomAD AN ≥ {meta.get('min_gnomad_AN','?')}; peer AF ≥ {meta.get('min_peer_AF','?')}; high AVI ≥ {meta.get('high_PHRED','?')}"
        for r in run['data'].get('estimates.tsv',[]):
            add('Cross-cohort hypotheses',r['contrast'],r,base+'estimates.tsv',r['estimate'],r['scale'],
                analysis=r['endpoint'],cohort='gnomAD → All of Us',population=pop,n=r['n_sites'],note=design)
        for r in run.get('signed',[]):
            add('Signed molecular profiles',r['metric'],r,base+'signed/signed_summary.tsv',r['estimate'],
                'fraction' if 'ties_half' in r['metric'] else 'scaled RMS distance difference',
                cohort='gnomAD → All of Us',population=pop,n=r['complete'],denominator=r['requested'],note=run['scope'])
    for key,data in tables.items():
        file=key+'.tsv'
        for r in data:
            if key=='T1b_base_evidence' and r.get('population')=='ALL':
                for field in ('two_observed_alt_sites','three_observed_alt_sites','proven_quadallelic_sites'):
                    add('Base evidence',field,r,file,r.get(field),'sites',denominator=r.get('sites'),
                        note='Observed nonreference ALTs and confirmed four-base occupancy have different evidence requirements.')
            elif key=='S14_population_patterns' and r.get('chrom')=='all_chromosomes':
                within=number(r.get('observed_within_population_multi_ALT_sites'))
                between=number(r.get('observed_between_population_only_sites'))
                for metric,num,den in [
                        ('ALT frequency rank reversal',number(r.get('af_rank_reversal_sites')),number(r.get('af_rank_comparable_sites'))),
                        ('Multiple ALTs only after pooling',between,within+between if None not in (within,between) else None)]:
                    if num is not None and den:
                        add('Population structure',metric,r,file,num/den,'fraction',population='ancestry groups',
                            numerator=int(num),denominator=int(den),note='Comparable sites for rank reversal; resolved within/between sites for pooling.')
            elif key in ('T5_within_site','T5b_direct_splicing','T8b_matched_alt_similarity'):
                if (r.get('metric') in (ALT_DISTANCE,LOW_PAIR) and r.get('scale') in ('PHRED','SPLICE')
                    and r.get('sensitivity') in ('all_available','equal_reported_AN','exclude_mask')
                    and (key!='T8b_matched_alt_similarity' or r.get('sensitivity')=='all_available')):
                    add('Within-site predicted effects',r['metric'],r,file,r.get('estimate'),'normalized distance difference',
                        analysis=' / '.join(('shared AF' if key.startswith('T8') else 'native',r['scale'],r['sensitivity'])),
                        n=r.get('n_sites'),note='A negative extra-ALT contrast favors the reported extra ALT over its rival.')
            elif key in ('T4_paired_near_far','T4b_paired_near_far_by_alt_count','T8d_matched_distance'):
                if r.get('metric')=='mean_abs_gradient' and (not key.startswith('T8') or r.get('sensitivity')=='exclude_mask'):
                    label='Shared AF, masked' if key.startswith('T8') else 'Native'
                    if r.get('qualifying_alts'): label+=f", {r['qualifying_alts']} qualifying ALTs"
                    add('Local AVI landscape','Near–far gradient, cases minus controls',r,file,r.get('estimate'),
                        'AVI gradient difference',analysis=label,n=r.get('n_cases'),
                        note=f"Near {r.get('near_inner_bp')}–{r.get('near_outer_bp')} bp; far {r.get('far_inner_bp')}–{r.get('far_outer_bp')} bp.")
            elif key in ('T8_matched_cohort_enrichment','T2_region_enrichment'):
                if (r.get('outcome')=='multi_ALT' and r.get('sensitivity')=='exclude_mask' and
                    r.get('population')=='ALL' and r.get('region') in ('ERV1','ERVK','ERVL','ERVL-MaLR')):
                    add('HERV families',r['region'],r,file,r.get('oe'),'observed / expected',
                        analysis='shared AF, masked' if key.startswith('T8') else 'native, masked',
                        numerator=r.get('observed'),denominator=r.get('expected'))
            elif key=='T8c_mean_adjusted_gradient' and r.get('outcome')=='multi_ALT' and r.get('sensitivity')=='exclude_mask' and r.get('region') in ('AVI_mean_abs_gradient_low','AVI_mean_abs_gradient_high'):
                add('Local AVI landscape',r['region'],r,file,r.get('oe'),'observed / expected',
                    analysis='matched window mean AVI, masked',numerator=r.get('observed'),denominator=r.get('expected'))
            elif key=='S5_hotspot_windows':
                add('Hotspot windows','Nominated windows',r,file,r.get('n_nominated'),'windows',
                    denominator=r.get('n_tested'),analysis=f"{r.get('window_bp')} bp; threshold {r.get('threshold')}")
            elif key=='T6c_boundary_validation' and str(r.get('validation_threshold'))=='5':
                add('HERV boundaries',r.get('family','')+' '+r.get('boundary',''),r,file,r.get('validation_local_ratio'),
                    'local ratio',analysis=f"{r.get('start_bp')} to {r.get('end_bp')} bp; AC ≥ 5",
                    note=r.get('status',''),ci=('validation_ci_low','validation_ci_high'),p='validation_p',q='validation_fdr')
            elif key=='S24_herv_time_models' and all(r.get(k)==v for k,v in
                    [('partition','tail'),('role','secondary'),('membership_scope','nonoverlap_main'),('region','all')]):
                add('Ancient DNA',r.get('family','')+' tail, secondary ALT',r,file,r.get('estimate'),r.get('units',''),
                    n=r.get('n'),analysis=r.get('model',''),q='q',note=f"{r.get('n_fixed_pairs')} fixed pairs; {r.get('inference_scope','')}")
            elif key=='S23_ancient_coverage' and r.get('level')=='catalog' and r.get('metric') in ('any_HQ_exact_ALT_sites','catalog_sites'):
                add('Ancient DNA',r['metric'],r,file,r.get('value'),'sites',analysis=r.get('source',''))
            elif key=='S10_simulation':
                add('Simulation',r.get('scenario',''),r,file,r.get('fraction_three_or_more'),'fraction with ≥3 bases',
                    n=r.get('replicates'),analysis='persistence threshold '+str(r.get('persistence_threshold','')))
    return result


def display(value):
    x=number(value)
    if x is None: return '—'
    if x.is_integer() and abs(x)<1e12: return f'{int(x):,}'
    return f'{x:.4g}'


def cell(value):
    return str(value or '').replace('|','\\|').replace('\n',' ')


def overview(data):
    """Keep preselected contrasts in view even when their intervals cross the null."""
    groups=defaultdict(list)
    for r in data:
        name=r['result']
        section=r['section']
        label=None
        if section=='Cross-cohort hypotheses' and r['analysis']=='any_additional':
            label={'balanced_vs_low_MAF_all':'Extra ALT detection at MAF 40–50% versus 1–5% (risk ratio)',
                   'high_over_lower_impact_ratio_of_RRs':'Modification by high versus lower anchor AVI (ratio of risk ratios)'}.get(name)
        elif section=='Cross-cohort hypotheses' and name=='excess_over_context_null':
            label=f"Extra ALT closer to the anchor, excess above context expectation ({r['analysis']})"
        elif section=='Signed molecular profiles' and name=='extra_to_anchor_minus_extra_to_ref':
            label='Extra ALT distance to anchor minus its distance to REF (signed molecular profiles)'
        elif name=='ALT frequency rank reversal':
            label='Comparable sites with a reversal of ALT frequency ranks across ancestry groups'
        elif name=='Multiple ALTs only after pooling':
            label='Resolved sites with multiple ALTs observed only after pooling ancestry groups'
        elif name==ALT_DISTANCE and r['population']=='ALL' and r['analysis'] in (
                'shared AF / PHRED / all_available','shared AF / SPLICE / all_available'):
            label='Reported extra ALT versus rival, relative to top ALT ('+r['analysis'].split(' / ')[1]+', shared AF)'
        elif name==LOW_PAIR and r['population']=='ALL' and r['analysis']=='native / PHRED / equal_reported_AN':
            label='Three observed ALTs, lower-frequency pair contrast at equal reported AN'
        elif section=='Local AVI landscape' and r['population']=='ALL' and r['analysis']=='Shared AF, masked':
            label='Near–far AVI gradient difference in cases versus controls (shared AF, masked)'
        elif section=='HERV families' and r['analysis']=='shared AF, masked':
            label=f"{name} enrichment (observed / expected on shared, masked support)"
        if not label:
            continue
        pct=r['unit']=='fraction'
        def estimate(v):
            x=number(v)
            return ('—' if x is None else f'{100*x:.2f}%' if pct else display(x))
        value=estimate(r['estimate'])
        if number(r['ci_low']) is not None and number(r['ci_high']) is not None:
            value+=f" ({estimate(r['ci_low'])}, {estimate(r['ci_high'])})"
        subject=r['population'] if r['cohort']=='gnomAD → All of Us' else {'gnomad':'gnomAD','allofus':'All of Us'}.get(r['cohort'],r['cohort'])
        groups[label].append((subject,value,r['table']))
    return groups


def overview_html(groups):
    parts=['<h3>Selected contrasts</h3><table><tr><th>Question or contrast</th><th>Estimate (95% CI when available)</th></tr>']
    for label,values in groups.items():
        effects=' · '.join(f'<a href="{html.escape(path,quote=True)}">{html.escape(subject)}</a> {html.escape(value)}'
                           for subject,value,path in values)
        parts.append(f'<tr><td>{html.escape(label)}</td><td>{effects}</td></tr>')
    return ''.join(parts)+'</table>' if groups else ''


def publish(root,data,groups,status):
    write_tsv(root/'highlights.tsv',FIELDS,data)
    lines=['# Allele3 manuscript findings','',
           '[Full report](index.html) · [Estimates and denominators](highlights.tsv) · [Step 5 availability](cross_cohort/status.tsv)','',
           '## Selected contrasts','']
    for label,values in groups.items():
        effects=' · '.join(f'[{cell(subject)}]({path}) {value}' for subject,value,path in values)
        lines.append(f'- **{label}** — {effects}')
    lines+=['','Intervals are 95% when available. Count denominators and selection criteria appear below.','',
           '## Step 5 output','',
           '| Population | Analysis | Status | Chromosomes | Files |','|---|---|---|---|---|']
    for r in status:
        pop=r['population']
        files=[]
        if r['files']:
            signed=r['component']=='signed_profiles'
            folder=f'cross_cohort/{pop}/'+('signed/' if signed else '')
            files=[f'[{name}]({folder}{name})' for name in r['files'].split(',')]
        lines.append('| '+' | '.join((pop,r['component'],r['status'],r['chromosome_scope'],' · '.join(files) or cell(r['detail'])))+' |')
    groups=defaultdict(list)
    for r in data: groups[r['section']].append(r)
    for section,rs in groups.items():
        lines+=['',f'## {section}','','| Result | Cohort / population | Analysis | Estimate (95% CI) | Unit | Counts | Evidence |',
                '|---|---|---|---:|---|---|---|']
        for r in rs:
            value=display(r['estimate'])
            if number(r['ci_low']) is not None and number(r['ci_high']) is not None:
                value+=f" ({display(r['ci_low'])}, {display(r['ci_high'])})"
            count=' / '.join(display(r[k]) for k in ('numerator','denominator') if r[k] is not None)
            if r['n'] is not None: count=('N='+display(r['n']))+('; denominator '+count if count else '')
            location=' / '.join(str(x) for x in (r['cohort'],r['population']) if x and x not in ('NA','unrecorded'))
            lines.append('| '+' | '.join((cell(r['result']),cell(location),cell(r['analysis']),value,
                              cell(r['unit']),count,f"[Table]({r['table']})"))+' |')
    lines+=['','## Scope','',
         'Frequency balance compares the prespecified discovery MAF bins. The outcome is an additional ALT reported by All of Us among sites where it confirms the gnomAD anchor.',
         'The ALT-choice endpoint compares a reported ALT with its possible rival. The signed-profile endpoint compares the additional ALT with the anchor and REF on the same molecular readouts.',
         'Shared sites can contribute to both resources. Equal reported AN does not establish joint genotyping. Counts of eligible, observed or callable bases retain their source definitions.',
         'Effect estimates, uncertainty and insufficiently supported contrasts are retained irrespective of direction or significance.',
         '','## Tables and figures','']
    for path in sorted(root.iterdir()):
        if path.is_file() and path.suffix in ('.tsv','.png','.svg','.pdf') and path.name!='highlights.tsv':
            lines.append(f'- [{path.name}]({path.name})')
    (root/'HIGHLIGHTS.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')


def cross_figure(root,cross):
    import matplotlib.pyplot as plt
    labels=['01_05','05_10','10_20','20_30','30_40','40_50']
    groups=[(pop,run) for pop,run in cross.items() if run['data'].get('rates.tsv')]
    if not groups: return None
    fig,axs=plt.subplots(len(groups),1,figsize=(7.6,2.8*len(groups)+.7),squeeze=False,layout='constrained')
    for ax,(pop,run) in zip(axs.flat,groups):
        rates=run['data']['rates.tsv']
        cut=run['settings'].get('high_PHRED','?')
        for category,name,color in [('lower',f'AVI < {cut}','#116768'),('high',f'AVI ≥ {cut}','#ad5331'),('missing','AVI missing','#717880')]:
            series={r['MAF_bin']:number(r['risk_any']) for r in rates if r['impact']==category}
            if any(v is not None for v in series.values()):
                ax.plot(range(6),[100*series[b] if series.get(b) is not None else float('nan') for b in labels],
                        marker='o',label=name,color=color)
        ax.set_xticks(range(6),['1–5','5–10','10–20','20–30','30–40','40–50'])
        ax.set_title(pop+' · '+run['scope'],loc='left',fontsize=10)
        ax.set_ylabel('Sites with an extra ALT (%)')
        if ax.lines: ax.legend(frameon=False)
    axs[-1,0].set_xlabel('gnomAD minor allele frequency (%)')
    fig.suptitle('Additional ALTs reported in All of Us at confirmed gnomAD anchors')
    fig.savefig(root/'F9_cross_cohort_rates.png',dpi=220)
    plt.close(fig)
    return 'Observed fractions among peer-confirmed sites by discovery MAF and anchor AVI. Stratum-adjusted risk ratios and chromosome-jackknife intervals are reported in the step 5 estimates.'


def html_section(status,groups):
    links=['<h2 id="findings">Manuscript findings</h2><p><a href="HIGHLIGHTS.md">Findings by question (Markdown)</a> · '
           '<a href="highlights.tsv">Effect estimates, intervals and denominators</a> · '
           '<a href="cross_cohort/status.tsv">Step 5 availability</a></p>']
    for row in status:
        pop=row['population']
        signed=row['component']=='signed_profiles'
        label=html.escape(pop+(' signed molecular profiles' if signed else ' cross-cohort tests'))
        if row['files']:
            names=row['files'].split(',')
            base=f'cross_cohort/{pop}/'+('signed/' if signed else '')
            products=' · '.join(f'<a href="{base}{n}">{n}</a>' for n in names)
            links.append(f'<p><b>{label}</b> ({html.escape(row["chromosome_scope"])}, {html.escape(row["status"])}) · {products}</p>')
        else:
            links.append(f'<p>{label} · {html.escape(row["status"])} · {html.escape(row["detail"])}</p>')
    return ''.join(links)+overview_html(groups)
