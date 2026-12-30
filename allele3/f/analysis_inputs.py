#!/usr/bin/env python3
"""Collect the verified numeric inputs for the final rank and ancient analyses."""
import argparse
from collections import defaultdict
import json
import os
from pathlib import Path

from research_common import number,open_text

import csv
from all_workflow import MODULE
from gu_segments import COHORTS


# Discover published tables and reports without entering genotype or scheduler stores.
MODULES = ('hotspots', 'density', 'herv_enrichment', 'base_occupancy', 'base_simulation',
           'enrich_test', 'allele_test', *MODULE.values())
EXTENSIONS = ('.tsv', '.tsv.gz', '.csv', '.bed', '.bed.gz', '.html', '.pdf', '.png', '.svg',
              '.json', '.sscore', '.eigenval')
SKIP = {'tmp', 'jobs', 'logs', 'qc', 'metadata', 'artifacts', 'shards', 'samples', 'scenarios',
        'variants', 'raw', 'segments', 'uncallable', 'basis', 'runtime', 'history', 'previous',
        'enrichment', 'study'}


def has_modules(path):
    return any((path / name).is_dir() for name in MODULES)


def envdir(name, default):
    return Path(os.environ.get(name) or default).expanduser().resolve()


def public_files(root):
    if not root.is_dir():
        return
    for parent, dirs, names in os.walk(root):
        dirs[:] = sorted(d for d in dirs if d not in SKIP and not d.startswith('.')
                         and not (Path(parent) / d).is_symlink())
        for name in sorted(names):
            if name.startswith('.') or not name.endswith(EXTENSIONS):
                continue
            path = Path(parent) / name
            if path.is_file():
                yield path


class Source:
    def __init__(self, key, root, *, target=None, reference=None, gu_cohort='', receipts=()):
        self.key, self.root = key, root.resolve()
        self.target, self.reference = target, reference
        self.gu_cohort = gu_cohort
        self.files = {}
        self.receipt = None
        self.meta = {}
        self.status = 'missing'
        self.problem = ''
        self.excluded_stages = set()
        for path in public_files(self.root):
            self.files[str(path.relative_to(self.root))] = path
        for name in ('metadata/sample_audit.tsv.gz', 'metadata/sample_metadata.tsv', 'AVAILABILITY.json',
                     'metadata/audit.tsv', 'metadata/calibration.tsv', 'metadata/manifest.json',
                     'metadata/pipeline_status.json', 'qc/manifest.json', 'qc/request.json'):
            path = self.root / name
            if path.is_file():
                self.files[name] = path
        # Native snapshots mirror public files. Only index scientific rows which
        # were published solely under artifacts, using the producer's own map.
        layout = self.root / 'metadata/layout.json'
        if layout.is_file():
            try:
                info = json.loads(layout.read_text())
            except (ValueError,OSError) as ex:
                info = {}
                self.problem = f'Unreadable layout: {ex}'
            for native, mapped in info.get('native_to_public', {}).items():
                path = self.root / mapped
                if (mapped.startswith('artifacts/') and (len(Path(native).parts) == 1 or native.startswith(('results/', 'reports/', 'figures/')))
                        and path.name.endswith(EXTENSIONS) and path.is_file()):
                    self.files.setdefault(native, path)
        names = (*receipts, 'metadata/manifest.json', 'qc/manifest.json', 'PRODUCT.json')
        for name in names:
            path = self.root / name
            if path.is_file():
                self.receipt = path
                try:
                    self.meta = json.loads(path.read_text())
                    if not isinstance(self.meta, dict):
                        raise ValueError('Expected an object')
                except (OSError, ValueError) as ex:
                    self.meta = {}
                    self.problem = f'Unreadable receipt {path}: {ex}'
                break
        if self.receipt or self.files:
            self.status = str(self.meta.get('status', 'files_only'))
        elif self.root.is_dir():
            self.status = 'no_public_products'
        build = self.meta.get('genome_build', self.meta.get('build'))
        if isinstance(build, (str, int)) and str(build).lower() not in ('38', 'b38', 'hg38', 'grch38'):
            self.problem = f'Build in receipt: {build}'
        for field, expected in [('target', target), ('ref', reference)]:
            if expected and self.meta.get(field) and self.meta[field] != expected:
                self.problem = f'{field} in receipt is {self.meta[field]}, expected {expected}'
        if self.status != 'files_only' and not self.status.startswith('complete'):
            self.problem = self.problem or self.status
        if key == 'herv_enrichment':
            stage_file = self.root / 'metadata/pipeline_status.json'
            if stage_file.is_file():
                try:
                    pipeline = json.loads(stage_file.read_text())
                    stages = pipeline.get('stages', [])
                    self.excluded_stages.update(pipeline.get('configuration', {}).get('disabled_stages', []))
                    if isinstance(stages, dict):
                        stages = [dict(v,stage=k) for k,v in stages.items()]
                except (OSError,ValueError,TypeError) as ex:
                    self.problem = f'Unreadable pipeline status: {ex}'
                    stages = []
                self.excluded_stages.update(s['stage'] for s in stages if s.get('status') not in ('complete','reused'))
        self.population = self.meta.get('population') or 'unrecorded'
        self.profile_disabled = False
        if reference == 'alphagenome' and self.receipt:
            request = self.receipt.with_name('request.json')
            if request.is_file():
                try:
                    self.profile_disabled = json.loads(request.read_text()).get('parameters',{}).get('profile_sites') == 0
                except (OSError,ValueError) as ex:
                    self.problem = f'Unreadable request: {ex}'

    def get(self, *names):
        if self.problem:
            return None
        for name in names:
            if '_exclude_mask.' in name and 'outputs' in self.meta and name not in self.meta['outputs']:
                continue
            if (name=='gradient_heterogeneity.tsv' and 'outputs' in self.meta
                    and name not in self.meta['outputs']):
                continue
            if self.profile_disabled and Path(name).name.startswith('avi_distance'):
                continue
            stage = Path(name).name.split('.')[0]
            if name in self.files and stage not in self.excluded_stages:
                return self.files[name]
        return None


def discover(args):
    analysis = args.analysis_root
    nested = analysis / 'main'
    default = envdir('ALLELE_RESULT_ROOT', nested)
    notes = []
    roots = [args.result_root or default]
    main = roots[0]

    def product(relative):
        return main / relative

    notes.append('Source roots, in priority order: ' + ', '.join(map(str, roots)) +
                 '. Each cohort/reference uses a single source product; see the module inventory.')
    scans = args.scan_root or envdir('ALLELE_SUMMARY_STORE', analysis / '3.allele3_scan')
    avi = args.avi_root or envdir('ALLELE_AVI_STORE', analysis / '4.avi_scan')
    gen = envdir('DIR_GEN', analysis.parent / 'gen')
    pca = args.pca_root or envdir('PCA3D_OUT', gen / 'ancient/38/pca3d')
    herv = args.herv_root or envdir('ALLELE_HERV_SCAN_STORE', analysis / '2.herv_scan')
    herv_scan = herv
    used={}
    inventory=main/'study_inputs.tsv'
    if inventory.is_file():
        with inventory.open() as handle:
            used={r['source']:Path(r['path']) for r in csv.DictReader(handle,delimiter='\t')
                  if r['status']=='ready' and Path(r['path']).exists()}
        if not args.pca_root:pca=used.get('pca',pca)
        if not args.avi_root:avi=used.get('avi',avi)
    sources = {}
    def add(key, path, **kwargs):
        sources[key] = Source(key, path, **kwargs)
    add('pca', pca)
    add('pca_study', envdir('PCA3D_STUDY_OUT', pca / 'study'), receipts=('study.json',))
    add('herv_scan', herv, receipts=('qc/summary.json',))
    add('avi_scan', avi)
    add('detailed_scan', used.get('detailed',envdir('ALLELE_SCAN_STORE', scans / 'gnomad_detailed')))
    for key in ('hotspots', 'density', 'herv_enrichment', 'base_simulation'):
        add(key, product(key))
    for key in ('space', 'allele_time'):
        add(key, product(Path('base_occupancy') / key))
    occupancy = {path.name for root in roots if (root / 'base_occupancy').is_dir()
                 for path in (root / 'base_occupancy').iterdir() if path.is_dir()}
    for name in sorted(occupancy - SKIP - {'space','allele_time'}):
        if not name.startswith('.'):
            add('occupancy/' + name, product(Path('base_occupancy') / name))
    add('study_inventory',main)
    add('archaic_carriers',product(Path('archaic_carrier_genotypes')/'1kg'),target='1kg',reference='archaic',receipts=('availability.json',))
    for target in args.targets:
        add('scan/' + target, scans/target if args.scan_root else used.get(target,scans/target), target=target)
        add('allele_test/' + target, product(Path(MODULE['alleles']) / target), target=target)
        for cohort in COHORTS:
            add('archaic/'+cohort+'/'+target,product(Path(MODULE['archaic'])/cohort/target),
                target=target,reference='archaic',gu_cohort=cohort)
        for reference in ('alphagenome', 'herv'):
            path = product(Path(MODULE[reference]) / target)
            add(reference + '/' + target, path, target=target, reference=reference)
        for ref, module in MODULE.items():
            folders={p.name for root in roots if (root/module).is_dir()
                     for p in (root/module).glob(target+'_*') if p.is_dir()}
            for folder in sorted(folders):
                if folder==target+'_mean_adjusted' or folder.startswith(target+'_shared_af_'):
                    add('study/'+ref+'/'+folder,product(Path(module)/folder),target=target,reference=ref)
    status_file=main/'study_status.tsv'
    if status_file.is_file():
        with status_file.open() as handle:
            for row in csv.DictReader(handle,delimiter='\t'):
                if row['design']=='core':key=row['module']
                elif row['design']=='primary' and row['reference']=='archaic':key='archaic/'+row['gu_cohort']+'/'+row['target']
                elif row['design']=='primary':key=('allele_test' if row['reference']=='alleles' else row['reference'])+'/'+row['target']
                elif row['design']=='individual_followup':key='archaic_carriers'
                else:key='study/'+row['reference']+'/'+Path(row['out']).name
                if key in sources and row['status']!='complete':
                    sources[key].status=row['status']
                    sources[key].problem=row['reason'] or 'Unavailable in this run'
    return main, sources, notes


def band(value):
    try:
        lo, hi = map(int, value.split(','))
        if 0 <= lo < hi:
            return lo, hi
    except ValueError:
        pass
    raise argparse.ArgumentTypeError('Use two ordered bp limits, e.g. 0,1000')


def path_arg(value):
    return Path(value).expanduser().resolve()


def options(argv):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--analysis-root', type=path_arg, default=envdir('ALLELE_ANALYSIS_ROOT', Path(os.environ.get('ANALYSIS_ROOT','.'))/'allele3'),
                   help='Project analysis directory containing main/ and 3.allele3_scan/')
    p.add_argument('--result-root', type=path_arg, help='Exact directory containing the AVI, HERV, archaic and hotspot modules.')
    p.add_argument('--cross-cohort-root',type=path_arg,help='Directory containing the completed step 5 population folders [main/cross_cohort].')
    p.add_argument('--out', type=path_arg, help='Paper directory [paper/ inside the project]')
    p.add_argument('--scan-root', type=path_arg, help='3.allele3_scan directory containing gnomad/ and allofus/')
    p.add_argument('--pca-root', type=path_arg, help='Permanent pca3d directory')
    p.add_argument('--herv-root', type=path_arg, help='Completed 1KG HERV scan or archive')
    p.add_argument('--avi-root', type=path_arg, help='Completed 4.avi_scan directory')
    p.add_argument('--targets', default='gnomad,allofus', help='Comma-separated gnomad,allofus,custom')
    p.add_argument('--near', type=band, default=(0,1000), help='Near band inner,outer bp [0,1000]')
    p.add_argument('--far', type=band, default=(100000,1000000), help='Far band inner,outer bp [100000,1000000]')
    p.add_argument('--bootstrap', type=int, default=1000, help='Chromosome bootstrap draws for T4 only [1000]')
    p.add_argument('--seed', type=int, default=20261115)
    p.add_argument('--grch', choices=['38'], default='38')
    a = p.parse_args(argv)
    a.targets = list(dict.fromkeys(t.strip() for t in a.targets.split(',')))
    if set(a.targets)-{'gnomad','allofus','custom'}:
        p.error('Choose --targets from gnomad,allofus,custom')
    if a.near[1] > a.far[0] or a.bootstrap < 20 or a.seed < 0:
        p.error('Use disjoint ordered bands, at least 20 bootstrap draws and a nonnegative seed')
    a.out = a.out or a.analysis_root/'paper'
    return a


class Report:
    def __init__(self, a, stage, sources):
        self.a, self.stage, self.sources = a, stage, sources
        self.tables = defaultdict(list)
        self.coverage, self.figures = [], {}

    def check(self, source, label, path, status, n=None, detail=''):
        self.coverage.append(dict(product=label, source=source.key, status=status, rows=n,
                                  detail=detail or source.problem, path=str(path or source.root)))

    def table(self, key, source, names, required=(), transform=None):
        path = source.get(*names)
        if not path:
            stage = Path(names[0]).name.split('.')[0]
            detail = source.problem or ('Upstream stage unavailable: '+stage if stage in source.excluded_stages else 'Missing '+names[0])
            if source.profile_disabled and 'avi_distance' in names[0]:
                detail = 'Distance profiles disabled in upstream request'
            self.check(source,key,None,'unavailable',detail=detail)
            return
        try:
            before = path.stat()
            records = list(transform(path) if transform else rows(path,required))
        except (ValueError, KeyError, OSError, EOFError) as ex:
            self.check(source,key,path,'unreadable',detail=str(ex))
            return
        after = path.stat()
        if (before.st_size,before.st_mtime_ns) != (after.st_size,after.st_mtime_ns):
            raise RuntimeError(f'Input changed during the read: {path}. Rerun after the producer finishes.')
        self.check(source,key,path,'present' if records else 'header_only',len(records))
        for row in records:
            self.tables[key].append(dict(row, source=source.key, target=source.target or row.get('target','NA'),
                                         receipt_status=source.status, reference=source.reference or row.get('reference','NA'),
                                         population=row.get('population',source.population),
                                         **({'gu_cohort':source.gu_cohort} if source.gu_cohort else {})))

    def calculate(self):
        # Resolve only numeric products used for the modern and historical analyses.
        for key,src in self.sources.items():
            if key.startswith('study/') and not key.endswith('_mean_adjusted') and src.reference!='alleles':
                self.table('T8_matched_cohort_enrichment',src,['enrichment.tsv'])
        for target in self.a.targets:
            scan=self.sources['scan/'+target]
            self.table('T1_scan_counts',scan,['population_summary.tsv'])
            self.table('S14_population_patterns',scan,['population_patterns.tsv'])
            for src in self.sources.values():
                if src.target==target and (src.key in ('alphagenome/'+target,'herv/'+target) or src.gu_cohort):
                    self.table('T2_region_enrichment',src,['enrichment.tsv'],('region','outcome','sensitivity','oe'))
        for key,module,name in [
            ('S23_ancient_coverage','herv_enrichment','time.catalog_coverage.tsv'),
            ('S23_ancient_coverage','allele_time','catalog_coverage.tsv'),
            ('S8_allele_time','allele_time','fixed_panel_family_trajectories.tsv'),
            ('S8_allele_time','herv_enrichment','time.fixed_panel_family_trajectories.tsv'),
            ('S13_joint_time','herv_enrichment','time.joint_measurability_funnel.tsv')]:
            self.table(key,self.sources[module],[name])
        self.table('S24_herv_time_models',self.sources['herv_enrichment'],['time.joint_person_models.tsv'],transform=time_models)
        self.pca()

    def pca(self):
        source = self.sources['pca']
        path = source.get('tables/atlas/original_points.tsv.gz','pca/atlas/original_points.tsv.gz',
                          'atlas/original_points.tsv.gz','original_points.tsv.gz')
        if path:
            points = rows(path,['pc1','pc2','age_bp','cohort'])
        else:
            coordinates = source.get('coordinates/all.sscore','pca/all.sscore')
            metadata = source.get('tables/sample_metadata.tsv','metadata/sample_metadata.tsv')
            if coordinates and metadata:
                from pca_plot import read_coordinate_source
                path = coordinates
                try:
                    payload,_ = read_coordinate_source(coordinates,metadata)
                except (ValueError,KeyError,OSError) as ex:
                    self.check(source,'S1_pca_counts',path,'unreadable',detail=str(ex))
                    return
                points = payload['points']
            else:
                # The space table is an explicitly different sample frame.
                source = self.sources['space']
                path = source.get('metadata/sample_audit.tsv.gz','sample_audit.tsv.gz')
                if not path:
                    self.check(self.sources['pca'],'S1_pca_counts',None,'unavailable',
                               detail='No published PC points, usable coordinate/metadata pair or space sample audit')
                    return
                points = (dict(r,pc1=r['PC1'],pc2=r['PC2']) for r in rows(path,['PC1','PC2','age_bp','cohort','eligible'])
                          if str(r['eligible']).lower() in ('1','true'))
        try:
            plotted=[]
            for row in points:
                pc1,pc2,age=(number(row.get(k)) for k in ('pc1','pc2','age_bp'))
                if None not in (pc1,pc2,age) and age>=0 and row.get('cohort') in ('ancient','modern'):
                    plotted.append(dict(cohort=row['cohort'],pc1=pc1,pc2=pc2,age_bp=age,source=source.key))
            if getattr(self.a,'numeric_only',False):
                from collections import Counter
                hist=Counter((r['cohort'],int(r['age_bp']//1000)) for r in plotted)
                result=[dict(cohort=c,age_from_bp=i*1000,age_to_bp_exclusive=(i+1)*1000,n_plotted=n) for (c,i),n in sorted(hist.items())]
            else:
                raise ValueError('This collector only accepts numeric inputs')
        except (ValueError,KeyError,OSError,EOFError) as ex:
            self.check(source,'S1_pca_counts',path,'unreadable',detail=str(ex))
            return
        self.check(source,'S1_pca_counts',path,'present' if result else 'no_eligible_points',len(result))
        if result:
            self.tables['S1_pca_points'] = plotted
            self.tables['S1_pca_counts'] = [dict(r,source=source.key) for r in result]
            self.figures['S1_pca_time'] = f'PC1 and PC2 are genetic coordinates. The vertical axis uses recorded sample age. Sample frame: {source.key}.'


"""Derived summaries of frozen windows and chromosome-paired AVI profiles."""

# Paper tables




def rows(path, required=()):
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        missing = set(required) - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f'{path} lacks columns {sorted(missing)}')
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f'{path}: incomplete TSV row at line {reader.line_num}')
            yield row


def time_models(path):
    # Some original fields list every individual in the model. Keep only
    # estimates and QC suitable for a manuscript table.
    fields = ('family','partition','role','membership_scope','region','measure','estimand','model',
              'units','n','n_eff','n_fixed_pairs','estimate','se','ci_low','ci_high','p','q',
              'status','reason','genetic_adjustment','inference_scope','n_chromosome_sensitivity',
              'chromosome_jackknife_se','chromosome_sensitivity_status')
    prior = csv.field_size_limit()
    try:
        csv.field_size_limit(max(prior,64*1024*1024))
        for row in rows(path,('estimate','q','membership_scope','role','n_fixed_pairs')):
            yield {key:row.get(key,'NA') for key in fields}
    finally:
        csv.field_size_limit(prior)


import io, hashlib, pandas as pd
from integrated_modules import locked
import rank_analysis,turnover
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

def collect(a,stage):
    a.numeric_only=True
    root,sources,notes=discover(a)
    for src in sources.values():
        if a.out.is_relative_to(src.root) or src.root.is_relative_to(a.out/'main'):
            raise ValueError('Publication and input trees overlap')
    r=Report(a,stage,sources)
    # Numerical tables are built with the original product/receipt checks.
    # Limit computation to evidence used in the paper.
    r.calculate()
    pd.DataFrame(r.coverage).to_csv(stage/'qc/coverage.tsv',sep='\t',index=False)
    data={}
    for name in CORE:
        if not r.tables.get(name):
            if name in ('S14_population_patterns','S13_joint_time','S24_herv_time_models','S8_allele_time','S23_ancient_coverage'):continue
            raise ValueError('Incomplete input '+name+'. Inspect scan and study receipts.')
        data[name]=pd.read_table(io.StringIO(pd.DataFrame(r.tables[name]).to_csv(sep='\t',index=False)))
    for name in ('hypotheses','population','spectrum'):
        if not (root/name).is_dir():raise FileNotFoundError(str(root/name))
    return add_inputs(data,root)


def freeze(root,dest):
    import contextlib
    dest.mkdir(parents=True,exist_ok=True)
    a=options(['--analysis-root',str(root)])
    products=a.result_root or envdir('ALLELE_RESULT_ROOT',root/'main')
    with contextlib.ExitStack() as locks:
        for name in ('hypotheses','population','spectrum'):
            locks.enter_context(locked(products/('.'+name+'.lock'),shared=True))
        (dest/'qc').mkdir(exist_ok=True)
        data=collect(a,dest)
        from storage import seal
        target=dest/'source'
        target.mkdir()
        for name,frame in sorted(data.items()):
            frame.to_csv(target/(name+'.tsv'),sep='\t',index=False,na_rep='NA')
        seal(target,'Source')
