"""Cohort analyses and hypothesis tests used by the public workflow planner."""

# Integrated modules
import argparse
import contextlib
import csv
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

from research_common import atomic_json

HERE = Path(__file__).resolve().parent
POPS = ('ALL', 'AFR')
CHRS = [f'chr{i}' for i in range(1, 23)]


def load(path):
    return json.loads(path.read_text())


@contextlib.contextmanager
def locked(path, shared=False, *, blocking=True):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('a') as handle:
        mode = fcntl.LOCK_SH if shared else fcntl.LOCK_EX
        fcntl.flock(handle, mode if blocking else mode | fcntl.LOCK_NB)
        yield


def recover(dest):
    backup = dest.parent/('.'+dest.name+'.previous')
    if backup.exists():
        if dest.exists():
            shutil.rmtree(backup)
        else:
            backup.rename(dest)
    return backup


def publish(stage, dest):
    backup = recover(dest)
    if dest.exists():
        dest.rename(backup)
    try:
        stage.rename(dest)
    except BaseException:
        if backup.exists():
            backup.rename(dest)
        raise
    if backup.exists():
        shutil.rmtree(backup)


def table(path, required):
    with path.open() as handle:
        header = next(csv.reader(handle, delimiter='\t'), [])
    return set(required.split()) <= set(header)


def current(record):
    path = Path(record['path'])
    if not path.exists():  # Frozen archive; the caller separately checks configured roots.
        return bool(record['size'] >= 0 and record['mtime_ns'] > 0)
    stat = path.stat()
    return (stat.st_size, stat.st_mtime_ns) == (record['size'], record['mtime_ns'])


def engine_digest(name):
    files=['research_common.py','cross_cohort_anchor.py']
    files.extend(['avi_stream.cpp','avi_scan.py','0.common.py'] if name=='cross_cohort' else ['pooling_sampling.py'])
    return hashlib.sha256(b''.join((HERE/f).read_bytes() for f in files)).hexdigest()


def product_inventory(directory):
    if (directory/'ALL').is_dir():
        roots=[directory/pop for pop in POPS]
        summaries=['settings.json','rates.tsv','estimates.tsv','eligibility.tsv','profile_targets.tsv']
        shards=['complete.json','counts.tsv','choice.tsv','qc.tsv','profile_targets.tsv']
    else:
        roots=[directory]
        summaries=['complete.json','sampling.tsv','chromosome_counts.tsv','eligibility.tsv']
        shards=['complete.json','counts.tsv','flow.tsv']
    paths=[root/file for root in roots for file in summaries]
    paths.extend(root/'shards'/c/file for root in roots for c in CHRS for file in shards)
    return {str(p.relative_to(directory)): [s.st_size,s.st_mtime_ns] for p in paths for s in [p.stat()]}


def incompatibility(path, name):
    """Return the first incompatibility, or None for a reusable complete product."""
    def check_tables(root, mapping):
        for file, columns in mapping.items():
            if not table(root/file, columns):
                raise ValueError(f'{root/file}: expected columns {columns}')
    try:
        ledger=path/'workflow.json'
        if ledger.is_file():
            meta=load(ledger)
            if 'engine' in meta and (meta['engine']!=engine_digest(name) or meta['products']!=product_inventory(path)):
                return f'{ledger}: analysis code or product inventory changed'
        summary=Path(os.environ['ALLELE_SUMMARY_STORE'])
        resolved={}
        from product_paths import data_path
        def atlas_matches(directory,chrom,record):
            from avi_scan import resolve_vcf
            try:
                actual=resolve_vcf(directory,chrom)
            except ValueError:
                return True
            return actual.resolve()==Path(record['path'])

        def source_matches(record, group, pop, chrom):
            folder=summary/group
            if group not in resolved:
                locations=[data_path(folder,'qc'),folder/'qc',folder/'metadata']
                manifest=next((d/'manifest.json' for d in locations if (d/'manifest.json').is_file()),None)
                resolved[group]=load(manifest) if manifest else None
            manifest=resolved[group]
            if manifest is not None:
                if (manifest['status']!='complete' or manifest['build']!='GRCh38' or manifest['target']!=group
                        or pop not in manifest['populations']):
                    return False
                paths={r['chrom']:Path(r['file']) for r in manifest['shards']}
                recorded=paths[chrom]
                local=folder/'shards'/recorded.name
                candidate=local if local.is_file() else folder/recorded
                if candidate.is_file() and candidate.resolve()!=Path(record['path']):
                    return False
            return current(record)
        if name == 'population':
            meta = load(path/'complete.json')
            if (meta['chromosomes'] != CHRS or meta['max_ac'] != 10 or len(meta['groups']) < 2
                    or meta['status'] not in ('complete', 'no_eligible_sites') or not current(meta['manifest'])
                    or not Path(meta['manifest']['path']).is_relative_to(Path(os.environ['ALLELE_SUMMARY_STORE']).resolve())):
                return f'{path}/complete.json: chromosome scope, AC cap, status, groups or source manifest differs'
            check_tables(path, {'sampling.tsv':'rarer_AC sites expected_high',
                                'chromosome_counts.tsv':'chrom sites', 'eligibility.tsv':'chrom classification sites'})
            for chrom in CHRS:
                shard=path/'shards'/chrom
                meta2=load(shard/'complete.json')
                if (meta2['max_ac']!=10 or meta2['groups']!=meta['groups'] or not source_matches(meta2['input'],'gnomad','ALL',chrom)):
                    return f'{shard}: population parameters or shard inputs differ'
                check_tables(shard, {'counts.tsv':'chrom sites', 'flow.tsv':'chrom classification sites'})
        else:
            for pop in POPS:
                root=path/pop
                meta=load(root/'settings.json')
                expected=dict(population=pop, chromosomes=CHRS, min_gnomad_AN=10000, min_peer_AF=.0001,
                              high_PHRED=10, panel_per_chrom=100)
                if any(meta[k]!=v for k,v in expected.items()):
                    return f'{root}/settings.json: population, autosomes or thresholds differ'
                masks=[os.environ[k] for k in ('ALLELE_LOW_MAPPABILITY_BED','ALLELE_REPEAT_MASK_BED')]
                for key, value in [('summary_root',os.environ['ALLELE_SUMMARY_STORE']),('atlas',os.environ['ALLELE_ATLAS_DIR']),
                                   ('fasta',os.environ['ALLELE_FASTA'])]:
                    if Path(meta[key]).resolve()!=Path(value).resolve():
                        return f'{root}/settings.json: {key} differs from the configured path'
                if list(map(Path, meta['masks']))!=list(map(Path, masks)):
                    return f'{root}/settings.json: exclusion masks differ'
                check_tables(root, {'estimates.tsv':'endpoint contrast estimate', 'rates.tsv':'MAF_bin tested extra_one extra_two',
                                    'profile_targets.tsv':'chrom pos anchor extra rival', 'eligibility.tsv':'chrom reason n'})
                for chrom in CHRS:
                    shard=root/'shards'/chrom
                    rec=load(shard/'complete.json')
                    if (rec['population']!=pop or rec['min_an']!=10000 or rec['af']!=.0001 or rec['phred_cut']!=10
                            or rec['panel_per_chrom']!=100 or len(rec['inputs'])!=10 or not all(map(current,rec['inputs'][2:6]))
                            or not source_matches(rec['inputs'][0],'gnomad',pop,chrom)
                            or not source_matches(rec['inputs'][1],'allofus',pop,chrom)
                            or not atlas_matches(meta['atlas'],chrom,rec['inputs'][2])):
                        return f'{shard}: population, thresholds, Atlas or shard inputs differ'
                    check_tables(shard, {'counts.tsv':'chrom tested extra_one extra_two','choice.tsv':'chrom score wins',
                                         'qc.tsv':'chrom reason n','profile_targets.tsv':'chrom pos anchor extra rival'})
        return None
    except (OSError, KeyError, TypeError, ValueError) as exc:
        return f'{path}: {exc}'


def compatible(path, name):
    return incompatibility(path, name) is None


def run_py(script, *args):
    env = dict(os.environ)
    env['PYTHONPATH'] = os.pathsep.join([str(HERE), str(HERE/'hypotheses'), env.get('PYTHONPATH','')])
    subprocess.run([sys.executable, str(HERE/script), *map(str,args)], env=env, check=True)


def cohort(results, name, workers, force):
    dest=results/name
    if not force and compatible(dest,name):
        action='reused'
    else:
        # Keep native chromosome checkpoints across interrupted attempts.
        stage=results/('.'+name+'.rebuild')
        stage.mkdir(exist_ok=True)
        common=['--summary-root',os.environ['ALLELE_SUMMARY_STORE'],'--workers',workers]
        if name=='population':
            run_py('pooling_sampling.py', *common, '--out', stage)
        else:
            if not Path(os.environ['ALLELE_REPEAT_MASK_BED']).is_file():
                subprocess.run(['bash',str(HERE/'prepare_repeat_mask.sh')],check=True)
            for pop in POPS:
                run_py('cross_cohort_anchor.py', *common, '--population',pop,'--out',stage/pop,
                       '--atlas',os.environ['ALLELE_ATLAS_DIR'],'--fasta',os.environ['ALLELE_FASTA'],
                       '--exclude-bed',os.environ['ALLELE_LOW_MAPPABILITY_BED'],'--exclude-bed',os.environ['ALLELE_REPEAT_MASK_BED'])
        if not compatible(stage,name):
            raise ValueError('Incomplete native output: '+str(stage))
        publish(stage,dest)
        action='computed'
    atomic_json(dest/'workflow.json',dict(status='complete',action=action,engine=engine_digest(name),products=product_inventory(dest),source=str(dest)))
    print(f'[{name}] {action}: {dest}',flush=True)


def hypotheses(results):
    with locked(results/'.cross_cohort.lock',shared=True):
        run(results,results/'cross_cohort')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('module',choices=('cross_cohort','population','hypotheses','spectrum'))
    p.add_argument('--result-root',type=Path,required=True)
    p.add_argument('--workers',type=int,default=4)
    a=p.parse_args()
    root=a.result_root.resolve()
    with locked(root/('.'+a.module+'.lock')):
        recover(root/a.module)
        if a.module=='spectrum':
            from spectrum import run
            run(root,a.workers)
        elif a.module=='hypotheses':
            hypotheses(root)
        else:
            cohort(root,a.module,a.workers,os.environ.get('ALLELE_REPLACE','FALSE')=='TRUE')


# Run and cache the two prespecified biological hypotheses.
from contextlib import nullcontext
import gzip
import tempfile


PRODUCTS = {
    'dose': ('effects.tsv','common_support.tsv','step5_settings.json'),
    'panel': ('matched_panel.tsv','settings.json'),
    'predict': ('profiles.tsv','features.tsv','settings.json','profile_coverage.tsv'),
    'signed': ('signed_sites.tsv','signed_estimates.tsv','inputs.json','closer_fraction_missingness_bounds.tsv'),
    'anchor_chemistry': ('class_affinity.tsv','coverage.tsv','settings.json'),
    'h1_codetection': ('conditional_fraction.tsv','codetection.tsv','settings.json'),
    'h1_threshold': ('threshold_rates.tsv','threshold_effects.tsv','case_audit.tsv','settings.json'),
    'h1_joint_gt': ('gt_summary.tsv','gt_sites.tsv','settings.json'),
    'functional_choice': ('estimates.tsv','coverage.tsv','settings.json'),
    'matched': ('conditional_OR.tsv','both_extra.tsv','orientation.tsv','site_audit.tsv')
}


# Prior receipts hashed the scheduling code as well as each scientific
# program. Reuse the original five tasks only when their exact scientific
# code, arguments, inputs and verified output inventory still match.
LEGACY_VERSIONS = {
    # Only chromosome scheduling changed. Each draw still uses the original seed.
    '337984c44b9c75ce89f2a87f02d79b9a3126fdc3cabed8e789d04763fbd67ed4': '68d72cef12c4012cc228d3e44a0da71fa186e248ab0dea92ea287e7d28c4919f',
    'b83db20cb46613a8198512c111ce7e5a95ff7daeaa556ce4e2113ea25760c35c': 'fc2a5d53ff663d7f0e60508abcd7963d14d2204aa4f7b4a2c2a4f42b1cd5e5e1',
    '68d72cef12c4012cc228d3e44a0da71fa186e248ab0dea92ea287e7d28c4919f': 'd2bc4022fe6e748645f552952fe4969517b082ff1dd78321a0ef88dcfb0a688e',
    '03b3a5ed59a2640039acdd0bb778653d403c583297ff0995a934065947f88cec': 'a86b464573d1d87279f9bfdae62ad3b54b17c51f348af25bd7698fbd97cc5ab9',
    '6a2c9f04816c82454abaee87bcfae8faebb2d580c44d9cf4e77b19d3455b089e': '9620ec67bdd2cf7073f4d5a28d7e6b14edf4d0634a79792ae7686050f95a4197',
    'bd59e5822b41510b777159342f651df0254d29986c80d0dfde25c13bcb6c2474': '1efceb725ad141ee79646cfad476f2273480b8faccd31531aee8bd95b484d127',
}


def hypothesis_entry(name):
    workers = {'matched':'signed', 'anchor_chemistry':'predict', 'h1_threshold':'h1_codetection'}
    return (workers[name], [name.replace('_', '-')]) if name in workers else (name, [])


def missing(paths):
    absent = [str(path) for path in paths if not path.exists()]
    return 'Missing input: ' + ', '.join(absent[:3]) if absent else ''


def geometry_source(root, cohort):
    from product_paths import data_path
    filename = 'allele_geometry.tsv.gz'
    manifests = (data_path(root,'qc')/'manifest.json',root/'metadata/manifest.json',
                 root/'qc/manifest.json',root/'manifest.json')
    manifest = next((p for p in manifests if p.is_file()), None)
    geometry = next((p for p in (root/filename,root/'artifacts'/filename) if p.is_file()), None)
    if manifest is None or geometry is None:
        return [], f'Missing completed geometry for {cohort}. Rebuild with ./allele3.sh alt_impact_similarity --target {cohort} --replace TRUE before hypotheses.'
    meta = load(manifest)
    if (meta.get('status'),meta.get('genome_build'),meta.get('target'),meta.get('population')) != ('complete','GRCh38',cohort,'ALL'):
        return [], 'Geometry is incomplete or has incompatible build, target or population: ' + str(manifest)
    with gzip.open(geometry,'rt') as handle:
        columns = next(csv.reader(handle,delimiter='\t'),[])
        if not handle.readline():
            return [], 'Completed geometry has no site rows: ' + str(geometry)
    required = {'chrom','pos','population','ref','scale','ranked_alts','ranked_afs',
                'n_observed_alt','n_qualified_alt','n_ranked_alt','unreported_alt',
                'unreported_evidence','prediction_alts','prediction_scores'}
    if not required <= set(columns):
        return [], f'Older geometry lacks current columns. Run ./allele3.sh alt_impact_similarity --target {cohort} --replace TRUE before hypotheses.'
    return [geometry,manifest], ''


def stamp(p):
    stat=p.stat()
    return [str(p.resolve()),stat.st_size,stat.st_mtime_ns]


def run(results, cross):
    from cross_cohort_anchor import sources
    from product_paths import data_path
    out=results/'hypotheses'
    out.mkdir(exist_ok=True)
    status=out/'status.tsv'
    status.unlink(missing_ok=True)
    report=[]
    def task(name, program, args, inputs):
        module, arguments = hypothesis_entry(program)
        code=[HERE/'hypotheses'/file for file in (module+'.py','shared.py')]
        code.extend([HERE/'0.common.py',HERE/'research_common.py'])
        if program in ('dose','h1_codetection','h1_threshold'): code.append(HERE/'publication/anchor_audit.py')
        if program=='panel': code.append(HERE/'cross_cohort_anchor.py')
        if program in ('signed','matched'): code.append(HERE/'allele_functional.py')
        if program=='h1_joint_gt': code.append(HERE/'allofus_shards.py')
        if program=='h1_threshold':
            code.extend([HERE/'hypotheses/dose.py',HERE/'cross_cohort_anchor.py'])
        version=hashlib.sha256(b''.join(p.read_bytes() for p in code)).hexdigest()
        dest=out/name
        recover(dest)
        identity=dict(version=version,args=list(map(str,args)),inputs=[stamp(p) for p in inputs])
        receipt=dest/'workflow.json'
        if receipt.exists() and os.environ.get('ALLELE_REPLACE')!='TRUE':
            meta=load(receipt)
            legacy = dict(identity,version=LEGACY_VERSIONS.get(version))
            same = meta.get('request')==identity or (legacy['version'] and meta.get('request')==legacy)
            if (same and all(p.is_file() for p in (dest/f for f in PRODUCTS[program]))
                    and meta.get('outputs')==[stamp(dest/f)[1:] for f in PRODUCTS[program]]):
                report.append([name,'reused',''])
                return dest
        with tempfile.TemporaryDirectory(dir=out,prefix='.build-') as scratch:
            stage=Path(scratch)/'result'
            run_py('hypotheses/'+module+'.py',*arguments,*args,'--out',stage)
            atomic_json(stage/'workflow.json',dict(request=identity, outputs=[stamp(stage/f)[1:] for f in PRODUCTS[program]]))
            publish(stage,dest)
        report.append([name,'complete',''])
        return dest
    cfgs=[cross/pop/'settings.json' for pop in POPS]
    rates=[cross/pop/'rates.tsv' for pop in POPS]
    counts=[cross/pop/'shards'/c/'counts.tsv' for pop in POPS for c in CHRS]
    for name, program in [('dose','dose'),('codetection','h1_codetection')]:
        reason = missing(cfgs+rates+counts)
        if reason:
            report.append([name,'unavailable',reason])
        else:
            task(name,program,['--cross-root',cross],cfgs+rates+counts)
    fasta=Path(os.environ['ALLELE_FASTA'])
    summary=Path(os.environ['ALLELE_SUMMARY_STORE'])
    masks=[Path(os.environ[k]) for k in ('ALLELE_LOW_MAPPABILITY_BED','ALLELE_REPEAT_MASK_BED')]
    refs=[fasta,Path(str(fasta)+'.fai')]
    if fasta.suffix in ('.gz','.bgz'): refs.append(Path(str(fasta)+'.gzi'))
    gtf = os.environ.get('ALLELE_MANE_GTF')
    for cohort in ('gnomad','allofus'):
        name = 'functional_choice_'+cohort
        store = results/'alt_impact_similarity'/cohort
        source_lock = data_path(store,'qc')/'research.lock'
        # A separately submitted native producer may be replacing this file.
        with locked(source_lock,shared=True) if source_lock.is_file() else nullcontext():
            geometry, reason = geometry_source(store,cohort)
            reason = reason or missing(refs)
            if reason:
                report.append([name,'unavailable',reason])
                continue
            params = ['--geometry',geometry[0],'--fasta',fasta]
            inputs = [*geometry,*refs]
            if gtf and Path(gtf).is_file():
                params.extend(['--gtf',Path(gtf)])
                inputs.append(Path(gtf))
            task(name,'functional_choice',params,inputs)
            if '--gtf' not in params:
                report[-1][2] = 'Scalar estimates only. ' + (f'Missing GTF: {gtf}' if gtf else 'MANE Select GTF not supplied.')
    targets=[cross/pop/'profile_targets.tsv' for pop in POPS]
    if missing(targets):
        report.append(['anchor_chemistry','unavailable',missing(targets)])
    else:
        task('anchor_chemistry','anchor_chemistry',['--cross-root',cross],targets)
    panels={}
    for pop in POPS:
        needed=[*refs,*masks,summary/'gnomad',summary/'allofus',cross/pop/'settings.json',cross/pop/'rates.tsv']
        reason=missing(needed)
        if not reason:
            try:
                data=[p for group in ('gnomad','allofus') for p in sources(summary,group,pop,CHRS).values()]
            except FileNotFoundError as exc:
                reason=str(exc)
            except ValueError as exc:
                if not str(exc).startswith('Missing requested chromosome'): raise
                reason=str(exc)
        if reason:
            report.append(['panel_'+pop,'unavailable',reason])
            report.append(['threshold_'+pop,'unavailable',reason])
            continue
        params=['--cross-root',cross,'--population',pop,'--summary-root',summary,'--fasta',fasta]
        for mask in masks:
            params.extend(['--exclude-bed',mask])
        panels[pop]=task('panel_'+pop,'panel',params,[cross/pop/'settings.json',cross/pop/'rates.tsv',*data,*refs,*masks])/'matched_panel.tsv'
        shards = [cross/pop/'shards'/c/'counts.tsv' for c in CHRS]
        if missing(shards):
            report.append(['threshold_'+pop,'unavailable',missing(shards)])
        else:
            panel = panels[pop]
            task('threshold_'+pop,'h1_threshold',
                 ['--cross-root',cross,'--population',pop,'--panel',panel,'--summary-root',summary],
                 [panel,cross/pop/'settings.json',cross/pop/'rates.tsv',*shards,*sources(summary,'allofus',pop,CHRS).values()])
    pattern = os.environ.get('ALLELE_CONFIRM_VCF_PATTERN')
    if pattern and panels:
        sys.path.insert(0,str(HERE/'hypotheses'))
        from h1_joint_gt import gt_inputs
        panel_files = list(panels.values())
        gt_files = gt_inputs(panel_files,pattern)
        dest = task('joint_gt','h1_joint_gt',['--panels',*panel_files,'--vcf-pattern',pattern],
                    [*panel_files,*gt_files])
        with (dest/'gt_summary.tsv').open() as handle:
            statuses = {row['status'] for row in csv.DictReader(handle,delimiter='\t')}
        if not statuses:
            report[-1][2] = 'No two-extra candidates in the available panels.'
        elif statuses <= {'missing_input_file','missing_index'}:
            report[-1][1:] = ['unavailable','No indexed genotype source available for the candidate chromosomes. See gt_summary.tsv in main.']
    else:
        reason = 'Joint genotype VCF/BCF not supplied' if not pattern else 'Matched panels unavailable'
        report.append(['joint_gt','unavailable',reason])
    profiles=os.environ.get('ALLELE_SIGNED_PROFILES')
    schema=os.environ.get('ALLELE_FEATURE_SCHEMA')
    if bool(profiles)!=bool(schema):
        raise ValueError('Supply ALLELE_SIGNED_PROFILES and ALLELE_FEATURE_SCHEMA together')
    ontology=os.environ.get('ALLELE_PROFILE_ONTOLOGY')
    if ontology and not profiles:
        if not os.environ.get('ALPHA_GENOME_API_KEY'):
            raise ValueError('Set ALPHA_GENOME_API_KEY for the requested ontology')
        pfiles=[p for p in targets if p.is_file()]+list(panels.values())
        if not pfiles or missing(refs):
            report.append(['prediction','unavailable',missing(refs) or 'No candidate panels available'])
        else:
            args=['--ontology',ontology,'--fasta',fasta,'--cache',out/'profile_cache.sqlite']
            for file in pfiles:
                args.extend(['--panel',file])
            derived=task('prediction','predict',args,[*refs,*pfiles])
            profiles,schema=derived/'profiles.tsv',derived/'features.tsv'
    if profiles:
        profiles,schema=Path(profiles),Path(schema)
        args=['--profiles',profiles,'--feature-schema',schema]
        signed_inputs=[*targets,*refs,profiles,schema]
        if missing(signed_inputs):
            report.append(['signed','unavailable',missing(signed_inputs)])
        else:
            task('signed','signed',['--cross-root',cross,'--fasta',fasta,*args],signed_inputs)
        for pop, panel in panels.items():
            reason=missing([profiles,schema])
            if reason:
                report.append(['matched_'+pop,'unavailable',reason])
            else:
                task('matched_'+pop,'matched',['--panel',panel,*args],[panel,profiles,schema])
        report.extend(['matched_'+p,'unavailable','Matched panel unavailable'] for p in POPS if p not in panels)
    else:
        report.extend([name,'unavailable','Four-base signed profiles and feature schema have not been supplied']
                      for name in ['signed',*['matched_'+p for p in POPS]])
    with tempfile.NamedTemporaryFile(mode='w',dir=out,delete=False) as handle:
        writer=csv.writer(handle,delimiter='\t',lineterminator='\n')
        writer.writerow(['module','status','reason'])
        writer.writerows(report)
    os.replace(handle.name,status)
    for row in report:
        print(' | '.join(row),flush=True)


if __name__=='__main__':
    main()
