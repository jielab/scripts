"""Run and cache the two prespecified biological hypotheses."""
from contextlib import nullcontext
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile

from integrated_modules import HERE, POPS, CHRS, atomic_json, load, locked, publish, recover, run_py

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


def missing(paths):
    absent = [str(path) for path in paths if not path.exists()]
    return 'Missing input: ' + ', '.join(absent[:3]) if absent else ''


def geometry_source(root, cohort):
    from output_layout import data_path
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
    from output_layout import data_path
    out=results/'hypotheses'
    out.mkdir(exist_ok=True)
    status=out/'status.tsv'
    status.unlink(missing_ok=True)
    report=[]
    def task(name, program, args, inputs):
        code=[HERE/'hypotheses'/file for file in (program+'.py','shared.py')]
        code.extend([HERE/'0.common.py',HERE/'research_common.py'])
        if program in ('dose','h1_codetection','h1_threshold'): code.append(HERE/'publication/anchor_audit.py')
        if program=='panel': code.append(HERE/'cross_cohort_anchor.py')
        if program in ('signed','matched'): code.append(HERE/'allele_functional.py')
        if program=='functional_choice': code.append(HERE/'hypotheses/coding_concordance.py')
        if program=='h1_joint_gt': code.append(HERE/'allofus_shards.py')
        if program=='h1_threshold':
            code.extend([HERE/'hypotheses/h1_codetection.py',HERE/'hypotheses/dose.py',HERE/'cross_cohort_anchor.py'])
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
            run_py('hypotheses/'+program+'.py',*args,'--out',stage)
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
