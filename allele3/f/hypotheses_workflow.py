"""Run and cache the two prespecified biological hypotheses."""
import csv
import hashlib
import json
import os
from pathlib import Path
import tempfile

from integrated_modules import HERE, POPS, CHRS, atomic_json, load, publish, recover, run_py

PRODUCTS = {
    'dose': ('effects.tsv','common_support.tsv','step5_settings.json'),
    'panel': ('matched_panel.tsv','settings.json'),
    'predict': ('profiles.tsv','features.tsv','settings.json','profile_coverage.tsv'),
    'signed': ('signed_sites.tsv','signed_estimates.tsv','inputs.json','closer_fraction_missingness_bounds.tsv'),
    'matched': ('conditional_OR.tsv','both_extra.tsv','orientation.tsv','site_audit.tsv')
}


def stamp(p):
    stat=p.stat()
    return [str(p.resolve()),stat.st_size,stat.st_mtime_ns]


def run(results, cross):
    from cross_cohort_anchor import sources
    out=results/'hypotheses'
    out.mkdir(exist_ok=True)
    status=out/'status.tsv'
    status.unlink(missing_ok=True)
    report=[]
    def task(name, program, args, inputs):
        code=[HERE/'hypotheses'/file for file in (program+'.py','shared.py')]
        code.extend([HERE/'hypotheses_workflow.py',HERE/'0.common.py',HERE/'research_common.py'])
        if program=='dose': code.append(HERE/'publication/anchor_audit.py')
        if program=='panel': code.append(HERE/'cross_cohort_anchor.py')
        if program in ('signed','matched'): code.append(HERE/'allele_functional.py')
        version=hashlib.sha256(b''.join(p.read_bytes() for p in code)).hexdigest()
        dest=out/name
        recover(dest)
        identity=dict(version=version,args=list(map(str,args)),inputs=[stamp(p) for p in inputs])
        receipt=dest/'workflow.json'
        if receipt.exists() and os.environ.get('ALLELE_REPLACE')!='TRUE':
            meta=load(receipt)
            if (meta.get('request')==identity and all(p.is_file() for p in (dest/f for f in PRODUCTS[program]))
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
    task('dose','dose',['--cross-root',cross],cfgs+rates+counts)
    fasta=Path(os.environ['ALLELE_FASTA'])
    summary=Path(os.environ['ALLELE_SUMMARY_STORE'])
    masks=[Path(os.environ[k]) for k in ('ALLELE_LOW_MAPPABILITY_BED','ALLELE_REPEAT_MASK_BED')]
    refs=[fasta,Path(str(fasta)+'.fai')]
    if fasta.suffix in ('.gz','.bgz'): refs.append(Path(str(fasta)+'.gzi'))
    targets=[cross/pop/'profile_targets.tsv' for pop in POPS]
    panels={}
    for pop in POPS:
        reason=''
        needed=[*refs,*masks,summary/'gnomad',summary/'allofus']
        missing=[str(p) for p in needed if not p.exists()]
        if missing:
            reason='Missing input: '+', '.join(missing)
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
            continue
        params=['--cross-root',cross,'--population',pop,'--summary-root',summary,'--fasta',fasta]
        for mask in masks:
            params.extend(['--exclude-bed',mask])
        panels[pop]=task('panel_'+pop,'panel',params,[cross/pop/'settings.json',cross/pop/'rates.tsv',*data,*refs,*masks])/'matched_panel.tsv'
    profiles=os.environ.get('ALLELE_SIGNED_PROFILES')
    schema=os.environ.get('ALLELE_FEATURE_SCHEMA')
    if bool(profiles)!=bool(schema):
        raise ValueError('Supply ALLELE_SIGNED_PROFILES and ALLELE_FEATURE_SCHEMA together')
    ontology=os.environ.get('ALLELE_PROFILE_ONTOLOGY')
    if ontology and not profiles:
        if not os.environ.get('ALPHA_GENOME_API_KEY'):
            raise ValueError('Set ALPHA_GENOME_API_KEY for the requested ontology')
        pfiles=targets+list(panels.values())
        args=['--ontology',ontology,'--fasta',fasta,'--cache',out/'profile_cache.sqlite']
        for file in pfiles:
            args.extend(['--panel',file])
        derived=task('prediction','predict',args,[*refs,*pfiles])
        profiles,schema=derived/'profiles.tsv',derived/'features.tsv'
    if profiles:
        profiles,schema=Path(profiles),Path(schema)
        args=['--profiles',profiles,'--feature-schema',schema]
        task('signed','signed',['--cross-root',cross,'--fasta',fasta,*args],[*targets,*refs,profiles,schema])
        for pop, panel in panels.items():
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
