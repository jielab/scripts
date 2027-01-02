"""Chromosome job planning and success-only merge for population scans."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys


def discover(target, argv):
    from batch_workflows import option
    from summary_scan import filename_chromosome, chromosome_key, selected_chromosomes
    annot = Path(os.environ.get('DIR_ANNOT', str(Path(os.environ.get('DIR_DATA', 'data'))/'annot')))
    directory = Path(option(argv, '--vcf-dir', '--dir-vcf', default=os.environ.get(
        'ALLELE_ALL_OF_US_VCF_DIR' if target == 'allofus' else 'ALLELE_VCF_DIR',
        str(annot/target/'38/sites')))).expanduser().resolve()
    explicit = []
    for i, value in enumerate(argv):
        if value in ('--input', '--vcf'):
            explicit.append(Path(argv[i+1]).expanduser().resolve())
    paths = explicit or [p for pattern in ('chr*.vcf.bgz', 'chr*.vcf.gz', 'chr*.vcf') for p in directory.glob(pattern)]
    scope = option(argv, '--chr', default=None)
    selected = set(selected_chromosomes(scope))
    found = {}
    for path in paths:
        chrom = filename_chromosome(path)
        if chrom is None:
            raise ValueError('Independent chromosome jobs require chr*.vcf files: '+str(path))
        logical = selected.intersection(("chrX", "chrXY") if chrom == "chrX" else (chrom,))
        for label in logical:
            if label in found:
                raise ValueError('Multiple input files for '+label)
            if not path.is_file() or path.stat().st_size == 0:
                raise ValueError('Missing/empty input: '+str(path))
            found[label] = str(path.resolve())
    if not found:
        raise ValueError('No chromosome VCF inputs in '+str(directory))
    if scope is not None and set(found) != selected:
        raise ValueError('Missing requested chromosomes: '+','.join(sorted(selected-set(found))))
    return {c: found[c] for c in sorted(found, key=chromosome_key)}


def make_plan(entry, argv, mode, python):
    import batch_workflows as b
    action, target, scan_mode = b.scan_request(argv)
    if action != 'scan' or target not in {'gnomad', 'allofus'}:
        raise ValueError('Chromosome scheduling requires a gnomad/allofus scan')
    paths = discover(target, argv)
    from product_paths import defaults
    default = defaults()['detailed'] if scan_mode == 'detailed' else defaults()['summary']/target
    out = Path(b.absolute(b.option(argv, '--out', default=str(default))))
    options = b.remove_options(argv[1:], ('--target', '--mode', '--out', '--python', '--jobs', '--cores',
        '--memory-limit-gb', '--chr', '--replace', '--grch'), flags=('--no-merge',))
    replace = b.option(argv, '--replace', default=os.environ.get('ALLELE_REPLACE', 'FALSE'))
    spec = dict(target=target, mode=scan_mode, out=str(out), paths=paths, options=options, replace=replace,
                inputs={c: dict(size=Path(p).stat().st_size, mtime_ns=Path(p).stat().st_mtime_ns) for c,p in paths.items()})
    encoded = json.dumps(spec, sort_keys=True, separators=(',', ':'))
    plan = b.base_plan(target+'_'+scan_mode, mode)
    plan['max_running'] = int(b.option(argv, '--jobs', default='20'))
    plan['provenance'].update(direct_output=True, job_root=str(__import__('product_paths').support_path(out,'jobs')),
        chromosome_jobs=True, selected_chromosomes=list(paths), summary_stores={})
    labels = plan['provenance'].setdefault('scheduler_job_names', {})
    prefix = target+'_'+scan_mode
    worker = Path(__file__).resolve()
    def add(suffix, phase, deps=(), chrom=None, cores=1, outputs=()):
        key = prefix+'_'+suffix
        resource = b.resources(cores, 16, 120)
        resource['cores'] = cores
        command = [python, str(worker), phase, '--spec', encoded]
        if chrom:
            command += ['--chrom', chrom]
        b.add_job(plan, key, command, python, deps=deps, resource=resource, outputs=outputs)
        labels[key] = 'allele3.scan.'+target+'.'+scan_mode+'.'+suffix
        return key
    preparation = [add('prepare', 'prepare', cores=2)] if scan_mode == 'detailed' else []
    shards = [add(c, 'scan', preparation, c, cores=2 if scan_mode == 'detailed' else 1) for c in paths]
    merged = add('merge', 'merge', shards, cores=2 if scan_mode == 'detailed' else 1)
    if scan_mode == 'summary':
        plan['provenance']['summary_stores'][merged] = dict(target=target, out=str(out))
    return plan, [], out


def checked_inputs(spec):
    for chrom, path in spec['paths'].items():
        stat = Path(path).stat()
        if dict(size=stat.st_size, mtime_ns=stat.st_mtime_ns) != spec['inputs'][chrom]:
            raise ValueError('Input changed since submission: '+path)


def summary(spec, phase, chrom=None):
    import summary_scan as s
    from batch_workflows import remove_options
    options = remove_options(spec['options'], ('--input', '--vcf', '--vcf-dir', '--dir-vcf'))
    selected = [chrom] if chrom else list(spec['paths'])
    args = ['scan', '--target', spec['target'], '--out', spec['out'], '--chr', ','.join(selected),
            '--replace', spec['replace'], '--jobs', '1', *options]
    for c in selected:
        args += ['--input', spec['paths'][c]]
    if phase == 'scan':
        return s.run(s.parser().parse_args([*args, '--no-merge']))
    request = s.run(s.parser().parse_args([*args, '--plan-only']))
    out = Path(spec['out'])
    sources = [s.file_identity(p) for p in request['inputs']]
    if spec['target'] == 'allofus':
        conversion = json.loads((Path(request['inputs'][0]).parent/'manifest.json').read_text())
        sources = [conversion['signature']['source']]
    for c in selected:
        receipt = s.usable_receipt(out, c, config=request['config'])
        expected_source = sources[0] if spec['target'] == 'allofus' else s.file_identity(spec['paths'][c])
        if not receipt or receipt['source'] != expected_source:
            raise ValueError('Refusing incomplete/stale merge: '+c)
    try:
        old = json.loads((__import__('product_paths').data_path(out,'qc')/'manifest.json').read_text())
        if old.get('config') == request['config'] and old.get('sources') == sources:
            verified = s.verify_store(out)
            if not (out/'PRODUCT.json').is_file() or not (out/'SHA256SUMS').is_file():
                s.write_inventory(out)
            return dict(verified, status='reused')
    except (OSError, ValueError, KeyError):
        pass
    result = s.merge_store(out, request['config'], spec['target'], sources=sources)
    s.write_inventory(out)
    return dict(status=result['status'], shards=len(result['shards']), out=str(out))


def detailed_plan_path(spec):
    key = hashlib.sha256(json.dumps(spec, sort_keys=True).encode()).hexdigest()[:20]
    tmp = __import__('product_paths').support_path(spec['out'], 'tmp')
    tmp.mkdir(parents=True, exist_ok=True)
    return tmp/('chromosomes-'+key+'.json')


def prepare_detailed(spec):
    import scan_store as store
    import scan as engine
    from batch_workflows import remove_options
    extra = remove_options(spec['options'], ('--input', '--vcf', '--vcf-dir', '--dir-vcf'))
    command = store.scan_command(Path(spec['out']), [*extra, '--jobs', '1'])
    args = engine.parser().parse_args(command[2:])
    options = engine.validated_options(args)
    paths = list(spec['paths'].values())
    identity = dict(version=engine.VERSION, code_sha256=engine.code_hash(), options=options,
        inputs=[engine.fingerprint(p) for p in paths], fasta=engine.fingerprint(options['fasta']),
        fasta_index=engine.fingerprint(options['fasta']+'.fai'),
        callable_bed=engine.fingerprint(options['callable_bed']) if options['callable_bed'] else None)
    if Path(options['fasta']+'.gzi').exists():
        identity['fasta_gzi'] = engine.fingerprint(options['fasta']+'.gzi')
    signature = engine.stable_hash(identity)
    if options.get('with_architecture') and options.get('architecture_annotation_cache') and options.get('erv_joined'):
        engine.prepare_joined_cache(options['erv_joined'], options['architecture_annotation_cache'])
    out = Path(spec['out'])
    old = {}
    try:
        old = store.load_run_metadata(out)
    except (OSError, ValueError, KeyError):
        pass
    compatible = (spec['replace'] == 'FALSE' and old.get('options') == options and
        all(old.get('identity', {}).get(k) == identity.get(k) for k in ('fasta', 'fasta_index', 'fasta_gzi', 'callable_bed')))
    if old and spec['replace'] == 'FALSE' and not compatible:
        raise ValueError('Existing detailed scientific settings/reference differ; preserve this store and select a new --out, or explicitly use --replace TRUE')
    old_inputs = {p['path']: p for p in old.get('identity', {}).get('inputs', [])}
    old_shards = set(old.get('shards', []))
    tasks, signatures = {}, {}
    for (chrom, source), fingerprint in zip(spec['paths'].items(), identity['inputs']):
        shard = str(out/'shards'/chrom)
        accepted = signature
        reused = False
        if (compatible and shard in old_shards and old_inputs.get(source) == fingerprint
                and (chrom not in ('chrX','chrXY') or old['identity'].get('code_sha256') == identity['code_sha256'])):
            previous = store.shard_signature(old, shard)
            try:
                store.verify_shard(shard, previous)
                accepted, reused = previous, True
            except (OSError, ValueError, KeyError):
                pass
        signatures[chrom] = accepted
        tasks[chrom] = dict(task=[source, shard, options, chrom.removeprefix('chr'), accepted], reused=reused)
    run = dict(status='scanned', signature=signature, identity=identity, options=options,
        shards=[v['task'][1] for v in tasks.values()], version=engine.VERSION,
        cache=str(out/'shards'), inputs=paths, shard_signatures=signatures,
        reuse_contract='Verified original shard signatures, input fingerprints and identical scientific options/reference; scheduler-only scope extension')
    # Preserve per-shard signatures: expanding the chromosome set must not
    # rewrite scientific data or claim old shards were generated by new code.
    engine.dump_json(detailed_plan_path(spec), dict(run=run, tasks=tasks,
        min_training_sites=args.min_training_sites, make_plots=not args.no_plots))
    return dict(status='prepared', reused=[c for c,t in tasks.items() if t['reused']],
        scan=[c for c,t in tasks.items() if not t['reused']])


def detailed(spec, phase, chrom=None):
    if phase == 'prepare':
        return prepare_detailed(spec)
    import scan_store as store
    import scan as engine
    plan = json.loads(detailed_plan_path(spec).read_text())
    if phase == 'scan':
        task = plan['tasks'][chrom]
        if task['reused']:
            store.verify_shard(task['task'][1], task['task'][4])
            return dict(status='reused', chrom=chrom)
        engine._scan_task(tuple(task['task']))
        return dict(status='complete', chrom=chrom)
    run = plan['run']
    for shard in run['shards']:
        store.verify_shard(shard, store.shard_signature(run, shard))
    out = Path(spec['out'])
    engine.dump_json(out/'run.json', run)
    engine.summarize_run(out, plan['min_training_sites'], plan['make_plots'])
    from analysis_integrity import publish_scan
    from product_paths import write_inventory
    publish_scan(out)
    write_inventory(out)
    return dict(status='complete', shards=len(run['shards']))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('phase', choices=['prepare', 'scan', 'merge'])
    p.add_argument('--spec', required=True)
    p.add_argument('--chrom')
    args = p.parse_args()
    spec = json.loads(args.spec)
    checked_inputs(spec)
    if args.phase == 'scan' and args.chrom not in spec['paths']:
        raise ValueError('Chromosome is outside the submitted scope')
    result = (summary if spec['mode'] == 'summary' else detailed)(spec, args.phase, args.chrom)
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
