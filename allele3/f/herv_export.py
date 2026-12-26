#!/usr/bin/env python3
"""Publish complete HERV censuses as portable chromosome tables (no reanalysis)."""
from __future__ import annotations

# Herv export
import csv
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import hashlib
import json
from pathlib import Path
import shutil

SCHEMA = 'herv-chromosome-export-1'
FIELDS = ['chrom', 'start0', 'end0', 'sample', 'haplotype', 'family', 'pop', 'super_pop']


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def read_raw_sample(folder, chrom):
    from herv_cohort import annotation_intervals
    return {hap: annotation_intervals(folder, chrom, hap) for hap in ('hap1', 'hap2')}


def export_cohort(out, io_workers=4):
    from herv_cohort import (CHROMS, FAMILIES, annotation_intervals, complete_sample,
                             file_lock, read_json, save_json, sample_directory,
                             projection_directory, comparable_sequence_settings)
    out = Path(out).resolve()
    with file_lock(out/'tmp/export.lock'):
        plan = read_json(out/'qc/plan.json')
        summary = read_json(out/'qc/summary.json')
        samples = plan['samples']
        if plan['identity']['build'] != 'GRCh38':
            raise ValueError('Only verified native GRCh38 censuses can be exported')
        if summary['status'] != 'complete' or summary['missing_samples'] or summary['completed_samples'] != len(samples):
            raise ValueError('Export requires a complete, summarized frozen cohort')
        if len({r['sample'] for r in samples}) != len(samples):
            raise ValueError('Duplicate samples in frozen cohort')
        # Metadata waits dominate on the shared filesystem. Bounded I/O
        # concurrency preserves all checks without using extra compute workers.
        with ThreadPoolExecutor(max_workers=min(8, len(samples))) as pool:
            pending = {pool.submit(complete_sample, sample_directory(out, r['sample']), r['sample']): r['sample'] for r in samples}
            for index, future in enumerate(as_completed(pending), 1):
                sample = pending[future]
                if not future.result():
                    raise ValueError('Incomplete census: ' + sample)
                print(f'[HERV export] validated {index}/{len(samples)} {sample}', flush=True)
        settings = comparable_sequence_settings(out, samples)
        if settings != summary['sequence_annotation_settings']:
            raise ValueError('Sample settings differ from completed summary')
        for kind in ('tmp/export_tables/raw', 'tmp/export_tables/segments', 'tmp/export_tables/uncallable', 'qc/export', 'tmp/export'):
            (out/kind).mkdir(parents=True, exist_ok=True)
        # This manifest is the commit marker; stale products must not appear complete.
        manifest_path = out/'qc/export_manifest.json'
        save_json(manifest_path, dict(schema=SCHEMA, status='running', build='GRCh38'))
        receipts = []
        for chrom in CHROMS:
            sources = []
            for row in samples:
                folder = sample_directory(out, row['sample'])
                proj = projection_directory(out, folder)
                for name in ('run.json', 'analysis.done.json', 'plan.json'):
                    sources.append(sha(folder/name))
                for hap in ('hap1', 'hap2'):
                    for suffix in ('.bed.gz', '.uncallable.bed.gz', '.json'):
                        sources.append(sha(proj/(chrom+'.'+hap+suffix)))
            identity = dict(schema=SCHEMA, samples=samples, sources=sources, settings=settings,
                            exporter_sha256=sha(__file__))
            paths = {k: out/'tmp/export_tables'/k/(chrom+'.tsv.gz') for k in ('raw', 'segments', 'uncallable')}
            receipt_path = out/'qc/export'/(chrom+'.json')
            if receipt_path.is_file():
                old = read_json(receipt_path)
                if old.get('identity') == identity and all(p.is_file() and sha(p) == old['files'][k]['sha256'] for k, p in paths.items()):
                    receipts.append(old)
                    print('[HERV export] REUSE '+chrom, flush=True)
                    continue
            handles = {}
            writers = {}
            counts = {k: 0 for k in paths}
            temps = {k: out/'tmp/export'/(chrom+'.'+k+'.partial.gz') for k in paths}
            # Prefetch chunk files while the main thread serializes deterministic rows.
            pool = ThreadPoolExecutor(max_workers=max(1,min(4,io_workers)))
            raw_futures = {r['sample']: pool.submit(read_raw_sample, sample_directory(out, r['sample']), chrom) for r in samples}
            try:
                for k in paths:
                    handles[k] = gzip.open(temps[k], 'wt', compresslevel=3)
                    writers[k] = csv.writer(handles[k], delimiter='\t', lineterminator='\n')
                    writers[k].writerow(FIELDS)
                for row in samples:
                    folder = sample_directory(out, row['sample'])
                    proj = projection_directory(out, folder)
                    for hap in ('hap1', 'hap2'):
                        meta = read_json(proj/(chrom+'.'+hap+'.json'))
                        expected = {r['family']: r for r in meta['counts']}
                        raw = raw_futures[row['sample']].result()[hap]
                        for family in FAMILIES:
                            if sum(b-a for a,b in raw[family]) != expected[family]['raw_haplotype_annotation_bp']:
                                raise ValueError(f'Raw annotation changed since projection: {row["sample"]}/{chrom}/{hap}')
                            for a,b in raw[family]:
                                writers['raw'].writerow([chrom,a,b,row['sample'],hap,family,row['pop'],row['super_pop']])
                                counts['raw'] += 1
                        observed = dict.fromkeys(FAMILIES, 0)
                        for kind, suffix in (('segments','.bed.gz'), ('uncallable','.uncallable.bed.gz')):
                            mask_bp = 0
                            with gzip.open(proj/(chrom+'.'+hap+suffix), 'rt') as stream:
                                for line in stream:
                                    fields = line.rstrip().split('\t')
                                    c,a,b = fields[:3]; a,b = int(a),int(b)
                                    family = fields[3] if kind == 'segments' else 'uncallable'
                                    if c != chrom or not 0 <= a < b <= meta['reference_length']:
                                        raise ValueError('Invalid GRCh38 projection interval')
                                    if kind == 'segments': observed[family] += b-a
                                    else: mask_bp += b-a
                                    writers[kind].writerow([chrom,a,b,row['sample'],hap,family,row['pop'],row['super_pop']])
                                    counts[kind] += 1
                            if kind == 'uncallable' and mask_bp != meta['uncallable_bp']:
                                raise ValueError('Uncallable mask differs from projection receipt')
                        if any(observed[f] != expected[f]['callable_annotation_bp'] for f in FAMILIES):
                            raise ValueError('Projected annotation differs from receipt')
                    del raw_futures[row['sample']]
                for handle in handles.values(): handle.close()
                for k,p in paths.items(): temps[k].replace(p)
                receipt = dict(identity=identity, chrom=chrom, files={k: dict(path=str(p.relative_to(out)),
                    rows=counts[k], sha256=sha(p), bytes=p.stat().st_size) for k,p in paths.items()})
                save_json(receipt_path, receipt)
                receipts.append(receipt)
                print('[HERV export] '+chrom+' '+json.dumps(counts), flush=True)
            finally:
                pool.shutdown(wait=True, cancel_futures=True)
                for handle in handles.values(): handle.close()
                for path in temps.values(): path.unlink(missing_ok=True)
        manifest = dict(schema=SCHEMA, status='complete', build='GRCh38', coordinate_convention='0-based half-open',
            samples=len(samples), haplotypes=2*len(samples), chromosomes=list(CHROMS), fields=FIELDS,
            raw_coordinates='personalized haplotype coordinates; NOT reference BED coordinates',
            segments_coordinates='GRCh38 homologous reference coordinates, masked bases excluded',
            uncallable_coordinates='GRCh38; unknown spans are NOT absence',
            families=list(FAMILIES), order='sample, haplotype, family, start0; not globally coordinate-sorted',
            interpretation='Variant-conditioned reference reconstruction, not de novo insertion discovery; inserted bases without reference homology are omitted from segments.',
            sequence_annotation_settings=settings,
            files=[dict(chrom=r['chrom'],kind=k,**v) for r in receipts for k,v in r['files'].items()])
        save_json(manifest_path, manifest)
        return dict(status='complete', manifest=str(manifest_path), samples=len(samples), chromosomes=len(CHROMS))


# Publish one reference-coordinate table per chromosome; keep runtime in analysis.
import os
import uuid

PUBLISH_SCHEMA = 'herv-chromosome-export-2'
PRODUCTS = ('plan.json', 'summary.json', 'samples.tsv', 'projection_summary.tsv',
            'sample_completion.tsv', 'sample_summary.tsv', 'population_summary.tsv',
            'locus_calls.npz', 'locus_stability.tsv.gz', 'stable_loci.bed',
            'reference_herv.bed', 'family_stability.tsv', 'sample_family_stability.tsv',
            'pairwise_jaccard.tsv', 'stability_bootstrap.tsv')



# Shared HERV analysis layout; the module root contains directories only.
def product_path(out, name):
    if Path(name).name != name:
        raise ValueError('Expected a HERV product basename: '+name)
    folder = 'qc' if name.endswith('.json') or name == 'sample_completion.tsv' else '.'
    return Path(out)/folder/name


def ensure_layout(out):
    for name in ('.','figures','qc','jobs','logs','tmp'):
        (Path(out)/name).mkdir(parents=True,exist_ok=True)


def prune_duplicate_pdfs(out):
    for pdf in (Path(out)/'figures').glob('*.pdf'):
        if pdf.with_suffix('.png').is_file():
            pdf.unlink()


def archive_root():
    from workflow_paths import configured_path
    return Path(os.environ.get('ALLELE_HERV_ARCHIVE', configured_path('DIR_GEN', '1kg/38/herv_scan')))


def hydrate_runtime(out, archive=None, *, refresh=False):
    """Initialize analysis directories; restore missing inputs from analysis receipts."""
    out, archive = Path(out).resolve(), Path(archive or archive_root()).resolve()
    if out == archive or archive in out.parents or out in archive.parents:
        raise ValueError('HERV runtime and permanent archive must be separate directories')
    ensure_layout(out)
    metadata = out/'qc/archive'
    if not (metadata/'export_manifest.json').is_file():
        return
    manifest = json.loads((metadata/'export_manifest.json').read_text())
    if manifest.get('status') != 'complete':
        raise ValueError('HERV archive is incomplete')
    for name in PRODUCTS:
        if (refresh or not product_path(out,name).exists()) and (metadata/name).is_file():
            shutil.copy2(metadata/name, product_path(out,name))
    summary_path = product_path(out,'summary.json')
    if summary_path.is_file():
        from herv_cohort import save_json
        summary = json.loads(summary_path.read_text())
        summary.update(stable_bed=str(product_path(out,'stable_loci.bed')),
                       reference_bed=str(product_path(out,'reference_herv.bed')))
        save_json(summary_path,summary)


def publish(out, archive):
    from herv_cohort import file_lock, save_json
    out, archive = Path(out).resolve(), Path(archive).resolve()
    if out == archive or archive in out.parents or out in archive.parents:
        raise ValueError('HERV runtime and permanent archive must be separate directories')
    ensure_layout(out)
    archive.parent.mkdir(parents=True, exist_ok=True)
    with file_lock(out/'tmp/publish.lock'):
        source = json.loads((out/'qc/export_manifest.json').read_text())
        summary = json.loads((out/'qc/summary.json').read_text())
        if source.get('status') != 'complete' or summary.get('status') != 'complete':
            raise ValueError('Only a complete cohort can be published')
        stage = archive.with_name('.'+archive.name+'.staging-'+uuid.uuid4().hex)
        stage.mkdir()
        metadata = out/'tmp'/('archive-metadata-'+uuid.uuid4().hex)
        metadata.mkdir()
        try:
            files = []
            for chrom in source['chromosomes']:
                counts = {}
                target = stage/(chrom+'.tsv.gz')
                with gzip.open(target, 'wt', compresslevel=3, newline='') as dest:
                    writer = csv.writer(dest, delimiter='\t', lineterminator='\n')
                    writer.writerow(FIELDS+['record_type'])
                    for kind in ('segments', 'uncallable'):
                        item = next(r for r in source['files'] if r['chrom']==chrom and r['kind']==kind)
                        path = out/item['path']
                        if sha(path) != item['sha256']:
                            raise ValueError('Source checksum mismatch: '+str(path))
                        count = 0
                        with gzip.open(path, 'rt', newline='') as handle:
                            reader = csv.reader(handle, delimiter='\t')
                            if next(reader) != FIELDS:
                                raise ValueError('Unexpected table header: '+str(path))
                            for row in reader:
                                if len(row)!=len(FIELDS) or row[0]!=chrom:
                                    raise ValueError('Invalid chromosome row')
                                writer.writerow(row+[kind]); count += 1
                        if count != item['rows']:
                            raise ValueError('Source row count mismatch: '+str(path))
                        counts[kind] = count
                files.append(dict(chrom=chrom, kind='reference', path=target.name,
                                  rows=sum(counts.values()), record_counts=counts,
                                  bytes=target.stat().st_size, sha256=sha(target)))
                print('[HERV publish] '+chrom+' '+str(counts), flush=True)
            for name in PRODUCTS:
                shutil.copy2(product_path(out,name), metadata/name)
            # Freeze scientific identity in analysis, separate from mutable enrichment status.
            summary = {k:v for k,v in summary.items() if k not in ('export','enrichment','report')}
            summary.update(stable_bed='stable_loci.bed', reference_bed='reference_herv.bed')
            save_json(metadata/'summary.json', summary)
            manifest = {k:v for k,v in source.items() if k not in ('files','raw_coordinates','order')}
            manifest.update(schema=PUBLISH_SCHEMA, fields=FIELDS+['record_type'], files=files,
                record_types=['segments','uncallable'],
                order='record_type, sample, haplotype, family, start0; not globally coordinate-sorted',
                runtime=str(out))
            save_json(metadata/'export_manifest.json', manifest)
            checks = [(sha(p),p.relative_to(stage).as_posix()) for p in sorted(stage.rglob('*')) if p.is_file()]
            checks += [(sha(p),p.relative_to(metadata).as_posix()) for p in sorted(metadata.rglob('*')) if p.is_file()]
            (metadata/'SHA256SUMS').write_text(''.join(h+'  '+p+'\n' for h,p in checks))
            # Stage and validate all files before replacing the visible archive.
            previous = out/'tmp'/('archive-before-'+uuid.uuid4().hex)
            if archive.exists():
                shutil.move(str(archive), str(previous))
            receipt = out/'qc/archive'
            receipt.parent.mkdir(parents=True,exist_ok=True)
            old_receipt = out/'tmp'/('metadata-before-'+uuid.uuid4().hex)
            try:
                stage.rename(archive)
                if receipt.exists():receipt.rename(old_receipt)
                metadata.rename(receipt)
            except BaseException:
                if archive.exists():shutil.move(str(archive),str(out/'tmp'/('failed-publication-'+uuid.uuid4().hex)))
                if previous.exists():shutil.move(str(previous),str(archive))
                if old_receipt.exists() and not receipt.exists():old_receipt.rename(receipt)
                raise
            result = dict(status='complete', archive=str(archive), chromosome_tables=len(files), schema=PUBLISH_SCHEMA)
            save_json(out/'qc/publication.json',result)
            prune_duplicate_pdfs(out)
            return result
        finally:
            if stage.exists():
                shutil.rmtree(stage)
            if metadata.exists():
                shutil.rmtree(metadata)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', required=True, type=Path)
    print(json.dumps(export_cohort(parser.parse_args().out), indent=2))
