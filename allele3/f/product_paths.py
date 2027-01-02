"""Portable permanent-product roots and separate analysis runtime roots."""

# Product paths
from pathlib import Path
import os
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'0f'))
from workflow_paths import configured_path


RESEARCH_MODULES = {'avi_window_enrichment','herv_region_enrichment','archaic_tract_enrichment','alt_impact_similarity'}
import errno
import hashlib
import json
import shutil
import tempfile
import html
import re


# Checksummed permanent products; runtime directories are never archived.
# Publish durable scientific outputs independently of disposable runtime files.
def publish(layout, status):
    from analysis_integrity import atomic_json
    from workflow_data_check import _layout_destination
    receipt_path = layout.qc/'layout.json'
    previous = json.loads(receipt_path.read_text()) if receipt_path.is_file() else {}
    if status != 'complete':
        receipt = dict(previous, status=status, public_root=str(layout.output), runtime_root=str(layout.runtime))
        atomic_json(receipt_path, receipt)
        return receipt  # An unsuccessful attempt cannot replace the last good dataset.
    layout.output.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix='.'+layout.output.name+'.publish-', dir=layout.output.parent))
    backup = staging.with_name(staging.name+'.previous')
    public, mappings, support = {}, {}, {}
    excluded = {'shards','variants','chunks','candidate_cache','__pycache__','history','previous','tmp','logs','jobs'}
    try:
        for parent, dirs, names in os.walk(layout.runtime, followlinks=False):
            dirs[:] = sorted(d for d in dirs if d not in excluded and not (Path(parent)/d).is_symlink() and not d.endswith('.partial'))
            for name in sorted(names):
                source = Path(parent)/name
                if source.is_symlink() or not source.is_file() or name.startswith('.') or name.endswith(('.lock','.partial','.tmp','.log','.out','.err','.sh','.cmd')):
                    continue
                relative = source.relative_to(layout.runtime)
                policy = _layout_destination(layout, relative)
                if policy and policy[0] == 'public':
                    target_relative = policy[1]
                elif policy and policy[0] == 'qc':
                    target_relative = Path('metadata')/policy[1]
                elif name.endswith(('.tsv','.tsv.gz','.csv','.bed','.bed.gz','.json','.png','.pdf','.svg','.html','.txt','.txt.gz','.npz')):
                    target_relative = Path('artifacts')/relative
                else:
                    continue
                target = staging/target_relative
                if target.exists(): raise ValueError('Colliding product: '+str(target_relative))
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(source, target)
                mappings[str(relative)] = str(target_relative)
                public[str(target_relative)] = dict(native=str(relative),size=source.stat().st_size)
        if not public: raise ValueError('No scientific products to publish: '+str(layout.runtime))
        # Real native input snapshots support directory readers after tmp is removed.
        for relative, target_relative in mappings.items():
            alias = staging/'artifacts'/relative
            target = staging/target_relative
            if alias == target: continue
            alias.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(target, alias)
        for name, spec in public.items():
            target = staging/name
            if target.suffix != '.html': continue
            native_parent = (layout.runtime/spec['native']).parent
            def link(match):
                attribute, quote, url = match.groups()
                if re.match(r'^(?:[a-zA-Z]+:|#|//)',url):return match.group(0)
                path, sep, fragment = html.unescape(url).partition('#')
                absolute = Path(os.path.normpath(str(native_parent/path)))
                if not absolute.is_relative_to(layout.runtime):return match.group(0)
                mapped = mappings.get(str(absolute.relative_to(layout.runtime)))
                if mapped is None:return match.group(0)
                url = os.path.relpath(staging/mapped,target.parent)+(('#'+fragment) if sep else '')
                return attribute+'='+quote+html.escape(url,quote=True)+quote
            target.write_text(re.sub(r'''(href|src)=(["'])(.*?)\2''',link,target.read_text()))
            spec['size']=target.stat().st_size
        receipt = dict(schema='allele3-module-layout-1',status='complete',public_root=str(layout.output),
            runtime_root=str(layout.runtime),public_files=public,support_files=support,
            native_to_public=mappings,directory_map={'.':'artifacts'},
            provenance='Scientific products and metadata are permanent; artifacts is a portable native input view.')
        atomic_json(staging/'metadata/layout.json',receipt)
        if layout.runtime.is_relative_to(layout.output):
            # Runtime and products share the module root. Never rotate that root:
            # it contains the active worker, lock, logs and scheduler commands.
            backup.mkdir()
            installed = []
            try:
                for child in list(staging.iterdir()):
                    target = layout.output/child.name
                    if target.exists() or target.is_symlink():target.rename(backup/child.name)
                    child.rename(target)
                    installed.append(child.name)
                prepare(layout.output)
                write_inventory(layout.output)
            except BaseException:
                for name in installed:
                    target=layout.output/name
                    if target.is_dir() and not target.is_symlink():shutil.rmtree(target)
                    elif target.exists() or target.is_symlink():target.unlink()
                for child in backup.iterdir():child.rename(layout.output/child.name)
                raise
            atomic_json(receipt_path,receipt)
            shutil.rmtree(backup)
            return receipt
        if layout.output.exists():layout.output.rename(backup)
        try:
            staging.rename(layout.output)
            prepare(layout.output)
            write_inventory(layout.output)
        except BaseException:
            if layout.output.exists():shutil.rmtree(layout.output)
            if backup.exists():backup.rename(layout.output)
            raise
        atomic_json(receipt_path,receipt)
        if backup.exists():shutil.rmtree(backup)
        return receipt
    finally:
        if staging.exists():shutil.rmtree(staging)


def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(4*1024*1024), b''):h.update(block)
    return h.hexdigest()


def atomic_replace(source, destination):
    """Publish a file even when analysis and data are on different filesystems."""
    source,destination=Path(source),Path(destination)
    try:os.replace(source,destination)
    except OSError as exc:
        if exc.errno!=errno.EXDEV:raise
        fd,name=tempfile.mkstemp(prefix='.'+destination.name+'.',dir=destination.parent)
        os.close(fd)
        try:
            shutil.copy2(source,name)
            os.replace(name,destination)
            source.unlink()
        finally:
            Path(name).unlink(missing_ok=True)


def write_inventory(output, status='complete'):
    output=Path(output).absolute()
    if not permanent(output):return
    items=[]
    for parent,dirs,names in os.walk(output,followlinks=False):
        dirs[:]=sorted(d for d in dirs if not (Path(parent)/d).is_symlink() and d not in {'logs','jobs','tmp','history','previous'} and not (Path(parent)==output and d=='qc'))
        for name in sorted(names):
            path=Path(parent)/name
            if path.is_symlink() or name in {'PRODUCT.json','SHA256SUMS'} or name.endswith(('.partial','.lock','.tmp')):continue
            stat=path.stat()
            items.append(dict(path=path.relative_to(output).as_posix(),bytes=stat.st_size,sha256=digest(path)))
            if (stat.st_size,stat.st_mtime_ns)!=(path.stat().st_size,path.stat().st_mtime_ns):
                raise ValueError('Product changed during inventory: '+str(path))
    record=dict(schema='allele3-permanent-product-1',status=status,genome_build='GRCh38',
        files=items,coordinate_convention='See table headers and scientific metadata; variant positions and BED intervals are not interchangeable.',
        runtime='Runtime logs/jobs/tmp are stored directly under analysis and are not part of this dataset')
    for name,content in [('PRODUCT.json',json.dumps(record,indent=2)+'\n'),
                         ('SHA256SUMS',''.join(r['sha256']+'  '+r['path']+'\n' for r in items))]:
        tmp=output/('.'+name+'.partial');tmp.write_text(content);tmp.replace(output/name)
    return record


def finish(output,result):
    write_inventory(output)
    return result


def defaults():
    analysis = Path(os.getenv('ALLELE_ANALYSIS_ROOT') or configured_path('ANALYSIS_ROOT','allele3'))
    annot = Path(os.getenv('ALLELE_ANNOTATION_ROOT') or configured_path('DIR_ANNOT','allele3/38'))
    results = Path(os.environ.get('ALLELE_RESULT_ROOT', str(analysis/'main')))
    summary = Path(os.getenv('ALLELE_SUMMARY_STORE') or annot/'3.allele3_scan')
    herv = Path(os.getenv('ALLELE_HERV_SCAN_STORE') or os.getenv('ALLELE_HERV_ARCHIVE') or annot/'2.herv_scan')
    return dict(analysis=analysis, annotations=annot, results=results,
        herv=herv, herv_archive=Path(os.getenv('ALLELE_HERV_ARCHIVE') or herv),
        herv_runtime=Path(os.getenv('HERV_OUT') or os.getenv('ALLELE_HERV_RUNTIME') or analysis/'2.herv_scan'),
        summary=summary,
        detailed=Path(os.getenv('ALLELE_SCAN_STORE') or summary/'gnomad_detailed'),
        avi=Path(os.getenv('ALLELE_AVI_STORE') or annot/'4.avi_scan'))


def check_store(kind, root, chromosomes):
    """Read only small receipts and file sizes. Never submit jobs or write files."""
    root=Path(root).absolute()
    def read(path):
        return json.loads(path.read_text())
    def require(test, why):
        if not test:
            raise ValueError(why)
    def check_file(rel,size=None):
        path=root/rel
        require(not Path(rel).is_absolute() and '..' not in Path(rel).parts
                and path.resolve().is_relative_to(root.resolve()) and path.is_file(), 'missing or external '+str(rel))
        require(path.stat().st_size==size if size is not None else path.stat().st_size>0,
                'size mismatch '+str(rel))
    def cover(labels):
        labels=list(labels)
        require(len(set(labels))==len(labels) and set(chromosomes)<=set(labels),
                'duplicate or missing chromosome receipts')
    if kind=='herv':
        from herv_export import PRODUCTS, PUBLISH_SCHEMA, product_path
        m=read(root/'qc/export_manifest.json')
        summary=read(root/'qc/summary.json')
        require(m['status']==summary['status']=='complete' and m['build']=='GRCh38'
                and m['schema']==PUBLISH_SCHEMA and not summary['missing_samples']
                and m['samples']==summary['planned_samples']==summary['completed_samples']>0,
                'incomplete GRCh38 HERV cohort')
        check_file('qc/SHA256SUMS')
        for name in PRODUCTS:
            rel=str(product_path(root,name).relative_to(root))
            check_file(rel,m['product_bytes'][rel])
        cover(item['chrom'] for item in m['files'])
        for item in m['files']:
            require(item['path']==item['chrom']+'.tsv.gz','unexpected chromosome file')
            check_file(item['path'],item['bytes'])
        return
    if kind=='detailed':
        run=read(root/'run.json')
        require(run['status']=='complete' and run['signature'],'incomplete detailed merge')
        cover(Path(shard).name for shard in run['shards'])
        for shard in run['shards']:
            name=Path(shard).name
            folder=root/'shards'/name
            require((root/shard).resolve()==folder.resolve(),'external detailed shard '+name)
            done=read(folder/'COMPLETE.json')
            require(done['signature']==run.get('shard_signatures',{}).get(name,run['signature'])
                    and done['outputs'],'incompatible detailed shard '+name)
            for filename,item in done['outputs'].items():
                check_file(Path('shards')/name/filename,item['size'])
    else:
        qc=data_path(root,'qc')
        m=read(qc/'manifest.json')
        require(m['status']=='complete' and m.get('build',m.get('genome_build'))=='GRCh38',
                'incomplete GRCh38 merge')
        if kind=='avi':
            cover(m['chromosomes'])
            for name in ('windows.tsv.gz','top_windows.tsv','hotspots.bed','cutoffs.tsv'):
                check_file(name)
            for chrom in chromosomes:
                done=read(qc/(chrom+'.json'))
                require(done['status']=='complete' and done['parameters']==m['score_parameters'],
                        'incompatible AVI shard '+chrom)
                check_file('shards/'+chrom+'.windows.tsv.gz',done['output_identity']['size'])
        else:
            require(m['target']==kind and 'ALL' in m['populations'],'wrong target or missing ALL population')
            cover(item['chrom'] for item in m['shards'])
            for chrom in chromosomes:
                done=read(qc/(chrom+'.json'))
                require(done['status']=='complete' and done['version']==m['version'] and
                        {'sites','controls','windows'}<=set(done['outputs']),'incomplete summary shard '+chrom)
                for item in done['outputs'].values():
                    check_file(item['path'],item['size'])
    inventory=read(root/'PRODUCT.json')
    require(inventory['status']=='complete' and inventory['genome_build']=='GRCh38' and
            inventory['files'],'incomplete product inventory')
    for item in inventory['files']:
        check_file(item['path'],item['bytes'])


def binding(output):
    """Return runtime module + subpath for configured permanent destinations."""
    output = Path(output).expanduser().absolute()
    d = defaults()
    for key, module in (('summary','3.allele3_scan'), ('detailed','3.allele3_scan/gnomad_detailed'), ('avi','4.avi_scan')):
        root = d[key].expanduser().absolute()
        if output.is_relative_to(root):
            # Explicit legacy stores under analysis retain their existing layout.
            if root.is_relative_to(d['analysis'].expanduser().absolute()): return None
            return d['analysis']/module, output.relative_to(root)
    root = d['results'].expanduser().absolute()
    if output.is_relative_to(root):
        relative = output.relative_to(root)
        if len(relative.parts)>=2 and relative.parts[0] in RESEARCH_MODULES:
            return d['analysis'], relative
        if relative.parts and relative.parts[0] in {'hotspots','density','herv_enrichment','base_simulation','base_occupancy'} and not (len(relative.parts)>1 and relative.parts[1] in {'tmp','logs','jobs','qc'}):
            return root/relative.parts[0], Path(*relative.parts[1:])
    return None


def support(output, kind):
    pair = binding(output)
    return pair[0]/kind/pair[1] if pair else None


def permanent(output):
    return binding(output) is not None


# Direct central support paths without filesystem compatibility aliases.
import fcntl
product_support = support

MULTI_TARGET = { 'enrich_test', 'allele_test'}


def support_path(output, kind):
    output = Path(output).absolute()
    product = product_support(output, kind)
    if product is not None: return product
    module = next((p for p in output.parents if p.name in MULTI_TARGET), None)
    return module/kind/output.relative_to(module) if module else output/kind


def data_path(output, kind):
    """Direct destination for scientific QC or centralized runtime; no aliases."""
    output = Path(output).expanduser().absolute()
    if not permanent(output):
        if kind == 'qc' and (output/'metadata/manifest.json').is_file():
            return output/'metadata'
        return output / kind
    if kind == 'qc' and 'herv_highlights' in output.parts:
        # The HERV renderer consumes the same qc/ hierarchy at every level.
        return output/'qc'
    if kind == 'qc' and not support_path(output, 'tmp').is_relative_to(output):
        return output / 'metadata'
    return support_path(output, kind)


def prepare(output):
    output = Path(output).expanduser().absolute()
    if not permanent(output):
        return
    output.mkdir(parents=True, exist_ok=True)
    lockdir = support_path(output, 'qc')
    lockdir.mkdir(parents=True, exist_ok=True)
    with (lockdir / 'layout.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        for kind in ('jobs', 'logs', 'qc', 'tmp'):
            source, destination = output / kind, data_path(output, kind)
            destination.mkdir(parents=True, exist_ok=True)
            if source == destination:
                continue
            if source.is_symlink() or source.exists():
                raise ValueError('Unexpected noncanonical support path: ' + str(source))


# Kept as an internal callable name for existing importers.
prepare_product = prepare


# Read GRCh38 X and XY from the same reference contig, in distinct scan shards.
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "0f"))
from chromosome_selection import PAR, select


def labels(value):
    if value is None:
        value = "autosome"
    if not isinstance(value, str):
        value = ",".join(map(str, value))
    if value == "autosomes":
        value = "autosome"
    return select(value, ("X", "XY", "Y", "MT", "M"))


def physical(label):
    return {"XY": "X", "chrXY": "chrX"}.get(label, label)


def logical_x(pos, build="38"):
    (a, b), (c, d) = PAR[str(build).removeprefix("GRCh")]
    return "XY" if a <= pos <= b or c <= pos <= d else "X"


def x_intervals(label, build, length):
    (a, b), (c, d) = PAR[str(build).removeprefix("GRCh")]
    parts = [(a-1,b), (c-1,d)] if label == "XY" else [(0,a-1), (b,c-1), (d,length)]
    return [(lo, min(hi, length)) for lo,hi in parts if lo < min(hi,length)]


if __name__ == '__main__':
    import argparse
    p = argparse.ArgumentParser(description='Direct central support paths without filesystem compatibility aliases.')
    p.add_argument('output', type=Path)
    p.add_argument('--permanent-only', action='store_true')
    p.add_argument('--kind', choices=('jobs','logs','qc','tmp'))
    a = p.parse_args()
    if a.kind: print(support_path(a.output, a.kind) if not a.permanent_only or permanent(a.output) else '')
    else: prepare(a.output)
