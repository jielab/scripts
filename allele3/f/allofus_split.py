#!/usr/bin/env python3
"""Convert All of Us summaries once into indexed, chromosome-partitioned VCFs."""
import argparse
import gzip
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
from pathlib import Path
from urllib.parse import quote
from contextlib import contextmanager

VERSION = 'allofus-vcf-split-1'


def identity(path):
    path = Path(path).resolve()
    stat = path.stat()
    return dict(path=str(path), size=stat.st_size, mtime_ns=stat.st_mtime_ns)


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name+'.partial')
    temp.write_text(json.dumps(value, indent=2)+'\n')
    temp.replace(path)


def valid_file(root, record):
    return all((root/record[key]['name']).is_file() and
               identity(root/record[key]['name']) == record[key]['identity']
               for key in ('vcf', 'index'))


def convert(source, out, runtime, cores=4, replace=False, bgzip='bgzip', tabix='tabix', part=None):
    from summary_scan import discover_aou_schema, chromosome, NA
    source, out, runtime = Path(source).resolve(), Path(out).resolve(), Path(runtime).resolve()
    if out == source or out in source.parents:
        raise ValueError('Output must be separate from the source file')
    source_id = identity(source)
    schema = discover_aou_schema(source)
    signature = dict(version=VERSION, source=source_id, schema=schema)
    out.mkdir(parents=True, exist_ok=True)
    runtime.mkdir(parents=True, exist_ok=True)
    import fcntl
    with (out/('.'+part['chrom']+'.lock' if part else '.split.lock')).open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX|fcntl.LOCK_NB)
        manifest_path = runtime/'qc'/(part['chrom']+'.manifest.json') if part else out/'manifest.json'
        if not replace and manifest_path.is_file():
            prior = json.loads(manifest_path.read_text())
            if prior.get('signature') == signature and prior.get('status') == 'complete' and all(valid_file(out,r) for r in prior['files']):
                print('[allofus-split] REUSE all completed VCFs', flush=True)
                return prior
        write_json(manifest_path, dict(status='running', signature=signature, files=[]))
        header = None
        current = None
        writer = None
        output = None
        temp = None
        reused = False
        completed = set()
        files = []
        rows = 0
        chromosome_rows = 0
        last_position = 0
        started = time.monotonic()

        def finish():
            nonlocal writer, output, temp
            if current is None:
                return
            receipt = runtime/'qc'/(current+'.json')
            if reused:
                record = json.loads(receipt.read_text())
                if record['rows'] != chromosome_rows:
                    raise ValueError('Source chromosome row count changed')
            else:
                writer.stdin.close()
                code = writer.wait()
                writer = None
                output.close()
                output = None
                if code:
                    raise RuntimeError('bgzip failed for '+current)
                subprocess.run([tabix, '-f', '-p', 'vcf', str(temp)], check=True)
                final = out/(current+'.vcf.bgz')
                temp.replace(final)
                Path(str(temp)+'.tbi').replace(Path(str(final)+'.tbi'))
                record = dict(chrom=current, rows=chromosome_rows, signature=signature,
                    vcf=dict(name=final.name, identity=identity(final)),
                    index=dict(name=final.name+'.tbi', identity=identity(str(final)+'.tbi')))
                write_json(receipt, record)
                temp = None
            files.append(record)
            completed.add(current)
            print(f'[allofus-split] {"REUSE" if reused else "DONE"} {current}: {chromosome_rows:,} rows', flush=True)

        try:
            with chromosome_stream(part) if part else gzip.open(source, 'rt', newline='') as stream:
                for line in stream:
                    if not line.strip() or line.startswith('##'):
                        continue
                    fields = line.rstrip('\r\n').split('\t')
                    if header is None:
                        if len(fields) != len(set(fields)):
                            raise ValueError('Duplicate source headers')
                        header = {k:i for i,k in enumerate(fields)}
                        populations = {p:{k:header[v] for k,v in cols.items()} for p,cols in schema['populations'].items()}
                        continue
                    if len(fields) != len(header):
                        raise ValueError('Malformed source row')
                    chrom = chromosome(fields[header[schema['chrom']]])
                    if chrom is None or (part and chrom != part['chrom']):
                        raise ValueError('Unexpected chromosome in source range')
                    pos = int(fields[header[schema['pos']]])
                    if schema.get('coordinate_system') == '0-based-half-open':
                        pos += 1
                    if pos < 1:
                        raise ValueError('Invalid source coordinate')
                    if chrom != current:
                        finish()
                        if chrom in completed:
                            raise ValueError('Source revisits chromosome; coordinate-sorted input required')
                        current, chromosome_rows, last_position = chrom, 0, 0
                        receipt = runtime/'qc'/(chrom+'.json')
                        old = json.loads(receipt.read_text()) if receipt.is_file() else {}
                        reused = not replace and old.get('signature') == signature and valid_file(out, old)
                        if not reused:
                            temp = out/('.'+chrom+'.partial.vcf.bgz')
                            output = temp.open('wb')
                            writer = subprocess.Popen([bgzip, '-c', '-@', str(max(1,cores-1))], stdin=subprocess.PIPE, stdout=output)
                            meta = ['##fileformat=VCFv4.2','##reference=GRCh38','##source='+VERSION,
                                    '##allele3_joint_counts=false', '##contig=<ID='+chrom+'>',
                                    '##ALT=<ID=AOU_NON_SNV,Description="Non-SNV source observation; excluded from SNV estimates">',
                                    '##INFO=<ID=AOU_NON_SNV,Number=0,Type=Flag,Description="Source interval is not a single-nucleotide variant">',
                                    '##INFO=<ID=AOU_REF,Number=1,Type=String,Description="URL-encoded original REF for non-SNV record">',
                                    '##INFO=<ID=AOU_ALT,Number=1,Type=String,Description="URL-encoded original ALT for non-SNV record">',
                                    '##INFO=<ID=AOU_END,Number=1,Type=Integer,Description="Original source End coordinate">']
                            for pop, cols in populations.items():
                                for kind in cols:
                                    tag = kind.upper()+('' if pop=='ALL' else '_'+pop.lower())
                                    meta.append('##INFO=<ID='+tag+',Number='+('1' if kind=='an' else 'A')+',Type='+('Float' if kind=='af' else 'Integer')+',Description="Observed All of Us '+pop+' '+kind.upper()+'; no inferred counts">')
                            writer.stdin.write(('\n'.join(meta)+'\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n').encode())
                    if pos < last_position:
                        raise ValueError('Source coordinates are not sorted within '+chrom)
                    last_position = pos
                    chromosome_rows += 1
                    rows += 1
                    if not reused:
                        ref, alt = fields[header[schema['ref']]].upper(), fields[header[schema['alt']]].upper()
                        end = int(fields[header[schema['end']]]) if schema.get('end') else pos
                        non_snv = end != pos or len(ref) != 1 or ref not in 'ACGT'
                        info = []
                        if non_snv:
                            info = ['AOU_NON_SNV','AOU_REF='+quote(ref,safe=''),'AOU_ALT='+quote(alt,safe=''),'AOU_END='+str(end)]
                            ref, alt = ref[0] if ref and ref[0] in 'ACGT' else 'N', '<AOU_NON_SNV>'
                        else:
                            alt = ','.join(a if re.fullmatch('[ACGTN]+',a) else '<AOU_NON_SNV>' for a in alt.split(','))
                        for pop, cols in populations.items():
                            for kind,index in cols.items():
                                value = fields[index]
                                tag = kind.upper()+('' if pop=='ALL' else '_'+pop.lower())
                                info.append(tag+'='+('.' if value in NA else value))
                        writer.stdin.write(f'{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t{";".join(info)}\n'.encode())
                    if rows % 10000000 == 0:
                        print(f'[allofus-split] {chrom}:{pos:,} rows={rows:,} elapsed={time.monotonic()-started:.0f}s', flush=True)
            finish()
            if part and identity(part['path']) != part['identity']:
                raise RuntimeError('Prepared input changed during conversion')
            if identity(source) != source_id:
                raise RuntimeError('Source changed during conversion')
            if not files:
                raise ValueError('No chromosome records in source')
            result = dict(status='complete', signature=signature, files=files, source_rows=rows,
                          build='GRCh38', joint_counts=False, count_semantics='Only source AC/AN columns are emitted; AF-only populations remain AF-only.')
            write_json(manifest_path, result)
            return result
        finally:
            if writer is not None:
                writer.stdin.close()
                writer.terminate()
                writer.wait()
            if output is not None:
                output.close()
            if temp is not None:
                temp.unlink(missing_ok=True)
                Path(str(temp)+'.tbi').unlink(missing_ok=True)



def index_ranges(source, index):
    """ANNOVAR index offsets refer to the uncompressed TSV, never gzip bytes."""
    from summary_scan import chromosome
    ranges = {}
    with Path(index).open() as f:
        meta = f.readline().split()
        if len(meta) != 3 or meta[0] != '#BIN':
            raise ValueError('Expected ANNOVAR #BIN index')
        size = int(meta[2])
        for line in f:
            fields = line.split()
            if len(fields) != 4: raise ValueError('Malformed source index')
            chrom = chromosome(fields[0])
            lo, hi = map(int, fields[2:])
            if not chrom or lo < 0 or hi <= lo: raise ValueError('Invalid indexed range')
            old = ranges.get(chrom, (lo, hi))
            ranges[chrom] = [min(lo, old[0]), max(hi, old[1])]
    with gzip.open(source, 'rb') as f:
        header = f.readline()
    end = len(header)
    if not header.endswith(b'\n'): raise ValueError('Missing TSV header newline')
    for chrom, (lo, hi) in sorted(ranges.items(), key=lambda x:x[1][0]):
        if lo != end: raise ValueError('Index chromosome ranges overlap or leave gaps')
        end = hi
    if end != size or not ranges: raise ValueError('Index does not cover the complete source')
    return dict(ranges=ranges, size=size, header=header.decode())


@contextmanager
def chromosome_stream(part):
    with open(part['path'], 'rb') as f:
        lo, hi = part['range']
        if lo:
            f.seek(lo-1)
            if f.read(1) != b'\n': raise ValueError('Chromosome start is not a line boundary')
        f.seek(lo)
        def lines():
            yield part['header']
            while f.tell() < hi:
                line = f.readline()
                if not line or f.tell() > hi: raise ValueError('Invalid chromosome end offset')
                yield line.decode()
        yield lines()


def prepare(a):
    import fcntl
    from summary_scan import discover_aou_schema
    a.runtime.mkdir(parents=True, exist_ok=True)
    with (a.runtime/'prepare.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX|fcntl.LOCK_NB)
        signature = dict(version=VERSION, source=identity(a.source), schema=discover_aou_schema(a.source))
        idx_id = identity(a.index)
        ranges = index_ranges(a.source, a.index)
        marker = a.runtime/'qc/prepared.json'
        raw = a.runtime/'tmp/hg38_allofus.txt'
        old = json.loads(marker.read_text()) if marker.exists() else {}
        if (a.replace == 'FALSE' and old.get('signature') == signature and old.get('index') == idx_id
                and raw.is_file() and old.get('prepared') == identity(raw)):
            print('[allofus-split] REUSE prepared TSV', flush=True)
        else:
            raw.parent.mkdir(parents=True, exist_ok=True)
            temp = raw.with_suffix('.txt.partial')
            print('[allofus-split] Decompress once; expected bytes='+str(ranges['size']), flush=True)
            try:
                with temp.open('wb') as out:
                    subprocess.run(['gzip','-dc','--',str(a.source)], stdout=out, check=True)
                if temp.stat().st_size != ranges['size']: raise ValueError('Decompressed size differs from index')
                with temp.open('rb') as f:
                    for c, (lo, hi) in ranges['ranges'].items():
                        f.seek(lo)
                        if f.readline().split(b'\t',1)[0].decode().removeprefix('chr') != c.removeprefix('chr'):
                            raise ValueError('Index chromosome does not match source: '+c)
                        f.seek(hi-1)
                        if f.read(1) != b'\n': raise ValueError('Index ends inside a record')
                if identity(a.source) != signature['source'] or identity(a.index) != idx_id:
                    raise ValueError('Source/index changed during preparation')
                temp.replace(raw)
                old = dict(signature=signature,index=idx_id,prepared=identity(raw),**ranges)
                write_json(marker, old)
            finally:
                temp.unlink(missing_ok=True)
        a.out.mkdir(parents=True, exist_ok=True)
        write_json(a.out/'manifest.json',dict(status='running',signature=signature,files=[]))
        print('[allofus-split] PREPARE DONE; chromosome jobs may start',flush=True)
        return old


def prepared(a):
    data = json.loads((a.runtime/'qc/prepared.json').read_text())
    if data['signature']['source'] != identity(a.source) or data['index'] != identity(a.index):
        raise ValueError('Source/index changed; rerun preparation')
    if data['prepared'] != identity(data['prepared']['path']):
        raise ValueError('Prepared TSV changed; rerun preparation')
    return data


def chromosome_job(a):
    data = prepared(a)
    part = dict(chrom=a.chrom,path=data['prepared']['path'],identity=data['prepared'],
                range=data['ranges'][a.chrom],header=data['header'])
    return convert(a.source,a.out,a.runtime,a.cores,a.replace=='TRUE',part=part)


def finalize(a):
    data = prepared(a)
    files = []
    for chrom in data['ranges']:
        record = json.loads((a.runtime/'qc'/(chrom+'.json')).read_text())
        if record['signature'] != data['signature'] or not valid_file(a.out,record):
            raise ValueError('Incomplete or stale chromosome: '+chrom)
        files.append(record)
    result = dict(status='complete',signature=data['signature'],files=files,
                  source_rows=sum(r['rows'] for r in files),build='GRCh38',joint_counts=False,
                  count_semantics='Only actual source AC/AN are emitted; AF-only stays AF-only.')
    write_json(a.out/'manifest.json',result)
    print('[allofus-split] COMPLETE '+str(len(files))+' chromosome VCFs and indexes',flush=True)
    return result


def reusable_sites(a):
    """Validate published outputs independently of the disposable analysis folder."""
    if a.replace!='FALSE':return False
    path=a.out/'manifest.json'
    if not path.is_file():return False
    try:
        m=json.loads(path.read_text())
        sig=m['signature']
        if (m['status']!='complete' or m['build']!='GRCh38' or sig['version']!=VERSION
                or not sig['schema'] or sig['source']['path']!=str(a.source)):
            return False
        if a.source.exists() and identity(a.source)!=sig['source']:return False
        records=m['files']
        names={r['chrom'] for r in records}
        if len(names)!=len(records) or not {'chr'+str(c) for c in range(1,23)} <= names:return False
        if m['source_rows']!=sum(r['rows'] for r in records):return False
        for r in records:
            c=r['chrom']
            if not re.fullmatch(r'chr(?:[1-9]|1[0-9]|2[0-2]|X|XY|Y|M)',c):return False
            if r['signature']!=sig or r['rows']<=0:return False
            for key,suffix in [('vcf','.vcf.bgz'),('index','.vcf.bgz.tbi')]:
                if r[key]['name']!=c+suffix or r[key]['identity']['size']<=0:return False
            if not valid_file(a.out,r):return False
    except (KeyError,OSError,TypeError,ValueError):
        return False
    if not a.plan_only:
        for r in records:write_json(a.runtime/'qc'/(r['chrom']+'.json'),r)
        write_json(a.runtime/'qc/reused.json',dict(manifest=identity(path),chromosomes=len(names),
                   source_checked=a.source.is_file(),rows=m['source_rows']))
    print('[allofus-split] REUSE',len(names),'VCF/index pairs.',path,
          'Original source checked:',a.source.is_file(),flush=True)
    return True


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    data = Path(os.environ.get('DIR_DATA','/work/sph-huangj/data'))
    analysis = Path(os.environ.get('ALLELE_ANALYSIS_ROOT') or Path(os.environ.get('ANALYSIS_ROOT','/work/sph-huangj/analysis'))/'allele3')
    p.add_argument('--source',type=Path,default=data/'annot/allofus/38/hg38_allofus.txt.gz')
    p.add_argument('--index',type=Path,help='ANNOVAR index [source without .gz + .idx]')
    p.add_argument('--out',type=Path,default=data/'annot/allofus/38/sites')
    p.add_argument('--runtime',type=Path,default=analysis/'0.split_allofus')
    p.add_argument('--cores',type=int,default=2,help='CPU slots per chromosome job [2]')
    p.add_argument('--queue',default=os.environ.get('ALLELE_JOB_QUEUE','38'))
    p.add_argument('--submit',choices=['auto','local','hpc'],default='auto')
    p.add_argument('--wait',choices=['TRUE','FALSE'],default='FALSE')
    p.add_argument('--replace',choices=['TRUE','FALSE'],default='FALSE')
    p.add_argument('--grch',choices=['38'],default='38')
    p.add_argument('--plan-only',action='store_true')
    p.add_argument('--stage',choices=['prepare','chromosome','finalize'],help=argparse.SUPPRESS)
    p.add_argument('--chrom',help=argparse.SUPPRESS)
    a=p.parse_args(argv)
    if a.cores<1:p.error('--cores must be positive')
    for key in ('source','out','runtime'):setattr(a,key,getattr(a,key).resolve())
    a.index=(a.index or Path(str(a.source).removesuffix('.gz')+'.idx')).resolve()
    if a.stage:
        if a.submit=='hpc' and not os.environ.get('LSB_JOBID'):p.error('HPC worker requires an allocation')
        {'prepare':prepare,'chromosome':chromosome_job,'finalize':finalize}[a.stage](a)
        return
    mode = a.submit if a.submit != 'auto' else os.environ.get('submit', 'auto')
    if mode == 'auto':
        mode = 'hpc' if shutil.which('bsub') else 'local'
    if reusable_sites(a):return
    ranges=index_ranges(a.source,a.index)
    # Unique command directories prevent a later invocation from changing queued work.
    jobdir=a.runtime/'jobs'/(time.strftime('%Y%m%d-%H%M%S')+'-'+str(os.getpid()))
    jobdir.mkdir(parents=True,exist_ok=True)
    (a.runtime/'logs').mkdir(parents=True,exist_ok=True)
    common=[sys.executable,str(Path(__file__).resolve()),'--submit',mode,'--source',str(a.source),
            '--index',str(a.index),'--out',str(a.out),'--runtime',str(a.runtime),
            '--cores',str(a.cores),'--replace',a.replace]
    jobs=[('prepare',['--stage','prepare'],[],1)]
    for chrom in ranges['ranges']:
        jobs.append((chrom,['--stage','chromosome','--chrom',chrom],['prepare'],a.cores))
    jobs.append(('finalize',['--stage','finalize'],list(ranges['ranges']),1))
    plan=[]
    for name,tail,deps,cores in jobs:
        script=jobdir/(name+'.cmd')
        checks=''.join('test -s '+shlex.quote(str(jobdir/(dep+'.ok')))+' || exit 1\n' for dep in deps)
        script.write_text('#!/usr/bin/env bash\nset -euo pipefail\nexport PATH='+shlex.quote(os.environ['PATH'])+
                          '\n'+checks+shlex.join(common+tail)+'\necho ok > '+shlex.quote(str(jobdir/(name+'.ok')))+'\n')
        plan.append(dict(name=name,lsf_name='allele3.allofus.split.'+name,script=str(script),deps=deps,cores=cores))
    write_json(jobdir/'plan.json',dict(jobs=plan,source=str(a.source),out=str(a.out)))
    print(f'[allofus-split] {len(ranges["ranges"])} chromosome jobs; one preparation and one final check. Plan: {jobdir}',flush=True)
    if a.plan_only:return
    if mode=='local':
        from concurrent.futures import ThreadPoolExecutor
        subprocess.run(['bash',plan[0]['script']],check=True)
        with ThreadPoolExecutor(max_workers=min(len(ranges['ranges']),max(1,(os.cpu_count() or 1)//a.cores))) as pool:
            list(pool.map(lambda j:subprocess.run(['bash',j['script']],check=True),plan[1:-1]))
        subprocess.run(['bash',plan[-1]['script']],check=True)
        return
    ids={}
    for job in plan:
        name=job['name']
        args=['bsub','-J',job['lsf_name'],'-q',a.queue,'-n',str(job['cores']),'-R','span[hosts=1]',
              '-oo',str(a.runtime/'logs'/(name+'.%J.out')),'-eo',str(a.runtime/'logs'/(name+'.%J.err'))]
        if job['deps']:args+=['-w',' && '.join('ended('+ids[d]+')' for d in job['deps'])]
        if name=='finalize' and a.wait=='TRUE':args+=['-K']
        with open(job['script']) as f:
            result=subprocess.run(args,stdin=f,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        print(result.stdout,flush=True)
        match=re.search(r'Job <(\d+)>',result.stdout)
        if match:
            ids[name]=match.group(1);write_json(jobdir/'submitted.json',ids)
        if result.returncode or not match or (name=='finalize' and a.wait=='TRUE' and not (jobdir/'finalize.ok').is_file()):raise RuntimeError('Submission/wait failed for '+name+'; see '+str(jobdir/'submitted.json'))


if __name__=='__main__':main()
