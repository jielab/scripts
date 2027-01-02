"""Resumable per-chromosome export and conservative, allele-preserving liftover."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import fcntl
import gzip
import itertools
import json
import os
from pathlib import Path

import sys as _path_sys
_path_sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "0f"))
from workflow_paths import configured_path
from workflow_mode import resolve_mode
import re
import shlex
import shutil
import subprocess
import tempfile

SCHEMA = 2


def run(argv, **kw):
    print('+ ' + shlex.join(map(str, argv)), flush=True)
    subprocess.run(list(map(str, argv)), check=True, **kw)


def state(path):
    p = Path(path).absolute()
    s = p.stat()
    return [str(p), s.st_size, s.st_mtime_ns]


def save(path, data):
    p = Path(path)
    p.parent.mkdir(exist_ok=True,parents=True)
    temp = p.with_suffix(p.suffix + '.partial')
    temp.write_text(json.dumps(data, indent=2) + '\n')
    temp.replace(p)


def reusable(receipt, identity, outputs, replace):
    if replace or not receipt.is_file() or not all(p.is_file() for p in outputs):
        return False
    prior = json.loads(receipt.read_text())
    return prior.get('identity') == identity and prior.get('outputs') == [state(p) for p in outputs]


def record(receipt, identity, outputs, **kw):
    save(receipt, dict(identity=identity, outputs=[state(p) for p in outputs], **kw))


def canonical(chrom):
    chrom = chrom.removeprefix('chr')
    return {'23':'X', '24':'Y', '25':'XY', '26':'MT', 'M':'MT'}.get(chrom, chrom)


def plink(args, *extra):
    run(['plink2', '--threads', args.threads, '--memory', args.memory_mb, *extra])


def publish(source, target):
    """Stage on the destination filesystem before atomic publication."""
    target = Path(target)
    pending = target.with_name(target.name+'.partial')
    shutil.copyfile(source, pending)
    pending.replace(target)


def link(source, target):
    target = Path(target)
    pending = target.with_name(target.name+'.partial')
    pending.unlink(missing_ok=True)
    try:
        os.link(Path(source).resolve(), pending)
    except OSError:
        shutil.copy2(source, pending)
    pending.replace(target)


def rows(path):
    with Path(path).open() as handle:
        for line in handle:
            if not line.startswith('#'): yield line.rstrip('\n').split('\t')


def fasta_aliases(references, chromosomes):
    """Resolve each requested chromosome to exactly one FASTA contig."""
    by_chrom = {}
    for name in references:
        by_chrom.setdefault(canonical(name), []).append(name)
    result = {}
    for chrom in sorted(chromosomes):
        matches = by_chrom.get(canonical(chrom), [])
        if len(matches) > 1:
            raise ValueError('Ambiguous FASTA chromosome aliases for ' + chrom + ': ' + ', '.join(matches))
        if matches:
            result[chrom] = matches[0]
    if not result:
        raise ValueError('No PVAR chromosomes match the FASTA contigs: ' + ', '.join(sorted(chromosomes)))
    return result


def lift_pvar(source, target, chain, fasta, work, report):
    """Keep all PVAR rows/alleles; change POS only, failures become -1."""
    import pysam
    bed, mapped, rejected, ordered = [work/n for n in ('source.bed','mapped.bed','unmapped.bed','ordered.bed')]
    total = 0
    chromosomes = set()
    with bed.open('w') as dst:
        for fields in rows(source):
            total += 1
            chrom, pos, _, ref = fields[:4]
            c = 'chr' + canonical(chrom)
            if c == 'chrMT': c = 'chrM'
            chromosomes.add(c)
            if int(pos) > 0 and re.fullmatch('[ACGTNacgtn]+', ref):
                dst.write(f'{c}\t{int(pos)-1}\t{int(pos)-1+len(ref)}\t{total}\t0\t+\n')
    # Read only the FASTA index here, before invoking liftOver or opening outputs.
    with pysam.FastaFile(str(fasta)) as refgen:
        reference_names = fasta_aliases(refgen.references, chromosomes)
    run(['liftOver', '-minMatch=1.0', bed, chain, mapped, rejected])
    with ordered.open('w') as dst:
        run(['sort', '-T', work, '-k4,4n', mapped], stdout=dst, env=dict(os.environ, LC_ALL='C'))
    counts = Counter(total=total)
    with pysam.FastaFile(str(fasta)) as refgen, ordered.open() as maps, Path(source).open() as src, Path(target).open('w') as dst, gzip.open(report, 'wt') as reject:
        groups = itertools.groupby((l.rstrip('\n').split('\t') for l in maps), key=lambda x:int(x[3]))
        current = next(groups, None)
        row = 0
        reject.write('source_row\tCHROM37\tPOS37\tID\tREF\tALT\treason\n')
        for line in src:
            if line.startswith('##reference='): continue
            if line.startswith('#CHROM'): dst.write('##reference=GRCh38\n')
            if line.startswith('#'): dst.write(line); continue
            row += 1
            fields = line.rstrip('\n').split('\t')
            chrom, pos, vid, ref, alt = fields[:5]
            expected = 'chr' + canonical(chrom)
            if expected == 'chrMT': expected = 'chrM'
            reason = 'unmapped_or_unsupported_REF'
            hits = []
            if current is not None and current[0] == row:
                hits = list(current[1]); current = next(groups, None)
            new_pos = -1
            if len(hits) > 1: reason = 'multiple_mappings'
            elif hits:
                c, start, end, _, _, strand = hits[0]
                start, end = int(start), int(end)
                reference_name = reference_names.get(c)
                if strand != '+': reason = 'reverse_strand'
                elif c != expected: reason = 'different_chromosome'
                elif end-start != len(ref): reason = 'changed_REF_span'
                elif reference_name is None or start < 0 or end > refgen.get_reference_length(reference_name): reason = 'outside_reference'
                elif refgen.fetch(reference_name, start, end).upper() != ref.upper(): reason = 'REF_mismatch'
                else:
                    new_pos = start+1
                    reason = 'accepted'
            counts[reason] += 1
            if new_pos == -1: reject.write(f'{row}\t{chrom}\t{pos}\t{vid}\t{ref}\t{alt}\t{reason}\n')
            fields[1] = str(new_pos)
            dst.write('\t'.join(fields)+'\n')
    if sum(v for k,v in counts.items() if k != 'total') != total:
        raise RuntimeError('Liftover accounting mismatch')
    return dict(counts)


def chromosome(args, chrom, source_state, scratch):
    d37, d38 = map(Path, (args.out37, args.out38))
    label = 'chr' + ('M' if chrom == 'MT' else chrom)
    prefix37, prefix38 = d37/'pfile'/label, d38/'pfile'/label
    receipt37, receipt38 = Path(args.runtime)/'qc/37', Path(args.runtime)/'qc/38'
    work = scratch/label; work.mkdir()
    identity = dict(schema=SCHEMA, source=source_state, chrom=chrom, export='make-pgen', build=37)
    outputs = [Path(str(prefix37)+suffix) for suffix in ('.pgen','.pvar','.psam')]
    if not reusable(receipt37/(label+'.json'), identity, outputs, args.replace):
        staged = work/label
        plink(args, '--pfile', args.input_prefix, '--chr', chrom, '--make-pgen', '--out', staged)
        for dst,suffix in zip(outputs,('.pgen','.pvar','.psam')): publish(str(staged)+suffix,dst)
        publish(str(staged)+'.log',Path(args.runtime)/'logs'/(label+'.split.log'))
        record(receipt37/(label+'.json'), identity, outputs)
        for suffix in ('.pgen','.pvar','.psam'): Path(str(staged)+suffix).unlink()
    identity = dict(schema=SCHEMA, source=[state(p) for p in outputs], chain=state(args.chain), fasta=state(args.fasta), policy='unique_forward_same_chrom_exact_REF_POS_minus_1_fasta_alias_v1')
    rejected = receipt38/(label+'.rejected.tsv.gz')
    lifted = [Path(str(prefix38)+suffix) for suffix in ('.pgen','.pvar','.psam')]
    outputs = lifted+[rejected]
    if not reusable(receipt38/(label+'.json'), identity, outputs, args.replace):
        counts = lift_pvar(str(prefix37)+'.pvar', work/'lifted.pvar', args.chain, args.fasta, work, work/'rejected.tsv.gz')
        publish(work/'lifted.pvar',lifted[1]);publish(work/'rejected.tsv.gz',rejected)
        link(str(prefix37)+'.pgen',lifted[0]);link(str(prefix37)+'.psam',lifted[2])
        record(receipt38/(label+'.json'),identity,outputs,counts=counts)
    shutil.rmtree(work)
    return prefix38


ORDER=[str(i) for i in range(1,23)]+['X','Y','MT']
SUFFIXES=('.pgen','.pvar','.psam')


def label(c):
    return 'chr'+('M' if c=='MT' else c)


def requested(args):
    if args.chromosomes=='auto':return ORDER
    chosen=[canonical(c.strip()) for c in args.chromosomes.split(',')]
    if not chosen or len(set(chosen))!=len(chosen) or set(chosen)-set(ORDER):
        raise ValueError('Provide unique chromosomes 1-22, X, Y or MT')
    return chosen


def source_state(args):
    return [state(args.input_prefix+s) for s in SUFFIXES]


def split_plan(args):
    # Discover actual contigs from the large PVAR on a compute node.
    # Empty automatic slots exit before invoking PLINK or creating pfiles.
    jobs=[dict(key='prepare',parents=[],slots=1)]
    for i,c in enumerate(requested(args)):
        parents=['prepare']
        if i>=args.jobs:parents.append(jobs[1+i-args.jobs]['key'])
        jobs.append(dict(key=label(c),parents=parents,slots=args.threads))
    jobs.append(dict(key='merge',parents=[j['key'] for j in jobs[1:]],slots=1))
    for job in jobs:job['name']='allele3.ancient.split.'+job['key']
    return dict(queue=args.queue,output=args.out38,job_count=len(jobs),jobs=jobs,
                chromosomes=args.chromosomes,maximum_running=args.jobs,
                note='In auto mode, absent contigs are skipped using the preparation inventory.')


def setup(args):
    for build, directory in (('37',args.out37),('38',args.out38)):
        new=Path(args.runtime)/'qc'/build
        old=Path(directory)/'.ancient_split'
        new.parent.mkdir(parents=True,exist_ok=True)
        if old.is_symlink():
            if old.resolve()!=new.resolve():raise ValueError('Unexpected ancient QC link: '+str(old))
            old.unlink()
        elif old.exists():
            if new.exists():raise ValueError('Both ancient QC layouts exist: '+str(old))
            old.rename(new)
        new.mkdir(parents=True,exist_ok=True)
        (Path(directory)/'pfile').mkdir(parents=True,exist_ok=True)
    (Path(args.runtime)/'logs').mkdir(exist_ok=True)
    source=source_state(args)
    resources=lift_resources(args)
    available={canonical(row[0]) for row in rows(args.input_prefix+'.pvar')}
    if not available:raise ValueError('Empty ancient source panel')
    if args.chromosomes=='auto' and available-set(ORDER):
        raise ValueError('Unsupported contigs: '+str(available-set(ORDER)))
    if args.chromosomes!='auto' and set(requested(args))-available:
        raise ValueError('Missing chromosomes: '+str(set(requested(args))-available))
    chosen=[c for c in requested(args) if c in available]
    if source!=source_state(args) or resources!=lift_resources(args):
        raise ValueError('Source or reference changed during inventory')
    print('Selected chromosomes:',','.join(chosen),flush=True)
    return dict(source=source,resources=resources,chosen=chosen,complete=set(chosen)==available)


def verify_resources(args,info):
    if source_state(args)!=info['source'] or lift_resources(args)!=info['resources']:
        raise ValueError('Inputs changed during preparation. Resubmit the split.')


def part_state(args,stage):
    outputs=[state(Path(d)/'pfile'/(stage+s)) for d in (args.out37,args.out38) for s in SUFFIXES]
    if any(f[1]<=0 for f in outputs):raise ValueError('Empty chromosome product '+stage)
    return outputs


def merge_panel(args,info,scratch,progress):
    source=info['source']
    chosen=info['chosen']
    prefixes=[]
    for stage in (label(c) for c in requested(args)):
        marker=args.session/(stage+'.json')
        if not marker.is_file():raise RuntimeError('Missing chromosome completion: '+stage)
        check=json.loads(marker.read_text())
        required=stage in [label(c) for c in chosen]
        if check.get('session')!=str(args.session) or check.get('stage')!=stage or check.get('skipped')!= (not required):
            raise RuntimeError('Mismatched chromosome receipt: '+stage)
        if not required:continue
        if part_state(args,stage)!=check['outputs']:raise RuntimeError('Changed chromosome products: '+stage)
        prefixes.append(Path(args.out38)/'pfile'/stage)
    verify_resources(args,info)
    if not info['complete']:
        print('Subset complete. Whole-panel marker retained until a complete rebuild.',flush=True)
        return
    # Preserve the original global PGEN variant order, including failed liftOver sentinel rows.
    identity=dict(schema=SCHEMA,source=source,parts=[state(str(p)+'.pvar') for p in prefixes])
    final=Path(args.out38)/'ancient'
    outputs=[Path(str(final)+s) for s in SUFFIXES]
    receipt=Path(args.out38)/'ancient.prepare.json'
    if not reusable(receipt,identity,outputs,args.replace):
        streams={c:iter(rows(str(prefix)+'.pvar')) for c,prefix in zip(chosen,prefixes)}
        with open(args.input_prefix+'.pvar') as src,(scratch/'ancient.pvar').open('w') as dst:
            for line in src:
                if line.startswith('##reference='):continue
                if line.startswith('#CHROM'):dst.write('##reference=GRCh38\n')
                if line.startswith('#'):dst.write(line);continue
                original=line.rstrip('\n').split('\t')
                mapped=next(streams[canonical(original[0])],None)
                if mapped is None or canonical(mapped[0])!=canonical(original[0]) or mapped[2:5]!=original[2:5]:
                    raise ValueError('Split PVAR variant order/alleles changed')
                original[1]=mapped[1]
                dst.write('\t'.join(original)+'\n')
        if any(next(it,None) is not None for it in streams.values()):raise ValueError('Extra split rows')
        verify_resources(args,info)
        publish(scratch/'ancient.pvar',outputs[1])
        link(args.input_prefix+'.pgen',outputs[0])
        link(args.input_prefix+'.psam',outputs[2])
    verify_resources(args,info)
    record(receipt,identity,outputs,build='GRCh38',complete=True,resources=info['resources'])
    progress.unlink()
    print('COMPLETE '+str(receipt),flush=True)


def worker(args,stage):
    if args.submit=='hpc':
        if not os.environ.get('LSB_JOBID'):raise RuntimeError('No LSF allocation')
        if stage.startswith('chr') and int(os.environ.get('LSB_DJOB_NUMPROC',args.threads))<args.threads:
            raise RuntimeError('Insufficient PLINK CPU slots')
    session=args.session
    plan=json.loads((session/'plan.json').read_text())
    if stage not in {j['key'] for j in plan['jobs']} or plan['options']!=options(args) or plan['code']!=code_stamp():
        raise RuntimeError('Split code, options or requested stages changed. Resubmit.')
    out=Path(args.out38)
    out.mkdir(parents=True,exist_ok=True)
    progress=out/'ancient.prepare.inprogress'
    ready=session/'prepared.json'
    with (out/'.ancient_split.lock').open('a') as lock, (session/(stage+'.lock')).open('a') as own:
        fcntl.flock(own,fcntl.LOCK_EX|fcntl.LOCK_NB)
        fcntl.flock(lock,fcntl.LOCK_SH if stage.startswith('chr') else fcntl.LOCK_EX)
        if stage=='prepare':
            ready.unlink(missing_ok=True)
            info=setup(args)
            save(progress,dict(session=str(session)))
            save(ready,info)
            return
        if args.submit=='hpc':
            parents=['prepare'] if stage!='merge' else [label(c) for c in requested(args)]
            failed=[p for p in parents if not (session/(p+'.success')).is_file()]
            if failed:raise RuntimeError('Unsuccessful prerequisite jobs: '+', '.join(failed))
        if not ready.is_file() or not progress.exists() or json.loads(progress.read_text()).get('session')!=str(session):
            raise RuntimeError('Missing preparation or another submission owns this panel.')
        info=json.loads(ready.read_text())
        verify_resources(args,info)
        Path(args.scratch_root).mkdir(exist_ok=True,parents=True)
        with tempfile.TemporaryDirectory(prefix=stage+'-',dir=args.scratch_root) as td:
            if stage=='merge':
                merge_panel(args,info,Path(td),progress)
                return
            marker=session/(stage+'.json')
            marker.unlink(missing_ok=True)
            chrom=canonical(stage)
            skipped=chrom not in info['chosen']
            stats=[]
            if skipped:
                print('SKIP absent contig',stage,flush=True)
            else:
                chromosome(args,chrom,info['source'],Path(td))
                verify_resources(args,info)
                stats=part_state(args,stage)
            save(marker,dict(stage=stage,session=str(session),skipped=skipped,outputs=stats))


def options(args):
    return {k:v for k,v in vars(args).items() if k not in ('session','stage','plan_only','wait')}


def code_stamp():
    import hashlib
    return hashlib.sha256(Path(__file__).read_bytes()).hexdigest()


def dispatch(args):
    from stage_jobs import launch,session_dir
    plan=split_plan(args)
    if args.plan_only:
        plan['reuse']=reusable_panel(args)
        if plan['reuse']:plan.update(jobs=[],job_count=0)
        print(json.dumps(plan,indent=2))
        return
    if reusable_panel(args):return
    if args.submit=='hpc' and os.getenv('LSB_JOBID'):
        raise RuntimeError('Submit from the login host, or use --submit local inside an allocation')
    session=args.session=session_dir(args.runtime)
    plan.update(options=options(args),code=code_stamp())
    save(session/'plan.json',plan)
    if args.submit=='local':
        worker(args,'prepare')
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            list(pool.map(lambda c:worker(args,label(c)),requested(args)))
        worker(args,'merge')
        return
    base=[_path_sys.executable,'-u',str(Path(__file__).resolve()),'--session',str(session)]
    for k,v in options(args).items():
        base+=['--'+k.replace('_','-'),str(v).upper() if isinstance(v,bool) else str(v)]
    for j in plan['jobs']:j['argv']=base+['--stage',j['key']]
    launch(session,plan['jobs'],args.queue,args.wait,['merge'],Path(args.runtime)/'logs')


def lift_resources(a):
    files=[a.chain,a.fasta,a.fasta+'.fai']
    if a.fasta.endswith(('.gz','.bgz','.bgzf')):files.append(a.fasta+'.gzi')
    return [state(p) for p in files]


def reusable_panel(a):
    if a.replace or a.chromosomes!='auto':return False
    d=Path(a.out38)
    path=d/'ancient.prepare.json'
    if not path.is_file() or (d/'ancient.prepare.inprogress').exists():return False
    try:
        m=json.loads(path.read_text())
        key=m['identity']
        if m['complete'] is not True or m['build']!='GRCh38' or key['schema']!=SCHEMA:return False
        suffixes=('.pgen','.pvar','.psam')
        if key['source']!=[state(a.input_prefix+s) for s in suffixes]:return False
        if m['outputs']!=[state(d/('ancient'+s)) for s in suffixes]:return False
        if min(row[1] for row in m['outputs'])<=0:return False
        resources=lift_resources(a)
        legacy='resources' not in m
        if legacy:
            if a.chain!=configured_path('DIR_FILES')+'/liftOver/hg19ToHg38.over.chain.gz':return False
            if a.fasta!=configured_path('DIR_GEN')+'/1hgp/38/fasta/GRCH38.fasta.gz':return False
            if max(s[2] for s in resources)>m['outputs'][1][2]:return False
        elif m['resources']!=resources:return False
        names=set()
        for s in key['parts']:
            p=Path(s[0])
            if p.parent!=d/'pfile' or not re.fullmatch(r'chr(?:[1-9]|1[0-9]|2[0-2]|X|Y|M)\.pvar',p.name):return False
            if p.stem in names or s!=state(p) or s[1]<=0:return False
            names.add(p.stem)
            for ext in ('.pgen','.psam'):
                other=Path(a.out37)/'pfile'/(p.stem+ext)
                if not p.with_suffix(ext).samefile(other) or other.stat().st_size<=0:return False
        if not {'chr'+str(c) for c in range(1,23)}<=names:return False
    except (OSError,KeyError,ValueError,TypeError,IndexError):
        return False
    if not a.plan_only:
        save(Path(a.runtime)/'qc/reused.json',dict(receipt=state(path),legacy_reference=legacy,chromosomes=len(names)))
    if not a.plan_only:print('[ancient-split] REUSE GRCh38',path,'(legacy receipt, references checked by path and date)' if legacy else '',flush=True)
    return True


def main():
    gen = configured_path('DIR_GEN')
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--grch', type=int, choices=[38], default=38, help='Target build after liftOver [38]')
    p.add_argument('--input-prefix',default=gen+'/ancient/37/ancient')
    p.add_argument('--out37',default=gen+'/ancient/37')
    p.add_argument('--out38',default=gen+'/ancient/38')
    p.add_argument('--runtime',default=(os.environ.get('ALLELE_ANALYSIS_ROOT') or configured_path('ANALYSIS_ROOT')+'/allele3')+'/0.split_ancient')
    p.add_argument('--chain',default=configured_path('DIR_FILES')+'/liftOver/hg19ToHg38.over.chain.gz')
    p.add_argument('--fasta',default=gen+'/1hgp/38/fasta/GRCH38.fasta.gz')
    p.add_argument('--chromosomes',default='auto')
    p.add_argument('--scratch-root',default=None)
    for name,default in [('jobs',4),('threads',4),('memory-mb',8192),('job-memory-gb',64),('job-hours',120)]: p.add_argument('--'+name,type=int,default=default)
    p.add_argument('--queue',default=os.environ.get('ALLELE_JOB_QUEUE','38'));p.add_argument('--submit',choices=['auto','local','hpc'],default=None)
    p.add_argument('--wait',choices=['TRUE','FALSE'],default='FALSE')
    p.add_argument('--replace',choices=['TRUE','FALSE'],default='FALSE')
    p.add_argument('--plan-only',action='store_true');p.add_argument('--stage',help=argparse.SUPPRESS)
    p.add_argument('--session',type=Path,help=argparse.SUPPRESS)
    args=p.parse_args()
    args.submit=resolve_mode(args.submit)
    args.scratch_root=args.scratch_root or str(Path(args.runtime)/'tmp')
    if min(args.jobs,args.threads,args.memory_mb,args.job_memory_gb,args.job_hours)<=0: p.error('Resources must be positive')
    if (args.jobs if args.submit=='local' else 1)*(args.memory_mb+2048)>args.job_memory_gb*1024: p.error('Total memory must cover concurrent PLINK workers and overhead')
    for name in ('input_prefix','out37','out38','runtime','chain','fasta','scratch_root'):setattr(args,name,str(Path(getattr(args,name)).absolute()))
    if Path(args.out37)==Path(args.out38):p.error('GRCh37 and GRCh38 outputs must differ')
    args.replace=args.replace=='TRUE'
    if bool(args.stage)!=bool(args.session):p.error('Internal stage needs its session')
    if args.stage:
        if args.submit!='hpc' or args.plan_only:p.error('Internal stages are for submitted jobs only')
        worker(args,args.stage)
        return
    dispatch(args)


if __name__=='__main__':main()
