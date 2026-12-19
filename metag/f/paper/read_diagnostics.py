"""Reproducible pair-level QC on completed ranked splits. No classifier needed."""
import argparse
from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
import gzip
import json
from math import log2
from pathlib import Path
import random
import shutil
import sys

F = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(F))
from common import atomic_json, fingerprint, load_config, locked, resolve_mode, sha256
from fastq_stream import fragments, new_digest, update_digest
from ranked_storage import staging, publish_directory, recover_directory
from storage_layout import new_run
from scheduler import write_cmd, submit_cmd

DEFAULT_N = 100_000
DEFAULT_SEED = 66137
CACHE_FILES = ('qc.tsv', 'pairs.tsv.gz', 'R1.fastq.gz', 'R2.fastq.gz')
QC_FIELDS = 'sample stratum mate reads bases mean_length gc_fraction n_fraction q30_fraction low_entropy_fraction adapter_fraction'.split()
ADAPTERS = (b'AGATCGGAAGAGC', b'CTGTCTCTTATACACATCT')
Q30 = bytes(int(i >= 63) for i in range(256))


def add_options(p):
    p.add_argument('--diagnostic-pairs', type=int, default=DEFAULT_N, help='Uniform pairs per sample; 0 skips raw sampling.')
    p.add_argument('--diagnostic-seed', type=int, default=DEFAULT_SEED)


def write_rows(path, fields, data):
    with open(path, 'w', newline='', encoding='utf-8') as h:
        w = csv.writer(h, delimiter='\t', lineterminator='\n')
        w.writerow(fields)
        w.writerows(data)


def tsv_rows(path):
    with (gzip.open if str(path).endswith('.gz') else open)(path, 'rt', newline='') as h:
        yield from csv.DictReader(h, delimiter='\t')


def div(a, b):
    return round(a/b, 8) if b else 'NA'


def qc(record):
    seq = record[1].rstrip(b'\r\n').upper()
    counts = [seq.count(i) for i in b'ACGT']
    called = sum(counts)
    entropy = -sum((n/called)*log2(n/called) for n in counts if n) if called else 0
    return (1, len(seq), counts[1]+counts[2], seq.count(b'N'),
            record[3].rstrip(b'\r\n').translate(Q30).count(1), int(entropy < 1.2),
            int(any(k in seq for k in ADAPTERS)))


def sample_key(folder, n, seed):
    assignment = (folder/'assignments.tsv.gz').stat()
    return fingerprint([sha256(Path(__file__)), sha256(folder/'summary.json'),
                        assignment.st_size, assignment.st_mtime_ns, n, seed])


def cache_ok(folder):
    receipt = folder/'complete.json'
    if not receipt.exists():
        return False
    saved = json.loads(receipt.read_text())
    return all((folder/name).is_file() and (folder/name).stat().st_size == saved['bytes'][name]
               and sha256(folder/name) == saved['sha256'][name] for name in CACHE_FILES)


def scan(folder, s, dest, n, seed):
    total = int(s['pairs'])
    chosen = iter(sorted(random.Random(f"{seed}:{s['sample']}").sample(range(1, total+1), min(total, n))))
    target = next(chosen, None)
    taxonomy = {int(r['taxid']):r['rank'] for r in tsv_rows(folder/'taxa.tsv')}
    amounts = defaultdict(lambda:[0]*7)
    whole = new_digest()
    count = 0
    with ExitStack() as io:
        h = io.enter_context(gzip.open(folder/'assignments.tsv.gz', 'rb'))
        cols = h.readline().decode().rstrip().split('\t')
        required = 'ordinal kraken_taxid mate_review_taxid final_taxid evidence'.split()
        indices = [cols.index(k) for k in required]
        pairfile = io.enter_context(gzip.open(dest/'pairs.tsv.gz', 'wt', compresslevel=1))
        out = csv.writer(pairfile, delimiter='\t', lineterminator='\n')
        out.writerow(required+['final_level'])
        fqs = [io.enter_context(gzip.open(dest/f'R{i}.fastq.gz', 'wb', compresslevel=1)) for i in (1,2)]
        raw = fragments(*(a[0] for a in s['request']['raw']))
        for count, ((a,b), row) in enumerate(zip(raw,h,strict=True),1):
            update_digest(whole,a,b)
            if count % 5_000_000 == 0:
                print(f"QC {s['sample']}: {count:,}/{total:,}",flush=True)
            if count != target:
                continue
            fields = row.decode().rstrip('\r\n').split('\t')
            ordinal,k,m,t,reason = [fields[i] for i in indices]
            if int(ordinal) != count:
                raise ValueError(f"{s['sample']} assignment order mismatch at {count}")
            level = 'unclassified' if int(t)==0 else 'species' if taxonomy[int(t)]=='species' else 'higher'
            out.writerow([count,k,m,t,reason,level])
            strata = ['all', 'kraken_unclassified' if int(k)==0 else 'kraken_classified', 'final_'+level]
            if reason=='mate_vote_downgrade':
                strata.append(reason)
            for mate,record in enumerate((a,b),1):
                fqs[mate-1].write(f'@{count}/{mate}\n'.encode()+record[1].rstrip()+b'\n+\n'+record[3].rstrip()+b'\n')
                values=qc(record)
                for label in strata:
                    acc=amounts[label,mate]
                    for i,val in enumerate(values):
                        acc[i]+=val
            target=next(chosen,None)
    if count != total or target is not None or whole.hexdigest()!=s['input_digest']:
        raise ValueError(f"{s['sample']} original FASTQ count/content/order differs from completed split")
    result=[]
    for (label,mate),(reads,bases,gc,ns,high,low,adapter) in sorted(amounts.items()):
        result.append([s['sample'],label,mate,reads,bases,div(bases,reads),div(gc,bases),div(ns,bases),
                       div(high,bases),div(low,reads),div(adapter,reads)])
    write_rows(dest/'qc.tsv',QC_FIELDS,result)


def prepare(folder, work, n, seed):
    from rank_paper import read_sample
    with read_sample(folder):
        s=json.loads((folder/'summary.json').read_text())
        sid=s['sample']
        if len(sid.split('/'))!=2 or any(x in ('','.','..') for x in sid.split('/')):
            raise ValueError('Invalid sample name: '+sid)
        split=sha256(folder/'summary.json')
        rec=dict(sample=sid,split_sha256=split,input_pairs=s['pairs'],requested_pairs=n,seed=seed,
                 sampled_pairs=0,status='disabled',confidence=s['request'].get('settings',{}).get('confidence'),
                 database=s['request']['database'])
        if not n:
            return rec,None
        key=sample_key(folder,n,seed)
        dest=work/'cache'/'read_diagnostics'/sid/key
        with locked(dest.parent/(key+'.lock')):
            recover_directory(dest)
            if not cache_ok(dest):
                raw=s['request'].get('raw',[])
                if len(raw)!=2 or any(not Path(item[0]).is_file() for item in raw):
                    rec['status']='missing_raw'
                    dest=None
                else:
                    print(f"QC scan {sid}: {min(s['pairs'],n):,} / {s['pairs']:,} pairs",flush=True)
                    with staging(dest.parent,'.building-') as tmp:
                        scan(folder,s,tmp,n,seed)
                        atomic_json(tmp/'complete.json',{'bytes':{a:(tmp/a).stat().st_size for a in CACHE_FILES},
                                                        'sha256':{a:sha256(tmp/a) for a in CACHE_FILES}})
                        publish_directory(tmp,dest)
            if dest is not None:
                rec.update(status='complete',sampled_pairs=min(s['pairs'],n),cache_key=key)
        summary=work/'main'/'diagnostics'/sid
        with locked(summary.parent/('.'+summary.name+'.lock')):
            recover_directory(summary)
            if summary.exists() and (summary.is_symlink() or not (summary/'sampling.json').is_file()):
                raise ValueError('Unexpected diagnostic output: '+str(summary))
            with staging(summary.parent,'.qc-') as stage:
                atomic_json(stage/'sampling.json',rec)
                if dest is not None:
                    shutil.copyfile(dest/'qc.tsv',stage/'sampled_read_qc.tsv')
                publish_directory(stage,summary)
        return rec,dest


def jobs(cfg, folders, n, seed, jobdir):
    work=Path(cfg.get('index_base_work_dir',cfg['work_dir']))
    small=dict(cfg,work_dir=str(work/'main'/'diagnostics'),classify_cores=1,
               classify_queue=cfg.get('convert_queue',cfg['classify_queue']),classify_memory_gib=8,classify_hours=24)
    for folder in folders:
        folder=Path(folder)
        cmdfile=jobdir/(fingerprint(str(folder))[:16]+'.cmd')
        command=[sys.executable,'-B',str(Path(__file__).resolve()),'--worker',str(folder),str(work),str(n),str(seed)]
        cmd=write_cmd(small,cmdfile,'classify',command,'metag.diagnose')
        yield small,cmd


def main():
    if sys.argv[1:2]==['--worker']:
        folder,work,n,seed=sys.argv[2:]
        print(prepare(Path(folder),Path(work),int(n),int(seed))[0],flush=True)
        return
    from rank_paper import discover
    p=argparse.ArgumentParser(prog='./metag.sh diagnose')
    add_options(p)
    for opt in ('dat-list','root','config','result-dir','submit'):
        p.add_argument('--'+opt, choices=['local','auto','hpc'] if opt=='submit' else None)
    p.add_argument('--sample',action='append')
    p.add_argument('--plan-only',action='store_true')
    a=p.parse_args()
    if a.diagnostic_pairs < 0 or (a.result_dir and (a.sample or a.dat_list)):
        p.error('Use nonnegative --diagnostic-pairs and one selection mode.')
    import os
    os.environ['submit']=os.environ['SUBMIT']=resolve_mode(a.submit)
    cfg=load_config(a.config,a.root)
    folders=discover(cfg,vars(a))
    jobdir=new_run(Path(cfg['work_dir'])/'main/diagnostics/jobs')
    for resources,cmd in jobs(cfg,folders,a.diagnostic_pairs,a.diagnostic_seed,jobdir):
        print(cmd,flush=True)
        if not a.plan_only:
            submit_cmd(resources,cmd)


if __name__=='__main__':
    main()
