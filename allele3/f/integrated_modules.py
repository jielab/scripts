"""Cohort analyses and hypothesis tests used by the public workflow planner."""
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
        from output_layout import data_path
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
    from hypotheses_workflow import run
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


if __name__=='__main__':
    main()
