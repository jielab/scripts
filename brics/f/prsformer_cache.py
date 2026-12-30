#!/usr/bin/env python3
"""Release evaluated dosage caches while preserving verifiable report inputs."""
from __future__ import annotations

# Validated stage receipts for local BRICS runs; reports never invalidate a fit.
from file_lock import flock as shared_flock
from contextlib import contextmanager
from pathlib import Path
import fcntl
import hashlib
import json
import os
import uuid
import shutil
import joblib


def file_record(path):
    from core2 import file_record as record
    return record(path)


def atomic_json(path, value):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + '.tmp.' + uuid.uuid4().hex)
    try:
        tmp.write_text(json.dumps(value, sort_keys=True, indent=2))
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


@contextmanager
def run_lock(root):
    root = Path(root); root.mkdir(parents=True, exist_ok=True)
    with (root / '.resume.lock').open('a+') as stream:
        shared_flock(stream, fcntl.LOCK_EX)
        yield


class Checkpoints:
    def __init__(self, root, contract):
        self.root = Path(root)
        self.path = self.root / 'RESUME.json'
        self.data = json.loads(self.path.read_text()) if self.path.is_file() else dict(contract=contract, stages={})
        if self.data['contract'] != contract:
            raise ValueError('Run inputs/configuration differ; use --new-run or a new --run-id: ' + str(root))
        self.root.mkdir(parents=True, exist_ok=True)
        atomic_json(self.path, self.data)

    def valid(self, name):
        files = self.data['stages'].get(name, {})
        return bool(files) and all((self.root / p).is_file() and file_record(self.root / p) == digest
                                   for p, digest in files.items())

    def mark(self, name, files):
        files = list(files)
        if not files:
            raise ValueError('Cannot mark an empty stage: ' + name)
        self.data['stages'][name] = {str(Path(p).relative_to(self.root)): file_record(p) for p in files}
        atomic_json(self.path, self.data)

    def adopt(self, name, path):
        target = self.root / '_LOCAL_ONLY' / ('resume_' + name + '.joblib')
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, target)
        self.mark(name, [target])

    def object(self, name, compute):
        path = self.root / '_LOCAL_ONLY' / ('resume_' + name + '.joblib')
        if self.valid(name):
            saved = next(iter(self.data['stages'][name]))
            print('[BRICS] SKIP ' + name + ': verified checkpoint', flush=True)
            return joblib.load(self.root / saved)
        # A recorded but corrupt scientific checkpoint must not silently retrain.
        if name in self.data['stages']:
            raise ValueError('Checkpoint missing or changed: ' + name + '; restore it or use --new-run')
        value = compute()
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_name(path.name + '.tmp.' + uuid.uuid4().hex)
        try:
            joblib.dump(value, tmp, compress=3)
            os.replace(tmp, path)
        finally:
            tmp.unlink(missing_ok=True)
        self.mark(name, [path])
        return value

    def report(self, name, directory, write):
        if self.valid(name):
            print('[BRICS] SKIP ' + name + ': verified outputs', flush=True)
            return
        write()
        self.mark(name, [p for p in Path(directory).rglob('*') if p.is_file()])


def validate_manifests(root):
    root = Path(root)
    manifests = list(root.rglob('table_manifest.json'))
    if not manifests:
        return False
    for path in manifests:
        for item in json.loads(path.read_text()):
            target = path.parent / item['path']
            if not target.is_file() or file_record(target) != item['file_record']:
                return False
    return True


# Prsformer cache
import argparse
import contextlib


def restore_released(cache, work):
    """Install an exact rebuilt matrix while keeping frozen metadata bytes."""
    import pandas as pd
    cache, work = Path(cache), Path(work)
    marker = cache / 'genotypes.released.json'
    released = json.loads(marker.read_text()) if marker.is_file() else {}
    if released.get('schema') != 'brics.dosage_release.1':
        return False
    if released['prepare_file_record'] != file_record(cache / 'prepare.json'):
        raise ValueError('Released preparation metadata changed')
    for name in ('data.tsv.gz', 'variants.tsv.gz'):
        pd.testing.assert_frame_equal(pd.read_csv(work / name, sep='\t', dtype=str),
                                      pd.read_csv(cache / name, sep='\t', dtype=str))
    if file_record(work / 'genotypes.npy') != released['genotype_file_record']:
        raise ValueError('Rebuilt dosage differs from released original; use a new cache')
    stamp = released['genotype_mtime_ns']
    os.utime(work / 'genotypes.npy', ns=(stamp, stamp))
    os.replace(work / 'genotypes.npy', cache / 'genotypes.npy')
    return True


def validate_release(cache, evaluation):
    receipt = json.loads((Path(cache) / 'genotypes.released.json').read_text())
    evaluation = Path(evaluation).resolve()
    if (receipt.get('schema') != 'brics.dosage_release.1'
            or receipt.get('prepare_file_record') != file_record(Path(cache) / 'prepare.json')
            or receipt.get('evaluations', {}).get(str(evaluation)) != file_record(evaluation)):
        raise ValueError('Released genotype receipt does not match this evaluation/cache')


@contextlib.contextmanager
def cache_lock(cache):
    with (Path(cache).resolve() / '.pipeline.lock').open('a+') as handle:
        shared_flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        yield


def release(run, cache):
    """Caller holds cache and output locks; validate everything before unlinking."""
    from prsformer import validate_evaluation
    run, cache = Path(run).resolve(), Path(cache).resolve()
    validate_evaluation(run, cache)
    target = cache / 'genotypes.npy'
    if not target.exists():
        return 0
    if target.is_symlink():
        raise ValueError('Refusing to release a symlinked genotype cache')
    # ABM also consumes this shared matrix, outside the PRSformer lock.
    # Retain it whenever another process has an open/mapped reference.
    for proc in Path('/proc').iterdir():
        if not proc.name.isdigit() or int(proc.name) == os.getpid():
            continue
        try:
            if proc.stat().st_uid != os.getuid():
                continue
            if (proc/'stat').read_text().rsplit(')', 1)[1].split()[0] == 'Z':
                continue
            if (proc/'comm').read_text().strip() == '(sd-pam)':
                continue
            busy = str(target) in (proc/'maps').read_text()
            for fd in (proc/'fd').iterdir():
                try:
                    busy = busy or os.readlink(fd) == str(target)
                except FileNotFoundError:
                    pass
            if busy:
                print(f'CLEANUP: genotype cache still used by PID {proc.name}; retained', flush=True)
                return 0
        except (FileNotFoundError, ProcessLookupError):
            continue
        except PermissionError:
            print(f'CLEANUP: cannot inspect PID {proc.name}; genotype cache retained', flush=True)
            return 0
    size = target.stat().st_size
    atomic_json(cache / 'genotypes.released.json', {
        'evaluation': str(run / 'evaluation.json'),
        'evaluation_file_record': file_record(run / 'evaluation.json'),
        'prepare_file_record': file_record(cache / 'prepare.json'),
        'released_bytes': size,
    })
    target.unlink()
    print(f'CLEANUP: released {size / 2**30:.2f} GiB: {target}', flush=True)
    return size


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run-dir', required=True)
    parser.add_argument('--cache-dir', required=True)
    parser.add_argument('--cache-lock-held', action='store_true', help='Internal shell wrapper only')
    args = parser.parse_args()
    from prsformer import output_lock
    with contextlib.ExitStack() as stack:
        if not args.cache_lock_held:
            stack.enter_context(cache_lock(args.cache_dir))
        stack.enter_context(output_lock(args.run_dir))
        release(args.run_dir, args.cache_dir)


if __name__ == '__main__':
    main()
