"""Create immutable source snapshots for scheduled workers and their shared helpers."""
import os
from pathlib import Path
import shutil
import tempfile

from common import CODE_ROOT, SHARED_RUNTIME, fingerprint, locked, sha256


ignore = shutil.ignore_patterns('__pycache__', '*.pyc', '.git', '.pytest_cache', '.venv')


def source_digest(metag, shared):
    files = {}
    for label, base in (('metag', metag), ('0f', shared)):
        if not base.is_dir():
            raise FileNotFoundError(base)
        for parent, dirs, names in os.walk(base, followlinks=True):
            skipped = ignore(parent, dirs + names)
            dirs[:] = [name for name in dirs if name not in skipped]
            for name in names:
                if name not in skipped:
                    path = Path(parent) / name
                    files[f'{label}/{path.relative_to(base)}'] = sha256(path)
    return fingerprint(files)


def verify_source(root):
    if source_digest(root / 'metag', root / '0f') != root.name:
        raise RuntimeError(f'Frozen source checksum mismatch: {root}')


def freeze_source(cfg):
    identity = source_digest(CODE_ROOT, SHARED_RUNTIME)
    root = Path(cfg['work_dir']) / 'releases' / identity
    root.parent.mkdir(parents=True, exist_ok=True)
    with locked(root.parent / 'freeze.lock'):
        if root.exists():
            verify_source(root)
        else:
            stage = Path(tempfile.mkdtemp(prefix='.source-', dir=root.parent))
            shutil.copytree(CODE_ROOT, stage / 'metag', ignore=ignore)
            shutil.copytree(SHARED_RUNTIME, stage / '0f', ignore=ignore)
            if source_digest(stage / 'metag', stage / '0f') != identity:
                raise RuntimeError('Source changed while freezing a worker release')
            for path in stage.rglob('*'):
                path.chmod(0o555 if path.is_dir() or os.access(path,os.X_OK) else 0o444)
            stage.chmod(0o555)
            stage.rename(root)
    return root / 'metag'
