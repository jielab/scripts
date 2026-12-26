"""Local data caching and independent CUDA compilation runtime controls."""
from pathlib import Path
import hashlib
import json
import os
import shutil
import tempfile
import time


def local_execution():
    return (os.getenv('FLUX_LOCAL_RUNTIME') == '1'
            and os.getenv('FLUX_MACHINE') != 'hpc'
            and not any(os.getenv(k) for k in ('LSB_JOBID', 'SLURM_JOB_ID', 'PBS_JOBID')))


def enabled():
    return local_execution() and os.getenv('FLUX_LOCAL_OPTIMIZE', '1') != '0'


def compile_enabled():
    """Compile CUDA algebra on local and scheduled workers; caching stays local."""
    default = os.getenv('FLUX_LOCAL_COMPILE', '1') if local_execution() else '1'
    return os.getenv('FLUX_COMPILE', default) != '0'


def database(source):
    """Cache an immutable published SQLite DB on WSL's Linux filesystem.

    The public output and metadata remain in the original analysis directory.
    Only published, journal-free files are cached, keyed by path/size/mtime.
    """
    source = Path(source).resolve()
    if not enabled() or not str(source).startswith('/mnt/'):
        return str(source)
    if any(Path(str(source)+s).exists() for s in ('-wal', '-journal')):
        raise ValueError('Local SQLite cache requires a published, journal-free cohort')
    stat = source.stat()
    identity = [str(source), stat.st_size, stat.st_mtime_ns]
    key = hashlib.sha256(json.dumps(identity).encode()).hexdigest()
    root = Path(os.getenv('FLUX_LOCAL_CACHE', str(Path.home()/'.cache/flux/cohorts')))
    # A Windows mount would defeat this optimization; keep the original path.
    if str(root.resolve()).startswith('/mnt/'):
        return str(source)
    root.mkdir(parents=True, exist_ok=True)
    target = root/(key+'.sqlite')
    import fcntl
    with (root/(key+'.lock')).open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if target.exists() and target.stat().st_size == stat.st_size:
            return str(target)
        if shutil.disk_usage(root).free < stat.st_size + 2**30:
            print('[flux] Local cache has insufficient space; using original cohort', flush=True)
            return str(source)
        print(f'[flux] Staging {stat.st_size/2**30:.2f} GiB cohort to Linux local cache', flush=True)
        tick = time.monotonic()
        fd, temporary = tempfile.mkstemp(prefix=key+'.', dir=root)
        try:
            with os.fdopen(fd, 'wb') as out, source.open('rb') as inp:
                shutil.copyfileobj(inp, out, length=8*1024**2)
                out.flush(); os.fsync(out.fileno())
            after = source.stat()
            if (after.st_size, after.st_mtime_ns) != (stat.st_size, stat.st_mtime_ns):
                raise RuntimeError('Cohort changed during local staging')
            os.replace(temporary, target)
        finally:
            Path(temporary).unlink(missing_ok=True)
        print(f'[flux] Local cohort cache ready in {time.monotonic()-tick:.1f}s', flush=True)
    return str(target)


def validate_restart(cfg, previous):
    # Runtime optimization is intentionally external to the scientific config.
    # Exact equality avoids accidental reuse with changed endpoints or budgets.
    if cfg != previous:
        raise ValueError('Local run configuration differs from jobs/analysis.yml; use the original settings or a new output directory')


def resume_training(cfg):
    folder = Path(cfg['paths']['out'])/'main/models'
    return local_execution() and (folder/'flux.last.pt').is_file() and not (folder/'training.complete.json').is_file()
