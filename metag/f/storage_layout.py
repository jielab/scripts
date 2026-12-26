"""Permanent library data and separate execution state."""

# Storage layout
# Storage layout
from pathlib import Path


def separated(cfg):
    if cfg.get("storage_layout") != "separated":
        raise ValueError("Only the current separated storage layout is supported")
    return True


def library_root(cfg):
    return Path(cfg.get("parallel_reference_dir") or
                Path(cfg["library_dir"]))


def library_jobs(cfg):
    return Path(cfg["work_dir"]) / "jobs" / "library"


def category_jobs(cfg, category):
    return library_jobs(cfg) / category


def category_logs(cfg, category):
    return Path(cfg["work_dir"]) / "logs" / "library" / category


def publish_comparison(cfg, source):
    """Expose completed comparison tables outside private scheduler plans."""
    import json
    from common import atomic_json, locked
    from workflow_layout import publish_result
    source = Path(source)
    if json.loads((source / "report.json").read_text()).get("status") != "complete":
        raise ValueError("Cannot publish an incomplete comparison")
    target = Path(cfg["work_dir"]) / "compare"
    qc = target / "qc"
    qc.mkdir(parents=True, exist_ok=True)
    with locked(qc / "publish.lock"):
        receipt = qc / "published.json"
        previous = json.loads(receipt.read_text()).get("files", []) if receipt.is_file() else []
        names = [name for name in ("benchmark.tsv", "agreement.tsv", "truth.tsv", "report.json")
                 if (source / name).is_file()]
        for name in names:
            publish_result(source / name, target / name)
        if "truth.tsv" in previous and "truth.tsv" not in names:
            (target / "truth.tsv").unlink(missing_ok=True)
        atomic_json(receipt, {"source": str(source), "files": names})
    return target


def metadata_dir(folder):
    """Canonical metadata location in the current flat sample layout."""
    return Path(folder) / "qc"


def new_run(parent):
    """Reserve run, run2, ... using mkdir, never hashes or timestamps."""
    parent = Path(parent)
    parent.mkdir(parents=True, exist_ok=True)
    number = 1
    while True:
        candidate = parent / ("run" if number == 1 else f"run{number}")
        try:
            candidate.mkdir()
            return candidate
        except FileExistsError:
            number += 1


def plan_directory(parent, identity):
    from common import atomic_json, locked
    import json
    parent = Path(parent)
    with locked(parent / "plan.lock"):
        for folder in sorted(parent.glob("run*")):
            record = folder / "identity.json"
            if record.is_file() and json.loads(record.read_text()).get("identity") == identity:
                return folder
        folder = new_run(parent)
        atomic_json(folder / "identity.json", {"identity": identity})
        return folder


# Paths used by independent QC readers; production layout stays unchanged.
__all__ = ["configured_split_root"]


def configured_split_root(cfg):
    """Result root from a user config; a frozen split manifest already stores it."""
    root = Path(cfg["output_dir"])
    return root if separated(cfg) else root / "kraken"


# One shallow, disjoint FASTQ layout shared by producers and consumers.
def fastq_name(stem, mate=None):
    stem = str(stem)
    path = Path(stem)
    if path.is_absolute() or ".." in path.parts or not stem:
        raise ValueError("FASTQ bin stem must be a safe relative path")
    return f"{stem}.R{mate}.fastq.gz" if mate is not None else f"{stem}.SE.fastq.gz"


def fastq_paths(root, stem, paired=True):
    return [Path(root) / fastq_name(stem, mate) for mate in ((1, 2) if paired else (None,))]


# Publish completed directories on the same filesystem without symlinks.
from contextlib import contextmanager
import ctypes
import errno
import os
import shutil
import tempfile


def remove_entry(path):
    if path.is_symlink() or path.is_file():
        path.unlink()
    elif path.exists():
        shutil.rmtree(path)


def recover_directory(dest):
    """Restore an interrupted rotation on filesystems without directory exchange."""
    journal = dest.with_name('.' + dest.name + '.metag-rotation')
    if not journal.exists():
        return
    marker = journal / 'destination'
    if not marker.is_file() or marker.read_text() != dest.name:
        raise RuntimeError('Unrecognized rotation directory: ' + str(journal))
    backup = journal / 'previous'
    if backup.exists() or backup.is_symlink():
        if not (dest.exists() or dest.is_symlink()):
            backup.rename(dest)
        else:
            remove_entry(backup)
    marker.unlink()
    journal.rmdir()


def publish_directory(stage, dest):
    # Caller holds the destination lock. Both paths live on the destination FS.
    recover_directory(dest)
    if not (dest.exists() or dest.is_symlink()):
        stage.rename(dest)
        return
    exchange = getattr(ctypes.CDLL(None, use_errno=True), 'renameat2', None)
    if exchange is not None:
        if exchange(-100, os.fsencode(stage), -100, os.fsencode(dest), 2) == 0:
            return  # The caller's staging cleanup removes the old entry.
        code = ctypes.get_errno()
        if code not in (errno.ENOSYS, errno.EINVAL, errno.EOPNOTSUPP, errno.EXDEV):
            raise OSError(code, os.strerror(code), str(dest))
    journal = dest.with_name('.' + dest.name + '.metag-rotation')
    journal.mkdir()
    (journal / 'destination').write_text(dest.name)
    try:
        dest.rename(journal / 'previous')
        stage.rename(dest)
    finally:
        recover_directory(dest)



@contextmanager
def staging(parent, prefix):
    parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(dir=parent, prefix=prefix))
    try:
        yield stage
    finally:
        remove_entry(stage)


# Sample-level wall times and low-frequency LSF progress for the ranked finish step.
# Bound resident-index batches by both sample count and compressed input size.
from collections import defaultdict


def automatic_batches(samples, cfg):
    maximum = max(1, int(cfg.get('rank_auto_batch_samples', 10)))
    byte_limit = max(1, int(float(cfg.get('rank_auto_batch_gib', 100)) * (1 << 30)))
    grouped = defaultdict(list)
    for sample in samples:
        grouped[sample['dataset']].append(sample)
    plans = []
    for dataset, members in sorted(grouped.items()):
        batch, size, index = [], 0, 1
        for sample in sorted(members, key=lambda x: x['sample_id']):
            total = sum(Path(sample[key]).stat().st_size for key in ('r1', 'r2') if sample.get(key))
            if batch and (len(batch) >= maximum or size + total > byte_limit):
                plans.append((dataset, index, batch))
                batch, size, index = [], 0, index + 1
            batch.append(sample)
            size += total
        if batch:
            plans.append((dataset, index, batch))
    # Interleave datasets so a large dataset does not monopolize all three lanes.
    return sorted(plans, key=lambda item: (item[1], item[0]))


# Rank progress
from datetime import datetime, timezone
import threading
from time import monotonic


def mapper_counters(pid):
    """Cumulative child CPU and storage reads sampled every five minutes on Linux."""
    if pid is None:
        return ''
    folder = Path('/proc') / str(pid)
    fields = []
    try:
        stat = (folder/'stat').read_text().rsplit(') ', 1)[1].split()
        cpu = (int(stat[11]) + int(stat[12])) / os.sysconf('SC_CLK_TCK')
        fields.extend((f'pid={pid}', f'cpu_s={cpu:.1f}', f'major_faults={stat[9]}'))
        resident = int(stat[21]) * os.sysconf('SC_PAGE_SIZE')
        fields.append(f'rss_gib={resident / 2**30:.2f}')
        io = dict(row.split(': ', 1) for row in (folder/'io').read_text().splitlines())
        fields.append(f'read_bytes={int(io["read_bytes"])}')
    except (OSError, ValueError, IndexError, KeyError):
        pass
    return ' '.join(fields)


class SampleProgress:
    def __init__(self, sample, interval=300):
        self.sample = sample
        self.interval = interval
        self.phase = None
        self.timing = {}
        self.pairs = 0
        self.lock = threading.Lock()
        self.stop = threading.Event()
        self.thread = threading.Thread(target=self._heartbeat, daemon=True)

    def __enter__(self):
        self.thread.start()
        return self

    def _write(self, event, now, details=''):
        stamp = datetime.now(timezone.utc).isoformat(timespec='seconds')
        print(f'RANKED {stamp} sample={self.sample} phase={self.phase} {event} '
              f'elapsed_s={now - self.start:.1f} pairs={self.pairs} {details}'.rstrip(),
              flush=True)

    def _finish(self, now, event):
        if self.phase is not None:
            self.timing[self.phase] = round(now - self.start, 3)
            self._write(event, now)

    def stage(self, phase, **details):
        with self.lock:
            now = monotonic()
            self._finish(now, 'done')
            self.phase, self.start, self.pairs = phase, now, 0
            self.mapper_pid = details.get('pid')
            self._write('start', now, ' '.join(f'{k}={v}' for k, v in details.items()))

    def counted(self, pairs):
        with self.lock:
            self.pairs = pairs

    def _heartbeat(self):
        while not self.stop.wait(self.interval):
            with self.lock:
                if self.phase is not None:
                    self._write('running', monotonic(), mapper_counters(self.mapper_pid))

    def __exit__(self, exc_type, exc, traceback):
        self.stop.set()
        self.thread.join()
        with self.lock:
            self._finish(monotonic(), 'failed' if exc_type else 'done')
