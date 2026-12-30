"""Simple complete-output reuse for optional analysis commands, without hashes."""
from __future__ import annotations

# Result output
# Small helpers for read-assignments.tsv[.gz] stored directly or in species.tar.
from contextlib import contextmanager
import gzip
import io
from pathlib import Path
import tarfile


@contextmanager
def open_assignment_text(path):
    path = Path(path)
    if path.is_file() and path.suffix == ".tar":
        with tarfile.open(path, "r") as tar:
            matches = [m for m in tar.getmembers()
                       if m.isfile() and Path(m.name).name == "read-assignments.tsv.gz"]
            if len(matches) != 1:
                raise RuntimeError(f"Expected exactly one read-assignments.tsv.gz in {path}; found {len(matches)}")
            raw = tar.extractfile(matches[0])
            if raw is None:
                raise RuntimeError(f"Cannot read {matches[0].name} from {path}")
            with gzip.GzipFile(fileobj=raw, mode="rb") as gz:
                with io.TextIOWrapper(gz, encoding="utf-8", newline="") as text:
                    yield text
        return
    if not path.is_file():
        raise RuntimeError(f"Assignment source not found: {path}")
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        yield handle


def find_assignment_source(output_dir):
    output_dir = Path(output_dir)
    path = output_dir / "qc" / "read-assignments.tsv.gz"
    if path.is_file():
        return path
    raise RuntimeError(f"No qc/read-assignments.tsv.gz below {output_dir}")


# Result output
from contextlib import ExitStack
from functools import wraps
import json
import shutil

from common import atomic_json, locked

_ACTIVE = []
_OWNER = ".metag-result.json"


def replace_bool(value):
    if value not in ("TRUE", "FALSE"):
        raise ValueError("--replace must be TRUE or FALSE")
    return value == "TRUE"


def managed_outputs(function):
    """Hold result-directory locks until the CLI finishes, including exceptions."""
    @wraps(function)
    def wrapper(*args, **kwargs):
        with ExitStack() as stack:
            _ACTIVE.append(stack)
            try:
                return function(*args, **kwargs)
            finally:
                _ACTIVE.pop()
    return wrapper


def prepare(path, *, replace=True, cfg=None, protected=()):
    """Return True to compute, False to reuse a complete current-format result."""
    path = Path(path).expanduser().absolute()
    if path.is_symlink() or path.resolve() != path:
        raise ValueError(f"Refusing a symlink/alias result directory: {path}")
    if not _ACTIVE:
        raise RuntimeError("Analysis output must be managed by managed_outputs")
    cfg = cfg or {}
    for key in ("reads_raw", "reference_raw", "metadata_dir", "library_dir", "output_dir", "tools_dir"):
        if cfg.get(key):
            source = Path(cfg[key]).resolve()
            if path == source or path in source.parents or source in path.parents:
                raise ValueError(f"Analysis output overlaps protected {key}: {path}")
    for source in protected:
        if source:
            source = Path(source).expanduser().resolve()
            if path == source or path in source.parents:
                raise ValueError(f"Analysis output contains its own input: {source}")
    if path == Path(path.anchor):
        raise ValueError("Result directory cannot be a filesystem root")
    path.parent.mkdir(parents=True, exist_ok=True)
    _ACTIVE[-1].enter_context(locked(path.parent / ("." + path.name + ".lock")))
    marker = path / "complete.json"
    if not replace and marker.is_file():
        try:
            saved = json.loads(marker.read_text())
            records = saved.get("files", {})
            complete = saved.get("status") == "complete" and bool(records)
            for name, size in records.items():
                rel = Path(name)
                file = path / rel
                if rel.is_absolute() or ".." in rel.parts or file.is_symlink() or not file.is_file() or file.stat().st_size != size:
                    complete = False
                    break
            if complete:
                print(f"REUSE complete analysis: {path}", flush=True)
                return False
        except (OSError, ValueError, TypeError):
            pass
    if path.exists():
        if not path.is_dir():
            raise ValueError(f"Expected an analysis directory: {path}")
        if any(path.iterdir()):
            owner = path / _OWNER
            try:
                owned = json.loads(owner.read_text()).get("format") == "metag-analysis-v1"
            except (OSError, ValueError):
                owned = False
            if not owned:
                raise ValueError(f"Nonempty output is not a current METAG analysis directory; choose a dedicated empty --out: {path}")
            shutil.rmtree(path)
    path.mkdir(parents=True, exist_ok=True)
    atomic_json(path / _OWNER, {"format": "metag-analysis-v1"})
    return True


def finish(path):
    """Commit only after all required work succeeded; store sizes, not checksums."""
    path = Path(path)
    marker = path / "complete.json"
    saved = json.loads(marker.read_text()) if marker.is_file() else {}
    records = {}
    for file in path.rglob("*"):
        if file.is_symlink():
            raise RuntimeError(f"Symlink in analysis output: {file}")
        if file.is_file() and file.name not in (_OWNER, "complete.json"):
            records[file.relative_to(path).as_posix()] = file.stat().st_size
    if not records:
        raise RuntimeError("Analysis did not produce any files")
    saved.update(status="complete", files=records)
    atomic_json(marker, saved)


# Bounded parallel gzip output without one process or directory per taxon.
from collections import OrderedDict, deque
from concurrent.futures import ThreadPoolExecutor
import subprocess
import tempfile


class PigzStream:
    """One persistent pigz process for a large stream; errors are never ignored."""
    def __init__(self, path, level, threads):
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.output = self.path.open("wb", buffering=1 << 20)
        self.errors = tempfile.TemporaryFile()
        self.process = subprocess.Popen(
            [shutil.which("pigz"), "-n", f"-{level}", "-p", str(threads), "-c"],
            stdin=subprocess.PIPE, stdout=self.output, stderr=self.errors, bufsize=1 << 20)
        self.closed = False

    def write(self, data):
        return self.process.stdin.write(data)

    def close(self):
        if self.closed:
            return
        self.closed = True
        try:
            self.process.stdin.close()
            code = self.process.wait()
            if code:
                self.errors.seek(0)
                detail = self.errors.read(4096).decode("utf-8", "replace")
                raise RuntimeError(f"pigz exited {code} for {self.path}: {detail}")
        finally:
            if self.process.poll() is None:
                self.process.terminate()
                self.process.wait()
            self.errors.close()
            self.output.close()


@contextmanager
def gzip_text(path, *, compresslevel=3, threads=2):
    """Compress one text stream with pigz when installed, otherwise stdlib gzip."""
    if threads > 0 and shutil.which("pigz"):
        stream = PigzStream(path, compresslevel, threads)
        text = io.TextIOWrapper(stream.process.stdin, encoding="utf-8", newline="")
        try:
            yield text
        finally:
            try:
                text.flush()
                text.detach()
            finally:
                stream.close()
    elif threads > 1:
        # zlib releases the GIL; bounded chunks also parallelize without pigz.
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b'')
        writers = BufferedWriters(path.parent, threads=threads, compresslevel=compresslevel)

        class Sink(io.RawIOBase):
            def writable(self):
                return True

            def write(self, data):
                writers.write(path.name, (data,))
                return len(data)

        text = io.TextIOWrapper(io.BufferedWriter(Sink(), 1 << 20), encoding='utf-8', newline='')
        try:
            yield text
        finally:
            try:
                text.close()
            finally:
                writers.close()
        # Empty text must still produce a valid gzip stream.
        if path.stat().st_size == 0:
            path.write_bytes(gzip.compress(b'', compresslevel=compresslevel, mtime=0))
    else:
        with gzip.open(path, "wt", compresslevel=compresslevel, encoding="utf-8", newline="") as text:
            yield text


class BufferedWriters:
    """Multiplex records into bounded buffers and parallel gzip members.

    Each submitted chunk is compressed in C (zlib releases the Python GIL).
    Results are drained in submission order, retaining order within every bin.
    At most ``2 * threads`` chunks and ``buffer_bytes`` pending bytes are kept.
    A few known-large bins may use persistent pigz processes; tiny bins never
    spawn a compressor process. Files are valid concatenated-member gzip.
    """
    def __init__(self, root, *, max_open=32, buffer_bytes=64 << 20,
                 file_buffer_bytes=1 << 20, compresslevel=3, threads=4,
                 hot_keys=(), pigz_threads=2):
        if min(max_open, buffer_bytes, file_buffer_bytes, threads) < 1:
            raise ValueError("Writer limits and threads must be positive")
        if isinstance(compresslevel, bool) or not 1 <= compresslevel <= 9:
            raise ValueError("split_gzip_level must be an integer in 1..9")
        self.root = Path(root)
        self.max_open = int(max_open)
        self.buffer_bytes = int(buffer_bytes)
        self.file_buffer_bytes = min(int(file_buffer_bytes), self.buffer_bytes)
        self.compresslevel = int(compresslevel)
        self.buffers, self.handles = OrderedDict(), OrderedDict()
        self.pending_bytes = 0
        self.paths = set()
        self.executor = ThreadPoolExecutor(max_workers=int(threads), thread_name_prefix="metag-gzip")
        self.inflight = deque()
        self.max_pending = max(1, 2 * int(threads))
        self.hot_keys = set(hot_keys) if shutil.which("pigz") else set()
        self.pigz_threads = max(1, int(pigz_threads))
        self.hot = {}
        self.chunks = 0
        self.closed = False

    def _handle(self, key):
        if key in self.handles:
            handle = self.handles.pop(key)
            self.handles[key] = handle
            return handle
        while len(self.handles) >= self.max_open:
            _, handle = self.handles.popitem(last=False)
            handle.close()
        path = self.root / key
        path.parent.mkdir(parents=True, exist_ok=True)
        handle = path.open("ab", buffering=256 << 10)
        self.handles[key] = handle
        return handle

    def _drain(self):
        key, future = self.inflight.popleft()
        self._handle(key).write(future.result())

    def _flush(self, key):
        pending = self.buffers.pop(key)
        self.pending_bytes -= len(pending)
        if key in self.hot_keys:
            if key not in self.hot:
                self.hot[key] = PigzStream(self.root / key, self.compresslevel, self.pigz_threads)
            self.hot[key].write(pending)
        else:
            self.inflight.append((key, self.executor.submit(
                gzip.compress, bytes(pending), compresslevel=self.compresslevel, mtime=0)))
            if len(self.inflight) >= self.max_pending:
                self._drain()
        self.chunks += 1

    def write(self, key, record):
        if key not in self.paths:
            relative = Path(key)
            if relative.is_absolute() or ".." in relative.parts:
                raise ValueError("Bin path must stay within the output directory")
        if self.closed:
            raise ValueError("Writer is closed")
        self.paths.add(key)
        pending = self.buffers.pop(key, bytearray())
        size = sum(map(len, record))
        for line in record:
            pending.extend(line)
        self.pending_bytes += size
        self.buffers[key] = pending
        if len(pending) >= self.file_buffer_bytes:
            self._flush(key)
        while self.pending_bytes > self.buffer_bytes:
            self._flush(next(iter(self.buffers)))

    def close(self, *, flush=True):
        if self.closed:
            return
        self.closed = True
        try:
            if flush:
                while self.buffers:
                    self._flush(next(iter(self.buffers)))
                while self.inflight:
                    self._drain()
            else:
                for _, future in self.inflight:
                    future.cancel()
                self.buffers.clear()
                self.pending_bytes = 0
        finally:
            self.executor.shutdown(wait=True, cancel_futures=not flush)
            errors = []
            for handle in [*self.hot.values(), *self.handles.values()]:
                try:
                    handle.close()
                except BaseException as exc:
                    errors.append(exc)
            self.hot.clear()
            self.handles.clear()
            if errors:
                raise errors[0]
