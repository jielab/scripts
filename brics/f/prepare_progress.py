"""Crash-safe dosage progress. The caller must hold the cache preparation lock."""

# Sequential dosage tiles and bounded row assembly for shared filesystems.
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json
import errno
import os
import shutil
import time
import numpy as np
from core2 import atomic_json

SCHEMA = "brics-dosage-staged-2"
IO_BYTES = 64 * 1024 ** 2
ASSEMBLY_BYTES = 1024 ** 3


def _sync_dir(path):
    fd = os.open(path, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def _stamp(path):
    s = path.stat()
    return [s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns]


def _publish(source, target, identity):
    """Retry transient shared-filesystem rename failures without rewriting data."""
    for attempt in range(5):
        try:
            os.replace(source, target)
            return
        except OSError as error:
            if error.errno not in (errno.ENOENT, errno.ESTALE):
                raise
            # A server may have completed the rename despite a failed reply.
            try:
                if _stamp(target) == identity:
                    return
            except FileNotFoundError:
                pass
            if attempt == 4:
                raise
            time.sleep(0.25 * 2 ** attempt)
            try:
                current = _stamp(source)
            except FileNotFoundError:
                continue
            if current != identity:
                raise ValueError("Dosage publication source changed") from error


def _write(handle, array):
    view = memoryview(array).cast("B")
    for start in range(0, len(view), IO_BYTES):
        pending = view[start:start + IO_BYTES]
        while pending:
            count = handle.write(pending)
            if not count:
                raise OSError("Zero-length dosage write")
            pending = pending[count:]


def _header(handle, shape):
    np.lib.format.write_array_header_2_0(handle, dict(descr="<f2", fortran_order=False, shape=shape))
    return handle.tell()


def write_staged_matrix(cache, signature, shape, blocks, release_pages=None, *, commit_columns=None):
    cache = Path(cache)
    cache.mkdir(parents=True, exist_ok=True)
    shape = tuple(map(int, shape))
    if len(shape) != 2 or min(shape) < 1:
        raise ValueError("Dosage matrix must have two positive dimensions")
    rows, columns = shape
    capacity = min(columns, 8192 if commit_columns is None else int(commit_columns))
    if capacity < 1:
        raise ValueError("commit_columns must be positive")
    target = cache / "genotypes.npy"
    partial = cache / "genotypes.inprogress.npy"
    checkpoint = cache / "dosage-progress.json"
    tiles = cache / "dosage-tiles"
    identity = dict(schema=SCHEMA, signature=signature, shape=list(shape), dtype="float16")
    if checkpoint.exists():
        state = json.loads(checkpoint.read_text())
        if any(state.get(k) != v for k, v in identity.items()):
            raise ValueError("Dosage progress belongs to different inputs/layout; use a new cache")
    else:
        if partial.exists() or target.exists() or tiles.exists():
            raise ValueError("Unrecorded dosage files exist; use a new cache")
        state = dict(identity, columns_completed=0, rows_completed=0, tiles=[])
        atomic_json(state, checkpoint)
    start = state["columns_completed"]
    assembled = state["rows_completed"]
    if type(start) is not int or not 0 <= start <= columns or type(assembled) is not int or not 0 <= assembled <= rows:
        raise ValueError("Invalid dosage checkpoint offsets")
    if target.exists():
        if start != columns or assembled != rows or target.is_symlink() or _stamp(target) != state.get("matrix_identity"):
            raise ValueError("Published dosage matrix is incompatible with checkpoint")
        if tiles.exists():
            shutil.rmtree(tiles)
        return target
    tiles.mkdir(exist_ok=True)
    offset = 0
    for tile in state["tiles"]:
        path = tiles / tile["name"]
        if tile["name"] != f"{offset:012d}.npy" or tile["column"] != offset or not 0 < tile["width"] <= columns - offset:
            raise ValueError("Invalid dosage tile sequence")
        if path.is_symlink() or not path.is_file() or _stamp(path) != tile["identity"]:
            raise ValueError("Committed dosage tile changed")
        offset += tile["width"]
    if offset != start:
        raise ValueError("Dosage tile sequence does not match checkpoint")
    print(f"PRSformer I/O: sequential tiles; resume columns={start:,}/{columns:,}, rows={assembled:,}/{rows:,}", flush=True)
    if start < columns:
        buffer = np.empty((rows, capacity), dtype="<f2")
        filled = 0
        seen = start
        def commit(width):
            nonlocal start
            tick = time.monotonic()
            name = f"{start:012d}.npy"
            path = tiles / name
            tmp = tiles / (name + ".tmp")
            # A shorter final tile is copied in bounded row slabs, not doubled in RAM.
            with tmp.open("wb", buffering=0) as handle:
                data_offset = _header(handle, (rows, width))
                slab_rows = max(1, IO_BYTES // (2 * width))
                for r in range(0, rows, slab_rows):
                    _write(handle, np.ascontiguousarray(buffer[r:r + slab_rows, :width]))
                os.fsync(handle.fileno())
                stat = os.fstat(handle.fileno())
                identity = [stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns]
            _publish(tmp, path, identity)
            _sync_dir(tiles)
            state["tiles"].append(dict(name=name, column=start, width=width, offset=data_offset, identity=_stamp(path)))
            start += width
            state["columns_completed"] = start
            atomic_json(state, checkpoint)
            print(f"PRSformer dosage export: {start:,}/{columns:,} SNPs committed; sequential write {time.monotonic()-tick:.1f}s", flush=True)
        iterator = iter(blocks(start))
        try:
            for values in iterator:
                values = np.asarray(values)
                if values.ndim != 2 or values.shape[1] != rows or not len(values) or seen + len(values) > columns:
                    raise ValueError("Invalid dosage export block")
                seen += len(values)
                pos = 0
                while pos < len(values):
                    take = min(capacity - filled, len(values) - pos)
                    buffer[:, filled:filled + take] = values[pos:pos + take].T
                    filled += take
                    pos += take
                    if filled == capacity:
                        commit(filled)
                        filled = 0
            if seen != columns:
                raise RuntimeError("Incomplete dosage export; committed progress retained")
            if filled:
                commit(filled)
        finally:
            if hasattr(iterator, "close"):
                iterator.close()
        del buffer
    # Each reader takes a contiguous multi-MiB slice from a tile. Only the
    # main thread writes the final file, sequentially in sample order.
    if not partial.exists():
        if assembled:
            raise ValueError("Partially assembled dosage file is missing")
        with partial.open("wb", buffering=0) as handle:
            state["data_offset"] = _header(handle, shape)
            os.fsync(handle.fileno())
        state["matrix_file"] = _stamp(partial)[:2]
        atomic_json(state, checkpoint)
    elif "matrix_file" not in state and not assembled:
        # Crash after header fsync but before the checkpoint: safely replace header.
        with partial.open("wb", buffering=0) as handle:
            state["data_offset"] = _header(handle, shape)
            os.fsync(handle.fileno())
        state["matrix_file"] = _stamp(partial)[:2]
        atomic_json(state, checkpoint)
    if partial.is_symlink() or _stamp(partial)[:2] != state["matrix_file"]:
        raise ValueError("Assembly file was replaced")
    expected_size = state["data_offset"] + assembled * columns * 2
    if partial.stat().st_size < expected_size:
        raise ValueError("Assembly file was truncated")
    slab_rows = max(1, min(rows, ASSEMBLY_BYTES // (2 * columns)))
    budget = int(os.getenv("LSB_DJOB_NUMPROC", os.getenv("WORKFLOW_CORES", os.cpu_count() or 1)))
    workers = max(1, min(16, budget, len(state["tiles"])))
    buffer = np.empty((slab_rows, columns), dtype="<f2")
    print(f"PRSformer assembly: {workers} readers; {slab_rows} rows/slab; C-order output", flush=True)
    def read_tile(tile, first, count):
        width, col = tile["width"], tile["column"]
        with (tiles / tile["name"]).open("rb", buffering=0) as handle:
            handle.seek(tile["offset"] + first * width * 2)
            chunk_rows = max(1, IO_BYTES // (2 * width))
            for r in range(0, count, chunk_rows):
                n = min(chunk_rows, count - r)
                array = np.empty((n, width), dtype="<f2")
                pending = memoryview(array).cast("B")
                while pending:
                    got = handle.readinto(pending)
                    if not got:
                        raise OSError("Truncated dosage tile")
                    pending = pending[got:]
                buffer[r:r+n, col:col+width] = array
    with partial.open("r+b", buffering=0) as output, ThreadPoolExecutor(max_workers=workers) as pool:
        output.seek(expected_size)
        tick = time.monotonic()
        while assembled < rows:
            count = min(slab_rows, rows - assembled)
            futures = [pool.submit(read_tile, tile, assembled, count) for tile in state["tiles"]]
            for future in futures:
                future.result()
            _write(output, buffer[:count])
            os.fsync(output.fileno())
            assembled += count
            state["rows_completed"] = assembled
            state["matrix_identity"] = _stamp(partial)
            atomic_json(state, checkpoint)
            if time.monotonic() - tick >= 30 or assembled == rows:
                print(f"PRSformer assembly: {assembled:,}/{rows:,} rows committed", flush=True)
                tick = time.monotonic()
        output.truncate(state["data_offset"] + rows * columns * 2)
        os.fsync(output.fileno())
    state["matrix_identity"] = _stamp(partial)
    atomic_json(state, checkpoint)
    _publish(partial, target, state["matrix_identity"])
    _sync_dir(cache)
    shutil.rmtree(tiles)
    return target


# Prepare progress
import platform


# Bounded positional writes for HPC and WSL, avoiding mmap page-fault I/O.
def enabled(path):
    if os.getenv('BRICS_LOCAL_IO', '1') == '0':
        return False
    if any(os.getenv(k) for k in ('LSB_JOBID', 'SLURM_JOB_ID', 'PBS_JOBID')):
        return hasattr(os, 'pwrite')
    mode = os.getenv('WORKFLOW_RESOURCE_MANAGER', os.getenv('submit', ''))
    return (mode == 'local' and 'microsoft' in platform.release().lower()
            and str(path.resolve()).startswith('/mnt/') and hasattr(os, 'pwrite'))


def write_tile(path, data_offset, shape, column, tile, workers=4):
    """Write sample-major float16 rows without faulting old file pages in.

    No progress is published here. The caller fsyncs and advances its existing
    checkpoint only after ALL rows succeed. Short writes are retried; failures
    leave the previous committed column intact and are safe to replay.
    """
    rows, columns = shape
    if tile.shape[0] != rows or tile.dtype.str != '<f2' or not tile.flags.c_contiguous:
        raise ValueError('Local dosage tile must be contiguous little-endian float16')
    if column < 0 or column + tile.shape[1] > columns:
        raise ValueError('Local dosage tile exceeds matrix bounds')
    fd = os.open(path, os.O_RDWR)
    def write_rows(bounds):
        for row in range(*bounds):
            pending = memoryview(tile[row]).cast('B')
            position = data_offset + 2 * (row * columns + column)
            while pending:
                count = os.pwrite(fd, pending, position)
                if count <= 0:
                    raise OSError('Zero-length positional dosage write')
                pending = pending[count:]
                position += count
    try:
        workers = min(workers, rows)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            list(pool.map(write_rows, [(i*rows//workers, (i+1)*rows//workers)
                                      for i in range(workers)]))
        os.fsync(fd)
    finally:
        os.close(fd)


def _legacy_write_matrix(cache, signature, shape, blocks, release_pages, *, commit_columns=None):
    """Resume only durably committed columns with identical inputs and ordering.

    blocks(start) must yield variant-by-sample arrays beginning at start.
    A failure may leave an uncommitted slice; the next call overwrites it.
    """
    cache = Path(cache)
    partial = cache / "genotypes.inprogress.npy"
    target = cache / "genotypes.npy"
    checkpoint = cache / "dosage-progress.json"
    shape = tuple(map(int, shape))
    identity = {"schema": "brics-dosage-progress-1", "signature": signature,
                "shape": list(shape), "dtype": "float16"}
    state = None
    if checkpoint.is_file():
        state = json.loads(checkpoint.read_text())
        if any(state.get(k) != v for k, v in identity.items()):
            raise ValueError("Dosage progress belongs to different inputs; use a new cache")
        start = state.get("columns_completed")
        if type(start) is not int or not 0 <= start <= shape[1]:
            raise ValueError("Invalid dosage progress offset")
        source = partial if partial.exists() else target
        if not source.is_file() or source.is_symlink():
            raise ValueError("Dosage progress file is missing or unsafe")
        stat = source.stat()
        if [stat.st_dev, stat.st_ino] != state.get("file_identity") or stat.st_size != state.get("file_size"):
            raise ValueError("Dosage progress file was replaced or truncated")
        matrix = np.lib.format.open_memmap(source, mode="r+")
        if matrix.shape != shape or matrix.dtype != np.float16 or not matrix.flags.c_contiguous:
            matrix._mmap.close()
            raise ValueError("Dosage progress matrix has an incompatible header")
        if source == target:
            matrix._mmap.close()
            if start != shape[1]:
                raise ValueError("Published dosage matrix has incomplete progress")
            return target
        print(f"PRSformer: resume dosage export at {start:,}/{shape[1]:,} SNPs", flush=True)
    else:
        if partial.exists() or target.exists():
            raise ValueError("Unrecorded dosage file exists; use a new cache")
        matrix = np.lib.format.open_memmap(partial, mode="w+", dtype=np.float16, shape=shape, fortran_order=False)
        start = 0
    capacity = min(shape[1], int(commit_columns)) if commit_columns is not None else None
    if capacity is not None and capacity < 1:
        raise ValueError("commit_columns must be positive")
    offset = start
    positional = enabled(partial) and capacity is not None
    data_offset = matrix.offset
    if positional:
        print('PRSformer I/O: positional row writes (no mmap read-before-write)', flush=True)
    try:
        # Publish a durable zero-column record before any writes, too.
        if state is None:
            release_pages(matrix)
            with partial.open("rb") as handle: os.fsync(handle.fileno())
            stat = partial.stat()
            state = {**identity, "columns_completed": 0,
                     "file_identity": [stat.st_dev, stat.st_ino], "file_size": stat.st_size}
            atomic_json(state, checkpoint)
        def buffered_blocks():
            if capacity is None:
                yield from blocks(start)
                return
            # Sample-major RAM tile: one cast/copy, then wide contiguous row writes.
            buffer = np.empty((shape[0], capacity), dtype=np.float16)
            filled = 0
            seen = start
            for values in blocks(start):
                values = np.asarray(values)
                if values.ndim != 2 or values.shape[1] != shape[0] or not len(values) or seen + len(values) > shape[1]:
                    raise ValueError("Invalid dosage export block")
                seen += len(values)
                pos = 0
                while pos < len(values):
                    take = min(capacity - filled, len(values) - pos)
                    buffer[:, filled:filled + take] = values[pos:pos + take].T
                    filled += take
                    pos += take
                    if filled == capacity:
                        yield buffer.T
                        filled = 0
            if filled:
                yield buffer[:, :filled].T

        for values in buffered_blocks():
            values = np.asarray(values)
            if values.ndim != 2 or values.shape[1] != shape[0] or not len(values) or offset + len(values) > shape[1]:
                raise ValueError("Invalid dosage export block")
            tick = time.monotonic()
            if positional:
                # The final partial tile has a wider parent row stride.
                tile = np.ascontiguousarray(values.T)
                write_tile(partial, data_offset, shape, offset, tile)
                del tile
            else:
                matrix[:, offset:offset + len(values)] = values.T
                release_pages(matrix)
                with partial.open("rb") as handle: os.fsync(handle.fileno())
            offset += len(values)
            atomic_json({**state, "columns_completed": offset}, checkpoint)
            print(f"PRSformer dosage export: {offset:,}/{shape[1]:,} SNPs committed", flush=True)
            if positional:
                print(f"PRSformer write: {time.monotonic()-tick:.1f}s; durable columns={offset:,}", flush=True)
        if offset != shape[1]:
            raise RuntimeError("Incomplete dosage export; committed progress retained")
    finally:
        matrix._mmap.close()
    partial.replace(target)
    # Retain the checkpoint until all companion tables and the receipt commit.
    return target


def write_matrix(cache, signature, shape, blocks, release_pages, *, commit_columns=None):
    """New caches use sequential tiles; preserve explicit legacy checkpoint resumes."""
    checkpoint = Path(cache) / "dosage-progress.json"
    if checkpoint.is_file() and json.loads(checkpoint.read_text()).get("schema") == "brics-dosage-progress-1":
        return _legacy_write_matrix(cache, signature, shape, blocks, release_pages, commit_columns=commit_columns)
    staged = write_staged_matrix
    return staged(cache, signature, shape, blocks, release_pages, commit_columns=commit_columns)
