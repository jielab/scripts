"""Sequential dosage tiles and bounded row assembly for shared filesystems.

Keep the public sample-major C-order NPY contract. Never scatter tiny writes
across a terabyte file. Checkpoints advance only after data is fsynced.
"""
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


def write_matrix(cache, signature, shape, blocks, release_pages=None, *, commit_columns=None):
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
