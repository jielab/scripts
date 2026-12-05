"""Bounded positional writes for HPC and WSL, avoiding mmap page-fault I/O."""
import os
import platform
from concurrent.futures import ThreadPoolExecutor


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
