"""Small scheduled GPFS write validation; never touches production output."""
import os, tempfile, time
from pathlib import Path
import numpy as np
from prepare_progress import write_matrix
base=Path('/work/sph-huangj/tmp')
base.mkdir(exist_ok=True)
with tempfile.TemporaryDirectory(prefix='prsformer-io-check-',dir=base) as tmp:
    n,m=32768,16384
    def blocks(start):
        for offset in range(start,m,1024):
            yield np.full((min(1024,m-offset),n),offset//1024,dtype=np.float32)
    tick=time.monotonic()
    path=write_matrix(Path(tmp),'benchmark',(n,m),blocks,lambda a:a.flush(),commit_columns=2048)
    matrix=np.load(path,mmap_mode='r')
    for col in range(0,m,1024):
        assert np.all(matrix[:,col]==col//1024)
    del matrix
    elapsed=time.monotonic()-tick
    print(f'PASS GPFS: 1 GiB, {elapsed:.1f}s, {1024/elapsed:.1f} MiB/s',flush=True)
