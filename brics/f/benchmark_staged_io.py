"""Scheduled same-GPFS comparison at production row stride; bounded scratch only."""
import json, os, tempfile, time
from pathlib import Path
import numpy as np
from prepare_progress import write_tile
from prepare_progress import write_staged_matrix as write_matrix
assert int(os.environ.get("LSB_DJOB_NUMPROC", "0")) >= 40
base=Path("/work/sph-huangj/tmp")
with tempfile.TemporaryDirectory(prefix="prsformer-bench-",dir=base) as tmp:
    root=Path(tmp)
    n,m=4096,1121736
    tile=np.full((n,8192),1.5,dtype=np.float16)
    old=root/"old.npy"
    matrix=np.lib.format.open_memmap(old,mode="w+",dtype=np.float16,shape=(n,m))
    data_offset=matrix.offset
    matrix._mmap.close()
    tick=time.monotonic()
    write_tile(old,data_offset,(n,m),0,tile,workers=4)
    seconds=time.monotonic()-tick
    legacy=tile.nbytes/seconds/1024**2
    print(f"LEGACY {tile.nbytes/1024**2:.1f} MiB in {seconds:.2f}s = {legacy:.2f} MiB/s",flush=True)
    old.unlink(); del tile
    cache=root/"staged"
    samples=np.arange(n,dtype=np.int32)
    def blocks(start):
        for col in range(start,m,128):
            ids=np.arange(col,min(col+128,m),dtype=np.int32)
            yield ((ids[:,None]+samples[None,:])%7/4-.5).astype(np.float32)
    tick=time.monotonic()
    path=write_matrix(cache,"benchmark",(n,m),blocks,commit_columns=8192)
    seconds=time.monotonic()-tick
    matrix=np.load(path,mmap_mode="r")
    assert matrix.flags.c_contiguous
    for col in [0,127,128,8191,8192,m-1]:
        np.testing.assert_array_equal(matrix[:,col],((col+samples)%7/4-.5).astype(np.float16))
    for row in [0,n-1]:
        np.testing.assert_array_equal(matrix[row],((np.arange(m)+row)%7/4-.5).astype(np.float16))
    speed=n*m*2/seconds/1024**2
    print(json.dumps(dict(status="PASS",shape=[n,m],seconds=seconds,effective_MiB_s=speed,legacy_MiB_s=legacy,speedup=speed/legacy,includes="synthetic data generation + tile writes + rereads + C-order assembly + fsync")),flush=True)
    matrix._mmap.close()
