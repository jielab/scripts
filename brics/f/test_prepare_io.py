"""Regression checks for bounded parallel decoding and durable positional writes."""
import contextlib
import json
import os
from pathlib import Path
import tempfile
import numpy as np
import pandas as pd
from prsformer2 import dosage_blocks, resource_plan
from prepare_progress import write_matrix

class Reader:
    def read_dosages_list(self, indices, values, allele_idx=1):
        for row, index in enumerate(indices):
            values[row] = (int(index) + np.arange(values.shape[1])) % 3
        values[:, 0] = -9

@contextlib.contextmanager
def factory(source, subset):
    yield Reader()


def main():
    rows = pd.DataFrame({'CHR':[1,1,1,2,2,2,2], 'source_index':np.array([3,1,2,8,6,7,5],dtype=np.uint32)})
    sources = {c:{'subset':np.arange(5,dtype=np.uint32),'reorder':np.array([4,2,0,3,1])} for c in [1,2]}
    serial = list((b.copy(), x.copy()) for b,x in dosage_blocks(rows,sources,2,factory))
    parallel = list((b.copy(), x.copy()) for b,x in dosage_blocks(rows,sources,2,factory,2))
    assert len(serial)==len(parallel)
    for (a,x),(b,y) in zip(serial,parallel):
        pd.testing.assert_frame_equal(a,b)
        np.testing.assert_array_equal(x,y)
    expected=np.concatenate([x for _,x in serial]).T.astype(np.float16)
    os.environ['LSB_JOBID']='test'
    os.environ['LSB_DJOB_NUMPROC']='40'
    os.environ['BRICS_LOCAL_IO']='1'
    with tempfile.TemporaryDirectory() as folder:
        cache=Path(folder)
        def blocks(start):
            for i in range(start,7,2):
                yield expected[:,i:i+2].T
        def release(m): m.flush()
        def broken(start):
            yield expected[:,:3].T
            raise RuntimeError('injected interruption')
        try:
            write_matrix(cache,'test',(5,7),broken,release,commit_columns=3)
        except RuntimeError as e:
            assert 'injected' in str(e)
        else: raise AssertionError('interruption not propagated')
        assert json.loads((cache/'dosage-progress.json').read_text())['columns_completed']==3
        path=write_matrix(cache,'test',(5,7),blocks,release,commit_columns=3)
        actual=np.load(path)
        assert actual.flags.c_contiguous
        np.testing.assert_array_equal(actual,expected)
        assert write_matrix(cache,'test',(5,7),blocks,release,commit_columns=3)==path
    plan=resource_plan(487162,1121736,{'chunk_variants':128,'write_buffer_variants':8192,'prepare_workers':32})
    assert plan['decode_workers']==32 and plan['estimated_preparation_ram_bytes'] < 64*1024**3
    assert plan['required_disk_bytes'] > 2 * plan['genotype_bytes']
    print('PASS: serial/parallel identity, sample order, missing values, partial tile, durable resume, C-order training layout, bounded RAM')

if __name__=='__main__': main()
