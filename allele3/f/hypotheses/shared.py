"""Shared conventions for frozen cross-catalog comparisons."""
import contextlib
import fcntl
import math
import os
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t

POPS = ('ALL', 'AFR')
BANDS = ('01_05', '05_10', '10_20', '20_30', '30_40', '40_50')
CHRS = tuple(f'chr{i}' for i in range(1, 23))
ENDPOINTS = ('exactly_one', 'both', 'any')
STRATA = ['chrom', 'context', 'anchor', 'AN_bin']


@contextlib.contextmanager
def stage(output):
    """Build in a sibling and publish a complete, non-overwriting directory."""
    output = Path(output).resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    with (output.parent / ('.' + output.name + '.lock')).open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if output.exists():
            raise FileExistsError(f'Choose a fresh output directory: {output}')
        with tempfile.TemporaryDirectory(dir=output.parent) as work:
            path = Path(work) / 'result'
            path.mkdir()
            yield path
            os.rename(path, output)


def write(frame, path):
    frame.to_csv(path, sep='\t', index=False, na_rep='NA', float_format='%.12g')


def jackknife(point, deletions):
    values = np.asarray(deletions, float)
    m = len(values)
    if m < 3 or not np.isfinite(values).all() or not math.isfinite(point):
        return np.nan, np.nan
    width = t.ppf(.975, m-1) * np.sqrt((m-1)*values.var())
    return point-width, point+width


def targets(root, pop):
    x = pd.read_table(root / pop / 'profile_targets.tsv')
    if set(x.population) != {pop} or x.duplicated(['chrom','pos']).any():
        raise ValueError(f'Invalid target identity for {pop}')
    for row in x.itertuples():
        if (set((row.ref,row.anchor,row.extra,row.rival)) != set('ACGT') or
                row.chrom not in CHRS or row.pos < 1):
            raise ValueError(f'Invalid four-base panel row at {row.chrom}:{row.pos}')
    g = x.groupby('chrom')
    if (g.sampled_on_chrom.nunique().ne(1).any() or g.eligible_on_chrom.nunique().ne(1).any()
        or (g.size()!=g.sampled_on_chrom.first()).any() or (x.sampled_on_chrom>x.eligible_on_chrom).any()):
        raise ValueError(f'Inconsistent chromosome sampling weights for {pop}')
    return x


def reference(path):
    from runpy import run_path
    common = run_path(str(Path(__file__).resolve().parents[1] / '0.common.py'))
    return common['FastaContext'](path)
