"""Regression checks for ordered twin scans and per-chromosome isolation."""
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "f"))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "0f"))
import scoring_parallel as scoring
from twin_support import RadiusIndex, query_batches


class ParallelScreenTests(unittest.TestCase):
    def test_batch_order_and_retained_neighbors(self):
        rng = np.random.default_rng(13)
        ids = np.arange(200).astype(str)
        groups = (np.arange(200)//3).astype(str)
        x = rng.normal(size=(200, 20))
        bank = RadiusIndex(x, np.arange(160), groups, ids, 23)
        keep = rng.random(160) > .25
        residual = rng.normal(size=160)
        batches = np.array_split(np.arange(200), 25)
        def scan(rows):
            return bank.scan(rows, groups[rows], 1.3, keep, residual)
        for expected, actual in zip(map(scan,batches),query_batches(scan,batches,4),strict=True):
            for i in range(4):
                np.testing.assert_array_equal(expected[i],actual[i])
            for i in (4,5):
                np.testing.assert_allclose(expected[i],actual[i],atol=1e-12,equal_nan=True)

    def test_chromosome_cpu_budget_and_staging(self):
        with patch("core2.available_memory",return_value=192*2**30), \
             patch.dict(os.environ,BRICS_MEMORY_CAP_GB="192"):
            self.assertEqual(scoring._resources(20,range(22),8192),(10,2))
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            def generate(*args,**kwargs):
                stage = args[4]
                self.assertNotEqual(stage,root/"output")
                stage.mkdir()
                np.save(stage/"scores.npy",np.eye(3))
            with patch.dict(os.environ,LSB_JOBID="test",BRICS_NODE_TMP=tmp), \
                 patch.object(scoring.shutil,"disk_usage") as usage, \
                 patch.object(scoring.g,"regional_scores",side_effect=generate):
                usage.return_value.free = 200*2**30
                scoring._region_chromosome(None,None,None,None,root/"output",{})
            np.testing.assert_equal(np.load(root/"output/scores.npy"),np.eye(3))
            self.assertEqual(list(root.iterdir()),[root/"output"])
