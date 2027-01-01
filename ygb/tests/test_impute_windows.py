"""Window concurrency, backpressure and resource safeguards for imputation."""
import sys
import threading
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "f"))
import imputation as imp


class WindowTests(unittest.TestCase):
    def test_extended_buffer_only_serializes_its_own_group(self):
        normal = (1, 5000000, 1, 7000000)
        wide = (5000001, 10000000, 1, 17407144)
        groups = list(imp.window_groups(enumerate([normal, normal, wide, normal, normal]), 2))
        self.assertEqual([n for n, _ in groups], [2, 1, 2])
        self.assertEqual([i for _, jobs in groups for i, _ in jobs], list(range(5)))

    def test_prepare_discovery_and_resume(self):
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp) / "impute"
            cache = work.with_name("impute-prepare")
            (cache / "chr1").mkdir(parents=True)
            (cache / "chr1/config.json").write_text("{}")
            self.assertEqual(imp.auto_prepare_root(work, "chr1"), str(cache.resolve()))
            self.assertIsNone(imp.auto_prepare_root(work, "chr2"))
            (work / "chr1").mkdir(parents=True)
            config = work / "chr1/config.json"
            config.write_text("{}")
            self.assertIsNone(imp.auto_prepare_root(work, "chr1"))
            config.write_text('{"prepare_root": "/original"}')
            self.assertEqual(imp.auto_prepare_root(work, "chr1"), "/original")

    def test_truncated_bcf(self):
        import tempfile
        with tempfile.TemporaryDirectory() as folder:
            p = Path(folder) / "bad.bcf"
            p.write_bytes(bytes(128))
            with self.assertRaisesRegex(ValueError, "Truncated"):
                imp.verify_bcf(p)

    def test_independent_arrays(self):
        plans = [(Path(f"chr{i}"), {}) for i in range(5)]
        with patch.object(imp, "select_work", return_value=True), patch.object(
                imp, "submit_group") as submit:
            imp.dispatch(plans, "run", False)
        self.assertEqual(submit.call_count, len(plans))
        for call, plan in zip(submit.call_args_list, plans):
            self.assertEqual(call.args, ([plan], "run", False))
            self.assertEqual(call.kwargs, {})

    def test_order_and_backpressure(self):
        release = threading.Event()
        started = []
        def compute(i):
            started.append(i)
            if i == 0:
                self.assertTrue(release.wait(5))
            if i == 1:
                release.set()
            return i
        results = imp.ordered_windows(compute, range(5), 2)
        self.assertEqual(next(results), 0)
        self.assertCountEqual(started, [0, 1])
        self.assertEqual(list(results), [1, 2, 3, 4])

    def test_failure_stops_refill(self):
        def compute(i):
            if i == 1:
                raise ValueError("window failed")
            return i
        with self.assertRaisesRegex(ValueError, "window failed"):
            list(imp.ordered_windows(compute, range(5), 2))
        self.assertEqual(list(imp.ordered_windows(compute, [0, 2], 1)), [0, 2])

    def test_budget(self):
        c = dict(threads=32, memory_gb=224)
        w = [[1, 5, 1, 6], [6, 10, 5, 11]]
        with patch.object(Path, "read_text", return_value="MemAvailable: 220000000 kB"):
            self.assertEqual(imp.window_parallelism(c, 100000, w), 2)
            self.assertEqual(imp.window_parallelism(dict(threads=20, memory_gb=160), 100000, w), 2)
            for change in [dict(threads=19), dict(memory_gb=159), dict(window_workers=1)]:
                self.assertEqual(imp.window_parallelism(dict(c, **change), 100000, w), 1)
        with patch.object(Path, "read_text", return_value="MemAvailable: 40000000 kB"):
            self.assertEqual(imp.window_parallelism(c, 100000, w), 1)


if __name__ == "__main__":
    unittest.main()
