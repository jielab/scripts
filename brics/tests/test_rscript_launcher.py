"""Exercise both real launchers without execute bits. The final R process is a test double."""
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "f"))
from core2 import read_table, rscript_command


class RLauncherTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory(prefix="brics launcher ")
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        for name in ("brics/f/rscript.sh", "0f/0os.sh"):
            target = self.base / name
            target.parent.mkdir(parents=True, exist_ok=True)
            source = ROOT / "f" / "rscript.sh" if name.startswith("brics/") else ROOT.parent / name
            shutil.copyfile(source, target)
            target.chmod(0o444)
        self.script = self.base / "brics/f/rscript.sh"
        self.shared = self.base / "0f/0os.sh"
        fake = self.base / ".conda/envs/R4.5.3/bin/Rscript"
        fake.parent.mkdir(parents=True)
        fake.with_name("R").symlink_to(fake)
        fake.write_text(r'''#!/usr/bin/env bash
set -eu
case "$1" in
  --vanilla)
    case "$2" in
      */read.R|*/read_columns.R)
        [[ $3 == */input\ file.rds && $5 == "age" ]]
        printf 'age\n51\n' > "$4"
        : > "$4.strings" ;;
      -e) printf '%s' "$3" ;;
      *) exit 15 ;;
    esac ;;
  */block_glmnet.R)
    [[ -s "$2/X.bin" && -s "$2/labels.tsv" && -s "$2/config.json" ]]
    printf 'feature\tcoefficient\n0\t0\n1\t1\n2\t2\n' > "$3/coefficients.tsv"
    printf '%s\n' '{"test_outcomes_used":false,"train_n":20,"blend":1}' > "$3/fit.json" ;;
  --fail) exit 37 ;;
  *) exit 16 ;;
esac
''')
        fake.chmod(0o700)
        env = patch.dict(os.environ, {
            "submit": "hpc", "SUBMIT": "hpc", "OS_RSCRIPT_HPC": "/invalid/ignored",
            "PYTHON_BIN": sys.executable, "DIR_WORK": str(self.base),
            "BRICS_RSCRIPT": str(self.script),
            "WORKFLOW_RSCRIPT": str(self.shared),
        })
        env.start()
        self.addCleanup(env.stop)

    def test_read_only_shell_launchers_and_native_binary(self):
        literal = "test argument $HOME ; * with spaces"
        for script in (self.script, self.shared):
            self.assertFalse(os.access(script, os.X_OK))
            cmd = rscript_command(script)
            self.assertEqual(subprocess.check_output([*cmd, "--vanilla", "-e", literal], text=True), literal)
            self.assertEqual(subprocess.run([*cmd, "--fail"]).returncode, 37)
            self.assertEqual(script.stat().st_mode & 0o777, 0o444)
        for native in ("Rscript", "/opt/R 4.5/bin/Rscript", "/opt/user/my-R"):
            self.assertEqual(rscript_command(native), [native])

    def test_both_rds_readers(self):
        import data
        source = self.base / "input file.rds"
        source.write_bytes(b"stub")
        for reader in (read_table, data.read_table):
            self.assertEqual(int(reader(source, ["age"]).iloc[0].age), 51)

    def test_glmnet_launch(self):
        from block_models import BlockTransform, fit_glmnet
        x = np.arange(60).reshape(30, 2)
        train, tune = np.arange(20), np.arange(20, 30)
        zero = np.zeros(30)
        model = fit_glmnet(x, BlockTransform().fit(x, train), zero, zero, zero, train, tune,
                           False, self.base / "glmnet output", {}, 123, self.script)
        np.testing.assert_array_equal(model["coef"], [0, 1, 2])
