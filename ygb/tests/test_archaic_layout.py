"""Validate help and the independent YGB lift entry using a temporary repository."""

from pathlib import Path
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
import test_archaic_panel as fixture

ROOT = Path(__file__).resolve().parents[2]


class ArchaicLayoutTest(unittest.TestCase):
    def test_lift_without_gu(self):
        case = fixture.PanelTest()
        self.addCleanup(case.doCleanups)
        case.setUp()
        case.call(37, "--chr", "22,X,XY")
        # Simulate an existing split generated before relocation. Preserve the VCF stamps.
        for c in ["22", "X", "XY"]:
            path = case.r / f"0.split_archaic/qc/37/chr{c}.json"
            old = json.loads(path.read_text())
            old["identity"]["code"][0] = "/old/scripts/gu/f/archaic_panel.py"
            path.write_text(json.dumps(old))
        root = case.d / "scripts"
        for d, names in {
            "0f": "0os.sh archaic_chain.py workflow_cpu.py workflow_paths.py qiming_resources.py workflow_layout.py workflow_lock.py submission_io.py submit_jobs.py workflow_mode.py lsf_submit.py chromosome_selection.py",
            "ygb": "gen.sh 0.split_archaic.sh f/project.py f/archaic_panel.py f/archaic_lift_qc.py f/ref_paths.sh",
        }.items():
            for name in names.split():
                dest = root / d / name
                dest.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(ROOT / d / name, dest)
        self.assertFalse((root / "gu").exists())
        env = dict(
            os.environ,
            GU_ARCHAIC_PYTHON=sys.executable,
            DIR_GEN=str(case.g),
            GU_REF_ROOT=str(case.g),
            DIR_FILES=str(case.files),
            GU_ANALYSIS_BASE=str(case.r),
            submit="local",
            SUBMIT="local",
        )
        for k in list(env):
            if k.startswith(("IMP_", "_OS_DEFAULT_", "LSB_")) or k == "GU_FILES_ROOT":
                env.pop(k)

        def run(*args):
            result = subprocess.run(
                ["bash", *args], env=env, cwd=root / "ygb", capture_output=True, text=True
            )
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            return result.stdout + result.stderr

        run("./0.split_archaic.sh", "check", "--chr", "22", "--dir-in", str(case.raw37))
        run("./0.split_archaic.sh", "run", "--chr", "22", "--dir-in", str(case.raw37), "--submit", "local")
        run("./gen.sh", "lift-gen", "--archaic-vcf", "--chr", "22", "--submit", "local")
        run("./0.split_archaic.sh", "_lift", "--chr", "X,XY", "--submit", "local")
        self.assertIn(
            "verified=3/3",
            run("./gen.sh", "lift-gen", "--archaic-vcf", "--check", "--chr", "22,X,XY", "--final"),
        )
        self.assertFalse((root / "gu").exists())
        for script in case.r.rglob("*.cmd"):
            if "38" in script.parts:
                self.assertNotIn("/gu/f/archaic_panel.py", script.read_text())


if __name__ == "__main__":
    unittest.main()
