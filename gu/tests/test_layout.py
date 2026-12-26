from pathlib import Path
import subprocess
import unittest

ROOT = Path(__file__).resolve().parents[2]


class LayoutTest(unittest.TestCase):
    def test_examples(self):
        for worker in sorted((ROOT / "gu/f").glob("*.sh")):
            subprocess.run(["bash", "-n", str(worker)], check=True)
        entries = sorted((ROOT / "gu").glob("*.sh")) + [
            ROOT / "gu/f/arg.sh",
            ROOT / "ygb/gen.sh",
            ROOT / "ygb/0.split_archaic.sh",
        ]
        for f in entries:
            subprocess.run(["bash", "-n", str(f)], check=True)
            h = subprocess.check_output(["bash", str(f), "-h"], text=True)
            self.assertIn("Examples:", h, str(f))
            self.assertIn("./", h.split("Examples:", 1)[1])
        for cmd in ("mask", "ibdmix", "phyml"):
            h = subprocess.check_output(["bash", str(ROOT / "gu/gu.sh"), cmd, "-h"], text=True)
            self.assertIn("./gu.sh " + cmd, h.split("Examples:", 1)[1])
        self.assertTrue(all(x.is_file() for x in (ROOT / "gu/f").iterdir() if x.name != "__pycache__"))

    def test_single_entry(self):
        self.assertFalse((ROOT / "gu" / "0.split_archaic.sh").exists())
        self.assertFalse((ROOT / "gu/f" / "archaic_panel.py").exists())


if __name__ == "__main__":
    unittest.main()
