"""Verify mutually exclusive publication across processes without any results-tree lock file."""
from pathlib import Path
import fcntl
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "0f"))
from trait_runner import publication_lock


def probe(root, unit, expected):
    result = subprocess.run([sys.executable, __file__, str(root), unit])
    assert result.returncode == expected, (unit, result.returncode, expected)


def test():
    with tempfile.TemporaryDirectory() as raw:
        root = Path(raw) / "le8"
        (root / "1.pQTL").mkdir(parents=True)
        for key in ["ad", "cvd_cad", "paper", "1.pQTL"]:
            with publication_lock(root, "le8", key):
                probe(root, key, 7)
                probe(root, "t2dm", 0)
            probe(root, key, 0)
        assert not list(root.rglob("*lock"))
        assert list((root.parent / ".locks").iterdir()) == [root.parent / ".locks/le8"]
        for unit, old in [("ad", root / ".ad.lock"), ("paper", root / ".paper.lock"),
                          ("1.pQTL", root / "1.pQTL/.lock")]:
            with old.open("wb") as fp:
                fcntl.flock(fp, fcntl.LOCK_EX)
                probe(root, unit, 7)
            probe(root, unit, 0)
            assert old.exists()
        with publication_lock(root, "other_project", "unchanged"):
            assert (root / ".unchanged.lock").is_file()
    print("PASS per-job exclusion, parallel traits, release, legacy locks and non-LE8 compatibility")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        test()
    else:
        try:
            with publication_lock(Path(sys.argv[1]), "le8", sys.argv[2]):
                pass
        except BlockingIOError:
            sys.exit(7)
