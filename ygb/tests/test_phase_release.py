"""Synthetic Y/MT direct output, chromosome discovery and rerun protection."""
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import numpy as np
import pgenlib as pg
import pysam

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"f"))
from phase_data import LENGTH


def run(root, *extra, fail=False):
    args = [ROOT/"phase.sh", *extra, "--threads", "2", "--submit", "local", "--ref-fasta", root/"test.fa.gz"]
    env = dict(os.environ, PHASE_DATA=str(root), ANALYSIS_ROOT=str(root/"analysis"))
    env.pop("PHASE_WORK", None)
    result = subprocess.run(args, text=True, capture_output=True, env=env)
    if bool(result.returncode) != fail:
        raise AssertionError(result.stdout[-1500:]+result.stderr[-2000:])
    return result.stdout + result.stderr


def main():
    with TemporaryDirectory(prefix="ygb-direct-") as temp:
        root = Path(temp)
        src = root/"38/typ"
        src.mkdir(parents=True)
        old = root/"38/hap"
        old.mkdir()
        (old/"old").write_text("original")
        assert "None of the requested" in run(root,"--miss-filter","1",fail=True)
        fa = root/"test.fa.gz"
        with pysam.BGZFile(str(fa),"w") as out:
            for c in ("Y","MT"):
                out.write(f">chr{c}\n".encode())
                size = LENGTH[c]
                while size:
                    k = min(size,10000)
                    out.write(b"A"*k + b"\n")
                    size -= k
        pysam.faidx(str(fa))
        for c,bp in [("Y",5000000), ("MT",100)]:
            p = src/("chr"+c)
            p.with_suffix(".psam").write_text("#FID\tIID\tSEX\nAAAAA\tAAAAA\t1\nBBBBB\tBBBBB\t2\nCCCCC\tCCCCC\t1\n-1\t-1\tNA\n")
            p.with_suffix(".pvar").write_text(f"#CHROM\tPOS\tID\tREF\tALT\n{c}\t{bp}\trs1\tA\tC\n")
            with pg.PgenWriter(os.fsencode(p.with_suffix(".pgen")),4,variant_ct=1,nonref_flags=False) as w:
                w.append_biallelic(np.array([2,0,1,1],dtype=np.int8))
        assert "Missing requested typed chromosome XY" in run(root, "--chr", "Y,MT,XY", fail=True)
        baseline = root/"38/hap.LIFT"
        baseline.mkdir()
        (baseline/"keep").write_text("lifted")
        for option, path in [("--dir-out", baseline), ("--dir-work", baseline/"work")]:
            assert "read-only" in run(root, option, path, fail=True)
        assert "separate" in run(root, "--dir-out", src, fail=True)
        for mode in ("1", "2"):
            out = root/("38/hap." + mode)
            work = root/("analysis/ygb/phase." + mode)
            run(root, "--miss-filter", mode)
            assert run(root, "run", "--miss-filter", mode, "--chr", "Y,MT",
                       "--dir-in", src, "--dir-out", out).count("DONE") == 2
            for c, want in (("Y", [2, -9, -9, -9]), ("MT", [2, 0, 1, -9])):
                plan = json.loads((work/f"chr{c}/plan.json").read_text())
                assert plan["out"] == str(out) and plan["miss_filter"] == int(mode)
                with pg.PgenReader(os.fsencode(out/f"chr{c}.pgen")) as reader:
                    gt = np.empty(4, dtype=np.int8)
                    reader.read(0, gt)
                    assert gt.tolist() == want, gt
            receipt = json.loads((out/"chrMT.phase.json").read_text())
            assert receipt["qc"]["markers_and_calls"]["MT_mixed_unphased"] == 1
        assert (baseline/"keep").read_text() == "lifted"
        assert (old/"old").read_text() == "original"
        assert not (root/"38/hap.PHASE").exists()
        assert "existing output" in run(root, "--miss-filter", "2", "--dir-out", root/"38/hap.1", fail=True)
        custom = root/"custom"
        run(root, "--dir-in", src, "--dir-out", custom, "--chr", "MT")
        assert (custom/"chrMT.pgen").exists() and not (custom/"chrY.pgen").exists()
        path = root/"38/hap.1/chrY.phase.json"
        receipt = json.loads(path.read_text())
        receipt["plan"]["code"][str(ROOT/"f/phase.py")] = "changed"
        path.write_text(json.dumps(receipt))
        assert "another input, code or setting" in run(root, "--miss-filter", "1", fail=True)
        print("PASS: direct output, defaults, Y/MT discovery, explicit paths, hap and hap.LIFT protection, restart")


if __name__ == "__main__":
    main()
