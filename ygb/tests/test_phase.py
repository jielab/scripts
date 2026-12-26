"""Local regression test using synthetic data only. Run with the installed SHAPEIT5 phase environment."""

import json
import os
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pgenlib as pg
import pysam

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "f"))
import phase
from phase_data import LENGTH, interval


def reference(path):
    with pysam.BGZFile(str(path), "w") as out:
        buf = (b"A" * 10000 + b"\n") * 100
        for c in ["22", "X", "Y"]:
            out.write(f">chr{c}\n".encode())
            for _ in range(LENGTH[c] // 1_000_000):
                out.write(buf)
            n = LENGTH[c] % 1_000_000
            out.write(buf[: n + n // 10000] + b"\n")
    pysam.faidx(str(path))


def fixture(src, split_x=False):
    n = 128
    rng = np.random.default_rng(391)
    positions_by_chrom = {
        "22": range(17000000, 32000000, 30000),
        "X": [
            *range(300000, 2600000, 8500),
            *range(5000000, 45000000, 100000),
            *range(155740000, 156000000, 2000),
        ],
        "Y": [20000, *range(5000000, 5200000, 10000), 56887903],
    }
    if split_x:
        x = positions_by_chrom["X"]
        positions_by_chrom = {
            "X": [p for p in x if interval("X", p, p) == "X"],
            "XY": [p for p in x if interval("X", p, p).startswith("PAR")],
        }
    for c, positions in positions_by_chrom.items():
        p = src / ("chr" + c)
        p.with_suffix(".psam").write_text(
            "#FID\tIID\tSEX\n"
            + "".join(f"{i + 1}\t{i + 1}\t{i % 2 + 1}\n" if i != 3 else "-1\t-1\t0\n" for i in range(n))
        )
        with (
            pg.PgenWriter(
                os.fsencode(p.with_suffix(".pgen")), n, variant_ct=len(positions), nonref_flags=False
            ) as writer,
            p.with_suffix(".pvar").open("w") as out,
        ):
            print("#CHROM", "POS", "ID", "REF", "ALT", sep="\t", file=out)
            for i, bp in enumerate(positions):
                freq = rng.uniform(0.05, 0.48)
                g = rng.binomial(2, freq, n).astype(np.int8)
                if interval(c, bp, bp) in ("X", "Y"):
                    g[::2] = 2 * rng.binomial(1, freq, n // 2)
                    if i % 20 == 0:
                        g[0] = 1
                g[2] = -9
                g[3] = 1
                if i % 3 == 0:
                    g[6] = -9
                if i == 1:
                    g[:] = 0
                if i == 2:
                    g[20:] = -9
                if i == 3:
                    bp = positions[4]
                print(c, bp, "rs" + str(i % 300), "A", "C" if i % 35 else "AT", sep="\t", file=out)
                writer.append_biallelic(g)


def check(base, c):
    out = base / ("chr" + c)
    qc = json.loads(out.with_suffix(".phase.json").read_text())["qc"]
    rows = qc["samples"]["output_rows"]
    markers = qc["markers_and_calls"]
    assert rows == markers["output_samples"] == (128 if c == "Y" else 127)
    assert qc["samples"]["eligible"] == rows - 1
    assert markers["hardcall_mismatches"] == markers["unphased_hets"] == 0
    assert markers["output_variants"] > 0
    ids = [r.split()[1] for r in out.with_suffix(".psam").read_text().splitlines()[1:]]
    assert ids == [str(i) if i != 4 else "-1" for i in range(1, 129) if c == "Y" or i != 3]
    if c == "XY":
        assert min(markers["kept_PAR1"], markers["kept_PAR2"]) > 0
    if c in ("X", "Y"):
        assert markers["invalid_male_het_masked"] > 0
    if c == "Y":
        assert markers["Y_nonmale_calls_masked"] > 0 and markers["output_variants"] == 20
    a = np.empty(rows * 2, dtype=np.int32)
    ph = np.empty(rows, dtype=np.uint8)
    with pg.PgenReader(os.fsencode(out.with_suffix(".pgen"))) as src:
        pvar = [
            row.split()
            for row in out.with_suffix(".pvar").read_text().splitlines()
            if not row.startswith("#")
        ]
        assert len(pvar) == src.get_variant_ct()
        for i, row in enumerate(pvar):
            assert row[0] == c
            pos = int(row[1])
            part = interval("X" if c == "XY" else c, pos, pos)
            assert part in (("PAR1", "PAR2") if c == "XY" else (c,))
            src.read_alleles_and_phasepresent(i, a, ph)
            alleles = a.reshape(rows, 2)
            assert (alleles[ids.index("-1")] == -9).all()
            hetero = alleles[:, 0] != alleles[:, 1]
            assert ph[hetero].all()
            if c == "Y":
                assert not hetero.any() and (alleles[1::2] == -9).all()
            if c == "X":
                assert not hetero[[int(k) % 2 == 1 for k in ids]].any()


def test():
    assert phase.chromosomes("autosome,X,XY,Y") == phase.chromosomes("1-22,X,XY,Y")
    assert [
        interval("X", p, p)
        for p in (10000, 10001, 2781479, 2781480, 155701382, 155701383, 156030895, 156030896)
    ] == ["X", "PAR1", "PAR1", "X", "X", "PAR2", "PAR2", "X"]
    assert interval("X", 2781479, 2781480) == "boundary"
    with tempfile.TemporaryDirectory(prefix="phase-test-") as name:
        root = Path(name)
        src = root / "typ"
        out = root / "hap1"
        src.mkdir()
        fixture(src)
        fa = root / "test.fa.gz"
        reference(fa)

        def run(mode, chrom, fail="", extra=()):
            command = [
                ROOT / "phase.sh",
                mode,
                "--submit",
                "local",
                "--chr",
                chrom,
                "--threads",
                "2",
                "--dir-in",
                src,
                "--dir-out",
                out,
                "--dir-work",
                root / "work",
                "--ref-fasta",
                fa,
                *extra,
            ]
            result = subprocess.run(command, text=True, capture_output=True)
            if (bool(result.returncode) != bool(fail)) or (fail and fail not in result.stderr):
                raise AssertionError(result.stdout[-1300:] + result.stderr[-1800:])
            return result.stdout

        run("prepare", "X,X", fail="Duplicate chromosomes")
        run("prepare", "22", fail="separate", extra=["--dir-out", src])
        psam = src / "chrX.psam"
        orig = psam.read_text()
        psam.write_text(orig.replace("1\t1\t1\n", "1\t1\t0\n", 1))
        run("prepare", "X", fail="unknown SEX")
        patch = root / "sex.tsv"
        patch.write_text("#IID\tSEX\n1\t1\n")
        run("prepare", "X", extra=["--sex-file", patch])
        psam.write_text(orig)
        pvar = src / "chr22.pvar"
        orig = pvar.read_text()
        pvar.write_text(orig.replace("\tA\t", "\tG\t", 1))
        run("run", "22", fail="REF mismatch")
        assert not (out / "chr22.pgen").exists()
        pvar.write_text(orig)
        chrom = "22,X,XY,Y"
        run("prepare", chrom)
        run("run", chrom)
        for c in chrom.split(","):
            check(out, c)
        assert run("run", chrom).count("DONE") == 4
        run("run", "22", fail="existing output", extra=["--geno", "0.02"])
        print("PASS: GRCh38, sample and site QC, true SHAPEIT5 phasing, X/PAR/Y, PGEN reload and restart")

        # Production layout: independent non-PAR X and diploid XY PFILEs.
        src, out = root / "split", root / "hap"
        src.mkdir()
        fixture(src, split_x=True)
        work = root / "phase.direct"
        log = run("run", "X,XY", extra=["--dir-work", work])
        cmds = [shlex.split(line) for line in log.splitlines()
                if "SHAPEIT5_phase_common --input" in line]
        assert len(cmds) == 3
        for c, segs in [("X", ["X"]), ("XY", ["PAR1", "PAR2"])]:
            plan = json.loads((work / ("chr"+c) / "plan.json").read_text())
            assert Path(plan["src"]) == src / ("chr"+c)
            assert plan["segments"] == segs and set(plan["maps"]) == set(segs)
            for seg in segs:
                path = work / ("chr"+c) / (seg+".input.bcf")
                [args] = [cmd for cmd in cmds if Path(cmd[cmd.index("--input")+1]) == path]
                assert ("--haploids" in args) == (c == "X")
                assert args[args.index("--map")+1] == plan["maps"][seg]
            check(out, c)
        assert run("run", "X,XY", extra=["--dir-work", work]).count("DONE") == 2
        print("PASS: split X and XY, one X call with male haploids and two diploid PAR calls")


if __name__ == "__main__":
    test()
