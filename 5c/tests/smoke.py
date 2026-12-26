"""Offline integration tests. The fake executable tests process I/O only, never LDSC accuracy."""

from pathlib import Path
import tempfile, sys, subprocess, os, json
import pandas as pd
import numpy as np
from scipy.stats import norm

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "f"))
import sys as _runner_sys
_runner_sys.path.append(str(Path(__file__).resolve().parents[2] / "0f"))
from trait_runner import TRAITS
from genetics import post
from gwas import harmonize


def fixtures(p):
    # Four clumped loci, unambiguous SNPs, swaps, one palindrome and a duplicate.
    rng = np.random.default_rng(867)
    pos = np.r_[tuple(np.arange(i * 3000000, i * 3000000 + 360000, 2000) for i in range(1, 5))]
    n = len(pos)
    leads = np.arange(90, n, 180)
    for j, y in enumerate(TRAITS.split(",")):
        d = p / y / "gwas"
        d.mkdir(parents=True)
        z = rng.standard_normal(n)
        z[leads] = np.array([13.0, 14.0, 16.0, 17.0]) * (1 - 0.04 * j)
        se = 0.03
        t = pd.DataFrame(
            dict(
                SNP=["rs" + str(i) for i in range(n)],
                POS=pos,
                CHR=1,
                EA="A",
                NEA="C",
                EAF=0.2,
                N=100000,
                BETA=z * se,
                SE=se,
                P=2 * norm.sf(np.abs(z)),
            )
        )
        t.loc[0, "NEA"] = "T"
        if j % 2:
            t["EA"] = "G"
            t["NEA"] = "T"
            t["BETA"] *= -1
            t["EAF"] = 0.8
        t = pd.concat([t, t.iloc[[1]]])
        t.to_csv(d / (y + ".gz"), sep="\t", index=False)
        (d / (y + ".gz.grch")).write_text("38\n")
        pd.DataFrame({"#CHROM": 1, "POS": pos[leads], "ID": ["rs" + str(i) for i in leads]}).to_csv(
            d / (y + ".clumps2"), index=False, sep="\t"
        )
        t = t.iloc[:-1].copy()
        t["Z"] = t.BETA / t.SE
        t.rename(columns=dict(EA="A1", NEA="A2"))[["SNP", "A1", "A2", "N", "Z"]].to_csv(
            d / (y + ".sumstats.gz"), sep="\t", index=False
        )
    pd.DataFrame(
        {
            "gene": ["A", "B", "C", "D"],
            "chr": 1,
            "start": pos[leads],
            "end": pos[leads] + 10,
            "build": 38,
        }
    ).to_csv(p / "genes.tsv", sep="\t", index=False)
    pd.DataFrame(
        {
            "gene": ["A", "B", "C", "D"],
            "cell_type": "T",
            "FDR_cell_manifest": 0.02,
            "specific_variance": 0.8,
        }
    ).to_csv(p / "cells.csv", index=False)
    (p / "cts").write_text("T fake_prefix\n")
    (p / "ldsc.py").write_text(
        """from pathlib import Path
import sys
out=sys.argv[sys.argv.index('--out')+1]
if '--rg' in sys.argv:
    Path(out+'.log').write_text('Summary of Genetic Correlation Results\\np1 p2 rg se z p h2_obs h2_obs_se h2_int h2_int_se gcov_int gcov_int_se\\na b .2 .1 2 .045 .1 .01 1.01 .01 .1 .1\\nAnalysis finished at fixture\\n')
elif '--h2-cts' in sys.argv:
    Path(out+'.cell_type_results.txt').write_text('Name Coefficient Coefficient_std_error Coefficient_P_value\\nT 0.2 0.1 0.02\\n')
else: raise SystemExit(1)
"""
    )


def run():
    a = np.array([0, 1200.0, 0])
    assert post(a, a)[4] > 0.999 and post(a, a[::-1].copy()[[1, 2, 0]])[3] > 0.999
    with tempfile.TemporaryDirectory() as td:
        p = Path(td)
        fixtures(p)
        args = [
            "--gwas",
            td,
            "--analysis-root",
            str(p / "results"),
            "--cores",
            "8",
            "--submit",
            "local",
            "--effect-scale",
            "logOR",
            "--genes",
            str(p / "genes.tsv"),
            "--cigma-cells",
            str(p / "cells.csv"),
            "--cts",
            str(p / "cts"),
            "--baseline-ld",
            "fake.",
            "--frq",
            "fake.",
            "--ldsc-python",
            sys.executable,
            "--ldsc-dir",
            td,
            "--chunk",
            "201",
        ]
        subprocess.run(["bash", str(root / "5c.sh"), "run"] + args, check=True)
        subprocess.run(["bash", str(root / "5c.paper.sh"), "run"] + args, check=True)
        main = p / "results/main"
        tab = pd.read_csv(main / "evidence.csv")
        mr = pd.read_csv(main / "c2_cause/mr.csv")
        assert len(tab) == 15 and (tab.rg == 0.2).all() and (tab.priority_loci == 4).all()
        assert len(mr) == 30 and (mr.n == 4).all() and (mr.beta > 0).all()
        assert np.isclose(mr.iloc[0].beta, 0.96)
        assert len(pd.read_csv(main / "c5_cell/joint_cells.csv")) == 15
        assert len(pd.read_csv(main / "c5_cell/cigma_annotation.csv")) == 60
        assert (main / "c4_connect/STATUS.txt").exists()
        # Missing instruments are not a significant or a negative result.
        (p / "cvd_cad/gwas/cvd_cad.clumps2").unlink()
        short = args + ["--Y", "cvd_afib,cvd_cad", "--no-ldsc"]
        subprocess.run(["bash", str(root / "5c.sh"), "run"] + short, check=True)
        assert pd.read_csv(main / "c2_cause/mr.csv").iloc[1].status == "no_lead_file"
        assert pd.read_csv(main / "c1_correlate/rg.csv").rg.isna().all()
        (p / "cvd_cad/gwas/cvd_cad.gz.grch").write_text("37")
        q = subprocess.run(
            ["bash", str(root / "5c.sh"), "run"] + short, capture_output=True, text=True
        )
        assert q.returncode and "Mixed builds" in q.stderr
        assert (main / "run.json").exists()
        print(
            "PASS 15 pairs, 30 directions, allele orientation, ABF, SEG and rg I/O stubs, build and skipped checks"
        )


if __name__ == "__main__":
    run()
