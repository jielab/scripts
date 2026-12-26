"""Synthetic end-to-end tests. No remote data, LSF or genomic samples needed."""

import gzip
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pgenlib
import pysam

GU = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(GU / "f"))
from common import ALL, DEFAULT, LENGTH


def fixture(root, n=43, sites=160, types=24):
    rng = np.random.default_rng(3055)
    g = root / "gen"
    target = g / "ygb/38/imp"
    arc = g / "archaic/38/vcf"
    for d in (target, arc):
        d.mkdir(parents=True, exist_ok=True)
    for ref in ALL:
        d = g / "archaic/38/mask" / ref
        d.mkdir(parents=True, exist_ok=True)
        (d / "chr22.bed").write_text("22\t11999\t15000\n")
    prefix = target / "chr22"
    with prefix.with_suffix(".psam").open("w") as f:
        print("#FID\tIID\tSEX", file=f)
        for i in range(n):
            print("0", f"ID{i}", 1 + i % 2, sep="\t", file=f)
    sitepos = 1000 * np.arange(1, sites + 1)
    patterns = rng.integers(0, 2, (sites, types), dtype=np.int32)
    patterns[0] = patterns[-1] = np.arange(types) % 2
    assignments = np.arange(n * 2) % types
    gt = patterns[:, assignments] if n < 1000 else None
    shuffled = rng.permutation(sites)
    with (
        pgenlib.PgenWriter(
            os.fsencode(str(prefix) + ".pgen"), n, variant_ct=sites, hardcall_phase_present=True
        ) as w,
        prefix.with_suffix(".pvar").open("w") as f,
    ):
        print(
            '##INFO=<ID=INFO,Number=1,Type=Float,Description="INFO">\n#CHROM\tPOS\tID\tREF\tALT\tINFO',
            file=f,
        )
        for j in shuffled:
            p = sitepos[j]
            ref, alt = ("AC", "GT")[j % 2] if j % 4 < 2 else ("AG", "CT")[j % 2]
            print(22, p, f"22:{p}:{ref}:{alt}", ref, alt, "INFO=0.99", sep="\t", file=f)
            w.append_alleles(np.ascontiguousarray(patterns[j, assignments]), all_phased=True)
    vcf = arc / "chr22.vcf"
    with vcf.open("w") as f:
        print("##fileformat=VCFv4.2\n##reference=GRCh38\n##source=GU_archaic_panel", file=f)
        print(f"##contig=<ID=22,length={LENGTH['22']}>", file=f)
        for k, t in [("GT", "String"), ("SP", "Integer"), ("FT", "String")]:
            print(f'##FORMAT=<ID={k},Number=1,Type={t},Description="test">', file=f)
        print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT", *ALL, sep="\t", file=f)
        for j, p in enumerate(sitepos):
            ref, alt = ("AC", "GT")[j % 2] if j % 4 < 2 else ("AG", "CT")[j % 2]
            code = 2 if j == 2 else 1
            if j == 2:
                alt = "T," + alt
            call = []
            for k, r in enumerate(ALL):
                z = int(patterns[j, k]) * code
                value = f"{z}/{z}:PASS:1"
                if j == 3 and k == 0:
                    value = "./.:.:0"
                if j == 4 and k == 0:
                    value = "0/0:LowQual:1"
                call.append(value)
            print(22, p, ".", ref, alt, ".", "PASS", ".", "GT:FT:SP", *call, sep="\t", file=f)
    pysam.tabix_index(str(vcf), preset="vcf", force=True)
    cojo = root / "bald0.jma.cojo2"
    cojo.write_text(
        "Chr SNP bp refA bJ pJ\n22 22:1000:A:C 1000 C -0.9 5e-10\n22 rs99 3000 A 1 0.2\n22 22:1:A:C 2 A 1 0.5\n"
    )
    if n < 1000:
        folder = g / "1kg/38"
        folder.mkdir(parents=True)
        (folder / "pfile").symlink_to(target)
        (folder / "samples.txt").write_text(
            "sample pop super_pop gender\n"
            + "".join(
                f"ID{i} {'GBR' if i % 2 else 'FIN'} EUR {'female' if i % 2 else 'male'}\n"
                for i in range(n)
            )
        )
        for k, ref in enumerate(ALL):
            with (root / (ref + ".gt")).open("w") as f:
                print("chrom", "pos", "ref", "alt", ref, *[f"ID{i}" for i in range(n)], sep="\t", file=f)
                for j, p in enumerate(sitepos):
                    if k == 0 and j in (3, 4):
                        continue
                    a, b = ("AC", "GT")[j % 2] if j % 4 < 2 else ("AG", "CT")[j % 2]
                    print(22, p, a, b, 2 * patterns[j, k], *gt[j].reshape(-1, 2).sum(1), sep="\t", file=f)
    return cojo


def run(root, *args, fail=False):
    env = dict(
        os.environ,
        GU_REF_ROOT=str(root / "gen"),
        GU_ANALYSIS_BASE=str(root / "out"),
        GU_PYTHON=sys.executable,
        IBDMIX_MASK_DIR38=str(root / "gen/archaic/38/mask"),
    )
    cmd = [str(GU / "gu.sh"), *map(str, args), "--chr", "22", "--submit", "local", "--cores", "2"]
    r = subprocess.run(cmd, env=env)
    assert (r.returncode != 0) == fail, cmd


def oracle(root):
    src = GU / "IBDmix"
    exe = root / "ref"
    subprocess.run(
        [
            os.getenv("CXX", "g++"),
            "-std=c++17",
            "-O2",
            "-I" + str(src / "include"),
            str(GU / "tests/gu_reference.cc"),
            *map(str, (src / "src").glob("*.cc")),
            "-o",
            str(exe),
        ],
        check=True,
    )
    ib = root / "out/ibdmix/38/ygb"
    count = 0
    for ref in DEFAULT:
        mask = root / "gen/archaic/38/mask" / ref / "chr22.bed"
        actual = gzip.open(ib / "raw" / f"chr22.{ref}.txt.gz", "rt").read().splitlines()
        exp = subprocess.check_output([exe, root / (ref + ".gt"), mask], text=True).splitlines()
        assert sorted(exp) == sorted(actual), (ref, len(exp), len(actual), set(exp) ^ set(actual))
        count += len(actual) - 1
    assert count > 0
    print("PASS upstream text reader vs batched binary:", count, "native segments, all fields identical")


def test(root):
    cojo = fixture(root)
    ib = ("ibdmix", "--target", "ygb", "--batch-size", "11", "--require-masks")
    run(root, *ib)
    oracle(root)
    run(root, *ib)
    run(root, "ibdmix", "--target", "1kg")
    assert len(list((root / "out/ibdmix/38/1kg/raw").glob("*.gz"))) == 10
    pt = (
        "phyml",
        "--target",
        "ygb",
        "--loci",
        cojo,
        "--method",
        os.getenv("GU_TEST_METHODS", "fasttree"),
    )
    run(root, *pt)
    out = root / "out/phyml/38/ygb" / cojo.name
    stats = json.loads((out / "loci/chr22_1000_row1/result.json").read_text())
    assert (
        stats["status"] == "ok" and stats["increasing_allele"] == "A" and stats["retained_copies"] == 86
    )
    assert stats["tree_copies"] == 86 and stats["unique_types"] == 24
    assert "exact COJO" in (out / "summary.tsv").read_text()
    run(
        root, "phyml", "--target", "1kg", "--loci", cojo, "--max-modern-tips", "12", "--plot-phy", "FALSE"
    )
    env = dict(
        os.environ,
        GU_REF_ROOT=str(root / "gen"),
        GU_ANALYSIS_BASE=str(root / "out"),
        GU_PYTHON=sys.executable,
    )
    subprocess.run([GU / "gu.paper.sh", "run", "--loci", cojo], env=env, check=True)
    pages = list((root / "out/paper/38").glob("*.html"))
    assert len(pages) == 1 and len(list(pages[0].parent.glob("*.tsv"))) == 4
    html = pages[0].read_text()
    assert "YGB" in html and "1KG" in html and "ID0" not in html
    print("PASS GRCh38 combined report")
    run(root, *pt, "--grch", "37", fail=True)
    print("PASS GRCh38 YGB, 1KG, original COJO, phase, resume, masks, skipped leads, build rejection")


def test_scale(root):
    cojo = fixture(root, n=487410, sites=72, types=12288)
    run(root, "ibdmix", "--target", "ygb", "--require-masks", "--archaic-gen", "Altai,Chagyr")
    plan = json.loads((root / "out/ibdmix/38/ygb/plan.json").read_text())
    assert list(plan["batch_n"]["22"].values()) == [10000] * 48 + [7410]
    run(root, "phyml", "--target", "ygb", "--loci", cojo, "--max-modern-tips", "64")
    loc = root / "out/phyml/38/ygb" / cojo.name / "loci/chr22_1000_row1"
    stats = json.loads((loc / "result.json").read_text())
    assert stats["status"] == "ok" and stats["tree_modern_types"] == 64
    assert stats["retained_copies"] == 974820 and stats["unique_types"] == 12288
    with gzip.open(loc / "copies.tsv.gz", "rt") as f:
        assert sum(1 for line in f) == 974821
    print("PASS 487410 samples, 49 batches, 974820 copies, 12288 unique types, 64 modern tips")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as d:
        (test_scale if "--full-size" in sys.argv else test)(Path(d))
