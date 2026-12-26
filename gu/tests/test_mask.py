"""Synthetic public mask migration and scoring test. Takes about 1 GB of RAM."""

import gzip, hashlib, json, os, shutil, subprocess, sys, tempfile
from pathlib import Path
import numpy as np
import pysam
from test_genome import GU, fixture, DEFAULT
import masks as m
import ibd


def run(env, *args, ok=True):
    cmd = [
        str(GU / "gu.sh"),
        *map(str, args),
        "--chr",
        "22",
        "--submit",
        env.get("MASK_TEST_SUBMIT", "local"),
    ]
    if env.get("MASK_TEST_SUBMIT") == "hpc":
        cmd += ["--wait", "TRUE"]
    r = subprocess.run(cmd, env=env)
    assert (r.returncode == 0) == ok, cmd


def bed(path, s):
    path.parent.mkdir(parents=True, exist_ok=True)
    with (gzip.open if path.suffix in (".bgz", ".gz") else open)(path, "wt") as f:
        f.write(s)


def exercise(tmp):
    fixture(tmp)
    g = tmp / "gen"
    masks = g / "archaic/38/mask"
    shutil.rmtree(masks)
    env = dict(
        os.environ,
        GU_REF_ROOT=str(g),
        GU_ANALYSIS_BASE=str(tmp / "out"),
        GU_PYTHON=sys.executable,
        PYTHON_BIN=sys.executable,
        GU_SOFT=str(tmp / "software"),
        GU_FILES_ROOT=str(tmp / "files"),
        IBDMIX_AXT_DIR=str(tmp / "axt"),
    )
    for name in [
        "IBDMIX_MASK_ROOT",
        "GU_MASK_CHAIN",
        "IMP_FASTA37",
        "IMP_FASTA38",
        "IBDMIX_REFERENCE_FASTA",
        "IBDMIX_RUNTIME",
    ]:
        env.pop(name, None)
    run(env, "ibdmix", "plan", "--target", "ygb", ok=False)
    n, k = m.LEN37["22"], m.LENGTH["22"]
    chain = tmp / "files/liftOver/hg19ToHg38.over.chain.gz"
    bed(chain, f"chain 1 chr22 {n} + 0 200000 chr22 {k} + 0 200002 1\n11999 0 2\n188001\n")
    bed(
        tmp / "software/ibdmix/j.cell.2020.01.012-workflow/abridged_variants.gz",
        "chr1 3 C G\nchr22 6999 A C\n",
    )
    old = g / "archaic/37/mask"
    for ref in DEFAULT:
        path = old / (m.MINIMAL_MASK_NAMES.get(ref) or m.published_mask_name(ref, "22"))
        bed(path, "22\t0\t190000\n")
    bed(old / "common/genomicSuperDups.txt.gz", "1\tchr22\t8999\t9000\n")
    bed(old / "common/1kg.strict_mask.autosomes.bed", "chr22\t0\t180000\n")
    for sp in ("panTro2", "ponAbe2", "rheMac2"):
        d = tmp / "axt" / ("vs" + sp[0].upper() + sp[1:])
        p = d / f"chr22.hg19.{sp}.synNet.axt.gz"
        bed(p, "1 chr22 6999 7000 chr22 1 2 + 100\nAA\nAG\n\n")
        (d / "md5sum.txt").write_text(hashlib.md5(p.read_bytes()).hexdigest() + "  " + p.name + "\n")
    for build, size in (("37", n), ("38", k)):
        fa = g / "1hgp" / build / f"GRCH{build}.fasta"
        fa.parent.mkdir(parents=True)
        seq = bytearray(b"A" * size)
        if build == "38":
            seq[9999:10001] = b"CG"
            seq[10999] = ord("N")
        with fa.open("wb") as out:
            out.write(b">chr22\n")
            for i in range(0, len(seq), 65536):
                out.write(seq[i : i + 65536] + b"\n")
        del seq
        pysam.faidx(str(fa))
    run(env, "mask", "check")
    run(env, "mask", "run")
    # Verify, plan and score with the original resources physically absent.
    shutil.rmtree(old.parent)
    for d in (tmp / "files", tmp / "software", tmp / "axt", g / "1hgp"):
        shutil.rmtree(d)
    run(env, "mask", "verify")
    path = masks / "chr22/Altai.exclude.bed.gz"
    assert ibd.bed(path, "22").tolist() == [
        [6998, 7000],
        [8999, 9000],
        [9999, 10001],
        [10999, 11000],
        [11999, 12001],
        [180002, k],
    ]
    run(env, "ibdmix", "plan", "--target", "ygb", "--archaic-gen", "Altai.2013,Denisova.2013")
    run(env, "ibdmix", "plan", "--target", "ygb", "--archaic-gen", "Goyet", ok=False)
    pvar = g / "ygb/38/imp/chr22.pvar"
    pvar.write_text(
        pvar.read_text().replace("22\t14000\t22:14000:G:T\tG\tT\t", "22\t14005\tins\tG\tGT\t")
    )
    assert "ins\t" in pvar.read_text()
    # Replace a single record with a deletion flanking the SNV at position 13000.
    pvar.write_text(pvar.read_text().replace("22\t14005\tins\tG\tGT\t", "22\t12994\tdel\tGT\tG\t"))
    run(env, "ibdmix", "--target", "ygb", "--cores", "2")
    d = tmp / "out/ibdmix/38/ygb/work/chr22/prepare"
    q = json.loads((d / "prepare.json").read_text())
    assert q["modern_indel_flank_shared_snvs"] == 1
    assert set(q["masked"].values()) == {6}, q
    # Corruption of one byte with identical file size must be detected.
    b = path.read_bytes()
    path.write_bytes(b[:-1] + b"X")
    run(env, "mask", "verify", ok=False)


def edges(tmp):
    rng = np.random.default_rng(30)
    for n in (1, 2, 3, 31, 100, 101, 4_000_012):
        a = rng.integers(0, 2, min(n, 200), dtype=np.uint8).astype(bool)
        if n > 200:
            a = np.r_[a, np.zeros(n - 200, bool)]
            a[-1] = True
        p = tmp / "test.gz"
        m.write_exclusion(p, "22", a)
        r = np.ones_like(a)
        for x, y in ibd.bed(p, "22"):
            r[x:y] = False
        assert np.array_equal(r, a)
    chain = tmp / "tiny.chain"
    chain.write_text(
        "chain 1 chr22 10 + 0 5 chr22 12 - 0 5 1\n5\n\nchain 3 chr2 10 + 0 1 chr22 12 + 9 10 3\n1\n\nchain 2 chr22 10 + 1 2 chr3 20 + 0 1 4\n1\n"
    )
    blocks = m.chain_blocks(chain, "22", 10, 12)
    assert list(m.project(np.arange(1, 11), blocks, 12)) == [0, 0, 0, 0, 0, 0, 0, 5, 4, 0, 0, 1]
    print("PASS BED0 edges, gap, reverse strand, overlapping source and destination")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as d:
        edges(Path(d))
        exercise(Path(d))
    print("PASS source masks to GRCh38 to IBDmix without any GRCh37 resources")
