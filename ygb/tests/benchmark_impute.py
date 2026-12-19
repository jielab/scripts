"""Optional synthetic BCF postprocessing benchmark. No private input files."""

import gzip
import hashlib
import os
from pathlib import Path
import struct
import subprocess as sp
import sys
import tempfile
import time

import numpy as np
import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "f"))
from imputation import index, pipe
from impute_order import OrderedBatch, write_order


if __name__ == "__main__":
    n = 10000
    m = 2300
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        os.chdir(d)
        ids = [f"s{i + 1}" for i in range(n)]
        (d / "grch38.bcf.fai").write_text("chr1\t5000000\t0\t30\t31\n")
        h = pysam.VariantHeader()
        h.contigs.add("chr1", length=4500000)
        for name, t, k in [("GT", "String", 1), ("AP", "Float", 2), ("DS", "Float", 1)]:
            h.formats.add(name, k, t, "test")
        h.info.add("INFO", 1, "Float", "info score")
        h.add_samples(ids)
        rng = np.random.default_rng(101)
        coords = list(range(2000, 2000 + 10 * m, 10))
        for j in range(160, m, 300):
            coords[j - 65 : j + 65] = coords[j : j + 65] + coords[j - 65 : j]
        templates = []
        for i in range(12):
            v = h.new_record(contig="chr1", start=i * 10 + 9, alleles=["G", "A"])
            v.info["INFO"] = 0.95
            for s in ids:
                a, b = (rng.random(2) < (0.001 + i * 0.03)).astype(int)
                p, q = np.round(
                    np.where([a, b], 1 - rng.exponential(0.01, 2), rng.exponential(0.01, 2)), 3
                ).clip(0, 1)
                gt = v.samples[s]
                gt["GT"] = (a, b)
                gt.phased = True
                gt["AP"] = (p, q)
                gt["DS"] = p + q
            templates.append(v)
        with pysam.VariantFile("native.bcf", "wb", header=h, threads=8) as f:
            for i in range(m):
                v = templates[i % 12]
                v.pos = i * 10 + 10
                v.id = f"{coords[i]}@orig"
                f.write(v)
        index("native.bcf")
        print("native:", n, m, Path("native.bcf").stat().st_size)

        def reference():
            for i in range(m):
                r = templates[i % 12]
                r.pos = i * 10 + 10
                r.id = f"{coords[i]}@orig"
                yield r

        write_order(d, coords)

        def new():
            with OrderedBatch(d, d, d, "chr1", ids, dict(threads=20, memory_gb=4)) as s:
                os.link("native.bcf", "temp.bcf")
                os.link("native.bcf.csi", "temp.bcf.csi")
                s.add(d / "temp.bcf", reference())
            assert index("result.bcf", 20) == m

        def old():
            with (
                pysam.VariantFile("native.bcf") as src,
                pysam.VariantFile("converted.bcf", "wb", header=src.header) as out,
            ):
                for rec, r in zip(src, reference(), strict=True):
                    assert rec.pos == r.pos and rec.alleles == r.alleles
                    p = r.id.split("@")[0]
                    rec.pos = int(p)
                    rec.id = f"chr1:{p}:{rec.ref}:{rec.alts[0]}"
                    out.write(rec)
            sp.run(["bcftools", "concat", "--naive", "-o", "all.bcf", "converted.bcf"], check=True)
            pipe(
                [
                    ["bcftools", "reheader", "-f", "grch38.bcf.fai", "all.bcf"],
                    ["bcftools", "sort", "-m", "512M", "-T", "sort", "-Ob"],
                ],
                "old.bcf",
            )
            assert index("old.bcf") == m

        for func in (old, new):
            t = time.monotonic()
            func()
            print(func.__name__, time.monotonic() - t)
        with pysam.VariantFile("old.bcf") as a, pysam.VariantFile("result.bcf") as b:
            for i, (x, y) in enumerate(zip(a, b, strict=True)):
                assert x.pos == y.pos and x.id == y.id and x.alleles == y.alleles
                for sample in ("s1", "s5020", "s10000"):
                    assert (
                        dict(x.samples[sample]) == dict(y.samples[sample])
                        and y.samples[sample].phased == x.samples[sample].phased
                    )
        for path in ["result.bcf", "old.bcf"]:
            print(path, Path(path).stat().st_size)

        def records(p):
            h = hashlib.sha256()
            with gzip.open(p, "rb") as f:
                assert f.read(5) == b"BCF\x02\x02"
                length = struct.unpack("<I", f.read(4))[0]
                f.read(length)
                while chunk := f.read(1048576):
                    h.update(chunk)
            return h.hexdigest()

        print("SHA-256 after BCF header", records("old.bcf"), records("result.bcf"))
        assert records("old.bcf") == records("result.bcf")
        print("OK")
