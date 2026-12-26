"""Run with test_impute.py in a Python environment with pysam, pgenlib and bcftools."""
import gzip
import json
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from test_impute import bcf, imp, fixture, pysam, write_order
import impute_info as ref
import impute_info as quality


class ImputeInfoTest(unittest.TestCase):
    def test_score_block_boundaries(self):
        path = self.root / "scores"
        path.write_bytes(b"".join(quality.ROW.pack(i, .25) for i in range(1, 16500)))
        self.assertEqual(list(quality.scores(path, 13, 16498)),
                         [(i, .25) for i in range(13, 16499)])
        self.assertEqual(list(quality.scores(path, 16500, 16501)), [])
        with path.open("ab") as f:
            f.write(b"x")
        with self.assertRaisesRegex(ValueError, "Truncated"):
            list(quality.scores(path, 16498, 16500))

    def test_parallel_x_matches_serial(self):
        ready = self.root / "X" / "prepared"
        ready.mkdir(parents=True)
        positions = list(range(3000000, 3000170, 10))
        write_order(ready, positions)
        (ready / "qc.json").write_text(json.dumps({"retained_panel": len(positions)}))
        tasks = [("X", "female", "diploid"), ("X", "male", "male")]
        files = []
        for _, name, kind in tasks:
            folder = self.root / "X" / name
            folder.mkdir()
            path = folder / "result.bcf"
            calls = [[-1 if i == 7 else i % 3] for i in range(len(positions))]
            bcf(path, [name], calls, chrom="chrX", start=positions[0], haploid=kind == "male")
            (folder / "qc.json").write_text("{}")
            files.append(path)
        outputs = []
        for workers in (1, 2):
            dest = self.root / str(workers)
            dest.mkdir()
            imp.write_ids(dest / "ids", ["M", "F"])
            c = dict(tasks=tasks, threads=8, memory_gb=16, merge_workers=workers)
            target = dest / "X.bcf"
            tables = imp.merge_segment(self.root, c, "X", files, dest, ["male", "female"],
                                       ["M", "F"], dest / "ids", target)
            self.assertEqual(len(tables), 1 if workers == 1 else 8)
            self.assertEqual(imp.index(target), len(positions))
            with pysam.VariantFile(target) as src:
                self.assertEqual(list(src.header.samples), ["M", "F"])
                records = list(src)
                self.assertEqual([r.pos for r in records], positions)
                self.assertEqual(records[0].info["NHAP"], 3)
                self.assertEqual(records[7].info["NHAP"], 0)
                outputs.append(([str(r) for r in records],
                                b"".join(gzip.decompress(p.read_bytes()) for p in tables)))
        self.assertEqual(*outputs)

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def panel(self, dest, loci):
        dest.parent.mkdir(exist_ok=True, parents=True)
        h = pysam.VariantHeader()
        h.contigs.add("chrX", length=154259566)
        h.info.add("AC","A","Integer","Count")
        h.info.add("AN",1,"Integer","Number")
        h.formats.add("GT",1,"String","Genotypes")
        for i in range(2504):
            h.add_sample(f"p{i}")
        mode = "wb" if dest.name.endswith("bcf.gz") else "wz"
        with pysam.VariantFile(dest,mode,header=h) as out:
            for pos in loci:
                r = h.new_record(contig="chrX", start=pos-1, alleles=("A","G"))
                r.samples[0]["GT"] = (1,0)
                r.info["AC"], r.info["AN"] = (1,), 2
                out.write(r)
        subprocess.run(["bcftools","index",dest],check=True)
        return dest

    def map(self, seg):
        p = ref.map_candidates(self.root,seg)[0]
        p.parent.mkdir(exist_ok=True, parents=True)
        start = dict(PAR1=12001,PAR2=153925834,X=3000000)[seg]
        with gzip.open(p,"wt") as f:
            f.write(f"pos cM/Mb cM\n{start} 0.5 0\n{start+1000} 0 1\n")
        return str(p)

    def test_single_physical_x_or_split_preserve_original(self):
        x = self.panel(self.root/"vcf/chrX.vcf.bgz",[12001,5000000,154000000])
        ms = {s:self.map(s) for s in ("PAR1","PAR2")}
        self.assertEqual(ref.choose_reference(self.root,"XY"),(x,ms))
        m = self.map("X")
        self.assertEqual(ref.choose_reference(self.root,"X"),(x,{"X":m}))
        xy = self.panel(self.root/"vcf/chrXY.vcf.bgz",[12001,154000000])
        self.assertEqual(ref.choose_reference(self.root,"XY")[0],xy)
        old = dict(panel=str(x),maps=ms)
        self.assertEqual(ref.choose_reference(self.root,"XY",old),(x,ms))

    def test_incomplete_par_uses_raw(self):
        self.panel(self.root/"vcf/chrX.vcf.bgz",[12001,5000000])
        ms = {s:self.map(s) for s in ("PAR1","PAR2")}
        with self.assertRaisesRegex(ValueError,"PAR2"):
            ref.choose_reference(self.root,"XY")
        raw = self.panel(self.root/"raw"/ref.PANEL,[12001,5000000,154000000])
        self.assertEqual(ref.choose_reference(self.root,"XY"),(raw,ms))

    def test_nonpar_without_par_genotypes_fails(self):
        self.panel(self.root/"vcf/chrX.vcf.bgz",[5000000])
        self.map("PAR1")
        self.map("PAR2")
        with self.assertRaisesRegex(ValueError,"need both PARs"):
            ref.choose_reference(self.root,"XY")

    def test_grch38_maps_never_masquerade_as_chm13(self):
        p = self.root/"recomb_maps/grch38/chrPAR2.beagle.gmap.gz"
        p.parent.mkdir(parents=True)
        p.write_bytes(b"do not use")
        with self.assertRaisesRegex(FileNotFoundError,"Missing CHM13 map"):
            ref.map_for(self.root,"PAR2")
        with patch.dict("os.environ", {"LSB_JOBID":"123"}), patch.object(ref.urllib.request,"urlopen") as fetch:
            with self.assertRaisesRegex(RuntimeError,"login node"):
                ref.map_for(self.root,"PAR2",fetch=True)
            fetch.assert_not_called()
        with gzip.open(p, "wt") as f:
            f.write("pos cM/Mb cM\n155710000 1 0\n155720000 0 1\n")
        with self.assertRaisesRegex(ValueError,"outside native"):
            ref.validate_map(p, "PAR2")

    def test_zero_all_missing_and_extreme_allele_frequencies(self):
        self.assertEqual(quality.pooled(0,20,0),(None,0.,20))
        self.assertEqual(quality.pooled(20,0,0),(None,1.,20))
        self.assertEqual(quality.pooled(None,None,None),(None,None,0))
        self.assertEqual(quality.pooled(1,2,0),(1.,1/3,3))
        for a,r in [(1e-5,976260),(976260,1e-5)]:
            self.assertAlmostEqual(quality.pooled(a,r,9.9999e-6)[0], 1e-5,places=7)
        with self.assertRaises(ValueError):
            quality.pooled(1,1,1)

    def test_native_scores_missing_and_corruption(self):
        base,c = fixture(self.root)
        names=quality.labels(c,"1")
        d=self.root/"out"
        d.mkdir()
        for i,b in enumerate(names):
            batch=base/"1"/b
            with pysam.VariantFile(batch/"result.bcf") as src:
                writer=quality.BatchScores(batch)
                for j,rec in enumerate(src):
                    rec.info["INFO"] = None if i==0 and j==2 else (.25+i/2)
                    writer.add(rec)
                (batch/"qc.json").write_text(json.dumps(writer.close()))
        files=quality.inputs(base,c,"1",d)
        rows=list(quality.scores(files[0],20,40))
        self.assertEqual(rows,[(20,.25),(30,None),(40,.25)])
        self.assertEqual(list(quality.scores(files[1],30,30)),[(30,.75)])
        files[0].write_bytes(b"x"*files[0].stat().st_size)
        with self.assertRaisesRegex(ValueError,"Corrupt batch"):
            quality.inputs(base,c,"1",d)
        self.assertTrue((base/"1"/names[0]/"result.bcf").exists())

    def test_no_cleanup_without_verified_info(self):
        base,c=fixture(self.root)
        target=base/"chr1.finished"
        target.mkdir()
        (target/"qc.json").write_text('{"variants":7}')
        with self.assertRaisesRegex(ValueError,"no verified INFO"):
            imp.publish(base,c,"chr1")
        for s,b,_ in c["tasks"]:
            self.assertTrue((base/s/b/"result.bcf").is_file())
        with self.assertRaisesRegex(ValueError,"lacks"):
            quality.check_header(pysam.VariantHeader())

    def test_single_batch_and_legacy_publication_guards(self):
        base,c=fixture(self.root)
        c["tasks"]=c["tasks"][:1]
        batch = base/"1"/c["tasks"][0][1]
        dest=self.root/"single"
        dest.mkdir()
        (dest/"ordered").write_text("A\nB\n")
        imp.merge_segment(base,c,"1",[batch/"result.bcf"],dest,["s1","s3"],
                          ["A","B"],dest/"ordered",dest/"chr1.bcf")
        self.assertEqual(imp.index(dest/"chr1.bcf"),7)
        with pysam.VariantFile(dest/"chr1.bcf") as merged:
            first=next(merged)
            self.assertAlmostEqual(first.info["IMP5_BATCH"][0], .85, places=6)
            self.assertEqual(first.info["NHAP"],4)
        (base/"chr1.published.json").write_text('{"anything":[]}')
        with self.assertRaisesRegex(ValueError,"legacy release"):
            imp.published(base,"chr1")


if __name__ == "__main__":
    unittest.main()
