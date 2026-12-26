"""Check BrainMeta chromosome discovery and native SMR results on small binary panels."""

# Test brain panel
import concurrent.futures
import csv
import json
import os
from pathlib import Path
import shutil
import struct
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from brain_panel import DIRECTORY, STEM, bind, prefixes, prepare, register, sparse_values

SMR = shutil.which(os.getenv("FLT_TEST_SMR", "smr"))
import brain_panel as brain_data


def write_chromosome(folder, chrom):
    prefix = folder / f"{STEM}_chr{chrom}"
    prefix.with_suffix(".epi").write_text(f"{chrom}\tprobe{chrom}\t0\t15001\tGENE{chrom}\t+\n")
    rows = [f"{chrom}\trs{chrom}00{i}\t0\t{15000+i}\tA\tG\t0.5\n" for i in range(6)]
    prefix.with_suffix(".esi").write_text("".join(rows))
    header = [3, 500, 6, 1] + [-9] * 12
    # SMR sparse type 3, one probe carrying six betas followed by their SEs.
    prefix.with_suffix(".besd").write_bytes(
        struct.pack("<16iQ3Q12I12f", *header, 12, 0, 6, 12, *range(6), *range(6),
                    .7, .11, .24, .16, .12, .18, *[.03] * 6))
    return prefix


class BrainMetaTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix="flt brain reference ")
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.folder = self.root / "eqtl" / DIRECTORY
        self.folder.mkdir(parents=True)
        self.parts = [write_chromosome(self.folder, i) for i in range(1, 23)]
        self.env = dict(FLT_EQTL_ROOT=str(self.folder.parent), FLT_REFERENCE_CACHE=str(self.root / "cache"),
                        FLT_SMR=SMR or "smr")
        register(self.env)

    def test_fixed_folder_and_incomplete_shard(self):
        self.assertEqual(prefixes(self.env["FLT_BRAINMETA"]), self.parts)
        with self.assertRaises(ValueError):
            prefixes(self.parts[0])
        with patch.object(brain_data, "fetch", side_effect=AssertionError("unexpected download")):
            brain_data.cortex(self.folder.parent)
        self.assertFalse((self.folder.parent/"brainmeta.prefix").exists())
        self.parts[12].with_suffix(".esi").write_bytes(b"")
        with self.assertRaisesRegex(ValueError, r"chr13\.esi"):
            prefixes(self.folder)

    def test_truncated_sparse_shard(self):
        path = self.parts[6].with_suffix(".besd")
        path.write_bytes(path.read_bytes()[:-4])
        with self.assertRaisesRegex(ValueError, r"chr7.besd"):
            sparse_values(self.parts[6], 1)

    def test_22_shards_and_reject_premerged_prefix(self):
        import tarfile
        with tarfile.open(self.folder.parent / (DIRECTORY + ".tar.gz"), "w:gz") as archive:
            for path in self.folder.iterdir():
                archive.add(path, arcname="data/" + path.name)
            meta = self.folder / (STEM + "_chr22.summary")
            meta.write_text("summary")
            archive.add(meta, arcname="data/" + meta.name)
        shutil.rmtree(self.folder)
        brain_data.cortex(self.folder.parent)
        self.assertEqual(len(prefixes(self.folder)),22)
        self.assertTrue(meta.is_file())
        prefix = self.root / "my_merged"
        for ext in (".besd", ".epi", ".esi"):
            shutil.copyfile(self.parts[0].with_suffix(ext), prefix.with_suffix(ext))
        env = dict(self.env, FLT_BRAINMETA=str(prefix))
        with self.assertRaises(ValueError):
            bind(env)
        register(env)
        self.assertEqual(env["FLT_BRAINMETA"], str(self.folder))

    @unittest.skipUnless(SMR, "set FLT_TEST_SMR to an installed SMR binary")
    def test_native_merge_query_fit_and_cache(self):
        self.env["FLT_CACHE"] = str(self.root / "persistent")
        with concurrent.futures.ThreadPoolExecutor(4) as pool:
            results = list(pool.map(prepare, [self.env] * 4))
        self.assertEqual(len(set(results)), 1)
        prefix = results[0]
        self.assertEqual(prefix.parent.parent, self.folder/"merged")
        self.env["FLT_CACHE"] = str(self.root / "another-analysis" / "cache")
        self.env["FLT_REFERENCE_CACHE"] = str(self.root / "fresh-run" / "references")
        with patch("brain_panel.subprocess.run", side_effect=AssertionError("unexpected remerge")):
            self.assertEqual(prepare(self.env), prefix)
        audit = json.loads((prefix.parent / "manifest.json").read_text())
        self.assertEqual(audit["total_probes"], 22)
        self.assertEqual(audit["stored_associations"], 132)
        self.assertEqual(len(audit["sources"]),22)
        def run(args, out):
            process = subprocess.run([SMR, *map(str,args), "--out", str(out)],
                                     capture_output=True,text=True,cwd=self.root)
            self.assertEqual(process.returncode,0,process.stdout+process.stderr)
        def query(panel, probe):
            out = self.root / "query"
            out.with_suffix(".txt").unlink(missing_ok=True)
            run(["--beqtl-summary",panel,"--probe",f"probe{probe}","--query","1"], out)
            return sorted(out.with_suffix(".txt").read_text().splitlines())
        for i, part in enumerate(self.parts,1):
            original = query(part,i)
            self.assertEqual(len(original),7)
            self.assertEqual(query(prefix,i), original)
        # Harmonized synthetic PLINK LD and GWAS inputs exercise the native genome-wide fit.
        import random
        rng = random.Random(7000)
        ld = self.root / "eur"
        ld.with_suffix(".fam").write_text("".join(f"F{i} I{i} 0 0 0 -9\n" for i in range(200)))
        data = bytearray([0x6c,0x1b,0x01])
        variants, gwas = [], ["SNP A1 A2 freq b se p N\n"]
        for c in range(1,23):
            shared = [rng.choice([0,1,1,2]) for _ in range(200)]
            for i in range(6):
                allele = [x if rng.random()<.5 else rng.choice([0,1,1,2]) for x in shared]
                for j in range(0,200,4):
                    data.append(sum((0,2,3)[a] << (2*k) for k,a in enumerate(allele[j:j+4])))
                variants.append(f"{c} rs{c}00{i} 0 {15000+i} A G\n")
                gwas.append(f"rs{c}00{i} A G 0.5 0.15 0.01 1e-12 5000\n")
        ld.with_suffix(".bim").write_text("".join(variants))
        ld.with_suffix(".bed").write_bytes(data)
        gw = self.root / "trait.ma"
        gw.write_text("".join(gwas))
        from smr_fit import OPTIONS
        out = self.root / "fitted"
        run(["--bfile",ld,"--gwas-summary",gw,"--beqtl-summary",prefix,*OPTIONS,"--thread-num","1"],out)
        with out.with_suffix(".smr").open() as stream:
            rows = list(csv.DictReader(stream,delimiter="\t"))
        self.assertEqual({r["probeID"] for r in rows}, {f"probe{i}" for i in range(1,23)})
        mark = prefix.with_suffix(".besd").stat().st_mtime_ns
        bind(self.env)
        self.assertEqual(self.env["FLT_BRAINMETA_CHR_DIR"],str(self.folder))
        self.assertEqual(prefix.with_suffix(".besd").stat().st_mtime_ns,mark)
        os.utime(self.parts[0].with_suffix(".epi"), None)
        self.assertNotEqual(prepare(dict(self.env,FLT_BRAINMETA=str(self.folder))),prefix)


# Exercise durability, reuse, partial tissue failure and unexpected non-QC errors.
import sys

class SMRPanelTests(unittest.TestCase):
    def test_partial_all_failed_and_retry(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            code = Path(__file__).resolve().parent
            binary = d/"smr"
            binary.write_text("""#!/usr/bin/env python3
import os, pathlib, sys
a=sys.argv
ref=pathlib.Path(a[a.index('--beqtl-summary')+1])
g=pathlib.Path(a[a.index('--gwas-summary')+1])
out=pathlib.Path(a[a.index('--out')+1]+'.smr')
with open(os.environ['CALLS'],'a') as f: print(ref.name,g.name,file=f)
rule=pathlib.Path(str(ref)+'.esi').read_text().strip()
if rule=='broken': sys.exit(11)
if g.stem=='G738' and rule=='fail':
    print('ERROR: the analysis stopped because more than 5% of the SNPs were removed by the allele frequency difference check')
    sys.exit(0)
out.write_text('probeID Gene p_SMR p_HEIDI\\np1 GENE .001 .20\\n')
""")
            binary.chmod(0o755)
            for name in ("blood","cortex"):
                for ext in ("epi","besd","esi"):(d/f"{name}.{ext}").write_text("fail" if name=="blood" else "ok")
            for ext in ("bed","bim","fam"):(d/f"ld.{ext}").write_text("ld")
            for trait in ("G738","edu"):(d/f"{trait}.ma").write_text(trait)
            env=dict(os.environ, FLT_SMR=str(binary), FLT_CODE=str(code), FLT_OUT=str(d/"out"),
                 FLT_TMP=str(d/"tmp"), FLT_CACHE=str(d/"cache"), FLT_SMR_TISSUES="eQTLGen BrainMeta_Cortex",
                 FLT_EQTLGEN=str(d/"blood"), FLT_BRAINMETA=str(d/"cortex"), FLT_PAIR_FLT="G738",
                 FLT_PAIR_BRAIN="edu", FLT_MR_LD_PREFIX=str(d/"ld"), FLT_SMR_INPUT=str(d),
                 WORKFLOW_CORES="1",FLT_PYTHON=sys.executable,CALLS=str(d/"calls"))
            def run():return subprocess.run(["bash",str(code/"s4_2_flt_smr.sh")],env=env,capture_output=True)
            result=run()
            self.assertEqual(result.returncode,0,result.stderr)
            root=d/"out/04smr"
            self.assertEqual((root/"tissues.txt").read_text().split(),["BrainMeta_Cortex"])
            with (root/"matched.tsv").open() as f: self.assertEqual(list(csv.DictReader(f,delimiter="\t"))[0]["both_bonferroni_pass"],"True")
            self.assertIn("eQTLGen\tG738\tfrequency_QC_failed",(root/"panel-status.tsv").read_text())
            self.assertEqual(run().returncode,0)
            self.assertEqual(len((d/"calls").read_text().splitlines()),4)
            (d/"cortex.esi").write_text("fail")
            self.assertEqual(run().returncode,42)
            (d/"cortex.esi").write_text("broken")
            self.assertNotIn(run().returncode,[0,42])


if __name__ == "__main__":
    unittest.main()
