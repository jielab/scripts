"""Small offline checks, no YGB files or scheduler needed."""

import os
import shutil
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from assoc import encode, encode_bcf, ranknorm, selected
from calibrate import predictor
from cohort import families
from origin import crossover
from poe import FIELDS, REF, REG, plink
from results import hit


class Checks(unittest.TestCase):
    def test_catalog(self):
        self.assertEqual(
            (len(REF), len({r["rsid"] for r in REF}), len({r["trait"] for r in REF})), (30, 25, 23)
        )
        self.assertEqual((len(FIELDS), len(REG)), (59, 24))
        self.assertTrue(all(r["trait"] in FIELDS and r["A1"] != r["A0"] for r in REF))
        for r in REF:
            if "I" in r["scan"]:
                self.assertTrue(
                    any(
                        r["chr"] == q["chr"] and int(q["start38"]) <= int(r["pos38"]) <= int(q["end38"])
                        for q in REG
                    )
                )

    def test_king_stages(self):
        from poe import jobs, resources

        o = SimpleNamespace(
            stage="king",
            from_origin=None,
            phasing=True,
            kinship=None,
            threads=4,
            king_memory_gb=96,
            memory_gb=240,
        )
        tasks = dict(jobs(o))
        blocks = [f"king.{i}.{j}" for i in range(1, 6) for j in range(i, 6)]
        self.assertEqual(list(tasks), ["chip", *blocks, "king.merge"])
        self.assertEqual(tasks["chip"], [])
        self.assertEqual(tasks["king.merge"], blocks)
        for b in blocks:
            self.assertEqual(tasks[b], ["chip"])
            self.assertEqual(resources(o, b), (24, 96))
        o.kinship = "existing.kin0"
        self.assertEqual(dict(jobs(o)), {"chip": [], "king.merge": ["chip"]})
        o.stage = "phase"
        stages = dict(jobs(o))
        self.assertEqual(len(stages), 50)
        self.assertFalse(tasks.keys() & stages.keys())
        self.assertEqual(sum(parents == [] for parents in stages.values()), 24)

    def test_king_partition(self):
        from itertools import chain, combinations, product

        from king5 import plan, split

        groups = split(range(486095))
        self.assertEqual([len(g) for g in groups.values()], [97219] * 5)
        self.assertEqual(sum(p["candidate_pairs"] for p in plan(groups)), 118143931465)
        for n in range(101, 106):
            groups = split(range(n))
            self.assertEqual(list(chain.from_iterable(groups.values())), list(range(n)))
            seen = set()
            for p in plan(groups):
                a, b = p["batch1"], p["batch2"]
                self.assertEqual(p["projection"], len(groups[a]) if a != b else 0)
                pairs = set(combinations(groups[a], 2) if a == b else product(groups[a], groups[b]))
                self.assertEqual(len(pairs), p["candidate_pairs"])
                self.assertFalse(pairs & seen)
                seen.update(pairs)
            self.assertEqual(seen, set(combinations(range(n), 2)))

    def test_king_pair_validation(self):
        from king5 import inspect_pairs

        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "test.kin0"
            header = "FID1 ID1 FID2 ID2 Kinship IBS0\n"
            groups = {"a": 1, "b": 1, "c": 2}
            job = {"batch1": 1, "batch2": 2}
            row = "a a c c 0.25 0.0\n"
            path.write_text(header + row)
            self.assertEqual(inspect_pairs(path, job, groups)[1], 1)
            for bad in (
                "c c a a 0.25 0.0",
                "b b a a 0.03 0.1",
                "x x c c 0.05 0.3",
                "c c c c 0.5 0.0",
                "b b c c nan 0.0",
                "a a b",
                "b b c c 0.04 10",
            ):
                path.write_text(header + row + bad + "\n")
                with self.assertRaises(ValueError):
                    inspect_pairs(path, job, groups)

    def test_king_log(self):
        from king5 import check_log

        job = {"n1": 21, "n2": 20, "projection": 21}
        banner = (
            "PLINK pedigrees loaded: 41 samples\nGenotype data consist of 260000 autosome SNPs\n"
            "--related\n--degree 4\n--cpus 24\n24 CPU cores are used...\n"
        )
        projection = "Only pairs between the first 21 and the last 20 individuals are inferred.\n"
        success = "No close relatives are inferred.\nKING ends at Wed Dec 30"
        self.assertTrue(check_log(banner + projection + success, job, 260000))
        for wrong in (
            banner + success,
            banner + projection,
            banner + projection + "FATAL ERROR" + success,
            banner + projection.replace("first 21", "first 20") + success,
        ):
            with self.assertRaises(ValueError):
                check_log(wrong, job, 260000)

    @unittest.skipUnless(shutil.which(os.getenv("PLINK2", "plink2")), "needs PLINK 2")
    def test_king_a1_normalization(self):
        import json

        from cohort import check_bed, king_qc
        from poe import A

        with tempfile.TemporaryDirectory() as tmp:
            w = Path(tmp)
            o = SimpleNamespace(w=w, threads=1, memory_gb=3)
            # Major ALT on odd chromosomes, minor ALT on even ones. Each
            # variant has one missing genotype. Sample count is not a multiple of four.
            demo = {str(i): (42, i % 2) for i in range(1000, 1101)}
            raw = w / "raw"
            major = w / "major"
            with (w / "input.vcf").open("w") as f:
                print("##fileformat=VCFv4.2", file=f)
                for c in A:
                    print("##contig=<ID=" + c + ",length=1000>", file=f)
                print('##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">', file=f)
                print(
                    "#CHROM",
                    "POS",
                    "ID",
                    "REF",
                    "ALT",
                    "QUAL",
                    "FILTER",
                    "INFO",
                    "FORMAT",
                    *demo,
                    sep="\t",
                    file=f,
                )
                for c in A:
                    x, y = ("1/1", "0/0") if int(c) % 2 else ("0/0", "1/1")
                    print(
                        c,
                        101,
                        "rs" + c,
                        "A",
                        "C",
                        ".",
                        "PASS",
                        ".",
                        "GT",
                        *([x] * 70 + [y] * 20 + ["0/1"] * 10 + ["./."]),
                        sep="\t",
                        file=f,
                    )
            plink(o, raw, "--vcf", w / "input.vcf", "--make-bed")
            raw.with_suffix(".fam").write_text("".join(f"{x} {x} 0 0 {2 - demo[x][1]} -9\n" for x in demo))
            self.assertEqual(check_bed(raw, demo), 22)
            with self.assertRaisesRegex(ValueError, "KING BED QC failed"):
                king_qc(o, raw, w / "check", 101, 22, raw, False)
            self.assertEqual(json.loads((w / "king.qc.json").read_text())["a1_major"], 11)
            plink(o, major, "--bfile", raw, "--maj-ref", "force", "--make-bed")
            self.assertEqual(check_bed(major, demo), 22)
            king_qc(o, major, w / "check", 101, 22, raw, True)
            q = json.loads((w / "king.qc.json").read_text())
            self.assertEqual((q["a1_major"], q["swaps_on_retry"]), (0, 11))
            # Check alleles and genotype bits changed together, 50 A1 calls / 200 alleles.
            lines = (w / "check.acount").read_text().splitlines()
            h = lines[0].split()
            self.assertTrue(
                all(
                    (int(row.split()[h.index("ALT_CTS")]), int(row.split()[h.index("OBS_CT")])) == (50, 200)
                    for row in lines[1:]
                )
            )
            bed = major.with_suffix(".bed")
            bed.write_bytes(bed.read_bytes()[:-1])
            with self.assertRaisesRegex(ValueError, "incomplete BED"):
                check_bed(major, demo)

    def test_split_jobs_and_batches(self):
        from handoff import batches
        from poe import TABLE_CHRS, A, jobs

        cs = TABLE_CHRS.split(",")
        self.assertEqual(cs, sorted({r["chr"] for r in REF}, key=int))
        p = dict(jobs(SimpleNamespace(phasing=True, stage="phase")))
        self.assertEqual(p["ready"], ["export." + c for c in A + ["X", "XY"]])
        self.assertIn("phase.XY", p["orient"])
        self.assertIn("phase.X", p["orient"])
        self.assertFalse("null" in p)
        a = dict(jobs(SimpleNamespace(phasing=False, chrs=cs)))
        self.assertEqual(len(a), 21)
        self.assertTrue(all(x.split(".")[0] in ("null", "dosage", "test") for x in a))
        self.assertEqual(
            [batches(n) for n in (1, 99999, 100000, 100001, 200000, 200001)], [1, 1, 1, 2, 2, 3]
        )

    def test_imputation_entrypoint(self):
        import subprocess as sp

        from poe import TABLE_CHRS

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            entry = root / "poe/3.impute.sh"
            (entry.parent / "f").mkdir(parents=True)
            (root / "gen").mkdir()
            base = Path(__file__).resolve().parents[1]
            for rel in ("3.impute.sh", "f/env.sh"):
                shutil.copyfile(base / rel, entry.parent / rel)
            # Capture the delegated command, never execute an installed scheduler.
            (root / "gen/impute.sh").write_text('printf "%s\\n" "$@" > "$DIR_WORK/args"\n')
            env = dict(
                os.environ,
                DIR_WORK=str(root),
                DIR_ANALYSIS=str(root / "analysis"),
                DIR_GEN=str(root / "data/gen"),
            )
            captured = root / "args"

            def invoke(*args):
                return sp.run(["bash", entry, *args], check=False, env=env, capture_output=True, text=True)

            for args in ([], ["-h"], ["--help"], ["run", "-h"]):
                reply = invoke(*args)
                self.assertEqual(reply.returncode, 0)
                self.assertIn("3.impute.sh run", reply.stdout)
                self.assertFalse(captured.exists())
            for args in (
                ["--chr", "1"],
                ["prepare"],
                ["run", "--chr", "Y"],
                ["run", "--chr", "MT"],
                ["status", "--submit", "hpc"],
            ):
                self.assertNotEqual(invoke(*args).returncode, 0)
                self.assertFalse(captured.exists())
            self.assertEqual(invoke("status").returncode, 0)
            status = captured.read_text().splitlines()
            self.assertEqual(status[0], "status")
            self.assertEqual(status[status.index("--chr") + 1], "autosome,X,XY")
            for spec in ("autosome", "table1", "X", "XY", "X,XY", "1-3,11,X"):
                self.assertEqual(invoke("run", "--chr", spec).returncode, 0)
                args = captured.read_text().splitlines()
                self.assertEqual(args[args.index("--chr") + 1], TABLE_CHRS if spec == "table1" else spec)
            self.assertEqual(invoke("run").returncode, 0)
            run = captured.read_text().splitlines()
            self.assertEqual(run[0], "run")
            for flag, value in {
                "--chr": "autosome,X,XY",
                "--batch": "100000",
                "--queue": "38",
                "--threads": "24",
                "--submit": "hpc",
                "--dir-in": root / "data/gen/ygb/38/hap.poe",
                "--dir-out": root / "data/gen/ygb/38/imp.poe",
                "--dir-work": root / "analysis/poe/3.impute",
            }.items():
                self.assertEqual(run[run.index(flag) + 1], str(value))
            self.assertTrue({"--check-hds", "--poe-release"}.issubset(run))

    def test_x_par_inheritance(self):
        from sex_phase import transmissions

        # Male X has no paternal comparison. Unknown parents never vote.
        child = np.asarray([[0, 1], [1, 0], [0, 1], [1, 0], [0, 1], [0, 0], [1, 1], [1, 1]])
        father = np.array([0, 0, 1, -1, 0, 2, 0, 0])
        mother = np.array([2, 2, 1, 0, 0, -1, 2, 0])
        hemi = np.array([False] * 6 + [True, True])
        self.assertEqual(transmissions(child, father, mother, hemi).tolist(), [0, 1, -1, 0, -2, -2, -1, -2])

    def test_sex_chromosome_release(self):
        import gzip
        import json

        import pgenlib
        from handoff import export_hap, read_hap
        from poe import table, write
        from sex_phase import phase_sex

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            o = SimpleNamespace(
                w=root / "work",
                dir_in=root / "hap.2",
                dir_king=root / "king.poe",
                dir_hap=root / "hap.poe",
                extend_sex=False,
            )
            for path in (o.w, o.dir_in, o.dir_king, o.dir_hap / "poe"):
                path.mkdir(parents=True)
            write(o.w / "eligible", ["daughter", "son", "other"])
            sex = {"father": 1, "mother": 2, "daughter": 2, "son": 1, "other": 2}
            write(o.dir_king / "chip.fam", [f"{k} {k} 0 0 {v} -9" for k, v in sex.items()])
            write(o.dir_king / "ped", ["daughter father mother", "son father mother"])
            for c in ("X", "XY"):
                prefix = o.dir_in / ("chr" + c)
                order = list(sex) if c == "X" else list(reversed(sex))
                write(prefix.with_suffix(".psam"), ["#IID SEX", *[f"{k} {sex[k]}" for k in order]])
                positions = [3000000, 4000000] if c == "X" else [10001, 2781479, 155701383, 156030895]
                write(
                    prefix.with_suffix(".pvar"),
                    ["#CHROM POS ID REF ALT", *[f"{c} {bp} v{bp} A G" for bp in positions]],
                )
                with pgenlib.PgenWriter(
                    os.fsencode(prefix.with_suffix(".pgen")),
                    len(order),
                    variant_ct=len(positions),
                    nonref_flags=False,
                    hardcall_phase_present=True,
                ) as w:
                    for j in range(len(positions)):
                        pairs = {
                            "father": [0, 0],
                            "mother": [1, 1],
                            "daughter": [1, 0] if j % 2 == 0 else [0, 1],
                            "son": [1, 1] if c == "X" else [0, 1],
                            "other": [1, 0],
                        }
                        w.append_alleles(
                            np.array([pairs[k] for k in order], np.int32).ravel(), all_phased=True
                        )
                phase_sex(o, c)
                export_hap(o, c)
                report = read_hap(o, c)
                self.assertTrue(report["phase_readback"])
                self.assertEqual(report["n"], 3)
                rows = table(o.dir_hap / f"poe/chr{c}.call.tsv")
                self.assertEqual([r["eid"] for r in rows], ["daughter", "son", "other"])
                self.assertEqual(rows[1]["ploidy"], "1" if c == "X" else "2")
                self.assertEqual(rows[1]["p_h0_mat"], "1" if c == "X" else "NA")
                self.assertEqual(rows[2]["method"], "unresolved")
                self.assertEqual(rows[0]["p_h0_mat"], "NA")
                with gzip.open(o.dir_hap / f"poe/chr{c}.transmissions.tsv.gz", "rt") as f:
                    next(f)
                    rows = [row.split() for row in f]
                self.assertEqual(
                    [r[-1] for r in rows if r[-2] == "daughter"], ["1", "0"] * (1 if c == "X" else 2)
                )
                self.assertEqual({r[0] for r in rows}, {"X"} if c == "X" else {"PAR1", "PAR2"})
                self.assertEqual(len(rows), 2 if c == "X" else 8)
                self.assertEqual(
                    json.loads((o.dir_hap / f"poe/chr{c}.json").read_text())["scope"], "typed_sites_only"
                )
            (o.dir_hap / "poe/chrXY.transmissions.tsv.gz").write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "transmissions"):
                read_hap(o, "XY")

    def test_external_release_integrity(self):
        from handoff import digest, file_set, verify_input
        from poe import dump

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            o = SimpleNamespace(
                dir_hap=root / "hap.poe",
                dir_imp=root / "imp.poe",
                typed_only=False,
            )
            call = o.dir_hap / "poe/chr7.call.tsv"
            plan = root / "work/chr7"
            finish = plan / "chr7.finished"
            for d in (o.dir_hap, o.dir_imp, finish, call.parent):
                d.mkdir(parents=True)
            (o.dir_imp / "qc").mkdir()
            call.write_text("eid\tp_h0_mat\tmethod\nA\t0\tped\nB\t1\tX\n")
            for d in [o.dir_hap, o.dir_imp]:
                for ext in (".pgen", ".pvar", ".psam"):
                    (d / ("chr7" + ext)).write_text("#IID\nA\nB\n")
            hap = file_set(o.dir_hap, "7")
            dump(o.dir_hap / "poe/chr7.json", {"n": 2, "calls": digest(call), "files": hap})
            dump(o.dir_hap / "RELEASE.json", {"id": "phase1", "king_id": "family1"})
            cfg = {
                "poe_release": {"phase_id": "phase1", "king_id": "family1"},
                "segments": ["7"],
                "batch": 100000,
                "batch_jobs": [[0]],
                "tasks": [["7", "batch001", 2]],
                "source": str(o.dir_hap),
                "output": str(o.dir_imp),
                "names": ["chr7"],
                "build": "38",
                "pilot_samples": 0,
                "check_hds": True,
                "inputs": {v[0]: v for v in hap.values()},
            }
            qc = {
                "samples": 2,
                "variants": 3,
                "verified_info_rows": 3,
                "verified_ref_alt": 3,
                "native_info_columns": ["batch001"],
                "pfile": {k: v[1:] for k, v in file_set(o.dir_imp, "7").items()},
            }
            import sys

            sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "gen/f"))
            try:
                from impute_archive import check_owner, release_path, save
            finally:
                sys.path.pop(0)
            data = o.dir_imp / "qc/chr7"
            (plan / "7/prepared").mkdir(parents=True)
            (plan / "7/batch001").mkdir()
            for f in ["7/prepared/qc.json", "7/prepared/windows.json", "7/batch001/qc.json"]:
                dump(plan / f, {"test": 1})
            (plan / "batches.tsv").write_text("batch\tn_samples\n001\t2\n")
            release_path(o.dir_imp).touch()
            check_owner(o.dir_imp, cfg, initialize=True)
            stats = {"compared": 4, "fractional_informative": 2, "confident_het": 1}
            audit = {"hds": {"stats": stats}}
            dump(plan / "config.json", cfg)
            dump(finish / "qc.json", qc)
            with self.assertRaisesRegex(ValueError, "complete 3.impute"):
                verify_input(o, "7")
            with self.assertRaisesRegex(ValueError, "HDS"):
                save(plan, cfg, qc, {"hds": {"stats": {**stats, "direction_bad": 1}}})
            self.assertFalse(data.exists())
            save(plan, cfg, qc, audit)
            save(plan, cfg, qc, audit)
            self.assertEqual(verify_input(o, "7")[0], o.dir_imp / "chr7")
            for rel in ("config.json", "qc.json", "audit.json", "batch/batch001.json"):
                prev = (data / rel).read_bytes()
                dump(data / rel, {})
                with self.assertRaises(ValueError):
                    verify_input(o, "7")
                (data / rel).write_bytes(prev)
            dump(o.dir_hap / "RELEASE.json", {"id": "phase2", "king_id": "family1"})
            with self.assertRaisesRegex(ValueError, "release"):
                verify_input(o, "7")
            dump(o.dir_hap / "RELEASE.json", {"id": "phase1", "king_id": "family1"})
            shutil.rmtree(data)
            (o.dir_imp / "chr7.psam").write_text("#IID\nB\nA\n")
            qc["pfile"] = {k: v[1:] for k, v in file_set(o.dir_imp, "7").items()}
            dump(finish / "qc.json", qc)
            save(plan, cfg, qc, audit)
            shutil.rmtree(root / "work")
            with self.assertRaisesRegex(ValueError, "ordered IID"):
                verify_input(o, "7")
            o.typed_only = True
            self.assertEqual(verify_input(o, "7")[0], o.dir_hap / "chr7")
            call.write_text(call.read_text().replace("A\t0", "A\t1"))
            with self.assertRaisesRegex(ValueError, "orientation"):
                verify_input(o, "7")

    def test_release_lifetime_and_pairing(self):
        from poe import dump
        from release import bind, claim, commit, products, verify

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            opts = SimpleNamespace(
                dir_king=root / "king.poe",
                dir_hap=root / "hap.poe",
                dir_in=root / "hap.2",
                traits=["height"],
            )
            king_id = None
            for stage, dest in (("king", opts.dir_king), ("phase", opts.dir_hap)):
                opts.stage = stage
                opts.w = root / ("1.king" if stage == "king" else "2.phase")
                opts.w.mkdir()
                dump(
                    opts.w / "run.json",
                    {
                        "stage": stage,
                        "dir_king": opts.dir_king,
                        "dir_hap": opts.dir_hap,
                        "dir_in": opts.dir_in,
                        "traits": opts.traits,
                        "code": {},
                        "sources": {},
                        "phenotypes": "phenotypes",
                        "mt_vcf": None,
                        "kinship": None,
                        "group_batch": 18000,
                        "king_id": king_id,
                    },
                )
                claim(opts)
                with self.assertRaises(ValueError):
                    verify(dest, stage)
                for name in products({"stage": stage, "kinship": None, "mt_vcf": None}):
                    path = dest / name
                    path.parent.mkdir(parents=True, exist_ok=True)
                    path.write_text("data")
                commit(opts)
                shutil.rmtree(opts.w)
                meta = verify(dest, stage)
                if stage == "king":
                    king_id = meta["id"]
            opts.stage = "run"
            bind(opts)
            self.assertEqual(opts.king_id, king_id)
            self.assertFalse(any(x.is_symlink() for x in root.rglob("*")))
            (opts.dir_hap / "poe/chr11.call.tsv").write_text("changed")
            with self.assertRaisesRegex(ValueError, "Release file changed"):
                bind(opts)

    def test_preserve_existing_genotypes(self):
        from release import claim

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            o = SimpleNamespace(stage="phase", w=root / "2.phase", dir_hap=root / "hap.poe")
            o.w.mkdir()
            o.dir_hap.mkdir()
            data = o.dir_hap / "chr1.pgen"
            data.write_text("keep me")
            with self.assertRaisesRegex(ValueError, "Preserving"):
                claim(o)
            self.assertEqual(data.read_text(), "keep me")

    def test_parent_swap(self):
        h = np.array([[1, 0], [0, 1], [0.998, 0.003], [0.85, 0.16], [1, 1], [0, 0], [np.nan, 0.3]])
        p = np.array([0.0, 0.0, 0.995, 1.0, 0.0, 1.0, 1.0])
        x = encode(h, p)
        y = encode(h, 1 - p)
        np.testing.assert_allclose(x["pat"], y["mat"])
        self.assertTrue(np.all(x["diff"][3:] == -9))
        np.testing.assert_allclose(x["diff"][:3] + y["diff"][:3], 1)
        np.testing.assert_allclose(x["pat"][:6] + x["mat"][:6], x["add"][:6])
        self.assertEqual(x["diff"][0], 1)
        self.assertEqual(x["diff"][1], 0)
        self.assertEqual(hit({"b": -0.02, "se": 0.01}, {"b": 0.03, "se": 0.01}), "B")

    def test_sibling_states(self):
        r = [(10, 20, "A", 4, "U"), (20, 32, "D", 5, "G"), (32, 50, "B", 6, "U")]
        self.assertEqual(sorted(crossover(r)), [(20, 1), (32, 0)])

    def test_truth_and_unknown(self):
        obs = [(str(i), i % 2, 5.0) for i in range(90)]
        train = {s: f for s, f, _ in obs}
        report = []
        r = list(predictor(train, obs + [("new", 1, 8)], "X", report))
        self.assertEqual(len(r), 1)
        self.assertGreaterEqual(r[0][2], 0.99)
        self.assertFalse(list(predictor(train, obs[:15] + [("new", 1, 9)], "X", [])))
        x = ranknorm(np.array([1.0, 2.0, 2.0, np.nan, 3.0]))
        self.assertAlmostEqual(x[0], -x[-1])
        self.assertEqual(x[1], x[2])
        self.assertTrue(np.isnan(x[3]))

    def test_pedigree(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            people = {f"P{i}": (45, i % 2) for i in range(120)}
            people["P1"] = (70, 1)
            people["P2"] = (70, 0)
            f = d / "kin"
            f.write_text(
                "ID1 ID2 Kinship IBS0\nP0 P1 .25 .0001\nP0 P2 .25 .0001\nP0 P3 .25 .03\nP0 P4 .03 .06\n"
            )
            info = families(SimpleNamespace(w=d), people, f)
            self.assertEqual(info["trios"], 1)
            self.assertEqual(info["degree4_edges"], 1)
            self.assertEqual((d / "ped").read_text().strip(), "P0 P1 P2")
            self.assertNotIn("P119", (d / "groups").read_text())

    def test_proxy_is_chromosome_specific(self):
        from calibrate import combine
        from cohort import COV
        from poe import A, table, write

        with tempfile.TemporaryDirectory() as tmp:
            w = Path(tmp)
            (w / "phase/X").mkdir(parents=True)
            train = ["P" + str(j) for j in range(70)]
            unknown = ["target", "unrelated", "other"]
            write(
                w / "meta.tsv",
                ["\t".join(["eid", "ancestry", *COV])]
                + ["\t".join([s, "1", *(["1"] * len(COV))]) for s in train + unknown],
            )
            for c in A:
                d = w / "phase" / c
                d.mkdir()
                write(d / "truth.tsv", (f"{s} 0 60 60 60 60 300 1" for s in train))
                write(d / "anchored", train + (["target", "other"] if c == "11" else []))
                write(d / "sib.tsv", [])
            write(w / "phase/X/x.tsv", [f"{s} 0 22" for s in train] + ["target 0 23", "other 1 23"])
            combine(SimpleNamespace(w=w, dir_king=w, mt_vcf=None))
            call = {r["eid"]: float(r["p_h0_mat"]) for r in table(w / "phase/11/call.tsv")}
            self.assertGreater(call["target"], 0.99)
            self.assertLess(call["other"], 0.01)
            self.assertNotIn("unrelated", call)
            self.assertNotIn("target", {r["eid"] for r in table(w / "phase/10/call.tsv")})
            self.assertEqual(len(table(w / "heldout.tsv")), 22)

    def test_mvs(self):
        from calibrate import mt_pairs

        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d / "pairs.tsv").write_text("eid relative group degree\nA B 0 2\nA C 1 3\n")
            v = d / "mt.vcf"
            with v.open("w") as f:
                f.write(
                    '##fileformat=VCFv4.2\n##contig=<ID=MT,length=16569>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\tD\tE\n'
                )
                for i in range(1, 301):
                    f.write(f"MT\t{i}\t.\tG\tA\t.\tPASS\t.\tGT\t1\t1\t0\t0\t0\n")
            rows = list(mt_pairs(SimpleNamespace(mt_vcf=v, w=d, dir_king=d)))
            self.assertEqual(rows, [("A", 0, "MT2", 1.0), ("A", 1, "MT3", 0.0)])

    @unittest.skipUnless(shutil.which(os.getenv("PLINK2", "plink2")), "needs PLINK 2")
    def test_hds_roundtrip(self):
        import pgenlib

        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            o = SimpleNamespace(w=d, dir_king=d, typed_only=False, scan="table1", threads=1, memory_gb=3)
            f = d / "test.vcf"
            prefix = d / "imp"
            f.write_text(
                "##fileformat=VCFv4.2\n##contig=<ID=7,length=159345973>\n"
                '##INFO=<ID=INFO,Number=1,Type=Float,Description="Quality">\n'
                '##INFO=<ID=AF,Number=A,Type=Float,Description="AF">\n'
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
                '##FORMAT=<ID=HDS,Number=2,Type=Float,Description="Phased dosage">\n'
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\tD\n"
                "7\t130376629\t7:130376629:G:A\tG\tA\t.\tPASS\tINFO=0.96;AF=0.5\tGT:HDS\t1|0:0.998,0.002\t1|0:0.998,0.002\t0|0:0,0\t0|1:0.2,0.8\n"
            )
            (d / "chip.fam").write_text("".join(f"{s} {s} 0 0 1 -9\n" for s in "ABCD"))
            plink(o, prefix, "--vcf", f, "dosage=HDS", "--make-pgen", "pvar-cols=xheader,info")
            n = selected(o, "7", prefix, d)
            self.assertEqual(n, 1)
            plink(
                o,
                d / "extract",
                "--pfile",
                prefix,
                "--export",
                "bcf",
                "id-paste=iid",
                "vcf-dosage=HDS-force",
            )
            rows = [{"eid": x, "p_h0_mat": p} for x, p in zip("DCBA", [0, 0, 1, 0])]
            self.assertEqual(encode_bcf(o, "7", d, rows, n), 1)
            with pgenlib.PgenReader(os.fsencode(d / "diff.pgen")) as pg:
                v = np.empty(4)
                pg.read_dosages(0, v)
                self.assertTrue(v[0] > 0.99 and v[1] < 0.01 and v[1] >= 0 and v[2] == v[3] == -9)


if __name__ == "__main__":
    unittest.main()
