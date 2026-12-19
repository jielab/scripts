"""Regression tests for GWAS Catalog from a new output directory."""
import csv
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import annotation_refs
from phewas_reference import CATALOG, COLUMNS, INDEX, query
from reference_inputs import raw_files, validate_references, needed

CODE = Path(__file__).resolve().parent


class CatalogTest(unittest.TestCase):
    def test_missing_trait_uses_mapping_only_when_available(self):
        from phewas_reference import build_catalog
        import sqlite3
        from contextlib import closing
        for mapped in ("Venous thrombosis", ""):
            self.path.write_text("\t".join((*COLUMNS, "MAPPED_TRAIT")) + "\n"
                                 "rs2874964\t2874964\t\t4E-7\tGCST90693107\t37408475\t983\t" + mapped + "\n")
            index = self.d / ("mapped" if mapped else "empty")
            if mapped:
                build_catalog(self.path, index)
                with closing(sqlite3.connect(index)) as db:
                    self.assertEqual(db.execute("SELECT trait FROM hit").fetchall(), [(mapped,)])
            else:
                with self.assertRaisesRegex(ValueError, "Missing DISEASE/TRAIT"):
                    build_catalog(self.path, index)

    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix="catalog run ")
        self.addCleanup(tmp.cleanup)
        self.d = Path(tmp.name)
        self.out = self.d/"analysis/flt"
        self.env = dict(FLT_CODE=str(CODE), FLT_CONFIG=str(CODE.parent/"config"),
                        FLT_RESOURCE_DIR=str(self.d/"files/flt"), FLT_EQTL_ROOT=str(self.d/"files/eqtl"),
                        FLT_REFERENCE_FILES=" ".join(needed({"pair-phewas"}, [{"id":"edu"}])),
                        FLT_REFERENCE_CACHE=str(self.out/"tmp/references"), FLT_NATIVE=str(self.out/"native"),
                        FLT_TMP=str(self.out/"tmp"), FLT_OUT=str(self.out/"followup/edu/G738"),
                        FLT_PAIR_FLT="G738", FLT_PAIR_BRAIN="edu", FLT_FOOD_LABEL="Coffee",
                        FLT_OUTCOME_LABEL="Educational attainment")
        self.path = self.d/"files/flt"/CATALOG
        self.path.parent.mkdir(parents=True)
        self.path.write_text("\ufeff"+"\t".join(COLUMNS)+"\r\n"+
            "rs128494\t128494\tHematocrit\t2E-16\tGCST004604\t27863252\t173,039 European ancestry individuals\r\n"
            "rs100\t128494\tStanding height\t5E-7\tGCST002\t999\t1000\r\n"
            "rs1284940\t1284940\tOther\t3E-20\tGCST003\t999\t1000\r\n"
            "rs128494 x rs2\t128494\tInteraction\t2E-12\tGCST004\t999\t1000\r\n"
            "rs128494\t128494\tBoundary\t1E-5\tGCST005\t999\t1000\r\n"
            "rs9; rs12\t\tTrait in two alleles\t3E-10\tGCST006\t999\t1000\r\n",
            encoding="utf-8")

    def build(self):
        with patch.dict(os.environ, self.env):
            annotation_refs.prepare()

    def leads(self, *snps):
        native = Path(self.env["FLT_NATIVE"])
        native.mkdir(parents=True,exist_ok=True)
        (native/"leadSNPs.txt").write_text("rsID\tGenomicLocus\tchr\tpos\tp\tuniqID\n" +
            "".join(f"{s}\t1\t21\t36461960\t1e-10\tID{i}\n" for i,s in enumerate(snps)))
        query(self.env)

    def read(self, relative):
        with (self.out/relative).open(encoding="utf-8-sig") as f:
            return list(csv.DictReader(f, delimiter="\t"))

    def test_no_alternate_location_or_format(self):
        resources = raw_files(self.env)
        self.assertEqual(resources, {CATALOG:self.path})
        self.assertEqual(validate_references(resources), [])
        wrong = self.d/"files/eqtl"/CATALOG
        wrong.parent.mkdir()
        self.path.rename(wrong)
        (self.path.parent/"catalog.zip").write_text("unused")
        self.assertEqual(len(validate_references(raw_files(self.env))),1)
        with self.assertRaises(FileNotFoundError):
            self.build()

    def test_index_and_exact_queries(self):
        self.assertFalse(self.out.exists())
        self.build()
        self.assertTrue((self.out/"tmp/references"/INDEX).is_file())
        m = json.loads((self.out/"tmp/references/resources.json").read_text())[CATALOG]
        self.assertEqual(m["path"], str(self.path))
        self.assertEqual(m["index"]["retained"],4)
        self.leads("rs128494","rs12","rs13")
        hits = self.read("tmp/phewas-records/records.tsv")
        self.assertEqual(len(hits),3)
        self.assertEqual([r["trait"] for r in hits if r["query_snp"]=="rs128494"],
                         ["Hematocrit","Standing height"])
        coverage = self.read("tmp/phewas-records/coverage.tsv")
        self.assertEqual({r["query_snp"]:int(r["records_returned"]) for r in coverage},
                         {"rs128494":2, "rs12":1, "rs13":0})
        # A second preparation must reflect the current TSV and no previous records.
        self.path.write_text("\t".join(COLUMNS)+"\nrs777\t777\tHeight\t1e-8\tStudy\t42\t20\n")
        self.build()
        self.leads("rs128494")
        self.assertEqual(self.read("tmp/phewas-records/records.tsv"),[])

    def test_r_summary_with_and_without_associations(self):
        self.build()
        for snp, n in (("rs128494",2), ("rs13",0)):
            self.leads(snp)
            subprocess.run(["bash",str(CODE/"r_runtime.sh"),"--vanilla",str(CODE/"s3_3_placo_phewas.R")],
                           check=True,env=dict(os.environ,**self.env))
            hits=self.read("followup/edu/G738/03phewas/lead_phewas_results.tsv")
            self.assertEqual(len(hits), n)
            if n:
                row = next(r for r in hits if r["study_id"]=="GCST004604")
                self.assertEqual((row["trait"],row["source"],float(row["p"])),("Hematocrit","GWASCatalog",2e-16))
            cover = self.read("followup/edu/G738/03phewas/source_coverage.tsv")
            self.assertEqual(cover[0]["records_returned"], str(n))


if __name__=="__main__":
    unittest.main()
