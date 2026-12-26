"""Synthetic input checks for the shared QTL tree and education components."""

# Test layout
import csv
import gzip
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import pandas as pd
from provenance import component_paths, selected_components
from gwas_inputs import outcomes, inspect_gwas
from check_ready import gwas_audit
from phewas_reference import raw_files, needed, validate_references, FDR, TISSUES, PAIR_SUFFIX
from native_annotation import map_genes
from molecular_inputs import build, VARIANT
import annotation_refs
from phewas_reference import CATALOG, COLUMNS

CONFIG=Path(__file__).resolve().parents[1]/"config"


def write(path, text):
    path.parent.mkdir(parents=True,exist_ok=True)
    if path.suffix == ".gz":
        with gzip.open(path, "wt") as f:
            f.write(text)
    else:
        path.write_text(text)


def gwas(path, n="30000", beta=".1"):
    write(path, "SNP\tCHR\tPOS\tEA\tNEA\tEAF\tN\tBETA\tSE\tP\tLOG10P\n" +
          f"rs4001\t1\t2501\tA\tG\t0.23\t{n}\t{beta}\t.05\t0.045\t1.3468\n")


def reference_data(env):
    paths = raw_files(env)
    for k,p in paths.items():
        if k == CATALOG:
            text = "\t".join(COLUMNS)+"\nrs128494\t128494\tHematocrit\t2E-16\tGCST004604\t27863252\t173,039 European ancestry individuals\n"
        elif k == "tpm.gct":
            text = "#1.2\n1\t54\nName\tDescription\t" + "\t".join(f"s{i}" for i in range(54))
            text += "\nENSG1.1\tNEGR1" + "\t1"*54 + "\n"
        elif k == "sample-attributes.tsv":
            text = "SAMPID\tSMTS\tSMTSD\n" + "".join(f"s{i}\tg{i%30}\tt{i}\n" for i in range(54))
        elif k == "gtex-variants.tsv":
            text = f"variant_id\trs_id_dbSNP151_GRCh38p7\n{VARIANT}\trs1620977\n"
        elif k == FDR:
            text = "SNP\tGene\tFDR\nrs1620977\tENSG1.1\t0.05\nrs123\tENSG1.1\t0.051\n"
        elif k.endswith(PAIR_SUFFIX):
            text = "variant_id\tgene_id\tslope\tpval_nominal\n" + VARIANT + "\tENSG1.1\t0.14\t0.00001\n"
        elif k == "gencode.gtf.gz":
            text = 'chr1\tref\tgene\t72263400\t72263789\t.\t+\t.\tgene_id "ENSG1.1"; gene_name "NEGR1"; gene_type "protein_coding";\n'
        else:
            text = "set\tNA\tNEGR1\n"
        write(p,text)
    return paths


class LayoutTests(unittest.TestCase):
    def setUp(self):
        temp=tempfile.TemporaryDirectory(prefix="flt test ")
        self.addCleanup(temp.cleanup)
        self.d=Path(temp.name)
        self.env=dict(FLT_RESOURCE_DIR=str(self.d/"files/flt"), FLT_EQTL_ROOT=str(self.d/"files/eqtl"),
                      FLT_REFERENCE_FILES=" ".join(needed({"pair-annotation"},[{"id":"edu"}])),
                      FLT_OUT=str(self.d/"run"), FLT_REFERENCE_CACHE=str(self.d/"cache"),
                      FLT_CONFIG=str(CONFIG), FLT_GWAS=str(self.d/"data/gwas"), FLT_PANEL="available",
                      FLT_GWAS_Y="edu", FLT_ADJUST=str(CONFIG/"no-adjustments.tsv"),
                      FLT_REQUIRE_COMPONENTS="1",FLT_TRAITS=str(self.d/"traits.tsv"))
        (self.d/"run").mkdir()
        write(self.d/"traits.tsv","gwas_id\nG738\n")
        gwas(self.d/"data/gwas/flt/common/G738/gwas/G738.gz")

    def test_aliases_auto_panel_and_override(self):
        for folder in ("main", "other"):
            env=dict(self.env)
            root=self.d/"data/gwas"/folder/"common"
            if folder != "main":env["FLT_OUTCOME_COMMON"]=str(root)
            for k in ("edu","eduYcog","eduNcog"):
                gwas(root/k/"gwas"/(k+".gz"))
            self.assertEqual([r["id"] for r in outcomes(dict(env,FLT_GWAS_Y=""))],["edu"])
            gwas_audit(env, self.d/"audit.tsv")
            with (self.d/"audit.tsv").open() as f:
                rows={r["id"]:r for r in csv.DictReader(f,delimiter="\t")}
            for name,k in (("Cog","eduYcog"),("NonCog","eduNcog")):
                self.assertEqual(rows[name]["release_id"],k)
                self.assertEqual(Path(rows[name]["path"]),root/k/"gwas"/(k+".gz"))

    def test_component_rejections(self):
        paths=component_paths(self.env)
        with self.assertRaises(FileNotFoundError):
            selected_components(self.env)
        self.assertFalse(selected_components(dict(self.env,FLT_REQUIRE_COMPONENTS="0")))
        gwas(paths["Cog"],"NA")
        with self.assertRaises(FileNotFoundError):
            selected_components(dict(self.env,FLT_REQUIRE_COMPONENTS="0"))
        with self.assertRaisesRegex(ValueError,"positive N"):
            inspect_gwas(self.env["FLT_GWAS"],"edu","Cog")
        gwas(paths["NonCog"])
        Path(str(paths["NonCog"])+".grch").write_text("37\n")
        with self.assertRaisesRegex(ValueError,"GRCh38"):
            inspect_gwas(self.env["FLT_GWAS"],"edu","NonCog")

    def test_extracted_gtex_and_fdr(self):
        paths=reference_data(self.env)
        self.assertEqual(validate_references(paths),[])
        with patch.dict(os.environ,self.env):
            annotation_refs.prepare()
            build(self.env)
            out=Path(self.env["FLT_OUT"])
            cache=Path(self.env["FLT_REFERENCE_CACHE"])
            self.assertEqual(len((cache/"general.tsv").read_text().splitlines()[0].split("\t")),32)
            self.assertEqual(len((cache/"specific.tsv").read_text().splitlines()[0].split("\t")),56)
            table=pd.read_csv(out/"molecular/gtex.csv")
            self.assertEqual(set(table.tissue),set(TISSUES))
            self.assertTrue(table.NES_A_vs_G.eq(-.14).all())
            candidates=pd.DataFrame(dict(SNP=["rs1620977","rs123"],CHR=[1,1],BP=[72263459,72263460],GenomicLocus=[1,1]))
            map_genes(pd.read_csv(cache/"genes.tsv",sep="\t"),candidates,cache,out)
            links=pd.read_csv(out/"mapping-links.tsv.gz",sep="\t")
            for method in ("GTEx_v8/Whole_Blood","eQTLGen_FDR05"):
                self.assertEqual(links.loc[links.method.eq(method),"SNP"].tolist(),["rs1620977"])
            self.assertEqual(Path(json.loads((cache/"resources.json").read_text())[FDR]["path"]),paths[FDR])
            self.assertTrue((cache/"tpm.gct").is_symlink())
            self.assertFalse((cache/"gtex-cis.tar").exists())

    def test_early_workbook_and_catalog_validation(self):
        files = {"ea2.xlsx": self.d/"ea2.xlsx", CATALOG: self.d/CATALOG}
        for f in files.values():
            f.write_text("invalid")
        self.assertEqual(len(validate_references(files)), 2)
        write(files[CATALOG],"\t".join(COLUMNS)+"\nrs12\t12\tHeight\t1E-10\tStudyA\t42\t1000\n")
        errors = validate_references(files)
        self.assertEqual(len(errors), 1)
        self.assertIn("SHA256", errors[0])

    def test_reject_invalid_reference_headers(self):
        paths=reference_data(self.env)
        write(paths[FDR],"SNP\tGene\tP\n")
        write(paths["gtex-variants.tsv"],"variant_id\tpos\n")
        paths["Whole_Blood"+PAIR_SUFFIX].unlink()
        self.assertEqual(len(validate_references(paths)),3)
        extra=paths["curated.gmt"]
        alt=Path(self.env["FLT_EQTL_ROOT"])/extra.name
        extra.rename(alt)
        self.assertEqual(raw_files(self.env)[extra.name],extra)
        self.assertEqual(len(validate_references(raw_files(self.env))),4)


# Regression tests for GWAS Catalog from a new output directory.
import subprocess

from phewas_reference import INDEX, query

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


# Keep the Word writer out of analysis preflight and usable on offline workers.
from io import StringIO
from contextlib import redirect_stdout
import zipfile

import publication_python as publication


class PythonRequirementsTests(unittest.TestCase):
    def test_analysis_preflight_does_not_require_word(self):
        class Checked:
            returncode = 0
        with (patch.object(publication, "interpreter", return_value=sys.executable),
              patch.object(publication, "package_status", return_value={"missing": []}) as packages,
              patch.object(publication.subprocess, "run", return_value=Checked()) as check,
              redirect_stdout(StringIO())):
            publication.prepare(check=True, analysis_only=True)
        self.assertNotIn("docx", check.call_args.args[0][-1])
        self.assertNotIn("lxml", check.call_args.args[0][-1])
        self.assertIn("scipy>=1.11", packages.call_args.args[1])

    def test_packaged_writer_can_save_and_read_a_docx(self):
        try:
            import lxml.etree
        except ImportError:
            self.skipTest("Native lxml is needed for document generation")
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp) / "test.docx"
            code = """
import sys
from pathlib import Path
vendor = Path(sys.argv[1])
sys.path.insert(0,str(vendor))
import docx
assert Path(docx.__file__).resolve().is_relative_to(vendor)
d = docx.Document()
d.add_paragraph("FLT")
d.save(sys.argv[2])
assert docx.Document(sys.argv[2]).paragraphs[0].text == "FLT"
"""
            subprocess.run([sys.executable, "-c", code, str(publication.WORD_VENDOR), str(dest)],
                           check=True)
            with zipfile.ZipFile(dest) as artifact:
                self.assertIsNone(artifact.testzip())


if __name__ == "__main__":
    unittest.main()
