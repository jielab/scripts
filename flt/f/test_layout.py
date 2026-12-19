"""Synthetic input checks for the shared QTL tree and education components."""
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
from components import component_paths, selected_components
from gwas_inputs import outcomes, inspect_gwas
from check_ready import gwas_audit
from reference_inputs import raw_files, needed, validate_references, FDR, TISSUES, PAIR_SUFFIX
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


if __name__=="__main__":
    unittest.main()
