import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest
from zipfile import ZipFile

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "f"))
from mechanism_summary import publish


class PaperExport(unittest.TestCase):
    def test_native_aggregates_and_endpoint_guard(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            scope = root / "cad/prot/main/icd_ref_masked"
            qc = scope / "qc"
            qc.mkdir(parents=True)
            (qc / "dx.json").write_text(json.dumps(dict(rule="ICD10_REF_mask_v1", endpoint_sha256="abc")))
            module = scope / "c1_correlate"
            index = module / "qc/C1_FINAL_INDEX.json"
            index.parent.mkdir(parents=True)
            pd.DataFrame({"estimate": [0.72]}).to_excel(module / "evaluation.xlsx", sheet_name="performance", index=False)
            folder = scope / "c4_connect"
            folder.mkdir()
            data = b"delta_AUC,delta_Brier\n0.01,-0.002\n"
            digest = hashlib.sha256(data).hexdigest()
            with ZipFile(folder / "c4.validation.xlsx", "w") as z:
                z.writestr("le8/exports/test.bin", data)
                z.writestr("le8/manifest.json", json.dumps({"files": {"c4.focus.contrasts.csv":
                    {"part": "le8/exports/test.bin", "sha256": digest}}}))
            for fingerprint in ("abc", "stale"):
                index.write_text(json.dumps(dict(methods={"clinical": {}}, evaluation="previous-location",
                                                 endpoint_sha256=fingerprint)))
                publish(root, "cad", ["prot"])
                output = root / "paper/cad/mechanism_summary.xlsx"
                tables = pd.read_excel(output, sheet_name=None)
                self.assertEqual(len(tables["performance"]), int(fingerprint == "abc"))
                self.assertEqual(tables["panel_contrasts"].delta_Brier.item(), -0.002)
                self.assertEqual(tables["panel_contrasts"].source_sha256.item(), digest)
                self.assertEqual(tables["evidence_status"].query("source == 'contrasts'").rows.item(), 0)


if __name__ == "__main__":
    unittest.main()
