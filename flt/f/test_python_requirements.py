"""Keep the Word writer out of analysis preflight and usable on offline workers."""
from io import StringIO
from contextlib import redirect_stdout
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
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
