"""Regression coverage for valid empty and numeric-text plotting inputs."""
import os
import unittest
import tempfile
from pathlib import Path
from types import SimpleNamespace

os.environ.setdefault("FLT_OUT", "/tmp")
os.environ.setdefault("FLT_PAPER", "/tmp")
os.environ.setdefault("FLT_PANEL", "available")
import systematic_paper as paper


class BarsTests(unittest.TestCase):
    def setUp(self):
        self.fig, self.ax = paper.plt.subplots()

    def tearDown(self):
        paper.plt.close(self.fig)

    def plot(self, data):
        paper.bars(self.ax, data, "Description", "Enrichment", "Test", "Fold", score="P")

    def test_header_only(self):
        self.plot(paper.pd.DataFrame(columns=["Description", "Enrichment", "P"]))
        self.assertFalse(self.ax.axison)
        self.assertEqual(len(self.ax.patches), 0)

    def test_numeric_text_and_nonfinite(self):
        data = paper.pd.DataFrame({"Description": ["a", "b", "c", "d"],
                                  "Enrichment": ["2", "3", "inf", None],
                                  "P": ["0.1", "0.01", "0.001", "0.2"]})
        before = data.copy(deep=True)
        self.plot(data)
        self.assertEqual([p.get_width() for p in self.ax.patches], [2., 3.])
        paper.pd.testing.assert_frame_equal(data, before)

    def test_invalid_value_is_not_silently_discarded(self):
        with self.assertRaises(ValueError):
            self.plot(paper.pd.DataFrame({"Description": ["a"], "Enrichment": ["broken"], "P": [0.1]}))

    def test_genetics_with_header_only_enrichment_and_coloc(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for relative, header in {
                "03annotation/enrichment/representatives.csv": "Description,Enrichment,P\n",
                "03placo/coloc-results.csv": "lead,p12,PP_H4\n",
                "03placo/expression-coloc.csv": "gene,comparison,expression_sd,p12,PP_H4\n",
            }.items():
                path = root / relative
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(header)
            pages = []
            paper.genetics(SimpleNamespace(savefig=lambda fig: pages.append(fig)),
                           SimpleNamespace(food="G1", outcome="edu", food_label="Food", outcome_label="Education"), root)
            self.assertEqual(len(pages), 1)


if __name__ == "__main__":
    unittest.main()
