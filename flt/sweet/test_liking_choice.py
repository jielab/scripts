import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from liking_choice import adjusted_degree, recall_rows, run


class TestChoice(unittest.TestCase):
    def test_coding_and_gate(self):
        df = pd.DataFrame({"p100240_i0":[1,1,1,1,0,1,1],
            "p100370_i0":[0,None,555,111,2,300,2], "p100380_i0":[2,None,None,None,None,1,None],
            "p26002_i0":[9000,9000,9000,9000,9000,8000,8000],
            "p100026_i0":[None]*6+[1], "p105010_i0":["2011-01-01"]*5+["2020-01-01",None]})
        rows, audit = recall_rows(df, "coffee")
        self.assertEqual(rows.index.tolist(), [0,1,2,3])
        self.assertEqual(rows.quantified.tolist(), [False,False,True,False])
        self.assertEqual(rows.positive.tolist(), [False,False,True,True])
        self.assertEqual(rows.sweetener_positive.sum(), 1)
        self.assertEqual(audit[0]["unrecognized_amount"], 1)
        self.assertEqual(audit[0]["missing_amount"], 1)
        self.assertEqual(audit[0]["sugar_report_without_gate_yes"], 1)

    def test_model(self):
        n = 120
        g = pd.DataFrame({"degree":np.tile([0.,1.], n//2), "score": -1., "age":60., "tdi":0.,
                          "sex":"F", "center":"A", "inc":"medium",
                          "dose_fraction":np.tile([.25,.50,.20,.45,.30,.55], n//6)})
        self.assertAlmostEqual(adjusted_degree(g)["difference_pp"], 25.)
        self.assertEqual(adjusted_degree(g[g.degree.eq(1)])["status"], "insufficient_variation")

    def test_end_to_end(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            (p/"rap").mkdir()
            n = 160
            ids = np.arange(n)
            d = pd.DataFrame({"eid":ids, "edu":np.where(ids%2==0, "low", "high"), "age":50.+ids%11,
                              "tdi":ids%13, "center":"A", "sex":"F", "inc":"m",
                              "p20644":1, "p20643":5, "p20735":3, "p20734":4})
            d.to_csv(p/"cohort.tsv", sep="\t", index=False)
            w = pd.DataFrame({"eid":ids})
            for i in (0, 1):
                w[f"p100240_i{i}"]=1
                w[f"p100370_i{i}"]=np.where((ids+i)%4==0, 300, 1)
                w[f"p26002_i{i}"]=8000
            w.to_csv(p/"rap/diet.tab.gz", sep="\t", index=False)
            run(p,p,p)
            groups = pd.read_csv(p/"liking_choice_groups.csv")
            self.assertEqual(groups.query('drink=="coffee"').drinking_days.sum(), n*2)
            eff = pd.read_csv(p/"liking_choice_degree.csv")
            primary = eff[(eff.drink=="coffee") & (eff.preference=="sweetened") & (eff.min_quantified_days==1)].iloc[0]
            self.assertEqual(primary.status, "ok")
            self.assertAlmostEqual(primary.p_holm_primary_two_drinks,min(2*primary.p,1))
            self.assertTrue(eff.query('drink=="tea"').status.str.contains("no_eligible").all())


if __name__ == "__main__":
    unittest.main()
