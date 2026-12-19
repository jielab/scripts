import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize._numdiff import approx_derivative

from item_contrasts import IDS, LABELS, common_inputs, joint_tests, screen_bounds


class PreparationContrastTest(unittest.TestCase):
    def test_gradient_against_finite_differences_with_off_diagonals(self):
        s = np.diag([.3,.2,.15,.18,.16])
        s[:4,4] = s[4,:4] = [.026,-.017,.022,-.028]
        rng = np.random.default_rng(22)
        m = rng.normal(size=(15,15)); v = 1.e-7*(m@m.T)
        vech = [(i,j) for j in range(5) for i in range(j,5)]
        values = np.array([s[i,j] for i,j in vech])
        def reference(values):
            rebuilt = np.zeros((5,5))
            for (i,j),x in zip(vech,values):
                rebuilt[i,j] = rebuilt[j,i] = x
            corr = rebuilt[:4,4] / np.sqrt(rebuilt.diagonal()[:4]*rebuilt[4,4])
            coffee, tea = corr[0]-corr[1],corr[2]-corr[3]
            return np.array([coffee,tea,coffee-tea])
        g = approx_derivative(reference, values)
        result = joint_tests(s,v)
        np.testing.assert_allclose(result.estimate, reference(values))
        np.testing.assert_allclose(result.se**2, np.diag(g@v@g.T), rtol=1.e-7)
        self.assertEqual(joint_tests(s,np.eye(15)).status.unique().tolist(),["low_heritability_precision"])

    def test_same_snps_order_alleles_and_outliers(self):
        with tempfile.TemporaryDirectory() as folder:
            base = Path(folder); ids = np.arange(203)
            frame = pd.DataFrame(dict(SNP=["rs"+str(i) for i in ids],N=5000, Z=.1, A1="A", A2="G"))
            for i,trait in enumerate(IDS):
                prefix = "brain" if trait=="edu" else "flt"
                data = frame.iloc[:202].copy() if i==2 else frame.copy()
                if i==3: data.loc[10,"Z"]=90.
                if i==4: data=data.iloc[::-1]
                data.to_csv(base/f"{prefix}-{trait}-ldsc.sumstats.gz",sep="\t",index=False)
            common_inputs(base,base/"out")
            ref = pd.read_csv(base/"out"/(IDS[0]+".sumstats.gz"),sep="\t").SNP
            self.assertEqual(len(ref),201)
            for trait in IDS[1:]:
                pd.testing.assert_series_equal(ref,pd.read_csv(base/"out"/(trait+".sumstats.gz"),sep="\t").SNP)
            frame.loc[12,"A1"] = "T"
            frame.to_csv(base/"flt-G741-ldsc.sumstats.gz",sep="\t",index=False)
            with self.assertRaisesRegex(ValueError,'alleles disagree'):
                common_inputs(base,base/"out")

    def test_bounds_use_all_outcomes_and_missing_items(self):
        frame = pd.DataFrame([dict(food=k,food_label=v,outcome=o,rg=b,rg_se=.03,
                                   h2_z_flt=8,h2_z_outcome=7) for o in ["edu","bmi"]
                              for (k,v),b in zip(LABELS.items(),[.4,-.2,.3,-.2])])
        frame = frame[~(frame.outcome.eq("bmi") & frame.food.eq("G857"))]
        results = screen_bounds(frame)
        self.assertTrue(results.family_size.eq(12).all())
        good = results.query('outcome=="edu" and drink=="coffee"').iloc[0]
        self.assertAlmostEqual(good.difference,.6); self.assertAlmostEqual(good.se_upper,.06)
        self.assertEqual(results.query('outcome=="bmi" and drink=="tea"').iloc[0].status,"item_absent")
        self.assertAlmostEqual(good.p_upper_fwer,12*good.p_upper)

if __name__ == "__main__":
    unittest.main()
