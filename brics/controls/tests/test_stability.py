import sys,unittest
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'f'))
from stability import stability, ensemble_bounds, evaluate_means

class MapTests(unittest.TestCase):
    def test_pairing_ties_bounds_and_signs(self):
        p=np.array([[1,0,0],[3,3,4],[3,1,2],[6,4,2],[6,5,6],[0,0,1]],float)
        summary,pairs,cuts=stability('height',p,[1,2,3],fractions=[.2])
        self.assertEqual(cuts.loc[0,'in_every_map'],1)
        self.assertEqual(cuts.loc[0,'in_any_map'],3)
        self.assertEqual(len(pairs),3)
        ix=[0,2,4,5]; y=np.array([1,2,6,4])
        base=y+2
        rows=evaluate_means('height',y,p[ix],base,[1,1,2,3],False)
        mean=np.mean((p[ix].mean(1)-y)**2)
        self.assertAlmostEqual(rows[0]['gain'],4-mean)
        self.assertAlmostEqual(rows[1]['gain'],(4-mean)/np.var(y))
        b=ensemble_bounds('height',p,len(y),np.mean((p[ix]-y[:,None])**2),4,np.var(y))
        self.assertTrue(b['lower_loss']<=mean<=b['upper_loss'])
    def test_auc_and_brier(self):
        p=np.array([[.2,.3],[.8,.55],[.1,.1],[.55,.75]])
        rows=evaluate_means('t2dm',np.array([0,1,0,1]),p,np.full(4,.5),[1,2,3,4],True)
        self.assertEqual(rows[1]['gain'],.5)
        self.assertGreater(rows[0]['gain'],0)
        self.assertTrue(all('id' not in r for r in rows))
