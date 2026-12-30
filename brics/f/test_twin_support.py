"""Regression checks for complete radius counts across tiles, family exclusion and frozen cutoffs."""
import unittest
import numpy as np
from twin_support import RadiusIndex, count_policies


class FullBlockTests(unittest.TestCase):
    def test_exact_counts(self):
        rng = np.random.default_rng(9)
        x = rng.normal(size=(53, 17))
        x[:, -1] = 0
        x[15:18] = x[5]
        ids = np.array([f"i{i}" for i in range(len(x))])
        groups = np.array([f"f{i//6}" for i in range(len(x))])
        donors = np.arange(38)[::-1]
        bank = RadiusIndex(x, donors, groups, ids, 4)
        eligible = groups[:, None] != bank.groups
        z = bank.transform(np.arange(len(x)))
        dist = np.linalg.norm(z[:, None, :] - bank.z[None, :, :], axis=2)
        dist[~eligible] = np.inf
        retained = np.arange(len(donors)) % 3 != 0
        np.testing.assert_allclose(bank.kth(np.arange(len(x)), groups, 3), np.sort(dist,axis=1)[:,2],atol=1e-13)
        for radius in (0.,1.35,20.):
            n,nr,nf,w,dd = bank.scan(np.arange(len(x)),groups,radius,retained)
            matches = dist<=radius
            np.testing.assert_array_equal(n,matches.sum(axis=1))
            matches &= retained
            np.testing.assert_array_equal(nr,matches.sum(axis=1))
            np.testing.assert_array_equal(nf,[len(set(bank.groups[row])) for row in matches])
            for i,row in enumerate(matches):
                if row.any():
                    self.assertIn(w[i],bank.ids[row])
                    self.assertAlmostEqual(dd[i],dist[i,row].min())
                else:
                    self.assertTrue(np.isnan(dd[i]))
                    self.assertEqual(w[i],"")

    def test_threshold_ties_and_unseen_ancestry(self):
        cut={"pooled":{"ALL":3},"local":{"EUR":2}}
        masks=count_policies(np.array([3,3,0]), np.array(["EUR","SAS","EUR"]),cut)
        np.testing.assert_array_equal(masks["pooled"],[True,True,False])
        np.testing.assert_array_equal(masks["local"],[True,False,False])


if __name__=="__main__":
    unittest.main()
