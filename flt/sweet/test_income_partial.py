import unittest
import numpy as np
from scipy.optimize._numdiff import approx_derivative

from income_partial import calculate

class PartialTest(unittest.TestCase):
    def test_partial_covariance_and_full_gradient(self):
        s=np.array([[.10,.02,-.034,-.039],[.02,.12,-.028,-.032],
                    [-.034,-.028,.16,.055],[-.039,-.032,.055,.13]])
        rng=np.random.default_rng(4); f=rng.normal(size=(10,10)); v=1.e-7*f@f.T
        ij=[(i,j) for j in range(4) for i in range(j,4)]
        x=np.array([s[i,j] for i,j in ij])
        def residualized(x):
            a=np.zeros((4,4))
            for (i,j),value in zip(ij,x):
                a[i,j]=a[j,i]=value
            conditional=a[:3,:3]-np.outer(a[:3,3],a[3,:3])/a[3,3]
            return -conditional[:2,2]/np.sqrt(conditional.diagonal()[:2]*conditional[2,2])
        g=approx_derivative(residualized,x)
        r=calculate(s,v)
        np.testing.assert_allclose(r.partial_rg,residualized(x))
        np.testing.assert_allclose(r.se**2,np.diag(g@v@g.T),rtol=1e-7)
        self.assertTrue(r.p_holm_two.ge(r.p).all())
        s[2,3]=s[3,2]=.8
        self.assertTrue(calculate(s,v).status.eq("invalid_genetic_covariance").all())

if __name__=="__main__": unittest.main()
