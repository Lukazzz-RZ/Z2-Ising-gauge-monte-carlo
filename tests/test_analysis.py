import unittest
import tempfile
from pathlib import Path
import numpy as np
from analysis.fit_wilson import fit_law,load_data,select_covariance

class WilsonFits(unittest.TestCase):
    def test_exact_area(self):
        n=np.arange(1.,9.)
        w=0.8*np.exp(-0.09*n*n)
        r=fit_law(n,w,np.full(len(n),0.01),"area")
        self.assertAlmostEqual(r["A"],0.8,places=7)
        self.assertAlmostEqual(r["B"],0.09,places=7)
        self.assertLess(r["chi2_diagonal"],1e-10)

    def test_exact_perimeter(self):
        n=np.arange(1.,9.)
        w=0.9*np.exp(-0.07*4*n)
        r=fit_law(n,w,np.full(len(n),0.01),"perimeter")
        self.assertAlmostEqual(r["B"],0.07,places=7)
        self.assertLess(r["chi2_diagonal"],1e-10)

    def test_correlated_fit(self):
        n=np.arange(1.,7.)
        w=0.8*np.exp(-0.09*n*n)
        cov=0.0001*np.eye(len(n))+0.00002*np.ones((len(n),len(n)))
        r=fit_law(n,w,cov,"area")
        self.assertAlmostEqual(r["B"],0.09,places=7)
        self.assertLess(r["chi2_correlated"],1e-10)
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"cov.npz"
            np.savez(p,sizes=n,mean=w,covariance=cov)
            sub,condition=select_covariance(p,np.column_stack((n,w,np.sqrt(np.diag(cov))))[1:])
            np.testing.assert_allclose(sub,cov[1:,1:])
            self.assertGreaterEqual(condition,1)

    def test_range_and_zero_error(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"loops.txt"
            n=np.arange(1.,7.)
            np.savetxt(p,np.column_stack((n,np.exp(-n),[.1,0,.1,.1,.1,.1])))
            selected,excluded=load_data(p,2,5)
            self.assertEqual(selected[:,0].tolist(),[3.,4.,5.])
            self.assertEqual(excluded,[1.,2.,6.])

if __name__=="__main__":
    unittest.main()
