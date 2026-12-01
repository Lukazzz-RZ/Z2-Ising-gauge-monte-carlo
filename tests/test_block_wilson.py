import unittest
import tempfile
from pathlib import Path
import numpy as np
from analysis.block_wilson import blocked_covariance,load_configs

class BlockingTests(unittest.TestCase):
    def test_covariance(self):
        x=np.array([[1.,2.],[3.,4.],[5.,6.],[7.,8.]])
        mean,cov,k,n=blocked_covariance(x,2)
        np.testing.assert_allclose(mean,[4,5])
        np.testing.assert_allclose(cov,[[4,4],[4,4]])
        self.assertEqual((k,n),(2,4))
    def test_trailing(self):
        mean,cov,k,n=blocked_covariance(np.arange(5.)[:,None],2)
        self.assertEqual((k,n),(2,4))
        np.testing.assert_allclose(mean,[1.5])
    def test_file(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"config.txt"
            np.savetxt(p,[[0,.5,-.5],[1,.25,0]],header="columns: config W1 W2")
            sizes,values=load_configs(p)
            np.testing.assert_array_equal(sizes,[1,2])
            self.assertEqual(values.shape,(2,2))
    def test_too_few(self):
        with self.assertRaises(ValueError):
            blocked_covariance(np.ones((4,2)),3)

if __name__=="__main__":
    unittest.main()
