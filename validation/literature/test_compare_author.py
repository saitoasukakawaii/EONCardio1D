import io
import math
import unittest
import numpy as np
from compare_author import compare, channel, table

class TestComparison(unittest.TestCase):
    def test_piecewise_linear_exact(self):
        a=(np.array([0.,1.]),np.array([0.,1.]))
        b=(np.array([0.,.5,1.]),np.array([0.,1.,2.]))
        m=compare(a,b,1.)
        self.assertAlmostEqual(m["rmse_si"],1/math.sqrt(3))
        self.assertAlmostEqual(m["relative_l2"],1)
        self.assertAlmostEqual(m["bias_si"],.5)
    def test_units_and_sign(self):
        x=table(b"0,1\n1000,-1\n",{"format":"text","delimiter":","})
        t,q=channel(x,{"time_column":0,"value_column":1,"time_unit":"ms","phase_origin_s":0,
                       "unit":"mL/s","sign":-1},"flow")
        np.testing.assert_array_equal(t,[0,1]);np.testing.assert_allclose(q,[-1e-6,1e-6])
    def test_no_extrapolation(self):
        with self.assertRaises(ValueError):
            compare((np.array([.1,1.]),np.array([0.,1.])),(np.array([0.,1.]),np.array([0.,1.])),1.)
    def test_constant_reference(self):
        a=(np.array([0.,1.]),np.array([0.,0.]))
        m=compare(a,a,1.)
        self.assertIsNone(m["nrmse_pulse"]);self.assertIsNone(m["relative_l2"])
    def test_reverse_phase_grid(self):
        with self.assertRaises(ValueError):
            channel(np.array([[1.,2.],[0.,1.]]),{"time_column":0,"value_column":1,
                    "time_unit":"s","phase_origin_s":0,"unit":"Pa"},"pressure")
if __name__=="__main__":unittest.main()
