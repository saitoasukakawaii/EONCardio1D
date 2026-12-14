import unittest
import math
from spatial_metrics import compare_spatial

class TestSpatial(unittest.TestCase):
    def test_exact_linear(self):
        r=compare_spatial([0,2],[0,2],[0,1,2],[0,2,4],.5,1.5)
        self.assertAlmostEqual(r['rmse_si'],math.sqrt(13/12))
        self.assertAlmostEqual(r['relative_l2'],1.)
        self.assertAlmostEqual(r['signed_integral_error_si_m'],1.)
    def test_peak_no_wrap(self):
        r=compare_spatial([0,1,2],[1,0,0],[0,1,2],[0,0,1],0,2)
        self.assertEqual(r['peak_location_error_m'],2.)
    def test_reject_extrapolation_and_duplicates(self):
        with self.assertRaises(ValueError):compare_spatial([0,1],[0,1],[.1,1],[0,1],0,1)
        with self.assertRaises(ValueError):compare_spatial([0,1],[0,1],[0,0,1],[0,0,1],0,1)
    def test_zero_reference(self):
        r=compare_spatial([0,1],[0,0],[0,1],[0,0],0,1)
        self.assertIsNone(r['relative_l2']);self.assertIsNone(r['nrmse_pulse'])
    def test_dg_step_one_sided(self):
        r=compare_spatial([0,1,1,2],[0,0,2,2],[0,2],[1,1],0,2,reference_dg=True)
        self.assertAlmostEqual(r['rmse_si'],1.)
        self.assertAlmostEqual(r['relative_l2'],math.sqrt(.5))
        self.assertAlmostEqual(r['signed_integral_error_si_m'],0.)
    def test_dg_reject_invalid(self):
        for x,y in (([0,1,1,1,2],[0,0,1,2,2]),([0,0,1],[0,1,2]),([0,2,1],[0,1,2])):
            with self.assertRaises(ValueError):
                compare_spatial(x,y,[0,2],[1,1],0,1,reference_dg=True)
        with self.assertRaises(ValueError):
            compare_spatial([0,1,1,2],[0,0,2,2],[0,2],[1,1],0,2)
if __name__=='__main__':unittest.main()
