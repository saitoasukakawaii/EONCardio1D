import unittest
import math
from scipy.integrate import quad
from kroon_reference import Wall, profile, shear

class TestKroon(unittest.TestCase):
    def setUp(self): self.w=Wall(.003,.0003,700000.)
    def test_reference_and_integral(self):
        w=self.w
        self.assertEqual(w.area(w.p0),w.a0)
        for p in (0.,2700.,4000.,10000.,13300.,20000.,40000.):
            # Numerical quadrature of published C_A, not the area primitive.
            integral=quad(lambda x:w.ca*(.4+5/(1+((x-2700)/4000)**2)),w.p0,p,epsabs=1e-16)[0]
            self.assertAlmostEqual(w.area(p),w.a0+integral,delta=1e-15)
            fd=(w.area(p+.01)-w.area(p-.01))/.02
            self.assertAlmostEqual(fd/w.compliance(p),1.,delta=1e-7)
            a=w.area(p)
            self.assertAlmostEqual(w.pressure(a),p,delta=5e-6)
            self.assertGreater(w.wave_speed(p,1060.),0.)
    def test_profile(self):
        _,z,d=profile(1e-8,1060.,.004,1.)
        self.assertEqual((z,d),(0.,2.))
        for a in (1e-5,1e-4,1e-3,.1,100.):
            alpha,z,d=profile(a,1060.,.004,1.)
            self.assertTrue(0<=z<1 and 1<=d<=2)
            self.assertAlmostEqual(alpha,math.sqrt(2*a*1060/.004))
        self.assertEqual(shear(1e-5,0,0,.004,.5),0.)
        self.assertAlmostEqual(shear(1e-5,1e-6,20,.004,.5),-shear(1e-5,-1e-6,-20,.004,.5))
    def test_invalid(self):
        for p in (float('nan'),-1e9):
            with self.assertRaises(ValueError): self.w.area(p)
        with self.assertRaises(ValueError): self.w.pressure(0.)
        with self.assertRaises(ValueError): profile(1.,0.,.004,1.)
        with self.assertRaises(ValueError): shear(1.,0.,0.,.004,1.)

if __name__=='__main__': unittest.main()
