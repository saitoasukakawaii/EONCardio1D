"""Independent checks of storage, signed kinetic flux and phase integration."""
import unittest

import numpy as np
from scipy.optimize import minimize_scalar

import tbadflow as tb
import tbadflow_consistency as pc


class PeriodicBudget(unittest.TestCase):
    def test_reversal(self):
        # Linear ramps from -1 to 1 and back have extrema between knots.
        q = np.array([[-1., 1.], [1., -1.], [2., 2.]])
        np.testing.assert_allclose(pc.peak_storage(q+10.), [.125, .125, 0.])
        np.testing.assert_allclose(pc.peak_storage(q, .5), [.0625, .0625, 0.])
        np.testing.assert_allclose(pc.positive_cube(q), [.125, .125, 8.])
        np.testing.assert_allclose(pc.positive_cube(-q), [.125, .125, 0.])
        np.testing.assert_allclose(pc.positive_cube(np.array([[-1., 3.], [0., 2.]])), [81./16., 2.])
        with self.assertRaises(ValueError):
            pc.peak_storage([1.])

    def test_projection(self):
        q = np.arange(40.).reshape(2, 5, 4)
        first = np.full(4, 40.)
        last = np.array([40., 30., 40., 35.])
        for method in pc.METHODS:
            u, dc = pc.project(q, first, last, method)
            self.assertAlmostEqual(pc.SIGNS @ u.mean(axis=-1), 0.)
            raw = np.vstack((q[:, -1], last))
            np.testing.assert_allclose(np.diff(raw), np.diff(u), atol=1.e-13)
            np.testing.assert_allclose(u, raw+dc[:, None])
            if method == "pooled":
                a = np.vstack([np.repeat(np.eye(2), 5, axis=0), np.ones(2)])
                b = np.r_[q.mean(axis=-1).ravel(), last.mean()]
                np.testing.assert_allclose(u[:2].mean(axis=-1), np.linalg.lstsq(a, b, rcond=None)[0])

    def test_gauge(self):
        q = np.tile([[2.], [3.], [5.]], (1, 2))
        p = np.tile([[7.], [9.], [6.]], (1, 4))
        # Equal speeds cancel the advected kinetic contributions.
        area = np.array([2., 3., 5.])
        a = pc.loss(p, q, area)
        b = pc.loss(p+500., q, area)
        self.assertAlmostEqual(a["unshifted_mW"], 11.*tb.MMHG*1.e-3)
        self.assertEqual(a, b)
        self.assertAlmostEqual(a["kinetic_mW"], 0.)
        self.assertLessEqual(a["max_mW"], pc.envelope(p, q, area, area*1.01))
        q[2] += .5
        with self.assertRaises(ValueError):
            pc.loss(p, q, area)

    def test_phase_envelope(self):
        # Compare the cubic correlation with direct integration split at
        # every pressure and shifted flow knot. Two-point Gauss is exact.
        p = np.array([6., 8., 7., 1., 7., 11., 6., 9., 7., 4.])
        q = np.array([1., -2., 6., 5., 10.])
        x = np.arange(len(p))/len(p)
        y = np.arange(len(q))/len(q)

        def direct(lag):
            cuts = np.unique(np.r_[x, (y-lag) % 1., 1.])
            h = np.diff(cuts)
            pts = cuts[:-1]+np.array([[.5-.5/np.sqrt(3.)], [.5+.5/np.sqrt(3.)]])*h
            return np.sum(h*np.interp(pts, x, p, period=1.) *
                          np.interp(pts+lag, y, q, period=1.))*.5

        knots = pc.pressure_power(p[None, :], q[None, :])[0]/(tb.MMHG*1.e-3)
        np.testing.assert_allclose(knots, [direct(t) for t in x], atol=1.e-12)
        lo, hi = pc.extrema(knots)
        self.assertGreater(hi, max(knots)+1.e-4)
        for sign, extreme in [(1., lo), (-1., hi)]:
            ref = min(minimize_scalar(lambda z: sign*direct(z), bounds=(t, t+.05),
                                      method="bounded", options={"xatol": 1.e-12}).fun
                      for t in np.arange(20)/20.)
            self.assertAlmostEqual(extreme, sign*ref, places=10)
        with self.assertRaises(ValueError):
            pc.pressure_power(p[None, :], q[None, :-1])


if __name__ == "__main__":
    unittest.main()
