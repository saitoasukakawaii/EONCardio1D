"""Analytical cross-sections independent of the printer mesh."""
import math
import unittest

import numpy as np

from section_flow import solve


def cases():
    t = np.linspace(0., 2.*math.pi, 4096, endpoint=False)
    for a in (1., 2., 4.):
        yield "ellipse", np.c_[a*np.cos(t), np.sin(t)], .5*(a+1./a)
    for a in (1., 3.):
        # Separation of variables for a rectangle of width a and height one.
        k = np.pi*np.arange(1, 10000, 2)
        flux = a/12.*(1.-192./a*np.sum(np.tanh(k*a/2.)/k**5))
        yield "rectangle", np.array([[0., 0.], [a, 0.], [a, 1.], [0., 1.]]), a*a/(8.*math.pi*flux)


class SectionFlow(unittest.TestCase):
    def test_profiles(self):
        for name, x, expected in cases():
            for angle in (0., .38):
                c, s = math.cos(angle), math.sin(angle)
                y = x @ np.array([[c, -s], [s, c]])
                # Scale, reflect the winding, and move away from the origin.
                result = solve(2.3*y[::-1]+5., 128)
                with self.subTest(case=name, expected=expected, angle=angle):
                    self.assertAlmostEqual(result["resistance"]/expected, 1., delta=.0002)
                    if name == "ellipse":
                        self.assertAlmostEqual(result["momentum"], 4./3., delta=.0003)

    def test_crescent(self):
        # Several scanlines intersect two separate fluid intervals.
        x = np.array([[0., 0.], [2., 0.], [2., 2.], [1.6, 2.],
                      [1.6, .4], [.4, .4], [.4, 2.], [0., 2.]])
        a = solve(x, 96)
        b = solve(x[:, ::-1], 96)
        self.assertAlmostEqual(a["area"], 4.-1.2*1.6)
        self.assertAlmostEqual(a["resistance"], b["resistance"], delta=1.e-11)
        self.assertGreater(a["resistance"], 1.)

    def test_unresolved(self):
        for bad in (np.zeros((5, 2)), [[0., 0.], [1., 0.], [2., 0.]],
                    [[0., 0.], [1., 0.], [1., 1.e-4]]):
            with self.assertRaises(ValueError):
                solve(bad, 32)


if __name__ == "__main__":
    unittest.main()
