"""No experimental data needed for cross-section diffusion verification."""
import math
import unittest

import numpy as np

from section_kernel import blend, discretize, gain, reduce_kernel
from section_reference import disk, duct, pipe, rectangle


class WallKernel(unittest.TestCase):
    def test_frequency(self):
        z = 1j*np.array([.04, 16., 64., 216., 700., 1600.])
        for aspect in (None, 1., 4.):
            with self.subTest(aspect=aspect):
                if aspect is None:
                    shape = disk(512)
                    expected = pipe(z)
                else:
                    shape = rectangle(aspect)
                    expected = np.array([duct(s, aspect)[0] for s in z])
                k = reduce_kernel(discretize(shape, 5))
                np.testing.assert_allclose(gain(k, z), expected, rtol=.0007)
                self.assertTrue(all(p > 0. and g > 0. for p, g in k["modes"]))
                self.assertLessEqual(len(k["modes"]), 17)
                if aspect is None:
                    # Small-s limit of I1/I2 and steady parabolic momentum.
                    self.assertAlmostEqual(sum(g/p for p, g in k["modes"]), 1./6., delta=.00001)

    def test_full_diffusion_and_interpolation(self):
        # Non-convex polygon with a re-entrant corner. Compare the reduced
        # kernel with complex sparse solves off the real expansion points.
        shape = np.array([[0., 0.], [2., 0.], [2., 1.], [1., 1.], [1., 2.], [0., 2.]])
        a = discretize(shape, 3)
        k = reduce_kernel(a)
        angle = .37
        c, s = math.cos(angle), math.sin(angle)
        turned = (shape[::-1] @ np.array([[c, -s], [s, c]]))*2.3+5.
        other = reduce_kernel(discretize(turned, 4))
        for z in (.8+2j, 63j, 731j):
            self.assertLess(abs(gain(k, z)/a.gain(z)-1.), .000015)
            self.assertLess(abs(gain(k, z)/gain(other, z)-1.), .002)
            b = blend(k, other, .61)
            self.assertLessEqual(len(b["modes"]), 34)
            self.assertLess(abs(gain(b, z)-(.39*gain(k, z)+.61*gain(other, z))), 1.e-11)
        self.assertEqual(blend(k, other, 0.), k)
        self.assertEqual(blend(k, other, 1.), other)
        with self.assertRaises(ValueError):
            blend(k, other, 1.5)

    def test_invalid_polygon(self):
        for p in (np.zeros((4, 2)), [[0., 0.], [1., 0.], [1., 1.e-4]],
                  [[0., 0.], [1., 0.], [1., 1.], [0., 0.]],
                  [[0., 0.], [.4, .4], [0., 1.], [.2, 0.]]):
            with self.assertRaises(ValueError):
                discretize(p, 4)


if __name__ == "__main__":
    unittest.main()
