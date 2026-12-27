"""Independent time-domain checks of the periodic RCR analysis tool."""
from decimal import Decimal, localcontext
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"scripts"))
from fit_rcr import PeriodicFilter, best_linear, fit, load_cycle, response


def reference(q, period, tau):
    """Direct integration of a linear forcing via a particular solution.
    No frequency coefficients. Close the scalar cycle map in high precision.
    """
    with localcontext() as context:
        context.prec = 60
        delta = Decimal(str(period))/len(q)
        tau = Decimal(str(tau))
        decay = (-delta/tau).exp()
        flow = [Decimal(str(float(v))) for v in q]

        def integrate(initial):
            y, samples = initial, []
            for a, b in zip(flow[-1:]+flow[:-1], flow):
                offset = tau*(b-a)/delta
                y = b-offset+decay*(y-a+offset)
                samples.append(y)
            return y, samples

        initial = integrate(Decimal(0))[0]/(1-decay**len(flow))
        return np.array(list(map(float, integrate(initial)[1])))


class PeriodicIdentification(unittest.TestCase):
    def setUp(self):
        phi = 2*np.pi*np.arange(101)/101
        self.q = (4.+2.*np.sin(phi)+5.*np.cos(2*phi)+np.sin(7*phi))*1e-6
        self.u = reference(self.q, .8, .3)
        self.p = 666.6+1.e8*self.q+2.e9*self.u

    def test_dynamics(self):
        for q in [self.q, self.q[:20]]:
            cycle = PeriodicFilter(q, .8)
            for tau in (1e-8, .001, .3, 250., 1e6):
                with self.subTest(n=len(q), tau=tau):
                    y = cycle(tau)
                    np.testing.assert_allclose(y, reference(q, .8, tau), atol=1e-18, rtol=1e-12)
                    self.assertAlmostEqual(np.mean(y), np.mean(q), delta=1e-18)
                    rolled = PeriodicFilter(np.roll(q, 5), .8)(tau)
                    np.testing.assert_allclose(rolled, np.roll(y, 5), atol=1e-18, rtol=0.)

    def test_signed_flow_and_parameter_recovery(self):
        self.assertLess(min(self.q), 0.)
        for grid in (81, 161, 321):
            s = fit(self.p, self.q, .8, 666.6, grid=grid)
            self.assertFalse(s.fallback)
            self.assertAlmostEqual(s.R1/1e8, 1., delta=1e-6)
            self.assertAlmostEqual(s.R2/2e9, 1., delta=1e-6)
            self.assertAlmostEqual(s.Cc/1.5e-10, 1., delta=1e-6)
            self.assertLess(s.mean_relative_pct, 3e-6)
            self.assertLess(abs(s.mean_bias_pa), 1e-9)
            self.assertAlmostEqual(s.R1+s.R2, 2.1e9, delta=1.e-5)
            y = response(self.q, .8, s.R1, s.R2, s.Cc, s.Pout)
            self.assertAlmostEqual(s.mean_relative_pct, 100*np.mean(abs(y/self.p-1)), delta=5e-13)

    def test_weighted_median(self):
        x = np.array([1., -4., 0., 2., 5.])
        y = np.array([-5., -6., 3., 8., 7.])
        r = best_linear(y, x)
        grid = np.r_[np.linspace(-5., 5., 1001), y[x != 0]/x[x != 0]]
        self.assertAlmostEqual(sum(abs(r*x-y)), min(abs(np.outer(grid, x)-y).sum(axis=1)))

    def test_negative_split(self):
        p = 666.6-1e8*self.q+2.2e9*self.u
        with self.assertRaisesRegex(ValueError, "non-passive"):
            fit(p, self.q, .8, 666.6)
        result = fit(p, self.q, .8, 666.6, 1e8)
        self.assertTrue(result.fallback)
        self.assertLess(result.unconstrained_r1_fraction, 0.)
        self.assertEqual(result.R1, 1e8)
        self.assertAlmostEqual(result.R2, 2.e9, delta=1e-5)

    def test_infinite_time_constant(self):
        pressure = 666.6+1.e8*self.q+2.e9*np.mean(self.q)
        with self.assertRaisesRegex(ValueError, "search boundary"):
            fit(pressure, self.q, .8, 666.6, 1.e8)

    def test_invalid(self):
        for q in (np.ones_like(self.q), -self.q, 0.*self.q, self.q*float("nan")):
            with self.assertRaises(ValueError):
                fit(self.p, q, .8, 666.6)
        for v in [0., float("nan"), -1.]:
            with self.assertRaises(ValueError):
                response(self.q, .8, 1.e8, 2.e9, v, 0.)
        with self.assertRaises(ValueError):
            fit(self.p, self.q[:-1], .8, 666.6)
        with self.assertRaises(ValueError):
            fit(-self.p, self.q, .8, 666.6)

    def test_one_cycle(self):
        with TemporaryDirectory() as tmp:
            csv = Path(tmp)/"trial.csv"
            data = np.column_stack((np.arange(101)*.8/101, self.p, self.q))

            def write(vals):
                np.savetxt(csv, vals, delimiter=",", header="time_s,pressure_pa,flow_m3_s", comments="")
            write(data)
            p, q = load_cycle(csv, .8)
            np.testing.assert_array_equal(p, self.p)
            np.testing.assert_array_equal(q, self.q)
            for wrong in [data[:-1], np.vstack((data, [.8, p[0], q[0]])), data[::-1]]:
                write(wrong)
                with self.assertRaises(ValueError):
                    load_cycle(csv, .8)


if __name__ == "__main__":
    unittest.main()
