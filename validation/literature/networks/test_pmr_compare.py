"""Analytic checks for PMR replay, independent of input archives."""

import unittest

import numpy as np
from cases import MM
from pmr_compare import hybrid, results, solve


class CheckPMR(unittest.TestCase):
    def test_pressure_and_flow_are_distinct(self):
        edges = np.array([[0, 1], [1, 2]])
        loads = np.array([2])
        # Two 1e8 Pa.s/m3 segments followed by a 3e8 terminal.
        port = [
            (np.full(2, 1e-8), np.full(2, -1e-8), np.full(2, 1e-8), np.array([1 / 3e8]))
        ]
        for lumped, resistance in [(True, 4e8), (False, 5e8)]:
            p, q, err = solve(
                edges,
                loads,
                port,
                np.array([1e-5]),
                np.array([[1200.0]]),
                np.array([0j]),
                lumped,
            )
            np.testing.assert_allclose(p, (1200 + 1e-5 * resistance) / MM)
            np.testing.assert_allclose(q, 10.0)
            self.assertLess(err, 1e-12)

    def test_half_segments(self):
        # Eliminate the internal pressure of two identical RL half-segments.
        s = 12j
        r = 0.005
        v = np.array([[0.1, r, r, 0.001, 0.001, 4e5, 4e5, 0, 0, 0.004]] * 2)
        u, b, w, _ = next(
            hybrid(
                v,
                np.array([[1e9, 4e9, 1e-10]]),
                np.array([[0, 1], [1, 2]]),
                np.array([2]),
                [s],
                [{"type": "pp_type"}, {"type": "pp_BC_type"}],
            )
        )
        z = (8 * 0.004 / r**2 + 1050 * s) * 0.1 / (np.pi * r**2)
        y = 2 * np.pi * r**3 * 0.1 / (4e5 * 0.001) * s / (1 + 0.01 * s)
        mid = (12 + 3) / (2 + z * y / 2)
        np.testing.assert_allclose(
            [12 * u[0] + 3 * b[0], 12 * b[0] + 3 * w[0]],
            [(12 - mid) * 2 / z, (3 - mid) * 2 / z],
        )

    def test_split_and_bias(self):
        q = np.array([[3.0, 7.0], [3.0, 7.0]])
        x = results(
            np.array([4.0, 6.0]),
            np.array([3.0, 5.0]),
            q,
            np.array([[4.0, 6.0], [4.0, 6.0]]),
        )
        self.assertAlmostEqual(x["centered_rmse_mmHg"], 0.0)
        self.assertAlmostEqual(x["pressure_rmse_mmHg"], 1.0)
        self.assertAlmostEqual(x["split_tv_pct"], 10.0)


if __name__ == "__main__":
    unittest.main()
