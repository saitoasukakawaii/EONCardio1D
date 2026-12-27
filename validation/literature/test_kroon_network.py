import math
import unittest

import numpy as np

from kroon_network import elements, grid_compare, trace_error
from kroon_sources import (MERGES, UPSTREAM, calibrated, fig6a, network, startup,
                           stroke, table, vertices)


class TestKroonNetwork(unittest.TestCase):
    def test_table_si_and_groups(self):
        geometry = table("caption\n2/3 a 1 0.2 0.1 4 0.5\n", 1, [.01, .01, .01, 1e-4, 1e6])
        self.assertEqual(geometry[2], [.01, .002, .001, .0004, 5.e5])
        self.assertEqual(geometry[2], geometry[3])
        with self.assertRaises(ValueError):
            table("1 A 1\n1 B 1", 0, [.01])
        with self.assertRaises(ValueError):
            table("1 A inf", 0, [.01])

    def test_connectivity(self):
        geometry = {i: [.01, .002, .0018, .0004, 6.e5] for i in range(1, 61)}
        ends = {6, 8, 10, 11, 14, 16, 20, 21, 22, 23, 29, 31, 32, 33, 35, 36,
                39, 41, 48, 49, 54, 55, 58, 59}
        loads = {i: [1e9, 2e9, 4e-11] for i in ends}
        edges = network(geometry, loads)
        nodes = set(UPSTREAM) | {v["tn"] for v in edges}
        self.assertEqual(len(nodes), 57)
        self.assertEqual(len(edges)-len(nodes)+1, len(MERGES))
        self.assertEqual([edges[-1][k] for k in ("sn", "tn")], [57, 56])
        reachable = {0}
        while True:
            before = len(reachable)
            reachable.update(v["tn"] for v in edges if v["sn"] in reachable)
            if len(reachable) == before:
                break
        self.assertEqual(reachable, nodes)
        loads.pop(41)
        with self.assertRaises(ValueError):
            network(geometry, loads)

    def test_zero_pressure(self):
        data = startup([dict(label="v4", Rp=.00999, Rd=.00999, h0=.00087, E=4.e5)])
        self.assertEqual(len(data), 2)
        self.assertAlmostEqual(data[0][2], -.7824478459156072)
        self.assertAlmostEqual(data[0][3], 3683.64007910783)

    def test_vertices(self):
        path = [([1, 3], b"m"), ([2, 4], b"l"), ([2, 4], b"m"), ([4, 2], b"l")]
        pts = vertices(path, 0, 4)
        self.assertEqual(calibrated(pts, 2., 4., 0., 1.), [(0., .5), (1/3, 1.), (1., 0.)])
        self.assertEqual(stroke(list(reversed(path)), 0, 4), pts)
        with self.assertRaises(ValueError):
            vertices(list(reversed(path)), 0, 4)
        with self.assertRaises(ValueError):
            stroke(path+[([1., 5.], b"l")], 0, 5)
        with self.assertRaises(ValueError):
            fig6a([])

    def test_rounding(self):
        self.assertEqual(elements(.003, .04), 1)
        self.assertEqual(elements(.235, .01), 24)
        self.assertEqual(elements(.145, .01), 15)
        self.assertEqual(elements(.144, .01), 14)

    def test_waveform_support(self):
        # Integral over the common interval [0.1,0.9]. Only the difference
        # ramp contributes and the irregular vertices carry no extra weight.
        x = np.array([.1, .42, .5, .501, .9])
        ref = np.column_stack([x, np.ones(len(x))])
        stats = trace_error(np.array([1., 2.]), ref)
        self.assertAlmostEqual(stats["mean"], 1.5)
        self.assertAlmostEqual(stats["rel_l2"], math.sqrt((.9**3-.1**3)/2.4))

    def test_refinement_nodes(self):
        def sample(n, m):
            t = np.linspace(0., 1., m+1)[:, None]
            z = np.linspace(.1, 1., n+1)[None, :]
            return [dict(label="branch", M=n)], np.stack([t+z, t-z], axis=2)
        fine = sample(11, 20)
        coarse = sample(3, 5)
        coarse[1][:, 1, 0] *= 1.2
        result = grid_compare(*coarse, fine)
        self.assertAlmostEqual(result["p_rel_l2"], .2)
        self.assertAlmostEqual(result["p_fraction"], 1/3)
        self.assertLess(result["p_ends"], 1e-14)
        self.assertLess(result["q_rel_l2"], 1e-14)


if __name__ == "__main__":
    unittest.main()
