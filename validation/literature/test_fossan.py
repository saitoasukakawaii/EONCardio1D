"""No network, author files or PDF packages required for the small checks."""
import csv
from dataclasses import replace
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from fossan_balance import KEYS, read_diagnostics, stenosis
from fossan_fields import Wave, cycle, junctions, mean, momentum, wall
from fossan_figures import centroid, continuous, limits
from fossan_metrics import wave_error
from fossan_network import Case, configuration, divide
from fossan_reduction import MASKS, cuts, downstream, truncate
from fossan_source import (CVP, GAMMA, K1, K2, K3, MU, PD, RHO, Segment, endpoints, check, XML)
from fossan_steady import ageing, rescale, steady


def vessel(children=()):
    return Segment("segment", .02, .003, .003, children, () if children else (1e8, 1e9, 1e-10))


def diamond():
    return {1: vessel((2, 3)), 2: vessel((4,)), 3: vessel((4,)), 4: vessel()}


class Network(unittest.TestCase):
    def test_identity(self):
        with TemporaryDirectory() as directory:
            f = Path(directory)/XML
            f.write_text("wrong")
            with self.assertRaises(ValueError):
                check(f, XML)

    def test_topology(self):
        segments = diamond()
        links = endpoints(segments)
        self.assertEqual(links, {1: (1, 2), 2: (2, 3), 3: (2, 3), 4: (3, 4)})
        self.assertEqual(set(MASKS), {5, 15, 25, 28, 31, 38, 43})
        self.assertTrue(all(len(set(mask)) == size for size, mask in MASKS.items()))
        self.assertEqual(cuts(segments, (1, 2, 3)), (2, 3))
        loads = {i: (2e8, 2e9, 2e-10) for i in (2, 3)}
        reduced = truncate(segments, (1, 2, 3), loads)
        self.assertEqual(segments[2].children, (4,))
        self.assertNotEqual(endpoints(reduced)[2][1], endpoints(reduced)[3][1])
        for invalid in ((1, 2), (1, 3, 4), (1, 3, 3), (1, 5)):
            with self.assertRaises(ValueError):
                cuts(segments, invalid)
        with self.assertRaises(ValueError):
            truncate(segments, (1, 2, 3), {2: loads[2]})
        with self.assertRaises(ValueError):
            truncate(segments, (1, 2, 3), {2: loads[2], 3: (-1., 1., 1.)})
        for bad in ({1: vessel(), 2: vessel((3,)), 3: vessel((2,))},
                    {1: vessel((2, 3)), 2: vessel((3,)), 3: vessel()},
                    {1: vessel((2, 2)), 2: vessel()}, {1: vessel((9,))}):
            with self.assertRaises(ValueError):
                endpoints(bad)

    def test_mean_state(self):
        segments = diamond()
        state = steady(segments, 1e-5)
        self.assertAlmostEqual(state[1].q, state[4].q, delta=1e-16)
        self.assertAlmostEqual(state[2].q, state[3].q, delta=1e-16)
        self.assertAlmostEqual(state[2].q, 5e-6, delta=1e-16)
        self.assertAlmostEqual(state[4].pout, CVP+1.1e9*1e-5, delta=1e-6)
        beta = 4./3.*(K1*math.exp(K2*.003)+K3)
        at = lambda p: math.pi*.003**2*(1+(p-PD)/beta)**2
        head = lambda p, q: p+.5*RHO*(q/at(p))**2
        for i, values in state.items():
            self.assertAlmostEqual(values.pin-values.pout, values.resistance*values.q, delta=1e-6)
            for j in segments[i].children:
                self.assertAlmostEqual(head(values.pout, values.q), head(state[j].pin, state[j].q),
                                       delta=1e-6)
        # Static-pressure control is a separate equation, with no kinetic head.
        control = steady(segments, 1e-5, dynamic=False)
        self.assertAlmostEqual(control[2].pin, control[1].pout, delta=1e-6)
        self.assertGreater(abs(control[2].pin-state[2].pin), 1.)
        refined = steady(segments, 1e-5, order=32)
        self.assertAlmostEqual(state[1].pin, refined[1].pin, delta=1e-6)
        with self.assertRaises(ValueError):
            steady(segments, 0.)

    def test_equivalent_compliance(self):
        seg = diamond()
        state = steady(seg, 1e-5)
        c = downstream(seg, state)
        distal = state[4].compliance+1e-10*1e9/(1.1e9+state[4].resistance)
        self.assertAlmostEqual(c[2]/distal, .5)
        self.assertAlmostEqual(c[3]/distal, .5)
        self.assertAlmostEqual(c[1]/(state[2].compliance+state[3].compliance+distal), 1.)
        state[2] = replace(state[2], q=-state[2].q)
        with self.assertRaisesRegex(ValueError, "recirculating"):
            downstream(seg, state)

    def test_scaling(self):
        seg = diamond()
        changed = rescale(seg, 1.1, .8)
        z, r, c = changed[4].rcr
        self.assertEqual(z, 1.e8)
        self.assertAlmostEqual((z+r)/1.1e9, 1.1)
        self.assertAlmostEqual(c/1.e-10, .8)
        aged, meta = ageing(seg, 1e-5)
        self.assertAlmostEqual((meta["cv_stiff"]+meta["cw_stiff"])/(meta["cv"]+meta["cw"]), .5)
        self.assertEqual(len(meta["mean_inlet_mmhg"]), 5)
        self.assertEqual(aged[4].rcr[0], seg[4].rcr[0])
        self.assertLess(abs(meta["mean_inlet_mmhg"][-1]-110), .05)
        with self.assertRaises(ValueError):
            rescale(seg, .01)

    def test_nested(self):
        cases = [configuration(diamond(), Case(r)) for r in (1, 2, 4, 8)]
        for k, cfg in enumerate(cases):
            self.assertEqual(cfg["network"][0]["M"], 5*2**k)
            self.assertEqual(cfg["solver"]["dt"], .0001/2**k)
            self.assertEqual(cfg["network"][0]["inlet_sampling"], "mean")
        with self.assertRaises(ValueError):
            configuration(diamond(), Case(3))


class Stenosis(unittest.TestCase):
    def test_split(self):
        item = dict(L=.052, Rp=.011, Rd=.00999, radiusType="linear_area", sn=1, tn=2)
        for mode in ("split", "coarctation", "inertial", "retained"):
            up, down = divide(item, mode, 3)
            short = mode in ("inertial", "coarctation")
            self.assertAlmostEqual(up["L"]+down["L"], .042 if short else .052)
            self.assertEqual(up["tn"], down["sn"])
            self.assertEqual(up["Rd"] != down["Rp"], short)
            self.assertEqual(up.get("stenosis", False), mode != "split")
            self.assertEqual(up.get("stenosis_inertia", False), mode == "inertial")
            self.assertNotIn("stenosis", down)
        self.assertEqual(item["tn"], 2)

    def test_signed_loss(self):
        r = .011
        q = np.tile(np.array([-2., 0., 1., 2.])*1e-5, 2)
        a0 = math.pi*r*r
        k1 = 8*math.pi*MU*(.83*.01+1.64*r)*16/a0**2
        k2 = .76*RHO*(3/a0)**2
        def wave(p):
            return Wave(np.array([0., .02]), np.column_stack([p]*2), np.column_stack([q]*2),
                        np.full((8, 2), a0))
        ref = q*0.+PD
        up = wave(ref+k1*q+k2*q*abs(q))
        down = wave(ref)
        cfg = dict(network=[{"stenosis": True, "Rd": r, "Ls": .01, "stenosis rate": .75,
                             "stenosis_inertia": False}], solver={"Period": .8})
        data = {"v18": up, "v18d": down}
        self.assertLess(stenosis(cfg, data)["eq24_gap_pa"], 1e-8)
        self.assertGreater(stenosis(cfg, data)["sampled_loss_j"], 0.)
        up.p[0, -1] += .01
        with self.assertRaises(ValueError):
            stenosis(cfg, data)


class Measurements(unittest.TestCase):
    def test_fields(self):
        x = np.linspace(0., .04, 7)
        u = x/.04
        radii = np.sqrt((1-u)*.003**2+u*.001**2)
        area = np.tile(math.pi*radii**2, (4, 1))
        data = Wave(x, np.ones_like(area)*PD, 0.*area, area)
        self.assertLess(wall(data, .003, .001), 1e-8)
        self.assertGreater(wall(data, .003, .001, profile="linear"), 100.)
        joins = junctions(endpoints(diamond()), dict.fromkeys(diamond(), data))
        self.assertEqual(joins, dict(junction_m3_s=0., junction_pa=0.))
        with self.assertRaises(ValueError):
            wall(replace(data, a=-area), .003, .001)

    def test_momentum(self):
        t = np.linspace(0., .8, 81)
        q0, a0 = 3.e-6, 4.e-5
        grad = 2.*math.pi*(GAMMA+2)*MU*q0/a0**2
        for fv in (False, True):
            x = np.array([0., .01, .03, .04]) if fv else np.linspace(0., .04, 6)
            p = np.tile(PD-grad*x, (len(t), 1))
            fields = Wave(x, p, np.full_like(p, q0), np.full_like(p, a0))
            self.assertAlmostEqual(momentum(t, fields, .8, fv)["residual_pa"], 0., delta=1e-9)
        with self.assertRaises(ValueError):
            momentum(t, replace(fields, x=np.array([0., .009, .03, .04])), .8, True)
        with self.assertRaises(ValueError):
            cycle(t, t, .9)
        self.assertAlmostEqual(mean(t, t*2., .8), .8)

    def test_axes(self):
        polygon = np.array([[0., 2.], [2., 4.], [2., 6.], [0., 4.]])
        np.testing.assert_allclose(centroid(polygon[::-1]), [1., 4.])
        np.testing.assert_allclose(continuous(polygon, [.5, 1.5]), [[.5, 3.5], [1.5, 4.5]])
        self.assertEqual(limits(15, 2), (65., 145.))
        with self.assertRaises(ValueError):
            centroid(polygon*0.)

    def test_normalization(self):
        p, q, a = np.array([90., 120.]), np.array([-6., 3.]), np.array([1., 2.])
        e = wave_error(p*1.1, q+1., a, p, q, a)
        self.assertAlmostEqual(e["q_avg_pct"], 100/3)
        self.assertAlmostEqual(e["p_avg_pct"], 10.)
        self.assertAlmostEqual(e["pulse_pct"], 10.)
        with self.assertRaises(ValueError):
            wave_error(p, q, a, p, -abs(q), a)

    def test_invalid_receipt(self):
        cfg = configuration(diamond(), Case(), cycles=2)
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"raw.csv"
            for value in ("nan", "1."):
                with path.open("w") as f:
                    writer = csv.writer(f)
                    writer.writerow(KEYS)
                    writer.writerow([1, 0, 8000, .8]+[value]*11+["", ""])
                with self.assertRaises(ValueError):
                    read_diagnostics(path, cfg["network"], cfg["solver"])


if __name__ == "__main__":
    unittest.main()
