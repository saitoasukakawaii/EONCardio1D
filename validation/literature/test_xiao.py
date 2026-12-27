"""Small independent checks for the Xiao paper study. No external PDF needed."""
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from audit_xiao import face_traces, l2, metrics
from xiao_diastole import constants, periodic_pressure
from xiao_figures import SITES, black_points, caps, paint, red
from xiao_network import AORTA, BRANCHES, INLET, ROOT, full_model
from xiao_stations import GRIDS, POSITIONS, indices, interior
from xiao_sweep import setup


class Anatomy(unittest.TestCase):
    def test_example(self):
        import yaml
        path = ROOT/"input/xiao20/xiao20.yaml"
        cfg = yaml.safe_load(path.read_text())
        self.assertEqual(cfg, full_model(inlet="../uta_compare/uta_inlet.dat"))
        self.assertEqual((path.parent/cfg["network"][0]["inlet file"]).resolve(), INLET)
        self.assertNotIn("tuneWindKessel", cfg)
        self.assertTrue(all("flowPercent" not in v for v in cfg["network"]))
        self.assertEqual([sum(v["M"] for v in setup(k)["network"])
                          for k in ("g4", "g2", "g1", "g05", "g025")],
                         [232, 455, 901, 1801, 3601])
        with self.assertRaises(ValueError):
            full_model(mode="fit")

    def test_inlet(self):
        ts, q = np.loadtxt(INLET).T
        self.assertTrue(np.all(np.diff(ts) > 0.))
        self.assertEqual((ts[0], ts[-1], ts[q.argmin()]), (0., .955, .3229))
        self.assertAlmostEqual(q[0], q[-1], 14)
        self.assertAlmostEqual((q[1:]+q[:-1])@np.diff(ts)*30000/.955, 6.16975167, 7)

    def test_ten_branches(self):
        cfg = full_model(mode="broyden")
        net = cfg["network"]
        self.assertEqual(len(net), 20)
        self.assertEqual([v["sn"] for v in net[10:]], [2, 3, 4, 6, 7, 8, 9, 10, 11, 11])
        self.assertEqual(len({v["tn"] for v in net}), 20)
        self.assertTrue({v for v, _ in SITES.values()} <= {v["label"] for v in net})
        for i, (_, rp, rd, cp, cd) in enumerate(AORTA):
            v = net[i]
            self.assertAlmostEqual(v["Rp"]*1000, rp)
            self.assertAlmostEqual(v["Rd"]*1000, rd)
            for r, c in ((rp, cp), (rd, cd)):
                self.assertLess(abs(13.3/(2.*r)**.3-c), .009)
        for v in net[10:]:
            speed = 13.3/(2000*v["Rd"])**.3
            self.assertLess(abs(v["R1"]*math.pi*v["Rd"]**2/(1060.*speed)-1.), .000009)
            self.assertAlmostEqual(v["Cc"]*v["R2"], .92261, 4)
        self.assertAlmostEqual(sum(v["flowPercent"] for v in net[10:]), 1., 14)
        self.assertAlmostEqual(sum(b[-1] for b in BRANCHES), 100.01, 12)

    def test_compliance_integral(self):
        cfg = full_model()
        for nearly_flat in (False, True):
            if nearly_flat:
                cfg["network"][0]["Rd"] = np.nextafter(cfg["network"][0]["Rp"], 0.)
            resistance, tube, distal, w = constants(cfg)
            numeric = 0.
            for v in cfg["network"]:
                r = np.linspace(v["Rp"], v["Rd"], 10001)
                speed = 13.3/(2000*r)**.3
                c = math.pi*r**2/(1060.*speed**2)
                numeric += v["L"]*.5*(c[1:]+c[:-1]).mean()
            self.assertLess(abs(tube/numeric-1.), 2.e-10)
            self.assertLess(abs(resistance/115822260.889-1.), 1.e-10)
            self.assertAlmostEqual(w.sum(), sum(v["R1"]*v["Cc"]*v["R2"]/(v["R1"]+v["R2"])
                                              for v in cfg["network"][10:]), 13)
            self.assertLess(abs(distal/7.96579427e-9-1.), 1.e-9)
        for change in (dict(Pout=1.), dict(R1=float("nan")), dict(R2=0.), dict(Cc=-1.)):
            cfg = full_model()
            cfg["network"][-1].update(change)
            with self.assertRaises(ValueError):
                constants(cfg)

    def test_bracket_interior(self):
        for key in GRIDS:
            for vessel in interior(key)["network"]:
                cells = indices(vessel)
                self.assertEqual(cells, [int(f*vessel["M"]) for f in vessel["outputIndex"]])
                for f in POSITIONS.get(vessel["label"], ()):
                    x = np.array(vessel["outputIndex"])
                    self.assertAlmostEqual(np.interp(f, x, 2.*x+1.), 2.*f+1.)


class Eq28(unittest.TestCase):
    def test_closed_form_and_convergence(self):
        period, rt, ct = .955, 1.17e8, 1.53e-8
        q, v = 1.03e-4, 2.e-5
        omega = 2.*math.pi/period
        errors = []
        for steps in (32, 64, 128, 256, 512, 1024):
            j = np.arange(steps)
            t = (j+.18*np.cos(2.*np.pi*j/steps))*(period/steps)
            # A steady component plus a single harmonic, including the
            # derivative of stored volume and its independent phase.
            exact = q*rt+np.real((q+omega*v)*rt/(1.+1j*omega*rt*ct)*np.exp(1j*omega*t))
            p = periodic_pressure(t, q*(1.+np.cos(omega*t)), v*np.sin(omega*t), period, rt, ct)
            errors.append(np.max(abs(p-exact)))
        self.assertLess(errors[-1], .0035)
        for a, b in zip(errors, errors[1:]):
            self.assertTrue(3.8 < a/b < 4.2, errors)

    def test_dc_and_wrap(self):
        t = np.array([.12, .21, .53, .99])
        for c in (1.e-5, .4, 1.e6):
            p = periodic_pressure(t, np.full(4, .7), np.full(4, 6.), 1., 3., c)
            np.testing.assert_allclose(p, 2.1, rtol=1.e-12)
        args = [t, [0., 1., .2, -.1], [.5, -.2, .1, 0.], 1., 3., .02]
        solution = periodic_pressure(*args)
        rotated = [np.r_[t[1:], t[0]+1.], *[np.roll(x, -1) for x in args[1:3]], *args[3:]]
        np.testing.assert_allclose(periodic_pressure(*rotated), np.roll(solution, -1), atol=1.e-12)

    def test_invalid(self):
        for i, val in [(0, [0., 0.]), (0, [0., 1.]), (1, [1.]), (1, [np.nan, 1.]),
                       (2, [np.inf, 0.]), (3, 0.), (4, -.01), (5, 0.)]:
            args = [[.1, .8], [.5, .7], [0., .2], 1., 1., .1]
            args[i] = val
            with self.assertRaises(ValueError):
                periodic_pressure(*args)


class Digitisation(unittest.TestCase):
    def test_wrong_source_before_parser(self):
        with TemporaryDirectory() as d:
            path = Path(d)/"wrong.pdf"
            path.write_bytes(b"%PDF")
            with self.assertRaisesRegex(ValueError, "unexpected Xiao"):
                paint(path)

    def test_dash_direction(self):
        def box(x):
            return [(x, .416), (x+3, .416), (x+3, -.416), (x, -.416)]
        # One side matches the nominal stroke width better than either
        # cap. The cap is found by its direction relative to path closure.
        skew = [*box(0.)[:3], (3.-.8315, -.416), (0., -.416)]
        np.testing.assert_allclose(caps(skew), [[0., 0.], [3., 0.]])
        joined = black_points([skew, box(3.), box(9.)])
        np.testing.assert_allclose(joined[:, 0], [0., 3., 6., 9., 12.])
        for defect in ([], [[(0., 1.), (1., 1.)]], [box(3.), box(1.)],
                       [[(0., 0.), (0., 1.), (4., 1.), (4., 0.)]]):
            with self.assertRaises(ValueError):
                black_points(defect)

    def test_envelope(self):
        contour = [(0., 1.), (1., 2.), (1., 4.), (0., 3.)]
        x = np.arange(.1, 1., .1)
        y, thickness = red([contour], x)
        np.testing.assert_allclose(y, 2.+x)
        np.testing.assert_allclose(thickness, 1.)
        for invalid in ([.1, .1], [.4, .1], [-1., .5], [.3, np.nan]):
            with self.assertRaises(ValueError):
                red([contour], invalid)

    def test_signed_extrema(self):
        np.testing.assert_allclose(metrics([-3., 1., 9.], [-2., 0., 10.], False),
                                   [10., 10., -10., -10.])
        np.testing.assert_allclose(metrics([9., 14.], [10., 12.], True),
                                   [100.*(.1+1./6.)/2., 100./6., 100./6., -10.])
        for x, y in (([1.], [0.]), ([1., 2.], [1.]), ([1.], [np.nan])):
            with self.assertRaises(ValueError):
                metrics(x, y, True)
            with self.assertRaises(ValueError):
                l2(x, y)

    def test_faces_roundtrip(self):
        with TemporaryDirectory() as d:
            folder = Path(d)
            (folder/"results").mkdir()
            vessel = dict(label="tube", L=.01, Rp=.01, Rd=.009)
            solver = dict(Period=1., cycles=2, dt=.25, OUTPUTNSTEP=3)
            cfg = dict(solver=solver, network=[vessel])
            # Global stride 3 saves steps 6 and 8 (forced cycle end).
            data = np.array([[t, x, 0.] for t in [1.5, 2.] for x in [0., .01]])
            for tag, vals in (("Q", .001), ("P", 9500.), ("A", [math.pi*r*r for r in [.01, .009]*2])):
                data[:, 2] = vals
                np.savetxt(folder/"results"/f"tube_{tag}face.dat", data)
            time, _, mismatch = face_traces(folder, cfg)
            np.testing.assert_array_equal(time, [.375, .875])
            self.assertLess(mismatch, 1.e-7)
            for k, x in ((0, 1.6), (1, .002), (2, 0.), (2, np.nan)):
                broken = data.copy()
                broken[1, k] = x
                np.savetxt(folder/"results/tube_Aface.dat", broken)
                with self.assertRaises(ValueError):
                    face_traces(folder, cfg)


if __name__ == "__main__":
    unittest.main()
