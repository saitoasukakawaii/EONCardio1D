"""Offline TBADFlow fixtures. No experimental files, network or PDF packages."""
import csv
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile

import numpy as np

import tbadflow as tb
import tbadflow_data as data
import tbadflow_geometry as geo


class DataTests(unittest.TestCase):
    def test_phase_average(self):
        # Fixed samples span five complete beats. Reject one bad timestamp
        # even when the archive has the requested hash and channel count.
        rows = [f"{j/400} {j//400 + .25*(j%400)}" for j in range(2000)]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "file.zip"
            for valid in (True, False):
                with ZipFile(path, "w") as z:
                    for folder in data.LABELS.values():
                        for site in data.SITES:
                            if not valid and site == "F2":
                                rows[6] = rows[5]
                            z.writestr(f"cathPressure/{folder}/{folder}_{site}.txt", "\n".join(rows))
                with self.assertRaisesRegex(ValueError, "SHA"):
                    data.read_pressure(path)
                with patch.object(data, "PRESSURE_SHA", data.sha256(path.read_bytes()).hexdigest()):
                    if valid:
                        p = data.read_pressure(path)
                        self.assertEqual(set(p), set(data.LABELS))
                        np.testing.assert_array_equal(p["EX"]["F2"], 2.+.25*np.arange(400))
                        beats = data.read_pressure(path, keep_beats=True)["OR"]["T1"]
                        np.testing.assert_array_equal(beats, np.arange(5)[:, None]+.25*np.arange(400))
                    else:
                        with self.assertRaisesRegex(ValueError, "time grid"):
                            data.read_pressure(path)

    def test_signed_metrics(self):
        delta = np.zeros((5, 400))
        delta[1, 12] = 12.
        delta[4, 98] = -13.
        self.assertEqual(data.signed_peak(delta), {"mmHg": -13., "site": 5, "phase": .245})
        self.assertEqual(data.range_and_sign(delta)["positive_sample_fraction"], 1/2000)
        # Net volume ratio, including reverse flow. Do not average local percentages.
        q = np.array([[[5., -2.], [2., 1.]], [[4., 1.], [6., -2.]]])
        self.assertEqual(data.share(q), 60.)
        with self.assertRaisesRegex(ValueError, "undefined"):
            data.share(np.stack((q[0], -q[0])))
        with self.assertRaisesRegex(ValueError, "incomplete"):
            data._curves([])

    def test_net_flow_constraint(self):
        a = np.full((7, 20), 15.)
        b = np.full_like(a, 35.)
        a[0], b[0] = 54., 54.
        self.assertAlmostEqual(data.net_consistency(a, b)["minimum_rmse_ml_s"], 2.)
        a[0], b[0] = 50., 50.
        a[1] += 4.
        a[2] -= 4.
        bound = data.net_consistency(a, b)["minimum_rmse_ml_s"]
        self.assertAlmostEqual(bound**2, 32/10)
        np.testing.assert_array_equal(a[0], 50.)

    def test_section_loops(self):
        contour = np.array([[0., 0., 0.], [4., 0., 0.], [4., 3., 0.], [0., 3., 0.]])
        faces = []
        for a, b in zip(contour, np.roll(contour, -1, axis=0)):
            up = np.array([0., 0., 2.])
            faces.extend([[a, b, b+up], [a, a+up, b+up]])
        tri = np.array(faces)[::-1]
        (area, center), = geo.polygons(tri, .5)
        np.testing.assert_allclose([area, *center], [12., 2., 1.5])
        with self.assertRaisesRegex(ValueError, "nonmanifold"):
            geo.polygons(tri[:-1], .5)


class TransferTests(unittest.TestCase):
    def test_pressure_error_components(self):
        errors = np.array([[1., 2., 3., 2.], [6., 7., 4., 7.]])
        parts = tb.error_components(errors)
        self.assertEqual(parts["station_bias_mmHg"], [2., 6.])
        self.assertEqual(parts["global_bias_mmHg"], 4.)
        self.assertEqual(parts["spatial_rms_mmHg"], 2.)
        self.assertAlmostEqual(tb.rms(errors)**2, sum(v**2 for k, v in parts.items()
                                                     if k != "station_bias_mmHg"))

    def test_channels_and_units(self):
        fin = np.arange(20., dtype=float)-2.
        pout = 85.+np.arange(400.)*.001
        for label in data.LABELS:
            cfg = tb.model(label, fin, pout, 36)
            links, = cfg["dissection"]["nodeBoundaries"]
            self.assertEqual((links["type"], links["node"]), ("flow", 1))
            q = np.array(links["value"])
            np.testing.assert_allclose(q[:, 0], np.arange(21)/20.)
            np.testing.assert_allclose(q[:, 1]*1.e6, np.r_[fin, fin[0]])
            t, f, d = cfg["network"]
            for tube in (t, f):
                self.assertTrue({"inlet", "outlet", "Pinit"}.isdisjoint(tube))
                self.assertEqual(tube["Pd"], pout[0]*tb.MMHG)
            self.assertAlmostEqual(t["A0"][0]*1.e6, tb.AREA[label][0])
            self.assertAlmostEqual(f["A0"][-1]*1.e6, tb.AREA[label][9])
            np.testing.assert_allclose(np.array(d["outlet"]["value"])[:-1, 1]/tb.MMHG, pout)
        with self.assertRaises(ValueError):
            tb.model("OR", fin, pout, 36, cycles=2)
        with self.assertRaises(ValueError):
            tb.model("OR", fin, pout, 36, wall_friction="zielke", gamma=2.)
        cfg = tb.model("EX", fin, pout, 36, cycles=12, wall_friction="zielke")
        self.assertTrue(all("gamma_profile" not in t for t in cfg["network"]))
        self.assertEqual(cfg["solver"]["outputCycles"], 9)

    @patch.object(tb, "SAMPLES", 4)
    def test_exact_clocks_and_spatial_interpolation(self):
        cycles = 12
        rows = []
        for time in [0.]+[9.+k/4 for k in range(1, 13)]:
            for side, cells, length, intercept in [
                    ("D", 2, tb.DISTAL, 300.), ("F", 12, tb.LENGTH, 100.), ("T", 12, tb.LENGTH, 200.)]:
                for i in range(cells):
                    x = (i+.5)*length/cells
                    y = time+intercept+2*x
                    rows.append([time, side, i, x, y*1.e-6, -y*1.e-6, y*tb.MMHG])

        def calc(folder):
            path = Path(folder) / "fields.csv"
            with path.open("w", newline="", encoding="utf-8") as f:
                writer = csv.writer(f)
                writer.writerow(["time_s", "vessel", "cell", "x_m", "A_m2", "Q_m3_s", "p_Pa"])
                writer.writerows(reversed(rows))
            return tb.interpolate(path, 12, .01, cycles)

        with tempfile.TemporaryDirectory() as tmp:
            p, q, a = calc(tmp)
            self.assertEqual(p.shape, (2, 2, 5, 4))
            np.testing.assert_allclose(p, -q)
            np.testing.assert_allclose(p, a)
            for n in range(2):
                for lane, intercept in enumerate([200., 100.]):
                    np.testing.assert_allclose(p[n, lane], intercept+10.+n+np.arange(4)/4
                                               +2*(tb.X[:, None]+.01))
            rows[-1][0] = 11.75
            with self.assertRaisesRegex(ValueError, "cells or clocks"):
                calc(tmp)


if __name__ == "__main__":
    unittest.main()
