"""Native arm/wrist network checks. Run with the built solver as argv[1]."""
import csv
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

SOURCE = Path(__file__).resolve().parents[1] / "input/cuff"
EXE = Path(sys.argv.pop(1)).resolve()


class Cuff(unittest.TestCase):
    def simulate(self, name, changes=(), error=None):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        work = Path(temp.name)
        shutil.copy(SOURCE / "pressure.txt", work)
        cfg = (SOURCE / (name + ".yaml")).read_text()
        for old, new in changes:
            self.assertIn(old, cfg)
            cfg = cfg.replace(old, new)
        (work / "case.yaml").write_text(cfg)
        result = subprocess.run([EXE, "-i", "case.yaml"], cwd=work, timeout=90,
                                env={**os.environ, "OMP_NUM_THREADS": "2"},
                                capture_output=True, text=True)
        out = work / ("results_" + name)
        if error:
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(error, result.stderr)
            self.assertFalse((out / "cuff.csv").exists())
            return
        self.assertEqual(result.returncode, 0, result.stderr)
        return out

    def verify(self, name, vessels, air):
        out = self.simulate(name)
        with (out / "cuff.csv").open() as stream:
            samples = [list(map(float, r)) for r in list(csv.reader(stream))[1:]]
        self.assertGreater(samples[-1][0], 7.9)
        for t, cmd, pressure, dv, residual in samples:
            self.assertLess(residual, 1.e-9)
            ref = max(0., min(150., 75.*(t-1.), 50.*(7.-t)))
            self.assertAlmostEqual(cmd, ref, places=9)
            if cmd == 0:
                self.assertEqual(pressure, 0)
            else:
                self.assertAlmostEqual(pressure, max(0., (760.+ref)*air/(air-dv)-760.), places=8)

        ratios = []
        for vessel, radius, transfer in vessels:
            def middle(field):
                rows = (out / f"{vessel}_{field}.dat").read_text().splitlines()
                self.assertEqual(len(rows), 5*len(samples))
                return [float(row.split()[2]) for row in rows[2::5]]
            area, flow, blood = (middle(field) for field in ("A", "Q", "P"))
            for (_, _, pressure, _, _), a, p in zip(samples, area, blood):
                ptm = p/133.322 - transfer*pressure
                ratio = math.exp(.04*ptm) if ptm <= 0 else 3.-2.*math.exp(-.02*ptm)
                self.assertGreater(a, 0)
                self.assertAlmostEqual(a, math.pi*radius**2*ratio, delta=5.1e-11)

            def mean(values, start):
                window = [(s[0], y) for s, y in zip(samples, values) if start <= s[0] < start+1]
                return sum((x1-x0)*(y0+y1)/2 for (x0,y0),(x1,y1) in zip(window, window[1:])) / (
                    window[-1][0]-window[0][0])
            self.assertGreater(mean(flow, 0), 0)
            ratios.append(mean(flow, 3)/mean(flow, 0))
            self.assertTrue(0 < ratios[-1] < .4)
            self.assertLess(mean(area, 3), .2*mean(area, 0))
            self.assertAlmostEqual(mean(flow, 7)/mean(flow, 0), 1., delta=.08)
        return ratios

    def test_arm(self):
        self.verify("arm", [("brachial", .001197, 1.)], 180.)

    def test_shared_wrist(self):
        radial, ulnar = self.verify("wrist", [("radial", .00076, 1.), ("ulnar", .00070, .85)], 70.)
        self.assertLess(radial, ulnar)

    def test_zero_transfer(self):
        out = self.simulate("arm", [("transmission: 1", "transmission: 0")])
        with (out / "cuff.csv").open() as stream:
            samples = list(csv.DictReader(stream))
        self.assertEqual(max(float(r["cuff_mmhg"]) for r in samples), 150.)
        self.assertTrue(all(float(r["displacement_ml"]) == 0 for r in samples))
        area = (out / "brachial_A.dat").read_text().splitlines()[2::5]
        self.assertGreater(min(float(r.split()[2]) for r in area), 1.e-5)

    def test_uniform_high_pressure(self):
        # Retain the abrupt edge and low outlet pressure of the failed legacy run.
        plateaus = []
        for m, peak in ((20, 150), (41, 150), (41, 200)):
            out = self.simulate("arm", [("M: 41, edge_fraction: 0.2", f"M: {m}, edge_fraction: 0"),
                                        ("peak_mmhg: 150", f"peak_mmhg: {peak}")])
            with (out / "junctions.csv").open() as f:
                counts = next(csv.DictReader(f))
            for key in ("sonic", "shocks", "fans"):
                self.assertGreater(int(counts[key]), 0)
            self.assertLess(float(counts["max_mass_error_m3_s"]), 1.e-13)
            self.assertGreater(float(counts["constraint_J"]), 0)
            with (out / "cuff.csv").open() as f:
                samples = [list(map(float, r)) for r in list(csv.reader(f))[1:]]
            self.assertLess(max(r[-1] for r in samples), 1.e-9)
            self.assertEqual(max(r[1] for r in samples), peak)
            self.assertGreater(samples[-1][0], 7.9)
            def middle(field):
                lines = (out / f"brachial_{field}.dat").read_text().splitlines()[2::5]
                self.assertEqual(len(lines), len(samples))
                return [float(row.split()[2]) for row in lines]
            self.assertGreater(min(middle("A")), 0.)
            flows = middle("Q")
            def mean(t):
                pairs = [(r[0], q) for r, q in zip(samples, flows) if t <= r[0] < t+1]
                integral = sum((b-a)*(u+v)/2 for (a,u),(b,v) in zip(pairs,pairs[1:]))
                return integral/(pairs[-1][0]-pairs[0][0])
            self.assertAlmostEqual(mean(7)/mean(0), 1., delta=.08)
            self.assertTrue(0. < mean(3)/mean(0) < .1)
            plateaus.append(mean(3))
        self.assertAlmostEqual(plateaus[0]/plateaus[1], 1., delta=.04)
        self.assertLess(plateaus[2], .1*plateaus[1])

    def test_expansion_loss(self):
        out = self.simulate("arm", [("Ccfl: 0.45", "Ccfl: 0.45, junctionExpansion: 1"),
                                    ("edge_fraction: 0.2", "edge_fraction: 0")])
        with (out / "junctions.csv").open() as f:
            self.assertGreater(float(next(csv.DictReader(f))["loss_J"]), 0.)

    def test_invalid(self):
        self.simulate("arm", [("inflate_s: 2", "inflate_s: 0")], "Invalid cuff timing")
        self.simulate("arm", [("edge_fraction: 0.2", "edge_fraction: 0.01")], "Cuff edge")
        self.simulate("arm", [("transmission: 1", "transmission: 2")], "transmission")
        self.simulate("arm", [("cycles: 8", "cycles: 5")], "through release")


if __name__ == "__main__":
    unittest.main()
