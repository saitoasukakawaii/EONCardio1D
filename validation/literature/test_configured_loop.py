"""Independent fixtures for the native closed-loop evidence reader."""
import csv
import math
from pathlib import Path
import tempfile
import unittest

import numpy as np
import yaml

from audit_configured_loop import audit
from closed_loop_refinement import Fields, compare
from prepare_coupled_cases import generate


class TestConfiguredLoop(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.config = dict(case_id="rest", scope="audit fixture", phases=20, max_cycles=5,
                           bindings=[dict(node1d=7, node0d="P")],
                           max_macro_dt_s=.04, max_0d_dt_s=.008)
        p = 80 * 133.322387415
        self.config_file()
        self.write("zero-d", dict(hr=75, modules=[
            dict(type="C", name="C", C=1., Vinit=80.),
            dict(type="Pressure", name="P", P=80.),
            {"type":"R", "name":"leg", "from":"C", "to":"P", "R":1.}]))
        self.write("one-d", dict(blood={"sigma":.5}, solver={"Period":.8}, network=[
            dict(label="tube", M=1, R0=.01, E=7.e5, h0=.001, Pd=p, L=.1, sn=7, tn=8,
                 inlet="external")]))
        channels = ["p0_C","v0_C","p0_P","v0_P","q0_leg","a1_tube_0","p1_tube_0","q1_tube_0"]
        floors = [133.322,1.e-6,133.322,1.e-6,1.e-6,1.e-8,133.322,1.e-8]
        self.table("scales", [["channel","floor"], *zip(channels, floors)])
        area = math.pi * .01**2
        self.table("phases", [["cycle","phase","t",*channels]] + [
            [i//20+1, (i%20+1)/20, (i+1)*.04, p, 80.e-6, p, 0., 0., area, p, 0.]
            for i in range(100)])
        step = ("t0 t1 dt v1_before v1_after v0_before v0_after rejected n1 n0 "
                "iterations evaluations jacobians backtracks reused fallback p_7 dv1_7 dv0_7 w1_7 w0_7")
        self.table("steps", [step.split()] + [
            [i*.04,(i+1)*.04,.04,.1*area,.1*area,80.e-6,80.e-6,0,1,5,0,2,0,0,0,0,p,0.,0.,0.,0.]
            for i in range(100)])
        self.table("cycles", [["cycle","relative_error","stable","converged"],[1,"",0,0]] +
                   [[i,0,i-1,int(i==5)] for i in range(2,6)])

    def write(self, name, data):
        (self.root / (name+".yaml")).write_text(yaml.safe_dump(data), encoding="utf-8")

    def config_file(self):
        self.write("case", self.config)

    def rows(self, name):
        with (self.root / (name+".csv")).open(newline="") as f:
            return list(csv.reader(f))

    def table(self, name, rows):
        with (self.root / (name+".csv")).open("w", newline="") as f:
            csv.writer(f).writerows(rows)

    def corrupt(self, name, column, value):
        return self.change(name, column, value, True)

    def change(self, name, column, value, raises=False):
        rows = self.rows(name)
        altered = [r.copy() for r in rows]
        # Alter every beat at the same phase to keep periodicity exact.
        # Only the physical checks should catch a repeated bias.
        for i in (range(1, len(rows), 20) if name=="phases" else [1]):
            altered[i][rows[0].index(column)] = value
        self.table(name, altered)
        if raises:
            with self.assertRaises(ValueError, msg=column):
                audit(self.root, False)
        else:
            self.assertFalse(audit(self.root, False)["pass"], column)
        self.table(name, rows)

    def test_valid_and_legacy(self):
        result = audit(self.root, False)
        self.assertTrue(result["pass"])
        self.assertEqual(result["grid"]["0d_substeps"], 500)
        self.assertEqual(result["grid"]["accepted_attempt_counters"]["evaluations"], 200)
        with self.assertRaises(ValueError):
            audit(self.root, True)
        self.table("steps", [r[:8]+r[16:] for r in self.rows("steps")])
        legacy = audit(self.root, False)
        self.assertTrue(legacy["pass"])
        self.assertIsNone(legacy["grid"]["0d_substeps"])
        self.config["interface_solver"] = "broyden"
        self.config_file()
        with self.assertRaises(ValueError):
            audit(self.root, False)

    def test_corrupt_step_controls(self):
        for name, value in (("n1",1.5),("n0",4),("rejected",-1),("reused",1),
                            ("evaluations",1),("iterations",1),("jacobians",1),
                            ("fallback",1),("dt",.041),("backtracks",.2),("p_7","nan")):
            self.corrupt("steps", name, value)

    def test_bad_physical_values(self):
        for name in ("v1_before","v1_after","v0_before","v0_after","dv1_7","dv0_7","w1_7","w0_7","p_7"):
            self.change("steps", name, 1.)
        for name in ("p0_C","p0_P","q0_leg","a1_tube_0","p1_tube_0"):
            self.change("phases", name, 1.)
        self.corrupt("phases", "v0_P", .001)
        self.corrupt("phases", "a1_tube_0", 0.)

    def test_cycle_and_scale(self):
        self.corrupt("cycles", "converged", 1)
        self.corrupt("phases", "phase", 0.)
        self.corrupt("scales", "floor", 1.e12)
        self.corrupt("scales", "channel", "v0_C")

    def test_incomplete_or_extended(self):
        steps = self.rows("steps")
        extra = steps[-1].copy()
        extra[:2] = ["4.","4.04"]
        for invalid in (steps[:-1], steps+[extra], steps[:50]+steps[51:]):
            self.table("steps", invalid)
            with self.assertRaises(ValueError):
                audit(self.root, False)

    def test_missing_and_duplicate_channels(self):
        rows = self.rows("phases")
        for invalid in ([r[:-1] for r in rows], [r+[r[-1]] for r in rows]):
            self.table("phases", invalid)
            with self.assertRaises(ValueError):
                audit(self.root, False)

    def test_invalid_solver_and_mesh(self):
        for kw in (dict(cells=0), dict(macro_step=math.inf), dict(rk4_step=0.),
                   dict(interface_solver="other"), dict(vein_reconstruction="other"), dict(cells=True)):
            with self.assertRaises(ValueError):
                generate(self.root/"absent", self.root/"output", **kw)


class TestRestriction(unittest.TestCase):
    def test_nested_finite_volumes(self):
        a = Fields(1, ["q1_a_0","p1_b_0","p0_X"], np.ones(3), np.array([[[3.,5.,20.]]]))
        # Deliberately scramble columns and include cancellation at a face.
        b = Fields(2, ["p0_X","q1_a_1","p1_b_0","p1_b_1","q1_a_0"], np.ones(5),
                   np.array([[[20.,8.,6.,4.,-2.]]]))
        self.assertEqual(compare(a,b)["max_scaled"], 0.)
        b.phases[0,0,1] = 10.
        result = compare(a,b)
        self.assertEqual(result["worst"]["channel"], "q1_a_0")
        self.assertAlmostEqual(result["max_scaled"], .25)
        b.floors[0] = 2.
        with self.assertRaises(ValueError):
            compare(a,b)

    def test_earlier_beat_and_floors(self):
        a = Fields(1, ["q1_a_0"], np.ones(1), np.array([[[.1]], [[.2]]]))
        b = Fields(1, ["q1_a_0"], np.ones(1), np.array([[[.3]], [[.2]], [[.5]]]))
        self.assertEqual(compare(a,b)["max_scaled"], 0.)
        with self.assertRaises(ValueError):
            compare(a,b,all_cycles=True)
        b.phases = b.phases[:2]
        self.assertAlmostEqual(compare(a,b,all_cycles=True)["max_scaled"], .2)
        a.cells = 2
        with self.assertRaises(ValueError):
            compare(a,b)


if __name__ == "__main__":
    unittest.main()
