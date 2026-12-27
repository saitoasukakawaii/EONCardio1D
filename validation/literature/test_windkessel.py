"""Study controls and audit rejection tests. No large network runs required."""
import copy
import json
import math
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import yaml

from audit_windkessel import check_export, inlet_statistics, replay_stats
from verify_windkessel import holdout, indexed, tables
from windkessel_sweep import (CASES, STRATEGIES, applies, case_setup, completed,
                              inventory, run_case, sha)
from xiao_sweep import TUNING, setup


class Controls(unittest.TestCase):
    def test_policies_not_inherited(self):
        pairs = [(n, k) for n in CASES for k in STRATEGIES if applies(n, k)]
        self.assertEqual(len(pairs), 44)
        for network, key in pairs:
            cfg, _ = case_setup(network, key)
            opt = cfg["tuneWindKessel"]
            for term in ("warmStart", "update", "splitTol", "finalLoadTol", "splitRelaxation"):
                self.assertEqual(opt.get(term), STRATEGIES[key].get(term), (network, key, term))
            if key == "legacy":
                self.assertTrue(opt["reportLoads"])
            for v in cfg["network"]:
                if v.get("outletType") == "wk3":
                    self.assertEqual(v.get("wk3_integration") == "exponential_mean", key == "exponential")
        for variant, method in TUNING.items():
            self.assertEqual(setup(variant), case_setup("xiao20", method)[0])

    def test_only_loads_and_duration_may_change(self):
        cfg, _ = case_setup("xiao20", "split")
        cold = copy.deepcopy(cfg)
        cold.pop("tuneWindKessel")
        for v in cold["network"][10:]:
            v.pop("flowPercent")
            v["R2"] *= 1.05
        cold["solver"].update(cycles=18, outputCycles=17)
        check_export(cfg, cold)
        for k, v, group in (("R1", -1., "end"), ("Cc", math.nan, "end"),
                            ("E", 4.e5, "end"), ("flowPercent", .35, "end"),
                            ("dt", .001, "solver"), ("outputCycles", 2, "solver"),
                            ("cycles", 1, "solver"), ("mu", .01, "blood")):
            broken = copy.deepcopy(cold)
            target = broken["network"][-1] if group == "end" else broken[group]
            target[k] = v
            with self.assertRaises(ValueError):
                check_export(cfg, broken)

    def test_resume_rejects_wrong_inventory_and_inflow(self):
        with TemporaryDirectory() as d:
            path = Path(d)
            cfg, inlet = case_setup("cca", "legacy")
            for name in inventory(cfg, inlet):
                file = path/name
                file.parent.mkdir(parents=True, exist_ok=True)
                file.write_bytes(b"fixture")
            shutil.copyfile(inlet, path/inlet.name)
            shutil.copyfile(inlet, path/"hold"/inlet.name)
            (path/"case.yaml").write_text(yaml.safe_dump(cfg))
            digests = {f: sha(path/f) for f in inventory(cfg, inlet)}
            receipt = path/"files.json"
            receipt.write_text(json.dumps(digests))
            completed(path, "cca", "legacy")
            (path/"tuneWK.log").write_text("modified")
            with self.assertRaises(ValueError):
                completed(path, "cca", "legacy")
            (path/"tuneWK.log").write_bytes(b"fixture")
            digests.pop("tuneWK.log")
            digests["unexpected"] = sha(path/"case.yaml")
            receipt.write_text(json.dumps(digests))
            with self.assertRaises(ValueError):
                completed(path, "cca", "legacy")

    def test_failed_runs_preserve_logs_without_publishing(self):
        with TemporaryDirectory() as d:
            folder = Path(d)
            with patch("windkessel_sweep.launch", side_effect=RuntimeError("simulation error")):
                for _ in range(2):
                    with self.assertRaisesRegex(RuntimeError, "simulation error"):
                        run_case(Path("unavailable"), folder, "cca", "legacy")
            self.assertFalse((folder/"cca/legacy").exists())
            self.assertEqual(len(list((folder/"cca").glob(".legacy-*/case.yaml"))), 2)


class IndependentAudit(unittest.TestCase):
    def test_triangular_drive(self):
        with TemporaryDirectory() as d:
            source = Path(d)/"input.dat"
            # Linear wrap from the last sample to the first. The two
            # analytic half-period solutions give the stated fixed point.
            source.write_text("0 0\n.5 2\n")
            mean, volume, convolution = inlet_statistics(source, 1., {})
            self.assertAlmostEqual(mean, 1.)
            self.assertAlmostEqual(volume, 1.)
            for tau in (.3, 1., 16.):
                self.assertAlmostEqual(convolution(tau), 4.*tau*math.tanh(.25/tau), 12)
            for bad in ("0 2\n0 1", "0 0\n.3 nan", "0 .3\n1.01 4", "0 1\n.1 1"):
                source.write_text(bad)
                with self.assertRaises(ValueError):
                    inlet_statistics(source, 1., {})

    def test_euler_transient(self):
        # Single held explicit Euler step at Q=1. R1=1, R2=2, C=1.
        # Pc: 0 -> 1. Mean pressure = 1. Periodic pressure = 3.
        r = dict(stage="cold", method="explicit_euler", R1=1., R2=2., Cc=1., Pout=0.,
                 Pc_start=0., Pc_end=1., T=1., tau=2., retained=.5, steps=1,
                 Pc_periodic=2., Qmean=1., replay_error=0., Pmean=1.,
                 Pmean_periodic=3., residual=.2)
        replay_stats(r, 10., 1.)
        for key in ("Pc_start", "Pmean", "retained", "residual", "tau", "replay_error"):
            with self.assertRaises(ValueError):
                replay_stats(dict(r, **{key: float(r[key])+.02}), 10., 1.)

    def test_missed_after_release(self):
        case = dict(network="cca", holdout=30, cold=9, load_cold=.0001,
                    release_pd_error=0., release_pulse_error=.009, final_pd_error=0.,
                    final_pulse_error=.009, tolerance=.01, max_tail_error=.01,
                    final_split_error=0., tail_split_error=.001, split_tolerance=.002,
                    first_miss="12")
        rows = [dict(cycle=i, load=.0001 if i <= 9 else "", released=int(i == 9),
                     error_pd=0., error_pulse=.01 if i == 12 else .009,
                     error_split=.001 if i == 14 else 0.) for i in range(1, 31)]
        holdout(case, rows)
        for change in (dict(first_miss=""), dict(split_tolerance=.001), dict(cold=10)):
            with self.assertRaises(ValueError):
                holdout(dict(case, **change), rows)

    def test_output_checksums_and_duplicate_rows(self):
        with TemporaryDirectory() as d:
            path = Path(d)/"cases.csv"
            path.write_text("id,flow\n1,2\n")
            record = dict(outputs={"cases.csv": sha(path)})
            rows = tables(path.parent, record, ["cases"])["cases"]
            indexed(rows, ["id"], [("1",)])
            with self.assertRaises(ValueError):
                indexed(rows+rows, ["id"], [("1",)])
            path.write_text("id,flow\n1,3\n")
            with self.assertRaisesRegex(ValueError, "changed table"):
                tables(path.parent, record, ["cases"])


if __name__ == "__main__":
    unittest.main()
