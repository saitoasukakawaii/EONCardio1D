"""Run the ordinary (non-transport) executable in isolated working directories."""
import argparse
import csv
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import yaml


ROOT = Path(__file__).resolve().parents[1]
EXE = ROOT / "build/HREATS-TFBLAB"
BACKEND = None
LEGACY_SST = True
CASE_TIMEOUT = 180


class Regression(unittest.TestCase):
    def run_case(self, source, configure=None, failure=None, setup=None, thread_limit=8):
        path = ROOT / "input" / source
        cfg = yaml.safe_load(path.read_text())
        if configure:
            configure(cfg)
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        work = Path(tmp.name)
        cfg["outputDir"] = "results"
        for vessel in cfg["network"]:
            if "inlet file" in vessel:
                name = vessel["inlet file"]
                shutil.copyfile(path.parent / name, work / name)
        (work / "case.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False))
        if setup:
            setup(work)
        old_yaml = {p.name: p.read_bytes() for p in work.glob("*_new.yaml")}
        with (work / "run.log").open("w") as log:
            result = subprocess.run(
                [EXE, "-i", "case.yaml"] + (["--backend", BACKEND] if BACKEND else []),
                # A native Windows diagnostic can contain an ANSI path even
                # when the Python test runner is in UTF-8 mode.
                cwd=work, timeout=CASE_TIMEOUT, text=True, errors="backslashreplace",
                env={**os.environ, "OMP_NUM_THREADS": "2",
                     "OMP_THREAD_LIMIT": str(thread_limit), "OMP_DYNAMIC": "FALSE"},
                stdout=log, stderr=subprocess.PIPE, check=False,
            )
            log.write(result.stderr)
        if failure:
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(failure, result.stderr)
            self.assertEqual(old_yaml, {p.name: p.read_bytes() for p in work.glob("*_new.yaml")})
        else:
            self.assertEqual(result.returncode, 0, result.stderr)
            if BACKEND:
                self.assertIn(f"Backend: {BACKEND}", (work / "run.log").read_text())
        return cfg, work

    def test_vein_pulse(self):
        def run(direct):
            def configure(cfg):
                v = cfg["network"][0]
                if direct:
                    del v["hR"], v["E"]
                    v["K"] = 100/3
            _, work = self.run_case("vein/vein.yaml", configure)
            def rows(field):
                path = work / f"results/vein_{field}.dat"
                return [list(map(float, line.split())) for line in path.read_text().splitlines()]
            p, a, c = map(rows, ("P", "A", "C"))
            self.assertEqual(len(p), len(a))
            self.assertEqual(len(p), len(c))
            self.assertGreater(len(a), 100)
            a0 = math.pi*.003**2
            self.assertLess(min(row[2] for row in a), .98*a0)
            self.assertGreater(max(row[2] for row in a), 1.02*a0)
            for (t,x,pa),(ta,xa,area),(tc,xc,speed) in zip(p,a,c):
                self.assertEqual((t,x), (ta,xa))
                self.assertEqual((t,x), (tc,xc))
                r = area/a0
                # Text areas are rounded to 1e-10 m^2.
                self.assertAlmostEqual(pa, 66.661+100/3*(r**10-r**-1.5), delta=.001)
                self.assertAlmostEqual(speed, math.sqrt(100/3/1050*(10*r**10+1.5*r**-1.5)),
                                       delta=8e-6)
            return p
        derived = run(False)
        direct = run(True)
        self.assertEqual(len(derived), len(direct))
        for left, right in zip(derived, direct):
            self.assertAlmostEqual(left[2], right[2], delta=1e-7)

    def test_vein_taper_rest(self):
        # A spatially varying K, a collapsed state and a closed distal end.
        for pressure in (66.661, 25.0, 130.0):
            with self.subTest(pressure=pressure):
                def configure(cfg):
                    v = cfg["network"][0]
                    del v["hR"], v["R0"]
                    v.update(h0=.0003, Rp=.003, Rd=.004, Pinit=pressure, RT=1)
                    cfg["solver"]["OUTPUTNSTEP"] = 10
                def setup(work):
                    (work / "inlet_pressure.dat").write_text(f"0 {pressure}\n")
                _, work = self.run_case("vein/vein.yaml", configure, setup=setup)
                for field, expected in (("P",pressure), ("U",0), ("Q",0)):
                    path = work / f"results/vein_{field}.dat"
                    values = [float(line.split()[2]) for line in path.read_text().splitlines()]
                    self.assertTrue(values)
                    self.assertLess(max(abs(x-expected) for x in values), 1e-8)

    def test_vein_wk_equilibrium(self):
        def configure(cfg):
            cfg["network"][0].update(K=5., Pext=1333.22, Pinit=1329.1073224594475,
                                      Pout=1329.1073224594475, outletType="wk3",
                                      R1=2e7, R2=5e7, Cc=1e-8)
            del cfg["network"][0]["E"], cfg["network"][0]["hR"]
        def setup(work):
            (work / "inlet_pressure.dat").write_text("0 1329.1073224594475\n")
        _, work = self.run_case("vein/vein.yaml", configure, setup=setup)
        self.assertNotIn("reach max iteration", (work / "run.log").read_text())
        for field, expected in (("A", .9*math.pi*.003**2), ("U", 0.), ("P",1329.1073224594475)):
            data = (work / f"results/vein_{field}.dat").read_text().splitlines()
            self.assertLess(max(abs(float(row.split()[2])-expected) for row in data), 1e-10)

    def test_vein_wave_speed(self):
        # Travel time of a small pressure pulse in an inviscid uniform vein.
        def configure(cfg):
            cfg["blood"]["mu"] = 0
            cfg["network"][0].update(outputIndex=[.5], M=200, Pinit=0., Pext=0.)
            cfg["solver"].update(Period=.25)
        def setup(work):
            with (work / "inlet_pressure.dat").open("w") as f:
                for j in range(101):
                    f.write(f"{.001*j} {.03*math.sin(math.pi*j/100)**2}\n")
                f.write("0.25 0\n")
        _, work = self.run_case("vein/vein.yaml", configure, setup=setup)
        data = (work / "results/vein_P.dat").read_text().splitlines()
        t, x, p = max((tuple(map(float, row.split())) for row in data), key=lambda row: row[2])
        self.assertAlmostEqual(p, .03, delta=.001)
        c0 = math.sqrt((100/3)*11.5/1050)
        self.assertAlmostEqual(t, .05+x/c0, delta=.002)

    def test_vein_boundaries(self):
        for inlet, value, outlet in (("u", .005, "reflection"), ("Q", 1e-7, "wk3"),
                                     ("A", 2.86e-5, "resistance")):
            with self.subTest(inlet=inlet, outlet=outlet):
                def configure(cfg):
                    v = cfg["network"][0]
                    v.update(inlet=inlet, outletType=outlet, Pext=0, Pinit=0,
                             R1=2e7, R2=5e7, Cc=1e-8)
                def setup(work):
                    (work / "inlet_pressure.dat").write_text(f"0 0\n0.05 {value}\n0.5 0\n"
                        if inlet != "A" else f"0 {value}\n")
                _, work = self.run_case("vein/vein.yaml", configure, setup=setup)
                self.assertNotIn("reach max iteration", (work / "run.log").read_text())
                data = (work / "results/vein_Q.dat").read_text().splitlines()
                self.assertGreater(max(float(line.split()[2]) for line in data
                                       if float(line.split()[1]) > .099), 1e-9)

    def test_vein_junctions(self):
        def configure(cfg):
            v = cfg["network"][0]
            v.update(M=24, L=.03, Pinit=0, Pext=0)
            def segment(label, sn, tn):
                s = dict(v, label=label, sn=sn, tn=tn)
                del s["inlet"], s["inlet file"]
                return s
            a = segment("artery",1,2)
            a.update(vesselType="artery", inlet="P", E=5e5, **{"inlet file":"inlet_pressure.dat"})
            del a["Pinit"], a["outletType"]
            cfg["network"] = [a, segment("join",2,3), segment("a",3,4),
                              segment("b",3,4), segment("out",4,5)]
            cfg["solver"].update(Period=.25, OUTPUTNSTEP=10)
        def setup(work):
            (work / "inlet_pressure.dat").write_text("0 0\n0.04 2\n0.08 0\n0.25 0\n")
        _, work = self.run_case("vein/vein.yaml", configure, setup=setup)
        self.assertNotIn("Root not found", (work / "run.log").read_text())
        def data(name):
            return (work / f"results/{name}_Q.dat").read_text().splitlines()
        self.assertEqual(data("a"), data("b"))
        self.assertGreater(max(float(line.split()[2]) for line in data("out")), 1e-9)

    def test_vein_validation(self):
        for change, error in (({"vesselType":"unknown"}, "vesselType"),
                              ({"Pd":100}, "Pd=0"), ({"K":5}, "either K or E"),
                              ({"K":0,"E":None}, "invalid venous K"),
                              ({"E":None}, "vein requires K"),
                              ({"hR":None}, "vein requires K"),
                              ({"h0":.0003}, "only one of h0 and hR"),
                              ({"Pext":float("nan")}, "invalid Pext")):
            with self.subTest(change=change):
                def configure(cfg):
                    v = cfg["network"][0]
                    for key, value in change.items():
                        if value is None:
                            del v[key]
                        else:
                            v[key] = value
                self.run_case("vein/vein.yaml", configure, failure=error)

    def test_openmp_threads(self):
        # Four vessels, with two threads supplied by the environment.
        for root, solver, expected in [
            (3, None, "requested=3, max=3, source=OMP_NUM_THREADS"),
            (None, None, "requested=2, max=2, source=runtime"),
            (3, 1, "requested=1, max=1, source=solver.OMP_NUM_THREADS"),
            (None, 8, "requested=8, max=4, source=solver.OMP_NUM_THREADS"),
        ]:
            with self.subTest(root=root, solver=solver):
                def configure(cfg):
                    cfg["solver"]["cycles"] = 1
                    if root is not None:
                        cfg["OMP_NUM_THREADS"] = root
                    if solver is not None:
                        cfg["solver"]["OMP_NUM_THREADS"] = solver

                _, work = self.run_case("validation/itrif/itrif.yaml", configure)
                log = (work / "run.log").read_text()
                if "OpenMP disabled" in log:
                    self.assertIn("OMP_NUM_THREADS=3 requested, running with one thread", log)
                    return
                self.assertIn(expected, log)

    def test_thread_limit(self):
        def configure(cfg):
            cfg["solver"].update(cycles=1, OMP_NUM_THREADS=8)

        _, work = self.run_case("validation/itrif/itrif.yaml", configure, thread_limit=2)
        log = (work / "run.log").read_text()
        if "OpenMP disabled" not in log:
            self.assertIn("requested=8, max=2, source=solver.OMP_NUM_THREADS", log)

    def test_thread_reproducibility(self):
        def outputs(n):
            def configure(cfg):
                cfg["solver"].update(cycles=1, OMP_NUM_THREADS=n)
            _, w = self.run_case("validation/itrif/itrif.yaml", configure)
            return {p.name: p.read_bytes() for p in (w / "results").glob("*.dat")}

        serial = outputs(1)
        self.assertTrue(serial)
        self.assertEqual(serial, outputs(4))

    def test_mixed_mesh_workspace_reuse(self):
        # Distinct M and M+1 slices, all three mesh input forms, and history
        # buffers on only two vessels. Four bins give each vessel its own scratch.
        def outputs(threads):
            def configure(cfg):
                cfg["solver"].update(cycles=1, OUTPUTNSTEP=211, OMP_NUM_THREADS=threads)
                cfg["write_results"] = ["P", "Q", "A", "U", "C", "WSS"]
                parent, a, b, c = cfg["network"]
                parent["M"] = 49
                a["M"] = 73
                b.update(dx=.0023, viscoelastic=True)
                c.update(xLists=[c["L"] * j / 26 for j in range(27)],
                         RLists=[c.pop("R0")] * 27, phi_visco=1000)
                cfg["network"] = [c, parent, b, a]

            _, work = self.run_case("validation/itrif/itrif.yaml", configure)
            files = {p.name: p.read_bytes() for p in (work / "results").glob("*.dat")}
            self.assertEqual(len(files), 24)
            self.assertTrue(all(files.values()))
            return files

        reference = outputs(4)
        self.assertEqual(reference, outputs(2))
        self.assertEqual(reference, outputs(1))

    def test_mesh_and_fields(self):
        def configure(cfg):
            cfg["solver"].update(cycles=1, nsteps=16384, OUTPUTNSTEP=16384)
            cfg["network"][0].update(L=0.12625, dx=0.001, outputIndex=[0, 1])
            cfg["write_results"] = ["P", "u", "U"]

        _, work = self.run_case("cca/cca.yaml", configure)
        paths = list((work / "results").glob("*.dat"))
        self.assertEqual(sorted(p.stem.split("_")[-1] for p in paths), ["P", "U"])
        rows = [list(map(float, l.split())) for l in paths[0].read_text().splitlines()]
        self.assertEqual(len(rows), 2)
        self.assertAlmostEqual(rows[0][1], .12625 / 127 / 2, places=9)
        self.assertAlmostEqual(rows[1][1], .12625 - .12625 / 127 / 2, places=9)

    def test_output_defaults(self):
        for fields, count in [(None, 6), ([], 0)]:
            def configure(cfg):
                cfg["solver"].update(cycles=1)
                if fields is None:
                    cfg.pop("write_results")
                else:
                    cfg["write_results"] = fields
            _, work = self.run_case("cca/cca.yaml", configure)
            self.assertEqual(len(list((work / "results").glob("*.dat"))), count)

    def test_adaptive_cycle_end(self):
        def configure(cfg):
            cfg["solver"].update(cycles=2, outputCycles=0, OUTPUTNSTEP=1)
            cfg["write_results"] = ["P"]
            cfg["network"][0]["outputIndex"] = [.5]

        _, work = self.run_case("cca/cca.yaml", configure)
        data, = (work / "results").glob("*_P.dat")
        # The first timestamp has width 15. Flushing a block must not reset it.
        text = data.read_text()
        self.assertGreater(len(text), 2 * 16384)
        self.assertTrue(text.endswith("\n"))
        rows = text.splitlines()
        self.assertTrue(rows[0].startswith("   0."))
        number = r"-?\d+\.\d{10}"
        row = rf"^{number} {number} {number}$"
        self.assertRegex(rows[0].lstrip(), row)
        for line in rows[1:]:
            self.assertRegex(line, row)
        ts = [float(line.split()[0]) for line in rows]
        self.assertTrue(all(a < b for a,b in zip(ts, ts[1:])))
        self.assertEqual(ts.count(1.1), 1)
        self.assertEqual(ts[-1], 2.2)

    def test_invalid_geometry(self):
        for change, message in [
            (dict(xLists=[0,.001,.003]), "nonuniform xLists"),
            (dict(dx=.002), "conflicts with xLists"),
            (dict(L=.003), "conflicts with xLists"),
            (dict(M=3), "conflicts with xLists"),
        ]:
            with self.subTest(change=change):
                def configure(cfg):
                    v = cfg["network"][0]
                    v.pop("R0")
                    v.pop("L")
                    v.update(xLists=[0,.001,.002], RLists=[.003]*3)
                    v.update(change)
                self.run_case("cca/cca.yaml", configure, message)

    def test_config_errors(self):
        self.run_case("cca/cca.yaml", lambda c: c["solver"].update(OUTPUTNSTEP="bad"),
                      "solver.OUTPUTNSTEP")
        self.run_case("cca/cca.yaml", lambda c: c.update(write_results=["unknown"]),
                      "Unknown write_results")
        self.run_case("uta_compare/uta.yaml",
                      lambda c: c["tuneWindKessel"].update(tolerance="bad"),
                      "tuneWindKessel.tolerance")
        self.run_case("validation/itrif/itrif.yaml",
                      lambda c: c["network"][1].update(label=c["network"][0]["label"]),
                      "duplicate vessel label")

    def test_inlet_validation(self):
        def setup(work):
            (work / "cca_inlet.dat").write_text("0.001 1e-6\n1.1 1e-6\n")
        self.run_case("cca/cca.yaml", failure="Inlet times must start at zero", setup=setup)

    def test_tuning_failure_preserves_existing_files(self):
        paths = ["results/aortic_arch_I_P.dat", "adan17_new.yaml", "tuneWK.log", "vesselInfo.log"]
        def setup(work):
            (work / "results").mkdir()
            for name in paths:
                (work / name).write_text("previous run")
        _, w = self.run_case("adan17/adan17.yaml",
                             lambda c: c["tuneWindKessel"].update(tau=.001),
                             "CT > conduit", setup=setup)
        for name in paths:
            self.assertEqual((w / name).read_text(), "previous run")
        self.assertFalse(list(w.rglob(".artery-run-*")))

    def test_output_publication_failure(self):
        def setup(work):
            (work / "results/common_carotid_artery_A.dat").mkdir(parents=True)
            (work / "results/common_carotid_artery_P.dat").write_text("keep")
        _, w = self.run_case("cca/cca.yaml", lambda c: c["solver"].update(cycles=1),
                             "Refusing to replace non-file", setup=setup)
        self.assertEqual((w / "results/common_carotid_artery_P.dat").read_text(), "keep")
        self.assertFalse(list(w.rglob(".artery-run-*")))

    def test_invalid_threads(self):
        for value in (0, -1, 1.5, "auto", None, [2, 4]):
            with self.subTest(value=value):
                self.run_case("cca/cca.yaml",
                              lambda cfg: cfg["solver"].update(OMP_NUM_THREADS=value),
                              "OMP_NUM_THREADS must be a positive integer")

    def check_tuning(self, source, configure=None):
        cfg, work = self.run_case(source, configure)
        opt = cfg["tuneWindKessel"]
        with (work / "tuneWK.log").open() as stream:
            header = dict(kv.split("=", 1) for kv in next(stream).split()[1:])
            rows = [{k: float(v) for k, v in row.items()}
                    for row in csv.DictReader(stream, delimiter="\t")]
        self.assertTrue(rows)
        self.assertLessEqual(len(rows), opt.get("maxIter", 20))
        pd = opt["Pd"]
        pulse = opt["Ps"] - pd
        q = float(header["Qmean"])
        volume = float(header["dQ"]) * float(header["deltaT"])
        rt = (opt.get("Pm", pd + pulse / 3) - float(header["Pout"])) / q
        ct = opt["tau"] / rt if "tau" in opt else volume / pulse
        for i, row in enumerate(rows):
            self.assertEqual(i, row["iter"])
            self.assertEqual(row["C0ALL"], rows[0]["C0ALL"])
            self.assertAlmostEqual(row["RT"] / rt, 1.0, places=10)
            self.assertAlmostEqual(row["CT"] / ct, 1.0, places=10)
            dp = pd - row["Pd"]
            dpp = pulse - row["Pulse"]
            error = max(abs(dp) / pd, abs(dpp) / pulse)
            self.assertEqual(error < opt.get("tolerance", .01), i == len(rows)-1)
            rt += dp / q
            ct -= volume * dpp / row["Pulse"]**2

        final = rows[-1]
        out = yaml.safe_load((work / (cfg["project_name"] + "_new.yaml")).read_text())
        self.assertNotIn("tuneWindKessel", out)
        with (work / "tuneWK_validation.log").open() as stream:
            validation = list(csv.DictReader(stream, delimiter="\t"))
        last = validation[-1]
        self.assertEqual(int(last["cycle"]), out["solver"]["cycles"])
        self.assertEqual(len(validation), out["solver"]["cycles"])
        before = cfg["solver"]
        self.assertEqual(out["solver"]["cycles"] - out["solver"]["outputCycles"],
                         before["cycles"] - before.get("outputCycles", before["cycles"] - 1))
        tol = opt.get("tolerance", .01)
        self.assertLess(max(abs(float(last["Pd"]) - pd) / pd,
                            abs(float(last["Pulse"]) - pulse) / pulse), tol)
        self.assertLess(float(last["drift"]), opt.get("periodicTol", min(.001, tol / 10)))
        if source == "uta_compare/uta.yaml":
            self.assertGreater(out["solver"]["cycles"], before["cycles"])
            def replay(cfg):
                cfg.clear()
                cfg.update(out)
            _, rerun = self.run_case(source, replay)
            self.assertFalse((rerun / "tuneWK.log").exists())
            self.assertTrue(list((rerun / "results").glob("*_P.dat")))
        rcr = [tuple(float(v[k]) for k in ("R1", "R2", "Cc"))
               for v in out["network"] if v.get("outletType") == "wk3"]
        self.assertTrue(rcr)
        self.assertTrue(all(math.isfinite(x) and x > 0 for line in rcr for x in line))
        self.assertAlmostEqual(sum(final["RT"] / (a+b) for a, b, c in rcr), 1.0)
        cp = final["CT"] - final["C0ALL"]
        self.assertAlmostEqual(sum(b*c / (a+b) for a, b, c in rcr) / cp, 1.0)
        for _, r2, cj in rcr:
            self.assertAlmostEqual(r2*cj / (cp*final["RT"]), 1.0)
        return header, rcr

    def test_aorta(self):
        header, rcr = self.check_tuning("uta_compare/uta.yaml")
        self.assertEqual(header["target"], "upper_thoracic_aorta/outlet")
        self.assertAlmostEqual(float(header["deltaT"]), .1964)
        # Table II values are rounded. The pressure criterion is checked separately.
        for value, table in zip(rcr[0], (1.1752e7, 1.1167e8, 1.0163e-8)):
            self.assertLess(abs(value / table - 1), .02)

    def test_carotid(self):
        def configure(cfg):
            cfg["network"][0]["Pd"] = 10900
            cfg["tuneWindKessel"] = dict(Pd=10900, Ps=16700, targetSide="outlet")
        header, _ = self.check_tuning("cca/cca.yaml", configure)
        self.assertAlmostEqual(float(header["deltaT"]), .2 - 1/18)

    def test_network(self):
        _, rcr = self.check_tuning("adan17/adan17.yaml")
        self.assertEqual(len(rcr), 8)

    def test_rejected_parameters(self):
        for update, message in [
            (dict(maxIter=1), "maxIter exhausted"),
            (dict(tau=.2), "CT > conduit"),
            (dict(targetVessel="absent"), "Unknown targetVessel"),
        ]:
            with self.subTest(update=update):
                self.run_case("uta_compare/uta.yaml",
                              lambda cfg: cfg["tuneWindKessel"].update(update), message)

    def test_tree_clock(self):
        if not LEGACY_SST:
            self.skipTest("built with EON_LEGACY_SST=OFF")
        cfg, work = self.run_case("cca_ST/cca.yaml")
        solver = cfg["solver"]
        path, = (work / "results").glob("*_pL.dat")
        with path.open() as stream:
            for i, line in enumerate(stream, 1):
                t, pressure = map(float, line.split())
                self.assertAlmostEqual(t, i*solver["Period"]/solver["nsteps"], places=9)
                self.assertTrue(math.isfinite(pressure))
        self.assertEqual(i, solver["cycles"] * solver["nsteps"])

    def test_heart(self):
        _, work = self.run_case("jcjWK55heart/jcjWK55.yaml",
                                lambda cfg: cfg["solver"].update(cycles=1))
        with (work / "results/heart0D.dat").open() as stream:
            initial = list(map(float, next(stream).split()))
            self.assertAlmostEqual(initial[3], 133.30696, delta=.001)
            for line in stream:
                self.assertTrue(all(math.isfinite(float(x)) for x in line.split()))


if __name__ == "__main__":
    if len(sys.argv) > 1 and not sys.argv[1].startswith("-"):
        EXE = Path(sys.argv.pop(1)).resolve()
    parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
    parser.add_argument("--backend", choices=("cpu", "cuda"))
    parser.add_argument("--no-legacy-sst", action="store_true")
    parser.add_argument("--timeout", type=int, default=CASE_TIMEOUT,
                        help="per-simulation timeout in seconds for long tuning runs")
    options, rest = parser.parse_known_args()
    if options.timeout <= 0:
        parser.error("--timeout must be positive")
    CASE_TIMEOUT = options.timeout
    BACKEND = options.backend
    LEGACY_SST = not options.no_legacy_sst
    unittest.main(argv=[sys.argv[0], *rest])
