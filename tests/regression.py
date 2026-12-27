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
            self.assertGreater(result.returncode, 0, result.stderr)  # no abort from an OpenMP worker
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

    def vein_pressure_pulse(self, cells=200, reconstruction=None, **solver):
        def configure(cfg):
            cfg["blood"]["mu"] = 0
            v = cfg["network"][0]
            v.update(outputIndex=[.5], M=cells, Pinit=0., Pext=0.)
            if reconstruction is not None:
                v["reconstruction"] = reconstruction
            cfg["solver"].update(Period=.25, **solver)
        def setup(work):
            with (work / "inlet_pressure.dat").open("w") as f:
                for j in range(101):
                    f.write(f"{.001*j} {.03*math.sin(math.pi*j/100)**2}\n")
                f.write("0.25 0\n")
        _, work = self.run_case("vein/vein.yaml", configure, setup=setup)
        data = (work / "results/vein_P.dat").read_text().splitlines()
        return [tuple(map(float, row.split())) for row in data]

    def test_vein_wave_speed(self):
        # Travel time of a small pressure pulse in an inviscid uniform vein.
        t, x, p = max(self.vein_pressure_pulse(), key=lambda row: row[2])
        self.assertAlmostEqual(p, .03, delta=.001)
        c0 = math.sqrt((100/3)*11.5/1050)
        self.assertAlmostEqual(t, .05+x/c0, delta=.002)

    def test_vein_wave_phase(self):
        # A single maximum can jump between samples on a flattened crest.
        # Check the full waveform and integrate its first moment on the
        # actual (possibly nonuniform) time grid as an independent timing test.
        c0 = math.sqrt((100/3)*11.5/1050)
        def check_wave(rows):
            flight = rows[0][1]/c0
            area = moment = error = 0.
            t0 = p0 = 0.
            for t, _, p in rows:
                self.assertGreater(t, t0)
                h = t-t0
                area += .5*h*(p+p0)
                moment += .5*h*(t*p+t0*p0)
                s = (t-flight)/.1
                reference = math.sin(math.pi*s)**2 if 0. < s < 1. else 0.
                error += h*(p/.03-reference)**2
                t0, p0 = t, p
            self.assertGreater(area, 0.)
            self.assertAlmostEqual(moment/area, .05+flight, delta=.0001)
            self.assertAlmostEqual(max(rows, key=lambda r: r[2])[0], .05+flight, delta=.002)
            return math.sqrt(error/t0)

        coarse = check_wave(self.vein_pressure_pulse(cells=100))
        default = self.vein_pressure_pulse()
        self.assertEqual(default, self.vein_pressure_pulse(reconstruction="mc"))
        self.assertNotEqual(default, self.vein_pressure_pulse(reconstruction="legacy"))
        medium = check_wave(default)
        fine = check_wave(self.vein_pressure_pulse(cells=400))
        self.assertLess(medium, coarse)
        self.assertLess(fine, medium)
        for solver in (dict(Ccfl=.3), dict(Ccfl=.9), dict(nsteps=500)):
            with self.subTest(solver=solver):
                self.assertLess(check_wave(self.vein_pressure_pulse(**solver)), .001)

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

    def test_womersley_bifurcation(self):
        def run(profile, threads):
            def configure(cfg):
                cfg["solver"].update(cycles=5, Ccfl=0.85, OUTPUTNSTEP=35, OMP_NUM_THREADS=threads)
                cfg["write_results"] = ["P", "Q", "A", "U", "WSS", "Friction"]
                if profile:
                    cfg["solver"]["momentum_profile"] = profile
                for v in cfg["network"]:
                    v.update(M=30, reconstruction="mc", wellBalancedArtery=True)

            _, work = self.run_case("ibif/ibif.yaml", configure)
            files = {p.name: p.read_bytes() for p in (work / "results").glob("*.dat")}
            self.assertEqual(len(files), 18)
            return files

        files = run("womersley", 1)
        self.assertEqual(files, run("womersley", 3))
        for name, data in files.items():
            values = [float(row.split()[2]) for row in data.splitlines()]
            self.assertTrue(values and all(map(math.isfinite, values)))
            if name.endswith("_A.dat"):
                self.assertGreater(min(values), 0.)
            if name == "parent_Q.dat":
                self.assertLess(min(values), 0.)
                self.assertGreater(max(values), 0.)
            if name.startswith("d1_"):
                # Junction elimination can round the two branches differently.
                # The text writer keeps ten fractional digits.
                other = files[name.replace("d1_", "d2_")].splitlines()
                self.assertEqual(len(values), len(other))
                for a, row in zip(values, other):
                    b = float(row.split()[2])
                    self.assertTrue(math.isclose(a, b, rel_tol=1.e-12, abs_tol=1.1e-10), (a, b))
        legacy = run(None, 1)
        self.assertEqual(legacy, run("plug", 1))
        self.assertNotEqual(files["parent_Q.dat"], legacy["parent_Q.dat"])

    def test_womersley_momentum_output(self):
        def run(profile):
            def configure(cfg):
                cfg["solver"]["momentum_profile"] = profile
                cfg["solver"].pop("wall_friction")
            _, work = self.run_case("womersley/tube.yaml", configure)
            result = {}
            for key in ("A", "U", "C", "UVar", "M2", "FQ"):
                path = work / "results" / f"tube_{key}.dat"
                rows = [tuple(map(float, row.split())) for row in path.read_text().splitlines()]
                result[key] = {(t, x): value for t, x, value in rows}
                self.assertEqual(len(rows), len(result[key]))
                self.assertEqual(result["A"].keys(), result[key].keys())
            self.assertGreater(len(result["A"]), 100)
            minimum = min(result["U"], key=lambda k: abs(result["U"][k]))
            self.assertLess(abs(result["U"][minimum]), 0.001)
            for key, area in result["A"].items():
                u, c, d, m2, fq = (result[f][key] for f in ("U","C","UVar","M2","FQ"))
                self.assertGreater(area, 0.)
                self.assertGreaterEqual(d, 0.)
                # A, U and C are printed to ten decimal places. For the
                # elastic wall law, Phi/A = (2/3)*c^2.
                self.assertTrue(math.isclose(m2, area*(u*u+d), rel_tol=1.2e-6, abs_tol=5.e-16))
                self.assertTrue(math.isclose(fq-m2, 2.*area*c*c/3., rel_tol=1.2e-6))
            return result, minimum

        pulse, crossing = run("womersley")
        self.assertLess(min(pulse["U"].values()), -0.25)
        self.assertGreater(max(pulse["U"].values()), 0.25)
        self.assertGreater(pulse["UVar"][crossing], 1.e-4)
        self.assertGreater(pulse["M2"][crossing], 1.e-9)
        plug, _ = run("plug")
        self.assertEqual(set(plug["UVar"].values()), {0.})

    def test_womersley_radial_reference(self):
        # Recover the radial velocity from the final cycle's mean velocity
        # using the frequency-domain inverse solution. No modal fit or
        # solver history enters this independent area integral.
        try:
            import numpy as np
            from scipy.interpolate import CubicSpline
            from scipy.special import ive
        except ImportError:
            self.skipTest("radial Womersley reference requires NumPy and SciPy")
        cfg, work = self.run_case("womersley/tube.yaml")
        period = cfg["solver"]["Period"]
        radius = cfg["network"][0]["R0"]
        nu = cfg["blood"]["mu"] / cfg["blood"]["rho"]
        count = 4096
        times = np.arange(count)*period/count

        def cycle(field):
            t, x, values = np.loadtxt(work / "results" / f"tube_{field}.dat").T
            self.assertEqual(len(np.unique(x)), 1)
            self.assertAlmostEqual(t[-1]-t[0], period, places=9)
            self.assertLess(abs(values[0]-values[-1]), 1.e-6*np.max(abs(values)))
            t -= t[0]
            t[-1] = period
            values[0] = values[-1] = 0.5*(values[0]+values[-1])
            return CubicSpline(t, values, bc_type="periodic")(times)

        u, a, variance, momentum = map(cycle, ("U", "A", "UVar", "M2"))
        coeff = np.fft.rfft(u)
        nodes, weights = np.polynomial.legendre.leggauss(128)
        x = (1.+nodes)/2.
        omega = 2.*np.pi*np.arange(1,len(coeff))/period
        z = np.sqrt(1j*omega*radius**2/nu)[:, None]
        # Scaled Bessel functions keep the high harmonics finite.
        h = (ive(0,z) - ive(0,z*x)*np.exp(z.real*(x-1.)))/ive(2,z)
        h = np.vstack((2.*(1.-x*x), h))
        profile = np.fft.irfft(coeff[:, None]*h, n=count, axis=0)
        measure = weights*x  # 2*x dx on [0,1]
        self.assertLess(np.max(abs(profile@measure-u)), 1.e-12)
        second = (profile**2)@measure
        d = second-u*u
        norm = np.linalg.norm
        err_d = norm(variance-d)/norm(d)
        err_m = norm(momentum-a*second)/norm(a*second)
        self.assertLess(err_d, 2.e-5)
        self.assertLess(err_m, 3.e-6)
        # The physical derivative is evaluated at the current radius,
        # while the diffusion kernel uses the fixed reference radius.
        gain = np.r_[4., z[:,0]*ive(1,z[:,0])/ive(2,z[:,0])]
        gradient = np.fft.irfft(coeff*gain, n=count)
        reference = cfg["blood"]["mu"]*gradient/np.sqrt(a/np.pi)
        self.assertLess(norm(cycle("WSS")-reference)/norm(reference), 4.e-4)
        force = -2.*np.pi*nu*gradient
        self.assertLess(norm(cycle("Friction")-force)/norm(force), 4.e-4)

    def test_womersley_wall_outputs(self):
        def run(model, gamma):
            def configure(cfg):
                cfg["network"][0]["gamma_profile"] = gamma
                if model is None:
                    cfg["solver"].pop("wall_friction")
                else:
                    cfg["solver"]["wall_friction"] = model
            cfg, work = self.run_case("womersley/tube.yaml", configure)
            data = {}
            for key in ("A", "U", "Q", "WSS", "Friction"):
                path = work / "results" / f"tube_{key}.dat"
                data[key] = [float(row.split()[2]) for row in path.read_text().splitlines()]
            self.assertEqual(len(set(map(len, data.values()))), 1)
            for area, u, wss, friction in zip(data["A"], data["U"], data["WSS"], data["Friction"]):
                radius = math.sqrt(area/math.pi)
                target = -2.*math.pi*radius*wss/cfg["blood"]["rho"]
                self.assertTrue(math.isclose(friction, target, rel_tol=6.e-7, abs_tol=2.e-15))
                if model == "quasi_steady":
                    steady = (gamma+2)*cfg["blood"]["mu"]*u/radius
                    self.assertTrue(math.isclose(wss, steady, rel_tol=6.e-7, abs_tol=8.e-10))
            return data

        dynamic = run("womersley", 2)
        self.assertEqual(dynamic, run(None, 9))
        # Opposite signs during part of each reversal are physical.
        u, w = dynamic["U"], dynamic["WSS"]
        crossings = [i for i in range(1,len(u)) if u[i]*u[i-1] < 0.]
        self.assertEqual(len(crossings), 2)
        for i in crossings:
            self.assertGreater(min(abs(w[i]),abs(w[i-1])), 0.5)
            self.assertGreater(w[i]*w[i-1], 0.)
        steady = run("quasi_steady", 2)
        self.assertNotEqual(dynamic["Q"], steady["Q"])
        self.assertNotEqual(dynamic["WSS"], steady["WSS"])
        self.assertNotEqual(steady["Q"], run("quasi_steady", 9)["Q"])

    def test_arterial_wk3_equilibrium(self):
        def setup(work):
            (work / "velocity.txt").write_text("0 1000\n0.02 1000\n")

        for profile in ("plug", "womersley"):
            with self.subTest(profile=profile):
                def configure(cfg):
                    cfg["solver"].update(cycles=1, Period=.02, momentum_profile=profile)
                    cfg["solver"].pop("wall_friction")
                    cfg["write_results"] = ["P", "U", "WSS"]
                    v = cfg["network"][0]
                    v.pop("RT")
                    v.update(inlet="P", Pinit=1000., Pout=1000., outletType="wk3",
                             R1=1.e8, R2=2.e9, Cc=3.e-10, outputIndex=[0., .5, 1.])

                _, work = self.run_case("womersley/tube.yaml", configure, setup=setup)
                for field, expected in (("P", 1000.), ("U", 0.), ("WSS", 0.)):
                    rows = (work / "results" / f"tube_{field}.dat").read_text().splitlines()
                    self.assertGreater(len(rows), 3)
                    self.assertEqual(float(rows[-1].split()[0]), .02)
                    self.assertLess(max(abs(float(r.split()[2])-expected) for r in rows), 1.e-8)

    def test_arterial_inlet_domain(self):
        # beta = 80 kPa. The negative square-root branch at -161 kPa
        # would otherwise produce the same area as a valid +1 kPa datum.
        for kind, value in (("P", -161000), ("P", -80000), ("A", 0), ("A", -1.e-5)):
            with self.subTest(kind=kind, value=value):
                def configure(cfg):
                    cfg["network"][0]["inlet"] = kind
                    cfg["solver"].update(cycles=1)

                def setup(work):
                    (work / "velocity.txt").write_text(f"0 {value}\n")

                _, work = self.run_case("womersley/tube.yaml", configure, "invalid inlet area", setup)
                self.assertFalse((work / "results").exists())

    def test_arterial_load_validation(self):
        for load, error in [
            (dict(inlet="flow"), "unknown or missing inlet"),
            (dict(outletType="rcr_typo"), "unknown or missing outletType"),
            (dict(outletType="reflection", RT=0., tree_convolution="direct"), "requires outletType st"),
            (dict(outletType="reflection", RT=float("nan")), "RT must be finite"),
            (dict(outletType="reflection", RT=0., wk3_integration="exponential_mean"),
             "requires outletType wk3"),
            (dict(outletType="resistance", R_TOT=0.), "finite R > 0"),
            (dict(outletType="resistance", R1=1.e8, R_TOT=2.e8), "only one of"),
            (dict(outletType="resistance", R1=float("inf")), "finite R > 0"),
            (dict(outletType="resistance"), "requires R1 or R_TOT"),
            (dict(outletType="wk3", R1=1.e8), "WK3 requires"),
            (dict(outletType="wk3", R1=1.e8, R_TOT=2.e8, Cc=3.e-10), "either R_TOT"),
            (dict(outletType="wk3", R1=1.e8, Cc=3.e-10, wk3_integration="typo"), "wk3_integration"),
            (dict(outletType="wk3", R1=0., R2=1.e8, Cc=3.e-10), "invalid WK3"),
            (dict(outletType="wk3", R1=1.e8, Cc=3.e-10, PcInit=float("nan")), "invalid WK3"),
            (dict(outletType="wk3", R1=1.e8, Cc=3.e-10, PcInit="typo"), "tube.PcInit"),
            (dict(outletType="wk3", R1=1.e8, Cc=3.e-10, Pout="typo"), "tube.Pout"),
        ]:
            with self.subTest(load=load):
                def configure(cfg):
                    cfg["network"][0].pop("RT")
                    cfg["network"][0].update(load)
                _, work = self.run_case("womersley/tube.yaml", configure, error)
                self.assertFalse(list(work.rglob(".artery-run-*")))
                self.assertFalse((work / "results").exists())

    def test_arterial_stiff_outlets(self):
        # Two independent vessels place failing boundaries in different
        # OpenMP bins. Always report the lower node, including with a
        # smaller runtime team, and preserve the previous published run.
        def configure(cfg):
            cfg["solver"].pop("wall_friction")
            cfg["solver"].update(momentum_profile="plug", cycles=1, Period=.04,
                                 nsteps=400, OMP_NUM_THREADS=2)
            cfg["write_results"] = ["P", "U"]
            v = cfg["network"][0]
            v.pop("RT")
            v.update(outletType="wk3", R1=1.e7, R2=1.e8, Cc=1.e-13,
                     Pinit=9500., PcInit=9501., Pout=9500., outputIndex=[1.])
            cfg["network"].append(dict(v, label="other", sn=3, tn=4))

        def setup(work):
            (work / "velocity.txt").write_text("0 0\n0.01 0.05\n0.02 0\n0.03 -0.05\n0.04 0\n")
            (work / "results").mkdir()
            (work / "results/tube_P.dat").write_text("previous")

        for limit in (1, 2):
            _, work = self.run_case("womersley/tube.yaml", configure,
                "Simulation failed: tube WK3 outlet at node 2: unstable explicit WK3", setup, limit)
            self.assertEqual((work / "results/tube_P.dat").read_text(), "previous")
            self.assertFalse((work / "results/other_P.dat").exists())
            self.assertFalse(list(work.rglob(".artery-run-*")))

        for profile in ("plug", "womersley"):
            def exact(cfg):
                configure(cfg)
                cfg["solver"]["momentum_profile"] = profile
                for v in cfg["network"]:
                    v["wk3_integration"] = "exponential_mean"

            def outputs(limit):
                _, work = self.run_case("womersley/tube.yaml", exact, setup=setup, thread_limit=limit)
                results = work / "results"
                data = {}
                for field in ("P", "U"):
                    data[field] = (results / f"tube_{field}.dat").read_text()
                    self.assertEqual(data[field], (results / f"other_{field}.dat").read_text())
                    rows = [list(map(float, line.split())) for line in data[field].splitlines()]
                    self.assertEqual(len(rows), 400)
                    self.assertEqual(rows[-1][0], .04)
                    self.assertTrue(all(math.isfinite(v) for row in rows for v in row))
                    if field == "P":
                        self.assertLess(max(abs(p-9500.) for _, _, p in rows), 1000.)
                    else:
                        self.assertGreater(max(u for _, _, u in rows), .005)
                return data
            with self.subTest(profile=profile):
                self.assertEqual(outputs(1), outputs(2))

    def test_arterial_unreachable_boundaries(self):
        for kind, value in (("Q", .01), ("u", 40.), ("A", 1.e-6), ("P", -70000.)):
            with self.subTest(kind=kind):
                def configure(cfg):
                    cfg["solver"].pop("wall_friction")
                    cfg["solver"]["momentum_profile"] = "plug"
                    cfg["network"][0]["inlet"] = kind
                def setup(work):
                    (work / "velocity.txt").write_text(f"0 {value}\n")
                _, work = self.run_case("womersley/tube.yaml", configure, "Simulation failed: tube", setup)
                self.assertFalse((work / "results/tube_U.dat").exists())
                self.assertFalse(list(work.rglob(".artery-run-*")))

    def test_womersley_validation(self):
        for settings, error in [
            ({"momentum_profile": "typo"}, "momentum_profile"),
            ({"wall_friction": "typo"}, "wall_friction"),
            ({"momentum_profile": "plug", "wall_friction": "womersley"}, "wall_friction"),
            ({"nsteps": 10}, "violates CFL"),
            ({"scheme": "ghr_hll"}, "momentum_profile"),
            ({"scheme": "dissection", "wall_friction": "womersley"}, "wall_friction"),
            ({"junctionRiemann": True}, "without JRS"),
        ]:
            def configure(cfg):
                cfg["solver"]["momentum_profile"] = "womersley"
                cfg["solver"].update(settings)
            self.run_case("ibif/ibif.yaml", configure, error)

    def test_arterial_external_pressure_ramp(self):
        # Closed resting tube. A spatially uniform pressure offset must
        # change absolute pressure alone, leaving A and Q invariant.
        def prepare(cfg):
            cfg["solver"] = dict(Period=.001, cycles=2, nsteps=10, outputCycles=0, OUTPUTNSTEP=1)
            cfg["Pressurization"] = dict(Tpstart=.00015, Tpend=.00086, pRate=1.e6)
            cfg["network"] = [dict(label="tube", sn=1, tn=2, M=4, L=.12,
                E=600000., R0=.01, h0=.001, Pd=8000., Pext=200., pressurization=True,
                inlet="Q", outletType="reflection", RT=1., outputIndex=[.5])]
            cfg["network"][0]["inlet file"] = "pulse.dat"
            cfg["write_results"] = ["A", "P", "Q", "Pext", "Ptm"]

        def flat(work):
            (work/"pulse.dat").write_text("0 0\\n")

        source = "kelvin-voigt/taper.yaml"
        for start, adaptive in ((.00015,False), (0.,False), (.00015,True)):
            with self.subTest(start=start, adaptive=adaptive):
                def configure(cfg):
                    prepare(cfg)
                    cfg["Pressurization"]["Tpstart"] = start
                    if adaptive:
                        cfg["solver"].pop("nsteps")
                _, work = self.run_case(source, configure, setup=flat)
                def rows(key):
                    raw = (work/f"results/tube_{key}.dat").read_text().splitlines()
                    return [tuple(map(float,line.split())) for line in raw]
                p, a, q = rows("P"), rows("A"), rows("Q")
                self.assertEqual(p[-1][0], .002)
                fields = zip(p,a,q,rows("Pext"),rows("Ptm"),strict=True)
                for (t, _, pressure), (_, _, area), (_, _, flow), (_, _, pe), (_, _, ptm) in fields:
                    expected = 8200.+1.e6*max(0.,min(t,.00086)-start)
                    self.assertAlmostEqual(pressure,expected,delta=5.1e-5)
                    self.assertAlmostEqual(pressure-pe,ptm,delta=2.e-10)
                    self.assertAlmostEqual(ptm,8000.,delta=2.e-10)
                    self.assertAlmostEqual(area,math.pi*1.e-4,delta=5.1e-11)
                    self.assertEqual(flow,0.)

        for change, error in [
            (dict(Tpstart=-1.),"Tpstart"), (dict(Tpend=.0001),"Tpend"),
            (dict(pRate=0.),"pRate"), (dict(Tpend=float("inf")),"Tpend"),
            (dict(pRate=float("nan")),"pRate"), (dict(Tpstart="bad"),"Tpstart"),
            (dict(Tpend=20.,pRate=1.e308),"overflow")]:
            def bad(cfg):
                prepare(cfg)
                cfg["Pressurization"].update(change)
            self.run_case(source,bad,error,flat)
        for bad_input, error in [
                (lambda c: c.pop("Pressurization"), "requires a Pressurization"),
                (lambda c: c.update(Pressurization=True), "mapping"),
                (lambda c: c["network"][0].update(pressurization="unknown"), "pressurization"),
                (lambda c: c["network"][0].update(pressurization=False), "requires a vessel")]:
            def bad(cfg):
                prepare(cfg)
                bad_input(cfg)
            self.run_case(source,bad,error,flat)

    def test_arterial_output_controls(self):
        source = "kelvin-voigt/taper.yaml"
        def prepare(cfg):
            cfg["solver"] = dict(Period=.001, cycles=3, nsteps=4, outputCycles=1,
                                 OUTPUTNSTEP=100, output_cycle_end=True)
            cfg["network"] = [dict(label="tube", sn=1, tn=2, M=3, L=.12,
                E=600000., R0=.01, h0=.001, inlet="Q", outletType="reflection",
                RT=1., outputIndex=[.5])]
            cfg["network"][0]["inlet file"] = "pulse.dat"
            cfg["write_results"] = ["A"]

        def flat(work):
            (work/"pulse.dat").write_text("0 0\\n")

        for stride, expected in [(100,[.002,.003]), (4,[.002,.003]), (6,[.0015,.002,.003])]:
            def configure(cfg):
                prepare(cfg)
                cfg["solver"].update(OUTPUTNSTEP=stride)
            _,work = self.run_case(source,configure,setup=flat)
            raw = (work/"results/tube_A.dat").read_text()
            self.assertEqual([float(row.split()[0]) for row in raw.splitlines()], expected)

        def adaptive(cfg):
            prepare(cfg)
            cfg["solver"].pop("nsteps")
        _, work = self.run_case(source,adaptive,setup=flat)
        raw = (work/"results/tube_A.dat").read_text()
        self.assertEqual([float(row.split()[0]) for row in raw.splitlines()], [.002,.003])

        def stale(work):
            flat(work)
            (work/"results").mkdir()
            (work/"results/tube_A.dat").write_text("old")
        def original(cfg):
            prepare(cfg)
            cfg["solver"].pop("output_cycle_end")
        _,work = self.run_case(source,original,setup=stale)
        self.assertIn("no ordinary vessel samples", (work/"run.log").read_text())
        self.assertEqual((work/"results/tube_A.dat").read_text(),"old")

        def tiny(mode):
            def configure(cfg):
                prepare(cfg)
                cfg["solver"].update(Period=6.e-11, cycles=1, nsteps=3, outputCycles=0,
                    OUTPUTNSTEP=1, output_precision=mode)
                cfg["network"][0].update(R0=2.5e-6, h0=2.5e-7, L=1.21e-8)
            return configure
        _,work = self.run_case(source,tiny("fixed10"),setup=flat)
        self.assertIn("time stamps lose resolution",(work/"run.log").read_text())
        _,work = self.run_case(source,tiny("roundtrip"),setup=flat)
        raw = (work/"results/tube_A.dat").read_text().splitlines()
        self.assertEqual(len(raw),3)
        for j,line in enumerate(raw,1):
            t,x,a = map(float,line.split())
            self.assertAlmostEqual(t,2.e-11*j,delta=1.e-25)
            self.assertAlmostEqual(x,1.21e-8/2.,delta=1.e-23)
            self.assertAlmostEqual(a,math.pi*(2.5e-6)**2,delta=1.e-25)
        self.run_case(source,tiny("typo"),"solver.output_precision",flat)

    def test_arterial_period_grid(self):
        def flat(work):
            (work/"pulse.dat").write_text("0 0\n")
        cases = [
            ({"dt":.0001},.0003,3),
            ({"dt":.00011},.0003,3),
            ({"dt":.0003/2.9999999999999996},.0003,3),
            ({"dt":.0003/3.0000000000000004},.0003,3),
            ({"dt":.0000999},.0003,4),
            ({"nsteps":5},.0003,5),
            ({"dt":.0001},.00003,1),
            ({},.000004,1),
        ]
        for settings,period,steps in cases:
            with self.subTest(solver=settings,period=period):
                def configure(cfg):
                    cfg["solver"].pop("nsteps")
                    cfg["solver"].update(Period=period,cycles=2,outputCycles=0,**settings)
                    cfg["network"][0].update(outputIndex=[.5])
                _,work=self.run_case("kelvin-voigt/taper.yaml",configure,setup=flat)
                ts = [float(s.split()[0]) for s in (work/"results/taper_P.dat").read_text().splitlines()]
                self.assertEqual(len(ts),2*steps)
                for j,t in enumerate(ts,1):
                    self.assertAlmostEqual(t,period*j/steps,delta=5.1e-11)
        for settings,err in [
                ({"nsteps":2,"dt":.0001},"choose dt or nsteps"),
                ({"nsteps":0},"nsteps must be positive"),
                ({"dt":0.},"dt must be positive"),
                ({"dt":1.e-30},"Invalid Period / dt"),
                ({"dt":float("inf")},"dt must be positive"),
                ({"dt":float("nan")},"dt must be positive")]:
            def bad(c):
                c["solver"].pop("nsteps")
                c["solver"].update(settings)
            self.run_case("kelvin-voigt/taper.yaml",bad,err,flat)

    def test_arterial_inlet_sampling(self):
        src = "kelvin-voigt/taper.yaml"
        for key, kind in [("mean","P"), ("mean","u"), ("mean","A"), ("typo","Q")]:
            def configure(cfg):
                cfg["network"][0].update(inlet_sampling=key,inlet=kind)
            with self.subTest(option=key, quantity=kind):
                self.run_case(src,configure,"inlet_sampling")

        def average(cfg):
            cfg["network"][0].update(inlet_sampling="mean")
        def nonmonotone(work):
            (work/"pulse.dat").write_text("0 0\n.02 1e-6\n.01 2e-6\n.2 0\n")
        self.run_case(src,average,"strictly ordered Q",nonmonotone)

        def internal(cfg):
            cfg["network"][1]["inlet_sampling"]="mean"
        self.run_case("validation/itrif/itrif.yaml",internal,"inlet_sampling")
        # All sampling rules agree exactly on a one-sample constant profile.
        def constant(work):
            (work/"pulse.dat").write_text("0 1.e-6\n")
        _,end = self.run_case(src,lambda cfg: cfg["network"][0].update(inlet_sampling="end"),
                              setup=constant)
        _,mean = self.run_case(src,average,setup=constant)
        for field in ("P","A","C","Q"):
            name = f"results/taper_{field}.dat"
            self.assertEqual((end/name).read_bytes(), (mean/name).read_bytes())

    def test_kelvin_voigt_pressure(self):
        source = "kelvin-voigt/taper.yaml"
        cfg, work = self.run_case(source)
        def rows(directory, field):
            return (directory / "results" / f"taper_{field}.dat").read_text().splitlines()

        # C has adequate precision to recover A/A0 for the rate term. Direct
        # differencing of the ten-decimal A output would amplify quantization.
        def series(field):
            return [tuple(map(float, s.split())) for s in rows(work, field)[1::3]]
        wave, pressure, area = map(series, ("C","P","A"))
        self.assertEqual(len(pressure), 2048)
        dt = cfg["solver"]["Period"]/2048
        beta = 4./3.*1.2e6*.0005/.01
        c0 = math.sqrt(beta/2100.)
        last = 1.
        viscous = []
        for j, ((t,x,c),(tp,xp,p),(ta,xa,a)) in enumerate(zip(wave,pressure,area,strict=True)):
            self.assertEqual((t,x),(tp,xp))
            self.assertEqual((t,x),(ta,xa))
            self.assertEqual(x,.08)
            self.assertAlmostEqual(t,(j+1)*dt,delta=5.1e-11)
            ratio = (c/c0)**4
            self.assertAlmostEqual(a,ratio*math.pi*.01**2,delta=5.1e-11)
            pv = (2./3.*3000.*.0005/.01)*(ratio-last)/dt/math.sqrt(ratio)
            self.assertAlmostEqual(p,beta*(math.sqrt(ratio)-1.)+pv,delta=.00015)
            viscous.append(pv)
            last = ratio
        self.assertGreater(max(viscous),50.)
        self.assertLess(min(viscous),-30.)
        # Skipping records must never stretch the constitutive difference.
        _, sparse = self.run_case(source, lambda c: c["solver"].update(OUTPUTNSTEP=16))
        self.assertEqual([s.split() for s in rows(sparse,"P")],
                         [s.split() for j,s in enumerate(rows(work,"P")) if j//3%16==15])

    def test_kelvin_voigt_inputs(self):
        for changes, message in [
                ({"phi_visco":-1}, "phi_visco"),
                ({"phi_visco":float("nan")}, "phi_visco"),
                ({"phi_visco":float("inf")}, "phi_visco"),
                ({"phi_visco":0}, "phi_visco"),
                ({"viscoelastic_model":"bad"}, "viscoelastic_model"),
                ({"R_distal":float("nan")}, "R_proximal")]:
            with self.subTest(changes=changes):
                def configure(c):
                    c["network"][0].update(changes)
                self.run_case("kelvin-voigt/taper.yaml", configure, message)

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

    def check_tree_spectrum(self, cfg, work):
        # FFTW uses an unnormalised backward transform. Undo it by direct
        # projection, retaining both signed endpoints for odd-length grids.
        n, period = (cfg["solver"][k] for k in ("nsteps", "Period"))
        yfile, = (work / "results").glob("*_Y.dat")
        zfile, = (work / "results").glob("*_Zhat.dat")
        self.assertFalse(list(work.glob("Y_*")) + list(work.glob("Zhat*")))
        y = list(map(float, yfile.read_text().split()))
        z = [tuple(map(float, row.split())) for row in zfile.read_text().splitlines()]
        self.assertEqual(len(y), n)
        self.assertEqual(len(z), n)
        self.assertGreater(y[0], 0.)
        self.assertTrue(all(math.isfinite(v) for v in y))
        for i, (omega, zr, zi) in enumerate(z):
            self.assertAlmostEqual(omega, math.tau*(i-n//2)/period, delta=1.e-9)
            self.assertGreater(zr, 0.)
            self.assertTrue(math.isfinite(zr+zi))
        for i in (0, 1, n//2, n//2+1, n//2+12, n-1):
            omega, zr, zi = z[i]
            phase = omega*period/n
            actual = complex(math.fsum(a*math.cos(phase*k) for k, a in enumerate(y)),
                             -math.fsum(a*math.sin(phase*k) for k, a in enumerate(y)))
            actual *= 10.*period/n
            expected = cfg["blood"]["rho"]*.001*981./(10.*complex(zr, zi))
            if i == 0 and n%2 == 0:
                expected = expected.real
            self.assertLess(abs(actual/expected-1.), 1.e-10)

    def test_tree_odd_grid(self):
        cfg, work = self.run_case("cca_ST/cca.yaml",
            lambda c: c["solver"].update(nsteps=16383, cycles=2, output_precision="roundtrip"))
        self.check_tree_spectrum(cfg, work)
        trace, = (work/"results").glob("*_pL.dat")
        with trace.open() as stream:
            self.assertEqual(float(next(stream).split()[0]),cfg["solver"]["Period"]/16383)
        for load, error in [
            (dict(tree_convolution="typo"),"tree_convolution"),
            (dict(alpha=1.,beta=.5),"alpha,beta"),
            (dict(rmin=0.),"rmin"),
            (dict(asym=.5),"asym/expo")]:
            self.run_case("cca_ST/cca.yaml",lambda c: c["network"][0].update(load),error)

    def test_tree_failed_run_preserves_spectra(self):
        old = ["common_carotid_artery_"+name+".dat" for name in ("Zhat", "Y", "pL")]
        def setup(work):
            results = work / "results"
            results.mkdir()
            for name in old:
                (results / name).write_text("previous")
        _, work = self.run_case("cca_ST/cca.yaml",
            lambda c: c["solver"].update(nsteps=9), "Fixed dt violates CFL", setup)
        self.assertFalse(list(work.glob("Zhat*")) + list(work.glob("Y_*")))
        self.assertEqual(sorted(p.name for p in (work / "results").iterdir()), sorted(old))
        for name in old:
            self.assertEqual((work / "results" / name).read_text(), "previous")

    def test_tree_clock(self):
        if not LEGACY_SST:
            self.skipTest("built with EON_LEGACY_SST=OFF")
        cfg, work = self.run_case("cca_ST/cca.yaml")
        self.check_tree_spectrum(cfg, work)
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
