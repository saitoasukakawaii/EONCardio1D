"""Rudenick phantom parameters with independent linear 1-D and 0-D oracles.

Geometry, fluid, fitted tear resistances and wall inputs come from PLoS ONE
10.1371/journal.pone.0124011, Methods and Table 1. The actual experiment's
inflow traces and per-case peripheral loads are NOT assumed known here.
Standard library only. See rudenick.md for sign conventions and limitations.
"""
import argparse
import cmath
import csv
import json
import math
from pathlib import Path
import subprocess
import tempfile

from orifice import inertance

LENGTH = .16
RADIUS = (.008, .01615)
THICKNESS = (.002, .001)
RHO, MU = 997.0479, .00089
MMHG = 133.32236842105263
ML = 1.e-6
RESISTANCE = {4: 2.2200 * MMHG / ML, 10: .1434 * MMHG / ML}
# Proximal/distal diameter (mm) -> false lumen E (MPa), C (mL/mmHg)
FL = {(4, 0): (3.82, .1110), (10, 0): (2.41, .1760),
      (0, 4): (2.97, .1427), (0, 10): (1.55, .2735),
      (4, 4): (4.19, .1011), (4, 10): (2.86, .1480),
      (10, 4): (1.51, .2813), (10, 10): (2.49, .1700)}
TL = (1.07, .0016)

# Synthetic excitation. Scale all phasor flows by the same peripheral R
# so rows of the four-state solve have comparable units.
RP = MMHG / ML
BASE = 8000.
PERIOD = .8
WAVES = {1: 1.+0j, 4: .45+.3j, 8: .28-.17j}
NAMES = ("pT0", "pF0", "pTL", "pFL", "out", "proximal", "distal")
MOBILE = 4.e-9  # optional extra test, not part of the published model
# Independent sensitivity case with a 2 mm long cylindrical orifice.
INERTANCE = {d: inertance(RHO, math.pi*(d*.0005)**2, .002) for d in RESISTANCE}


def parameters(pair, mode):
    """Whole-length R, L, C in SI. The E and C columns need not agree."""
    if mode not in ("modulus", "table", "mobile", "inertial"):
        raise ValueError("unknown wall input")
    for r, h, (e, c) in zip(RADIUS, THICKNESS, (TL, FL[pair])):
        area = math.pi*r*r
        compliance = (c*ML/MMHG if mode == "table" else
                      1.5*math.pi*r**3*LENGTH/(h*e*1.e6))
        yield 8*MU*LENGTH/(math.pi*r**4), RHO*LENGTH/area, compliance


def solve(rows, rhs):
    """Pivoted complex four-equation solve, independent of junction Newton."""
    a = [list(row)+[b] for row, b in zip(rows, rhs)]
    for j in range(4):
        k = max(range(j, 4), key=lambda i: abs(a[i][j]))
        a[j], a[k] = a[k], a[j]
        if abs(a[j][j]) < 1.e-12:
            raise ArithmeticError("rank deficient transfer problem")
        a[j] = [v/a[j][j] for v in a[j]]
        for i in range(4):
            if i != j:
                a[i] = [v-a[i][j]*w for v, w in zip(a[i], a[j])]
    return tuple(row[-1] for row in a)


def transfer(pair, mode, harmonic, *, lumped=False):
    """Return y(0), y(1), and coefficients of exp(xG)y(0), x in [0,1].

    y = [p_T, p_F, Rp*Q_T, Rp*Q_F]. +x in both lumens. Each pressure
    perturbation equals its total-head perturbation at linear order at rest.
    """
    iw = 2j*math.pi*harmonic/PERIOD
    (rt, lt, ct), (rf, lf, cf) = parameters(pair, mode)
    cs = LENGTH*MOBILE if mode == "mobile" else 0.
    zt, zf = (rt+iw*lt)/RP, (rf+iw*lf)/RP

    def gradient(y):
        pt, pf, qt, qf = y
        flap = cs*(pt-pf)
        return -zt*qt, -zf*qf, -iw*RP*(ct*pt+flap), -iw*RP*(cf*pf-flap)

    def propagate(y):
        if lumped:
            # Rudenick Eqs. 4-7: upstream capacitance, then series R and L.
            pt, pf, qt, qf = y
            _, _, dt, df = gradient(y)
            return (pt-zt*(qt+dt), pf-zf*(qf+df), qt+dt, qf+df), None
        terms = [y]
        for k in range(1, 41):
            terms.append(tuple(v/k for v in gradient(terms[-1])))
        if max(map(abs, terms[-1])) > 1.e-19:
            raise ArithmeticError("increase matrix exponential order")
        return tuple(map(sum, zip(*terms))), terms

    # Missing openings impose zero FL flux. The distal opening has the
    # opposite sign to axial FL outflow under the common TL -> FL convention.
    def admittance(d):
        if not d:
            return 0.
        return RP/(RESISTANCE[d]+iw*INERTANCE[d]) if mode == "inertial" else RP/RESISTANCE[d]

    gp, gd = map(admittance, pair)

    def constraints(y):
        pt, pf, qt, qf = y
        at, af, bt, bf = propagate(y)[0]
        return qt+qf, qf-gp*(pt-pf), bf+gd*(at-af), at-bt-bf

    basis = [tuple(float(i == j) for i in range(4)) for j in range(4)]
    start = solve(zip(*(constraints(col) for col in basis)), [1., 0., 0., 0.])
    end, coeffs = propagate(start)
    residual = constraints(start)
    if max(abs(v-b) for v, b in zip(residual, [1, 0, 0, 0])) > 2.e-13:
        raise ArithmeticError("inconsistent two-lumen matching")
    return start, end, coeffs


def response(pair, mode, harmonic, *, lumped=False):
    a, b, _ = transfer(pair, mode, harmonic, lumped=lumped)
    return dict(zip(NAMES, (a[0], a[1], b[0], b[1], b[2]+b[3], a[3], -b[3])))


def case(pair, mode, cells, samples, amplitude=1., cycles=2):
    """Use exact linear cell averages at t=0 to avoid a long startup."""
    initial = [[0.]*4 for _ in range(cells)]
    for harmonic, weight in WAVES.items():
        _, _, terms = transfer(pair, mode, harmonic)
        for j, row in enumerate(initial):
            left, right = j/cells, (j+1)/cells
            for k, coeff in enumerate(terms, 1):
                mean = cells*(right**k-left**k)/k
                for i, c in enumerate(coeff):
                    row[i] += amplitude*(c*weight).real*mean
    wave = [[PERIOD*j/samples,
             amplitude*sum((w*cmath.exp(2j*math.pi*h*j/samples)).real
                           for h, w in WAVES.items())/RP] for j in range(samples)]
    wave.append([PERIOD, wave[0][1]])
    vessels = []
    for i, ((_, _, c), radius, h, mat) in enumerate(zip(
            parameters(pair, mode), RADIUS, THICKNESS, (TL, FL[pair]))):
        data = dict(label=("TL", "FL")[i], sn=2*i+1, tn=2*i+2, L=LENGTH, M=cells, R0=radius,
                    gamma_profile=2., Pd=BASE, Pinit=[BASE+r[i] for r in initial],
                    Qinit=[r[i+2]/RP for r in initial])
        if mode == "table":
            data.update(beta=2.*math.pi*radius**2*LENGTH/c)
        else:
            data.update(E=mat[0]*1.e6, h0=h)
        vessels.append(data)
    holes = [dict(id=name, trueNode=j+1, falseNode=j+3, R=RESISTANCE[d])
             for j, (name, d) in enumerate(zip(("proximal", "distal"), pair)) if d]
    if mode == "inertial":
        for hole in holes:
            j = hole["trueNode"]-1
            q0 = sum((weight*response(pair, mode, h)[hole["id"]]).real for h, weight in WAVES.items())
            hole.update(inertance=INERTANCE[pair[j]], Qinit=amplitude*q0/RP)
    # At each FL end a zero external supply exposes the head to the probe.
    # It still allows the full internal transfer into or out of the FL.
    supplies = [dict(node=1, type="flow", value=wave),
                dict(node=2, type="resistance", R=RP, value=BASE),
                dict(node=3, type="flow", value=0.), dict(node=4, type="flow", value=0.)]
    paired = dict(trueLumen="TL", falseLumen="FL", wall="linear",
                  flapCompliance=MOBILE if mode == "mobile" else 0.)
    return dict(project_name="rudenick", outputDir="output",
                blood=dict(rho=RHO, mu=MU, sigma=.5),
                solver=dict(scheme="dissection", Period=PERIOD, cycles=cycles,
                            Ccfl=.42, OUTPUTNSTEP=1000000, order=2),
                dissection=dict(pairs=[paired], nodeTears=holes, nodeBoundaries=supplies),
                network=vessels)


def read_cycle(out, pair, samples, cycles):
    """Sample only accepted clocks (stage 0), never the Euler predictor."""
    clocks = {(k*PERIOD+PERIOD*j/samples): k*samples+j
              for k in range(cycles) for j in range(samples)}
    rows = [{} for _ in clocks]
    if len(rows) != samples*cycles:
        raise AssertionError("waveform clocks overlapped")

    def probe(name):
        with (out / (name+".csv")).open(newline="", encoding="utf-8") as file:
            reader = csv.reader(file)
            fields = next(reader)
            stage, time = map(fields.index, ("stage", "time_s"))
            for values in reader:
                if values[stage] != "0":
                    continue
                j = clocks.get(float(values[time]))
                if j is not None:
                    yield rows[j], dict(zip(fields, values))

    def record(row, key, value):
        if key in row or not math.isfinite(value):
            raise AssertionError(f"duplicate or nonfinite {key}")
        row[key] = value

    for row, data in probe("node_boundaries"):
        node = int(data["node"])
        record(row, ("pT0", "pTL", "pF0", "pFL")[node-1], float(data["head_Pa"])-BASE)
        if node == 2:
            record(row, "out", -RP*float(data["injection_m3_s"]))
    for row, data in probe("node_tears"):
        record(row, data["id"], RP*float(data["Q_TF_m3_s"]))
    for row in rows:
        for name, d in zip(("proximal", "distal"), pair):
            if not d:
                record(row, name, 0.)
        if set(row) != set(NAMES):
            raise AssertionError(f"missing sample at an inlet knot: {row!r}")

    limits = {"blood_defect_m3": 5.e-16, "max_node_defect_m3_s": 2.1e-17,
              "max_head_defect_Pa": 2.1e-9, "max_power_defect_W": 5.e-13}
    peaks = dict.fromkeys(limits, 0.)
    steps = 0
    with (out / "balance.csv").open(newline="", encoding="utf-8") as file:
        for steps, row in enumerate(csv.DictReader(file), 1):
            for key, limit in limits.items():
                v = abs(float(row[key]))
                if not v <= limit:
                    raise AssertionError((key, v, limit))
                peaks[key] = max(peaks[key], v)
    if not steps or float(row["time_s"]) != cycles*PERIOD:
        raise AssertionError("incomplete simulation")
    return rows, steps, peaks


def components(rows, amplitude):
    return {h: {key: 2*sum(row[key]*cmath.exp(-2j*math.pi*h*j/len(rows))
                            for j, row in enumerate(rows))/(amplitude*w*len(rows))
                for key in NAMES} for h, w in WAVES.items()}


def run(exe, pair, mode, cells, samples=1024, amplitude=1.):
    cfg = case(pair, mode, cells, samples, amplitude)
    with tempfile.TemporaryDirectory(prefix="rudenick-") as tmp:
        root = Path(tmp)
        inp = root / "model.yaml"
        inp.write_text(json.dumps(cfg, allow_nan=False), encoding="utf-8")
        proc = subprocess.run([exe, "-i", inp], cwd=root, capture_output=True, text=True, timeout=300)
        if proc.returncode:
            raise RuntimeError(proc.stderr + proc.stdout)
        rows, steps, peaks = read_cycle(root / "output", pair, samples, cfg["solver"]["cycles"])
    prev = components(rows[:samples], amplitude)
    actual = components(rows[-samples:], amplitude)
    harmonic = {}
    for h, v in actual.items():
        ref = response(pair, mode, h)
        err = {key: abs(v[key]-ref[key]) for key in NAMES}
        # All scaled with Qin (or Rp*Qin) so a near-zero transfer cannot
        # create a spurious divergence of a per-signal relative error.
        harmonic[h] = dict(max_error=max(err.values()), worst=max(err, key=err.get),
                           input_error=err["pT0"], tear_error=max(err["proximal"], err["distal"]),
                           drift=max(abs(v[key]-prev[h][key]) for key in NAMES))
    return dict(pair=pair, mode=mode, cells=cells, samples=samples, amplitude_Pa=amplitude,
                steps=steps, peaks=peaks, harmonic=harmonic,
                max_error=max(v["max_error"] for v in harmonic.values()),
                drift=max(v["drift"] for v in harmonic.values()))


def check_reference():
    """Cross-check the series against scalar modes and passive steady limits."""
    for pair in FL:
        for mode in ("modulus", "table", "mobile", "inertial"):
            rt, rf = list(parameters(pair, mode))
            # At steady flow only a double opening conducts. The FL and
            # its tears form a series resistance parallel to the TL.
            series = (sum(RESISTANCE[d] for d in pair)+rf[0]) if all(pair) else math.inf
            fraction = rt[0]/(rt[0]+series)
            for lumped in (False, True):
                dc = response(pair, mode, 0, lumped=lumped)
                if max(abs(dc["out"]-1.), abs(dc["proximal"]-fraction),
                       abs(dc["distal"]+fraction), abs(dc["pT0"]-1.-rt[0]*(1.-fraction)/RP)) > 1.e-13:
                    raise AssertionError("incorrect DC split or opening sign")
            for h in WAVES:
                a, b, _ = transfer(pair, mode, h)
                # Work supplied at the inlet covers the outlet and tear
                # losses, with the remaining positive part due to tube drag.
                loss = abs(b[2]+b[3])**2
                for d, v in zip(pair, (a, b)):
                    if d:
                        loss += RESISTANCE[d]*abs(v[3])**2/RP
                if not a[0].real > loss:
                    raise AssertionError("non-passive reference")
                if mode == "mobile":
                    continue
                for i, (r, l, c) in enumerate((rt, rf)):
                    iw = 2j*math.pi*h/PERIOD
                    z = (r+iw*l)/RP
                    k = cmath.sqrt(z*iw*RP*c)
                    pt = cmath.cosh(k)*a[i]-z*cmath.sinh(k)/k*a[i+2]
                    qt = cmath.cosh(k)*a[i+2]-k*cmath.sinh(k)/z*a[i]
                    if max(abs(pt-b[i]), abs(qt-b[i+2])) > 1.e-13:
                        raise AssertionError("inconsistent distributed reference")


def contrasts():
    """Show the two paper parameterizations and the effect of lumping."""
    rows = []
    for pair in FL:
        for h in WAVES:
            all_z = {mode: response(pair, mode, h)["pT0"] for mode in ("modulus", "table")}
            lumped = response(pair, "modulus", h, lumped=True)["pT0"]
            z = all_z["modulus"]
            rows.append(dict(pair=pair, hz=h/PERIOD, zin_over_rp=[z.real, z.imag],
                             delta_table=abs(z-all_z["table"]), delta_lumped=abs(z-lumped)))
    return rows


def verify(exe, full):
    check_reference()
    modes = {"modulus": [(0, 10), (4, 10)], "table": [(4, 0)], "mobile": [(10, 10)],
             "inertial": [(10, 4)]}
    results = []
    for mode, short in modes.items():
        for pair in (FL if full else short):
            grids = [8, 16]
            if full:
                grids += [32, 64] if mode == "mobile" else [32]
            runs = [run(exe, pair, mode, n) for n in grids]
            limit = (.005 if mode == "mobile" else .002) if full else .008
            fine = runs[-1]
            passed = (all(a["max_error"] > b["max_error"] for a, b in zip(runs, runs[1:]))
                      and fine["max_error"] < limit and fine["drift"] < .001)
            print(mode, pair, " ".join(f"{v['cells']}={v['max_error']:.6g}" for v in runs),
                  "pass" if passed else "FAIL", flush=True)
            results.append(dict(mode=mode, pair=pair, runs=runs, limit=limit, passed=passed))
    controls = []
    if full:
        # Strongest distal transfer. Hold two factors fixed in each comparison.
        controls = [run(exe, (0, 10), "mobile", n, samples, amplitude) for n, samples, amplitude in
                    [(32, 2048, 1.), (32, 2048, .5), (64, 2048, 1.), (128, 2048, 1.)]]
        a, b, c, d = [v["max_error"] for v in controls]
        print("distal sensitivity", a, b, c, d, flush=True)
        if abs(a-b) > .0001 or not (a > c > d and d < .0015):
            raise AssertionError("check the mobile distal-only refinement")
    return {"source": "https://doi.org/10.1371/journal.pone.0124011",
            "scope": "Synthetic small-signal test. Published geometry and wall/tear parameters, "
                     "synthetic inflow and load. Mobile flap and tear inertia are separate extensions.",
            "max_error": "Maximum complex error in p/(Rp*Qin) and Q/Qin over all seven channels and frequencies",
            "orifice": "https://arxiv.org/abs/2001.04904", "inertance_Pa_s2_m3": INERTANCE,
            "period_s": PERIOD, "frequencies_Hz": [h/PERIOD for h in WAVES],
            "flap_m2_per_pa": MOBILE, "Rp_Pa_s_per_m3": RP,
            "zin_contrasts": contrasts(), "cases": results, "controls": controls,
            "pass": all(v["passed"] for v in results)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path, help="HREATS-TFBLAB binary")
    parser.add_argument("--full", action="store_true", help="all openings, walls and refinement controls")
    parser.add_argument("--out", type=Path, help="save checks and independent transfer contrasts")
    args = parser.parse_args()
    report = verify(args.executable.resolve(), args.full)
    if args.out:
        args.out.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    raise SystemExit(0 if report["pass"] else 1)
