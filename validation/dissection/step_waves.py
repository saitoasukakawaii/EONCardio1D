"""Small waves on a moving TL/FL equilibrium across an abrupt material jump.

The continuous reference propagates head and flow perturbations, including
mean advection and cross-lumen compliance, by a complex matrix exponential.
The solver starts at the unperturbed equilibrium. No solver state, Riemann
data, or numerical pressure inverse enters the frequency-domain solution.
"""
import cmath
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

from rudenick import solve

RHO = 1060.
BASE_FLOW = (4.e-5, -1.8e-5)
BASE_HEAD = (9000., 8700.)
OUTLET = (4.2e7, 2.7e7)
RP = 4.e7
PERIOD = .25
LENGTH, CUT = .12, .05
AREA = ((.00016, .00012), (.00008, .00025))
BETA = ((52500., 72000.), (82000., 50500.))
CS = (4.e-9, 2.e-9)
WAVE = {1: (1.+0.j, -.35+.2j), 3: (.25-.36j, .15+.47j)}


def material(k, mobile):
    a = AREA[k]
    u = [q/v for q, v in zip(BASE_FLOW, a)]
    p = [h-.5*RHO*s*s for h, s in zip(BASE_HEAD, u)]
    cs = CS[k] if mobile else 0.
    ref = [a[i]-cs*(p[i]-p[1-i]) for i in range(2)]
    return p, ref, cs, u


def perturb(y, k, mobile):
    # In a uniform section the compliance matrix D=dA/dp is constant
    # to first order. Invert (I - diag(rho*u^2/A) D) directly.
    a = AREA[k]
    _, ref, cs, u = material(k, mobile)
    d = [2.*ref[i]/BETA[k][i]+cs for i in range(2)]
    g = [RHO*u[i]**2/a[i] for i in range(2)]
    rhs = [y[i]-RHO*u[i]*y[i+2]/(a[i]*RP) for i in range(2)]
    t, f = 1.-g[0]*d[0], 1.-g[1]*d[1]
    det = t*f-g[0]*g[1]*cs**2
    if min(t, f, det) <= 0.:
        raise ArithmeticError("critical mean flow")
    p = [(f*rhs[0]-g[0]*cs*rhs[1])/det, (t*rhs[1]-g[1]*cs*rhs[0])/det]
    return p, [d[i]*p[i]-cs*p[1-i] for i in range(2)]


def propagate(y, length, k, mobile, iw):
    # dQ/dx = -s dA, dH/dx = -rho*s*(dQ-u*dA)/A.
    u = material(k, mobile)[3]
    terms = [y]
    for j in range(1, 50):
        v = terms[-1]
        _, da = perturb(v, k, mobile)
        rhs = [RHO*(v[i+2]/RP-u[i]*da[i])/AREA[k][i] for i in range(2)]
        rhs.extend(RP*r for r in da)
        terms.append([-iw*length*r/j for r in rhs])
    if max(map(abs, terms[-1])) > 1.e-24:
        raise ArithmeticError("matrix exponential tolerance")
    return list(map(sum, zip(*terms)))


def reference(h, mobile, xs):
    iw = 2j*math.pi*h/PERIOD

    def path(y, x):
        y = propagate(y, min(CUT, x), 0, mobile, iw)
        return propagate(y, x-CUT, 1, mobile, iw) if x > CUT else y

    def system(y):
        v = path(y, LENGTH)
        p, _ = perturb(v, 1, mobile)
        return y[2], y[3], p[0]-OUTLET[0]*v[2]/RP, p[1]-OUTLET[1]*v[3]/RP

    y0 = solve(zip(*(system([float(i == j) for i in range(4)]) for j in range(4))), [*WAVE[h], 0., 0.])
    if max(abs(a-b) for a, b in zip(system(y0), [*WAVE[h], 0., 0.])) > 1.e-12:
        raise ArithmeticError("continuous boundary mismatch")
    for x in xs:
        y = path(y0, x)
        p = perturb(y, int(x > CUT), mobile)[0]
        yield p+y[2:]


def model(n, mobile, samples, cycles, amplitude, network):
    cut = round(CUT*n/LENGTH)
    if abs(cut*LENGTH/n-CUT) > 1.e-12:
        raise ValueError("grid does not resolve the material step")
    cells = [0]*cut+[1]*(n-cut)
    sections = [material(k, mobile) for k in (0, 1)]
    vessels = []
    for i, label in enumerate("TF"):
        wave = []
        for j in range(samples):
            v = sum((w[i]*cmath.exp(2j*math.pi*h*j/samples)).real for h, w in WAVE.items())
            wave.append([PERIOD*j/samples, BASE_FLOW[i]+amplitude*v/RP])
        wave.append([PERIOD, wave[0][1]])
        outlet = dict(type="resistance", R=OUTLET[i], value=sections[1][0][i]-OUTLET[i]*BASE_FLOW[i])
        vessels.append(dict(label=label, M=n, L=LENGTH, sn=1+2*i, tn=2+2*i,
                            Pd=[sections[k][0][i] for k in cells], Qinit=BASE_FLOW[i],
                            A0=[sections[k][1][i] for k in cells], beta=[BETA[k][i] for k in cells],
                            inlet=dict(type="flow", value=wave), outlet=outlet))
    pair = dict(trueLumen="T", falseLumen="F", flapCompliance=[sections[k][2] for k in cells])
    return dict(outputDir="out", solver=dict(scheme="dissection", reconstruction="total_head",
                Period=PERIOD, cycles=cycles, Ccfl=.42, order=2, outputSamples=samples, outputCycles=cycles-2),
                blood=dict(rho=RHO, mu=0.), dissection=dict(pairs=[pair]) if network else pair,
                network=vessels)


def run(exe, n, mobile, network=False, amplitude=1., samples=512, cycles=6):
    cut = round(CUT*n/LENGTH)
    # Two fixed regions plus the last and first cells on each side.
    probes = (n//12, n//4, cut-1, cut, 2*n//3, 11*n//12)
    xs = [(i+.5)*LENGTH/n for i in probes]
    cfg = model(n, mobile, samples, cycles, amplitude, network)
    record = {(i, side): {} for i in probes for side in "TF"}
    with tempfile.TemporaryDirectory(prefix="step-waves-") as tmp:
        path = Path(tmp)
        case = path / "model.yaml"
        case.write_text(json.dumps(cfg, allow_nan=False))
        proc = subprocess.run([exe, "-i", case], cwd=path, capture_output=True, text=True, timeout=180)
        if proc.returncode:
            raise RuntimeError(proc.stdout+proc.stderr)
        with (path / "out" / ("fields.csv" if network else "paired.csv")).open() as file:
            for r in csv.DictReader(file):
                i, t = int(r["cell"]), float(r["time_s"])
                if i not in probes or t <= 0.:
                    continue
                for side in (r["vessel"] if network else "TF"):
                    suffix = "" if network else "_"+side
                    if t in record[i, side] or abs(float(r["x_m"])-(i+.5)*LENGTH/n) > 1.e-14:
                        raise ValueError("unexpected position or duplicate phase")
                    record[i, side][t] = (float(r["p"+suffix+"_Pa"]), float(r["Q"+suffix+"_m3_s"]))

    def project(i, h, cycle):
        t = [PERIOD*(cycle+j/samples) for j in range(1, samples+1)]
        weights = [2*cmath.exp(-2j*math.pi*h*j/samples)/(amplitude*samples)
                   for j in range(1, samples+1)]
        base = material(int(i >= cut), mobile)[0]
        signal = []
        for field in (0, 1):
            for lane, name in enumerate("TF"):
                offset = BASE_FLOW[lane] if field else base[lane]
                y = sum(w*(record[i, name][s][field]-offset) for w, s in zip(weights, t))
                signal.append(RP*y if field else y)
        return signal

    errors, drift = [], []
    for h in WAVE:
        for i, ref in zip(probes, reference(h, mobile, xs)):
            actual = project(i, h, cycles-1)
            prev = project(i, h, cycles-2)
            errors.extend(abs(x-y) for x, y in zip(actual, ref))
            drift.extend(abs(x-y) for x, y in zip(actual, prev))
    if not all(map(math.isfinite, errors+drift)):
        raise ValueError("nonfinite amplitude")
    print("network" if network else "pair", "mobile" if mobile else "locked", n,
          "max", max(errors), "drift", max(drift), flush=True)
    return max(errors), max(drift)


def check(exe, full=False):
    for mobile in (False, True):
        previous = math.inf
        for n in ((12, 24, 48, 96, 192) if full else (12, 24, 48)):
            error, drift = run(exe, n, mobile)
            if error > .6*previous or drift > 1.e-6 or (n >= 48 and error > .25/n):
                raise AssertionError("step transmission refinement or periodicity failed")
            previous = error
        if full:
            for amplitude in (1., .5):
                error, drift = run(exe, 96, mobile, network=True, amplitude=amplitude)
                if error > .0026 or drift > 1.e-6:
                    raise AssertionError("network step transmission or periodicity failed")


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve(), "--full" in sys.argv[2:])
