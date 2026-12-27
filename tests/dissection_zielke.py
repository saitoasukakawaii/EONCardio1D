"""Independent oscillatory pipe reference for paired and branched wall memory."""
import cmath
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

RHO, MU, L, PERIOD, BASE = 1100., .0044, .16, .5, 8000.
RADIUS = {"T": .002, "F": .003}
SPEED = {"T": 5., "F": 4.}
WAVES = {1: 1.e-4+0j, 4: -.3e-4j}
SAMPLES = 512
CYCLES = 8


def inlet(lane, harmonic):
    return WAVES[harmonic]*(1. if lane == "T" else -.75)


def exact(lane, harmonic, x, duct=None):
    # For exp(i omega t), evaluate z*I1(z)/I2(z) by backward recurrence.
    # No pole table, time integration, or solver shear routines are used.
    r = RADIUS[lane]
    nu = MU/RHO
    iw = 2j*math.pi*harmonic/PERIOD
    z2 = iw*r*r/nu
    if duct is None:
        eta = 1.
        g = 256.
        for k in range(127, 1, -1):
            g = 2*k+z2/g
    else:
        g, eta = duct(z2, ASPECT[lane])
    w = iw+2*nu*g/r**2
    k = cmath.sqrt(iw*w)/SPEED[lane]
    f = inlet(lane, harmonic)/cmath.cosh(k*L)
    u = f*cmath.cosh(k*(L-x))
    p = f*RHO*w*cmath.sinh(k*(L-x))/k
    return {"p": p, "Q": math.pi*r*r*u, "WSS": MU*g*u/(r*eta)}


def model(cells, network):
    tubes = []
    for i, (lane, r) in enumerate(RADIUS.items()):
        wave = []
        for j in range(SAMPLES):
            v = sum((inlet(lane, h)*cmath.exp(2j*math.pi*h*j/SAMPLES)).real for h in WAVES)
            wave.append([j*PERIOD/SAMPLES, v*math.pi*r*r])
        wave.append([PERIOD, wave[0][1]])
        tubes.append(dict(label=lane, M=cells, L=L, R0=r, beta=2*RHO*SPEED[lane]**2, Pd=BASE,
                          sn=2*i+1, tn=2*i+2, inlet=dict(type="flow", value=wave),
                          outlet=dict(type="pressure", value=BASE)))
    definition = dict(trueLumen="T", falseLumen="F", flapCompliance=0., wall="linear")
    return dict(project_name="oscillatory", outputDir="results-dissection",
                solver=dict(scheme="dissection", wall_friction="zielke", Ccfl=.42, order=2,
                            Period=PERIOD, cycles=CYCLES, outputSamples=SAMPLES),
                dissection=dict(pairs=[definition]) if network else definition,
                blood=dict(rho=RHO, mu=MU), network=tubes)


def compare(exe, cells, network, kernels=None, duct=None, total_head=False):
    cfg = model(cells, network)
    cfg["solver"]["energy_audit"] = True
    if total_head:
        cfg["solver"]["reconstruction"] = "total_head"
    if kernels is not None:
        for tube in cfg["network"]:
            tube["wall_kernel"] = kernels[tube["label"]]
    # Read only snapshots to avoid retaining every RK stage in memory.
    with TemporaryDirectory(prefix="zielke-") as tmp:
        root = Path(tmp)
        case = root / "case.yaml"
        case.write_text(json.dumps(cfg))
        proc = subprocess.run([exe, "-i", case], cwd=tmp, capture_output=True, text=True, timeout=180)
        if proc.returncode:
            raise RuntimeError(proc.stdout+proc.stderr)
        path = root / cfg["outputDir"] / ("fields.csv" if network else "paired.csv")
        with path.open() as f:
            rows = list(csv.DictReader(f))
        with (path.parent/"energy.csv").open() as file:
            energy = [(float(r["friction_loss_J"]), float(r["remainder_J"])) for r in csv.DictReader(file)
                      if float(r["time_s"]) > (CYCLES-1)*PERIOD]
    # The static outlet has no AC pressure component. For the linear
    # reference, inlet pressure work equals cycle dissipation.
    terms = [exact(lane, h, 0., duct) for lane in RADIUS for h in WAVES]
    work = .5*PERIOD*math.fsum((r["p"]*r["Q"].conjugate()).real for r in terms)
    loss_error = abs(math.fsum(row[0] for row in energy)/work-1.)
    remainder = abs(math.fsum(row[1] for row in energy)/work)
    if not (work > 0. and math.isfinite(loss_error) and math.isfinite(remainder)):
        raise AssertionError("invalid energy budget")
    print("energy", cells, "relative loss error", loss_error, "relative remainder", remainder, flush=True)
    if cells >= 64 and max(loss_error, remainder) > .004:
        raise AssertionError(("energy mismatch", loss_error, remainder))
    errors = {}
    for lane in RADIUS:
        for cell in (cells//4, cells//2, 3*cells//4):
            trace = [r for r in rows if r.get("vessel", lane) == lane and int(r["cell"]) == cell
                     and float(r["time_s"]) > 0.]
            times = [float(r["time_s"]) for r in trace]
            if times != [PERIOD*(CYCLES-1+j/SAMPLES) for j in range(1, SAMPLES+1)]:
                raise ValueError("wrong clocks")
            x = (cell+.5)*L/cells
            if not all(abs(float(r["x_m"])-x) < 1.e-15 for r in trace):
                raise ValueError("wrong station")
            for h in WAVES:
                for key, value in exact(lane, h, x, duct).items():
                    name = key+("" if network else "_"+lane)+("_m3_s" if key == "Q" else "_Pa")
                    y = [float(r[name])-(BASE if key == "p" else 0.) for r in trace]
                    amp = 2*sum(v*cmath.exp(-2j*math.pi*h*t/PERIOD)
                                for t, v in zip(times, y))/SAMPLES
                    err = float(abs((amp-value)/value))
                    if not math.isfinite(err):
                        raise AssertionError((lane, cell, h, key, amp, value))
                    errors[key] = max(errors.get(key, 0.), err)
    return errors


ASPECT = {"T": 4., "F": 1.}


def check(exe, full=False, sections=False, total_head=False):
    kernels = duct = None
    if sections:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"validation"/"dissection"))
        try:
            from section_kernel import discretize, reduce_kernel
            from section_reference import duct, rectangle
        except ModuleNotFoundError as error:
            if error.name not in ("numpy", "scipy"):
                raise
            print("section check requires NumPy and SciPy")
            raise SystemExit(77)
        kernels = {lane: reduce_kernel(discretize(rectangle(ratio), 6))
                   for lane, ratio in ASPECT.items()}
    grids = (8, 16, 32, 64, 128) if full else (16, 32, 64)
    for network in (False, True):
        previous = None
        for n in grids:
            error = compare(exe, n, network, kernels, duct, total_head)
            print("network" if network else "pair", n, error, flush=True)
            if previous and any(error[k] > .45*previous[k] for k in error):
                raise AssertionError(("non-convergent harmonic response", previous, error))
            if n >= 64 and max(error.values()) >= .006:
                raise AssertionError(("harmonic mismatch", error))
            previous = error


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve(), "--full" in sys.argv[2:], "--sections" in sys.argv[2:],
          "--total-head" in sys.argv[2:])
