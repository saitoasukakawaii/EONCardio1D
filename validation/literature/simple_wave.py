#!/usr/bin/env python3
"""Independent nonlinear, inviscid simple-wave check for Boileau B1."""
import argparse
import csv
import hashlib
import json
import math
from functools import lru_cache
from pathlib import Path
import subprocess
import tempfile


AREA = math.pi * .01**2
BETA = 80000.
C = math.sqrt(BETA / 2100.)
TIMES = (.1, .3, .5, .7, .9, 1.1, 1.3, 1.5, 1.8)
METHOD = "characteristic_csl"
# Half of the symmetric 6-point Gauss-Legendre rule on [-1,1].
GAUSS = ((.2386191860831969, .4679139345726910),
         (.6612093864662645, .3607615730481386),
         (.9324695142031520, .1713244923791704))


def point(t, x):
    """Return (A/A0 - 1, Q) on the right-running wave, before steepening."""
    if t < x / C or t - x / C > .13:
        # At .13 the inlet has passed 8 Gaussian widths. Speeds are >= C.
        return 0., 0.
    u = 0.
    offset = (t - .05) * C - x
    for _ in range(30):
        # Evaluate the launch offset without subtracting two O(1) times
        # at every iteration near the far end of the tube.
        delay = (offset + (t - .05)*1.25*u) / (C + 1.25*u)
        q = 1.e-6 * math.exp(-1.e4 * delay**2)
        new = q / (AREA * (1. + u / (4. * C))**4)
        if abs(new - u) <= 1.e-16:
            return math.expm1(4. * math.log1p(new / (4. * C))), q
        u = new
    raise ArithmeticError("simple wave did not converge")


def cell(t, x, dx, panels):
    area = flow = 0.
    for k in range(panels):
        for abscissa, w in GAUSS:
            for s in (-1., 1.):
                pos = x + dx * ((k + .5 + .5 * s * abscissa) / panels - .5)
                da, q = point(t, pos)
                area += w * da
                flow += w * q
    # Apply the wall law to the cell mean, as the native output does.
    a = area / (2 * panels)
    return BETA * a / (math.sqrt(1. + a) + 1.), flow / (2 * panels)


def l2(data, ref):
    denom = math.fsum(x*x for x in ref)
    if not denom or len(data) != len(ref):
        raise ValueError("invalid pulse comparison")
    return math.sqrt(math.fsum((x-y)**2 for x, y in zip(data, ref)) / denom)


@lru_cache(maxsize=None)
def reference(n, t):
    dx = 10. / n
    a, b = [], []
    for i in range(n):
        x = (i + .5) * dx
        a.append(cell(t, x, dx, 1))
        b.append(cell(t, x, dx, 2))
    p, q = zip(*a)
    fine_p, fine_q = zip(*b)
    if max(l2(p, fine_p), l2(q, fine_q)) > 1.e-10:
        raise ValueError("insufficient cell quadrature")
    return fine_p, fine_q


def measure(path, n, reverse):
    with path.open(newline="") as f:
        reader = csv.reader(f)
        if next(reader) != ["t", "x", "area_m2", "flow_m3_s", "pressure_pa"]:
            raise ValueError("unexpected pulse columns")
        rows = [tuple(map(float, r)) for r in reader]
    if len(rows) != n * len(TIMES):
        raise ValueError("incomplete pulse outputs")
    pressure, flow, peak = [], [], []
    for j, time in enumerate(TIMES):
        block = rows[j*n:(j+1)*n]
        for i, (t, x, a, q, p) in enumerate(block):
            if (not all(map(math.isfinite, (t, x, a, q, p))) or a <= 0 or
                    abs(t - time) > 1.e-12 or abs(x - (i + .5)*10/n) > 1.e-12 or
                    abs(p - BETA * (math.sqrt(a / AREA) - 1.)) > 1.e-8):
                raise ValueError("nonphysical or misregistered pulse record")
        native_p = [r[4] for r in block]
        native_q = [r[3] for r in block]
        if reverse:
            native_p.reverse()
            native_q = [-q for q in reversed(native_q)]
        if j == len(TIMES)-1:
            remaining = max(map(abs, native_p))
            break
        p, q = reference(n, time)
        pressure.append(l2(native_p, p))
        flow.append(l2(native_q, q))
        peak.append(max(native_p)/max(p) - 1.)
    return {"pressure_relative_l2": max(pressure), "flow_relative_l2": max(flow),
            "pressure_first_relative_l2": pressure[0], "pressure_last_relative_l2": pressure[-1],
            "peak_last_relative_bias": peak[-1], "remaining_max_pa": remaining}


def run(exe, root, method, n=1000, courant=.64, mean=False, reverse=False):
    path = root / f"{method}-{n}-{courant}-{mean}-{reverse}.csv"
    cmd = [exe, str(n), "0", path, method]
    if courant != .64:
        cmd += ["--courant", str(courant)]
    if mean:
        cmd.append("--mean")
    if reverse:
        cmd.append("--reverse")
    receipt = subprocess.run(cmd, check=True, stdout=subprocess.PIPE, text=True).stdout
    settings = {k: v for k, v in (s.split("=", 1) for s in receipt.split() if "=" in s)}
    if (settings.get("reconstruction") != method or float(settings["courant"]) != courant or
            settings["inflow"] != ("mean" if mean else "midpoint") or
            settings["direction"] != ("reverse" if reverse else "forward")):
        raise ValueError("unexpected pulse driver options")
    return {"method": method, "cells": n, "courant": courant, "inflow": settings["inflow"],
            "direction": settings["direction"], "steps": int(settings["steps"]),
            "cumulative_mass_m3": float(settings["cumulative_mass_m3"]),
            "raw_sha256": hashlib.sha256(path.read_bytes()).hexdigest(), **measure(path, n, reverse)}


def suite(exe, root, full):
    cases = [run(exe, root, method) for method in ("mc", METHOD)]
    cases.append(run(exe, root, METHOD, reverse=True))
    if full:
        for method in ("mc", METHOD):
            cases.extend(run(exe, root, method, n=n) for n in (2000, 4000))
            cases.extend(run(exe, root, method, courant=c) for c in (.2, .4, .5, .8, .9, .98))
            cases.append(run(exe, root, method, mean=True))
    for row in cases:
        if row["method"] != METHOD:
            continue
        limit = .03*(1000/row["cells"])**2
        if (row["remaining_max_pa"] > .005 or row["cumulative_mass_m3"] > 1.e-14 or
                max(row["pressure_relative_l2"], row["flow_relative_l2"]) > limit):
            raise ValueError(f"simple-wave check failed: {row}")
    for key in ("pressure_relative_l2", "flow_relative_l2"):
        if cases[1][key] > .2*cases[0][key] or abs(cases[1][key]-cases[2][key]) > 1.e-6:
            raise ValueError(f"{key} improvement or direction symmetry failed")
    return {"scope": "Boileau B1, inviscid nonlinear simple wave, cell averages",
            "times_s": TIMES[:-1], "remaining_time_s": TIMES[-1], "runs": cases}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        print(json.dumps(suite(args.driver.resolve(), Path(tmp), args.full), indent=2, allow_nan=False))
