#!/usr/bin/env python3
"""Independent characteristic and staggered-grid linearized references; no EON calls.

Pressure perturbations and Z*Q are both in Pa. The reference resolves the
distributed wave equation and both compliant reservoirs simultaneously.
"""
import argparse
import hashlib
import json
import pathlib
import numpy as np
from scipy.integrate import solve_ivp

RHO, MU = 1060., .004
A0 = np.pi * .003**2
BETA = 700000. * .0003 / ((1. - .5**2) * .003)
C_WAVE = np.sqrt(BETA / (2. * RHO))
Z = RHO * C_WAVE / A0
DRAG = 8. * np.pi * MU / (RHO * A0)
C_RES, R_RES = 2e-10, 2e8
LENGTH, DELTA, BASE = .1, 20., 10000.
TIME = np.linspace(0., .2, 201)
CHANNELS = ("p_left", "p_right", "p_quarter", "p_mid", "z_q_mid")
REFERENCE_LIMIT = .01
NATIVE_LIMIT = .05
MASS_LIMIT = 1e-13

def staggered_reference(n):
    dx = LENGTH / n
    # p at cell centers, w=Z*q at faces, two reservoir pressures.
    y0 = np.zeros(2*n+3)
    y0[-2:] = DELTA, -DELTA
    def rhs(_, y):
        p, w = y[:n], y[n:2*n+1]
        pl, pr = y[-2:]
        dp = -C_WAVE * np.diff(w) / dx
        dw = np.empty(n+1)
        dw[1:n] = -C_WAVE * np.diff(p) / dx
        dw[0] = -2.*C_WAVE*(p[0]-(pl-R_RES/Z*w[0]))/dx
        dw[n] = -2.*C_WAVE*((pr+R_RES/Z*w[n])-p[-1])/dx
        dw -= DRAG*w
        return np.r_[dp, dw, -w[0]/(Z*C_RES), w[n]/(Z*C_RES)]
    sol = solve_ivp(rhs, (TIME[0], TIME[-1]), y0, t_eval=TIME,
                    method="DOP853", rtol=1e-9, atol=1e-10,
                    max_step=.2*dx/C_WAVE)
    if not sol.success or sol.y.shape != (2*n+3, len(TIME)):
        raise RuntimeError("independent reference integration failed")
    # Independent linearized total inventory conservation.
    storage = A0/(RHO*C_WAVE**2)*dx*np.sum(sol.y[:n], axis=0)
    storage += C_RES*(sol.y[-2]+sol.y[-1])
    if np.max(np.abs(storage)) > 1e-15:
        raise RuntimeError("independent reference volume ledger failed")
    return np.column_stack((sol.y[-2], sol.y[-1],
                            .5*(sol.y[n//4-1]+sol.y[n//4]),
                            .5*(sol.y[n//2-1]+sol.y[n//2]),
                            sol.y[n+n//2]))


def reference(n):
    # Linear characteristics p+w and p-w, propagated one spatial interval
    # per step (Courant number 1). Friction is split into two half steps.
    # The reservoir/Robin conditions are imposed at each endpoint and the
    # storage ODEs are advanced by trapezoidal integration. No EON routines.
    if n % 4:
        raise ValueError("reference grid must be divisible by four")
    dx = LENGTH/n
    h = dx/C_WAVE
    a = np.exp(-DRAG*h/2)
    k = R_RES/Z
    r, s = np.zeros(n+1), np.zeros(n+1)
    pl, pr = DELTA, -DELTA
    r[0], s[-1] = 2*pl/(1+k), 2*pr/(1+k)
    values, times = [], []
    max_mass = 0.
    def record(t):
        nonlocal max_mass
        p, w = .5*(r+s), .5*(r-s)
        storage = A0/(RHO*C_WAVE**2)*dx*(np.sum(p[1:-1])+.5*(p[0]+p[-1]))
        storage += C_RES*(pl+pr)
        max_mass = max(max_mass, abs(storage))
        times.append(t)
        values.append([pl,pr,p[n//4],p[n//2],w[n//2]])
    record(0.)
    for i in range(1,int(np.ceil(TIME[-1]/h))+1):
        wl, wr = .5*(r[0]-s[0]), .5*(r[-1]-s[-1])
        p,w = .5*(r+s), .5*(r-s)*a
        ra,sa = p+w,p-w
        rr,ss = np.empty_like(r),np.empty_like(s)
        rr[1:],ss[:-1] = ra[:-1],sa[1:]
        # Boundary friction uses the old incoming characteristic during the
        # split; this boundary closure is first order and must be refined.
        rr[0],ss[-1] = ra[0],sa[-1]
        p,w = .5*(rr+ss), .5*(rr-ss)*a
        r,s = p+w,p-w
        b = h/(2*Z*C_RES)
        pl = (pl-b*(wl-s[0]/(1+k)))/(1+b/(1+k))
        pr = (pr+b*(wr+r[-1]/(1+k)))/(1+b/(1+k))
        r[0] = (2*pl+(k-1)*s[0])/(1+k)
        s[-1] = (2*pr+(k-1)*r[-1])/(1+k)
        record(i*h)
    if max_mass>1e-15:
        raise RuntimeError("characteristic reference volume ledger failed")
    values=np.asarray(values)
    return np.column_stack([np.interp(TIME,times,values[:,j]) for j in range(len(CHANNELS))])

def error(a, b):
    return dict(zip(CHANNELS, (np.sqrt(np.mean((a-b)**2, axis=0))/DELTA).tolist()))

def read_native(path):
    raw = np.genfromtxt(path, delimiter=",", names=True)
    required = ("t", "p_left", "p_right", "p_quarter", "p_mid", "q_mid", "volume_0d", "volume_1d")
    if raw.dtype.names != required or raw.shape != TIME.shape:
        raise ValueError(f"unexpected native CSV shape: {path}")
    if not all(np.isfinite(raw[x]).all() for x in required):
        raise ValueError("nonfinite native data")
    if not np.allclose(raw["t"], TIME, rtol=0., atol=1e-12):
        raise ValueError("wrong phase grid (no fitted shift allowed)")
    values = np.column_stack([raw["p_left"]-BASE, raw["p_right"]-BASE,
                              raw["p_quarter"]-BASE, raw["p_mid"]-BASE, Z*raw["q_mid"]])
    if np.max(np.abs(values[0]-np.array([DELTA,-DELTA,0.,0.,0.]))) > 1e-6:
        raise ValueError("unexpected native initial state")
    v = raw["volume_0d"]+raw["volume_1d"]
    expected_initial = 2*C_RES*BASE + A0*LENGTH
    if abs(v[0]-expected_initial) > 1e-12:
        raise ValueError("wrong initial total volume")
    # Reconstruct reservoir storage independently from SI pressures.
    if np.max(np.abs(raw["volume_0d"]-C_RES*(raw["p_left"]+raw["p_right"]))) > 1e-13:
        raise ValueError("native 0D pressure/storage relation failed")
    return values, float(np.max(np.abs(v-v[0])))

def main(directory, reference_only=False):
    a, b = reference(200), reference(400)
    sa, sb = staggered_reference(200), staggered_reference(400)
    staggered_error = error(sa,sb)
    reference_error = error(a,b)
    results = {"scope": "manufactured linearization, not published waveform reproduction",
               "reference": {"method":"characteristics", "cells":[200,400], "errors":reference_error,
                             "limit":REFERENCE_LIMIT,
                             "pass":max(reference_error.values()) <= REFERENCE_LIMIT},
               "staggered_diagnostic": {"cells":[200,400], "errors":staggered_error,
                   "limit":REFERENCE_LIMIT, "pass":max(staggered_error.values()) <= REFERENCE_LIMIT},
               "native": [], "normalization_pa":DELTA,
               "native_limit":NATIVE_LIMIT, "mass_limit_m3":MASS_LIMIT}
    np.savetxt(directory/"reference-400.csv",
               np.column_stack((TIME,b)), delimiter=",", comments="",
               header="t,p_left_delta,p_right_delta,p_quarter_delta,p_mid_delta,z_q_mid")
    np.savetxt(directory/"staggered-reference-400.csv", np.column_stack((TIME,sb)),
               delimiter=",", comments="", header="t,p_left_delta,p_right_delta,p_quarter_delta,p_mid_delta,z_q_mid")
    if reference_only:
        print(json.dumps(results, indent=2, allow_nan=False))
        return 0 if results["reference"]["pass"] else 1
    for n in (20,40,80):
        path = directory/f"native-{n}.csv"
        x, mass = read_native(path)
        errors = error(x,b)
        results["native"].append({"cells":n,"sha256":hashlib.sha256(path.read_bytes()).hexdigest(),
                                  "errors":errors,"worst":max(errors.values()),"mass_m3":mass})
    coarse, mid, fine = results["native"]
    results["refinement_pass"] = fine["worst"] <= coarse["worst"] and fine["worst"] <= mid["worst"]+.002
    results["pass"] = (results["reference"]["pass"] and results["refinement_pass"]
                       and fine["worst"] <= NATIVE_LIMIT
                       and all(x["mass_m3"] <= MASS_LIMIT for x in results["native"]))
    text = json.dumps(results, indent=2, allow_nan=False)+"\n"
    (directory/"linear-closed-loop-audit.json").write_text(text, encoding="utf-8")
    print(text)
    return 0 if results["pass"] else 1

if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=pathlib.Path)
    p.add_argument("--reference-only", action="store_true")
    args=p.parse_args()
    raise SystemExit(main(args.directory, args.reference_only))
