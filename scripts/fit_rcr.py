"""Periodic RCR identification from one uniformly sampled pressure/flow cycle.

Implements the constrained two-parameter objective of Fossan et al. (2018),
section 2.4.2. Input and returned coefficients use SI. The independent
variable for the outer search is log(R2*C), not a fitted initial pressure.
"""
import argparse
import csv
from dataclasses import asdict, dataclass
import json
import math
from pathlib import Path

import numpy as np


def check(ok, why):
    if not ok:
        raise ValueError(why)


class PeriodicFilter:
    """Exact periodic response of tau du/dt + u = Q for linear segments."""

    def __init__(self, flow, period):
        self.q = np.asarray(flow, dtype=float)
        check(self.q.ndim == 1 and self.q.size >= 3 and np.isfinite(self.q).all()
              and 0 < period < math.inf, "expected a finite flow cycle and positive period")
        self.dt = period/self.q.size
        self.spectrum = np.fft.rfft(self.q)
        # 1 - exp(-i omega dt) remains accurate close to zero frequency.
        self.diff = -np.expm1(-2j*np.pi*np.arange(len(self.spectrum))/self.q.size)

    def __call__(self, tau):
        check(0 < tau < math.inf, "expected a finite positive time constant")
        x = self.dt/tau
        check(0. < x < math.inf, "time constant out of range")
        a = math.exp(-x)
        decay = -math.expm1(-x)
        # u[n] = a*u[n-1] + b*q[n-1] + (1-a-b)*q[n].
        if x < .001:
            b = x*(.5+x*(-1/3+x*(1/8+x*(-1/30+x/144))))
        else:
            b = decay/x-a
        transfer = (decay-b*self.diff)/(decay+a*self.diff)
        transfer[0] = 1.
        return np.fft.irfft(self.spectrum*transfer, n=self.q.size)


def response(flow, period, r1, r2, c, pout):
    check(all(0. < x < math.inf for x in (r1, r2, c)) and math.isfinite(pout), "invalid RCR")
    cycle = PeriodicFilter(flow, period)
    return pout+r1*cycle.q+r2*cycle(r2*c)


def best_linear(offset, slope):
    """Minimize sum |slope*R1 - offset| exactly by a weighted median."""
    use = slope != 0.
    check(use.any(), "constant flow cannot identify the resistance split")
    ratio = offset[use]/slope[use]
    weights = abs(slope[use])
    order = np.argsort(ratio)
    cumulative = np.cumsum(weights[order])
    return float(ratio[order[np.searchsorted(cumulative, .5*cumulative[-1])]])


def search(evaluate, period, grid):
    """Bracket local candidates in log time and refine their absolute errors."""
    from scipy.optimize import minimize_scalar
    logs = np.linspace(math.log(period)-4*math.log(10.), math.log(period)+3*math.log(10.), grid)
    scores = np.array([evaluate(x)[0] for x in logs])
    check(np.all(np.isfinite(scores)), "non-finite objective")
    indices = np.flatnonzero((scores[1:-1] <= scores[:-2]) & (scores[1:-1] <= scores[2:]))+1
    trials = [(scores[i], logs[i]) for i in (0, grid-1)]
    for i in indices:
        result = minimize_scalar(lambda x: evaluate(x)[0], bounds=(logs[i-1], logs[i+1]),
                                 method="bounded", options={"xatol": 1e-12})
        check(result.success, "unresolved periodic fit")
        trials.extend(((result.fun, result.x), (scores[i], logs[i])))
    _, best = min(trials)
    return best, best in (logs[0], logs[-1])


@dataclass(frozen=True)
class Fit:
    R1: float
    R2: float
    Cc: float
    Pout: float
    tau_s: float
    mean_relative_pct: float
    rms_pa: float
    mean_bias_pa: float
    fallback: bool
    unconstrained_r1_fraction: float
    sensitivity_correlation: float


def fit(pressure, flow, period, pout, impedance=None, total=None, grid=161):
    """Fit a passive RCR with a fixed mean resistance and static downstream pressure.

    The characteristic impedance is a fallback for an unphysical optimum.
    If no positive time constant is identifiable, refuse to export the fit.
    """
    p = np.asarray(pressure, dtype=float)
    cycle = PeriodicFilter(flow, period)
    q = cycle.q
    check(p.shape == q.shape and p.size >= 8 and np.isfinite(p).all() and np.all(p > 0)
          and math.isfinite(pout), "expected matching samples and strictly positive pressure")
    check(np.mean(q) > 0 and np.ptp(q) > 1.e-10*np.max(abs(q)), "need pulsatile positive mean flow")
    check(isinstance(grid, int) and 21 <= grid <= 4097, "invalid search grid")
    rt = float((p.mean()-pout)/q.mean()) if total is None else float(total)
    check(0 < rt < math.inf, "invalid fixed total resistance")
    if impedance is not None:
        check(0 < impedance < rt, "characteristic impedance must lie between zero and Rtotal")

    def evaluate(log_tau, fixed=None):
        u = cycle(math.exp(log_tau))
        offset = (p-pout-rt*u)/p
        slope = (q-u)/p
        r1 = best_linear(offset, slope) if fixed is None else fixed
        return float(np.mean(abs(offset-slope*r1))), r1

    opt, bound = search(evaluate, period, grid)
    error, r1 = evaluate(opt)
    free = float(r1/rt)
    fallback = not 0. < r1 < rt
    if fallback:
        check(impedance is not None, "non-passive optimum, supply a valid characteristic impedance")
        opt, bound = search(lambda x: evaluate(x, impedance), period, grid)
        error, r1 = evaluate(opt, impedance)
    check(not bound, "time constant hit search boundary")
    tau = math.exp(opt)
    r1 = float(r1)
    r2 = rt-r1
    c = tau/r2
    delta = response(q, period, r1, r2, c, pout)-p

    # Sensitivities of pressure to log(R1/R2) and log(C) at fixed Rtotal.
    # With two columns, the covariance correlation equals minus their cosine.
    h = 1e-5
    du = (cycle(tau*math.exp(h))-cycle(tau*math.exp(-h)))/(2*h)
    s1 = r1*r2/rt*(q-cycle(tau)-du)
    s2 = r2*du
    denom = np.linalg.norm(s1)*np.linalg.norm(s2)
    check(denom > 0 and np.isfinite(denom), "singular pressure sensitivities")
    corr = float(-np.dot(s1, s2)/denom)
    check(abs(corr) < 1.-1e-10, "indistinguishable RCR parameters")
    return Fit(r1, r2, c, float(pout), tau, 100*error, float(np.sqrt(np.mean(delta**2))),
               float(delta.mean()), fallback, free, corr)


def load_cycle(path, period):
    with path.open() as stream:
        reader = csv.DictReader(stream)
        names = ("time_s", "pressure_pa", "flow_m3_s")
        check(tuple(reader.fieldnames or ()) == names, "expected time_s,pressure_pa,flow_m3_s")
        values = []
        for row in reader:
            check(None not in row and all(row[k] for k in names), "malformed sample")
            values.append([float(row[k]) for k in names])
    check(len(values) >= 8 and np.isfinite(values).all() and 0 < period < math.inf,
          "invalid cycle length or non-finite sample")
    t, p, q = np.asarray(values).T
    check(np.all(np.diff(t) > 0) and np.max(abs(np.diff(t)-period/len(t))) < 1e-9*period/len(t),
          "use exactly one uniform cycle with no duplicated endpoint")
    return p, q


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--period", type=float, required=True, help="seconds")
    parser.add_argument("--pout", type=float, required=True, help="Pa")
    parser.add_argument("--impedance", type=float, help="Pa s/m^3")
    parser.add_argument("--total", type=float, help="override mean resistance in Pa s/m^3")
    args = parser.parse_args()
    pressure, flow = load_cycle(args.input, args.period)
    result = fit(pressure, flow, args.period, args.pout, args.impedance, args.total)
    print(json.dumps(asdict(result), indent=2, allow_nan=False))
