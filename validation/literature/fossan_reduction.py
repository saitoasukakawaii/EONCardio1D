"""Systemic network truncation on the healthy geometry only.

The red subgraphs were read against the numbered supplement. Keep each
original segment ID even when its position in the YAML list changes.
"""
from collections import defaultdict
from dataclasses import asdict, replace
from functools import lru_cache
import math
import sys
import numpy as np

from fossan_balance import read_diagnostics
from fossan_fields import native
from fossan_network import RUNS, setup
from fossan_source import CVP, T, endpoints, model, require
from fossan_steady import steady
from fossan_study import ROOT, validate

sys.path.insert(0, str(ROOT/"scripts"))
from fit_rcr import fit, response

# Fig. 13 (also Figs. 15–16) and Fig. 6 (also Figs. 14 and 17).
PRESSURE31 = (1, 2, 3, 4, 5, 6, 7, 14, 15, 18, 19, 20, 21, 26, 27, 28, 29, 34, 35,
              36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47)
CAROTID25 = (1, 2, 3, 4, 5, 6, 7, 12, 13, 14, 15, 18, 19, 26, 27, 28, 29, 34, 35,
             81, 82, 85, 86, 89, 90)
CAROTID5 = (1, 2, 3, 4, 5)
MCA38 = (1, 2, 3, 4, 5, 6, 7, 12, 13, 14, 15, 18, 19, 20, 21, 26, 27, 28, 29,
         56, 57, 58, 59, 60, 61, 62, 63, 64, 66, 68, 77, 78, 81, 82, 85, 86, 93, 94)
MCA15 = (1, 2, 3, 4, 5, 12, 13, 60, 64, 66, 68, 77, 78, 93, 94)

# Alternative controls that carry the communicating vessels through their
# confluences. These extra segments do not belong to the published masks.
MCA43 = tuple(sorted(set(MCA38) | {16, 17, 65, 79, 80}))
MCA28 = tuple(sorted(set(MCA15) | {6, 7, 14, 15, 18, 19, 20, 21, 56, 57, 58, 59, 62}))
MASKS = {len(m): m for m in (PRESSURE31, CAROTID25, CAROTID5, MCA38, MCA15, MCA43, MCA28)}


def cuts(segments, keep):
    """Only allow complete junctions inside the remaining network."""
    seen = set(keep)
    require(1 in seen and len(seen) == len(keep) and seen <= set(segments), "invalid retained set")
    for i, s in segments.items():
        if any(k in seen for k in s.children):
            require(i in seen and set(s.children) <= seen, f"incomplete junction below {i}")
    return tuple(i for i in sorted(seen) if segments[i].children and segments[i].children[0] not in seen)


def truncate(segments, keep, loads):
    require(set(loads) == set(cuts(segments, keep)), "missing or extraneous replacement outlets")
    reduced = {i: segments[i] for i in sorted(keep)}
    for i, values in loads.items():
        require(len(values) == 3 and all(0 < k < math.inf for k in values), f"non-passive outlet {i}")
        reduced[i] = replace(segments[i], children=(), rcr=tuple(values))
    endpoints(reduced)
    return reduced


def downstream(segments, state):
    """Eqs. 2.9, 2.10 and A.6. Reorient by solved Q before splitting a merge."""
    pairs = endpoints(segments)
    incoming, outgoing, destination = defaultdict(list), defaultdict(list), {}
    for i, (start, end) in pairs.items():
        q = state[i].q
        require(math.isfinite(q) and q != 0, f"ambiguous mean direction at {i}")
        if q < 0.:
            start, end = end, start
        destination[i] = end
        incoming[end].append(i)
        outgoing[start].append(i)
    active = set()

    @lru_cache(None)
    def distal(i):
        require(i not in active, "recirculating paths cannot be lumped by A.6")
        node = destination[i]
        if segments[i].rcr:
            require(not outgoing[node] and len(incoming[node]) == 1, "invalid terminal direction")
            r1, r2, c = segments[i].rcr
            return c*r2/(r1+r2+state[i].resistance)
        active.add(i)
        require(outgoing[node] and 1 <= len(incoming[node]) <= 2, "invalid oriented junction")
        value = sum(state[k].compliance+distal(k) for k in outgoing[node])/len(incoming[node])
        active.remove(i)
        return value

    return {i: distal(i) for i in segments}


def algebraic(i, state, extra):
    """Method 1. R at the distal end excludes the retained artery itself."""
    v = state[i]
    require(v.q > 0., "negative mean flow at passive outlet")
    r = (v.pout-CVP)/v.q
    require(r > v.impedance > 0 and extra[i] > 0., f"non-passive algebraic cut {i}")
    return (v.impedance, r-v.impedance, extra[i])


def local_fits(segments, flow, waves, diagnostics, sites):
    """Fit all potential cuts independently from one native healthy solution."""
    inflow = float(np.trapezoid(flow[:, 1], flow[:, 0])/T)
    state = steady(segments, inflow)
    extra = downstream(segments, state)
    first, second, records = {}, {}, {}
    for i in sorted(set(sites)):
        w = waves[f"v{i}"]
        n = len(w.q)//2
        p, q = w.p[n:, -1], w.q[n:, -1]
        row = diagnostics[i-1]
        require(row["vessel"] == i-1, "unexpected healthy vessel index")
        pmean, qmean = row["Pmean_out"], row["Qmean_out"]
        record = dict(steady_ml_s=state[i].q*1e6, transient_ml_s=qmean*1e6, mean_pa=pmean,
                      impedance=state[i].impedance, c_eq=extra[i])
        records[i] = record
        if state[i].q > 0:
            rcr = algebraic(i, state, extra)
            first[i] = rcr
            prediction = response(q, T, *rcr, CVP)
            record.update(algebraic=rcr, algebraic_pct=float(100*np.mean(abs(prediction/p-1))))
        if qmean <= 0.:
            record.update(rejected="nonpositive mean flow")
            continue
        # Fix the total resistance with the full-step integrals, not the
        # decimated samples used to identify the split and compliance.
        rt = (pmean-CVP)/qmean
        try:
            fitted = fit(p, q, T, CVP, state[i].impedance, total=rt)
        except ValueError as exc:
            if str(exc) != "time constant hit search boundary":
                raise
            record.update(rejected=str(exc))
            continue
        record.update(optimized=asdict(fitted))
        second[i] = (fitted.R1, fitted.R2, fitted.Cc)
    return first, second, records


def reductions(folder, healthy):
    segments = model(folder)
    cfg, flow = setup(folder, RUNS["healthy_2"])
    evidence = validate(healthy, cfg, flow)
    _, waves, _ = native(healthy, cfg)
    values = read_diagnostics(healthy/"results/cycle_diagnostics.csv", cfg["network"], cfg["solver"])
    edges = {k: cuts(segments, mask) for k, mask in MASKS.items()}
    a, b, records = local_fits(segments, flow, waves, values[-1], set().union(*edges.values()))
    networks = {}
    for k, keep in MASKS.items():
        for method, fitted in (("m1", a), ("m2", b)):
            if set(edges[k]) <= set(fitted):
                loads = {i: fitted[i] for i in edges[k]}
                networks[f"{method}_{k}"] = truncate(segments, keep, loads)
    return networks, flow, records, evidence
