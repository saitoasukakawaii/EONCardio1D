"""Resolve the ICA station in Fig. 4 by independent time and spectral checks."""
import hashlib
from dataclasses import dataclass

import numpy as np

from fossan_figures import centroid, clips, continuous, paths
from fossan_source import MMHG, PAPER, T, check, require

LAYERS = ("full", "method1", "method2")
FIELDS = ("p", "modulus", "q", "phase")
# Include both interpretations of the unnumbered caption and both neighbours.
SITES = (12, 77, 64, 94)
PRINTED = {"method1": (1.45, 1.47, 6.2), "method2": (.57, 1.16, .2)}
# Omit DC and the clipped right edge at 15 Hz. The fundamental is 1.25 Hz.
HARMONICS = np.arange(1, 12)


@dataclass(frozen=True)
class Curve:
    x: np.ndarray
    y: np.ndarray
    box: tuple
    alt: np.ndarray


def extract_ica(sources, resolution=96):
    from pypdf import PdfReader
    doc = PdfReader(check(sources/PAPER, PAPER))
    ops = doc.pages[4].get_contents().operations
    axes = list(clips(ops))
    require(len(axes) == 4, "Fig. 4 axis count")
    result = {}
    for (start, box), key, lo, hi in zip(axes, FIELDS, (70., 0., 3., -40.), (120., 25., 7.5, 100.)):
        x, y, w, h = box
        right = T if key in ("p", "q") else 15.
        lines = list(paths(ops, start, resolution))
        require(len(lines) == 3, f"Fig. 4 layer count for {key}")
        for i, (color, polygons) in enumerate(lines):
            require(color == ("full" if i == 0 else "reduced"), "Fig. 4 layer color")
            if i < 2:
                require(len(polygons) == 1, "expected solid outline")
                # Midpoints of 400 equal intervals avoid extrapolated caps.
                points = alt = continuous(polygons[0], x+w*(np.arange(400)+.5)/400)
            else:
                require(40 <= len(polygons) <= 90, "expected dashed outline")
                points = np.array([centroid(p) for p in polygons])
                alt = np.array([.5*(p.min(0)+p.max(0)) for p in polygons])
            def convert(p):
                return (p-[x, y])/[w, h]*[right, hi-lo]+[0., lo]

            a, b = convert(points), convert(alt)
            inside = (a[:, 0] >= 0.) & (a[:, 0] <= right)
            a, b = a[inside], b[inside]
            require(np.all(np.diff(a[:, 0]) > 0) and np.all(np.diff(b[:, 0]) > 0)
                    and a[0, 0] < .03*right and a[-1, 0] > .97*right
                    and lo <= min(a[:, 1]) < max(a[:, 1]) <= hi, "Fig. 4 axis mapping")
            result[LAYERS[i], key] = Curve(*a.T, box, b)
    return result


def pq(curves, layer):
    # Closed interpolation across the gap between the first and last
    # dashes only for the derived DFT. Point errors use the measured times.
    x = T*(np.arange(400)+.5)/400
    return [np.interp(x, curves[layer, k].x, curves[layer, k].y, period=T) for k in ("p", "q")]


def impedance(p, q):
    p, q = np.asarray(p), np.asarray(q)
    require(p.ndim == 1 and p.shape == q.shape and p.size > 2*max(HARMONICS)
            and np.isfinite(p).all() and np.isfinite(q).all(), "incomplete ICA cycle")
    f = np.fft.rfft(q)
    require(np.max(abs(f)) > 0 and np.min(abs(f[HARMONICS])) > 1e-12*np.max(abs(f)),
            "zero flow harmonic")
    return np.fft.rfft(p)[HARMONICS]/f[HARMONICS]


def observed(curves, layer):
    frequency = HARMONICS/T
    values = []
    for field in ("modulus", "phase"):
        curve = curves[layer, field]
        require(curve.x[0] < min(frequency) and curve.x[-1] > max(frequency), "unobserved frequency")
        values.append(np.interp(frequency, curve.x, curve.y))
    return values[0]*np.exp(1j*np.deg2rad(values[1]))


def describe(curves):
    axes = {}
    for (layer, field), c in curves.items():
        data = np.column_stack((c.x, c.y)).astype("<f8").tobytes()
        axes[layer+"_"+field] = dict(box=c.box, points=len(c.x), first=c.x[0], last=c.x[-1],
             max_gap=max(np.diff(c.x)), alt_mae=np.mean(abs(c.y-np.interp(c.x, *c.alt.T))),
             sha256=hashlib.sha256(data).hexdigest())
    return axes


def spectral(run, site, layer, p, q, curves):
    z, ref = impedance(p, q), observed(curves, layer)
    for h, a, b in zip(HARMONICS, z, ref):
        yield dict(run=run, vessel=site, layer=layer, harmonic=int(h), frequency_hz=h/T,
                   modulus=abs(a), phase_deg=np.angle(a, deg=True), printed_modulus=abs(b),
                   printed_phase_deg=np.angle(b, deg=True), modulus_gap=abs(a)-abs(b),
                   phase_gap_deg=np.angle(a/b, deg=True))


def signals(t, waves, run):
    """The archive is nodal. Both solvers are sampled on the same phase grid."""
    ref = run == "archive"
    end = 3*T if ref else t[-1]
    x = T*np.arange(1, 401)/400
    timed = end-T+x
    require(t[0] <= timed[0] and timed[-1] <= t[-1]+1e-12, "missing ICA cycle")
    result = {}
    for i in SITES:
        key = i if ref else f"v{i}"
        if key in waves:
            w = waves[key]
            result[i] = (np.interp(timed, t, w.p[:, 0])/MMHG, np.interp(timed, t, w.q[:, 0])*1e6)
    return result


def error(p, q, base_p, base_q):
    return dict(p_avg_pct=float(100*np.mean(abs(p/base_p-1))),
                q_avg_pct=float(100*np.mean(abs(q-base_q))/max(base_q)),
                pulse_pct=float(100*abs(np.ptp(p)/np.ptp(base_p)-1)))


def compare(run, traces, curves, data, full=None):
    layer = ("method1" if run == "ica_algebraic" else "method2") if full else "full"
    x = T*np.arange(1, 401)/400
    for site, (p, q) in traces.items():
        p_ref, q_ref = (curves[layer, k] for k in ("p", "q"))
        dp = np.interp(p_ref.x, x, p, period=T)-p_ref.y
        dq = np.interp(q_ref.x, x, q, period=T)-q_ref.y
        delta = error(p, q, *full[site]) if full else dict(p_avg_pct=None, q_avg_pct=None, pulse_pct=None)
        data["ica"].append(dict(run=run, vessel=site, layer=layer, q_min_ml_s=min(q),
              q_max_ml_s=max(q), q_mean_ml_s=np.mean(q), pressure_mae_mmhg=np.mean(abs(dp)),
              flow_mae_ml_s=np.mean(abs(dq)), **delta))
        data["harmonics"].extend(spectral(run, site, layer, p, q, curves))


def initialize(sources, reference, data, meta):
    curves = extract_ica(sources)
    meta["figure4"] = dict(axes=describe(curves), printed=PRINTED, digitized={})
    for layer in LAYERS:
        p, q = pq(curves, layer)
        data["harmonics"].extend(spectral("digitized_"+layer, 64, layer, p, q, curves))
        meta["figure4"]["digitized"][layer] = error(p, q, *pq(curves, "full"))
    t, star, _ = reference
    compare("archive", signals(t, star, "archive"), curves, data)
    return curves
