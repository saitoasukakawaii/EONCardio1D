"""Check periodic storage and mechanical power under a 1D reduction.

Operates on measurements only. No solver, parameter estimation, pressure
offset correction or time alignment enters the original TBADFlow runs.
"""
import argparse
import io
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

import tbadflow as tb
import tbadflow_data as data

SUPPLEMENT_SHA = "59918b38c0c37a5c4e5f9a87912f550bedd13dccb33cd06a3948234f4eca1de1"
METHODS = ("pooled", "terminal", "inlet", "outlet", "inlet_fraction")
SIGNS = np.array([1., 1., -1.])  # incoming T5 + F5 minus downstream DAo


def read_area(path):
    """Table S9, first frame, maximum and mean in mm^2 in the MRI panels."""
    from pypdf import PdfReader

    pdf = PdfReader(io.BytesIO(data.verified(path, SUPPLEMENT_SHA)))
    lines = pdf.pages[2].extract_text().splitlines()
    if lines[0].split() != "AAo TL1 TL2 TL3 TL4 TL5 FL1 FL2 FL3 FL4 FL5 DAodist".split():
        raise ValueError("unexpected S9 columns")
    result = {}
    for i, label in enumerate(data.LABELS):
        j = 3+4*i
        rows = [s.split() for s in lines[j:j+3]]
        if lines[j-1] != "TBAD"+label or [r[0] for r in rows] != ["A0", "Amax", "Amean"]:
            raise ValueError("unexpected S9 rows")
        a = np.array([r[2:] for r in rows], dtype=float)
        if (a.shape != (3, 11) or not np.array_equal(a[0], tb.AREA[label])
                or not (a > 0.).all() or not (a[1] >= a[0]).all() or not (a[1] > a[2]).all()):
            raise ValueError("invalid S9 area data")
        result[label] = a
    return result


def peak_storage(q, period=1.):
    """max(V)-mean(V) for a periodic piecewise-linear net inflow, in mL.

    Remove only the DC error so the primitive is periodic. Its extrema
    occur at knots or zero crossings. Integrate the quadratic exactly.
    """
    q = np.asarray(q, dtype=float)
    if q.ndim == 0 or q.shape[-1] < 2 or not np.isfinite(q).all() or not period > 0.:
        raise ValueError("invalid net flow")
    h = period/q.shape[-1]
    a = q-q.mean(axis=-1, keepdims=True)
    b = np.roll(a, -1, axis=-1)
    delta = .5*h*(a+b)
    start = np.cumsum(delta, axis=-1)-delta
    mean = np.mean(start+h*(2.*a+b)/6., axis=-1)
    rise = .5*h*a*a/np.where((a > 0.) & (b < 0.), a-b, np.inf)
    return np.max(start+rise, axis=-1)-mean


def storage(q, last, area):
    # 1 mm^2 * 1 m = 1 mL. The pointwise maximum need not occur at
    # the same time everywhere, so the integral gives an upper bound.
    excess = area[1]-area[2]
    e = excess[:-1].reshape(2, 5)
    span = np.diff(tb.X)
    capacity = .5*(e[:, :-1]+e[:, 1:])*span
    net = -np.diff(q, axis=1)
    need = peak_storage(net)
    tail = e[:, -1].sum()*(tb.LENGTH-tb.X[-1])+excess[-1]*tb.DISTAL
    joint = q[:, -1].sum(axis=0)-last
    return dict(net_error_ml_s=net.mean(axis=-1).tolist(), required_ml=need.tolist(),
                capacity_ml=capacity.tolist(), ratio=(need/capacity).tolist(),
                minimum_span_m=(need/capacity*span).tolist(),
                terminal_required_ml=float(peak_storage(joint)), terminal_capacity_ml=float(tail))


def project(q, first, last, method):
    """Project means only. The output is for a gauge-invariant diagnostic."""
    if q.shape != (2, 5, len(last)) or len(first) != len(last):
        raise ValueError("expected two lanes, five stations and two DAo traces")
    mean = q.mean(axis=(1, 2))
    if method == "pooled":
        # min sum_ij (u_i-mean_ij)^2 + (sum u_i-mean_D)^2
        mean += (last.mean()-mean.sum())/7.
    elif method == "terminal":
        mean = q[:, -1].mean(axis=1)
        mean += (last.mean()-mean.sum())/3.
    elif method == "inlet":
        mean += .5*(first.mean()-mean.sum())
    elif method == "outlet":
        mean += .5*(last.mean()-mean.sum())
    elif method == "inlet_fraction":
        mean *= first.mean()/mean.sum()
    else:
        raise ValueError("unknown mean flow constraint")
    if not np.isfinite(mean).all() or not (mean > 0.).all():
        raise ValueError("expected positive net flow in both channels")
    raw = np.vstack([q[:, -1], last])
    correction = np.r_[mean, mean.sum()]-raw.mean(axis=1)
    return raw+correction[:, None], correction


def pressure_power(p, q):
    """Periodic average of P(t)*Q(t+lag) in mW at all pressure-grid lags.

    Both traces are piecewise linear. MRI knots must be a subset of the
    pressure knots. The [1,4,1]/6 filter integrates their product exactly.
    """
    n, m = p.shape[-1], q.shape[-1]
    if n % m or min(n, m) < 2 or not np.isfinite(p).all() or not np.isfinite(q).all():
        raise ValueError("incompatible waveform grids")
    qfine = np.array([np.interp(np.arange(n)*(m/n), np.arange(m), row, period=m) for row in q])
    raw = np.fft.ifft(np.fft.fft(qfine)*np.fft.fft(p).conj()).real/n
    return (tb.MMHG*1.e-3/6.)*(4.*raw+np.roll(raw, 1, axis=-1)+np.roll(raw, -1, axis=-1))


def extrema(knots, half_window=.5):
    """Exact continuous phase extrema for the piecewise-cubic correlation."""
    n = len(knots)
    c = CubicSpline(np.arange(n+1)/n, np.r_[knots, knots[0]], bc_type="periodic")
    roots = c.derivative().roots(extrapolate=False)
    inside = roots[np.isfinite(roots) & (np.minimum(roots, 1.-roots) <= half_window)]
    values = c(np.r_[0., half_window, 1.-half_window, inside])
    return float(values.min()), float(values.max())


def positive_cube(q):
    """Exact integral of max(Q,0)^3 on the unit cycle, including reversals."""
    r = np.roll(q, -1, axis=-1)
    a, b = np.maximum(q, 0.), np.maximum(r, 0.)
    integral = .25*(a+b)*(a*a+b*b)
    cut = q*r < 0.
    integral[cut] *= (a[cut]+b[cut])/np.abs(q[cut]-r[cut])
    return np.mean(integral, axis=-1)


def kinetic_power(q, area):
    # mL/s divided by mm^2 is m/s. Return mW.
    return .5e-3*tb.RHO*(positive_cube(q)-positive_cube(-q))/area**2


def loss(p, q, area):
    # Remove a common pressure datum; any constant gives the same total.
    if abs(SIGNS @ q.mean(axis=1)) > 1.e-10:
        raise ValueError("inconsistent cycle-mean flows")
    work = pressure_power(p-p[-1].mean(), q)
    kinetic = kinetic_power(q, area)
    segments = SIGNS[:, None]*(work+kinetic[:, None])
    total = np.sum(segments, axis=0)
    low, high = extrema(total)
    return dict(unshifted_mW=float(total[0]), min_mW=low, max_mW=high,
                pressure_mW=float(SIGNS @ work[:, 0]), kinetic_mW=float(SIGNS @ kinetic),
                minimum_common_offset_mmHg=max(0., -high)/(q[-1].mean()*tb.MMHG*1.e-3),
                independent_one_sample_max_mW=sum(extrema(s, 1./p.shape[-1])[1] for s in segments),
                independent_half_frame_max_mW=sum(extrema(s, .5/q.shape[-1])[1] for s in segments),
                independent_full_cycle_max_mW=sum(extrema(s)[1] for s in segments))


def envelope(p, q, mean_area, max_area):
    """Sensitivity only. The 90% floor and kinetic factors are hypothetical.

    Give each boundary its most favorable time-dependent area and kinetic
    correction on forward and reversed portions. This can overstate the
    available power; it is an upper bound within the stated ranges.
    """
    forward = np.where(SIGNS[:, None] > 0., q, -q)
    pos, neg = positive_cube(forward), positive_cube(-forward)
    pressure_max = extrema(SIGNS @ pressure_power(p-p[-1].mean(), q))[1]
    return float(pressure_max+.5e-3*tb.RHO*np.sum(2.*pos/(.9*mean_area)**2-neg/max_area**2))


def beat_sensitivity(beats, q, area):
    """Test all 5^3 separate pressure-beat choices, no pairing assumed."""
    work = pressure_power(beats-beats[:, 2].mean(), q)
    kinetic = float(SIGNS @ kinetic_power(q, area))
    extrema_by_beat = []
    for i, j, k in product(range(len(beats)), repeat=3):
        response = work[i, 0]+work[j, 1]-work[k, 2]+kinetic
        extrema_by_beat.append(extrema(response))
    limits = np.asarray(extrema_by_beat)
    return dict(min_mW=float(limits.min()), max_mW=float(limits.max()),
                negative_all_lags=int((limits[:, 1] < 0.).sum()), combinations=len(limits))


def case(label, n, beats, flow, area):
    t, f = (flow[label, lane, n] for lane in "TF")
    q = np.stack([t[1:6], f[1:6]])
    b = np.stack([beats[label][name] for name in ("T5", "F5", "outlet")], axis=1)
    p = b.mean(axis=0)
    cross = area[:, [4, 9, 10]]
    variations = {}
    for method in METHODS:
        u, change = project(q, t[0], t[-1], method)
        item = loss(p, u, cross[2])
        item.update(correction_ml_s=change.tolist(),
                    first_area_max_mW=loss(p, u, cross[0])["max_mW"],
                    peak_area_max_mW=loss(p, u, cross[1])["max_mW"],
                    expanded_upper_mW=envelope(p, u, cross[2], cross[1]))
        if method == "pooled":
            item["beats"] = beat_sensitivity(b, u, cross[2])
        variations[method] = item
    return dict(label=label, frames=n, storage=storage(q, t[-1], area), terminal_loss=variations)


def audit(pressure_path, paper_path, supplement_path):
    beats = data.read_pressure(pressure_path, keep_beats=True)
    p = {label: {site: v.mean(axis=0) for site, v in group.items()} for label, group in beats.items()}
    flow = data.read_flow(paper_path)
    area = read_area(supplement_path)
    source = data.audit(p, flow)
    records = [case(label, n, beats, flow, area[label]) for label in data.LABELS for n in (20, 40)]
    return dict(article=data.DOI, dataset=data.DATA, source_audit=source,
                source_sha256=dict(paper=data.PAPER_SHA, pressure=data.PRESSURE_SHA,
                                   supplement=SUPPLEMENT_SHA),
                scope="Cycle-mean diagnostic on catheter and figure-derived MRI signals. "
                      "Distances are model assumptions. Pressure work uses periodic linear "
                      "interpolants. Mean projections do not change any solver input.",
                stations_m=tb.X.tolist(), cases=records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pressure", type=Path)
    parser.add_argument("paper", type=Path)
    parser.add_argument("supplement", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    report = audit(args.pressure, args.paper, args.supplement)
    args.out.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    for r in report["cases"]:
        item = r["terminal_loss"]["pooled"]
        print(r["label"], r["frames"], "storage ratio T4-5 %.2f" % r["storage"]["ratio"][0][-1],
              "terminal mW %.3f [%.3f, %.3f]" % (item["unshifted_mW"], item["min_mW"], item["max_mW"]))
