"""Predeclared controls on mean-state closure and inflow reconstruction."""
import numpy as np

from fossan_network import Case, configuration
from fossan_source import MMHG, T, archive, inlet, model, require
from fossan_steady import rescale, steady

# Section 2.6.3. Values are bpm, ejection duration (s), net stroke volume (mL).
RATES = {"slow": (56, .315, 106.), "fast": (120, .2, 44.)}
CONTROLS = ("age_static", "age_prior", "age_static_prior")
VARIANTS = (*CONTROLS, "slow", "fast", "slow_support", "fast_support", "fast_literal")


def waveform(original, mode, support=False):
    """Stretch the prescribed nonzero pulse, keep regurgitation, close with zero.

    Use time of first positive-to-negative crossing as the baseline ejection
    time. The support-duration control includes the reverse lobe in ET.
    """
    rate, et, sv = RATES[mode]
    duration = 60./rate
    t, q = np.asarray(original, dtype=float).T
    require(t[0] == 0. and np.all(np.diff(t) > 0) and np.isfinite(q).all() and q[0] == q[-1] == 0.,
            "invalid root flow")
    crosses = np.flatnonzero((q[:-1] > 0.) & (q[1:] <= 0.))
    active = np.flatnonzero(abs(q) > 1e-12)
    require(len(crosses) > 0 and len(active) > 1, "no ejection crossing")
    j = crosses[0]
    end = active[-1]+1
    base_et = t[end] if support else t[j]+q[j]*(t[j+1]-t[j])/(q[j]-q[j+1])
    x = np.r_[t[:end+1]*(et/base_et), duration]
    y = np.r_[q[:end], 0., 0.]
    volume = np.trapezoid(y, x)
    require(x[-2] < duration and volume > 0., "nonpositive SV or overlap of prescribed pulses")
    return np.column_stack((x, y*(sv*1e-6/volume)))


def modify(segments, base_q, q, target, dynamic=True, stiff_first=True, literal=False):
    """Compare pressure conventions and the order of the two Appendix A.5 steps."""
    def cv(model, inflow, stiff):
        return sum(r.compliance for r in steady(model, inflow, stiff, dynamic).values())

    c0 = cv(segments, base_q, False)
    c_w = sum(s.rcr[2] for s in segments.values() if s.rcr)
    initial, factor, values = segments, 1., []
    for _ in range(1 if literal else 4):
        pressure = steady(segments, q, stiff_first, dynamic)[1].pin/MMHG
        step = 1.67 if literal else target/pressure
        values.append(pressure)
        segments = rescale(segments, step)
        factor *= step
    values.append(steady(segments, q, stiff_first, dynamic)[1].pin/MMHG)
    c1 = cv(segments, q, True)
    scale = (.5*(c0+c_w)-c1)/c_w
    updated = rescale(segments, 1., scale)
    require(all(s.rcr[:1] == initial[i].rcr[:1] for i, s in updated.items()),
            "changed proximal resistance")
    return updated, dict(r_factor=factor, c_factor=scale, cv=c0, cw=c_w, cv_stiff=c1,
                         cw_stiff=c_w*scale, mean_inlet_mmhg=values, dynamic=dynamic,
                         stiff_first=stiff_first, target_mmhg=target, literal_factor=literal)


def settings(segments, original, key, refine=2):
    require(key in VARIANTS, f"unknown variant {key}")
    mode = key.split("_")[0]
    base_q = float(np.trapezoid(original[:, 1], original[:, 0])/T)
    flow = waveform(original, mode, key.endswith("_support")) if mode in RATES else original
    period = float(flow[-1, 0])
    meta = dict(period_s=period, stroke_ml=float(np.trapezoid(flow[:, 1], flow[:, 0])*1e6))
    q = meta["stroke_ml"]*1e-6/period
    if mode != "slow":
        segments, constants = modify(segments, base_q, q, 90. if mode == "fast" else 110.,
                                     dynamic="static" not in key, stiff_first="prior" not in key,
                                     literal=key == "fast_literal")
        meta.update(constants)
    case = Case(refine, "healthy" if mode == "slow" else "ageing")
    # Preserve comparable final time across rates. Use whole cycles.
    steps = {"age": 8000, "slow": 11200, "fast": 5200}[mode]
    cycles = {"age": 24, "slow": 20, "fast": 40}[mode]
    return configuration(segments, case, cycles, steps, period), flow, meta


def setup_variant(folder, key):
    with archive(folder) as file:
        flow = inlet(file)
    return settings(model(folder), flow, key)
