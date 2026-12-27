"""Observed sites, source clocks and predeclared discrepancy measures."""
import hashlib
import numpy as np

from fossan_figures import PRESSURE
from fossan_fields import mean, trapezoid
from fossan_source import IDS, MMHG, T, require

STATIONS = ("in", "mid", "out")
GRIDS = ("4", "2", "1", "05")
MODES = ("healthy", "coarctation", "ageing")
BASELINES = tuple(f"{mode}_{cell}" for mode in MODES for cell in GRIDS)


def rel_l2(x, ref):
    norm = np.linalg.norm(ref)
    require(np.isfinite(x).all() and norm > 0., "invalid comparison")
    return float(100.*np.linalg.norm(x-ref)/norm)


def wave_error(p, q, a, pr, qr, ar):
    """Equation 2.13a-c plus relative L2, independent of sampling convention."""
    require(min(pr) > 0. and np.ptp(pr) > 0. and max(qr) > 0. and min(ar) > 0.,
            "undefined denominator in pressure or flow metric")
    return dict(p_avg_pct=float(100*np.mean(abs((p-pr)/pr))),
                q_avg_pct=float(100*np.mean(abs(q-qr))/max(qr)),
                p_sys_pct=float(100*abs(p.max()/pr.max()-1.)),
                p_dia_pct=float(100*abs(p.min()/pr.min()-1.)),
                pulse_pct=float(100*abs(np.ptp(p)/np.ptp(pr)-1.)),
                p_l2_pct=rel_l2(p, pr), q_l2_pct=rel_l2(q, qr), a_l2_pct=rel_l2(a, ar),
                p_mae_mmhg=float(np.mean(abs(p-pr))/MMHG), q_mae_ml_s=float(np.mean(abs(q-qr))*1e6))


def archive_rows(key, t, waves, source_t, star):
    """Interpolate EON to the 160 original pressure/flow/area observations."""
    mask = (source_t >= 2*T) & (source_t < 3*T)
    require(mask.sum() == 160, "unexpected archive phase samples")
    phase = source_t[mask]-2*T
    for i in IDS:
        for site in STATIONS:
            ref = [star[i].at(k, site)[mask] for k in "pqa"]
            w = waves[f"v{i}"]
            values = [np.interp(t[-1]-T+phase, t, w.at(k, site)) for k in "pqa"]
            yield dict(run=key, vessel=i, station=site, **wave_error(*values, *ref),
                       ref_q_mean_ml_s=1e6*mean(source_t, star[i].at("q", site), 3*T),
                       q_mean_ml_s=1e6*mean(t, w.at("q", site), t[-1]))


def archive_summary(rows):
    meta = {}
    for station in STATIONS:
        block = [item for item in rows if item["station"] == station]
        require(len(block) == len(IDS), "missing archived comparison")
        for k in ("p_avg", "q_avg", "p_l2", "q_l2", "a_l2"):
            values = [row[k+"_pct"] for row in block]
            meta[station+"_"+k] = dict(median=float(np.median(values)),
                                       p95=float(np.percentile(values, 95)), maximum=max(values),
                                       worst_vessel=block[np.argmax(values)]["vessel"])
    return meta


def axis_rows(traces):
    for z in traces:
        delta = z.value-np.interp(z.time, z.alt_time, z.alt_value)
        data = np.column_stack((z.time, z.value)).astype("<f8").tobytes()
        yield dict(figure=z.figure, panel=z.panel, vessel=z.site, mode=z.mode, layer=z.layer,
                   samples=len(z.time), left=z.box[0], bottom=z.box[1], width=z.box[2], height=z.box[3],
                   lower=z.limits[0], upper=z.limits[1], first_s=z.time[0], last_s=z.time[-1],
                   max_gap_s=max(np.diff(z.time)), low=min(z.value), high=max(z.value),
                   alt_mae=np.mean(abs(delta)), alt_max=max(abs(delta)),
                   sha256=hashlib.sha256(data).hexdigest())


def comparison(t, waves, trace, period):
    pressure = trace.figure in (13, 15, 16)
    site = "mid" if pressure else ("out" if trace.site == 5 else "in")
    y = waves[f"v{trace.site}"].at("p" if pressure else "q", site)
    scale = 1./MMHG if pressure else 1e6
    x = t[-1]-period+trace.time
    require(t[0] <= x[0] < x[-1] <= t[-1], "phase outside native range")
    measured = np.interp(x, t, y)*scale
    ref = trace.value
    d = measured-ref
    # The dash centres have unequal time spacing. Report their simple
    # average AND a time-weighted discrepancy over the observed interval.
    relative = abs(d)/(ref if pressure else ref.max())
    weighted = trapezoid(relative, trace.time)/np.ptp(trace.time)
    return dict(figure=trace.figure, panel=trace.panel, vessel=trace.site, layer=trace.layer,
                state=trace.mode, field="mmHg" if pressure else "mL/s", samples=len(ref),
                mean_pct=100*np.mean(relative), time_pct=100*weighted, l2_pct=rel_l2(measured, ref),
                mae=np.mean(abs(d)), bias=np.mean(d), max_abs=max(abs(d)), ref_min=min(ref),
                ref_max=max(ref), sim_min=min(measured), sim_max=max(measured))


def panels(key, t, waves, mode, traces, period=T, layer="full", selection=None):
    for z in traces:
        if z.layer == layer and z.mode == mode and (selection is None or selection(z)):
            yield dict(run=key, **comparison(t, waves, z, period))


def summary_traces(waves):
    """Same phase grid on every refinement and reduction. No time shift."""
    summary = {}
    for i in PRESSURE:
        if f"v{i}" in waves:
            w = waves[f"v{i}"]
            summary[i, "p"] = w.at("p", "mid")[len(w.p)//2:].copy()
    for i, site in ((5, "out"), (68, "in")):
        if f"v{i}" in waves:
            w = waves[f"v{i}"]
            summary[i, "q"] = w.at("q", site)[len(w.q)//2:].copy()
    return summary


def compare_networks(name, reference, traces, full):
    """Paired error on the uniform native grid, treating full as denominator."""
    for (i, k), y in traces.items():
        ref = full[i, k]
        require(len(y) == len(ref) and len(y) >= 100 and max(ref) > 0., "unpaired waveforms")
        rel = abs(y-ref)/(ref if k == "p" else max(ref))
        factor = 1./MMHG if k == "p" else 1e6
        yield dict(run=name, reference=reference, vessel=i, field="mmHg" if k == "p" else "mL/s",
                   samples=len(y), mean_pct=100*np.mean(rel), l2_pct=rel_l2(y, ref),
                   mean_change=(y.mean()-ref.mean())*factor, peak_change=(max(y)-max(ref))*factor,
                   min_change=(min(y)-min(ref))*factor, max_abs=max(abs(y-ref))*factor)
