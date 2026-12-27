"""Independent tests of the anatomical stations and Eq. (28) in Xiao Fig. 14.

Preserve the native coordinates and the differences between the left and
right abdominal panels. No location or phase is selected by minimising error.
"""
import json

import numpy as np

from xiao_diastole import estimates
from xiao_figures import paint, axes, black_points, red, require
from xiao_network import INLET, PAPER_SHA256
from xiao_stations import GRIDS, POSITIONS, indices, sources, validate
from windkessel_sweep import sha

# Grid path, pressure/flow marks, continuous curved-3D path, other ink.
PANELS = {
    "A": (33, range(8, 17, 2), 54, {"1D": 55, "Eq28": 56}),
    "B": (8, range(8, 17, 2), 29, {"1D": 30, "Eq28": 31}),
    "C": (58, range(8, 19, 2), 81, {"1D": 82, "Eq28": 83}),
    "Q": (97, range(-100, 201, 50), 122, {"1D": 123, "straight_damped": 125, "straight": 126}),
    "P": (127, range(8, 17, 2), 148, {"1D": 149, "straight_damped": 152, "straight": 153}),
}
COLOURS = {"1D": (0., 0., 0.), "Eq28": (0., 0., 0.),
           "straight_damped": (0., 0., 1.), "straight": (0., .49804, 0.)}
LOCATIONS = ("Ao9_in", "Ao9_25", "Ao9_50", "Ao9_75", "Ao9_out",
             "Ao10_in", "Ao10_50", "Ao10_out")


def extract14(pdf):
    graphics = paint(pdf, page=24)
    refs, details = {}, []
    for panel, (grid, marks, solid, dashes) in PANELS.items():
        axis, outer, deviation = axes(graphics, grid, solid+1, list(marks), .02)
        colour, parts = graphics[solid]
        require(colour[0] > .9 and max(colour[1:]) < .2, "curved aorta trace")
        t = (np.arange(955)+.5)*.001
        y, half = red(parts, np.polyval(axis[0], t))
        trace = np.column_stack([t, (y-axis[1, 1])/axis[1, 0]])
        refs[panel, "curved"] = (trace, None)
        for name, path in dashes.items():
            colour, parts = graphics[path]
            require(colour == COLOURS[name], "unexpected Figure 14 ink")
            pts = black_points(parts, .382)
            series = (pts-axis[:, 1])/axis[:, 0]
            # The calibrated tick origins differ by <0.2 ms from some
            # endpoints. Evaluate the model periodically, without clipping.
            require(series[0, 0] >= -.0002 and series[-1, 0] < .9552, "time outside cycle")
            refs[panel, name] = (series, (pts-outer[:, 1])/outer[:, 0])
            details.append(dict(panel=panel, ink=name, points=len(pts),
                                fragments=len(parts), empty_paths=sum(len(p) == 2 for p in parts),
                                x_error_pt=deviation[0], y_error_pt=deviation[1],
                                t0=series[0, 0], tn=series[-1, 0],
                                max_gap_s=np.max(np.diff(series[:, 0])),
                                red_median_half_width=np.median(half)/axis[1, 0]))
    return refs, details


def station_manifest(folder, run_manifest):
    receipt = json.loads((folder/"manifest.json").read_text())
    require(receipt == dict(solver=run_manifest["solver"], sources=sources(), runs=list(GRIDS),
                            inlet=sha(INLET), paper=PAPER_SHA256), "different cell experiment")
    require(set(GRIDS) <= set(run_manifest["runs"]), "missing matched face run")
    return dict(manifest=receipt, files={})


def interior_signals(folder, cfg, times):
    fields, worst = {}, 0.
    for v in cfg["network"]:
        label = v["label"]
        if label not in POSITIONS:
            continue
        ind = np.array(indices(v))
        x = (ind+.5)/v["M"]
        shape = len(times), len(ind)
        data = {}
        for tag in "PQA":
            a = np.loadtxt(folder/"results"/f"{label}_{tag}.dat")
            require(a.shape == (shape[0]*shape[1], 3) and np.isfinite(a).all(),
                    "interior samples")
            require(np.max(abs(a[:, 0].reshape(shape)-times[:, None])) < 1.e-11 and
                    np.max(abs(a[:, 1].reshape(shape)-x*v["L"])) < 1.e-13, "cell coordinates")
            data[tag] = a[:, 2].reshape(shape)
        radius = v["Rp"]+(v["Rd"]-v["Rp"])*x
        beta = 2.*1060.*(13.3/(2000.*radius)**.3)**2
        require(np.min(data["A"]) > 0., "interior area")
        p = 9500.+beta*(np.sqrt(data["A"]/np.pi)/radius-1.)
        worst = max(worst, float(np.max(abs(p-data["P"]))))
        for ratio in POSITIONS[label]:
            # A station falls on one cell centre or between two successive
            # centres. Interpolation uses cell states at the accepted step end.
            require(x[0] <= ratio <= x[-1], "unbracketed cell position")
            weights = np.maximum(1.-v["M"]*abs(x-ratio), 0.)
            require(abs(weights.sum()-1.) < 1.e-12 and abs(weights@x-ratio) < 1.e-12,
                    "interior interpolation")
            for field in ("Q", "P"):
                fields[label+"_"+str(int(100*ratio)), field] = data[field]@weights
    require(worst < 1.e-7, "cell pressure-area law")
    return fields, worst


def measurements(cfg, phases, face, cell):
    dt = cfg["solver"]["dt"]
    times = phases+.5*dt
    values = {}
    for (label, field), array in cell.items():
        values[label, field] = times, array
    for label in ("Ao4", "Ao9", "Ao10", "R_iliac"):
        for end, side in enumerate(("in", "out")):
            for field in "PQ":
                values[label+"_"+side, field] = phases, face[label][field][:, end]
    _, eq, omitted = estimates(cfg, phases, face)
    values["Eq28", "P"] = phases, eq
    values["no_derivative", "P"] = phases, omitted
    return values


def compare14(folder, key, cfg, face_hashes, t, traces, refs):
    record = validate(folder, key)
    log = "results/cycle_diagnostics.csv"
    require(record[log] == face_hashes[log], "cell sampling changed the trajectory")
    dt = cfg["solver"]["dt"]
    solver = cfg["solver"]
    start = (solver["cycles"]-1)*solver["Period"]
    cell, worst = interior_signals(folder, cfg, t+.5*dt+start)
    signals = measurements(cfg, t, traces, cell)
    rows = []
    for (panel, ink), (series, alternative) in refs.items():
        field = "Q" if panel == "Q" else "P"
        if ink == "Eq28":
            locations = ("Eq28", "no_derivative")
        elif panel in ("A", "C"):
            locations = ("Ao4_out",) if panel == "A" else ("R_iliac_out",)
        else:
            locations = LOCATIONS
        for label in locations:
            time, data = signals[label, field]
            data = data*(.001 if field == "P" else 1.e6)

            def errors(ref):
                measured = ref[:, 1]
                diff = np.interp(ref[:, 0], time, data, period=.955)-measured
                return (100.*np.linalg.norm(diff)/np.linalg.norm(measured),
                        np.sqrt(np.mean(diff**2)), np.max(abs(diff)))

            l2, rms, peak = errors(series)
            rows.append(dict(run=key, panel=panel, ink=ink, field=field, station=label,
                             points=len(series), l2_pct=l2, rms=rms, max_absolute=peak,
                             outer_l2_pct=errors(alternative)[0] if alternative is not None else "",
                             cell_wall_max_pa=worst))
    return rows, record
