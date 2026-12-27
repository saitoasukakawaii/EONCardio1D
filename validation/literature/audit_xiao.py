"""Compare the full 20-vessel aorta with Fig. 13 and the lumped Eq. (28).

Requires locally supplied author PDF and raw output from xiao_sweep.py.
Only numerical summaries, discrepancies and SHA256 references are published.
"""
import argparse
import json
from pathlib import Path

import numpy as np

from audit_windkessel import read, near, write_table, numbers, check_export
from windkessel_sweep import sha, source_ids
from xiao_diastole import diagnostic
from xiao_figures import extract, SITES, require
from xiao_network import BRANCHES, INLET, PAPER_SHA256
from xiao_sweep import RUNS, BEATS, setup, TUNING
from xiao_figure14 import extract14, station_manifest, compare14, GRIDS

HERE = Path(__file__).resolve().parent
REPORT = HERE/"xiao-results"
REFINEMENTS = (
    ("combined", "g4", "g2"), ("combined", "g2", "g1"),
    ("combined", "g1", "g05"), ("combined", "g05", "g025"),
    ("space", "g2_t25", "g1_t25"), ("space", "g1_t25", "g05"),
    ("time", "g1", "g1_t25"), ("time", "g1_t25", "g1_t12"),
    ("stride", "g1", "dense"), ("radii", "g1", "diameters"),
    ("startup", "g1", "initial"), ("reconstruction", "g1", "csl"),
    ("integration", "g1", "exponential"),
    *(("tuning", "g1", key) for key in TUNING),
    ("split", "broyden", "split"), ("tighten", "split", "split_tight"),
)


def vectors(x, y):
    x, y = (np.asarray(a, dtype=float) for a in (x, y))
    require(x.ndim == 1 and len(x) and x.shape == y.shape and
            np.isfinite(x).all() and np.isfinite(y).all(), "invalid reference or prediction")
    return x, y


def l2(x, y):
    x, y = vectors(x, y)
    require(np.linalg.norm(y) > 0., "zero reference")
    return float(100.*np.linalg.norm(x-y)/np.linalg.norm(y))


def metrics(x, y, pressure):
    # Eqs. (24)-(27). In the flow case *all* denominators use the peak
    # reference flow, including the signed minimum error during backflow.
    x, y = vectors(x, y)
    require(y.max() > 0. and (not pressure or y.min() > 0.), "invalid reference scale")
    diff = np.abs(x-y)/(y if pressure else y.max())
    return np.array([diff.mean(), diff.max(), (x.max()-y.max())/y.max(),
                     (x.min()-y.min())/(y.min() if pressure else y.max())])*100.


def trace_comparison(key, t, fields, refs, dt):
    metrics_rows, channels = [], {}
    for panel, r in refs.items():
        quantity, letter = panel
        vessel, face = SITES[letter]
        pressure = quantity == "P"
        values = fields[vessel][quantity][:, face]*(.001 if pressure else 1.e6)
        channels[panel] = values

        def sample(trace, offset=0.):
            return np.interp(trace[:, 0], t+offset, values, period=.955)
        black, outer, red = r["black"], r["outer"], r["red"]
        pred = sample(black)
        red_pred = sample(red)
        row = dict(run=key, field=quantity, site=letter, vessel=vessel, face="in" if face == 0 else "out",
                   dash_points=len(black), black_l2_pct=l2(pred, black[:, 1]),
                   outer_ticks_l2_pct=l2(sample(outer), outer[:, 1]),
                   end_time_l2_pct=l2(sample(black, .5*dt), black[:, 1]),
                   black_rms=float(np.sqrt(np.mean((pred-black[:, 1])**2))),
                   red_points=len(red), red_l2_pct=l2(red_pred, red[:, 1]))
        m = metrics(red_pred, red[:, 1], pressure)
        for i, name in enumerate(("avg", "max", "sys", "dias")):
            row[name+"_pct"] = float(m[i])
            row["printed_"+name+"_pct"] = r["printed"][i]
            row[name+"_diff_pp"] = float(m[i]-r["printed"][i])
        metrics_rows.append(row)
    return metrics_rows, (t, channels)


def face_traces(folder, config):
    solver = config["solver"]
    period = solver["Period"]
    cycles = solver["cycles"]
    steps = round(period/solver["dt"])
    stride = solver["OUTPUTNSTEP"]
    dt = period/steps
    first = steps*(cycles-1)
    ids = np.arange(stride-first % stride, steps+1, stride)
    if not len(ids) or ids[-1] != steps:
        ids = np.r_[ids, steps]
    times = (ids+first)*dt
    traces = {}
    worst = 0.
    for v in config["network"]:
        label = v["label"]
        fields = {}
        for field in ("Q", "P", "A"):
            data = np.loadtxt(folder/"results"/(label+"_"+field+"face.dat"))
            require(data.shape == (2*len(ids), 3) and np.isfinite(data).all(),
                    "invalid or incomplete face data")
            require(np.max(abs(data[:, 0]-np.repeat(times, 2))) < 1.e-11 and
                    np.array_equal(data[:, 1].reshape(-1, 2), np.tile([0., v["L"]], (len(ids), 1))),
                    "unexpected face coordinates")
            fields[field] = data[:, 2].reshape(-1, 2).copy()
        # Independently evaluate Eqs. (7) and (8) at both reference radii.
        r = np.array([v["Rp"], v["Rd"]])
        beta = 2.*1060.*(13.3/(2000.*r)**.3)**2
        pressure = 9500.+beta*(np.sqrt(fields["A"]/np.pi)/r-1.)
        mismatch = np.max(np.abs(pressure-fields["P"]))
        require(np.min(fields["A"]) > 0. and mismatch < 1.e-7, "elastic law mismatch")
        worst = max(worst, float(mismatch))
        traces[label] = fields
    # File timestamps denote the step end. The finite-volume flux represents
    # this interval. The inlet uses its exact piecewise-linear step average.
    return (ids-.5)*dt, traces, worst


def balance(folder, config, fields):
    vessels = config["network"]
    rows = read(folder/"results/cycle_diagnostics.csv")
    require(len(rows) == BEATS*20, "incomplete diagnostics")
    parsed = [numbers({k: v for k, v in r.items() if v}) for r in rows]
    previous, step_count = None, 0
    max_volume = max_junction = max_step_mean = max_network = 0.
    for j in range(BEATS):
        cycle = parsed[j*20:j*20+20]
        require({v["steps"] for v in cycle} == {round(.955/config["solver"]["dt"])},
                "vessel time grid")
        step_count += int(cycle[0]["steps"])
        total_change = 0.
        for i, v in enumerate(cycle):
            w = vessels[i]
            require(v["cycle"] == j+1 and v["vessel"] == i, "cycle order")
            near(v["T"], .955, "period")
            change = v["V_end"]-v["V_start"]
            total_change += change
            balance_v = change-(v["Qmean_in"]-v["Qmean_out"])*v["T"]
            near(balance_v, v["volume_residual"], "balance residual", absolute=1.e-18)
            max_volume = max(max_volume, abs(balance_v))
            if previous:
                near(v["V_start"], previous[i]["V_end"], "inventory continuity")
            children = [k for k, other in enumerate(vessels) if other["sn"] == w["tn"]]
            if children:
                gap = v["Qmean_out"]-sum(cycle[k]["Qmean_in"] for k in children)
                max_junction = max(max_junction, abs(gap))
                require("Pc_start" not in v, "unexpected internal WK3")
            else:
                if previous:
                    near(v["Pc_start"], previous[i]["Pc_end"], "load continuity")
                else:
                    near(v["Pc_start"], w["Pinit"], "cold initial pressure", absolute=1.e-8)
                mean = (w["R1"]+w["R2"])*v["Qmean_out"]
                mean -= w["R2"]*w["Cc"]*(v["Pc_end"]-v["Pc_start"])/v["T"]
                max_step_mean = max(max_step_mean, abs(mean-v["Pmean_out"]))
        net_in = cycle[0]["Qmean_in"]-sum(v["Qmean_out"] for v in cycle[10:])
        max_network = max(max_network, abs(total_change-net_in*.955))
        previous = cycle
    require(max_volume < 1.e-15 and max_network < 1.e-13 and max_junction < 1.e-13,
            "mass balance or branch flow closure")
    require(max_step_mean < 1.e-6, "mean load pressure from independent volume balance")
    max_skipped, max_q_error = 0., 0.
    for i, v in enumerate(previous):
        trace = fields[vessels[i]["label"]]
        for h, side in enumerate(("in", "out")):
            p = trace["P"][:, h]
            skipped = [p.min()-v["Pmin_"+side], v["Pmax_"+side]-p.max()]
            require(min(skipped) >= -1.e-7, "output pressure outside cycle extrema")
            max_skipped = max(max_skipped, float(max(skipped)))
            max_q_error = max(max_q_error, float(abs(trace["Q"][:, h].mean()-v["Qmean_"+side])))
    if config["solver"]["OUTPUTNSTEP"] == 1:
        require(max_skipped < 1.e-7 and max_q_error < 1.e-15, "dense samples disagree with diagnostics")
    if (folder/"tune").exists():
        validation = read(folder/"tune/tuneWK_validation.log")
        require(1 < len(validation) <= BEATS, "unexpected tuning length")
        for j, row in enumerate(validation):
            v = parsed[20*j+9]
            near(v["Pmin_out"], float(row["Pd"]), "cold diastolic")
            near(v["Pmax_out"], float(row["Ps"]), "cold systolic")
    last = previous[9]
    return previous, dict(steps=step_count, cells=sum(v["M"] for v in vessels),
                          aorta_pd_pa=last["Pmin_out"], aorta_ps_pa=last["Pmax_out"],
                          inlet_mean_ml_s=previous[0]["Qmean_in"]*1.e6,
                          load_change_pa=max(abs(v["Pc_end"]-v["Pc_start"]) for v in previous[10:]),
                          mean_wk3_diff_pa=max_step_mean, stored_volume_residual_m3=max_volume,
                          network_volume_residual_m3=max_network, junction_flow_residual_m3_s=max_junction,
                          sampling_loss_pa=max_skipped)


def split(key, cycle):
    rows = []
    for i, b in enumerate(BRANCHES, 10):
        fraction = 100.*cycle[i]["Qmean_out"]/cycle[0]["Qmean_in"]
        rows.append(dict(run=key, vessel=b[0], published_pct=b[-1], computed_pct=fraction,
                         difference_pp=fraction-b[-1]))
    return rows


def comparisons(samples):
    rows = []
    axis = (np.arange(1910)+.5)*.0005
    for category, left, right in REFINEMENTS:
        if not {left, right} <= set(samples):
            continue
        lt, a = samples[left]
        rt, b = samples[right]
        for name in a:
            first = np.interp(axis, lt, a[name], period=.955)
            second = np.interp(axis, rt, b[name], period=.955)
            rows.append(dict(comparison=category, first=left, second=right, field=name[0], site=name[1],
                             l2_pct=l2(first, second), max_absolute=float(max(abs(first-second)))))
    return rows


def check_case(folder, key):
    import yaml
    cfg = yaml.safe_load((folder/"case.yaml").read_text())
    expected = setup(key)
    names = {"case.yaml", INLET.name, "results/cycle_diagnostics.csv"}
    for v in expected["network"]:
        names.update(f"results/{v['label']}_{q}face.dat" for q in "PQA")
    if "tuneWindKessel" in expected:
        names.update("tune/"+name for name in ("case.yaml", "tuneWK_validation.log", "tuneWK.log",
                                               "tuneWK_loads.csv", "xiao20_new.yaml", INLET.name))
        expected["write_results"] = []
        require(yaml.safe_load((folder/"tune/case.yaml").read_text()) == expected, "tuner input")
        calibrated = yaml.safe_load((folder/"tune/xiao20_new.yaml").read_text())
        check_export(expected, calibrated)
        expected = calibrated
        require("tuneWindKessel" not in expected and
                sha(folder/"tune"/INLET.name) == sha(INLET), "cold start")
        expected["write_results"] = ["Pface", "Qface", "Aface"]
        expected["solver"].update(cycles=BEATS, outputCycles=BEATS-1)
    require(cfg == expected, "independent configuration mismatch")
    hashes = json.loads((folder/"files.json").read_text())
    require(set(hashes) == names, "unexpected case inventory")
    require(all(sha(folder/file) == hashes[file] for file in names), "case file changed")
    require(hashes[INLET.name] == sha(INLET), "inlet mismatch")
    return cfg, hashes


def axis_rows(refs):
    rows = []
    for panel, r in refs.items():
        sx, bx = r["axes"][0]
        sy, by = r["axes"][1]
        rows.append(dict(panel=panel, fragments=r["fragments"], points=len(r["black"]),
                         x_pt_per_s=sx, x0_pt=bx, y_pt_per_unit=sy, y0_pt=by,
                         x_fit_max_pt=r["residual"][0], y_fit_max_pt=r["residual"][1],
                         t_first_s=r["black"][0, 0], t_last_s=r["black"][-1, 0],
                         t_max_gap_s=np.max(np.diff(r["black"][:, 0])),
                         red_median_half_width=np.median(r["half"])))
    return rows


def report(directory, pdf, destination, stations=None):
    manifest = json.loads((directory/"manifest.json").read_text())
    sources = source_ids()
    sources["validation/literature/xiao_sweep.py"] = sha(HERE/"xiao_sweep.py")
    require(manifest["sources"] == sources and manifest["paper"] == PAPER_SHA256 and
            sha(INLET) == manifest["inlet"], "source or inlet changed since study")
    refs = extract(pdf)
    files, samples = {}, {}
    tables = {"axes": axis_rows(refs), "runs": [], "waves": [], "diastole": [], "splits": []}
    require(len(set(manifest["runs"])) == len(manifest["runs"]) and
            set(manifest["runs"]) <= set(RUNS), "experiment key")
    extra = {}
    if stations:
        station_info = station_manifest(stations, manifest)
        extra["interior"] = station_info
        refs14, tables["axes14"] = extract14(pdf)
        tables["figure14"] = []
    for key in manifest["runs"]:
        folder = directory/key
        cfg, files[key] = check_case(folder, key)
        t, fields, pressure_error = face_traces(folder, cfg)
        cycle, stats = balance(folder, cfg, fields)
        if stations and key in GRIDS:
            err, receipt = compare14(stations/key, key, cfg, files[key], t, fields, refs14)
            station_info["files"][key] = receipt
            tables["figure14"].extend(err)
        constants, phases = diagnostic(cfg, t, fields)
        dx, dt = RUNS[key]
        tables["runs"].append(dict(run=key, dx_mm=dx, dt_us=dt, samples=len(t),
                                   wall_max_pa=pressure_error, **stats, **constants))
        tables["splits"].extend(split(key, cycle))
        tables["diastole"].extend(dict(run=key, **r) for r in phases)
        rows, samples[key] = trace_comparison(key, t, fields, refs, dt*1.e-6)
        tables["waves"].extend(rows)
        print(key, stats["cells"], stats["steps"], round(stats["aorta_pd_pa"], 3),
              round(stats["aorta_ps_pa"], 3), flush=True)
    tables["changes"] = comparisons(samples)
    destination.mkdir(parents=True, exist_ok=True)
    outputs = {}
    for name, rows in tables.items():
        if not rows:
            continue
        path = destination/(name+".csv")
        write_table(path, rows)
        outputs[path.name] = sha(path)
    audits = {name: sha(HERE/name) for name in ("audit_xiao.py", "xiao_diastole.py",
                                               "xiao_figures.py", "xiao_figure14.py",
                                               "audit_windkessel.py")}
    total = dict(manifest=manifest, audits=audits, raw=files, outputs=outputs,
                 cycles=len(files)*BEATS, steps=sum(v["steps"] for v in tables["runs"]), **extra)
    (destination/"summary.json").write_text(json.dumps(total, indent=2, sort_keys=True)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("paper", type=Path)
    parser.add_argument("--output", type=Path, default=REPORT)
    parser.add_argument("--stations", type=Path, help="matched cell-centre runs from xiao_stations.py")
    opt = parser.parse_args()
    report(opt.directory, opt.paper, opt.output, opt.stations)
