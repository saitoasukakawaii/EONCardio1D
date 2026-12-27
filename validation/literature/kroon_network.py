#!/usr/bin/env python3
"""Reproducible SI Kroon 60-vessel discretization and figure comparison."""
import argparse
import csv
from decimal import Decimal, ROUND_HALF_UP
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np


def elements(length, dx):
    # Decimal ties away from zero as in MATLAB round for positive lengths.
    return max(1, int((Decimal(str(length)).quantize(Decimal(".000001")) /
                       Decimal(str(dx))).to_integral_value(rounding=ROUND_HALF_UP)))


def inputs(source, dx_mm, dt_ms, mass="pressure", initial=13300., trace="inlet",
           tolerance=.001, interior=True):
    network = json.loads((source / "network.json").read_text())
    for v in network:
        v["M"] = elements(v["L"], dx_mm/1000)
    data = np.loadtxt(source / (trace+".csv"), delimiter=",", skiprows=1)
    steps = round(1000/dt_ms)
    if dt_ms*steps != 1000:
        raise ValueError("time step must divide the one second period")
    return dict(project_name="kroon60", outputDir="results",
                blood=dict(rho=1050., mu=.0045, sigma=.5),
                solver=dict(scheme="kroon", Period=1., steps_per_cycle=steps,
                            mass="area" if mass == "implicit" else mass,
                            momentum="implicit" if mass == "implicit" else "lagged",
                            cycle_tolerance=tolerance, max_cycles=50, write_interior=interior),
                kroon=dict(inlet_node=0, inflow=data.tolist(), initial_pressure=initial,
                           venous_pressure=0., p0=13300., p1=2700., p2=4000., beta1=.4, beta2=5.),
                network=network)


def execute(binary, case, config):
    case.mkdir(parents=True, exist_ok=True)
    data = json.dumps(config, indent=2, allow_nan=False)+"\n"
    (case / "case.json").write_text(data)
    proc = subprocess.run([str(binary.resolve()), "-i", "case.json"], cwd=case,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    (case / "run.log").write_text(proc.stdout)
    if proc.returncode:
        raise RuntimeError(f"{case} failed\n{proc.stdout}")
    with (case/config["outputDir"]/"cycles.csv").open() as f:
        return list(csv.DictReader(f))


GRID = [(dx, dt) for dt in (1, 2, 4, 8) for dx in (2.5, 10, 40)]
SERIES = [("inlet", "pressure"), ("inlet_mulder", "pressure"),
          ("inlet", "area"), ("inlet_mulder", "area"),
          ("inlet", "implicit"), ("inlet_mulder", "implicit")]


def cases(source):
    for trace, mass in SERIES:
        for i, (dx, dt) in enumerate(GRID, 1):
            name = f"{trace}-{mass}-{i:02}"
            config = inputs(source, dx, dt, mass, trace=trace)
            yield name, config, i
    for name, kw in {
        "start10": dict(initial=10000.),
        "mulder10": dict(initial=10000., trace="inlet_mulder"),
        "strict": dict(tolerance=1e-7),
        "mulder_strict": dict(tolerance=1e-7, trace="inlet_mulder"),
        "zero_axis": dict(trace="inlet_zero"),
        "aorta": dict(trace="inlet_aorta"),
    }.items():
        config = inputs(source, *GRID[0], **kw)
        yield name, config, None
    for dx in (5, 20):
        for trace in ("inlet", "inlet_mulder"):
            prefix = "mulder" if trace == "inlet_mulder" else "fig1"
            yield f"{prefix}_{dx}mm", inputs(source, dx, 1, trace=trace), None


def station_slices(network):
    start = 0
    for v in network:
        end = start+v["M"]+1
        yield v["label"], slice(start, end)
        start = end


def load_case(case):
    config = json.loads((case/"case.json").read_text())
    results = case/"results"
    with (results/"cycles.csv").open() as f:
        history = list(csv.DictReader(f))
    with (results/"stations.csv").open() as f:
        layout = list(csv.DictReader(f))
    network = config["network"]
    steps = config["solver"]["steps_per_cycle"]
    n = sum(v["M"]+1 for v in network)
    if len(layout) != n or any(int(row["station"]) != i for i, row in enumerate(layout)):
        raise ValueError(f"{case} invalid station count or order")
    wave = np.loadtxt(results/"waveforms.csv", delimiter=",", skiprows=1,
                      usecols=(0, 1, 3, 4, 5, 6)).reshape(steps+1, n, 6)
    phase = np.arange(steps+1)/steps
    if (not np.isfinite(wave).all() or np.any(wave[:, :, 5] <= 0)
            or np.max(np.abs(wave[:, :, 0]-phase[:, None])) > 1e-14
            or not np.array_equal(wave[:, :, 1], np.broadcast_to(np.arange(n), (steps+1, n)))):
        raise ValueError(f"{case} invalid station data")
    p, q, area = wave[:, :, 3], wave[:, :, 4], wave[:, :, 5]
    caps = np.loadtxt(results/"capacitors.csv", delimiter=",", skiprows=1,
                      usecols=(2,)).reshape(steps+1, -1)
    if caps.shape[1] != 24 or not np.isfinite(caps).all():
        raise ValueError(f"{case} invalid capacitor data")
    # Independent assembly on exported rows. The initial phase has the last
    # sample of the preceding cycle. BDF2 cannot be recomputed at steps 0 or 1.
    pressures, flows = {}, {}
    cap = 0
    volume = np.zeros(steps+1)
    distal = np.zeros(steps+1)
    for v, (_, sl) in zip(network, station_slices(network), strict=True):
        dx = v["L"]/v["M"]
        if any(row["label"] != v["label"] or abs(float(row["x_m"])-j*dx) > 2e-15
               for j, row in enumerate(layout[sl])):
            raise ValueError(f"{case} incorrect station layout")
        if np.max(abs(wave[:, sl, 2]-np.arange(v["M"]+1)*dx)) > 2e-15:
            raise ValueError(f"{case} station coordinate mismatch")
        volume += .5*dx*np.sum(area[:, sl.start:sl.stop-1]+area[:, sl.start+1:sl.stop], axis=1)
        for node, j, sign in ((v["sn"], sl.start, 1), (v["tn"], sl.stop-1, -1)):
            if not np.array_equal(pressures.setdefault(node, p[:, j]), p[:, j]):
                raise ValueError(f"{case} inconsistent shared pressure")
            flows[node] = flows.get(node, 0.) + sign*q[:, j]
        if "wk3" in v:
            z, r, c = (v["wk3"][k] for k in ("Z", "R", "C"))
            pc = caps[:, cap]
            flows[v["tn"]] += (p[:, sl.stop-1]-pc)/z
            volume += c*pc
            distal += pc/r
            cap += 1
    tin, qin = np.array(config["kroon"]["inflow"]).T
    inlet = np.interp(phase, tin, qin)
    flows[0] -= inlet
    residual = max(np.max(abs(qnode)) for qnode in flows.values())
    if residual > 1e-15:
        raise ValueError(f"{case} unbalanced junction {residual}")
    rate = .5*steps*(3*volume[2:]-4*volume[1:-1]+volume[:-2])+distal[2:]-inlet[2:]
    last = history[-1]
    if (last["p_stop"] != last["p_rel_l2"] or last["q_stop"] != last["q_rel_l2"]
            or not max(float(last["p_stop"]), float(last["q_stop"])) < config["solver"]["cycle_tolerance"]):
        raise ValueError(f"{case} convergence criterion mismatch")
    if (not np.isfinite(rate).all() or
            np.max(abs(rate)) > float(last["inventory_max_m3_s"])+1e-13):
        raise ValueError(f"{case} inconsistent inventory rate")
    metrics = dict(case=case.name, elements=n-len(network), steps=steps, cycles=len(history),
                   inventory_check_max_m3_s=float(np.max(abs(rate))),
                   junction_check_max_m3_s=float(residual), **{k: float(v) for k, v in last.items()
                                                               if k != "cycle"})
    return network, wave[:, :, 3:5].copy(), metrics


def grid_compare(mesh, current, finest):
    """Eq. 18 at every coarse node and sample incl. both cycle endpoints."""
    refmesh, reference = finest
    stride = (len(reference)-1)//(len(current)-1)
    if (len(current)-1)*stride != len(reference)-1:
        raise ValueError("expected nested time grids")
    rows = []
    for (label, s), (other, r) in zip(station_slices(mesh), station_slices(refmesh), strict=True):
        if label != other:
            raise ValueError("network order mismatch")
        ref = reference[::stride, r]
        n = s.stop-s.start
        x = np.arange(n)*(r.stop-r.start-1)/(n-1)
        j = np.minimum(x.astype(int), ref.shape[1]-2)
        weight = (x-j)[None, :, None]
        projected = (1-weight)*ref[:, j]+weight*ref[:, j+1]
        energy = np.sum(projected**2, axis=0)
        if np.any(energy == 0.):
            raise ValueError(f"zero reference norm on {label}")
        errors = np.sqrt(np.sum((current[:, s]-projected)**2, axis=0)/energy)
        for i, (ep, eq) in enumerate(errors):
            rows.append((label, i/(n-1), float(ep), float(eq)))
    result = {}
    for index, field in ((2, "p"), (3, "q")):
        label, fraction, ep, eq = max(rows, key=lambda row: row[index])
        result[field+"_rel_l2"] = (ep if field == "p" else eq)
        result[field+"_vessel"] = label
        result[field+"_fraction"] = fraction
        result[field+"_ends"] = max(row[index] for row in rows if row[1] in (0., 1.))
    return result


def integrated_square(t, y):
    a, b = y[:-1], y[1:]
    return np.sum(np.diff(t)*(a*a+a*b+b*b))/3


def trace_error(samples, reference):
    """No shift, scaling or wrapping. Integrate linear interpolants on the
    common time support exactly, including the irregular PDF vertices.
    """
    s = np.linspace(0., 1., len(samples))
    x, y = reference.T
    if x[0] < 0. or x[-1] > 1. or np.any(np.diff(x) <= 0.):
        raise ValueError("invalid reference phase")
    t = np.union1d(s[(s >= x[0]) & (s <= x[-1])], x)
    measured = np.interp(t, x, y)
    predicted = np.interp(t, s, samples)
    energy = integrated_square(t, predicted-measured)
    duration = x[-1]-x[0]
    def mean(values):
        return np.dot(np.diff(t), (values[1:]+values[:-1])/2)/duration
    return dict(rel_l2=np.sqrt(energy/integrated_square(t, measured)), rms=np.sqrt(energy/duration),
                mean=mean(predicted), reference_mean=mean(measured), peak=predicted.max(),
                reference_peak=measured.max(), peak_phase=t[predicted.argmax()],
                reference_peak_phase=t[measured.argmax()])


def compare_figure(source, name, mesh, wave, coarse=False):
    index = dict(station_slices(mesh))
    suffix = "12" if coarse else ""
    rows = []
    for field, trace, label, fraction in [(0, "ulnar", "v31", 1.), (1, "acom", "v60", 0.)]:
        reference = np.loadtxt(source/(trace+suffix+".csv"), delimiter=",", skiprows=1)
        sl = index[label]
        series = wave[:, sl.start if fraction == 0 else sl.stop-1, field]
        rows.append(dict(case=name, reference=trace+suffix, vessel=label, fraction=fraction,
                         **trace_error(series, reference)))
    return rows


def write_rows(path, data):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(data[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def analyze(source, out):
    runs, grids, figures, sensitivity = [], [], [], []
    bars = np.loadtxt(source/"bars.csv", delimiter=",", skiprows=1)
    for name, config, i in cases(source):
        case = out/name
        if config != json.loads((case/"case.json").read_text()):
            raise ValueError(f"{case} stale input")
        mesh, wave, metrics = load_case(case)
        runs.append(metrics)
        if i == 1:
            finest = mesh, wave
            if name == "inlet-pressure-01":
                primary = finest
            if name == "inlet_mulder-pressure-01":
                mulder = finest
        if i is not None and i > 1:
            number, p, q = bars[i-2]
            if number != i:
                raise ValueError("unexpected simulation order")
            grids.append(dict(case=name, simulation=i, paper_p=p, paper_q=q,
                              **grid_compare(mesh, wave, finest)))
        if i is None:
            reference = mulder if name.startswith("mulder") else primary
            sensitivity.append(dict(case=name, **grid_compare(mesh, wave, reference)))
        if i in (1, 12, None):
            figures.extend(compare_figure(source, name, mesh, wave, i == 12))
        print(name, "checked", flush=True)
    for filename, rows in [("runs", runs), ("grid", grids), ("fig6b", figures),
                           ("sensitivity", sensitivity)]:
        write_rows(out/(filename+".csv"), rows)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("source", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--analyze-only", action="store_true")
    args = parser.parse_args()
    source, out = args.source, args.out
    metadata = json.loads((source/"source.json").read_text())
    for filename, expected in metadata["output_sha256"].items():
        if digest(source/filename) != expected:
            raise ValueError(f"input digest mismatch for {filename}")
    if not args.analyze_only:
        binary_hash = digest(args.binary)
        for name, config, _ in cases(source):
            cycles = execute(args.binary, out/name, config)
            print(name, len(cycles), "cycles", flush=True)
        if digest(args.binary) != binary_hash:
            raise ValueError("binary changed during sweep")
        (out/"provenance.json").write_text(json.dumps(dict(
            binary_sha256=binary_hash, source=metadata), indent=2)+"\n")
    analyze(source, out)


if __name__ == "__main__":
    main()
