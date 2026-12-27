"""Numerical energy refinement and measurement-like sampling in TBADFlow."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import tbadflow as tb
import tbadflow_data as data
from tbadflow_consistency import loss, project


def read_budget(path, cycles):
    with path.open(encoding="utf-8") as f:
        header = next(csv.reader(f))
        steps = np.loadtxt(f, delimiter=",").T
    if (steps.shape[0] != len(header) or not np.isfinite(steps).all()
            or not np.array_equal(steps[0], np.arange(1, steps.shape[1]+1))
            or not np.array_equal(steps[2], np.diff(steps[1], prepend=0.))
            or steps[1, -1] != cycles or steps[2].min() <= 0.):
        raise ValueError("unexpected energy clocks")
    if np.max(abs(steps[3]-steps[4:].sum(axis=0))) > 1.e-15:
        raise ValueError("inconsistent energy ledger")
    if (steps[[k.endswith("_loss_J") for k in header]] < 0.).any():
        raise ValueError("negative physical loss")
    last = steps[1] > cycles-1
    report = {name[:-2]+"_mJ": float(1.e3*row[last].sum()) for name, row in zip(header[3:], steps[3:])}
    report["sum_absolute_remainder_mJ"] = float(1.e3*abs(steps[-1, last]).sum())
    return report


def virtual_sites(values, distal, inflow):
    """Repeat the measurement diagnostic on a cycle of accepted samples."""
    p, q, area = values[:, 1]
    pressures = np.vstack([p[:, -1], distal[0]])
    sections = np.vstack([area[:, -1], distal[2]])
    results = {}
    for n in (20, 40, tb.SAMPLES):
        stride = tb.SAMPLES//n
        first = np.interp(np.arange(n)*len(inflow)/n, np.arange(len(inflow)), inflow, period=len(inflow))
        u, correction = project(q[:, :, ::stride], first, distal[1, ::stride], "pooled")
        r = loss(pressures, u, sections.mean(axis=1))
        r["max_correction_ml_s"] = float(max(abs(correction)))
        if n == tb.SAMPLES:
            heads = pressures*tb.MMHG+.5*tb.RHO*(u/sections)**2
            r["instantaneous_area_mW"] = float(1.e-3*(heads*u).mean(axis=1) @ np.array([1., 1., -1.]))
        results[n] = r
    return results


def run(exe, pressure, flow, label, cells):
    inflow = flow[label, "T", 20][0]
    cfg = tb.model(label, inflow, pressure[label]["outlet"], cells)
    cfg["solver"]["energy_audit"] = True
    cycles = cfg["solver"]["cycles"]
    raw = json.dumps(cfg, sort_keys=True, allow_nan=False).encode("utf-8")
    with TemporaryDirectory(prefix="tbad-energy-") as folder:
        case = Path(folder)/"case.yaml"
        case.write_bytes(raw)
        proc = subprocess.run([exe, "-i", case], cwd=folder, text=True, capture_output=True, timeout=600)
        if proc.returncode:
            raise RuntimeError(proc.stdout+proc.stderr)
        out = Path(folder)/cfg["outputDir"]
        audit, tears = tb.balance(out, inflow, cfg["dissection"]["nodeTears"], cycles)
        values, distal = tb.interpolate(out/"fields.csv", cells, 0., cycles, include_distal=True)
        budget = read_budget(out/"energy.csv", cycles)
    sites = virtual_sites(values, distal, inflow)
    if abs(budget["node_hydraulic_loss_mJ"]-sum(z["loss_mJ"] for z in tears.values())) > 1.e-8:
        raise ValueError("disagreement with independent node power integration")
    print(label, cells, "loss, residual, distal 20/40/400 mW", budget["node_hydraulic_loss_mJ"],
          budget["remainder_mJ"], [round(v["unshifted_mW"], 4) for v in sites.values()], flush=True)
    return dict(label=label, cells=cells, input_sha256=data.sha256(raw).hexdigest(), audit=audit,
                energy=budget, sampling=sites, openings=tears,
                last_cell_offset_mm=500.*tb.DISTAL/(cells//6))


def experiment(exe, pressure, flow):
    runs = []
    checks = True
    for label in data.LABELS:
        last = None
        for cells in (18, 36, 72):
            r = run(exe, pressure, flow, label, cells)
            e = r["energy"]
            current = abs(e["remainder_mJ"])
            if last is not None:
                checks &= current < .6*last
            last = current
            if cells == 72:
                checks &= current < .01*(e["node_hydraulic_loss_mJ"]+e["friction_loss_mJ"])
            runs.append(r)
    return dict(article=data.DOI, dataset=data.DATA, source_audit=data.audit(pressure, flow),
                source_sha256=dict(paper=data.PAPER_SHA, pressure=data.PRESSURE_SHA),
                scope="Default gamma 9, pressure reconstruction, 20-phase boundary, 6 cycles. "
                      "Last-beat energy ledger and independent diagnostic using the last DAo cell.",
                runs=runs, numerical_checks=checks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("pressure", type=Path)
    parser.add_argument("paper", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = experiment(args.executable.resolve(), data.read_pressure(args.pressure), data.read_flow(args.paper))
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    raise SystemExit(0 if result["numerical_checks"] else 1)
