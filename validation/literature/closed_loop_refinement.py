#!/usr/bin/env python3
"""Paired refinements and same-grid interface comparisons for synthetic closed loops.

The pinned example supplies cardiac parameters. None of these five networks
reproduces an anatomical circulation. Run directories are immutable inputs to
the offline comparison, which regenerates all of the configuration files.
"""
import argparse
import csv
from dataclasses import dataclass
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

from audit_configured_loop import audit, digest, read
from prepare_coupled_cases import CASES, generate


SOURCE_SHA256 = "1464ae14070ea5476a5558adfe984b4bdbb6a652c85d6c2d120c7c5edfef6c1d"
TEMPORAL = ((20, 200), (20, 100), (20, 50))
SPATIAL = ((10, 100), (20, 100), (40, 100))
GRIDS = (*TEMPORAL, SPATIAL[0], SPATIAL[-1])
FINE = ((20, 50), (40, 50), (80, 50))
PHASES = 40
PA_PER_MMHG = 133.322387415
CELL_FIELDS = ("a1_", "p1_", "q1_", "history1_")


def label(grid):
    return f"m{grid[0]}-h{grid[1]}"


def groups():
    for grid in GRIDS:
        yield "secant", grid, CASES
    yield "newton", TEMPORAL[0], CASES
    for grid in SPATIAL:
        yield "veins", grid, CASES[1:]
    for grid in FINE:
        if grid not in GRIDS:
            yield "secant", grid, ("systemic-pulmonary",)
        yield "veins", grid, ("systemic-pulmonary",)
        yield "traced", grid, ("systemic-pulmonary",)


def prepare(source, output, grid, folder):
    cells, us = grid
    generate(source, output, cells=cells, macro_step=us/1_000_000,
             rk4_step=us/5_000_000, interface_solver="newton" if folder=="newton" else "broyden",
             vein_reconstruction="characteristic_csl" if folder in ("veins","traced") else "mc",
             artery_reconstruction="characteristic_csl" if folder=="traced" else "mc")


def run(source, root, driver):
    root.mkdir(parents=True, exist_ok=False)
    for folder, grid, cases in groups():
        configs = root/"inputs"/folder/label(grid)
        prepare(source, configs, grid, folder)
        output = root/folder/label(grid)
        output.mkdir(parents=True)
        for case in cases:
            print(f"Running {folder} {label(grid)} {case}", file=sys.stderr, flush=True)
            with (output/(case+".log")).open("x") as log:
                subprocess.run([driver, configs/case/"case.yaml", output/case],
                               check=True, stdout=log, stderr=subprocess.STDOUT)


@dataclass
class Fields:
    cells: int
    names: list
    floors: np.ndarray
    phases: np.ndarray

    @classmethod
    def load(cls, root, cells):
        phase = read(root/"phases.csv")
        names = list(phase.dtype.names[3:])
        with (root/"scales.csv").open(newline="") as stream:
            f = {r["channel"]: float(r["floor"]) for r in csv.DictReader(stream)}
        values = np.column_stack([phase[k] for k in names])
        return cls(cells, names, np.array([f[k] for k in names]),
                   values.reshape(-1, PHASES, len(names)))

    def restricted(self, coarse, data):
        """Equal-length fine cells per fixed vessel, never cross a junction."""
        if self.cells < coarse.cells or self.cells % coarse.cells:
            raise ValueError("meshes are not nested")
        count = self.cells // coarse.cells
        index = {k:i for i,k in enumerate(self.names)}
        restricted = np.empty((*data.shape[:-1], len(coarse.names)))
        used = set()
        for j, name in enumerate(coarse.names):
            labels = [name]
            if name.startswith(CELL_FIELDS):
                field, cell = name.rsplit("_", 1)
                first = int(cell)*count
                labels = [f"{field}_{i}" for i in range(first, first+count)]
            if any(k not in index or k in used for k in labels):
                raise ValueError("inconsistent phase layouts")
            used.update(labels)
            cols = [index[k] for k in labels]
            if np.any(self.floors[cols] != coarse.floors[j]):
                raise ValueError("different channel floors")
            # For p1 this is an average of sampled pressures, not p(mean A).
            restricted[..., j] = np.mean(data[..., cols], axis=-1)
        if used != set(self.names):
            raise ValueError("unmatched fine channels")
        return restricted


def compare(coarse, fine, all_cycles=False):
    """Compare the same cycle and phase. No alignment fit or peak search."""
    cycles = min(len(coarse.phases), len(fine.phases))
    if all_cycles and len(coarse.phases) != len(fine.phases):
        raise ValueError("solver stopping cycles disagree")
    start = 0 if all_cycles else cycles-1
    a = coarse.phases[start:cycles]
    b = fine.restricted(coarse, fine.phases[start:cycles])
    peak = np.maximum(coarse.floors, np.max(np.maximum(abs(a), abs(b)), axis=1))
    diff = abs(a-b)
    scaled = diff / peak[:, None, :]
    rms = np.sqrt(np.mean(diff**2, axis=1)) / peak
    i, t, k = map(int, np.unravel_index(np.argmax(scaled), scaled.shape))
    by_field = {}
    for j, name in enumerate(coarse.names):
        field = name.split("_", 1)[0]
        by_field[field] = max(by_field.get(field, 0.), float(np.max(scaled[..., j])))
    return {"first_beat": start+1, "last_beat": cycles,
            "max_scaled": float(scaled[i,t,k]), "max_scaled_rms": float(np.max(rms)),
            "worst": {"channel": coarse.names[k], "beat": start+i+1,
                      "phase_index": t+1, "absolute": float(diff[i,t,k])},
            "max_by_field": by_field}


def observables(fields, ledger):
    a = fields.phases[-1]
    p = a[:,fields.names.index("p0_SA")] / PA_PER_MMHG
    v = a[:,fields.names.index("v0_LV")] * 1.e6
    return {"aortic_net_ml": ledger["last_cycle_net_into_1d_m3"]["1"] * 1.e6,
            "sa_sampled_low_mmhg": float(np.min(p)), "sa_sampled_high_mmhg": float(np.max(p)),
            "lv_sampled_range_ml": float(np.ptp(v))}


def verified(root, expected, grid):
    for name in ("case.yaml", "one-d.yaml", "zero-d.yaml"):
        if (root/name).read_bytes() != (expected/name).read_bytes():
            raise ValueError(f"configuration mismatch at {root/name}")
    result = audit(root, False)
    if not result["pass"]:
        raise ValueError(f"physical or periodic checks failed at {root}: {result['metrics']}")
    ledger = result["grid"]
    stats = ledger["accepted_attempt_counters"]
    steps = result["accepted_steps"]
    h = grid[1]/1.e6
    # This study deliberately isolates mesh and time. A retry or CFL-limited
    # macro window would turn it into a different experiment.
    expected_steps = result["cycles"] * (800_000 // grid[1])
    if (not stats or result["rejected_attempts"] or steps != expected_steps or
            ledger["0d_substeps"] != 5*steps or ledger["1d_substeps"] != steps or
            max(abs(ledger[k]-h) for k in ("min_dt_s","max_dt_s")) > 1.e-12):
        raise ValueError(f"changed time grid or missing counters at {root}: {ledger}")
    fields = Fields.load(root, grid[0])
    return fields, {"cycles": result["cycles"], "steps": steps,
                    "channels": len(fields.names),
                    "last_periodic": result["adjacent_cycle_errors"][-1],
                    "counts": stats, "metrics": result["metrics"],
                    "last_cycle": observables(fields, ledger),
                    "sha256": result["sha256"]}


def analyze(source, root):
    if digest(source) != SOURCE_SHA256:
        raise ValueError("unexpected upstream examples/mynard.yaml")
    report = {
        "scope": "Synthetic closed loops, 75 bpm, 40 samples per beat. Local verification only.",
        "upstream_sha256": SOURCE_SHA256,
        "methods": {"newton": "Newton with MC", "broyden": "Broyden with MC",
                    "veins": "Broyden with characteristic_csl in veins and MC in arteries",
                    "traced": "Broyden with characteristic_csl in all vessels"},
        "grid": "m is cells per vessel, h is macro dt in microseconds. 1 FV and 5 RK4 steps/window.",
        "scale": "per-beat peak absolute value over both runs or channel floor, whichever is larger",
        "cases": {}, "sensitivity": {},
    }
    with tempfile.TemporaryDirectory() as tmp:
        for folder, grid, cases in groups():
            prepare(source, Path(tmp)/folder/label(grid), grid, folder)
        for case in CASES:
            fields, runs = {}, {}
            for folder, grid, cases in groups():
                if case not in cases:
                    continue
                solver = "broyden" if folder=="secant" else folder
                sub = Path(folder)/label(grid)/case
                print(f"Checking {sub}", file=sys.stderr, flush=True)
                fields[(solver, grid)], runs[f"{solver}-{label(grid)}"] = verified(
                    root/sub, Path(tmp)/sub, grid)
            data = {"runs": runs}
            for name, grids in (("temporal", TEMPORAL), ("spatial", SPATIAL)):
                data[name] = {label(a)+"_to_"+label(b): compare(fields["broyden", a], fields["broyden", b])
                              for a,b in zip(grids, grids[1:])}
            if case in CASES[1:]:
                data["spatial_veins"] = {
                    label(a)+"_to_"+label(b): compare(fields["veins", a], fields["veins", b])
                    for a,b in zip(SPATIAL, SPATIAL[1:])}
            if case=="systemic-pulmonary":
                for method in ("broyden", "veins", "traced"):
                    data["fine_"+method] = {
                        label(a)+"_to_"+label(b): compare(fields[method, a], fields[method, b])
                        for a,b in zip(FINE, FINE[1:])}
            base = TEMPORAL[0]
            paired = compare(fields["newton", base], fields["broyden", base], all_cycles=True)
            def work(method):
                return runs[method+"-"+label(base)]["counts"]["evaluations"]
            paired["newton_to_broyden_evaluation_ratio"] = work("newton") / work("broyden")
            data["interface_comparison"] = paired
            report["cases"][case] = data
    for case in ("high-resistance", "stiff-artery"):
        effect = {}
        for grid in GRIDS:
            key = "broyden-"+label(grid)
            ref = report["cases"]["systemic-pulmonary"]["runs"][key]["last_cycle"]
            test = report["cases"][case]["runs"][key]["last_cycle"]
            effect[label(grid)] = {k: test[k]-ref[k] for k in ref}
        report["sensitivity"][case] = effect
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="pinned EONCardio0D examples/mynard.yaml")
    parser.add_argument("root", type=Path, help="study directory")
    parser.add_argument("--run", type=Path, metavar="DRIVER",
                        help="compute all 50 cases into a new study directory before auditing")
    args = parser.parse_args()
    if digest(args.source) != SOURCE_SHA256:
        parser.error("unexpected upstream examples/mynard.yaml")
    if args.run:
        run(args.source, args.root, args.run.resolve(strict=True))
    print(json.dumps(analyze(args.source, args.root), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
