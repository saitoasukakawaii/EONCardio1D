"""Compare steady and unsteady wall laws on the same three TBADFlow inputs."""
import argparse
import json
from pathlib import Path

import numpy as np

import section_kernel as sk
from section_flow import solve
import tbadflow as tb
import tbadflow_data as data
from tbadflow_sections import LEVELS, meshes, section


def shapes(mesh):
    """Use only OR print geometry. No measured pressures or flows here."""
    tri = next(tri for name, _, tri in meshes(mesh) if name == "OR")
    contours = [section(tri, z, 5.) for z in LEVELS]
    alpha = np.geomspace(.1, 250., 201)
    z = 1j*alpha**2
    results, kernels = [], []
    for lane, row in zip("TF", zip(*contours)):
        kernels.append([])
        for level, p in zip(LEVELS, row):
            reference = solve(p, 256)
            series = []
            for n in (8, 16, 24):
                problem = sk.discretize(p, n)
                k = sk.reduce_kernel(problem)
                series.append(sk.gain(k, z))
            kernels[-1].append(k)
            drift = [abs(a/b-1.) for a, b in zip(series, series[1:])]
            relative = k["resistance_ratio"]/reference["resistance"]-1.
            record = dict(lane=lane, level_mm=level, dofs=len(problem.load), modes=len(k["modes"]),
                          resistance_ratio=k["resistance_ratio"], perimeter_ratio=k["perimeter_ratio"],
                          relative_steady_vs_SW256=relative,
                          drift_8_to_16=float(max(drift[0])), drift_16_to_24=float(max(drift[1])),
                          drift_16_to_24_below_80=float(max(drift[1][alpha <= 80.])))
            print(lane, level, "steady", relative, "refinement", record["drift_16_to_24"], flush=True)
            results.append(record)
    if max(abs(r["relative_steady_vs_SW256"]) for r in results) > .0001:
        raise ValueError("failed independent steady resistance check")
    if max(r["drift_16_to_24"] for r in results) > .003:
        raise ValueError("failed section frequency refinement check")
    return results, kernels


def compare(exe, mesh, pressure, flow):
    records, kernels = shapes(mesh)
    ratio = [[k["resistance_ratio"] for k in row] for row in kernels]
    cases = dict(steady_circle=dict(gamma=2.),
                 steady_section=dict(gamma=2., section_factors=ratio),
                 memory_circle=dict(wall_friction="zielke"),
                 memory_section=dict(wall_friction="zielke", wall_kernels=kernels))
    runs = []
    for label in data.LABELS:
        for name, controls in cases.items():
            previous = None
            for n in (36, 72):
                r, v = tb.run(exe, label, 20, n, pressure, flow, cycles=12, **controls)
                r["case"] = name
                if previous is not None:
                    r["change_from_previous_grid"] = tb.distance(previous, v)
                previous = v
                runs.append(r)
    checks = True
    for r in runs:
        checks &= r["drift_ml_s"] < .02 and r["drift_mmHg"] < .01
        if r["cells"] == 72:
            d = r["change_from_previous_grid"]
            checks &= (d["delta_mmHg"] < .2 and d["p_mmHg"] < .2 and d["q_ml_s"] < .35
                       and d["fl_change_pp"] < .05)
    return dict(article=data.DOI, dataset=data.DATA,
                theory="https://arxiv.org/abs/physics/0511056",
                source_audit=data.audit(pressure, flow),
                source_sha256=dict(mesh=data.MESH_SHA, pressure=data.PRESSURE_SHA, paper=data.PAPER_SHA),
                scope="OR print shape, fixed MRI area profiles, same instantaneous orifice law in "
                      "all four cases. Perimeter-averaged shear. No fitting or phase adjustment.",
                sections=records, runs=runs, numerical_checks=checks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("mesh", type=Path)
    parser.add_argument("pressure", type=Path)
    parser.add_argument("paper", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = compare(args.executable.resolve(), args.mesh, data.read_pressure(args.pressure),
                     data.read_flow(args.paper))
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    raise SystemExit(0 if result["numerical_checks"] else 1)
