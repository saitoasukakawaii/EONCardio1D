"""Measure the steady laminar shape factors on the original TBADFlow print.

Keep the measured MRI first-frame areas. Only use shape ratios from OR so
that the experiment does not depend on the EN/EX print naming discrepancy.
"""
import argparse
import json
from pathlib import Path

import numpy as np

from section_flow import solve
import tbadflow as tb
import tbadflow_data as data
from tbadflow_geometry import meshes, contours

LEVELS = (1732.1, 1706.1, 1676.1, 1640.1, 1620.1)


def descending_center(tri, z):
    # Isolate the descending outer-wall contour, clear of the ascending arm.
    xy = next(center for area, center, _ in contours(tri, z) if area > 600. and (z < 1690 or center[1] > 30.))
    return np.r_[xy, z]


def section(tri, z, window):
    center = descending_center(tri, z)
    normal = descending_center(tri, z+window)-descending_center(tri, z-window)
    normal /= np.linalg.norm(normal)
    x = np.cross([0., 1., 0.], normal)
    x /= np.linalg.norm(x)
    frame = np.stack((x, np.cross(normal, x), normal))
    # Exclude the ascending aorta and its outlets by distance and area.
    rings = [(area, p) for area, c, p in contours((tri-center)@frame.T, 0.)
             if np.linalg.norm(c) < 22. and area > 1.]
    if len(rings) != 3:
        raise ValueError(f"expected outer wall and two interior contours at z={z}")
    outer, fl, tl = rings
    if not (outer[0] > fl[0]+tl[0] and fl[0] > tl[0]):
        raise ValueError("inconsistent lumen areas")
    return tl[1], fl[1]


def profiles(tri, window, n):
    """T and F by five sections. The smaller area is TL at these stations."""
    return [[solve(x, n) for x in pair] for pair in zip(*(section(tri, z, window) for z in LEVELS))]


def factors(records):
    return np.array([[v["resistance"] for v in row] for row in records])


def geometry(mesh):
    results = {}
    for name, _, tri in meshes(mesh):
        # Vary the cut orientation and grid spacing independently.
        coarse = factors(profiles(tri, 5., 64))
        medium = factors(profiles(tri, 5., 128))
        records = profiles(tri, 5., 256)
        fine = factors(records)
        tilted = [factors(profiles(tri, w, 128)) for w in (3., 8.)]
        d1 = float(np.max(abs(coarse/medium-1.)))
        d2 = float(np.max(abs(medium/fine-1.)))
        delta = float(np.max(abs(tilted/medium-1.)))
        if not (d2 < .001 and (fine >= 1.).all()):
            raise ValueError("section grid or shape resistance check failed")
        results[name] = dict(sections=records, grid64_to_128=d1, grid128_to_256=d2,
                             max_axis_change=delta)
        print(name, "grid", d1, d2, "axis", delta, flush=True)
    original = factors(results["OR"]["sections"])
    for report in results.values():
        report["max_change_vs_OR"] = float(np.max(abs(factors(report["sections"])/original-1.)))
    return results


def compare(exe, mesh, pressure, flow):
    profiles_by_file = geometry(mesh)
    chi = factors(profiles_by_file["OR"]["sections"]).tolist()
    runs = []
    for label in data.LABELS:
        for shape in (False, True):
            controls = dict(gamma=2., cycles=9)
            if shape:
                controls["section_factors"] = chi
            prev = None
            for n in (36, 72):
                r, v = tb.run(exe, label, 20, n, pressure, flow, **controls)
                if prev is not None:
                    r["change_from_previous_grid"] = tb.distance(prev, v)
                prev = v
                runs.append(r)
    checks = all(row["drift_ml_s"] < .02 and row["drift_mmHg"] < .01 for row in runs)
    for row in runs:
        if row["cells"] == 72:
            d = row["change_from_previous_grid"]
            checks &= (d["delta_mmHg"] < .2 and d["p_mmHg"] < .2 and d["q_ml_s"] < .35
                       and d["fl_change_pp"] < .05)
    return dict(article=data.DOI, dataset=data.DATA,
                theory="https://arxiv.org/abs/physics/0412015",
                source_audit=data.audit(pressure, flow),
                source_sha256=dict(mesh=data.MESH_SHA, pressure=data.PRESSURE_SHA, paper=data.PAPER_SHA),
                scope="Original print shape ratios at estimated stations on all three phantoms. "
                      "Correction to steady resistance only. No change in areas or tear law.",
                levels_mm=LEVELS, print_files=profiles_by_file, runs=runs, numerical_checks=checks)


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
