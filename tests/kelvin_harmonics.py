#!/usr/bin/env python3
"""Linear Kelvin-Voigt tube driven by two harmonics into a terminal RCR."""
import argparse
import cmath
import json
import math
from pathlib import Path
import sys
import tempfile

import axial_harmonics as tube


def wall_defect(row):
    # Independent local diagnostic: the observed pressure uses a backward
    # area difference. For a harmonic its symbol is (1-exp(-i*w*h))/h.
    h = tube.PERIOD/row["steps_per_cycle"]
    delay = row["phi_pa_s"]/tube.E
    values = {(v["hz"], v["x_m"], v["field"]): complex(*v["numerical"]) for v in row["channels"]}
    errors = []
    for (hz, x, field), area in values.items():
        if field != "A":
            continue
        modulus = values[(hz,x,"P")]*tube.A0/area
        exact = tube.RHO*tube.C0**2*(1.+delay*(1.-cmath.exp(-1j*math.tau*hz*h))/h)
        errors.append(abs(modulus/exact - 1.))
    return max(errors)


def verify(exe, root, full=False):
    results = {}
    for phi in ((3000,6000) if full else (3000,)):
        for ends in ("zero_gradient", "interior_gradient"):
            label = f"{ends}-{phi}"
            rows = []
            for m in ((20,40,80,160,320) if full else (20,40,80,160)):
                row = tube.run(exe,root/f"{label}-{m}",m,"quasi_steady",
                               amplitude=.0003,timing="mean",wall=(phi,ends))
                row["wall_modulus_relative"] = wall_defect(row)
                rows.append(row)
                print(label,m,"max complex",f"{row['max_complex_relative']:.6g}",
                      "max phase",f"{row['max_phase_deg']:.5g}","wall modulus",
                      f"{row['wall_modulus_relative']:.4g}",file=sys.stderr)
            decreasing = all(a["max_complex_relative"] > b["max_complex_relative"]
                             for a,b in zip(rows,rows[1:]))
            limit = (.004 if ends=="interior_gradient" else .016)*(phi/3000)
            passed = (decreasing and rows[3]["max_complex_relative"] < limit
                      and all(r["periodic_l2"]<1.e-4 and r["wall_modulus_relative"]<1.e-5
                              for r in rows))
            results[label] = dict(runs=rows,limit_at_160=limit,passed=passed)
        old = results[f"zero_gradient-{phi}"]["runs"]
        new = results[f"interior_gradient-{phi}"]["runs"]
        # Compare at identical sites, phases and grids. Do not claim a
        # uniform advantage for other viscosities, network loads or inlets.
        if any(b["max_complex_relative"] >= .5*a["max_complex_relative"]
               for a,b in zip(old[2:],new[2:])):
            raise ValueError("insufficient improvement for the reference tube")
    return {"scope":"Synthetic tube, total pressure RCR, 2 and 8 Hz, 3 sites, P, U, A and WSS",
            "wall_law":"https://pmc.ncbi.nlm.nih.gov/articles/PMC3278302/ Eq. (5)",
            "periodic_limit":1.e-4, "modulus_limit":1.e-5, "cases":results,
            "pass":all(case["passed"] for case in results.values())}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable",type=Path)
    parser.add_argument("--full",action="store_true",help="include 320 cells and a second wall viscosity")
    parser.add_argument("--out",type=Path)
    parser.add_argument("--keep",type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        report = verify(args.executable.resolve(), args.keep or Path(tmp), args.full)
    if args.out:
        args.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    raise SystemExit(0 if report["pass"] else 1)
