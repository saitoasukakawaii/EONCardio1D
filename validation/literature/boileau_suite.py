#!/usr/bin/env python3
"""Run or re-audit the six Boileau benchmarks, keeping every resolution."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

from assemble_boileau import EXPECTED
from audit_boileau import audit_pulse, native
from audit_boileau_refinement import refinement
from prepare_boileau import Archive, prepare, sha


def source_hashes(archive):
    """Recompute pinned numerical text digests before any native comparisons."""
    result = {}
    for b, expected in EXPECTED.items():
        files = {n: sha(content) for (case, n), (_, content) in archive.files.items()
                 if case == b and n.endswith(".txt") and n != "README.txt"}
        digest = sha("".join(f"{n}\t{files[n]}\n" for n in sorted(files)).encode())
        if (len(files), digest) != expected:
            raise ValueError(f"B{b} input and reference data digest mismatch")
        result[f"B{b}"] = digest
    return result


def run(command, log):
    with log.open("x", encoding="utf-8") as dest:
        subprocess.run(command, stdout=dest, stderr=subprocess.STDOUT, check=True)


def pulses(arc, root, build, reconstruction="mc"):
    for mu in ("0", "0.004"):
        for cells in (1000, 2000, 4000):
            stem = f"pulse-{mu}-{cells}"
            path = root / (stem + ".csv")
            if build:
                run([build / "literature-single-pulse", str(cells), mu, path, reconstruction],
                    root / (stem + ".log"))
            # Original MC evidence predates the extra driver receipt. New
            # experiments must identify the actual method and sampling.
            receipt = (root / (stem + ".log")).read_text().split()
            if reconstruction != "mc" or any(s.startswith("reconstruction=") for s in receipt):
                expected = {f"reconstruction={reconstruction}", "courant=0.64", "inflow=midpoint", "direction=forward"}
                if not expected.issubset(receipt):
                    raise ValueError(f"{stem} driver settings do not match the registered run")
            # The spatial audit is on the common interior only. Independently
            # verify every physical cell and all nine registered output times.
            a = np.genfromtxt(path, names=True, delimiter=",")
            times = [.1, .3, .5, .7, .9, 1.1, 1.3, 1.5, 1.8]
            x = (np.arange(cells) + .5) * (10. / cells)
            if (a.shape != (9*cells,) or
                    not np.allclose(a["t"], np.repeat(times, cells), atol=1e-12, rtol=0) or
                    not np.allclose(a["x"], np.tile(x, 9), atol=1e-13, rtol=0)):
                raise ValueError(f"{stem} does not match registered space and time coordinates")
            # Table II, incompressible wall with zero reference pressure.
            # The extra 1.8 s observation is after passage of the main pulse.
            pressure = 8.e4 * (np.sqrt(a["area_m2"] / (np.pi * .01**2)) - 1.)
            if not np.allclose(a["pressure_pa"], pressure, atol=1e-9, rtol=1e-12):
                raise ValueError(f"{stem} pressure and area are inconsistent")
            audit = audit_pulse(arc, path, float(mu))
            yield {"cells": cells, "mu_pa_s": float(mu), "raw_sha256": audit["raw_sha256"],
                   "profiles": len(audit["cases"]),
                   "max_relative_l2": max(x["metrics"]["relative_l2"] for x in audit["cases"]),
                   "max_nrmse_pulse": max(x["metrics"]["nrmse_pulse"] for x in audit["cases"]),
                   "pass": audit["pass"], "fine": cells == 4000}


def waveforms(arc, root, b, build, reconstruction="mc"):
    for tag in ("004", "002", "001"):
        # Regenerate inputs from the authenticated archive for offline audits.
        # native() compares them byte for byte with the actual input copies.
        with tempfile.TemporaryDirectory() as tmp:
            inputs = (root if build else Path(tmp)) / f"input-{tag}" / f"b{b}"
            meta = prepare(arc, b, inputs, float("0."+tag), observe_ends=b in (2, 3, 4),
                           reconstruction=reconstruction)
            out = root / f"native-{tag}"
            if build:
                run([build / "literature-published-network", inputs / "case.yaml", out],
                    root / f"native-{tag}.log")
            audit = native(inputs, out)
        maxima, sites = {}, {}
        for c in audit["channels"]:
            key = c["reference"] if c["reference"].endswith(("_Q", "_P")) else (
                c["reference"] + "_" + c["kind"])
            rms = c["metrics"]["rms_pct"]
            sites.setdefault(c["site"], {})[key] = rms
            if key not in maxima or maxima[key]["rms_pct"] < rms:
                maxima[key] = {"site": c["site"], "rms_pct": rms, "limit_pct": c["limit_rms_pct"]}
        row = {"dx_target_m": meta["dx_target_m"], "cells": meta["cells"],
               "vessels": meta["geometry_count"], "loads": meta["load_count"],
               "inlet_ml_per_beat": meta["inlet_ml_per_beat"],
               "inputs": meta["generated_inputs"], "raw_sha256": audit["raw_sha256"],
               "channels": len(audit["channels"]), "mass_m3": audit["mass_m3"],
               "storage_error_m3": audit["storage_error_m3"],
               "periodicity_worst_relative_l2": audit["periodicity_worst_relative_l2"],
               "worst_by_reference": maxima, "site_rms_pct": sites,
               "pass": audit["pass"], "fine": tag == "001"}
        if "instantaneous_ends" in audit:
            row["instantaneous_ends"] = audit["instantaneous_ends"]
            row["reference_3d_time_origin_s"] = meta["reference_3d_time_origin_s"]
        yield row


def suite(archive, directory, cases, build, reconstruction="mc"):
    if reconstruction not in ("mc", "characteristic_csl"):
        raise ValueError("unsupported Boileau reconstruction")
    if not cases or len(set(cases)) != len(cases) or not set(cases) <= set(range(1, 7)):
        raise ValueError("choose one or more distinct benchmarks 1–6")
    arc = Archive(archive)
    report = {"dataset": "10.6084/m9.figshare.1586944.v1", "paper": "10.1002/cnm.2732",
              "archive_sha256": arc.hash, "numerical_text_sha256": source_hashes(arc),
              "scope": "Local numerical comparison. Gates apply to finest grids and refinement.",
              "cases": {}}
    if reconstruction != "mc":
        report["reconstruction"] = reconstruction
    for b in cases:
        root = directory / f"b{b}"
        if build:
            root.mkdir(parents=True, exist_ok=False)
        rows = list(pulses(arc, root, build, reconstruction) if b == 1
                    else waveforms(arc, root, b, build, reconstruction))
        grid = refinement(root, b)
        passed = grid["pass"] and all(r["pass"] for r in rows if r["fine"])
        report["cases"][f"B{b}"] = {"runs": rows, "worst_fine_grid_change": grid["worst_fine"],
                                    "grid_change_limit": grid["fine_limit"], "pass": passed}
        print(f"B{b}: {'PASS' if passed else 'FAIL'}, {len(rows)} runs", file=sys.stderr)
    report["pass"] = all(x["pass"] for x in report["cases"].values())
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path, help="derived.zip from assemble_boileau.py")
    p.add_argument("directory", type=Path, help="evidence directory containing b1, b2, ...")
    p.add_argument("--build", type=Path, help="run native targets in new case directories, otherwise re-audit only")
    p.add_argument("--reconstruction", choices=("mc", "characteristic_csl"), default="mc")
    p.add_argument("--cases", nargs="+", type=int, choices=range(1,7), default=list(range(1,7)))
    args = p.parse_args()
    if len(set(args.cases)) != len(args.cases):
        p.error("cases must be unique")
    result = suite(args.archive, args.directory, args.cases, args.build, args.reconstruction)
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(0 if result["pass"] else 1)
