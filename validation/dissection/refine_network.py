"""Refine the paired-tree example with all taps and tear centers fixed in space.

Run with Python 3 and PyYAML. The first argument is the compiled CLI.
The CSV on stdout has SI units except columns explicitly labelled mL.
"""
import csv
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import yaml

CASE = Path(__file__).resolve().parents[2] / "input/dissection/branched.yaml"
BRANCHES = ("T_upper", "T_middle", "F_middle", "F_lower")


def rows(folder, stem):
    with (folder / (stem+".csv")).open(encoding="utf-8") as stream:
        yield from csv.DictReader(stream)


def solve(exe, factor, cfl):
    if not (factor >= 1 and factor % 2 == 1):
        raise ValueError("odd refinement factors keep tears at cell centers")
    cfg = yaml.safe_load(CASE.read_text(encoding="utf-8"))
    cfg["solver"].update(Ccfl=cfl, OUTPUTNSTEP=10000000)
    for v in cfg["network"]:
        v["M"] *= factor
    pair = cfg["dissection"]["pairs"][0]
    for tap in pair["taps"]:
        tap["face"] *= factor
    for tear in pair["tears"]:
        tear["cell"] = tear["cell"]*factor + factor//2
    with TemporaryDirectory(prefix="eon-branch-refine-") as folder:
        root = Path(folder)
        (root / "case.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8")
        proc = subprocess.run([exe, "-i", "case.yaml"], cwd=root, capture_output=True, text=True, timeout=600)
        if proc.returncode:
            raise RuntimeError(proc.stdout + proc.stderr)
        data = root / cfg["outputDir"]
        peak = {key: 0. for key in ("max_node_defect_m3_s", "max_head_defect_Pa",
                                    "max_lumen_defect_m3", "system_defect_m3")}
        steps = 0
        for row in rows(data, "balance"):
            steps += 1
            for key in peak:
                peak[key] = max(peak[key], abs(float(row[key])))
        if peak["max_node_defect_m3_s"] > 2.1e-17 or peak["max_head_defect_Pa"] > 2.1e-9:
            raise ArithmeticError("node residual outside tolerance")
        if max(peak["max_lumen_defect_m3"], peak["system_defect_m3"]) > 1.e-16:
            raise ArithmeticError("volume residual outside tolerance")
        flows = {}
        for row in rows(data, "branches"):
            if row["vessel"] in BRANCHES and row["end"] == "sn":
                flows[row["vessel"]+"_mL"] = 1.e6*float(row["net_from_node_m3"])
            if row["vessel"] == "TL" and row["node"] in {"101", "102"}:
                x = {"101": .048, "102": .112}[row["node"]]
                if abs(float(row["x_m"])-x) > 1.e-15:
                    raise ArithmeticError("moved TL branch")
            if row["vessel"] == "FL" and row["node"] in {"202", "203"}:
                x = {"202": .112, "203": .184}[row["node"]]
                if abs(float(row["x_m"])-x) > 1.e-15:
                    raise ArithmeticError("moved FL branch")
        peak_dp = 0.
        for row in rows(data, "tears"):
            x = {"entry": .020, "reentry": .220}[row["id"]]
            if abs(float(row["x_m"])-x) > 1.e-15:
                raise ArithmeticError("moved tear")
            peak_dp = max(peak_dp, abs(float(row["delta_p_Pa"])))
        result = {"paired_cells": 30*factor, "Ccfl": cfl, "steps": steps}
        for label in BRANCHES:
            result[label+"_mL"] = flows[label+"_mL"]
        result.update(peak_tear_dp_Pa=peak_dp, **peak)
        if not all(math.isfinite(v) for v in result.values()):
            raise ArithmeticError("nonfinite result")
        return result


if __name__ == "__main__":
    binary = Path(sys.argv[1]).resolve()
    writer = None
    for multiplier, courant in ((1, .4), (1, .2), (1, .1), (3, .4), (5, .4), (9, .4)):
        row = solve(binary, multiplier, courant)
        if writer is None:
            writer = csv.DictWriter(sys.stdout, row.keys())
            writer.writeheader()
        writer.writerow(row)
        sys.stdout.flush()
