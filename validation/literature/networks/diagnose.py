"""Independent native trace checks and published scalar diagnostics."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import yaml
from cases import MM

from pw import compare

# Reymond 2009 Tables 4 and 5, model column, site aliases approximate.
Q_TARGET = {
    "root": [420, -33, 96],
    "rey_18": [235, 14, 71],
    "rey_41": [87, -10, 18],
    "rey_42": [34, -2.4, 7.8],
    "rey_46": [17, -0.3, 3.8],
    "rey_5": [22, 0.7, 5.4],
    "rey_12": [9.8, 2.7, 3.9],
    "rey_6": [2.9, 0.8, 1.2],
    "rey_70": [2.7, 1.5, 1.9],
}
P_TARGET = {
    "rey_8": [125, 74, 90, 51],
    "rey_5": [115, 81, 97, 34],
    "rey_87": [119, 79, 96, 40],
}


def reymond(d):
    result = {}
    for k, table, factor in [("Q", Q_TARGET, 1e6), ("P", P_TARGET, 1 / MM)]:
        for label, target in table.items():
            y = d[label + "_" + k] * factor
            v = [y.max(), y.min(), np.trapezoid(y, d["phase_s"]) / d["phase_s"][-1]]
            if k == "P":
                v.append(np.ptp(y))
            result[label + "_" + k] = dict(
                sim=v, target=target, difference=(np.array(v) - target).tolist()
            )
    return result


def audit(case, raw, waves=None, onsets=None):
    for name in ["case.yaml", "network.yaml", "inflow.dat"]:
        if (case / name).read_bytes() != (raw / name).read_bytes():
            raise ValueError("input mismatch " + name)
    meta = json.loads((case / "scope.json").read_text())
    spec = yaml.safe_load((case / "case.yaml").read_text())
    f = raw / "waveforms.csv"
    # Normalized time columns and all terminal capacitor pressures are required.
    data = np.genfromtxt(f, names=True, deletechars="", delimiter=",")
    ns = spec["samples_per_cycle"] + 1
    cycles = spec["cycles"]
    if len(data) != cycles * ns or not all(
        np.isfinite(data[key]).all() for key in data.dtype.names
    ):
        raise ValueError("missing/nonfinite samples")
    t = np.loadtxt(case / "inflow.dat")[-1, 0]
    phase = np.linspace(0, t, ns)
    if (
        not np.array_equal(data["cycle"], np.repeat(np.arange(1, cycles + 1), ns))
        or not np.allclose(data["phase_s"], np.tile(phase, cycles), rtol=0, atol=1e-11)
        or not np.allclose(
            data["t_s"], (data["cycle"] - 1) * t + data["phase_s"], rtol=0, atol=1e-11
        )
    ):
        raise ValueError("invalid sampling grid")
    s = sum(x["C"] * (data["pc_" + str(x["node"])] - x["Pout"]) for x in spec["loads"])
    v = s + data["volume_1d"]
    drift = max(abs(v - v[0] - data["cumulative_in"] + data["cumulative_distal"]))
    if (
        drift >= 1e-12
        or max(abs(s - data["load_storage"])) >= 1e-17
        or any(min(data[x["name"] + "_A"]) <= 0 for x in spec["sites"])
    ):
        raise ValueError("volume or positivity failure")
    d = data[-ns:]
    record = dict(
        scope=meta["scope"],
        case=meta["case"],
        vessels=meta["vessels"],
        loads=meta["loads"],
        duration_s=float(data["t_s"][-1]),
        cycles=cycles,
        max_volume_error_m3=float(drift),
        sha256=hashlib.sha256(f.read_bytes()).hexdigest(),
        paper_qualified=False,
    )
    if cycles > 1:
        record["last_two_root_p_l2"] = float(
            np.linalg.norm(d["root_P"] - data["root_P"][-2 * ns : -ns])
            / np.linalg.norm(d["root_P"])
        )
        record["root_pressure_range_mmHg"] = [
            min(d["root_P"]) / MM,
            max(d["root_P"]) / MM,
        ]
    if meta["case"] == "pwdb" and waves:
        if onsets is None:
            raise ValueError("PWDB comparison requires published onset times")
        record["wave_comparison"] = compare(
            waves, meta["subject"], d, onsets, spec["sites"]
        )
    if spec.get("reymond_reduced_lv"):
        record["Reymond_tables4_5"] = reymond(d)
    return record


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("case", "raw", "report"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--waves", type=Path)
    cli.add_argument("--onsets", type=Path)
    args = cli.parse_args()
    record = audit(args.case, args.raw, args.waves, args.onsets)
    args.report.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    print(record["case"], record["max_volume_error_m3"])
