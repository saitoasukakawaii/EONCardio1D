"""Instantaneous elastic ends for Boileau sections 4.2–4.4, in SI units."""

import numpy as np

from prepare_boileau import sha


def read_ends(out, benchmark, network, spec, data):
    """Verify phase, wall law, RCR and junction identities independently."""
    vessels = network["network"]
    labels = [v["label"] for v in vessels]
    expected = {2: ["cca"], 3: ["uta"], 4: ["aorta", "iliac_left", "iliac_right"]}
    if labels != expected.get(benchmark):
        raise ValueError("unexpected vessel end layout")
    path = out / "vessel_ends.csv"
    ends = np.genfromtxt(path, delimiter=",", names=True, deletechars="")
    keys = ["cycle", "phase_s", "t_s"]
    columns = [f"{name}_{side}_{field}" for name in labels
               for side in ("in", "out") for field in ("P", "Q", "A")]
    if ends.dtype.names != tuple(keys + columns) or data.shape != ends.shape:
        raise ValueError("unexpected vessel end columns or count")
    if any(not np.array_equal(ends[k], data[k]) for k in keys):
        raise ValueError("vessel end time grid mismatch")
    if any(not np.isfinite(ends[k]).all() for k in columns):
        raise ValueError("nonfinite vessel end observation")

    def peak(y):
        return float(np.max(np.abs(y)))

    # Tables III, V, VII use uniform elastic tubes. Check both faces
    # against their own diastolic area and stiffness, even at the junction.
    max_wall = 0.
    max_load = 0.
    by_node = {l["node"]: l for l in spec["loads"]}
    if set(by_node) != {v["tn"] for v in vessels if v.get("outletType") == "external"}:
        raise ValueError("unmatched vessel end loads")
    for v in vessels:
        label = v["label"]
        if v["Rp"] != v["Rd"]:
            raise ValueError("uniform tube required for endpoint benchmark")
        beta = v["E"] * v["h0"] / ((1. - network["blood"]["sigma"]**2) * v["Rp"])
        for side in ("in", "out"):
            a = ends[f"{label}_{side}_A"]
            if np.any(a <= 0.):
                raise ValueError("nonpositive vessel end area")
            pressure = v["Pext"] + v["Pd"] + beta * (np.sqrt(a / np.pi) / v["Rp"] - 1.)
            max_wall = max(max_wall, peak(ends[f"{label}_{side}_P"] - pressure))
        if v["tn"] in by_node:
            load = by_node[v["tn"]]
            p = data[f"pc_{v['tn']}"] + load["Rp"] * ends[f"{label}_out_Q"]
            max_load = max(max_load, peak(ends[f"{label}_out_P"] - p))

    inlet = np.loadtxt(out / "inflow.dat", ndmin=2)
    q = np.interp(data["phase_s"], inlet[:, 0], inlet[:, 1])
    inlet_error = peak(ends[f"{labels[0]}_in_Q"] - q)
    mass_error = 0.
    head_error = 0.
    if benchmark == 4:
        def head(name):
            u = ends[name + "_Q"] / ends[name + "_A"]
            return ends[name + "_P"] + .5 * network["blood"]["rho"] * u**2

        mass_error = peak(ends["aorta_out_Q"] - ends["iliac_left_in_Q"] - ends["iliac_right_in_Q"])
        head_error = max(peak(head("aorta_out") - head(s)) for s in ("iliac_left_in", "iliac_right_in"))
    checks = {"sha256": sha(path.read_bytes()), "rows": len(ends),
              "max_wall_pa": max_wall, "max_load_pa": max_load,
              "max_inlet_m3_s": inlet_error, "max_junction_mass_m3_s": mass_error,
              "max_junction_head_pa": head_error}
    if not (max_wall < 1e-6 and max_load < 1e-5 and inlet_error < 5e-15 and
            mass_error < 1e-14 and head_error < 1e-5):
        raise ValueError(f"instantaneous end equations failed: {checks}")
    return ends, checks


def signals(benchmark, ends):
    if benchmark in (2, 3):
        vessel = "cca" if benchmark == 2 else "uta"
        return {"dP": ends[vessel + "_in_P"] - ends[vessel + "_out_P"]}
    if benchmark == 4:
        return {"junction_" + k: ends["aorta_out_" + k] for k in ("P", "Q", "A")}
    raise ValueError("no registered vessel ends")
