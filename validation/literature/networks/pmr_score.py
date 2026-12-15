"""Score hemodynamic states and autonomous native histories on a fixed clock."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from cases import MM


def rms(x):
    return np.sqrt(np.mean(np.square(x), axis=0))


def save(out, result):
    with out.open("x") as f:
        json.dump(result, f, indent=2, allow_nan=False)


def compare_states(reference, other, out):
    s = np.load(reference / "states.npz")
    v = np.load(other / "states.npz")
    names = list(s["names"])
    labels = list(v["names"])
    if (
        len(set(names)) != len(names)
        or len(names) != 422
        or len(labels) != 319
        or len(set(labels)) != 319
        or not np.array_equal(v["time"], s["time"])
        or not all(a.endswith(".q") for a in set(names) - set(labels))
    ):
        raise ValueError("unexpected state mapping")
    if not np.allclose(v["time"], np.linspace(18, 20, 2001), atol=1e-12, rtol=0):
        raise ValueError("reference clock")
    diff = v["y"] - s["y"][:, [names.index(k) for k in labels]]
    if diff.shape != (2001, 319) or not np.isfinite(diff).all():
        raise ValueError("states")
    result = {}
    with out.with_suffix(".csv").open("x") as f:
        w = csv.writer(f)
        w.writerow(["state", "unit", "max_abs", "rms"])
        for key, unit, factor in [
            ("u", "mmHg", 1 / MM),
            ("v", "mL/s", 1e6),
            ("q", "mL", 1e6),
        ]:
            ix = [i for i, k in enumerate(labels) if k.split(".")[1].startswith(key)]
            d = diff[:, ix] * factor
            a = abs(d).max(0)
            for i, j in enumerate(ix):
                w.writerow([labels[j], unit, a[i], rms(d[:, i])])
            result[unit] = {
                "count": len(ix),
                "largest_abs": a.max(),
                "state": labels[ix[a.argmax()]],
                "rms": rms(d.flatten()),
            }
    if sum(r["count"] for r in result.values()) != 319:
        raise ValueError("units")
    result["AV_peak_abs_error_ml_s"] = max(abs(v["av"] - s["av"])) * 1e6
    save(out, result)


def read_run(folder):
    cfg = json.loads((folder / "config.json").read_text())
    data = np.genfromtxt(folder / "history.csv", delimiter=",", names=True)
    beats = cfg["cycles"]
    if len(data) != 1000 * beats + 1 or not np.allclose(
        data["t_s"], np.arange(len(data)) * 0.001, atol=1.0e-12, rtol=0
    ):
        raise ValueError("incomplete history")
    if (
        not np.isfinite(data.view("float64")).all()
        or max(abs(data["active_error_m3"])) > 1.0e-12
    ):
        raise ValueError("storage or invalid state")
    if cfg["mode"] == "serial" and max(abs(data["all_change_m3"])) > 1.0e-12:
        raise ValueError("serial conservation")
    return cfg, data


def compare(reference, folder, out):
    cfg, hist = read_run(folder)
    dyn = "dynamic" in cfg["core"]
    offset = 500 if dyn else 0
    # Interpolate neither pressure nor flow. Both records start at the
    # known phase. Only dense AV integration uses the 10 kHz source.
    ref = np.loadtxt(reference / "cvode.csv", delimiter=",", skiprows=1)
    if (
        ref.shape != (20001, 4)
        or max(abs(ref[:, 0] - np.arange(len(ref)) * 0.001)) > 1e-12
    ):
        raise ValueError("clock")
    ref = ref[-1001:-1][(np.arange(1000) + offset) % 1000]
    red = reference / "dense.csv"
    if dyn:
        svref = ref[:, 2].mean() * 1e6
    else:
        dense = np.loadtxt(red, delimiter=",", skiprows=1)
        if (
            dense.shape != (10001, 4)
            or max(abs(dense[:, 0] - np.linspace(19, 20, 10001))) > 1e-12
        ):
            raise ValueError("dense input")
        svref = np.trapezoid(dense[:, 2], dense[:, 0]) * 1.0e6
    p = ref[:, 1] / MM
    q = ref[:, 2] * 1e6
    rows = []
    for i in range(cfg["cycles"]):
        a = i * 1000
        v = hist[a : a + 1000]
        b = hist[a + 1000]
        sv = (b["ejected_m3"] - v["ejected_m3"][0]) * 1e6
        rows.append(
            [
                i + 1,
                sv,
                v["root_P_Pa"].mean() / MM,
                v["RV_m3"].max() * 1e6,
                v["LV_m3"].max() * 1e6,
                v["all_change_m3"][-1] * 1e6,
            ]
        )
    with out.with_suffix(".csv").open("x") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "beat",
                "net_SV_ml",
                "P_mean_mmHg",
                "RV_max_ml",
                "LV_max_ml",
                "all_change_ml_at_last_sample",
            ]
        )
        w.writerows(rows)
    P = v["root_P_Pa"] / MM
    Q = v["AV_Q_m3_s"] * 1.0e6
    result = {
        "beats": len(rows),
        "phase_offset_s": offset * 0.001,
        "mode": cfg["mode"],
        "cells": sum(z["M"] for z in cfg["network"]),
        "SV_ml": sv,
        "SV_ref_ml": svref,
        "SV_change_ml": sv - rows[-2][1],
        "SV_error_pct": 100 * (sv / svref - 1),
        "pressure_mean_mmHg": P.mean(),
        "reference_mean_mmHg": p.mean(),
        "pressure_rmse_mmHg": rms(P - p),
        "pressure_centered_rmse_mmHg": np.std(P - p),
        "flow_rmse_ml_s": rms(Q - q),
        "flow_correlation": np.corrcoef(Q, q)[0, 1],
        "flow_peak_ml_s": Q.max(),
        "flow_ref_peak_ml_s": q.max(),
        "min_ml_s": Q.min(),
        "ref_min_ml_s": q.min(),
        "lv_pressure_rmse_mmHg": rms((v["LV_P_Pa"] - ref[:, 3]) / MM),
        "sampled_max_full_change_ml": np.abs(hist["all_change_m3"]).max() * 1e6,
        "sampled_max_active_error_ml": np.abs(hist["active_error_m3"]).max() * 1e6,
        "beat_delta_pressure_rms_mmHg": rms(P - hist["root_P_Pa"][-2001:-1001] / MM),
        "beat_delta_flow_rms_ml_s": rms(Q - hist["AV_Q_m3_s"][-2001:-1001] * 1e6),
    }
    with out.with_suffix(".wave.csv").open("x") as f:
        np.savetxt(
            f,
            np.c_[np.arange(1000) * 0.001, P, p, Q, q],
            delimiter=",",
            header="t_s,P_mmHg,P_ref_mmHg,Q_ml_s,Q_ref_ml_s",
            comments="",
        )
    save(out, result)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("what", choices=["states", "native"])
    for k in ("reference", "folder", "out"):
        p.add_argument(k, type=Path)
    a = p.parse_args()
    (compare_states if a.what == "states" else compare)(a.reference, a.folder, a.out)
