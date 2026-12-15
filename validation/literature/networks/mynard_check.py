"""Reconstruct both ends from saved midpoint P and Q without calling the driver.

Integrate the first-order ODE in each direction with independent RK4.
Check junctions for the lowest nine modes and the complete bed graph at DC.
"""

import argparse
import csv
import json
from pathlib import Path

import numpy as np


def rows(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def check(folder, fig, out):
    data = np.load(out / "waves.npz")
    geom = {r["label"]: r for r in rows(folder / "segments.csv")}
    links = rows(out / "links.csv")
    names = list(data["names"])
    if names != [v["label"] for v in links[:396]] or set(names) != set(geom):
        raise ValueError("segment order")

    def vec(k):
        return np.array([float(geom[v][k]) for v in names])

    count = vec("parallel")
    length = vec("length_m")
    arterial = np.array(
        [
            "Arteries" in geom[v]["group"] and "Pulmonary" not in geom[v]["group"]
            for v in names
        ]
    )
    r0, r1 = vec("r_in_m"), vec("r_out_m")
    c0, c1 = vec("c_in_m_s"), vec("c_out_m_s")
    factor = 133.322368

    def hat(u):
        return np.fft.rfft(u, axis=0)[:9] / 800

    s = 2j * np.pi * np.arange(9)[:, None] / 0.8

    def derivative(x, y):
        r = r0 + x * (r1 - r0)
        a = np.pi * r * r
        # Interpolate the T3 effective products on each half separately.
        left = np.floor(min(1.0, max(0.0, 2 * x))) / 2

        def wall(f):
            r = r0 + f * (r1 - r0)
            c = c0 + f * (c1 - c0)
            eta = np.where(arterial, 0.4 + 0.0005 / r, 0.2)
            return 1060 * r * c * c + s * eta / np.sqrt(np.pi)

        F = wall(left) * (1 - 2 * (x - left)) + wall(left + 0.5) * 2 * (x - left)
        p, q = y
        return np.stack(
            [
                -length * (1060 * s + 22 * np.pi * 0.0035 / a) / a * q,
                -length * s * a * r / F * p,
            ]
        )

    start = np.stack([hat(data["P_mmHg"]) * factor, hat(data["Q_ml_s"]) * 1e-6 / count])
    pressure = {}
    bal = {}
    mismatch = 0.0

    def add(j, p, q):
        nonlocal mismatch
        if j in pressure:
            mismatch = max(mismatch, max(abs(pressure[j] - p)))
        pressure[j] = p
        bal[j] = bal.get(j, 0) + q

    for sign in (-1, 1):
        state = start.copy()
        step = sign * 0.5 / 96
        for m in range(96):
            t = 0.5 + step * m
            f = derivative(t, state)
            g = derivative(t + step / 2, state + step * f / 2)
            h = derivative(t + step / 2, state + step * g / 2)
            k = derivative(t + step, state + step * h)
            state += step * (f + 2 * g + 2 * h + k) / 6
        P = state[0] / factor
        Q = -sign * state[1] * 1e6 * count
        for j, v in enumerate(links[:396]):
            add(int(v["n1" if sign == -1 else "n2"]), P[:, j], Q[:, j])
    reference = {
        k: hat(np.array([float(r[k]) for r in rows(fig)]))
        for k in ["Q_AoRt", "Q_MPA", "P_RightAtrium", "P_LeftAtrium"]
    }
    for j, key in enumerate(reference):
        if key.startswith("P"):
            mismatch = max(mismatch, max(abs(pressure[j - 2] - reference[key])))
        else:
            bal[j + 2] -= reference[key]
    for i in range(2):
        bal[i][0] += reference[["Q_AoRt", "Q_MPA"][i]][0]
    for v in links[396:]:
        if v["type"] != "Z":
            continue
        node, dest = int(v["n1"]), int(v["n2"])
        # A vessel end attached to a bed carries -bal[node] toward that bed.
        flow = -bal.pop(node)
        add(dest, pressure[node] - float(v["R_mmHg_s_ml"]) * flow, -flow)
    lookup = {r["name"]: int(r["node"]) for r in rows(out / "nodes.csv")}
    beds = (
        {r["bed"]: r for r in rows(out / "t16.csv")}
        if (out / "t16.csv").exists()
        else {}
    )
    for v in links[396:]:
        if v["type"] != "bed":
            continue
        a, b = int(v["n1"]), int(v["n2"])
        name = v["label"].split("->")[0]
        if name in beds:
            row = beds[name]
            mismatch = max(
                mismatch,
                abs(pressure[a][0] - float(row["mean_Pa_mmHg"])),
                abs(pressure[b][0] - float(row["mean_Pv_mmHg"])),
            )
            q = float(row["Q_ml_s"])
        else:
            q = (pressure[a][0] - pressure[b][0]) / float(v["R_mmHg_s_ml"])
        bal[a][0] += q
        bal[b][0] -= q
    load_nodes = {
        lookup[v["label"].split("->")[1]] for v in links[396:] if v["type"] == "Z"
    }
    dc = max(abs(q[0]) for q in bal.values())
    dyn = max(max(abs(q[1:])) for j, q in bal.items() if j not in load_nodes and j >= 2)
    result = {
        "dc_ml_s": float(dc),
        "junction_ac_ml_s": float(dyn),
        "pressure_mismatch_mmHg": float(mismatch),
    }
    print(result)
    if (
        not np.isfinite(list(result.values())).all()
        or dc > 1e-5
        or dyn > 0.05
        or mismatch > 0.05
    ):
        raise ValueError("independent reconstruction")
    with (out / "rk4.json").open("x") as f:
        json.dump(result, f, indent=2)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ["folder", "fig", "out"]:
        p.add_argument(k, type=Path)
    check(**vars(p.parse_args()))
