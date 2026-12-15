"""Mynard & Smolich supplemental tables and a reference-area pulmonary DC test."""

import argparse
import csv
import io
import json
import re
import subprocess
from pathlib import Path

import numpy as np
import openpyxl
from cases import MM, check

HASH = [
    "b95fd5fdd6bdb68c44e39ff559cc5a9cbaa3d7a2a900feb03fc9912306744476",
    "32ce14b197492c2b390a65e149c7f2a18494d2ece99393c1315d18adf57cd056",
]


def records(src, number):
    f = src / f"10439_2015_1313_MOESM{number}_ESM.xlsx"
    check(f, HASH[number - 1])
    book = openpyxl.load_workbook(f, read_only=True, data_only=True)
    group = None
    for r in book.active.values:
        if isinstance(r[0], str):
            group = r[0].split(" (")[0]
        if isinstance(r[0], int) or r[1] == "Liver (arterial)":
            yield group, r
    book.close()


# Table 2, Eq. 3, in cgs. Head/neck and portal use systemic laws.
LAW = {
    "Systemic Arteries": (3.0, -9, 33.7),
    "Systemic Veins": (0.60, -5, 2.8),
    "Pulmonary Arteries": (1.30, -7, 12.2),
    "Pulmonary Veins": (0.29, -5, 2.1),
    "Coronary Arteries": (20.0, -22.5, 86.5),
    "Coronary Veins": (4.44, -22.5, 19.2),
}


def properties(group, A):
    group = group.replace("Head/Neck", "Systemic").replace("Portal", "Systemic")
    k1, k2, k3 = LAW[group]
    r = np.sqrt(A / np.pi)
    c = np.sqrt(2 / (3 * 1.06) * (k1 * 1e6 * np.exp(k2 * r) + k3 * 1e4))
    # Eh = 3 rho D c^2 / 4, dyn/cm to N/m
    return c, 1.5 * 1.06 * r * c**2 * 1e-3


def run(src, exe, out):
    segments = {}
    beds = {}
    sides = ["Pulmonary Arteries", "Pulmonary Veins"]
    compliance = {
        g: {"tubes": 0.0, "beds": 0.0, "table3": t} for g, t in zip(sides, [6.7, 15.8])
    }
    speed = {g: [] for g in sides}
    out.mkdir()
    with (out / "segments.csv").open("w") as file:
        w = csv.writer(file)
        w.writerow(
            [
                "id",
                "group",
                "name",
                "label",
                "parallel",
                "length_m",
                "r_in_m",
                "r_out_m",
                "from",
                "to",
                "c_in_m_s",
                "c_out_m_s",
                "Eh_in_N_m",
                "Eh_out_N_m",
            ]
        )
        for group, r in records(src, 1):
            i, name, key, L, A, B, start, end = r[:8]
            if min(L, A, B) <= 0 or key in segments:
                raise ValueError(key)
            factor = re.search(r"\[x(\d+)\]", name)
            count = int(factor[1]) if factor else 1
            c0, eh0 = properties(group, A)
            c1, eh1 = properties(group, B)
            if group in sides:
                speed[group].append(c0)
                compliance[group]["tubes"] += L * A * 10 * MM / (1.06 * c0**2)
            w.writerow(
                [
                    i,
                    group,
                    name,
                    key,
                    count,
                    L * 0.01,
                    0.01 * np.sqrt(A / np.pi),
                    0.01 * np.sqrt(B / np.pi),
                    start,
                    end,
                    c0 * 0.01,
                    c1 * 0.01,
                    eh0,
                    eh1,
                ]
            )
            segments[key] = (i, L, A, B, start, end, count)
    with (out / "beds.csv").open("w") as file:
        w = csv.writer(file)
        w.writerow(
            ["id", "group", "name", "label", "R_mmHg_s_ml", "Ca_ml_mmHg", "Cv_ml_mmHg"]
        )
        for group, r in records(src, 2):
            i, name, key, R, C, D = r[:6]
            if min(R, C) <= 0 or (i is not None and D <= 0):
                raise ValueError(name)
            w.writerow([i, group, name, key, R, C, D])
            if i is not None:
                beds[i] = (key, R)
                if i >= 28:
                    for g, value in zip(sides, [C, D]):
                        compliance[g]["beds"] += value
    for g in sides:
        z = compliance[g]
        z["total"] = z["tubes"] + z["beds"]
        z["speed_cm_s"] = [min(speed[g]), max(speed[g])]
    if sorted(v[0] for v in segments.values()) != list(range(1, 397)) or sorted(
        beds
    ) != list(range(1, 57)):
        raise ValueError("supplement IDs")
    # The pulmonary valve and RVOT are upstream of the main PA.
    # Each arterial label denotes its distal node, venous its proximal.
    edges = []
    arterial, venous = {}, {}
    for key, (i, L, A, B, start, end, _) in segments.items():
        if i < 286:
            continue
        for field, other in [(start, 5), (end, 4)]:
            for z in field.split(", "):
                if (
                    z in segments
                    and z != "RVot"
                    and key not in segments[z][other].split(", ")
                ):
                    raise ValueError((key, z))
        if i <= 342:
            a, b = ("source" if i == 286 else start), key
            if end.startswith("VB:"):
                arterial[end[3:]] = key
        else:
            a, b = key, end
            if start.startswith("VB:"):
                venous[start[3:]] = key
        # Eq T2 at rest. Density cancels when converting acceleration to pressure gradient.
        if abs(A - B) > 1e-9:
            raise ValueError(key)
        edges.append((key, a, b, 22 * np.pi * 0.035 * L / A**2 / (10 * MM)))
    if len(arterial) != 29 or arterial.keys() != venous.keys():
        raise ValueError("pulmonary bed mapping")
    for i in range(28, 57):
        k, R = beds[i]
        edges.append(("VB:" + k, arterial[k], venous[k], R))
    labels = ["source", "LeftAtrium"] + [
        k for k, *_ in edges if not k.startswith("VB:")
    ]
    n = len(labels)
    m = len(edges)
    stream = io.StringIO()
    print(n, m, 2, file=stream)
    incidence = np.zeros((n, m))
    for j, (_, a, b, _) in enumerate(edges):
        u, v = labels.index(a), labels.index(b)
        print(u, v, file=stream)
        incidence[u, j] = 1
        incidence[v, j] = -1
    print(0, 1, 1, 0, file=stream)
    R = np.array([r for *_, r in edges])
    print(*R, file=stream)
    raw = subprocess.check_output([exe.resolve()], input=stream.getvalue(), text=True)
    x = np.fromstring(raw, sep=" ")
    p, q = x[:n], x[n:]
    y = (incidence / R) @ incidence.T
    ref = np.r_[1.0, 0.0, np.linalg.solve(y[2:, 2:], -y[2:, 0])]
    err = max(abs(ref - p))
    balance = incidence @ q
    if (
        not np.isfinite(x).all()
        or max(
            err,
            max(abs(incidence.T @ p - R * q)),
            max(abs(balance[2:])),
            abs(balance[0] + balance[1]),
        )
        > 1e-8
    ):
        raise ValueError("pulmonary network failed")
    with (out / "pulmonary.csv").open("w") as f:
        w = csv.writer(f)
        w.writerow(["key", "from", "to", "R_mmHg_s_ml", "flow_at_1mmHg_ml_s"])
        for e, flow in zip(edges, q):
            w.writerow([*e, flow])
    result = {
        "compliance_ml_mmHg": compliance,
        "segments": len(segments),
        "expanded": sum(s[-1] for s in segments.values()),
        "numbered_beds": len(beds),
        "pulmonary_beds": len(arterial),
        "pulmonary_segments": m - len(arterial),
        "DC_mmHg_s_ml": 1 / balance[0],
        "table6_PVR": 0.06,
        "pressure_error_mmHg": err,
        "max_residual_ml_s": max(abs(balance[2:])),
        "scope": "fixed reference beds, MPA to LA, no characteristic couplers or pulsatility",
    }
    (out / "comparison.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    print(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("src", "exe", "out"):
        parser.add_argument(key, type=Path)
    run(**vars(parser.parse_args()))
