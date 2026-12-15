"""Prepare a self-driven 396-segment time-domain experiment, cgs, mmHg, mL.
No Figure 4 data, pressure or flow traces are used for initialization or drive.
"""

import argparse
import csv
import itertools
import json
import math
from pathlib import Path

import numpy as np
from cases import read
from mynard_wave import graph


def reference(group):
    if "Pulmonary" in group:
        return 11.0 if "Arteries" in group else 10.0
    if "Portal" in group:
        return 8.5
    return 80.0 if "Arteries" in group else 5.0


def prepare(folder, out, dx=0.02):
    if not 0.002 <= dx <= 0.2:
        raise ValueError("spacing")
    out.mkdir()
    seg, _, _, _, _, _, _, _, _, _ = graph(folder, out)
    links = read(out / "links.csv")
    records = read(out / "nodes.csv")
    nodes = []
    edges = []
    sites = []
    layers = []

    def node(name, p=0, c=0):
        nodes.append([name, p, c])
        return len(nodes) - 1

    def edge(a, b, kind, *x):
        if a == b:
            raise ValueError("self loop")
        edges.append([a, b, kind, *x])
        return len(edges) - 1

    ids = {
        int(r["node"]): node(r["name"], 0, float(r["C_ml_mmHg"]))
        for r in records
        if not r["name"].endswith("@mid")
    }
    if [v[0] for v in nodes[:4]] != [
        "RightAtrium",
        "LeftAtrium",
        "Left Ventricle",
        "Right Ventricle",
    ]:
        raise ValueError("chamber order")
    tap = {}
    cells = []
    # Output valve lies between the ventricular outflow tract and the root.
    heart = [None] * 4
    for r in links[:396]:
        k = r["label"]
        v = seg[k]
        a, b = ids[int(r["n1"])], ids[int(r["n2"])]
        if k in ["LVot", "RVot"]:
            gate = node(k + "-gate")
            j = 2 if k == "LVot" else 3
            heart[j] = edge(gate, b, 4, j)
            b = gate
        count = int(v["parallel"])
        length = float(v["length_m"])
        nc = max(1, math.ceil(length / dx))
        if nc % 2 == 0:
            nc += 1
        group = v["group"]
        p0 = reference(group)
        chain = [a]
        for j in range(nc):
            f = (j + 0.5) / nc

            def interp(field, v=v, f=f):
                return (1 - f) * float(v[field[0]]) + f * float(v[field[1]])

            radius = interp(["r_in_m", "r_out_m"]) * 100
            c = interp(["c_in_m_s", "c_out_m_s"]) * 100
            wall = (
                400 + 100 / (2 * radius)
                if "Arteries" in group and "Pulmonary" not in group
                else 200.0
            )
            m = node(f"{k}#{j}", p0)
            chain.append(m)
            cells.append(
                [m, length * 100 / nc, math.pi * radius**2, count, c, p0, wall]
            )
        chain.append(b)
        start = len(edges)
        for i, j in itertools.pairwise(chain):
            edge(i, j, 0)
        h = nc // 2
        sites.append([k, chain[h + 1], start + h, start + h + 1, count, nc])
    heart[0] = edge(0, 3, 4, 0)
    heart[1] = edge(1, 2, 4, 1)
    # Solve the resistive pressure divider with the 1D endpoints fixed to P0.
    endpoints = {}
    for r in links[396:]:
        a, b = ids[int(r["n1"])], ids[int(r["n2"])]
        z = float(r["R_mmHg_s_ml"])
        if r["type"] == "Z":
            k, side = r["label"].split("->")[0].split("@")
            endpoints[a] = reference(seg[k]["group"])
            if side == "from":
                edge(b, a, 1, z)
            else:
                edge(a, b, 1, z)
        else:
            tap[a, b] = z
    bed = sorted({i for pair in tap for i in pair})
    g = np.zeros((len(bed), len(bed)))
    rhs = np.zeros(len(bed))
    for (a, b), z in tap.items():
        i, j = bed.index(a), bed.index(b)
        g[i, i] += 1 / z
        g[j, j] += 1 / z
        g[i, j] -= 1 / z
        g[j, i] -= 1 / z
    for a, b, t, *v in edges:
        if t == 1:
            if b in endpoints:
                a, b = b, a
            i = bed.index(b)
            g[i, i] += 1 / v[0]
            rhs[i] += endpoints[a] / v[0]
    for i, p in zip(bed, np.linalg.solve(g, rhs)):
        nodes[i][1] = float(p)
    tab = read(folder / "beds.csv")
    for (a, b), R in tap.items():
        name = nodes[a][0].split("@")[0]
        if "myo" not in name:
            edge(a, b, 2, R, nodes[a][1])
            continue
        region = name.rstrip("1234")
        group = ["LVmyo", "RVmyo", "Septalmyo"].index(region)
        rows = [x for x in tab if x["label"] == region]
        if len(rows) != 3:
            raise ValueError("layers")
        # The linear scaffold used the three reference resistances in parallel.
        # Recover its territory weight, preserving conductance and compliance.
        wt = 1 / (R * sum(1 / float(x["R_mmHg_s_ml"]) for x in rows))
        for i in (a, b):
            nodes[i][2] *= 0.1
        for j, x in enumerate(rows):
            total = float(x["R_mmHg_s_ml"]) / wt
            c1, c2 = [wt * float(x[f]) for f in ["Ca_ml_mmHg", "Cv_ml_mmHg"]]
            u = node(
                name + f"/{j}/1",
                (1 - 1.2 / 2.7) * nodes[a][1] + 1.2 / 2.7 * nodes[b][1],
                c1,
            )
            v = node(
                name + f"/{j}/2",
                0.5 / 2.7 * nodes[a][1] + (1 - 0.5 / 2.7) * nodes[b][1],
                c2,
            )
            # Infer layer volumes from the mass-specific C and V in Mynard 2014.
            idx = len(layers)
            layers.append(
                [u, v, group, (1 + 2 * j) / 6, 2.5 * c1 / 0.013, 8 * c2 / 0.254, wt]
            )
            for l, r, mult, pos in [(a, u, 1.2, 0), (u, v, 1.0, 1), (v, b, 0.5, 2)]:
                edge(l, r, 3, total * mult / 2.7, idx, pos)
    if len(layers) != 24 or len(sites) != 396 or sum(s[4] for s in sites) != 436:
        raise ValueError("extent")
    # Ensure no isolated or disconnected pressure unknowns.
    adj = [set() for _ in nodes]
    for a, b, *_ in edges:
        adj[a].add(b)
        adj[b].add(a)
    seen = {0}
    queue = [0]
    for i in queue:
        for j in adj[i] - seen:
            queue.append(j)
            seen.add(j)
    if len(seen) != len(nodes) or min(map(len, adj)) < 2:
        raise ValueError("incomplete circulation")
    with (out / "network.dat").open("x") as f:
        print(len(nodes), len(edges), len(cells), len(layers), len(sites), file=f)
        for name, p, c in nodes:
            print(p, c, file=f)
        for pack in [edges, cells, layers, sites]:
            for row in pack:
                print(*row, file=f)
        print(*heart, file=f)
    with (out / "dofs.csv").open("x") as f:
        w = csv.writer(f)
        w.writerow(["id", "label", "initial_pressure", "compliance"])
        for i, row in enumerate(nodes):
            w.writerow([i, *row])
    # The inherited links.csv uses the frequency model's numbering.
    # These files describe the actual time-domain discretization.
    for name, header, values in [
        ("edges", "id a b kind parameter1 parameter2 parameter3", edges),
        ("layers", "id node1 node2 region depth V1_ml V2_ml territory_weight", layers),
        ("cells", "id node dx_cm A0_cm2 copies c0_cm_s P0_mmHg eta_g_s", cells),
    ]:
        with (out / (name + ".csv")).open("x") as f:
            w = csv.writer(f)
            w.writerow(header.split())
            for i, row in enumerate(values):
                w.writerow([i, *row, *([""] * (len(header.split()) - 1 - len(row)))])
    obj = {
        "nodes": len(nodes),
        "cells": len(cells),
        "links": len(edges),
        "layers": len(layers),
        "dx_m": dx,
        "valves": heart,
        "sites": sites,
    }
    (out / "topology.json").write_text(json.dumps(obj, indent=2))
    print({k: v for k, v in obj.items() if k != "sites"})


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ("folder", "out"):
        p.add_argument(k, type=Path)
    p.add_argument("--dx", type=float, default=0.02)
    prepare(**vars(p.parse_args()))
