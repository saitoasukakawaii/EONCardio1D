"""Compare the PMR arterial equations with distributed EONCardio projections."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from cases import MM
from periodic import admittance
from pmr_network import reference
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


def rms(x):
    return np.sqrt(np.mean(x * x, axis=0))


def hybrid(vs, loads, edges, idx, omega, original):
    """Independent lumped two-ports. Series RL and shunt viscoelastic C.
    pp_type has a midpoint compliance, vv_type two half compliances.
    """
    length, rp, rd, h, _, E = vs[:, :6].T
    r = (rp + rd) / 2
    R = 8 * 0.004 * length * (rp**2 + rp * rd + rd**2) / (3 * np.pi * (rp * rd) ** 3)
    L = 1050 * length / (np.pi * r**2)
    C = 2 * np.pi * r**3 * length / (E * h)
    vv = np.array([x["type"].startswith("vv") for x in original])
    pp = np.array([x["type"] == "pp_type" for x in original])
    terminal = np.flatnonzero([x["type"] == "pp_BC_type" for x in original])
    if not np.array_equal(edges[terminal, 1], idx):
        raise ValueError("terminal order")
    for s in omega:
        z = R + s * L
        y = s * C / (1 + 0.01 * s)
        u = 1 / z
        v = -1 / z
        w = 1 / z + y
        u[vv] += y[vv] / 2
        w[vv] -= y[vv] / 2
        # Half series impedance on each side of the midpoint.
        v[pp] = -1 / (z[pp] * (1 + z[pp] * y[pp] / 4))
        u[pp] = w[pp] = -(1 + z[pp] * y[pp] / 2) * v[pp]
        a, b, c = loads.T
        out = 1 / (a + b / (1 + s * b * c) + s * L[terminal] * 1e-6)
        yield u, v, w, out


def solve(edges, idx, port, drive, back, omega, lumped=False):
    a, b = edges.T
    n = int(edges.max() + 1)
    root = 0
    if not np.array_equal(edges[0], [0, 1]) or edges[1, 0] != 1 or sum(a == 1) != 1:
        raise ValueError("unexpected ascending aorta")
    # In these two CellML models, C2.u_in maps to C0.u (proximal),
    # while C0.v_out still drains the distal half compliance.
    upstream = a.copy()
    if lumped:
        upstream[1] = 0
    ij = (np.r_[a, a, b, b, idx], np.r_[upstream, b, upstream, b, idx])
    pressure = []
    outflow = []
    error = 0.0
    for j, (u, v, w, load) in enumerate(port):
        A = coo_matrix((np.r_[u, v, v, w, load], ij), shape=(n, n)).tocsc()
        rhs = np.zeros(n, complex)
        rhs[root] = drive[j]
        rhs[idx] += load * back[j]
        p = spsolve(A, rhs)
        out = (p[idx] - back[j]) * load
        res = np.zeros(n, complex)
        res[root] = -drive[j]
        np.add.at(res, a, u * p[upstream] + v * p[b])
        np.add.at(res, b, v * p[upstream] + w * p[b])
        np.add.at(res, idx, out)
        error = max(error, max(abs(res)) / abs(drive[0]))
        pressure.append(p[root] / (1 + 0.01 * omega[j]) if lumped else p[root])
        outflow.append(out)
    if (
        not np.isfinite(pressure).all()
        or error > 1e-7
        or abs(sum(outflow[0]) / drive[0] - 1) > 1e-7
    ):
        raise ValueError("junction or DC balance")

    def wave(hat):
        return np.fft.irfft(hat, axis=0, n=1000) * 1000

    return wave(pressure) / MM, wave(outflow) * 1e6, error


def results(p, ref, out, goal):
    diff = p - ref
    split = 100 * (out.mean(0) / out.mean(0).sum() - goal.mean(0) / goal.mean(0).sum())
    return dict(
        mean_mmHg=p.mean(),
        min_mmHg=p.min(),
        max_mmHg=p.max(),
        pressure_rmse_mmHg=rms(diff),
        bias_mmHg=diff.mean(),
        centered_rmse_mmHg=rms(diff - diff.mean()),
        terminal_total_ml_s=out.mean(0).sum(),
        split_tv_pct=abs(split).sum() / 2,
        max_split_error_pp=max(abs(split)),
        terminal_mean_mae_ml_s=np.mean(abs((out - goal).mean(0))),
    )


def run(src, pmr, key, exe, out, harmonics=96, divisions=16):
    rows, states, sinks, q = reference(src, pmr, key)
    if not 1 <= harmonics <= 200 or not 1 <= divisions <= 64:
        raise ValueError("resolution")
    segments = []
    edges = []
    loads = []
    term = []
    idx = []
    for x in rows:
        a, b = int(x["node1_derived"]) - 1, int(x["node2_derived"]) - 1
        edges.append([a, b])
        length, rp, rd, h, E = [
            float(x[k]) for k in ("L_m", "rp_m", "rd_m", "h_mean_radius_m", "E_Pa")
        ]
        segments.append([length, rp, rd, h, h, E, E, 0, 0, 0.004])
        if x["module"] in sinks:
            rt = float(x["R_T_SI"])
            loads.append([rt, 4 * rt, float(x["C_T_SI"])])
            term.append(x["module"])
            idx.append(b)
    vs, edges, loads, idx = map(np.array, (segments, edges, loads, idx))
    if len(set(idx)) != len(sinks):
        raise ValueError("ambiguous terminal")
    ref = states[rows[0]["module"] + ".u_C"][:-1] / MM
    goal = np.stack([states[name + ".v_T"][:-1] for name in term], axis=1) * 1e6
    pv = np.stack([states[sinks[name]][:-1] for name in term], axis=1)
    omega = 2j * np.pi * np.arange(harmonics + 1)
    drive = np.fft.rfft(q[:-1])[: len(omega)] / 1000
    back = np.fft.rfft(pv, axis=0)[: len(omega)] / 1000
    mean = np.zeros_like(back)
    mean[0] = back[0]
    data = dict(t_s=np.arange(1000) / 1000, av_ml_s=q[:-1] * 1e6, pmr_mmHg=ref)
    for group in sorted(set(sinks.values())):
        data[group + "_mmHg"] = states[group][:-1] / MM
    report = dict(
        key=key,
        source="PMR last second, no fit",
        paper_qualified=False,
        harmonics=harmonics,
        divisions=divisions,
        reference_mmHg=ref.mean(),
        inlet_ml_s=data["av_ml_s"].mean(),
        reference_terminal_sum_ml_s=goal.mean(0).sum(),
        models={},
    )
    flow = {"pmr": goal}

    def add(name, port, pressure, lumped=False):
        p, f, err = solve(edges, idx, port, drive, pressure, omega, lumped)
        data[name + "_mmHg"] = p
        flow[name] = f
        report["models"][name] = dict(
            **results(p, ref, f, goal),
            relative_balance=err,
            terminal_waveform_rmse_ml_s=np.sqrt(np.mean((f - goal) ** 2)),
        )

    def distributed(tubes):
        mats = admittance(exe, tubes, loads, 1050.0, 1.0, harmonics, divisions)
        return [(*m[: len(rows)].T, m[len(rows) :, 0]) for m in mats]

    elastic = vs.copy()
    elastic[:, 5:7] *= 4 / 3
    ports = distributed(elastic)
    add("zero", ports, mean * 0)
    add("mean", ports, mean)
    add("dynamic", ports, back)
    add("elastic_matched", distributed(vs), back)
    wall = vs.copy()
    wall[:, 7:9] = 0.01 * wall[:, 5:7]
    add("wall", distributed(wall), back)
    add("lumped", hybrid(vs, loads, edges, idx, omega, rows), back, True)
    if key == "86":
        dense = np.loadtxt(pmr / "dense.csv", skiprows=1, delimiter=",")
        if (
            dense.shape != (10001, 4)
            or not np.allclose(
                dense[:, 0], np.linspace(19, 20, 10001), rtol=0, atol=1e-12
            )
            or not np.allclose(dense[::10, 2], q, atol=1e-12)
        ):
            raise ValueError("dense PMR sampling")
        drive = np.fft.rfft(dense[:-1, 2])[: len(omega)] / 10000
        report["dense_inlet_ml_s"] = drive[0].real * 1e6
        add("lumped_dense", hybrid(vs, loads, edges, idx, omega, rows), back, True)
    out.mkdir()
    np.savetxt(
        out / "root.csv",
        np.column_stack(list(data.values())),
        header=",".join(data),
        comments="",
        delimiter=",",
    )
    np.savez_compressed(out / "terminal_ml_s.npz", labels=term, **flow)
    with (out / "terminals.csv").open("w") as f:
        w = csv.writer(f)
        w.writerow(["module", "node", "group", *flow.keys()])
        for j, name in enumerate(term):
            w.writerow(
                [
                    name,
                    idx[j] + 1,
                    sinks[name],
                    *[x[:, j].mean() for x in flow.values()],
                ]
            )
    (out / "comparison.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )
    print(
        key,
        {
            k: round(float(v["pressure_rmse_mmHg"]), 5)
            for k, v in report["models"].items()
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for k in ["src", "pmr", "exe", "out"]:
        parser.add_argument(k, type=Path)
    parser.add_argument("--key", choices=["86", "218"], default="86")
    parser.add_argument("--harmonics", type=int, default=96)
    parser.add_argument("--divisions", type=int, default=16)
    run(**vars(parser.parse_args()))
