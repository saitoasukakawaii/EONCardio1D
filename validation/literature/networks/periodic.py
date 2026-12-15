"""Distributed linearized ADAN frequency response. No fitted pressure offset."""

import argparse
import csv
import io
import json
import math
import subprocess
from pathlib import Path

import numpy as np
import yaml
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from cases import read, MM


def tubes(cfg, src, full):
    rows = []
    if full:
        by_label = {
            x["vessel_name"]: x for x in read(src / "ADAVN2023/arteries_SI.csv")
        }
    for v in cfg["network"]:
        if full:
            x = by_label[v["label"]]
            # Linearize Eq. 3 at A0, keeping the derivative of 1/A.
            ends = [1, 2] if int(x["first_node"]) + 1 == v["sn"] else [2, 1]
            h = [float(x[f"h{j}_m"]) for j in ends]
            e = [
                float(x[f"Ee{j}_Pa"])
                + float(x[f"Ec{j}_Pa"])
                * (1 / (1 + math.exp(5)) - 0.1 * math.log1p(math.exp(-5)))
                for j in ends
            ]
            k = [float(x[f"Km{j}_Pa_s"]) for j in ends]
            mu = float(x["mu_Pa_s"])
        else:
            h, e, k = [v["h0"]] * 2, [v["E"] * 4 / 3] * 2, [0.0] * 2
            mu = cfg["blood"]["mu"]
        rows.append([v["L"], v["Rp"], v["Rd"], *h, *e, *k, mu])
    return np.array(rows)


def admittance(exe, rows, loads, rho, period, harmonics, divisions):
    stream = io.StringIO()
    n, m = len(rows), len(loads)
    print(n, m, harmonics, divisions, rho, period, file=stream)
    np.savetxt(stream, rows)
    np.savetxt(stream, loads)
    out = subprocess.run(
        [exe.resolve()],
        input=stream.getvalue().encode(),
        capture_output=True,
        check=True,
    )
    raw = np.fromstring(out.stdout.decode(), sep=" ").reshape(
        harmonics + 1, n + m, 3, 2
    )
    if not np.isfinite(raw).all():
        raise ValueError("nonfinite admittance")
    return raw[..., 0] + 1j * raw[..., 1]


def solve(edges, terminals, root, matrices):
    a, b = edges.T
    n = edges.max() + 1
    index = (np.r_[a, a, b, b, terminals], np.r_[a, b, a, b, terminals])
    forcing = np.zeros(n)
    forcing[root] = 1
    pressure, flow, outflow = [], [], []
    error = 0.0
    for matrix in matrices:
        u, v, w = matrix[: len(a)].T
        load = matrix[len(a) :, 0]
        y = coo_matrix((np.r_[u, v, v, w, load], index), shape=(n, n)).tocsc()
        p = spsolve(y, forcing)
        qa, qb = u * p[a] + v * p[b], v * p[a] + w * p[b]
        ext = p[terminals] * load
        residual = -forcing.astype(complex)
        for nodes, q in [(a, qa), (b, qb), (terminals, ext)]:
            np.add.at(residual, nodes, q)
        if not np.isfinite(p).all() or p[root].real <= 0:
            raise ValueError("nonpassive or singular response")
        error = max(error, float(max(abs(residual))))
        pressure.append(p)
        flow.append(qa)
        outflow.append(ext)
    if error > 1e-7 or abs(sum(outflow[0]) - 1) > 1e-7:
        raise ValueError("junction/DC balance")
    return np.array(pressure), np.array(flow), np.array(outflow), error


def run(src, case, exe, output, pmr=None, harmonics=40, divisions=8):
    meta = json.loads((case / "scope.json").read_text())
    full = meta["case"] == "adan4041"
    if meta["case"] not in ("adan4041", "adan86", "adan218") or full == bool(pmr):
        raise ValueError("need PMR trace for 86/218 only")
    spec, cfg = [
        yaml.load(
            (case / (name + ".yaml")).read_text(),
            Loader=getattr(yaml, "CSafeLoader", yaml.SafeLoader),
        )
        for name in ["case", "network"]
    ]
    vs = cfg["network"]
    edges = np.array([[v["sn"], v["tn"]] for v in vs]) - 1
    (root,) = [v["sn"] - 1 for v in vs if "inlet" in v]
    idx = np.array([v["node"] - 1 for v in spec["loads"]])
    loads = [[v["Rp"], v["Rd"], v["C"]] for v in spec["loads"]]
    if any(v["Pout"] != 0 for v in spec["loads"]) or cfg["solver"]["Period"] != 1.0:
        raise ValueError("expects zero outlet datum and one second")
    if not 1 <= harmonics <= 100 or not 1 <= divisions <= 64:
        raise ValueError("resolution")
    t = np.arange(1024) / 1024
    if full:
        inlet = np.loadtxt(case / "inflow.dat")
        q = np.interp(t, inlet[:, 0], inlet[:, 1])
        driver = "prescribed Boileau B6 flow; not original ADAVN heart"
    else:
        stats = json.loads((pmr / "stats.json").read_text())
        if stats["states"] != (319 if meta["case"] == "adan86" else 714):
            raise ValueError("wrong PMR trace")
        if (
            meta["case"] == "adan86"
            and not stats["restored_lv"]
            and stats["mean_aortic_ml_s"] != 0
        ):
            raise ValueError("inconsistent original ADAN86 reference")
        trace = np.loadtxt(pmr / "cvode.csv", skiprows=1, delimiter=",")
        tail = trace[trace[:, 0] >= trace[-1, 0] - 1]
        q = np.interp(t, tail[:, 0] - tail[0, 0], tail[:, 2])
        ref = np.interp(t, tail[:, 0] - tail[0, 0], tail[:, 1]) / MM
        driver = (
            "PMR last second, restored LV"
            if stats["restored_lv"]
            else "PMR last second"
        )
    mats = admittance(
        exe,
        tubes(cfg, src, full),
        loads,
        cfg["blood"]["rho"],
        1.0,
        harmonics,
        divisions,
    )
    p, f, o, err = solve(edges, idx, root, mats)
    qhat = np.fft.rfft(q)[: harmonics + 1] / len(t)

    def wave(x):
        return np.fft.irfft(x * qhat, n=len(t)) * len(t)

    pressure = wave(p[:, root]) / MM
    summary = dict(
        case=meta["case"],
        driver=driver,
        harmonics=harmonics,
        subdivisions=divisions,
        scope="linearized periodic 1D / RCR",
        paper_qualified=False,
        max_unit_flow_residual=err,
        segments=len(vs),
        nodes=p.shape[1],
        loads=len(idx),
        mean_flow_ml_s=float(qhat[0].real * 1e6),
        outlet_mean_flow_ml_s=float((o[0] * qhat[0]).real.sum() * 1e6),
        pressure_mmHg=dict(
            mean=float(pressure.mean()),
            minimum=float(pressure.min()),
            maximum=float(pressure.max()),
        ),
    )
    columns = [t, q * 1e6, wave(np.ones_like(qhat)) * 1e6, pressure]
    header = "time_s,input_ml_s,truncated_ml_s,root_mmHg"
    if not full:
        summary.update(
            reference_mean_mmHg=float(ref.mean()),
            rmse_mmHg=float(np.mean((pressure - ref) ** 2) ** 0.5),
            zero_drive=bool(np.max(abs(q)) == 0),
        )
        columns.append(ref)
        header += ",pmr_root_mmHg"
    output.mkdir(exist_ok=False, parents=True)
    np.savetxt(
        output / "root.csv",
        np.column_stack(columns),
        delimiter=",",
        header=header,
        comments="",
    )
    np.savez_compressed(
        output / "spectra.npz",
        node_p_pa=p * qhat[:, None],
        segment_q_prox_m3_s=f * qhat[:, None],
        load_q_m3_s=o * qhat[:, None],
        load_nodes=idx + 1,
        segment_nodes=edges + 1,
    )
    with (output / "segments.csv").open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(
            ["label", "sn", "tn", "mean_prox_mmHg", "mean_dist_mmHg", "mean_flow_ml_s"]
        )
        for j, v in enumerate(vs):
            a, b = edges[j]
            writer.writerow(
                [
                    v["label"],
                    int(a + 1),
                    int(b + 1),
                    p[0, a].real * qhat[0].real / MM,
                    p[0, b].real * qhat[0].real / MM,
                    f[0, j].real * qhat[0].real * 1e6,
                ]
            )
    (output / "comparison.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )
    print(summary)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ["src", "case", "exe", "output"]:
        cli.add_argument(name, type=Path)
    cli.add_argument("--pmr", type=Path)
    cli.add_argument("--harmonics", type=int, default=40)
    cli.add_argument("--divisions", type=int, default=8)
    run(**vars(cli.parse_args()))
