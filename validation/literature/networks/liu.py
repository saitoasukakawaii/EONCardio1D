"""Liu WithCAM (67610c4e) replay with EONCardio0D. Use author's two pinned MATs."""

import argparse
import hashlib
import json
import subprocess
from pathlib import Path

import h5py
import numpy as np
from scipy.io import loadmat

LABELS = [
    "RICA",
    "LICA",
    "RVA",
    "LVA",
    "RACA2",
    "LACA2",
    "RMCA2",
    "LMCA2",
    "RPCA2",
    "LPCA2",
]
# initialize_model.m, published experimental means. Normalize sources and sinks separately.
EXPERIMENT = [
    [36, 36, 14, 15, 11, 12, 21, 21, 8, 8],
    [40, 37, 10, 13, 10, 13, 21, 19, 8, 8],
    [27, 45, 14, 14, 0, 19, 22, 22, 7, 7],
]
HASHES = {
    "GeometryData.mat": "7601216d6d95d0f9171e7cd33539f2746f90ad6fc4778b870e6517f05631fbf6",
    "model_params.mat": "4777fc90b2d7b0ea2c9fc003d4180fb4e349ee3258f79e9449712e9b10b07d99",
}


def percentages(q):
    q = np.abs(np.array(q, dtype=float))
    return np.r_[100 * q[:4] / sum(q[:4]), 100 * q[4:] / sum(q[4:])]


def without_cam(b, case, obs):
    """Author's postprocessed split ratios; this is not a second PDE solve."""
    q = b.copy()
    if case == 1:

        def share(name, other):
            return b[name] / (b[name] + b[other])

        q["RPCA2"] = 0.0
        q["LPCA2"] = b["BA"] * share("LPCA2", "LPCOA")
        q["RMCA2"] = b["RICA"] * share("RMCA2", "RACA1")
        r_aca = b["RICA"] * share("RACA1", "RMCA2")
        q["RACA2"] = r_aca * share("RACA2", "ACOA")
        l_mca = b["LICA"] + b["BA"] * share("LPCOA", "LPCA2")
        q["LMCA2"] = l_mca * share("LMCA2", "LACA1")
        q["LACA2"] = l_mca * share("LACA1", "LMCA2") + r_aca * share("ACOA", "RACA2")
    elif case == 2:
        q["RACA1"] = 0.0
        q["RMCA2"] = b["RMCA1"]
    return percentages([q[name] for name in obs])


def run(root, exe, out):
    for name, digest in HASHES.items():
        if hashlib.sha256((root / name).read_bytes()).hexdigest() != digest:
            raise ValueError("Unexpected Liu source: " + name)
    data = loadmat(root / "GeometryData.mat", simplify_cells=True)
    lines = data["Linedata"]
    names = [str(v["ScanIPname"]).strip() for v in lines]
    ids = [names.index(s) for s in LABELS]
    starts, ends = data["startNodes"], data["endNodes"]
    # Zero based extra nodes: aorta, heart, arm, body.
    edges = (
        np.array(
            [v["Endpoints"] for v in lines]
            + [[119, i] for i in starts]
            + [[120, 119], [119, 121], [119, 122]],
            dtype=int,
        )
        - 1
    )
    if len(edges) != 137 or len(set(map(tuple, np.sort(edges, axis=1)))) != 137:
        raise ValueError("unexpected line topology")
    fixed = np.r_[119, ends - 1, 120, 121].astype(int)
    terminal = []
    for s in LABELS[4:]:
        nodes = data["CowData"][s]["endnode"]
        terminal.append(
            np.flatnonzero(
                np.isin(edges[:130], nodes).any(1) & np.isin(edges[:130], ends).any(1)
            )
        )
    out.mkdir(parents=True, exist_ok=False)
    with (
        h5py.File(root / "model_params.mat") as f,
        subprocess.Popen(
            [str(exe.resolve())],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            text=True,
        ) as native,
    ):
        cal = f["cal"]

        def par(key):
            return cal[key][:].T.squeeze()

        pin = data["Pinlet"][::10, 1] * par("alpha")
        inlet = float(np.mean(pin))

        # Unit response is exact for a frozen linear resistive circuit.
        def send(values):
            print(*values, file=native.stdin, flush=True)

        send([122, len(edges), len(fixed)])
        send(edges.ravel())
        for i in fixed:
            send([i, int(i == 119)])
        base = np.array(
            [
                np.linalg.norm(np.diff(v["space"], axis=0), axis=1).sum()
                / np.mean(v["Radius"]) ** 4
                * par("C_R")
                for v in lines
            ]
        )
        values = []
        for c, condition in enumerate(["baseline", "PCA", "ACA"]):
            r = np.r_[
                base, par("R_up")[:, c], par("R_aorta"), par("R_arm"), par("R_body")
            ]
            if c:
                r[[0, 23, 20][c]] *= 1e8
            cell = f[
                cal["A_cells"][c, 0]
                if cal["A_cells"].shape[0] == 3
                else cal["A_cells"][0, c]
            ]
            reff = np.array(
                [
                    np.mean(np.sum(dx / f[ref][:] ** 2, axis=1)) * np.pi**2 * par("C_R")
                    for dx, ref in zip(par("dx_cells"), cell[:].ravel())
                ]
            )
            if len(reff) != 130 or not np.all(np.isfinite(reff) & (reff > 0)):
                raise ValueError("invalid cell resistance")

            def solve():
                rr = r.copy()
                for group, factor in zip(terminal, factors):
                    rr[group] = r[group] * factor
                send(rr)
                state = np.fromstring(native.stdout.readline(), sep=" ")
                if state.shape != (259,) or not np.isfinite(state).all():
                    raise RuntimeError("incomplete native solution")
                return state[:122] * inlet, state[122:] * inlet, rr

            # Author reuses the same A_1D and Q_1D in each outer cycle.
            # Its outer objective is identically zero on cycle 2.
            iterations = []
            for outer in range(2):
                if outer:
                    r[:130] = 0.5 * (r[:130] + reff)
                factors = np.ones(6)
                volume = np.ones(6)
                prev = par("P1_bar").copy()
                qb = par("q_bar")
                history = []
                p, q, rr = solve()
                for k in range(1, 501):
                    for j in [0, 2, 3, 4, 5]:
                        flow = abs(q[ids[j + 4]])
                        change = (flow - qb[j]) / qb[j]
                        dc = par("dCa_plus" if flow <= qb[j] else "dCa_minus")[j]
                        ca = par("Ca_bar")[j] - 0.5 * dc * np.tanh(
                            2 * par("Gq")[j, c] * change / dc
                        )
                        newp = abs(p[int(par("upstream_nodes")[j]) - 1])
                        volume[j] = np.clip(
                            volume[j] + ca * (newp - prev[j]) / par("Rsa_bar")[j],
                            0.2,
                            5.0,
                        )
                        prev[j] = newp
                        factors[j] = np.clip(
                            0.7 * factors[j] + 0.3 / volume[j] ** 2, 0.05, 20
                        )
                        # solve_CAM_iteration.m updates index 2 at every substep.
                        factors[1] = factors[j]
                        p, q, rr = solve()
                    current = np.array([np.abs(q[g]).mean() for g in terminal])
                    if k > 7 and max(abs(current - history[-7])) < 0.005 * qb.mean():
                        break
                    history.append(current)
                else:
                    raise RuntimeError("CAM iteration did not converge")
                iterations.append(k)
            # Independent Kirchhoff solution at the final load.
            b = np.eye(122)[edges[:, 0]] - np.eye(122)[edges[:, 1]]
            g = b.T @ (b / rr[:, None])
            free = np.setdiff1d(np.arange(122), fixed)
            check = np.zeros(122)
            check[119] = inlet
            check[free] = np.linalg.solve(g[np.ix_(free, free)], -g[free, 119] * inlet)
            err = float(np.max(abs(p - check)))
            if err > 1e-6 or np.max(abs(b.T[free] @ q)) > 1e-7:
                raise RuntimeError(
                    "independent pressure or junction balance check failed"
                )
            obs = ids.copy()
            if c == 2:
                obs[4:6] = [names.index("RACA1"), names.index("LACA1")]
            exp, sim = percentages(EXPERIMENT[c]), percentages(q[obs])
            if c == 0:
                baseline = {}
                for name, value in zip(
                    names, np.abs(q[:130]) * np.mean(np.abs(pin / inlet))
                ):
                    baseline.setdefault(name.upper(), value)
            no_cam = (
                without_cam(baseline, c, [names[j].upper() for j in obs]) if c else sim
            )
            saved = f[cal["Q_1D"][0, c]][:]
            if saved.shape != (len(pin), 130) or not np.isfinite(saved).all():
                raise ValueError("expected a 201 by 130 reference")
            ref_share = percentages(saved[:, obs].mean(axis=0))
            np.savetxt(
                out / (condition + ".csv"),
                np.c_[pin * 0 + data["Pinlet"][::10, 0], np.outer(pin / inlet, q)],
                delimiter=",",
                header="time," + ",".join("Q" + str(i + 1) for i in range(len(q))),
                comments="",
            )
            values.append(
                dict(
                    condition=condition,
                    labels=[names[j] for j in obs],
                    iterations=iterations,
                    native_pct=sim.tolist(),
                    without_cam_pct=no_cam.tolist(),
                    without_cam_mae_pp=float(np.mean(abs(no_cam - exp))),
                    archived_1d_pct=ref_share.tolist(),
                    cam_vs_archived_1d_mae_pp=float(np.mean(abs(sim - ref_share))),
                    experiment_pct=exp.tolist(),
                    mae_pp=float(np.mean(abs(sim - exp))),
                    max_pressure_difference=err,
                )
            )
        native.stdin.close()
        if native.wait() != 0:
            raise RuntimeError("native process failed")
    (out / "comparison.json").write_text(
        json.dumps(values, indent=2, allow_nan=False) + "\n"
    )
    print([(v["condition"], v["iterations"], v["mae_pp"]) for v in values])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for arg in ("root", "exe", "out"):
        cli.add_argument(arg, type=Path)
    run(**vars(cli.parse_args()))
