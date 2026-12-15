"""Independent SI reconstruction of 319 hemodynamic states of ADV.

Assemble from the table, without libCellML code generation or reference
waveforms. The 103 passive transport states have no hemodynamic feedback.
"""

import argparse
from pathlib import Path

import numpy as np
from pmr_loop import model
from scipy.sparse import csr_matrix
from sksundae.cvode import CVODE


def assemble(src):
    rows, core = model(src)
    names = []

    def ids(keys):
        start = len(names)
        names.extend(keys)
        return np.arange(start, len(names))

    V = ids(["Heart.q_" + s for s in ("ra", "rv", "la", "lv")])
    labels = [
        "pas",
        "pat",
        "par",
        "pcp",
        "pvn",
        "svl",
        "svn",
        "svc",
        "ivl",
        "ivn",
        "ivc",
    ]

    def channels(key):
        return ids(
            [
                ("Pulmonary." if i < 5 else "Systemic.") + key + "_" + x
                for i, x in enumerate(labels)
            ]
        )

    p = channels("u")
    q = channels("v")
    nt = [r for r in rows if r["R_T_SI"]]
    nm = [r["module"] for r in rows]
    sink = [r["module"] for r in nt]
    uc = ids([nm[0] + ".u_C", nm[0] + ".u_C_d"] + [s + ".u_C" for s in nm[1:]])
    v = ids([s + ".v" for s in nm])
    vt = ids([s + ".v_T" for s in sink])
    ut = ids([s + ".u_T" for s in sink])
    n = len(names)
    if n != 319 or len(set(names)) != 319:
        raise ValueError("dimensions")
    y0 = np.zeros(n)
    A = np.zeros((n, n + 6))
    X = np.eye(n + 6)
    tr, pu, mi, av, ra, la = X[n:]
    A[V] = [X[vt].sum(0) - tr, tr - pu, X[q[4]] - mi, mi - av]
    for j, (initial, c, r, L) in enumerate(core["vessels"]):
        y0[p[j]] = initial
        down = la if j == 4 else ra if j in [7, 10] else X[p[j + 1]]
        up = X[q[j - 1]]
        if j == 0:
            up = pu
        if j in [5, 8]:
            up = sum(
                X[vt[k]] for k, s in enumerate(sink) if core["sinks"][s] == int(j == 8)
            )
        A[p[j]] = (up - X[q[j]]) / c
        A[q[j]] = (X[p[j]] - down - r * X[q[j]]) / L
    a, b = np.array(
        [[int(row["node1_derived"]) - 1, int(row["node2_derived"]) - 1] for row in rows]
    ).T
    if not np.array_equal(b, np.arange(1, 104)) or a[1] != 1:
        raise ValueError("node order")
    l, r, s, h, e = np.array(
        [
            [float(row[t]) for t in ["L_m", "rp_m", "rd_m", "h_mean_radius_m", "E_Pa"]]
            for row in rows
        ]
    ).T
    avg = (r + s) / 2
    R = 8 * 0.004 * l * (r**2 + r * s + s**2) / (3 * np.pi * (r * s) ** 3)
    L = 1050 * l / (np.pi * avg**2)
    c = 2 * np.pi * avg**3 * l / (e * h)
    C = np.r_[c[0] / 2, c[0] / 2, c[1:]]
    bal = np.zeros_like(X[uc])
    bal[0] = av
    np.add.at(bal, a, -X[v])
    np.add.at(bal, b, X[v])
    idx = np.array([nm.index(k) for k in sink])
    bal[b[idx]] -= X[vt]
    A[uc] = bal / C[:, None]
    wall = X[uc] + 0.01 * A[uc]
    a = a.copy()
    a[1] = 0  # C2 receives C0.u, although its flow drains C0.u_C_d
    A[v] = (wall[a] - wall[b] - R[:, None] * X[v]) / L[:, None]
    for k, j in enumerate(idx):
        rt = float(rows[j]["R_T_SI"])
        ct = float(rows[j]["C_T_SI"])
        back = p[8 if core["sinks"][nm[j]] else 5]
        A[vt[k]] = (wall[b[j]] - X[back] - X[ut[k]] - rt * X[vt[k]]) / (1.0e-6 * L[j])
        A[ut[k]] = (X[vt[k]] - X[ut[k]] / (4 * rt)) / ct
    y0[V], rest, lo, hi, t1, t2, m1, m2 = np.array(core["chambers"]).T
    delay = np.array([core["onset"], 0] * 2)

    def hill(t):
        x = (t / t1) ** m1
        return x / ((1 + x) * (1 + (t / t2) ** m2))

    scale = (hi - lo) / hill(0.5 * (t1 + t2))
    k = np.array(core["valves"])

    def forcing(t, y):
        pr = (lo + scale * hill((t - delay) % 1)) * (y[:4] - rest)
        dp = pr - [pr[1], y[4], pr[3], y[26]]
        return np.r_[k * np.sqrt(np.maximum(dp, 0)), pr[0], pr[2]]

    pattern = A[:, :n] != 0
    for j, cols in enumerate([[0, 1], [1, 4], [2, 3], [3, 26], [0], [2]]):
        pattern[np.ix_(A[:, n + j] != 0, cols)] = True
    op = csr_matrix(A)
    ext = np.empty(n + 6)

    def rhs(t, y, dy):
        ext[:n] = y
        ext[n:] = forcing(t, y)
        dy[:] = op @ ext

    atol = np.full(n, 1e-11)
    atol[np.r_[uc, ut, p]] = 1e-7
    return names, y0, rhs, forcing, csr_matrix(pattern), atol


def run(src, out):
    names, y0, rhs, forcing, mask, atol = assemble(src)
    grid = np.linspace(0, 20, 20001)
    sol = CVODE(
        rhs,
        method="BDF",
        linsolver="sparse",
        nthreads=1,
        sparsity=mask,
        rtol=1e-6,
        atol=atol,
        max_num_steps=50000,
    ).solve(grid, y0)
    if (
        not sol.success
        or not np.array_equal(sol.t, grid)
        or not np.isfinite(sol.y).all()
    ):
        raise RuntimeError((sol.message, sol.t[-1]))
    av = np.array([forcing(t, y)[3] for t, y in zip(sol.t, sol.y)])
    out.mkdir()
    np.savez_compressed(
        out / "states.npz",
        names=names,
        y=sol.y[-2001:],
        time=grid[-2001:],
        av=av[-2001:],
    )
    np.savetxt(
        out / "root.csv",
        np.c_[grid, sol.y[:, 26], av],
        delimiter=",",
        header="t_s,root_P_Pa,AV_Q_m3_s",
        comments="",
    )
    print(sol.nfev, sol.y[-1, :5], sol.y[-1, 26])


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("src", type=Path)
    p.add_argument("out", type=Path)
    run(**vars(p.parse_args()))
