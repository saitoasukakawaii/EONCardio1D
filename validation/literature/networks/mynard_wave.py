"""Figure 4 driven, linearized 396 segment experiment. SI inside transfer
matrices, mmHg and mL/s in nodal assembly. No heart or valve law here.
"""

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from cases import MM, read
from periodic import admittance
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu

# Preserve explicit, inspectable hypotheses for spelling/label mismatches.
ALIAS = {
    "RVertl": "RVert",
    "LRadI": "LRad",
    "RDICAI": "RDICA(I)",
    "LDICAI": "LDICA(I)",
    "RThigh": "RUpLeg",
    "LThigh": "LUpLeg",
    "Intercostals": "Chest",
    "vRRetroManB": "vRRetroMan",
    "vLRetroManB": "vLRetroMan",
}
RHO = 1060.0
PERIOD = 0.8


def graph(folder, out):
    rows = read(folder / "segments.csv")
    beds = read(folder / "beds.csv")
    if len(rows) != 396 or len(beds) != 57:
        raise ValueError("tables")
    seg = {r["label"]: r for r in rows}
    par = defaultdict(list)
    for r in beds:
        par[r["label"]].append(
            [
                float(r[f]) if r[f] else 0.0
                for f in ("R_mmHg_s_ml", "Ca_ml_mmHg", "Cv_ml_mmHg")
            ]
        )
    parent = {}

    def find(x):
        if parent.setdefault(x, x) != x:
            parent[x] = find(parent[x])
        return parent[x]

    def join(x, y):
        parent[find(x)] = find(y)

    claims = defaultdict(set)
    ports = []
    edits = []
    radii = defaultdict(dict)
    for k, row in seg.items():
        for side in ["from", "to"]:
            node = k + "@" + side
            for token in row[side].split(","):
                raw = token.strip()
                name = ALIAS.get(raw, raw).removeprefix("VB:")
                if raw in ALIAS:
                    edits.append((k, side, raw, name, "alias"))
                if name in [
                    "Left Ventricle",
                    "Right Ventricle",
                    "LeftAtrium",
                    "RightAtrium",
                ]:
                    join(node, name)
                elif name in ["AorticValve", "PulmonaryValve"]:
                    edits.append((k, side, raw, "open", "ideal through connection"))
                elif name in ["vRRetroManA", "vLRetroManA"]:
                    # Already sharing a common outflow into the common facial
                    # vein. Do not connect to the inlet of the anterior branch.
                    edits.append(
                        (
                            k,
                            side,
                            raw,
                            name[:2] + "AntRetroMan@to",
                            "common outflow interpretation",
                        )
                    )
                    join(node, name[:2] + "AntRetroMan@to")
                elif name in seg:
                    u, v = (name, k) if side == "from" else (k, name)
                    claims[u, v].add(side)
                    join(u + "@to", v + "@from")
                else:
                    base = name.rstrip("1234") if "myo" in name else name
                    if base not in par or not base:
                        raise ValueError((k, name))
                    if not raw.startswith("VB:") and raw not in ALIAS:
                        edits.append((k, side, raw, "VB:" + name, "implicit VB"))
                    target = "a" if side == "to" else "v"
                    if name == "Liver" and k == "Hep":
                        target = "art"
                    suffix = "out" if side == "to" else "in"
                    r = float(row["r_" + suffix + "_m"])
                    c = float(row["c_" + suffix + "_m_s"])
                    count = int(row["parallel"])
                    Z = RHO * c / (np.pi * r * r) * 1e-6 / MM / count
                    ports.append((node, name + "@" + target, Z))
                    if "myo" in name and target == "a":
                        radii[base][name] = r
    for (u, v), s in claims.items():
        if len(s) == 1:
            if (u, v) not in [
                ("vRAntRetroMan", "vRComFacial"),
                ("vLAntRetroMan", "vLComFacial"),
            ]:
                raise ValueError(("one-sided", u, v))
            edits.append((u, "to", v, v, "one-sided"))
    with (out / "mapping.csv").open("w") as f:
        w = csv.writer(f)
        w.writerow(["segment", "end", "input", "used", "reason"])
        w.writerows(edits)
    shunt = defaultdict(float)
    loads = []
    for base, pars in par.items():
        if not base:
            continue
        weights = {base: 1.0}
        if base in radii:
            rr = radii[base]
            weights = {
                k: r**-3 / sum(s**-3 for s in rr.values()) for k, r in rr.items()
            }
        for k, w in weights.items():
            # The coronary layers are passive parallel reference beds here.
            R = 1 / sum(1 / x[0] for x in pars) / w
            loads.append((k + "@a", k + "@v", R))
            shunt[k + "@a"] += sum(x[1] for x in pars) * w
            shunt[k + "@v"] += sum(x[2] for x in pars) * w
    R, C, _ = par[""][0]
    shunt["Liver@art"] = C
    loads.append(("Liver@art", "Liver@a", R))
    if {k for _, k, _ in ports} != set(shunt) or len(loads) != 56:
        raise ValueError("bed endpoints")
    labels = {}

    def node(k):
        return labels.setdefault(find(k), len(labels))

    fixed = [node(k) for k in ["RightAtrium", "LeftAtrium"]]
    source = [node(k) for k in ["Left Ventricle", "Right Ventricle"]]
    edges = []
    mid = {}
    tubes = []
    copies = []
    for k, v in seg.items():
        r0, r1 = [float(v["r_" + s + "_m"]) for s in ("in", "out")]
        c0, c1 = [float(v["c_" + s + "_m_s"]) for s in ("in", "out")]
        a, b = node(k + "@from"), node(k + "@to")
        mid[k] = m = node(k + "@mid")
        if a == b:
            raise ValueError("shorted " + k)
        edges.extend([(a, m), (m, b)])
        arterial = "Arteries" in v["group"] and "Pulmonary" not in v["group"]

        def coef(r, c, arterial=arterial):
            # T3: A0*dP/dA = rho*c0^2+s*C/sqrt(A0).
            # h=1 only encodes products for the generic transfer driver.
            visc = (400 + 100 / (200 * r) if arterial else 200) * 0.001
            return 2 * r * RHO * c * c, 2 * visc / np.sqrt(np.pi)

        R = [r0, (r0 + r1) * 0.5, r1]
        C = [c0, (c0 + c1) * 0.5, c1]
        for j in range(2):
            e, d = coef(R[j], C[j])
            f, g = coef(R[j + 1], C[j + 1])
            tubes.append(
                [
                    float(v["length_m"]) / 2,
                    R[j],
                    R[j + 1],
                    1.0,
                    1.0,
                    e,
                    f,
                    d,
                    g,
                    0.0035 * 22 / 8,
                ]
            )
            copies.append(int(v["parallel"]))
    edges.extend((node(a), node(b)) for a, b, _ in ports + loads)
    store = np.zeros(len(labels))
    for k, val in shunt.items():
        store[node(k)] += val
    mid.update(RightAtrium=0, LeftAtrium=1)
    with (out / "links.csv").open("w") as f:
        w = csv.writer(f)
        w.writerow(["label", "n1", "n2", "type", "R_mmHg_s_ml", "count"])
        for k, v in seg.items():
            w.writerow(
                [k, node(k + "@from"), node(k + "@to"), "vessel", "", v["parallel"]]
            )
        for a, b, z in ports + loads:
            w.writerow(
                [
                    a + "->" + b,
                    node(a),
                    node(b),
                    "Z" if (a, b, z) in ports else "bed",
                    z,
                    1,
                ]
            )
    with (out / "nodes.csv").open("w") as f:
        w = csv.writer(f)
        w.writerow(["name", "node", "C_ml_mmHg"])
        for key, i in labels.items():
            w.writerow([key, i, store[i]])
    a, b = np.array(edges).T
    nc, groups = connected_components(
        coo_matrix((np.ones(len(a)), (a, b)), shape=(len(labels),) * 2), directed=False
    )
    if (
        nc != 2
        or not np.array_equal(groups[fixed], groups[source])
        or min(np.bincount(np.r_[a, b])[4:]) < 2
    ):
        raise ValueError("connectivity")
    return seg, source, mid, tubes, np.array(copies), ports, loads, store, a, b


def reference_pressures(seg, ports, loads):
    # Static voltage division with the 1D endpoints clamped to P0,
    # including the arterial and portal inputs to the hepatic bed.
    labels = list(dict.fromkeys(k for a, b, _ in loads for k in (a, b)))
    n = len(labels)
    G = np.zeros((n, n))
    rhs = np.zeros(n)
    for link, dest, z in ports:
        g = seg[link.split("@")[0]]["group"]
        arterial = "Arteries" in g
        p = (
            (11 if arterial else 10)
            if "Pulmonary" in g
            else 8.5
            if "Portal" in g
            else 80
            if arterial
            else 5
        )
        j = labels.index(dest)
        G[j, j] += 1 / z
        rhs[j] += p / z
    for a, b, r in loads:
        i = labels.index(a)
        j = labels.index(b)
        G[i, i] += 1 / r
        G[j, j] += 1 / r
        G[i, j] -= 1 / r
        G[j, i] -= 1 / r
    p = np.linalg.solve(G, rhs)
    return np.array([p[labels.index(a)] for a, b, r in loads])


def apply_t16(seg, ports, loads, a, b, Y, lu, hat, wave, out, pzf):
    # Nonlinear currents are balanced by the same linear multiport on
    # every harmonic. Iterate only the projection of excess branch flow.
    first = len(a) - len(loads)
    ix = np.array([i for i, (s, t, r) in enumerate(loads) if "myo" not in s])
    i = a[first + ix]
    j = b[first + ix]
    R = np.array([r for u, v, r in loads])[ix]
    p0 = reference_pressures(seg, ports, loads)[ix]
    if np.any(p0 <= pzf):
        raise ValueError("invalid reference pressure")
    H = np.zeros((len(i), Y.shape[1]))
    H[np.arange(len(i)), i] = 1
    H[np.arange(len(i)), j] = -1
    delta = np.zeros((len(Y), len(i)), complex)
    trace = []
    for _ in range(250):
        pressure = Y.copy()
        for pos, (fac, v) in enumerate(zip(lu, delta)):
            pressure[pos, 2:] -= fac.solve(H[:, 2:].T @ v)
        pa, pv = wave(pressure[:, i]), wave(pressure[:, j])
        factor = np.maximum(pa - pzf, 0) / (p0 - pzf)
        current = (pa - pv) / R
        shift = hat(current * (factor - 1))
        err = np.max(abs(shift - delta))
        if not np.isfinite(err) or err > 1e6:
            raise RuntimeError("divergent T16")
        trace.append(err)
        if err < 1e-9:
            break
        delta += 0.32 * (shift - delta)
    else:
        raise RuntimeError(("T16 current residual", err))
    with (out / "t16.csv").open("w") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "bed",
                "P0_mmHg",
                "mean_Pa_mmHg",
                "mean_Pv_mmHg",
                "Q_ml_s",
                "mean_G_over_G0",
            ]
        )
        for col, idx in enumerate(ix):
            w.writerow(
                [
                    loads[idx][0],
                    p0[col],
                    pa[:, col].mean(),
                    pv[:, col].mean(),
                    (current[:, col] * factor[:, col]).mean(),
                    factor[:, col].mean(),
                ]
            )
    np.savetxt(
        out / "iteration.csv", trace, header="max_harmonic_error_ml_s", comments=""
    )
    return pressure, delta @ H


def run(folder, fig, exe, out, h=96, div=8, pzf=None):
    out.mkdir()
    seg, src, mid, tubes, copies, ports, loads, store, a, b = graph(folder, out)
    names = list(seg)
    y = np.loadtxt(fig, delimiter=",", skiprows=1)
    keys = fig.read_text().splitlines()[0].split(",")
    ref = dict(zip(keys, y.T))
    if not np.allclose(ref["t_s"], np.arange(800) / 1000) or not 1 <= h <= 200:
        raise ValueError("period")
    driven = ["Q_AoRt", "Q_MPA", "P_RightAtrium", "P_LeftAtrium"]

    def hat(d):
        return np.fft.rfft(d, axis=0)[: h + 1] / 800

    def wave(d):
        return np.fft.irfft(d * 800, n=800, axis=0)

    drive = hat(np.stack([ref[k] for k in driven], axis=1))
    ze = np.array([r for u, v, r in ports + loads])
    ans = admittance(
        exe, tubes, np.c_[ze * 0, ze * MM * 1e6, ze * 0], RHO, PERIOD, h, div
    )
    nt = len(tubes)
    line = ans[:, :nt, :] * copies[None, :, None] * MM * 1e6
    adm = ans[:, nt:, 0] * MM * 1e6
    if np.max(abs(adm * ze - 1)) > 1e-12:
        raise ValueError("unit mismatch")
    n = len(store)
    Y = np.zeros((h + 1, n), complex)
    flow = np.zeros((h + 1, len(seg)), complex)
    lu = []
    for k in range(h + 1):
        g = adm[k]
        U, V, W = line[k].T
        u = np.r_[U, g]
        v = np.r_[V, -g]
        w = np.r_[W, g]
        mat = coo_matrix(
            (
                np.r_[u, v, v, w, 2j * np.pi * k / PERIOD * store],
                (np.r_[a, a, b, b, np.arange(n)], np.r_[a, b, a, b, np.arange(n)]),
            ),
            shape=(n, n),
        ).tocsc()
        rhs = np.zeros(n, complex)
        rhs[src] = drive[k, :2]
        p = Y[k]
        p[:2] = drive[k, 2:]
        lu.append(splu(mat[2:, 2:]))
        p[2:] = lu[-1].solve(rhs[2:] - mat[2:, :2] @ p[:2])
    correction = np.zeros_like(Y)
    if pzf is not None:
        Y, correction = apply_t16(seg, ports, loads, a, b, Y, lu, hat, wave, out, pzf)
    err = 0.0
    for k, p in enumerate(Y):
        g = adm[k]
        U, V, W = line[k].T
        u = np.r_[U, g]
        v = np.r_[V, -g]
        w = np.r_[W, g]
        rhs = np.zeros(n, complex)
        rhs[src] = drive[k, :2]
        # Reassemble the node balance directly from two-port flows.
        left = u * p[a] + v * p[b]
        right = v * p[a] + w * p[b]
        bal = 2j * np.pi * k / PERIOD * store * p - rhs + correction[k]
        np.add.at(bal, a, left)
        np.add.at(bal, b, right)
        err = max(err, max(abs(bal[2:])))
        if k == 0 and max(abs(bal[:2] + drive[0, :2])) > 1e-6:
            raise ValueError("return")
        flow[k] = left[1:nt:2]
    if err > 1e-6 or not np.isfinite(Y).all():
        raise ValueError("balance")
    labels = [mid[k] for k in names]
    P = wave(Y[:, labels])
    Q = wave(flow)
    np.savez_compressed(
        out / "waves.npz", t=ref["t_s"], P_mmHg=P, Q_ml_s=Q, names=names
    )
    tab = []
    for key in keys[1:]:
        if key in driven:
            continue
        field, name = key.split("_", 1)
        x = (P if field == "P" else Q)[:, names.index(name)]
        r = ref[key]
        d = x - r
        tab.append(
            [
                key,
                r.mean(),
                x.mean(),
                np.ptp(r),
                np.ptp(x),
                np.mean(d * d) ** 0.5,
                np.std(d),
                np.corrcoef(x, r)[0, 1],
            ]
        )
    with (out / "scores.csv").open("w") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "key",
                "ref_mean",
                "sim_mean",
                "ref_ptp",
                "sim_ptp",
                "rmse",
                "centered_rmse",
                "r",
            ]
        )
        w.writerows(tab)
    resist = [
        (P[:, names.index(k)].mean() - drive[0, 2 + j].real) / drive[0, j].real
        for j, k in enumerate(["AoRt", "MPA"])
    ]
    obj = {
        "pzf_mmHg": pzf,
        "nodes": n,
        "segments": len(names),
        "expanded": int(copies[::2].sum()),
        "couplers": len(ports),
        "beds": len(loads),
        "harmonics": h,
        "subdivisions_per_segment": div * 2,
        "max_residual_ml_s": err,
        "input_means": drive[0].real.tolist(),
        "SVR": resist[0],
        "PVR": resist[1],
        "table6": [0.90, 0.06],
        "outputs": len(tab),
    }
    (out / "summary.json").write_text(json.dumps(obj, indent=2, allow_nan=False))
    print(obj)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ["folder", "fig", "exe", "out"]:
        p.add_argument(k, type=Path)
    p.add_argument("--h", type=int, default=96)
    p.add_argument("--div", type=int, default=8)
    p.add_argument("--pzf", type=float, default=None)
    run(**vars(p.parse_args()))
