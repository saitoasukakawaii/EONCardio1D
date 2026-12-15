"""ADAVN reduced closed loop: native 0D heart + one linear RLC section per segment.
This is a diagnostic, not the nonlinear ADAVN tube/bed system.
"""

import argparse
import json
import math
import subprocess
from collections import Counter
from pathlib import Path

import numpy as np
from cases import MM, check, read
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu

# Table 3, Müller et al. 2023. No parameter is calibrated against this vector.
TARGET = {
    "MAP": 92.58,
    "SBP": 110.1,
    "DBP": 71.82,
    "CVP": 4.68,
    "MPAP": 14.98,
    "CO": 96.36,
    "LVSV": 79.02,
    "LVEF": 64.04,
    "coronary": 4.90,
}


def circuit(src, detailed=False):
    check(
        src / "adavn_vessels.csv",
        "23d14886d2cd4e98ed5be7c89152259910d7e606d48d19157a854c3a1333cbae",
    )
    art = read(src / "arteries_SI.csv")
    veins = read(src / "veins_SI.csv")
    loads = read(src / "arterial_BC.csv")
    if (len(art), len(veins), len(loads)) != (4041, 361, 1471):
        raise ValueError("ADAVN inventory")
    # Identify all three venous returns with one pressure node.
    nodes = {
        k: i for i, k in enumerate(j for j in range(4046) if j not in (3912, 3934))
    }
    nodes[3912] = nodes[3934] = nodes[3809]
    n = len(set(nodes.values()))
    redirect, devices = {}, []
    if detailed:
        from venous import split

        redirect, devices = split(src, veins, nodes, n)
        n += len(devices)
    vessels = []
    cap = np.zeros(n + len(loads))
    deg = Counter(v[k] for v in veins for k in ("first_node", "second_node"))
    sinks = {}
    factor = 1e-6 / MM  # Pa.s/m3 -> mmHg.s/mL
    for i, v in enumerate(art + veins):
        a, b = [nodes[int(v[k])] for k in ("first_node", "second_node")]
        if i >= len(art):
            a = redirect.get((v["source_line"], int(v["first_node"])), a)
            b = redirect.get((v["source_line"], int(v["second_node"])), b)
        l, r, s = [float(v[k]) for k in ("length_m", "r1_m", "r2_m")]
        rp = (r + s) / 2
        area = math.pi * rp**2
        if i < len(art):
            mu = float(v["mu_Pa_s"])
            e, c, h = [
                0.5 * (float(v[k + "1_" + u]) + float(v[k + "2_" + u]))
                for k, u in [("Ee", "Pa"), ("Ec", "Pa"), ("h", "m")]
            ]
            beta = (
                (e + c / (1 + math.exp(5)) - 0.1 * c * math.log1p(math.exp(-5)))
                * h
                / rp
            )
            compliance = 2 * area * l / beta
        else:
            mu = 0.004
            compliance = (
                area * l / (1040 * 4**2)
            )  # constant venous speed assumption, 4 m/s
            if v["connection1"] != "-":
                if deg[v["first_node"]] == 1:
                    sinks[v["connection1"]] = (a, r)
                elif deg[v["second_node"]] == 1:
                    sinks[v["connection1"]] = (b, s)
                else:
                    raise ValueError("expected a venous terminal")
        R = 8 * mu * l * (r * r + r * s + s * s) / (3 * math.pi * (r * s) ** 3)
        I = 1040 * l / (math.pi * r * s)
        vessels.append((a, b, R * factor, I * factor))
        cap[[a, b]] += 0.5 * compliance / factor
    remaining = 146 - sum(cap[3704:n])
    if remaining <= 0 or len(sinks) != 105:
        raise ValueError("venous storage or connectivity")
    ven_weights = np.zeros(n)
    coronary = []
    for k, x in enumerate(loads):
        a = nodes[int(x["node"])]
        R = float(x["R_Pa_s_per_m3"]) * factor
        cap[n + k] = float(x["C_m3_per_Pa"]) / factor
        if x["model"] == "S5_coronary":
            coronary.append(len(vessels))
        vessels.append((a, n + k, 0.15 * R, 0))
        dest = [sinks[x[key]] for key in ("connection1", "connection2") if x[key]]
        for j, r in dest:
            weight = r**3 / sum(z**3 for _, z in dest)
            ven_weights[j] += cap[n + k] * weight
            vessels.append((n + k, j, 0.85 * R / weight, 0))
    extra = remaining * ven_weights / sum(ven_weights)
    if detailed:
        # Section 2.4.5. Separate the 105 peripheral venous reservoirs
        # from terminal veins by their characteristic impedances.
        offset = len(cap)
        venous = sorted(sinks.values())
        if len({j for j, _ in venous}) != 105:
            raise ValueError("venous reservoir inventory")
        remap = {j: offset + i for i, (j, _) in enumerate(venous)}
        cap = np.r_[cap, [extra[j] for j, _ in venous]]
        for i in range(4402, len(vessels)):
            a, b, r, l = vessels[i]
            if a >= n:
                vessels[i] = (a, remap[b], r, l)
        for j, r in venous:
            vessels.append((remap[j], j, 1040 * 4 / (math.pi * r**2) * factor, 0))
        if abs(sum(cap[3704:n]) + sum(cap[offset:]) - 146) > 1e-9:
            raise ValueError("venous compliance budget")
    else:
        cap[:n] += extra
    if (
        len(vessels) != (7657 if detailed else 7552)
        or len(coronary) != 18
        or np.min(cap) <= 0
    ):
        raise ValueError("bad circuit")
    edges = np.asarray(vessels)
    B = coo_matrix(
        (
            np.tile([1.0, -1.0], len(edges)),
            (np.arange(len(edges)).repeat(2), edges[:, :2].astype(int).ravel()),
        ),
        shape=(len(edges), len(cap)),
    ).tocsr()
    p = np.full(len(cap), 75.0)
    p[3704:n] = 5.0
    if detailed:
        p[offset:] = 5.0
    network = B, edges[:, 2], edges[:, 3], cap, p, coronary, [nodes[778], nodes[3809]]
    return (*network, devices) if detailed else network


def run(src, exe, out, beats, steps, heart_config=None, detailed=False, fill=False):
    if beats < 2 or steps < 400:
        raise ValueError("need at least two beats and 400 steps per beat")
    if fill and (not detailed or beats * 0.8 < 3):
        raise ValueError("volume protocol requires devices and at least 3 seconds")
    data = circuit(src, detailed)
    B, R, L, C, p, cor, ports = data[:7]
    dt = 0.8 / steps
    z = 1 / (R + L / dt)
    carry = L / dt * z
    A = diags(C / dt) + B.T @ diags(z) @ B
    lu = splu(A.tocsc())
    if detailed:
        from venous import Devices

        devices = Devices(data[7], lu, len(C), dt)
        endings = []
    q = np.zeros(len(R))
    out.mkdir(parents=True, exist_ok=False)
    history = []
    initial = C @ p
    # Reduced-volume convention: capacitive C*p plus all seven native
    # chamber/lung volumes in mL. This is a sensitivity experiment only.
    adjustment = applied = 0.0
    if fill:
        distribution = C[-105:] / sum(C[-105:])
    drift = 0.0
    with subprocess.Popen(
        [str(exe.resolve()), str(heart_config or src / "model.json")]
        + (["--pulmonary"] if detailed else []),
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        text=True,
    ) as heart:
        print(steps, file=heart.stdin, flush=True)
        for i in range(steps * beats):
            print(*p[ports], file=heart.stdin, flush=True)
            row = np.fromstring(heart.stdout.readline(), sep=" ")
            if row.shape != (8,) or not np.isfinite(row).all():
                raise RuntimeError("heart exchange failed at " + str(i))
            qa, qv, ra, lv, pa, vlv, total, prev = row
            if i == 0:
                initial += prev
                if fill:
                    adjustment = 2273.643 - initial
            rhs = C * p / dt - B.T @ (carry * q)
            rhs[ports] += [qa, -qv]
            if fill and i * dt < 3:
                target = adjustment * min(1.0, (i + 1) * dt / 3)
                rhs[-105:] += distribution * ((target - applied) / dt)
                applied = target
            free = lu.solve(rhs)
            p = devices.step(p, free) if detailed else free
            if detailed and i >= (beats - 1) * steps:
                endings.append(np.r_[(i + 1) * dt, devices.g, devices.q])
            q = carry * q + z * (B @ p)
            if not np.isfinite(p).all():
                raise RuntimeError("nonfinite pressure")
            drift = max(drift, abs(C @ p + total - initial - applied))
            history.append(
                [(i + 1) * dt, *p[ports], ra, lv, pa, vlv, qa, qv, sum(q[cor])]
            )
        heart.stdin.close()
        if heart.wait() != 0:
            raise RuntimeError("native heart failed")
    h = np.array(history)
    np.savetxt(
        out / "history.csv",
        h,
        delimiter=",",
        header="time,aorta,return,RA,LV,PA,V_LV,Q_AV,Q_return,Q_cor",
        comments="",
    )
    a = h[-steps:]
    b = h[-2 * steps : -steps]
    sv = np.ptp(a[:, 6])
    metrics = dict(
        MAP=a[:, 1].mean(),
        SBP=a[:, 1].max(),
        DBP=a[:, 1].min(),
        CVP=a[:, 3].mean(),
        MPAP=a[:, 5].mean(),
        CO=a[:, 7].mean(),
        LVSV=sv,
        LVEF=100 * sv / a[:, 6].max(),
        coronary=a[:, 9].mean(),
    )
    report = dict(
        alternate_heart=bool(heart_config),
        scope="reduced circuit; not accepted as paper reproduction",
        beats=beats,
        steps=steps,
        max_closed_volume_drift_mL=float(drift),
        aortic_periodicity_l2=float(
            np.linalg.norm(a[:, 1] - b[:, 1]) / np.linalg.norm(a[:, 1])
        ),
        table3={
            k: dict(
                model=float(v),
                target=TARGET[k],
                error_pct=float(100 * (v / TARGET[k] - 1)),
            )
            for k, v in metrics.items()
        },
    )
    if fill:
        report["volume_protocol"] = dict(
            initial_ml=initial,
            applied_ml=applied,
            final_ml=float(C @ p + total),
            seconds=3,
            target_ml=2273.643,
            convention="C*p plus heart and pulmonary volumes; venous reservoir delivery",
        )
    if detailed:
        report["devices"] = devices.report()
        report["venous_reservoirs"] = 105
        report["pulmonary"] = "Eq 24 exponential tangent and lagged viscous rate"
        labels = [f"{x}_{j + 1}" for x in ["gate", "q_ml_s"] for j in range(83)]
        np.savetxt(
            out / "devices.csv",
            endings,
            delimiter=",",
            header="time," + ",".join(labels),
            comments="",
        )
    (out / "comparison.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )
    print(report)
    if drift > 1e-5:
        raise RuntimeError("closed circuit volume drift")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ["src", "exe", "out"]:
        cli.add_argument(key, type=Path)
    cli.add_argument("--beats", type=int, default=16)
    cli.add_argument("--heart-config", type=Path)
    cli.add_argument("--steps", type=int, default=2400)
    cli.add_argument("--detailed", action="store_true")
    cli.add_argument("--fill", action="store_true")
    run(**vars(cli.parse_args()))
