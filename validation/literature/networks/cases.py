"""Convert Arterial-Networks.zip (unpacked) to literature-published-network cases.
Elastic projections are purposefully separate from the native B6 qualification.
"""

import argparse
import csv
import hashlib
import io
import json
import math
import zipfile
from collections import Counter
from pathlib import Path

import numpy as np
import yaml
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

MM = 133.322368
B6 = "d556b5d247e47db79707f5f3bd51934567f6d1b9f784e95d9774f0efb50c5723"


PINNED = {
    "arteries_SI.csv": "23bd421e0a58c2f450799587a2ba97a8ae839f214a5c86b24534b38ccdd0a5ce",
    "arterial_BC.csv": "be547271d330496576f3cff538ada223ea226cea301a7c2fce42d0d7a1971cf9",
    "veins_SI.csv": "833facd66f5fc7f993b00f0fb0bcde31f66a65e09883e9b4ca7e48723c55fa8c",
    "model.json": "a6a1bd3bccce75f1b1cb64ee02ca7aeedda72afb2fd4303459beba15dbac28f0",
    "Reymond103.csv": "b9c7883952ae7aa1a8ee039a56c4e19a0f2ae2d338dc2b2a5e5b772351316791",
    "ADAN86_modules.csv": "c28d42a169fef1cfcbdd170ad8130959ccb0b77a071f5b6f885433b3a35e8f81",
    "ADAN218_modules.csv": "83e07b396e2cf945e4aa03c70bee7e407985a2fdfcfacdc4e9f2c0fe1bdf8b52",
    "geo.zip": "113231b4d9cc001741ab55894a0966a9edfcaa188a106150948d6f8ddc18fb3a",
}


def read(file):
    if file.name in PINNED:
        check(file, PINNED[file.name])
    with file.open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, skipinitialspace=True))


def check(file, digest, algorithm="sha256"):
    h = hashlib.new(algorithm)
    with file.open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            h.update(block)
    if h.hexdigest() != digest:
        raise ValueError("input digest mismatch: " + str(file))


def orient(rows):
    # Auxiliary unit-conductance graph. Each leaf extracts one unit, root supplies all.
    # Orient by descending potential, NOT an estimate of the physical flow.
    a = np.array([[int(x[k]) for k in ("first_node", "second_node")] for x in rows])
    n = 3704
    if len(a) != 4041 or set(a.ravel()) != set(range(n)):
        raise ValueError("ADAN size or numbering")
    b = coo_matrix(
        (np.tile([1.0, -1.0], len(a)), (np.arange(len(a)).repeat(2), a.ravel())),
        shape=(len(a), n),
    ).tocsr()
    rhs = -(np.bincount(a.ravel()) == 1).astype(float)
    rhs[778] = 1471
    v = np.r_[0.0, spsolve((b.T @ b)[1:, 1:], rhs[1:])]
    if not np.isfinite(v).all() or np.max(abs(b.T @ (b @ v) - rhs)) > 1e-6:
        raise ValueError("orientation failed")
    return b @ v < 0


def adan(root):
    rows = read(root / "arteries_SI.csv")
    loads = {x["id"]: x for x in read(root / "arterial_BC.csv")}
    reverse = orient(rows)
    if len(loads) != 1471 or sum(x["role"] == "inlet" for x in rows) != 1:
        raise ValueError("incomplete ADAN loads")
    for x, flip in zip(rows, reverse):
        a, b = int(x["first_node"]) + 1, int(x["second_node"]) + 1
        r, s = float(x["r1_m"]), float(x["r2_m"])
        if flip:
            a, b, r, s = b, a, s, r

        # Eq. 3 static tangent at reference stretch (including derivative of 1/A).
        def modulus(i):
            e, c = float(x["Ee" + i + "_Pa"]), float(x["Ec" + i + "_Pa"])
            return 0.75 * (
                e + c / (1 + math.exp(5)) - 0.1 * c * math.log1p(math.exp(-5))
            )

        young = 0.5 * (modulus("1") + modulus("2"))
        load = loads.get(x["id"])
        if load and (
            int(load["node"]) + 1 != b
            or x["id"] != load["id"]
            or x["vessel_name"] != load["vessel_name"]
        ):
            raise ValueError("terminal mapping")
        rt, c = (
            (float(load["R_Pa_s_per_m3"]), float(load["C_m3_per_Pa"]))
            if load
            else (0.0, 0.0)
        )
        yield (
            x["vessel_name"],
            a,
            b,
            float(x["length_m"]),
            r,
            s,
            young,
            None,
            rt,
            c,
            0.15 * rt,
            bool(flip),
        )


def other(root, kind, rho):
    pmr = kind.startswith("adan")
    file = "PMR/ADAN" + kind[4:] + "_modules.csv" if pmr else "Reymond/Reymond103.csv"
    for x in read(root / file):
        if pmr:
            label = x["module"]
            a, b = int(x["node1_derived"]), int(x["node2_derived"])
            length, r, s, e, h = [
                float(x[k]) for k in ("L_m", "rp_m", "rd_m", "E_Pa", "h_mean_radius_m")
            ]
            rt, c = float(x["R_T_SI"] or 0), float(x["C_T_SI"] or 0)
            # pp_BC_type: R_T is proximal, R_T_2 = 4 R_T. alpha = 1.
            z = rt
            rt = 5 * z
        else:
            label = "rey_" + x["id"]
            a, b = int(x["derived_n1"]) + 1, int(x["derived_n2"]) + 1
            length, r, s = [float(x[k]) * 0.001 for k in ("L_mm", "r1_mm", "r2_mm")]
            d = float(x["D_1e-3_per_mmHg"]) * 0.001 / MM
            # Match dA/(A dp) at 100 mmHg. E and h separately are not identifiable.
            h = (r + s) * 0.05
            e = 0.75 * (r + s) / (d * h)
            rt = float(x["Rtotal_mmHg_s_per_mL"] or 0) * MM * 1e6
            c = float(x["CT_1e-5_mL_per_mmHg"] or 0) * 1e-11 / MM
            z = math.sqrt(rho / d) / (math.pi * ((r + s) / 2) ** 2)
            # Table 2 gives RT only. Report the projected reflection range explicitly.
            z = min(0.4 * rt, max(0.05 * rt, z))
        yield label, a, b, length, r, s, e, h, rt, c, z if rt else 0.0, False


def pwdb(root, i, settings):
    check(root / "PWDB/geo.zip", PINNED["geo.zip"])
    with zipfile.ZipFile(root / "PWDB/geo.zip") as z:
        geo = np.loadtxt(
            io.BytesIO(z.read(f"geo/pwdb_geo_{i:04d}.csv")), delimiter=",", skiprows=1
        )
    if geo.shape != (116, 8) or not np.array_equal(geo[:, 0], np.arange(1, 117)):
        raise ValueError("PWDB geometry")
    k1, k2, k3 = settings[-3:]
    for idx, a, b, length, r, s, c, rt in geo.tolist():
        er = lambda x: 0.1 * (k1 * math.exp(k2 * 100 * x) + k3)
        z = math.sqrt(2 * settings[15] * er(s) / 3) / (math.pi * s * s)
        h = (r + s) * 0.05
        yield (
            f"pw_{int(idx)}",
            int(a),
            int(b),
            length,
            r,
            s,
            er((r + s) / 2) * 10,
            h,
            rt,
            c,
            z if rt else 0.0,
            False,
        )


def generate(
    root,
    kind,
    output,
    b6,
    cycles,
    dx,
    subject=1,
    configs=None,
    waves=None,
    pmr_inlet=None,
):
    if not 0 < dx <= 1 or not 1 <= cycles <= 200:
        raise ValueError("controls")
    rho, mu, ref, pout = 1060.0, 0.004, 10000.0, 0.0
    period, sv = 1.0, None
    if kind == "adan4041":
        rho = 1040.0
        segments = list(adan(root / "ADAVN2023"))
    elif kind == "pwdb":
        if not 1 <= subject <= 4374:
            raise ValueError("subject")
        check(configs, "8c3b4f2f86386b72250766aedea9db52", "md5")
        settings = np.loadtxt(
            configs, delimiter=",", skiprows=subject, max_rows=1
        ).tolist()
        if settings[0] != subject:
            raise ValueError("PWDB subject mismatch")
        rho, mu, ref, pout = (
            settings[15],
            settings[10],
            settings[8] * MM,
            settings[14] * MM,
        )
        period, sv = 60 / settings[4], settings[5]
        segments = list(pwdb(root, subject, settings))
    else:
        if kind.startswith("adan"):
            rho = 1050.0
        if kind == "reymond":
            ref, period = 100 * MM, 0.8
        segments = list(other(root, kind, rho))
    if pmr_inlet is not None:
        if kind not in ("adan86", "adan218") or waves is not None:
            raise ValueError("PMR inlet model mismatch")
        q = np.asarray(pmr_inlet, dtype=float)
        if (
            q.shape != (1001, 2)
            or not np.isfinite(q).all()
            or not np.allclose(q[:, 0], np.linspace(0, 1, 1001), atol=1e-12, rtol=0)
            or q[0, 1] != q[-1, 1]
            or q[:-1, 1].mean() <= 0
        ):
            raise ValueError("invalid PMR inlet")
        source = "PMR final second"
    else:
        check(b6, B6)
        with zipfile.ZipFile(b6) as z:
            q = np.loadtxt(io.BytesIO(z.read("Benchmark6_ADAN56/inflow.txt")))
        q[:, 0] *= period
        q[:, 1] *= 1e-6
        source = "Boileau B6 prescribed flow, rescaled to scenario duration"
    if sv:
        q[:, 1] *= sv * 1e-6 / np.trapezoid(q[:, 1], q[:, 0])
    if waves is not None:
        if kind != "pwdb":
            raise ValueError("waves only for PWDB")
        from pw import inlet

        q = inlet(waves, subject, period)
        source = "PWDB root velocity times area, periodic resampling"
    labels = sorted({n for x in segments for n in x[1:3]})
    indices = {n: i + 1 for i, n in enumerate(labels)}
    segments = [(x[0], indices[x[1]], indices[x[2]], *x[3:]) for x in segments]
    deg = Counter(n for x in segments for n in x[1:3])
    indeg = Counter(x[2] for x in segments)
    if set(deg) != set(range(1, len(deg) + 1)) or any(
        (indeg[i], d - indeg[i]) not in [(0, 1), (1, 0), (1, 1), (1, 2), (2, 1), (1, 3)]
        for i, d in deg.items()
    ):
        raise ValueError("invalid native junction incidence")
    vs, loads, flipped = [], [], []
    for label, a, b, length, r, s, e, h, rt, c, z, flip in segments:
        if flip:
            flipped.append(label)
        if not all(math.isfinite(x) and x > 0 for x in (length, r, s, e)) or (
            deg[b] == 1
        ) != bool(rt):
            raise ValueError("geometry/endpoint " + label)
        v = dict(
            label=label,
            sn=a,
            tn=b,
            L=length,
            Rp=r,
            Rd=s,
            E=e,
            Pd=ref,
            Pinit=ref,
            Pext=0.0,
            M=max(4, math.ceil(length / dx)),
            gamma_profile=2,
            reconstruction="mc",
            wellBalancedArtery=True,
        )
        if h:
            v["h0"] = h
        if deg[a] == 1:
            v["inlet"] = "external"
        if rt:
            if not (0 <= z < rt and c > 0):
                raise ValueError(f"non-passive load {label}: {z} {rt} {c}")
            loads.append(dict(node=b, Rp=z, Rd=rt - z, C=c, Pout=pout, Pc_initial=ref))
            v["outletType"] = "external"
        vs.append(v)
    if sum("inlet" in v for v in vs) != 1 or len(set(x["label"] for x in vs)) != len(
        vs
    ):
        raise ValueError("network identity")
    cfg = dict(
        blood=dict(rho=rho, mu=mu, sigma=0.5),
        solver=dict(Period=period, Ccfl=0.8, couplingConservativeJunctions=True),
        network=vs,
    )
    sites = [
        dict(
            name="root" if "inlet" in v else v["label"],
            vessel=v["label"],
            location_m=v["L"] / 2,
        )
        for v in vs
        if "inlet" in v
        or v["label"]
        in [
            "pw_7",
            "pw_21",
            "rey_5",
            "rey_6",
            "rey_8",
            "rey_12",
            "rey_18",
            "rey_41",
            "rey_42",
            "rey_46",
            "rey_70",
            "rey_87",
        ]
    ]
    if kind == "pwdb":
        from pw import observation_sites

        sites = observation_sites(vs)
    spec = dict(
        network_yaml="network.yaml",
        inlet_file="inflow.dat",
        cycles=cycles,
        samples_per_cycle=500,
        cfl_fraction=0.75,
        boundary="rcr",
        loads=loads,
        sites=sites,
    )
    if kind == "reymond":
        spec["reymond_reduced_lv"] = True
        source = (
            "Reymond Fig 1B approximate isovolumic trace, Eq 18-20 series resistance"
        )
        q[:, 1] = 0.0
    output.mkdir(parents=True, exist_ok=False)
    np.savetxt(output / "inflow.dat", q, fmt="%.17g")
    for name, value in [("case", spec), ("network", cfg)]:
        (output / (name + ".yaml")).write_text(yaml.safe_dump(value, sort_keys=False))
    meta = dict(
        case=kind,
        subject=subject if kind == "pwdb" else None,
        scope="elastic projection only",
        inlet=source,
        nodes=len(deg),
        vessels=len(vs),
        loads=len(loads),
        reversed=flipped,
        source_nodes_before_compaction=labels,
    )
    (output / "scope.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(kind, len(vs), len(loads), len(flipped))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument(
        "kind", choices=["pwdb", "adan86", "adan218", "reymond", "adan4041"]
    )
    cli.add_argument("output", type=Path)
    cli.add_argument("b6", type=Path)
    cli.add_argument("--cycles", type=int, default=12)
    cli.add_argument("--dx", type=float, default=0.01)
    cli.add_argument("--subject", type=int, default=1)
    cli.add_argument("--configs", type=Path)
    cli.add_argument("--waves", type=Path)
    generate(**vars(cli.parse_args()))
