"""Construct an autonomous 86 ADV experiment directly from the pinned PMR files."""

import argparse
import json
import xml.etree.ElementTree as et
from pathlib import Path

from cases import check, other, read
from pmr import ADV, ADV_HASHES, HASHES
from pmr_network import audit


def model(src):
    root = src / "PMR"
    for key in ["Units.cellml", "Parameters86.cellml", *ADV_HASHES]:
        check(root / key, (HASHES | ADV_HASHES)[key])
    tree = et.parse(root / f"main_ADAN-{ADV}.cellml")
    rows = read(root / "ADAN86_modules.csv")
    audit(src, "86", tree, rows)
    params = et.parse(root / "Parameters86.cellml")

    def init(document, group, key):
        var = document.find(
            f'{{*}}component[@name="{group}"]/{{*}}variable[@name="{key}"]'
        )
        return float(var.get("initial_value"))

    def heart(name):
        return init(params, "Parameters_Heart", name)

    chambers = []
    for k in ["ra", "rv", "la", "lv"]:
        chambers.append(
            [init(tree, "Heart", "q_" + k)]
            + [
                heart(name)
                for name in [
                    "q_" + k + "_0",
                    "E_" + k + "_min",
                    "E_" + k + "_max",
                    "tau_1_" + k,
                    "tau_2_" + k,
                    "m_1_" + k,
                    "m_2_" + k,
                ]
            ]
        )
    vessels = []
    for j, k in enumerate(
        ["pas", "pat", "par", "pcp", "pvn", "svl", "svn", "svc", "ivl", "ivn", "ivc"]
    ):
        part = "Pulmonary" if j < 5 else "Systemic"
        vessels.append(
            [init(tree, part, "u_" + k)]
            + [init(params, "Parameters_" + part, f + "_" + k) for f in ["C", "R", "I"]]
        )
    sinks = {}
    for conn in tree.findall("{*}connection"):
        pair = conn.find("{*}map_components")
        if pair.get("component_1") != "Systemic":
            continue
        for link in conn.findall("{*}map_variables"):
            if link.get("variable_2") == "u_out":
                sinks[pair.get("component_2")] = ["u_svl", "u_ivl"].index(
                    link.get("variable_1")
                )
    if len(sinks) != 43 or sum(sinks.values()) != 31 or heart("T") != 1:
        raise ValueError("PMR routing")
    return rows, {
        "chambers": chambers,
        "valves": [heart("CQ_" + k) for k in ["trv", "puv", "miv", "aov"]],
        "onset": heart("t_onset_a"),
        "vessels": vessels,
        "sinks": sinks,
    }


def prepare(src, out, mode, cycles, dx, snapshot=None, c0=False):
    if c0 and mode != "source":
        raise ValueError("C0 requires original cold source mode")
    if snapshot and mode.endswith("-equilibrated"):
        raise ValueError("conflicting initial conditions")
    rows, config = model(src)
    if not 0 < dx <= 0.05 or not 2 <= cycles <= 100:
        raise ValueError("controls")
    from math import ceil

    network = []
    loads = []
    for name, a, b, length, r, s, e, h, rt, c, z, flip in other(src, "adan86", 1050.0):
        v = {
            "label": name,
            "sn": a,
            "tn": b,
            "L": length,
            "Rp": r,
            "Rd": s,
            "E": e * 0.75,
            "h0": h,
            "Pd": 0.0,
            "Pinit": 0.0,
            "Pext": 0.0,
            "M": max(4, ceil(length / dx)),
            "gamma_profile": 2,
            "reconstruction": "mc",
            "wellBalancedArtery": True,
        }
        if a == 1:
            v["inlet"] = "external"
        if rt:
            v["outletType"] = "external"
            loads.append([b, z, rt - z, c, config["sinks"][name]])
        network.append(v)
    if len(network) != 103 or len(loads) != 43:
        raise ValueError("topology")
    if mode.endswith("-equilibrated"):
        ra, rv = config["chambers"][:2]
        pressure = ra[2] * (ra[0] - ra[1])
        for v in config["vessels"][5:]:
            rv[0] -= v[1] * (pressure - v[0])
            v[0] = pressure
        mode = mode.split("-")[0]
    doc = {
        "mode": mode,
        "cycles": cycles,
        "dx": dx,
        "core": config,
        "loads": loads,
        "blood": {"rho": 1050.0, "mu": 0.004, "sigma": 0.5},
        "solver": {"Period": 1.0, "Ccfl": 0.8, "couplingConservativeJunctions": True},
        "network": network,
    }
    if snapshot:
        import numpy as np

        snap = np.load(snapshot)
        expected = [(r["module"] + ".v") for r in rows]
        states = dict(zip(snap["names"], snap["y"][-1], strict=True))
        if (
            len(states) != 319
            or snap["time"][-1] != 20
            or not set(expected) <= states.keys()
            or mode != doc["mode"]
        ):
            raise ValueError("need an independent ADV terminal snapshot")
        for chamber, k in zip(config["chambers"], ["ra", "rv", "la", "lv"]):
            chamber[0] = states["Heart.q_" + k]
        flows = []
        for j, k in enumerate(
            [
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
        ):
            name = "Pulmonary." if j < 5 else "Systemic."
            config["vessels"][j][0] = states[name + "u_" + k]
            flows.append(states[name + "v_" + k])
        pc = {}
        for j, v in enumerate(network):
            name = v["label"]
            v["Pinit"] = (
                states[name + ".u_C"]
                if j
                else (states[name + ".u_C"] + states[name + ".u_C_d"]) / 2
            )
            if name in config["sinks"]:
                pc[str(v["tn"])] = states[name + ".u_T"]
        doc["initial"] = {"q": flows, "u": pc}
    if c0:
        from math import pi

        if snapshot or mode != "source":
            raise ValueError("C0 requires cold source mode")
        first = network.pop(0)
        if (
            first["label"] != "ascending_aorta_C0_module"
            or first["tn"] != network[0]["sn"]
            or sum(v["sn"] == first["tn"] for v in network) != 1
        ):
            raise ValueError("C0 orientation")
        network[0]["inlet"] = "external"
        for segment in network:
            segment["sn"] -= 1
            segment["tn"] -= 1
        for row in loads:
            row[0] -= 1
        l, r, s = first["L"], first["Rp"], first["Rd"]
        radius = (r + s) / 2
        doc["C0"] = [
            8 * 0.004 * l * (r * r + r * s + s * s) / (3 * pi * (r * s) ** 3),
            1050 * l / (pi * radius**2),
            2 * pi * radius**3 * l / (first["h0"] * float(rows[0]["E_Pa"])),
        ]
    with out.open("x") as f:
        json.dump(doc, f, indent=2, allow_nan=False)


if __name__ == "__main__":
    arg = argparse.ArgumentParser()
    arg.add_argument("src", type=Path)
    arg.add_argument("out", type=Path)
    arg.add_argument(
        "mode",
        choices=["source", "serial", "serial-equilibrated", "source-equilibrated"],
    )
    arg.add_argument("--cycles", type=int, default=20)
    arg.add_argument("--dx", type=float, default=0.01)
    arg.add_argument("--snapshot", type=Path)
    arg.add_argument("--c0", action="store_true")
    prepare(**vars(arg.parse_args()))
