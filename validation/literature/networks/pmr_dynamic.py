"""Self-ejecting PMR 218 dynamic valves. Seed once at 19.5 s, no forcing."""

import argparse
import json
import xml.etree.ElementTree as et
from math import ceil
from pathlib import Path

from cases import check, other
from pmr import HASHES
from pmr_network import reference


def prepare(src, pmr, out, cycles=5, dx=0.01):
    root = src / "PMR"
    for k in [
        "Units.cellml",
        "Parameters218.cellml",
        "BG_Modules_v2.cellml",
        "main_ADAN-218.cellml",
    ]:
        check(root / k, HASHES[k])
    rows, states, sinks, _ = reference(src, pmr, "218")

    def at(key):
        return float(states[key][500])

    if abs(at("Heart.s") - 19.6) > 1e-6 or not 2 <= cycles <= 100 or not 0 < dx <= 0.05:
        raise ValueError("controls or snapshot")
    params = et.parse(root / "Parameters218.cellml")

    def par(group, k):
        var = params.find(
            f'{{*}}component[@name="Parameters_{group}"]/{{*}}variable[@name="{k}"]'
        )
        return float(var.get("initial_value"))

    def hp(k):
        return par("Heart", k)

    if hp("T") != 1 or hp("rho") != 1050:
        raise ValueError("period/rho")
    chambers = []
    for k in ["ra", "rv", "la", "lv"]:
        a, b = ["ac", "ar"] if k.endswith("a") else ["vc", "vr"]
        chambers.append(
            [
                at("Heart.q_" + k),
                hp("q_" + k + "_0"),
                hp("E_" + k + "_B"),
                hp("E_" + k + "_A"),
                hp("T_" + a),
                hp("T_" + b),
                hp("t_ac") if a == "ac" else 0.0,
                at("Heart.s") % 1,
            ]
        )
    if abs(hp("T_ac") + hp("t_ac") - hp("t_ar")) > 1e-12:
        raise ValueError("atrial timing")
    dyn = []
    for k in ["trv", "puv", "miv", "aov"]:
        if hp("M_rg_" + k) != 0 or hp("M_st_" + k) != 1:
            raise ValueError("valve area")
        dyn.append(
            [
                at("Heart.zeta_" + k),
                at("Heart.v_" + k),
                hp("K_vo_" + k),
                hp("K_vc_" + k),
                hp("A_nn_" + k),
                hp("l_eff"),
            ]
        )
    vessels = []
    q = []
    for j, k in enumerate(
        ["pas", "pat", "par", "pcp", "pvn", "svl", "svn", "svc", "ivl", "ivn", "ivc"]
    ):
        g = "Pulmonary" if j < 5 else "Systemic"
        vessels.append([at(g + ".u_" + k)] + [par(g, f + "_" + k) for f in "CRI"])
        q.append(at(g + ".v_" + k))
    network = []
    loads = []
    pc = {}
    for name, a, b, l, r, s, e, h, rt, c, z, flip in other(src, "adan218", 1050.0):
        u = at(name + ".u_C")
        if name + ".u_C_d" in states:
            u = (u + at(name + ".u_C_d")) / 2
        v = {
            "label": name,
            "sn": a,
            "tn": b,
            "L": l,
            "Rp": r,
            "Rd": s,
            "E": e * 0.75,
            "h0": h,
            "Pd": 0.0,
            "Pinit": u,
            "Pext": 0.0,
            "M": max(4, ceil(l / dx)),
            "gamma_profile": 2,
            "reconstruction": "mc",
            "wellBalancedArtery": True,
        }
        if a == 1:
            v["inlet"] = "external"
        if rt:
            v["outletType"] = "external"
            loads.append(
                [
                    b,
                    z,
                    rt - z,
                    c,
                    ["Systemic.u_svl", "Systemic.u_ivl"].index(sinks[name]),
                ]
            )
            pc[str(b)] = at(name + ".u_T")
        network.append(v)
    if (
        len(network) != 235
        or len(loads) != 95
        or [v["label"] for v in network] != [r["module"] for r in rows]
    ):
        raise ValueError("topology")
    doc = {
        "mode": "source",
        "cycles": cycles,
        "dx": dx,
        "core": {"chambers": chambers, "dynamic": dyn, "vessels": vessels},
        "initial": {"u": pc, "q": q},
        "loads": loads,
        "blood": {"rho": 1050.0, "mu": 0.004, "sigma": 0.5},
        "solver": {"Period": 1.0, "Ccfl": 0.8, "couplingConservativeJunctions": True},
        "network": network,
    }
    with out.open("x") as f:
        json.dump(doc, f, indent=2, allow_nan=False)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ("src", "pmr", "out"):
        p.add_argument(k, type=Path)
    p.add_argument("--cycles", type=int, default=5)
    p.add_argument("--dx", type=float, default=0.01)
    prepare(**vars(p.parse_args()))
