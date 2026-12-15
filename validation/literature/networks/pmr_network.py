"""Drive the native 1D network with unmodified PMR valve flow."""

import argparse
import json
import xml.etree.ElementTree as et
from pathlib import Path

import numpy as np
import yaml
from cases import check, generate, read
from pmr import ADV, ADV_HASHES, HASHES


def audit(src, key, tree, rows):
    file = src / "PMR" / f"ADAN{key}_connections.csv"
    check(
        file,
        {
            "86": "b5c40b2821866c1812b24ae9b39bf7f77761b64b49a6562316d27ae09b9a4efe",
            "218": "f7c3bc67db23f30b165aa081bf6a88745eb2255edfe1684b9d667d6812bc8cea",
        }[key],
    )
    params = src / "PMR" / f"Parameters{key}.cellml"
    check(params, HASHES[params.name])
    group = et.parse(params).find('{*}component[@name="Parameters_Systemic"]')
    vals = {x.get("name"): x.get("initial_value") for x in group.findall("{*}variable")}
    if float(vals["g"]) != 0:
        raise ValueError("nonzero gravity")
    by_name = {r["module"]: r for r in rows}
    links = {}
    inputs = {}
    for conn in tree.findall("{*}connection"):
        pair = conn.find("{*}map_components")
        a, b = pair.get("component_1"), pair.get("component_2")
        for link in conn.findall("{*}map_variables"):
            x, y = link.get("variable_1"), link.get("variable_2")
            if a in by_name and b in by_name:
                links.setdefault((a, b), set()).add((x, y))
            if a == "Parameters_Systemic" and b in by_name:
                inputs.setdefault(b, {})[y] = x
    expected = read(file)
    if len(expected) != len(links):
        raise ValueError("connection count")
    for e in expected:
        pair = e["module1"], e["module2"]
        if not all((e["port1" + j], e["port2" + j]) in links[pair] for j in ["a", "b"]):
            raise ValueError("port mismatch")
        if (
            by_name[e["source_module"]]["node2_derived"]
            != by_name[e["target_module"]]["node1_derived"]
        ):
            raise ValueError("node mismatch")
    for name, r in by_name.items():
        for alias, col in [
            ("l", "L_m"),
            ("E", "E_Pa"),
            ("r_p", "rp_m"),
            ("r_d", "rd_m"),
            ("R_T", "R_T_SI"),
            ("C_T", "C_T_SI"),
        ]:
            if r[col] and float(vals[inputs[name][alias]]) != float(r[col]):
                raise ValueError((name, col))
        rad = (float(r["rp_m"]) + float(r["rd_m"])) / 2
        if not np.isclose(
            float(r["h_mean_radius_m"]),
            rad * (0.2802 * np.exp(-505.3 * rad) + 0.1324 * np.exp(-11.14 * rad)),
            rtol=1e-10,
            atol=1e-15,
        ):
            raise ValueError("thickness mismatch")
    return len(links)


def reference(src, pmr, key):
    suffix = ADV if key == "86" else "218"
    path = src / "PMR" / ("main_ADAN-" + suffix + ".cellml")
    check(path, (HASHES | ADV_HASHES)[path.name])
    tree = et.parse(path)
    sinks = {}
    for conn in tree.findall("{*}connection"):
        pair = conn.find("{*}map_components")
        a, b = pair.get("component_1"), pair.get("component_2")
        for link in conn.findall("{*}map_variables"):
            x, y = link.get("variable_1"), link.get("variable_2")
            if a == "Systemic" and x in ("u_ivl", "u_svl") and y == "u_out":
                sinks[b] = "Systemic." + x
    rows = read(src / "PMR" / f"ADAN{key}_modules.csv")
    audit(src, key, tree, rows)
    data = np.load(pmr / "states.npz")
    names = list(data["names"])
    z = data["y"][-1001:]
    if len(names) != len(set(names)) or len(names) != z.shape[1]:
        raise ValueError("ambiguous PMR state labels")
    if len(sinks) != (43 if key == "86" else 95) or z.shape != (
        1001,
        422 if key == "86" else 714,
    ):
        raise ValueError("PMR source or shape")
    if not np.isfinite(z).all() or not np.allclose(
        data["time"][-1001:], np.linspace(19, 20, 1001), rtol=0, atol=1e-12
    ):
        raise ValueError("expected PMR final second at 1 kHz")
    q = data["av"][-1001:]
    if abs(q[0] - q[-1]) > 1e-7 or not np.isfinite(q).all() or q.mean() <= 0:
        raise ValueError("not a closed, ejecting trace")
    states = dict(zip(names, z.T))
    q[0] = q[-1] = (q[0] + q[-1]) / 2
    return rows, states, sinks, q


def prepare(src, pmr, key, out, dx, cycles, zero, compliant=False):
    rows, states, sinks, q = reference(src, pmr, key)
    generate(
        src,
        "adan" + key,
        out,
        None,
        cycles,
        dx,
        pmr_inlet=np.column_stack([np.linspace(0, 1, 1001), q]),
    )
    spec = yaml.safe_load((out / "case.yaml").read_text())
    cfg = yaml.safe_load((out / "network.yaml").read_text())
    vs = cfg["network"]
    loads = {l["node"]: l for l in spec["loads"]}
    if compliant:
        # With sigma=0.5 the native elastic tangent is 4E/3.
        # Use E_native=0.75 E_PMR to match PMR at the mean radius.
        for v in vs:
            v["E"] *= 0.75
        (out / "network.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False))
    for v in vs:
        if v["label"] in sinks:
            load = loads[v["tn"]]
            p = states[sinks[v["label"]]][:-1].mean()
            load["Pout"] = 0.0 if zero else float(p)
    if len(loads) != len(sinks):
        raise ValueError("terminal mapping")
    root = next(v for v in vs if "inlet" in v)
    spec["sites"] = [
        dict(
            name="root",
            vessel=root["label"],
            location_m=root["L"] / (2 * root["M"]) + 1e-12,
        )
    ]
    spec["sites"] += [
        dict(name=f"s{i}", vessel=v["label"], location_m=v["L"] / 2)
        for i, v in enumerate(vs)
    ]
    spec["samples_per_cycle"] = 200
    (out / "case.yaml").write_text(yaml.safe_dump(spec, sort_keys=False))
    meta = json.loads((out / "scope.json").read_text())
    meta.update(
        native_E_factor=0.75 if compliant else 1.0,
        inlet="PMR last second, " + (ADV if key == "86" else key),
        pout="zero" if zero else "PMR mean per venous group",
        dx=dx,
    )
    (out / "scope.json").write_text(json.dumps(meta, indent=2) + "\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    for name in ["src", "pmr", "out"]:
        cli.add_argument(name, type=Path)
    cli.add_argument("--key", choices=["86", "218"], default="86")
    cli.add_argument("--dx", type=float, default=0.01)
    cli.add_argument("--cycles", type=int, default=10)
    cli.add_argument("--zero", action="store_true")
    cli.add_argument("--compliant", action="store_true")
    prepare(**vars(cli.parse_args()))
