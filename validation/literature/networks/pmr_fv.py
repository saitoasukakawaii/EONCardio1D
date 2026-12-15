"""Audit native network output and compare with PMR, with no phase fit."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
import yaml
from cases import MM
from diagnose import audit
from pmr_network import reference


def compare(src, pmr, key, case, raw, output):
    record = audit(case, raw)
    rows, states, sinks, q = reference(src, pmr, key)
    meta = json.loads((case / "scope.json").read_text())
    spec = yaml.safe_load((case / "case.yaml").read_text())
    network = yaml.safe_load((case / "network.yaml").read_text())["network"]
    if [x["label"] for x in network] != [r["module"] for r in rows]:
        raise ValueError("site order")
    if not np.array_equal(np.loadtxt(case / "inflow.dat")[:, 1], q):
        raise ValueError("inflow mismatch")
    data = np.genfromtxt(raw / "waveforms.csv", names=True, delimiter=",")
    t = np.linspace(0, 1, 1001)
    z = data[-spec["samples_per_cycle"] - 1 :]
    p = z["root_P"][:-1] / MM
    ref = np.interp(z["phase_s"][:-1], t, states[rows[0]["module"] + ".u_C"]) / MM
    report = dict(
        **record,
        reference="PMR u_C at aortic root",
        pout=meta["pout"],
        root_observation_mm=spec["sites"][0]["location_m"] * 1000,
        cells=sum(v["M"] for v in network),
        mean_mmHg=p.mean(),
        reference_mmHg=ref.mean(),
        rmse_mmHg=np.mean((p - ref) ** 2) ** 0.5,
        centered_rmse_mmHg=np.std(p - ref),
        inlet_ml_s=(z["cumulative_in"][-1] - z["cumulative_in"][0]) * 1e6,
    )
    cfg = {x["node"]: x for x in spec["loads"]}
    terminal = []
    output.mkdir()
    with (output / "segments.csv").open("w") as f:
        w = csv.writer(f)
        w.writerow(
            ["module", "midpoint_mean_mmHg", "midpoint_mean_ml_s", "pmr_v_mean_ml_s"]
        )
        for i, v in enumerate(network):
            name = v["label"]
            w.writerow(
                [
                    name,
                    np.trapezoid(z[f"s{i}_P"], z["phase_s"]) / MM,
                    np.trapezoid(z[f"s{i}_Q"], z["phase_s"]) * 1e6,
                    np.trapezoid(states[name + ".v"], t) * 1e6,
                ]
            )
            if name not in sinks:
                continue
            node = v["tn"]
            l = cfg[node]
            pc = z[f"pc_{node}"]
            # Integrate Q_in = C dPc/dt + (Pc-Pout)/Rd at constant Pout.
            qout = np.trapezoid((pc - l["Pout"]) / l["Rd"], z["phase_s"])
            inflow = qout + l["C"] * (pc[-1] - pc[0])
            terminal.append(
                [
                    name,
                    node,
                    sinks[name],
                    inflow * 1e6,
                    np.trapezoid(states[name + ".v_T"], t) * 1e6,
                ]
            )
    x, y = np.array([r[-2:] for r in terminal]).T
    split = 100 * (x / sum(x) - y / sum(y))
    report.update(
        max_split_error_pp=max(abs(split)),
        split_tv_pct=sum(abs(split)) / 2,
        terminal_total_ml_s=sum(x),
        terminal_mean_mae_ml_s=np.mean(abs(x - y)),
        sampled_balance_ml_s=report["inlet_ml_s"]
        - sum(x)
        - (z["volume_1d"][-1] - z["volume_1d"][0]) * 1e6,
    )
    with (output / "terminals.csv").open("w") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "name",
                "node",
                "venous_group",
                "fv_ml_s",
                "reference_ml_s",
                "split_delta_pp",
            ]
        )
        for row, diff in zip(terminal, split):
            w.writerow([*row, diff])
    np.savetxt(
        output / "root.csv",
        np.column_stack([z["phase_s"][:-1], p, ref]),
        header="time_s,native_mmHg,pmr_mmHg",
        comments="",
        delimiter=",",
    )
    (output / "comparison.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )
    print(report)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    for k in ("src", "pmr", "case", "raw", "output"):
        cli.add_argument(k, type=Path)
    cli.add_argument("--key", choices=["86", "218"], default="86")
    compare(**vars(cli.parse_args()))
