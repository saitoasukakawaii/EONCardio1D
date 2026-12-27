"""Optional calibration of two T16 gains and initial stressed volume.
Only three aggregate Table 6 targets enter. Figure 4 is never read.
"""

import argparse
import csv
import json
import subprocess
from pathlib import Path

import numpy as np

from mynard_settings import CONVENTIONS, settings

TARGET = np.array([6.2, 97.0, 15.0])
LO = np.array([0.35, 0.20, -180.0])
HI = np.array([1.35, 1.35, 460.0])


def perturb(grid, values, dest):
    params = np.array(values, dtype=float)
    if params.shape != (3,) or not np.all(
        np.isfinite(params) & (params >= LO) & (params <= HI)
    ):
        raise ValueError("calibration bounds")
    lines = (grid / "network.dat").read_text().splitlines()
    n, m, *_ = map(int, lines[0].split())
    with (grid / "dofs.csv").open() as f:
        nodes = list(csv.DictReader(f))
    if len(nodes) != n:
        raise ValueError("input node count")
    # Distal capacitances of systemic beds. No geometry or coronary edits.
    veins = {
        k + "@v"
        for k in [
            "Brain",
            "Face/Neck",
            "RShoulder",
            "LShoulder",
            "RArm",
            "LArm",
            "Chest",
            "RKidney",
            "LKidney",
            "Liver",
            "Pelvis",
            "RUpLeg",
            "LUpLeg",
            "RLowLeg",
            "LLowLeg",
        ]
    }
    idx = [int(v["id"]) for v in nodes if v["label"] in veins]
    if len(idx) != 15:
        raise ValueError("venous subset")
    shift = params[2] / sum(float(nodes[i]["compliance"]) for i in idx)
    for i in idx:
        p, c = lines[1 + i].split()
        lines[1 + i] = f"{float(p) + shift} {c}"
    counts = [0, 0]
    for i in range(n + 1, n + m + 1):
        a, b, t, *v = lines[i].split()
        if t != "2":
            continue
        name = nodes[int(a)]["label"]
        # Supplemental entries 28-56 are lung beds.
        j = int(name.startswith(("LI", "LS", "RI", "RS")) and "_" in name)
        counts[j] += 1
        lines[i] = " ".join([a, b, t, str(float(v[0]) * params[j]), v[1]])
    if counts != [19, 29]:
        raise ValueError("bed classification")
    with dest.open("x") as f:
        f.write("\n".join(lines) + "\n")


def simulate(grid, exe, out, x, steps, beats, mode="erratum"):
    data = out.with_suffix(".dat")
    perturb(grid, x, data)
    subprocess.run(
        [exe.resolve(), data, out, str(beats), str(steps), "0", "1", mode], check=True
    )
    cfg = settings(out, beats)
    if (cfg["mode"], cfg["steps"], cfg["pzf_mmHg"], cfg["compression_scale"]) != (mode, steps, 0., 1.):
        raise ValueError("unexpected calibration controls")
    with (out / "cycles.csv").open() as f:
        beat = list(csv.DictReader(f))[-1]
    with (out / "signals.csv").open() as f:
        names = next(csv.reader(f))
        z = np.loadtxt(
            f, delimiter=",", usecols=[names.index("P_AoRt"), names.index("P_MPA")]
        )
    return np.array([0.075 * float(beat["SVav"]), *z[-801:-1].mean(0)])


def run(grid, exe, out, steps=1600, beats=40, apply=None, mode="erratum"):
    if mode not in CONVENTIONS or beats < 2:
        raise ValueError("calibration requires a known mode and at least two beats")
    out.mkdir()
    fitted_mode = mode
    if apply:
        previous = json.loads(apply.read_text())
        x = previous["parameters"]
        fitted_mode = previous.get("fitted_mode", previous.get("mode", "unknown"))
        z = simulate(grid, exe, out / "simulation", x, steps, beats, mode)
    else:
        history = []

        def evaluate(x):
            path = out / f"iteration{len(history):02d}"
            q = simulate(grid, exe, path, x, steps, beats, mode)
            history.append([*x, *q])
            print(len(history), x, q, flush=True)
            with (out / "history.csv").open("w") as f:
                w = csv.writer(f)
                w.writerow(
                    [
                        "systemic",
                        "pulmonary",
                        "extra_ml",
                        "CO_L_min",
                        "Ao_mmHg",
                        "PT_mmHg",
                    ]
                )
                w.writerows(history)
            return q

        x = np.array([0.65, 0.48, 160.0])
        z = evaluate(x)
        h = np.array([0.04, 0.06, 40.0])
        jac = np.column_stack(
            [(evaluate(x + dx) - z) / step for dx, step in zip(np.diag(h), h)]
        )
        for _ in range(6):
            if max(abs(z / TARGET - 1)) < 0.001:
                break
            step = np.linalg.solve(jac, TARGET - z)
            next_x = np.clip(x + step, LO, HI)
            dx = next_x - x
            if np.linalg.norm(dx) < 1.0e-8:
                break
            q = evaluate(next_x)
            jac += np.outer(q - z - jac @ dx, dx) / (dx @ dx)
            x, z = next_x, q
        x = x.tolist()
    record = {
        "parameters": x,
        "target": TARGET.tolist(),
        "result": z.tolist(),
        "mode": mode,
        "fitted_mode": fitted_mode,
        "applied": bool(apply),
        "max_relative_error": float(max(abs(z / TARGET - 1))),
        "calibrated": bool(max(abs(z / TARGET - 1)) < .001),
        "paper_qualified": False,
        "steps": steps,
        "beats": beats,
    }
    (out / "fit.json").write_text(json.dumps(record, indent=2, allow_nan=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ["grid", "exe", "out"]:
        p.add_argument(k, type=Path)
    p.add_argument("--steps", type=int, default=1600)
    p.add_argument("--beats", type=int, default=40)
    p.add_argument("--apply", type=Path)
    p.add_argument("--mode", choices=sorted(CONVENTIONS), default="erratum")
    run(**vars(p.parse_args()))
