"""Reproduce a 30-minute hydraulic comparison with otherwise identical feedback."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[1]


def run(executable, folder, every):
    cfg = yaml.safe_load((ROOT / "examples/regulatedLong.yaml").read_text(encoding="utf-8"))
    # Keep the change threshold out of this comparison. Record 20 points per period.
    cfg["regulation"].update(updateCycles=int(every), radiusTolerance=0.0)
    cfg["microcirculation"]["outputEvery"] = 50
    stem = "every" if every else "auto"
    (folder / f"{stem}.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8")
    result = subprocess.run([str(executable), stem + ".yaml", stem + ".csv", "--benchmark"],
                            cwd=folder, text=True, capture_output=True)
    print(result.stdout, flush=True)
    if result.returncode:
        raise RuntimeError(result.stderr or f"solver exited with {result.returncode}")
    timing = next(line.split() for line in result.stdout.splitlines() if line.startswith("EON_SECONDS "))
    trace = np.genfromtxt(folder / f"{stem}.csv", names=True, delimiter=",")
    ledger = np.genfromtxt(folder / f"{stem}.regulation.csv", names=True, delimiter=",")
    for data in (trace, ledger):
        if any(not np.isfinite(data[key]).all() for key in data.dtype.names):
            raise ValueError("nonfinite data in " + stem)
    if len(trace) != 45000 or len(ledger) != 4500:
        raise ValueError("expected 2250 cycles with two outlets and 20 samples per cycle")
    timing = {"setup_s": float(timing[1]), "stepping_s": float(timing[2]),
              "max_abs_sampled_volume_residual_m3": float(np.max(np.abs(trace["residual1D_m3"])))}
    return trace, ledger, timing


def figure(folder, auto, every, a, b):
    """Optional overview of the first three minutes, when the changes are largest."""
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib import font_manager
    font = next((name for name in ("Microsoft YaHei", "Noto Sans CJK SC", "PingFang SC")
                 if name in font_manager.get_font_names()), None)
    if font:
        plt.rcParams["font.family"] = font
    def label(zh, en):
        return zh if font else en
    fig, axes = plt.subplots(nrows=1, ncols=2, figsize=(11.2, 4.0), layout="constrained")
    axes[0].set_title(label("直流阻力占初值的百分比", "DC resistance relative to baseline (%)"),
                      loc="left", pad=16, fontsize=13)
    axes[1].set_title(label("每拍最大采样压力差的绝对值 (Pa)", "Peak sampled pressure difference per beat (Pa)"),
                      loc="left", pad=16, fontsize=13)
    for node, name, color in ((2, "RCRL", "#0b8076"), (4, "singleTree", "#b85624")):
        for reference, data in ((False, a), (True, b)):
            sub = data[data["node"] == node][:225]
            t = np.r_[0, sub["time_s"]]
            r = np.r_[100, 100*sub["resistance_Pa_s_m3"] / sub["initial_resistance_Pa_s_m3"]]
            if reference:
                axes[0].plot(t, r, "--", color=color, linewidth=1.4)
            else:
                axes[0].step(t, r, where="post", color=color, linewidth=1.8)
        p = f"P{node}_Pa"
        dp = np.abs(auto[p] - every[p]).reshape((-1, 20)).max(axis=1)
        axes[1].plot(sub["time_s"], dp[:225], color=color, label=name, linewidth=1.65)
    axes[0].plot([], [], color="#354a60", label=label("每 37 拍", "Every 37 beats"))
    axes[0].plot([], [], "--", color="#354a60", label=label("逐拍", "Every beat"))
    for ax in axes:
        ax.set(xlim=(0, 180), xticks=range(0, 181, 30), xlabel=label("时间 (s)", "Time (s)"))
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#e3eaef")
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["bottom", "left"]].set_color("#a2b1bd")
        ax.tick_params(colors="#41566b", length=3)
        ax.legend(loc="upper right", frameon=False, fontsize=9)
    fig.savefig(folder / "intervals.png", dpi=160, facecolor="white")
    plt.close(fig)


def audit(executable, folder, plot=False):
    folder.mkdir(parents=True, exist_ok=False)
    auto, a, ta = run(executable, folder, False)
    every, b, tb = run(executable, folder, True)
    np.testing.assert_array_equal(auto["time_s"], every["time_s"])
    report = {"example": "regulatedLong.yaml", "T_s": 0.8, "tau_s": 300, "duration_s": 1800,
              "radiusTolerance": 0, "samples_per_beat": 20, "auto": ta, "every": tb,
              "outlets": {}}
    for node, name in ((2, "RCRL"), (4, "singleTree")):
        sparse, dense = a[a["node"] == node], b[b["node"] == node]
        for data, interval in ((sparse, 37), (dense, 1)):
            np.testing.assert_array_equal(data["cycle"], np.arange(1, 2251))
            np.testing.assert_array_equal(data["update_cycles"], np.full(2250, interval))
            np.testing.assert_array_equal(data["updated"], data["cycle"] % interval == 0)
            np.testing.assert_array_equal(data["updates"], data["cycle"] // interval)
        error = np.abs(sparse["resistance_Pa_s_m3"] / dense["resistance_Pa_s_m3"] - 1)
        p, q = f"P{node}_Pa", f"Q{node}_out_m3s"
        dp, dq = auto[p] - every[p], auto[q] - every[q]
        report["outlets"][name] = {
            "node": node, "auto_updates": int(sparse["updates"][-1]),
            "every_updates": int(dense["updates"][-1]),
            "max_relative_R_error": float(np.max(error)),
            "final_relative_R_error": float(error[-1]),
            "rms_pressure_error_Pa": float(np.sqrt(np.mean(dp**2))),
            "max_abs_pressure_error_Pa": float(np.max(np.abs(dp))),
            "rms_flow_error_m3_s": float(np.sqrt(np.mean(dq**2))),
            "max_abs_flow_error_m3_s": float(np.max(np.abs(dq))),
        }
    summary = json.dumps(report, indent=2, allow_nan=False)
    (folder / "summary.json").write_text(summary + "\n", encoding="utf-8")
    if plot:
        figure(folder, auto, every, a, b)
    print(summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path, help="path to eon-micro")
    parser.add_argument("output", type=Path, help="new directory for traces, settings and summary.json")
    parser.add_argument("--plot", action="store_true", help="also render intervals.png using matplotlib")
    args = parser.parse_args()
    audit(args.solver.resolve(strict=True), args.output.resolve(), args.plot)
