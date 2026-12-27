"""Compare periodic-tree outlet histories, raw spectra and complete network outputs."""
import argparse
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[1] / "input"


def rms(x):
    return float(np.sqrt(np.mean(x*x)))


def run(exe, root, directory, mode, n, threads, network=False, old=False):
    source = ROOT / ("jcjST55/jcjST55.yaml" if network else "cca_ST/cca.yaml")
    cfg = yaml.safe_load(source.read_text())
    work = root / directory
    work.mkdir()
    cfg.update(write_results=["P", "Q"] if network else [], outputDir="out")
    cfg["solver"].update(nsteps=n, cycles=4 if network else 9, OUTPUTNSTEP=128)
    outlets = []
    for v in cfg["network"]:
        if "inlet file" in v:
            path = source.parent / v["inlet file"]
            shutil.copyfile(path, work/path.name)
        if v.get("outletType") == "st":
            if not old:
                v["tree_convolution"] = mode
            outlets.append(v["label"])
    (work/"case.yaml").write_text(yaml.safe_dump(cfg))
    with (work/"run.log").open("w") as log:
        proc = subprocess.run([exe, "-i", "case.yaml"], cwd=work, stdout=log,
                              stderr=subprocess.STDOUT, timeout=900,
                              env={**os.environ, "OMP_NUM_THREADS": str(threads), "OMP_DYNAMIC": "FALSE"})
    if proc.returncode:
        raise RuntimeError((work/"run.log").read_text()[-1200:])
    density = cfg["blood"]["rho"]
    t = cfg["solver"].get("Period", 1.)
    report = {"outlets": len(outlets), "n": n, "cycles": cfg["solver"]["cycles"]}
    traces = []
    spectral_error = 0.
    for label in outlets:
        path = work/"out"/label
        raw = np.loadtxt(f"{path}_pL.dat")
        p = raw[:, 1].reshape(-1, n)*(density*981./1.e4)
        if (p.shape[0] != report["cycles"] or not np.isfinite(raw).all()
                or not np.allclose(raw[:, 0], np.arange(1, p.size+1)*t/n, rtol=0., atol=1.e-9)):
            raise ValueError(f"{label} invalid pressure history")
        traces.append(p)
        if old:
            continue
        y = np.loadtxt(f"{path}_Y.dat")
        w, re, im = np.loadtxt(f"{path}_Zhat.dat").T
        if (len(y) != n or not np.allclose(w, (np.arange(n)-n//2)*math.tau/t)
                or not np.all(re > 0.)):
            raise ValueError(f"{label} invalid frequency grid or non-passive impedance")
        expected = density*.001*981./(10.*(re+1j*im))
        if n%2 == 0:
            expected[0] = expected[0].real
        actual = np.fft.fftshift(np.fft.fft(y))*(10.*t/n)
        error = float(np.max(np.abs(actual/expected - 1.)))
        if not error < 1.e-10:
            raise ValueError(f"{label} inconsistent impedance and kernel ({error})")
        spectral_error = max(spectral_error, error)
    if not old:
        report["max_spectral_relative_error"] = spectral_error
    pressure = np.array(traces)
    report["max_adjacent_beat_rms_pa"] = np.sqrt(
        np.mean(np.diff(pressure, axis=1)**2, axis=2)).max(axis=0).tolist()
    return pressure, report


def compare_fields(a, b):
    fields = {}
    for key in ("P", "Q"):
        files = sorted(a.glob(f"*_{key}.dat"))
        if len(files) != 55 or [p.name for p in files] != sorted(p.name for p in b.glob(f"*_{key}.dat")):
            raise ValueError("missing network outputs")
        worst = 0.
        for path in files:
            x, y = np.loadtxt(path), np.loadtxt(b/path.name)
            if (x.shape != y.shape or not np.isfinite(x+y).all()
                    or not np.array_equal(x[:, 0], y[:, 0])):
                raise ValueError(f"{path.name} output grids differ or contain nonfinite values")
            worst = max(worst, float(np.max(np.abs(x[:, 1:]-y[:, 1:]))))
        fields[key] = worst
    return fields


def audit(args, root):
    report = {"threads": args.threads}
    def case(tag, mode, n=16384, network=False, old=False):
        p, report[tag] = run(args.baseline if old else args.exe, root, tag, mode, n,
                             args.threads, network, old)
        return p
    even = case("carotid_direct", "direct")[0]
    fast = case("carotid_partitioned", "partitioned")[0]
    odd = case("carotid_odd", "auto", 16383)[0]
    grid = lambda n: np.arange(1, n+1)/n
    interp = np.interp(grid(16384), grid(16383), odd[-1], period=1.)
    report["carotid_odd_even_last_rms_pa"] = rms(interp-fast[-1])
    report["carotid_partitioned_max_pa"] = float(np.max(np.abs(even-fast)))
    if args.baseline:
        base = case("previous", "", old=True)[0]
        report["previous_vs_direct_rms_pa"] = [rms(a-b) for a, b in zip(base, even)]
    good = (report["carotid_odd_even_last_rms_pa"] < .01
            and report["carotid_partitioned_max_pa"] < .001
            and report["carotid_direct"]["max_adjacent_beat_rms_pa"][-1] < 1.e-4)
    if args.network:
        direct = case("network_direct", "direct", network=True)
        blocks = case("network_partitioned", "partitioned", network=True)
        fields = compare_fields(root/"network_direct/out", root/"network_partitioned/out")
        report["network_max_absolute_si"] = fields
        report["network_outlet_max_pa"] = float(np.max(np.abs(direct-blocks)))
        good &= (fields["P"] < .1 and fields["Q"] < 2.e-9
                 and report["network_outlet_max_pa"] < .01
                 and report["network_direct"]["outlets"] == 28
                 and report["network_direct"]["max_adjacent_beat_rms_pa"][-1] < .01)
    report["pass"] = good
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=lambda p: Path(p).resolve())
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--baseline", type=lambda p: Path(p).resolve(), help="pre-repair executable")
    parser.add_argument("--network", action="store_true")
    a = parser.parse_args()
    if a.threads < 1:
        parser.error("positive thread count required")
    with tempfile.TemporaryDirectory() as tmp:
        result = audit(a, Path(tmp))
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(0 if result["pass"] else 1)
