"""Exercise actual CLI selection, device visibility and staged outputs."""
from pathlib import Path
import math
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
EXE = Path(sys.argv[1]).resolve()
CUDA_BUILD = sys.argv[2] == "ON"


def run(work, backend=None, failure=None, hide_device=False):
    args = [EXE, "-i", "case.yaml"]
    if backend is not None:
        args += ["--backend", backend]
    env = dict(os.environ, OMP_NUM_THREADS="2")
    if hide_device:
        env["CUDA_VISIBLE_DEVICES"] = "-1"
    proc = subprocess.run(args, cwd=work, env=env, capture_output=True, timeout=60)
    text = (proc.stdout + proc.stderr).decode(errors="replace")
    if failure:
        if not proc.returncode or failure not in text:
            raise AssertionError(text)
        if (work / "results").exists() or list(work.glob(".artery-run-*")):
            raise AssertionError("failed backend published output")
    elif proc.returncode and any(message in text for message in (
            "no CUDA-capable device is detected", "CUDA driver version is insufficient")):
        print(text)
        sys.exit(77)
    elif proc.returncode or "program ok!" not in text:
        raise AssertionError(text)
    return text


def compare(a, b, fields, *, limits=None):
    paths = sorted(p.name for p in a.glob("*.dat"))
    if len(paths) != fields or paths != sorted(p.name for p in b.glob("*.dat")):
        raise AssertionError("different field sets")
    for name in paths:
        rows = [(directory / name).read_text().splitlines() for directory in (a, b)]
        if not rows[0] or len(rows[0]) != len(rows[1]):
            raise AssertionError(f"sample count mismatch for {name}")
        for left, right in zip(*rows):
            x, y = left.split(), right.split()
            if limits is None:
                close = math.isclose(float(x[2]), float(y[2]), rel_tol=2.e-8, abs_tol=2.e-10)
            else:
                field = Path(name).stem.rsplit("_", 1)[1]
                close = abs(float(x[2])-float(y[2])) <= limits[field]
            if x[:2] != y[:2] or not close:
                raise AssertionError(f"{name} mismatch {left!r} vs {right!r}")


def check_pulse(work):
    work.mkdir()
    source = ROOT / "examples/cuda"
    shutil.copyfile(source / "pulse.yaml", work / "case.yaml")
    shutil.copy(source / "pulse.txt", work)
    log = run(work)
    if "Backend: cuda" not in log or "Completed 512 steps" not in log:
        raise AssertionError(log)
    for field in ("A", "Q", "P", "C", "U", "WSS"):
        lines = (work / f"results/tube_{field}.dat").read_text().splitlines()
        if len(lines) != 32*8:
            raise AssertionError(f"incomplete pulse output for {field}")
        history = {}
        for line in lines:
            t, x, value = map(float, line.split())
            if not all(map(math.isfinite, (t, x, value))):
                raise AssertionError(f"nonfinite pulse output for {field}")
            history.setdefault(x, []).append((value, t))
        positions = sorted(history)
        if len(positions) != 8 or any(len(rows) != 32 for rows in history.values()):
            raise AssertionError("incomplete pulse probes")
        if field == "P":
            # The peak travels about 2 mm in this short window. Allow two
            # sample intervals for discretization and finite amplitude.
            c0 = math.sqrt(2*700000*.0003/(3*1060*.003))
            for x in positions[:4]:
                peak, time = max(history[x])
                if peak < 10933+200 or abs(time-(.000128+x/c0)) > 32.e-6:
                    raise AssertionError(f"unexpected pulse arrival at {x}: {peak} Pa, {time} s")
        if field in ("P", "Q"):
            rest = 10933. if field == "P" else 0.
            if any(abs(v-rest) > 1.e-9 for v, _ in history[positions[-1]]):
                raise AssertionError(f"spurious distal wave in {field}")


def check_heart(work):
    work.mkdir()
    case = work / "case.yaml"
    # 2*131 steps cross four full graphs plus a short final graph. Only
    # the second cycle and multiples of 3 should emit vessel snapshots.
    config = """blood: {rho: 1060, mu: 0.004}
solver:
  Period: 0.004
  cycles: 2
  nsteps: 131
  outputCycles: 1
  OUTPUTNSTEP: 3
write_results: [P, A, Q, U, C, WSS]
network:
  - {label: root, sn: 1, tn: 2, L: 0.04, M: 33, R0: 0.015, Pext: 7332.71, inlet: heart}
  - {label: one, sn: 2, tn: 3, L: 0.08, M: 74, R0: 0.011, Pext: 7332.71,
     outletType: wk3, R_TOT: 260000000, Cc: 4.e-9}
  - {label: two, sn: 2, tn: 4, L: 0.05, M: 45, R0: 0.008, Pext: 7332.71,
     outletType: wk3, R_TOT: 450000000, Cc: 3.e-9}
"""
    for folder, backend, extra, expected in (
            ("cpu", "cpu", "", None),
            ("gpu", "cuda", "", "resident"),
            ("off", "cuda", "cudaHeartTree: false", "hybrid"),
            ("compliance", "cuda", "trackC0D: true", "hybrid")):
        case.write_text(config.replace("solver:", f"solver:\n  {extra}"), encoding="utf-8")
        log = run(work, backend)
        if "Completed 262 steps" not in log or (expected and f"CUDA heart path: {expected}" not in log):
            raise AssertionError(log)
        dest = work / folder
        (work / "results").rename(dest)
        rows = (dest / "heart0D.dat").read_text().splitlines()
        pressure = (dest / "root_P.dat").read_text().splitlines()
        if len(rows)!=262 or len(pressure)!=44*5:
            raise AssertionError(f"{folder}: bad heart or vessel sample count")
        if backend == "cpu":
            reference = rows
        else:
            for a, b in zip(reference, rows):
                lhs, rhs = a.split(), b.split()
                if len(rhs)!=7 or lhs[0]!=rhs[0] or any(
                        not math.isclose(float(x), float(y), rel_tol=2.e-9, abs_tol=2.e-9)
                        for x, y in zip(lhs[1:], rhs[1:])):
                    raise AssertionError(f"{folder}: heart history mismatch: {a} vs {b}")
        (dest / "heart0D.dat").rename(work / f"{folder}.dat")
        if backend != "cpu":
            # SI thresholds mirror cuda_heart_tree.cpp. A and Q have a
            # 1e-10 text quantum, so their tighter checks run in memory.
            compare(work / "cpu", dest, 18, limits={
                "A": 2.e-10, "Q": 2.e-10, "P": 1.e-5, "U": 2.e-9, "C": 2.e-9, "WSS": 2.e-8})

    # Each option independently needs host boundary or sampling state.
    for folder, src in (
            ("mean", config.replace("outletType: wk3,", "outletType: wk3, wk3_integration: exponential_mean,")),
            ("faces", config.replace("[P, A,", "[Pface, Qface, P, A,")),
            ("end", config.replace("solver:", "solver:\n  output_cycle_end: true")),
            ("cycles", config.replace("solver:", "solver:\n  cycle_diagnostics: true"))):
        case.write_text(src, encoding="utf-8")
        if "CUDA heart path: hybrid" not in run(work, "cuda"):
            raise AssertionError(f"{folder}: expected hybrid mode")
        dest = work / folder
        (work / "results").rename(dest)
        if folder == "end":
            rows = (dest / "root_P.dat").read_text().splitlines()
            if len(rows) != 45*5 or float(rows[-1].split()[0]) != 0.008:
                raise AssertionError("missing last-cycle endpoint")
        if folder == "faces" and len((dest / "root_Qface.dat").read_text().splitlines()) != 44*2:
            raise AssertionError("missing face samples")
        if folder == "cycles":
            rows = (dest / "cycle_diagnostics.csv").read_text().splitlines()[1:]
            if len(rows) != 6 or not all(abs(float(row.split(",")[14])) < 1.e-14 for row in rows):
                raise AssertionError("cycle-end cell volumes do not match the face fluxes")

    # Failure must preserve a previously published result, including when
    # initialization rejected the very first fixed step on the device.
    result = work / "results"
    result.mkdir()
    (result / "heart0D.dat").write_text("preserve")
    for src, message in (
            (config.replace("nsteps: 131", "nsteps: 1"), "Fixed dt violates CFL"),
            (config.replace("solver:", "solver:\n  cudaHeartTree: bad"), "solver.cudaHeartTree")):
        case.write_text(src, encoding="utf-8")
        proc = subprocess.run([EXE, "-i", "case.yaml", "--backend", "cuda"], cwd=work,
                              capture_output=True, timeout=60, env=dict(os.environ, OMP_NUM_THREADS="2"))
        text = (proc.stdout+proc.stderr).decode(errors="replace")
        if not proc.returncode or message not in text:
            raise AssertionError(text)
        if ((result / "heart0D.dat").read_text()!="preserve" or len(list(result.iterdir()))!=1
                or list(work.rglob(".artery-run-*"))):
            raise AssertionError("failed CUDA graph published output")


def exercise(work):
    vein = ROOT / "input/vein"
    case = work / "case.yaml"
    shutil.copy(vein / "inlet_pressure.dat", work)
    original = (vein / "vein.yaml").read_text(encoding="utf-8")
    case.write_text("network: []\n", encoding="utf-8")
    run(work, "cpu", "Expected solver mapping")
    case.write_text(original, encoding="utf-8")
    run(work, "unknown", "solver.backend")
    configured = original.replace("solver:", "solver:\n  backend: cuda")
    case.write_text(configured, encoding="utf-8")
    run(work, failure="CUDA" if CUDA_BUILD else "EONCARDIO1D_ENABLE_CUDA", hide_device=True)
    for scheme in ("ghr_hll", "reymond", "kroon", "dissection"):
        case.write_text(configured.replace("backend: cuda", f"backend: cuda\n  scheme: {scheme}"),
                        encoding="utf-8")
        run(work, failure="CUDA requires solver.scheme")
    case.write_text(configured, encoding="utf-8")
    if "Backend: cpu" not in run(work, "cpu", hide_device=True):
        raise AssertionError("CLI did not override YAML")
    (work / "results").rename(work / "cpu")
    if not CUDA_BUILD:
        return
    if "Backend: cuda" not in run(work):
        raise AssertionError("YAML did not select CUDA")
    compare(work / "cpu", work / "results", 5)
    check_pulse(work / "pulse")
    check_heart(work / "heart")
    (work / "results").rename(work / "vein")
    # Exercise packed, nonuniform vessel sizes, time-dependent external load,
    # monitor and junction diagnostics with a short fixed-step cuff cycle.
    cuff = ROOT / "input/cuff"
    shutil.copy(cuff / "pressure.txt", work)
    config = (cuff / "arm.yaml").read_text(encoding="utf-8")
    config = config.replace("results_arm", "results").replace("Period: 1, cycles: 8", "Period: 0.04, cycles: 1, nsteps: 500")
    config = config.replace("start_s: 1, inflate_s: 2, hold_s: 1, deflate_s: 3, peak_mmhg: 150",
                            "start_s: 0.005, inflate_s: 0.01, hold_s: 0.005, deflate_s: 0.015, peak_mmhg: 20")
    config = config.replace("Ccfl: 0.45", "Ccfl: 0.45, cuffMonitor: true")
    case.write_text(config, encoding="utf-8")
    (work / "pressure.txt").write_text("0 12665.59\n")
    run(work)
    (work / "results").rename(work / "arm")
    run(work, "cuda")
    compare(work / "arm", work / "results", 15)
    for name in ("cuff.csv", "cuff_nodes.csv", "cuff_segments.csv", "junctions.csv"):
        rows = [(work / folder / name).read_text().splitlines() for folder in ("arm", "results")]
        if len(rows[0]) < 2 or len(rows[0]) != len(rows[1]) or rows[0][0] != rows[1][0]:
            raise AssertionError(f"{name} column or sample count mismatch")
        for l, r in zip(rows[0][1:], rows[1][1:]):
            if len(l.split(",")) != len(r.split(",")):
                raise AssertionError(f"{name} different column counts")
            for x, y in zip(l.split(","), r.split(",")):
                if x != y and not math.isclose(float(x), float(y), rel_tol=1.e-7, abs_tol=1.e-9):
                    raise AssertionError(f"{name} mismatch {l!r} vs {r!r}")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp) / "血流计算"
        work.mkdir()
        exercise(work)
