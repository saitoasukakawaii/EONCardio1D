"""Compare complete CPU and CUDA runs of the same EONCardio1D executable.

Requires PyYAML. Timings are process wall time, including startup and text I/O.
Each pair is checked before its times can enter the summary.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import statistics
import subprocess
import tempfile
import time

import yaml

ROOT = Path(__file__).resolve().parents[1]
CASES = {
    "cca": "input/cca/cca.yaml",
    "adan17": "input/adan17/adan17.yaml",
    "heart55": "input/jcjWK55heart/jcjWK55.yaml",
    "fine": "examples/cuda/pulse.yaml",
}
FIELDS = ("P", "A", "Q", "U", "C", "WSS")
# Text snapshots have ten digits after the decimal point. Check absolute
# SI errors separately instead of dividing by near-zero flows.
TOLERANCE = {"P": 1.e-2, "A": 2.e-10, "Q": 2.e-10, "U": 2.e-6,
             "C": 2.e-6, "WSS": 1.e-5, "time": 2.e-9}


def prepare(work, case, threads, protocol="single"):
    source = ROOT / CASES[case]
    cfg = yaml.safe_load(source.read_text(encoding="utf-8"))
    if case == "heart55" and protocol == "original":
        # Leave the 10-cycle file byte-for-byte intact. Thread count is set
        # in the environment and the backend is selected on the CLI.
        shutil.copyfile(source, work / "case.yaml")
        return len(cfg["network"])
    cfg.pop("tuneWindKessel", None)
    cycles = cfg["solver"]["cycles"] if case == "heart55" and protocol == "dense" else 1
    cfg["solver"].update(cycles=cycles, outputCycles=0, OMP_NUM_THREADS=threads)
    if case != "fine":
        cfg["solver"]["OUTPUTNSTEP"] = 51
    cfg["write_results"] = list(FIELDS)
    cfg["outputDir"] = "results"
    for v in cfg["network"]:
        if "inlet file" in v:
            shutil.copyfile(source.parent / v["inlet file"], work / v["inlet file"])
    (work / "case.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8")
    return len(cfg["network"])


def run(exe, case, backend, threads, work, protocol="single"):
    work.mkdir()
    vessels = prepare(work, case, threads, protocol)
    source = (work / "case.yaml").read_bytes()
    config = yaml.safe_load(source)
    expected_fields = sorted("U" if x=="u" else x for x in config["write_results"])
    env = {**os.environ, "OMP_DYNAMIC": "FALSE", "OMP_NUM_THREADS": str(threads)}
    start = time.perf_counter()
    result = subprocess.run([exe, "-i", "case.yaml", "--backend", backend],
                            cwd=work, env=env,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=600)
    seconds = time.perf_counter() - start
    text = result.stdout.decode(errors="replace")
    (work / "run.log").write_text(text, encoding="utf-8")
    steps = re.search(r"Completed (\d+) steps at t=(\S+)", text)
    device = re.search(r"Backend: cuda \((.+), FP64, (\d+) vessels, (\d+) cells\)", text)
    resident = re.search(r"CUDA heart path: resident, (\d+) bifurcations, (\d+) WK3, (\d+) steps per graph", text)
    team = re.search(r"OpenMP threads: requested=\d+, max=(\d+)", text)
    if (result.returncode or not steps or f"Backend: {backend}" not in text or
            (backend == "cuda" and not device)):
        raise RuntimeError(text[-2000:])
    files = sorted(p.name for p in (work / "results").glob("*_*.dat"))
    expected = sorted(f"{v['label']}_{field}.dat"
                      for v in config["network"] for field in expected_fields)
    if files != expected:
        raise ValueError("incomplete field set")
    digest = hashlib.sha256()
    for path in sorted((work / "results").glob("*.dat")):
        digest.update(path.name.encode("utf-8"))
        digest.update(path.read_bytes())
    solver = config["solver"]
    if float(steps[2]) != solver["cycles"]*solver.get("Period", 1.):
        raise ValueError("incomplete simulation")
    return dict(seconds=seconds, steps=int(steps[1]), final_time=float(steps[2]),
                threads=int(team[1]) if team else 1, device=device[1] if device else None,
                input_sha256=hashlib.sha256(source).hexdigest(), fields=expected_fields,
                results_sha256=digest.hexdigest(),
                graph=dict(forks=int(resident[1]), outlets=int(resident[2]),
                           steps_per_graph=int(resident[3])) if resident else None,
                vessels=vessels, cells=int(device[3]) if device else None)


def heart_sample_times(work):
    # Derive the expected sampling clock independently from the full heart
    # history. Matching omissions in both sets of vessel files must fail too.
    solver = yaml.safe_load((work / "case.yaml").read_bytes())["solver"]
    first = solver.get("outputCycles", solver["cycles"]-1)*solver.get("Period", 1.)
    stride = solver.get("OUTPUTNSTEP", 1000)
    with (work / "results" / "heart0D.dat").open() as history:
        times = [float(row.split()[0]) for step, row in enumerate(history, 1) if step % stride == 0]
    return [t for t in times if t >= first]


def compare(cpu, cuda, case, steps, expected_times=None):
    worst = {"time": 0.}
    for path in sorted((cpu / "results").glob("*_*.dat")):
        field = path.stem.rsplit("_", 1)[1]
        worst.setdefault(field, 0.)
        left, right = [list(map(str.split, p.read_text().splitlines()))
                       for p in (path, cuda / "results" / path.name)]
        if not left or len(left) != len(right):
            raise ValueError(f"different sample counts in {path.name}")
        if expected_times is not None:
            # All 55 vessels in the reference case have five distinct probes.
            if len(left) != 5*len(expected_times) or len({row[1] for row in left[:5]}) != 5:
                raise ValueError(f"incomplete heart55 probe history in {path.name}")
        for j, (a, b) in enumerate(zip(left, right)):
            if len(a) != 3 or len(b) != 3 or a[1] != b[1]:
                raise ValueError(f"different sampling coordinates in {path.name}")
            if expected_times is not None and (a[1] != left[j%5][1] or
                    not abs(float(a[0])-expected_times[j//5]) <= TOLERANCE["time"]):
                raise ValueError(f"wrong probe or sampling time in {path.name}")
            for i, key in ((0, "time"), (2, field)):
                delta = abs(float(a[i])-float(b[i]))
                if not delta <= TOLERANCE[key]:
                    raise ValueError(f"{path.name} {key} mismatch: {a} vs {b}")
                worst[key] = max(worst[key], delta)
    if case == "heart55":
        # The heart file has one time and six values of different units
        # per integrator step. Compare all of them on a mixed abs/rel scale.
        rows = [(work / "results" / "heart0D.dat").read_text().splitlines()
                for work in (cpu, cuda)]
        if any(len(r) != steps for r in rows):
            raise ValueError("incomplete 0D heart history")
        worst["heart_scaled"] = 0.
        previous = 0.
        for a, b in zip(*rows):
            ref, val = list(map(float, a.split())), list(map(float, b.split()))
            if len(ref) != 7 or len(val) != 7 or not abs(ref[0]-val[0]) <= TOLERANCE["time"]:
                raise ValueError("different 0D heart sampling")
            if ref[0] <= previous:
                raise ValueError("non-increasing 0D heart history")
            previous = ref[0]
            worst["time"] = max(worst["time"], abs(ref[0]-val[0]))
            for x, y in zip(ref[1:], val[1:]):
                error = abs(x-y)/max(1., abs(x))
                if not error <= 2.e-8:
                    raise ValueError(f"heart0D.dat mismatch: {a} vs {b}")
                worst["heart_scaled"] = max(worst["heart_scaled"], error)
    return worst


def benchmark(exe, case, threads, repeat, protocol="single", require_resident=False, keep_last=None):
    times = {"cpu": [], "cuda": []}
    hashes = {"cpu": [], "cuda": []}
    errors = {}
    for index in range(repeat):
        with tempfile.TemporaryDirectory(prefix="eon1d-") as tmp:
            root = Path(tmp)
            order = ("cpu", "cuda") if index%2 == 0 else ("cuda", "cpu")
            pair = {b: run(exe, case, b, threads, root / b, protocol) for b in order}
            cpu, cuda = pair["cpu"], pair["cuda"]
            if cpu["input_sha256"] != cuda["input_sha256"]:
                raise ValueError("different benchmark inputs")
            expected_times = None
            if case == "heart55" and require_resident:
                if not cuda["graph"] or cuda["graph"]["forks"]!=27 or cuda["graph"]["outlets"]!=28:
                    raise ValueError("expected resident 55-vessel CUDA heart graph")
                if cuda["vessels"] != 55 or cuda["cells"] != 7415:
                    raise ValueError("unexpected heart55 mesh")
                if cpu["threads"] != threads or cuda["threads"] != threads:
                    raise ValueError("requested OpenMP team unavailable")
                expected_times = heart_sample_times(root / "cpu")
            if (cpu["steps"] != cuda["steps"] or cpu["final_time"] != cuda["final_time"] or
                    not math.isfinite(cpu["final_time"])):
                raise ValueError("different integration clocks")
            for key, value in compare(root / "cpu", root / "cuda", case, cpu["steps"],
                                      expected_times).items():
                errors[key] = max(errors.get(key, 0.), value)
            for b in order:
                times[b].append(pair[b]["seconds"])
                hashes[b].append(pair[b]["results_sha256"])
                if case=="heart55" and require_resident and hashes[b][-1]!=hashes[b][0]:
                    raise ValueError(f"{b} heart55 output changed across repetitions")
            print(f"{case} {index+1}/{repeat} CPU ({cpu['threads']}T) {cpu['seconds']:.4f}s "
                  f"CUDA {cuda['seconds']:.4f}s", flush=True)
            if keep_last is not None and index+1 == repeat:
                shutil.copytree(root, keep_last / case)
    medians = {key: statistics.median(values) for key, values in times.items()}
    heart_error = errors.pop("heart_scaled", None)
    return dict(case=case, cpu_threads=cpu["threads"], device=cuda["device"],
                protocol=protocol, input_sha256=cpu["input_sha256"], fields=cpu["fields"],
                graph=cuda["graph"], samples_per_probe=len(expected_times) if expected_times else None,
                executable_sha256=hashlib.sha256(exe.read_bytes()).hexdigest(),
                results_sha256=hashes,
                vessels=cuda["vessels"], cells=cuda["cells"], steps=cpu["steps"],
                final_time_s=cpu["final_time"], times_s=times, median_s=medians,
                speedup=medians["cpu"]/medians["cuda"], max_abs_error=errors,
                max_scaled_heart_error=heart_error)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("--cases", nargs="+", choices=CASES, default=list(CASES))
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--heart-protocol", choices=("single", "original", "dense"), default="single",
                        help="heart55: one cycle and six fields, unmodified YAML, or all cycles and six fields")
    parser.add_argument("--require-resident", action="store_true",
                        help="reject hybrid heart55 runs or an unavailable OpenMP team")
    parser.add_argument("--min-speedup", type=float, default=0.,
                        help="fail after writing results if any median speedup is below this value")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--keep-last", type=Path,
                        help="save the last verified pair of inputs, logs and results under DIR/<case>/")
    args = parser.parse_args()
    if min(args.threads, args.repeat) < 1:
        parser.error("threads and repeat must be positive")
    if not math.isfinite(args.min_speedup) or args.min_speedup<0.:
        parser.error("min-speedup must be finite and nonnegative")
    if (args.require_resident or args.heart_protocol!="single") and "heart55" not in args.cases:
        parser.error("heart options require heart55 in --cases")
    if args.keep_last and any((args.keep_last / c).exists() for c in args.cases):
        parser.error("--keep-last requires a new destination for each case")
    results = []
    for case in args.cases:
        protocol = args.heart_protocol if case=="heart55" else "single"
        record = benchmark(args.executable.resolve(strict=True), case, args.threads, args.repeat,
                           protocol, args.require_resident, args.keep_last)
        print(f"{case} speedup {record['speedup']:.3f}x, max |dP| {record['max_abs_error']['P']:.3g} Pa")
        results.append(record)
    if args.output:
        args.output.write_text(json.dumps(results, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    if any(record["speedup"] < args.min_speedup for record in results):
        parser.exit(1, f"median speedup below {args.min_speedup}x\n")


if __name__ == "__main__":
    main()
