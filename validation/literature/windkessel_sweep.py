"""Tune native networks and independently cold-run each exported YAML.

Only artifact names and SHA256 references leave the study directory. Run in
a new directory so an aborted simulation cannot inherit an older result.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

from xiao_network import full_model, INLET, ROOT

HERE = Path(__file__).resolve().parent
CASES = {
    "cca": ("cca/cca.yaml", 30),
    "uta": ("uta_compare/uta.yaml", 30),
    "adan17": ("adan17/adan17.yaml", 48),
    "xiao20": (None, 36),
}

STRATEGIES = {
    "legacy": dict(reportLoads=True),
    "loose_shift": dict(warmStart="inlet_shift", finalLoadTol=1.),
    "checked": dict(finalLoadTol=.0001),
    "periodic": dict(warmStart="inlet_periodic"),
    "shift": dict(warmStart="inlet_shift"),
    "broyden": dict(update="broyden"),
    "combined": dict(update="broyden", warmStart="inlet_shift"),
    "tight": dict(update="broyden", warmStart="inlet_shift", tolerance=.001,
                  periodicTol=.0001, loadTol=.0002, maxCycles=80, maxIter=40),
    "exponential": dict(update="broyden", warmStart="inlet_shift"),
    "split": dict(update="broyden", warmStart="inlet_shift", splitTol=.001, maxCycles=60),
    "split_xiao": dict(warmStart="inlet_shift", splitTol=.001, maxCycles=60),
    "split_relaxed": dict(update="broyden", warmStart="inlet_shift", splitTol=.001,
                          splitRelaxation=.65, maxCycles=60),
    "split_tight": dict(update="broyden", warmStart="inlet_shift", splitTol=.0001,
                        tolerance=.001, periodicTol=.0001, loadTol=.0002, maxCycles=80, maxIter=40),
}
SOURCES = [
    "tuneWK.cpp", "Artery.cpp", "ArteryNode.cpp", "boundaryConditions.cpp",
    "RunOutput.cpp", "main.cpp", "NetworkStorage.cpp", "VesselPlan.cpp", "NodePlan.cpp",
    "include/VesselPlan.h", "include/Artery.h", "include/ArteryNode.h", "include/NodePlan.h",
    "include/RunOutput.h", "include/ConfigValue.h", "include/HllFlux.h", "include/limiters.h",
    "include/solverParameters.h", "include/inletProfile.h", "include/boundaryConditions.h",
    "include/eoncardio1d/TerminalPeriod.hpp", "include/eoncardio1d/FlowShare.hpp",
    "include/eoncardio1d/TerminalLoad.hpp", "include/eoncardio1d/CharacteristicReconstruction.hpp",
    "validation/literature/xiao_network.py", "validation/literature/windkessel_sweep.py",
]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_ids():
    return {path: sha(ROOT/path) for path in SOURCES}


def applies(name, strategy):
    return "splitTol" not in STRATEGIES[strategy] or name in ("adan17", "xiao20")


def case_setup(name, strategy):
    import yaml
    relative, _ = CASES[name]
    if relative is None:
        cfg = full_model(cycles=3, mode="xiao")
        # The standalone example opts into load shifting. Start each
        # comparison from the legacy algorithm, on all four networks.
        for key in ("warmStart", "update"):
            cfg["tuneWindKessel"].pop(key)
        inlet = INLET
    else:
        original = ROOT/"input"/relative
        cfg = yaml.safe_load(original.read_text())
        inlet = original.parent/cfg["network"][0]["inlet file"]
    if name == "cca":
        cfg["network"][0]["Pd"] = 10900.
        cfg["tuneWindKessel"] = dict(Pd=10900., Ps=16700., targetSide="outlet")
    if strategy == "exponential":
        for v in cfg["network"]:
            if v.get("outletType") == "wk3":
                v["wk3_integration"] = "exponential_mean"
    cfg["tuneWindKessel"].update(STRATEGIES[strategy])
    cfg["outputDir"] = "results"
    cfg["write_results"] = []
    return cfg, inlet


def launch(exe, folder, filename, threads=2):
    with (folder/"solver.log").open("w") as log:
        result = subprocess.run([str(exe), "-i", filename], cwd=folder, stdout=log,
                                stderr=subprocess.STDOUT, timeout=1800,
                                env=dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE",
                                         OMP_THREAD_LIMIT="8"))
    if result.returncode:
        raise RuntimeError(f"{folder}: {(folder/'solver.log').read_text()[-400:]}")


def inventory(settings, inlet):
    return {"case.yaml", inlet.name, settings["project_name"]+"_new.yaml", "tuneWK.log",
            "tuneWK_validation.log", "tuneWK_loads.csv", "hold/hold.yaml", "hold/"+inlet.name,
            "hold/results/cycle_diagnostics.csv"}


def completed(folder, case, strategy):
    import yaml
    settings, inlet = case_setup(case, strategy)
    files = json.loads((folder/"files.json").read_text())
    if (set(files) != inventory(settings, inlet) or any(sha(folder/k) != v for k, v in files.items())
            or sha(inlet) != files[inlet.name] or files[inlet.name] != files["hold/"+inlet.name]
            or yaml.safe_load((folder/"case.yaml").read_text()) != settings):
        raise ValueError(f"case inputs or evidence changed for {folder}")


def run_case(exe, directory, case, strategy, threads=2):
    import yaml
    final = directory/case/strategy
    if final.exists():
        raise FileExistsError(final)
    final.parent.mkdir(parents=True, exist_ok=True)
    # Interrupted or failed experiments retain their logs in a unique
    # scratch directory. --resume will only pick up completed trials.
    folder = Path(tempfile.mkdtemp(prefix="."+strategy+"-", dir=final.parent))
    settings, inlet = case_setup(case, strategy)
    shutil.copyfile(inlet, folder/inlet.name)
    (folder/"case.yaml").write_text(yaml.safe_dump(settings, sort_keys=False))
    launch(exe, folder, "case.yaml", threads)
    exported = folder/(settings["project_name"]+"_new.yaml")
    fresh = yaml.safe_load(exported.read_text())
    cold_cycles = fresh["solver"]["cycles"]
    periods = max(CASES[case][1], cold_cycles+15)
    # This separate process reads the exported physical parameters. Only
    # the reporting settings and length of the holdout may change.
    fresh["solver"].update(cycles=periods, outputCycles=periods-1, cycle_diagnostics=True)
    hold = folder/"hold"
    hold.mkdir()
    shutil.copyfile(inlet, hold/inlet.name)
    (hold/"hold.yaml").write_text(yaml.safe_dump(fresh, sort_keys=False))
    launch(exe, hold, "hold.yaml", threads)
    record = {path: sha(folder/path) for path in inventory(settings, inlet)}
    (folder/"files.json").write_text(json.dumps(record, sort_keys=True, indent=2)+"\n")
    folder.rename(final)
    print(case, strategy, "cold", cold_cycles, "holdout", periods, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--cases", nargs="+", choices=CASES, default=list(CASES))
    parser.add_argument("--strategies", nargs="+", choices=STRATEGIES, default=list(STRATEGIES))
    parser.add_argument("--threads", type=int, choices=(1, 2), default=2)
    parser.add_argument("--resume", action="store_true", help="reuse intact completed cases of the same run")
    args = parser.parse_args()
    exe = args.solver.resolve(strict=True)
    root = args.directory.resolve()
    if len(set(args.cases)) != len(args.cases) or len(set(args.strategies)) != len(args.strategies):
        parser.error("duplicate case or strategy")
    if not any(applies(n, s) for n in args.cases for s in args.strategies):
        parser.error("split correction requires a multi-outlet case")
    manifest = dict(solver=sha(exe), sources=source_ids(), cases=args.cases,
                    strategies=args.strategies, threads=args.threads)
    header = root/"manifest.json"
    if args.resume:
        if json.loads(header.read_text()) != manifest:
            raise ValueError("solver, sources or experiment matrix changed")
    else:
        root.mkdir(parents=True, exist_ok=False)
        header.write_text(json.dumps(manifest, sort_keys=True, indent=2)+"\n")
    failed = []
    for case in args.cases:
        for strategy in args.strategies:
            if not applies(case, strategy):
                continue
            if args.resume and (root/case/strategy).exists():
                completed(root/case/strategy, case, strategy)
                continue
            try:
                run_case(exe, root, case, strategy, args.threads)
            except (RuntimeError, subprocess.TimeoutExpired) as err:
                failed.append(str(err))
                print(err, flush=True)
    if failed:
        raise SystemExit(f"{len(failed)} run(s) failed. See individual solver logs.")


if __name__ == "__main__":
    main()
