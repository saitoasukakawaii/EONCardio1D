"""Run the full aorta with table loads, independent mesh checks and retuning."""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
import tempfile

from windkessel_sweep import case_setup, launch, sha, source_ids
from xiao_network import full_model, INLET, PAPER_SHA256

# Millimetres, microseconds. Only these cases use the pressure targets
# to modify the published loads. Use exactly the same policies as the
# lengthened, independent WK3 replays.
TUNING = {"legacy": "legacy", "xiao": "shift", "broyden": "combined",
          "split": "split", "split_tight": "split_tight"}
RUNS = {
    "g4": (4, 200), "g2": (2, 100), "g1": (1, 50),
    "g1_t25": (1, 25), "g2_t25": (2, 25), "g1_t12": (1, 12.5),
    "diameters": (1, 50), "initial": (1, 50), "csl": (1, 50),
    "exponential": (1, 50), "dense": (1, 50),
    **{key: (1, 50) for key in TUNING},
    "g05": (.5, 25), "g025": (.25, 12.5),
}
# Diameters in cm printed in Fig. 12, including the three arch stations.
DIAMETERS = (3.05, 2.77, 2.74, 2.71, 2.45, 1.98, 1.94, 1.93, 1.91, 1.81, 1.72)
BEATS = 25


def setup(key):
    dx, dt = RUNS[key]
    if key in TUNING:
        return case_setup("xiao20", TUNING[key])[0]
    stride = 1 if key == "dense" else max(1, round(500/dt))
    cfg = full_model(dx*.001, BEATS, "table",
                     fixed=dt*1.e-6, stride=stride,
                     reconstruction="characteristic_csl" if key == "csl" else "mc")
    for i, v in enumerate(cfg["network"]):
        if key == "initial":
            v["Pinit"] = 9500.
        if key == "diameters" and i < 10:
            v["Rp"] = DIAMETERS[i]/200.
            v["Rd"] = DIAMETERS[i+1]/200.
        if key == "exponential" and v.get("outletType") == "wk3":
            v["wk3_integration"] = "exponential_mean"
    return cfg


def solve(exe, folder, key):
    import yaml
    final = folder
    if final.exists():
        raise FileExistsError(final)
    folder = Path(tempfile.mkdtemp(prefix="."+key+"-", dir=final.parent))
    cfg = setup(key)
    if "tuneWindKessel" in cfg:
        tune = folder/"tune"
        tune.mkdir()
        shutil.copyfile(INLET, tune/INLET.name)
        cfg["write_results"] = []
        (tune/"case.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False))
        launch(exe, tune, "case.yaml")
        cfg = yaml.safe_load((tune/"xiao20_new.yaml").read_text())
        cfg["solver"].update(cycles=BEATS, outputCycles=BEATS-1)
        cfg["write_results"] = ["Pface", "Qface", "Aface"]
    shutil.copyfile(INLET, folder/INLET.name)
    (folder/"case.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False))
    launch(exe, folder, "case.yaml")
    files = ["case.yaml", INLET.name, "results/cycle_diagnostics.csv"]
    for v in cfg["network"]:
        files.extend(f"results/{v['label']}_{f}.dat" for f in cfg["write_results"])
    if (folder/"tune").exists():
        files.extend("tune/"+f for f in ("case.yaml", "xiao20_new.yaml", "tuneWK.log",
                                         "tuneWK_validation.log", "tuneWK_loads.csv", INLET.name))
    record = {name: sha(folder/name) for name in files}
    (folder/"files.json").write_text(json.dumps(record, sort_keys=True, indent=2)+"\n")
    folder.rename(final)
    print(key, len(record), "files", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--runs", nargs="+", choices=RUNS, default=list(RUNS))
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    if len(set(args.runs)) != len(args.runs):
        parser.error("duplicate run")
    exe = args.solver.resolve(strict=True)
    root = args.directory.resolve()
    sources = source_ids()
    sources["validation/literature/xiao_sweep.py"] = sha(Path(__file__))
    manifest = dict(solver=sha(exe), sources=sources, runs=args.runs, inlet=sha(INLET),
                    paper=PAPER_SHA256)
    header = root/"manifest.json"
    if args.resume:
        if json.loads(header.read_text()) != manifest:
            raise ValueError("solver, cases, inlet or sources changed")
    else:
        root.mkdir(parents=True, exist_ok=False)
        header.write_text(json.dumps(manifest, indent=2, sort_keys=True)+"\n")
    failures = []
    for key in args.runs:
        if args.resume and (root/key).exists():
            from audit_xiao import check_case
            check_case(root/key, key)
            continue
        try:
            solve(exe, root/key, key)
        except (RuntimeError, subprocess.TimeoutExpired) as exc:
            print(exc, flush=True)
            failures.append(key)
    if failures:
        raise SystemExit(f"failed cases {failures}")


if __name__ == "__main__":
    main()
