"""Run explicit Fossan experiments, or verify an interrupted run before resuming."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import tempfile

from fossan_network import RUNS, setup, write_case
from fossan_source import IDENTITIES, PAPER, check, model, require, sha, tables

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
NATIVE = (
    "main.cpp", "Artery.cpp", "ArteryNode.cpp", "NodePlan.cpp", "VesselPlan.cpp", "NetworkStorage.cpp",
    "RunOutput.cpp", "boundaryConditions.cpp", "include/Artery.h", "include/ArteryNode.h",
    "include/NodePlan.h", "include/VesselPlan.h", "include/NetworkStorage.h", "include/ConfigValue.h",
    "include/solverParameters.h", "include/RunOutput.h", "include/HllFlux.h", "include/limiters.h",
    "include/inletProfile.h", "include/boundaryConditions.h", "include/eoncardio1d/StenosisGeometry.hpp",
    "include/eoncardio1d/TerminalLoad.hpp", "include/eoncardio1d/CharacteristicReconstruction.hpp",
)
SCRIPTS = ("fossan_source.py", "fossan_steady.py", "fossan_network.py", "fossan_study.py")


def code():
    return {**{k: sha(ROOT/k) for k in NATIVE}, **{k: sha(HERE/k) for k in SCRIPTS}}


def inventory(cfg):
    return {"case.yaml", "inlet.dat", "results/cycle_diagnostics.csv",
            *(f"results/{v['label']}_{k}.dat" for v in cfg["network"] for k in cfg["write_results"])}


def validate(path, cfg, waveform):
    import numpy as np
    import yaml
    record = json.loads((path/"files.json").read_text())
    require(set(record) == inventory(cfg) and all(sha(path/f) == record[f] for f in record),
            f"missing or modified solver evidence in {path}")
    require(yaml.safe_load((path/"case.yaml").read_text()) == cfg and
            np.array_equal(np.loadtxt(path/"inlet.dat"), waveform), f"wrong settings or inlet in {path}")
    return record


def execute(binary, folder, cfg, waveform):
    require(not folder.exists(), f"existing run {folder}")
    path = Path(tempfile.mkdtemp(prefix="."+folder.name+"-", dir=folder.parent))
    write_case(path, cfg, waveform)
    env = dict(os.environ, OMP_NUM_THREADS="1", OMP_DYNAMIC="FALSE")
    with (path/"solver.log").open("w") as log:
        result = subprocess.run([str(binary), "-i", "case.yaml"], cwd=path, env=env,
                                stdout=log, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f"{path}: {(path/'solver.log').read_text()[-500:]}")
    record = {f: sha(path/f) for f in sorted(inventory(cfg))}
    (path/"files.json").write_text(json.dumps(record, indent=2)+"\n")
    path.rename(folder)
    return record


def study(binary, sources, directory, cases, resume):
    binary = binary.resolve(strict=True)
    require(cases and len(cases) == len(set(cases)), "empty or repeated cases")
    check(sources/PAPER, PAPER)
    tables(sources, model(sources))
    manifest = dict(binary=sha(binary), author=IDENTITIES, code=code(), threads=1, cases=cases)
    header = directory/"manifest.json"
    if resume:
        require(json.loads(header.read_text()) == manifest, "different binary, code, sources or cases")
    else:
        directory.mkdir(parents=True, exist_ok=False)
        header.write_text(json.dumps(manifest, indent=2, sort_keys=True)+"\n")
    for key in cases:
        cfg, waveform = setup(sources, RUNS[key])
        folder = directory/key
        if resume and folder.exists():
            record = validate(folder, cfg, waveform)
        else:
            require(sha(binary) == manifest["binary"], "solver changed during study")
            record = execute(binary, folder, cfg, waveform)
        print(key, record["results/cycle_diagnostics.csv"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("sources", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--cases", nargs="+", choices=RUNS, default=list(RUNS))
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    study(args.solver, args.sources, args.directory.resolve(), args.cases, args.resume)
