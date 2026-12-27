"""Repeat table-load runs at cell centres for Xiao Fig. 14.

The output inventory is deliberately separate from the face study. Hashes
of the all-step cycle diagnostics must agree between these two executions.
"""
import argparse
import json
import math
from pathlib import Path
import shutil
import tempfile

from windkessel_sweep import launch, sha, source_ids
from xiao_network import INLET, PAPER_SHA256
from xiao_sweep import setup

HERE = Path(__file__).resolve().parent
GRIDS = ("g1", "g2", "g4", "g05", "g025")
POSITIONS = {"Ao9": (.25, .5, .75), "Ao10": (.5,)}
DATA = {"case.yaml", INLET.name, "results/cycle_diagnostics.csv",
        *(f"results/{k}_{f}.dat" for k in POSITIONS for f in "PQA")}


def sources():
    return dict(source_ids(), **{
        "validation/literature/"+f: sha(HERE/f) for f in ("xiao_stations.py", "xiao_sweep.py")})


def indices(v):
    """Cell centres bracketing each requested fraction of segment length."""
    count = v["M"]
    points = (pos*count-.5 for pos in POSITIONS.get(v["label"], ()))
    return sorted({k for x in points for k in (math.floor(x), math.ceil(x))})


def interior(key):
    if key not in GRIDS:
        raise ValueError("expected one of the five joint refinements")
    cfg = setup(key)
    cfg["write_results"] = ["P", "Q", "A"]
    for v in cfg["network"]:
        v["outputIndex"] = [(i+.5)/v["M"] for i in indices(v)]
    return cfg


def validate(folder, key):
    import yaml
    record = json.loads((folder/"files.json").read_text())
    if (set(record) != DATA or record[INLET.name] != sha(INLET)
            or any(sha(folder/f) != record[f] for f in DATA)
            or yaml.safe_load((folder/"case.yaml").read_text()) != interior(key)):
        raise ValueError(f"changed interior run {key}")
    return record


def run(exe, directory, resume=False):
    import yaml
    exe = exe.resolve(strict=True)
    header = directory/"manifest.json"
    manifest = dict(solver=sha(exe), sources=sources(), runs=list(GRIDS),
                    inlet=sha(INLET), paper=PAPER_SHA256)
    if resume:
        if json.loads(header.read_text()) != manifest:
            raise ValueError("changed solver, inputs or implementation")
    else:
        directory.mkdir(parents=True, exist_ok=False)
        header.write_text(json.dumps(manifest, indent=2, sort_keys=True)+"\n")
    for key in GRIDS:
        if resume and (directory/key).exists():
            validate(directory/key, key)
            continue
        temp = Path(tempfile.mkdtemp(prefix="."+key+"-", dir=directory))
        shutil.copyfile(INLET, temp/INLET.name)
        (temp/"case.yaml").write_text(yaml.safe_dump(interior(key), sort_keys=False))
        launch(exe, temp, "case.yaml")
        record = {f: sha(temp/f) for f in DATA}
        (temp/"files.json").write_text(json.dumps(record, sort_keys=True, indent=2)+"\n")
        temp.rename(directory/key)
        print(key, record["results/cycle_diagnostics.csv"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    run(args.solver, args.directory.resolve(), args.resume)
