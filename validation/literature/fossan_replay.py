"""Repeat selected ordinary runs with online work and impulse balances."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import tempfile

from fossan_network import RUNS, setup
from fossan_source import IDENTITIES, require, sha
from fossan_study import HERE, ROOT, code, validate

GROUPS = {
    "baseline": [f"{state}_{mesh}" for mesh in (4, 2, 1)
                 for state in ("healthy", "coarctation", "ageing")],
    "controls": ["split", "retained", "inertial", "first", "linear", "exponential", "csl", "half_dt"],
    "fine": [s+"_05" for s in ("healthy", "coarctation", "ageing")],
}
REPLAY = ("healthy_4", "healthy_2", "coarctation_2", "inertial", "retained", "healthy_1",
          "half_dt", "csl", "healthy_05")
ADDITIONAL = ("examples/arterial_budget.cpp", "include/eoncardio1d/ArterialBudget.hpp",
              "include/checkInfo.h", "include/eoncardio1d/JunctionDriver.hpp")
OUTPUTS = {"network.csv", "vessels.csv", "stenoses.csv", "cycle_diagnostics.csv"}


def replay_code():
    return {**code(), **{f: sha(ROOT/f) for f in ADDITIONAL},
            "fossan_replay.py": sha(HERE/"fossan_replay.py")}


def original(folder, key):
    return folder/next(k for k, keys in GROUPS.items() if key in keys)/key


def manifest(folder, binary_hash):
    previous = json.loads((folder/"baseline/manifest.json").read_text())
    require(previous["author"] == IDENTITIES and previous["code"] == code(), "stale ordinary run")
    return dict(binary=binary_hash, original=previous["binary"], threads=1, cases=list(REPLAY),
                author=IDENTITIES, code=replay_code())


def valid(folder, evidence):
    entries = json.loads((folder/"files.json").read_text())
    require(set(entries) == OUTPUTS and all(sha(folder/k) == value for k, value in entries.items())
            and entries["cycle_diagnostics.csv"] == evidence["results/cycle_diagnostics.csv"],
            f"damaged budget or changed trajectory {folder}")
    return entries


def run(binary, sources, folder, resume=False):
    binary, folder = binary.resolve(strict=True), folder.resolve(strict=True)
    meta = manifest(folder, sha(binary))
    output = folder/"budgets"
    header = output/"manifest.json"
    if resume:
        require(json.loads(header.read_text()) == meta, "replay inputs changed")
    else:
        output.mkdir()
        header.write_text(json.dumps(meta, indent=2, sort_keys=True)+"\n")
    for key in REPLAY:
        old = original(folder, key)
        stamp = json.loads((old.parent/"manifest.json").read_text())
        require(stamp["binary"] == meta["original"] and stamp["code"] == code()
                and stamp["author"] == IDENTITIES and stamp["threads"] == 1 and key in stamp["cases"],
                "wrong source run for "+key)
        evidence = validate(old, *setup(sources, RUNS[key]))
        dest = output/key
        if resume and dest.exists():
            index = valid(dest, evidence)
        else:
            require(not dest.exists() and sha(binary) == meta["binary"], "existing run or changed solver")
            with tempfile.TemporaryDirectory(prefix="."+key+"-", dir=output) as tmp:
                new = Path(tmp)/"run"
                result = subprocess.run([str(binary), "case.yaml", str(new)], cwd=old,
                                        env=dict(os.environ, OMP_NUM_THREADS="1", OMP_DYNAMIC="FALSE"),
                                        capture_output=True, text=True)
                if result.returncode:
                    raise RuntimeError(key+" "+(result.stdout+result.stderr)[-600:])
                files = {k: sha(new/k) for k in sorted(OUTPUTS)}
                (new/"files.json").write_text(json.dumps(files, indent=2)+"\n")
                index = valid(new, evidence)
                new.rename(dest)
        print(key, index["cycle_diagnostics.csv"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("budget", type=Path)
    parser.add_argument("sources", type=Path)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    run(args.budget, args.sources, args.folder, args.resume)
