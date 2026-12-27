"""Prepare and exercise the healthy-calibrated reductions and held-out states."""
import argparse
import json
from pathlib import Path

import numpy as np

from fossan_conditions import settings
from fossan_network import Case, configuration, write_case
from fossan_reduction import reductions
from fossan_source import IDENTITIES, T, require, sha
from fossan_steady import ageing
from fossan_study import HERE, ROOT, code, execute, validate

EXTRA = ("fossan_balance.py", "fossan_fields.py", "fossan_conditions.py",
         "fossan_reduction.py", "fossan_reduced_study.py")
STATES = ("healthy", "ageing", "coarctation", "slow", "fast")


def reduction_code():
    return {**code(), **{f: sha(HERE/f) for f in EXTRA},
            "scripts/fit_rcr.py": sha(ROOT/"scripts/fit_rcr.py")}


def experiment(segments, wave, state):
    require(state in STATES, "unknown reduced condition")
    if state in ("slow", "fast"):
        return settings(segments, wave, state)[:2]
    if state == "ageing":
        # Use only reduced compliance and steady pressures for this adjustment.
        flow = float(np.trapezoid(wave[:, 1], wave[:, 0])/T)
        segments, _ = ageing(segments, flow)
    if state == "coarctation":
        require(18 in segments and segments[18].children, "lesion site absent from retained network")
    return configuration(segments, Case(2, state)), wave


def matrix(networks):
    return {key+"_"+state: (key, state) for state in STATES for key, seg in networks.items()
            if state != "coarctation" or (18 in seg and seg[18].children)}


def run(solver, sources, healthy, directory, resume=False, emit=None):
    networks, wave, records, evidence = reductions(sources, healthy)
    cases = matrix(networks)
    if emit:
        require(emit in cases, f"no admissible reduction {emit}. Available: {', '.join(cases)}")
        mode, state = cases[emit]
        values = experiment(networks[mode], wave, state)
        directory.mkdir(parents=True, exist_ok=False)
        write_case(directory, *values)
        return
    binary = solver.resolve(strict=True)
    previous = json.loads((healthy.parent/"manifest.json").read_text())
    require(previous["binary"] == sha(binary) and previous["code"] == code()
            and previous["author"] == IDENTITIES, "different healthy run")
    manifest = dict(binary=previous["binary"], author=IDENTITIES, code=reduction_code(),
                    threads=1, cases=list(cases), healthy=evidence)
    header = directory/"manifest.json"
    fit_path = directory/"fits.json"
    fit_data = json.dumps(records, sort_keys=True, indent=2, allow_nan=False)+"\n"
    if resume:
        require(json.loads(header.read_text()) == manifest and fit_path.read_text() == fit_data,
                "changed binary, source or reduced outlets")
    else:
        directory.mkdir(parents=True, exist_ok=False)
        header.write_text(json.dumps(manifest, indent=2, sort_keys=True)+"\n")
        fit_path.write_text(fit_data)
    for key, (mode, state) in cases.items():
        cfg, original = experiment(networks[mode], wave, state)
        if resume and (directory/key).exists():
            result = validate(directory/key, cfg, original)
        else:
            require(sha(binary) == manifest["binary"], "changed solver")
            result = execute(binary, directory/key, cfg, original)
        print(key, result["results/cycle_diagnostics.csv"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("sources", type=Path)
    parser.add_argument("healthy", type=Path, help="audited base directory for healthy_2")
    parser.add_argument("directory", type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--resume", action="store_true")
    group.add_argument("--emit", help="only write one fresh input, for example m2_31_healthy")
    args = parser.parse_args()
    run(args.solver, args.sources, args.healthy, args.directory, args.resume, args.emit)
