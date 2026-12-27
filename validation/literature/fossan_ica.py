"""The 25-vessel internal carotid example in Fig. 4, distinct from Fig. 6."""
import argparse
import json
from pathlib import Path

import numpy as np

from fossan_balance import read_diagnostics
from fossan_fields import native
from fossan_network import RUNS, Case, configuration, setup
from fossan_reduced_study import reduction_code
from fossan_reduction import cuts, local_fits, truncate
from fossan_source import CVP, IDENTITIES, T, model, require, sha
from fossan_study import HERE, code, execute, validate
from fit_rcr import PeriodicFilter, best_linear, response

ICA25 = (1, 2, 3, 4, 5, 6, 7, 12, 13, 14, 15, 18, 19, 26, 27, 28, 29, 60, 64, 77, 78, 81, 82, 85, 86)
MODELS = ("ica_algebraic", "ica_hybrid", "ica_fixed_c")
CUT = 60


def ica_code():
    return {**reduction_code(), "fossan_ica.py": sha(HERE/"fossan_ica.py")}


def branch_limit(p, q, rt, equivalent):
    """Inspect the loss of identifiability at a communicating artery.

    The infinite tau solution is only a diagnostic, never exported as an
    enormous capacitor. For the finite control freeze C at the A.6 value.
    """
    from scipy.optimize import minimize_scalar
    cycle = PeriodicFilter(q, T)

    def at(u):
        offset, slope = (p-CVP-rt*u)/p, (q-u)/p
        r = best_linear(offset, slope)
        return dict(fraction=r/rt, error_pct=float(100*np.mean(abs(offset-r*slope))))

    profile = {str(n): at(cycle(n*T)) for n in (.01, .1, 1, 10, 100, 1000, 10000)}
    asymptote = at(np.full_like(q, np.mean(q)))

    def objective(fraction):
        delta = response(q, T, fraction*rt, (1-fraction)*rt, equivalent, CVP)-p
        return float(100*np.mean(abs(delta/p)))

    grid = np.linspace(.0001, .9999, 501)
    scores = np.array([objective(x) for x in grid])
    indices = np.flatnonzero((scores[1:-1] <= scores[:-2]) & (scores[1:-1] <= scores[2:]))+1
    candidates = []
    for i in indices:
        result = minimize_scalar(objective, bounds=(grid[i-1], grid[i+1]),
                                 method="bounded", options={"xatol": 1e-12})
        require(result.success, "fixed-C minimization failed")
        candidates.extend(((result.fun, result.x), (scores[i], grid[i])))
    require(len(candidates) and min(candidates)[0] < min(scores[0], scores[-1]), "unresolved split")
    error, fraction = min(candidates)
    return dict(profile=profile, asymptote=asymptote, fixed=dict(
        R1=float(fraction*rt), R2=float((1-fraction)*rt), Cc=equivalent, error_pct=float(error)))


def prepare(sources, healthy):
    full = model(sources)
    cfg, g = setup(sources, RUNS["healthy_2"])
    evidence = validate(healthy, cfg, g)
    t, waves, _ = native(healthy, cfg)
    table = read_diagnostics(healthy/"results/cycle_diagnostics.csv", cfg["network"], cfg["solver"])
    sites = cuts(full, ICA25)
    first, second, fits = local_fits(full, g, waves, table[-1], sites)
    require(set(first) == set(sites) and set(sites)-set(second) == {CUT}
            and fits[CUT].get("rejected") == "time constant hit search boundary",
            "unexpected passive fit status, review the controls")
    r = fits[CUT]
    resistance = (r["mean_pa"]-CVP)/(r["transient_ml_s"]*1e-6)
    w = waves["v"+str(CUT)]
    n = len(t)//2
    notes = branch_limit(w.p[n:, -1], w.q[n:, -1], resistance, r["c_eq"])
    fixed = tuple(notes["fixed"][k] for k in ("R1", "R2", "Cc"))
    models = (first, {**second, CUT: first[CUT]}, {**second, CUT: fixed})
    inputs = {name: configuration(truncate(full, ICA25, loads), Case(2))
              for name, loads in zip(MODELS, models)}
    return inputs, g, dict(ids=ICA25, sites=sites, fits=fits, control=notes), evidence


def identity(solver_hash, healthy):
    return dict(binary=solver_hash, author=IDENTITIES, code=ica_code(),
                cases=list(MODELS), healthy=healthy, threads=1)


def run(solver, sources, folder, resume=False):
    binary = solver.resolve(strict=True)
    dest = folder/"carotid"
    inputs, flow, notes, evidence = prepare(sources, folder/"baseline/healthy_2")
    header = json.loads((folder/"baseline/manifest.json").read_text())
    manifest = identity(sha(binary), evidence)
    require(header["binary"] == manifest["binary"] and header["code"] == code()
            and header["author"] == IDENTITIES, "different healthy run")
    if not resume:
        dest.mkdir()
    for name, contents in (("manifest", manifest), ("fits", notes)):
        f = dest/(name+".json")
        data = json.dumps(contents, indent=2, sort_keys=True, allow_nan=False)+"\n"
        if resume:
            require(f.read_text() == data, "different "+name)
        else:
            f.write_text(data)
    for key, cfg in inputs.items():
        if resume and (dest/key).exists():
            record = validate(dest/key, cfg, flow)
        else:
            require(sha(binary) == manifest["binary"], "changed solver")
            record = execute(binary, dest/key, cfg, flow)
        print(key, record["results/cycle_diagnostics.csv"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("sources", type=Path)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    run(args.solver, args.sources, args.folder, args.resume)
