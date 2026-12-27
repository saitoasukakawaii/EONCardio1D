"""Separate host length from the taper coordinates at the point loss."""
import argparse
import json
from pathlib import Path

from fossan_network import Case, setup, sample_indices
from fossan_source import IDENTITIES, check, PAPER, require, sha
from fossan_study import HERE, code, execute, validate

# The two diagonal 2 mm cases are already in the main matrix. Add the other
# two combinations, mesh checks and two locations, without fitting a length.
EXPERIMENTS = {
    "short_centre": (2, True, False, .5),
    "long_gap": (2, False, True, .5),
    "long_4": (1, False, False, .5),
    "long_1": (4, False, False, .5),
    "long_quarter": (2, False, False, .25),
    "long_three_quarters": (2, False, False, .75),
}


def lesion_case(folder, key):
    import math
    refine, shorten, gap, fraction = EXPERIMENTS[key]
    cfg, flow = setup(folder, Case(refine, "coarctation" if gap else "retained"))
    up, down = (next(v for v in cfg["network"] if v["label"] == k) for k in ("v18", "v18d"))
    length = up["L"]+down["L"]+(.01 if gap else 0.)
    centre = length*fraction
    require(min(centre, length-centre) > .005, "lesion extends outside the host")
    # Treat the literal axial coordinate of the point loss and the 1D
    # propagation lengths as independent controls. Preserve the outer radii.
    r0, r1 = up["Rp"], down["Rd"]

    def radius(x):
        return math.sqrt(r0*r0*(1-x/length)+r1*r1*x/length)

    up.update(L=centre-(.005 if shorten else 0.), Rd=radius(centre-(.005 if gap else 0.)))
    down.update(L=length-centre-(.005 if shorten else 0.), Rp=radius(centre+(.005 if gap else 0.)))
    for v in (up, down):
        v["M"] = max(2, math.ceil(round(v["L"]/.004, 10)))*refine
        v["outputIndex"] = [(j+.5)/v["M"] for j in sample_indices(v)]
    return cfg, flow


def lesion_code():
    return {**code(), "fossan_lesion.py": sha(HERE/"fossan_lesion.py")}


def run(binary, sources, directory, resume=False):
    binary = binary.resolve(strict=True)
    check(sources/PAPER, PAPER)
    manifest = dict(binary=sha(binary), author=IDENTITIES, code=lesion_code(),
                    threads=1, cases=list(EXPERIMENTS))
    header = directory/"manifest.json"
    if resume:
        require(json.loads(header.read_text()) == manifest, "lesion inputs changed")
    else:
        directory.mkdir(parents=True, exist_ok=False)
        header.write_text(json.dumps(manifest, indent=2, sort_keys=True)+"\n")
    for key in EXPERIMENTS:
        cfg, wave = lesion_case(sources, key)
        if resume and (directory/key).exists():
            record = validate(directory/key, cfg, wave)
        else:
            require(sha(binary) == manifest["binary"], "changed solver")
            record = execute(binary, directory/key, cfg, wave)
        print(key, record["results/cycle_diagnostics.csv"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("sources", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    run(args.solver, args.sources, args.directory, args.resume)
