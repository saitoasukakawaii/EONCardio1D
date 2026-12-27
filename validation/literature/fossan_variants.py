"""Run and record the Appendix A.5 controls separately from the main grid."""
import argparse
import json
from pathlib import Path

from fossan_conditions import VARIANTS, setup_variant
from fossan_source import IDENTITIES, PAPER, check, model, require, sha, tables
from fossan_study import HERE, code, execute, validate

EXTRA = ("fossan_conditions.py", "fossan_variants.py")


def variant_code():
    return dict(code(), **{f: sha(HERE/f) for f in EXTRA})


def run(solver, sources, directory, resume=False):
    check(sources/PAPER, PAPER)
    tables(sources, model(sources))
    binary = solver.resolve(strict=True)
    manifest = dict(binary=sha(binary), author=IDENTITIES, code=variant_code(), threads=1,
                    cases=list(VARIANTS))
    header = directory/"manifest.json"
    if resume:
        require(json.loads(header.read_text()) == manifest, "variant inputs changed")
    else:
        directory.mkdir(parents=True, exist_ok=False)
        header.write_text(json.dumps(manifest, indent=2, sort_keys=True)+"\n")
    for key in VARIANTS:
        cfg, flow, _ = setup_variant(sources, key)
        if resume and (directory/key).exists():
            record = validate(directory/key, cfg, flow)
        else:
            require(sha(binary) == manifest["binary"], "changed solver")
            record = execute(binary, directory/key, cfg, flow)
        print(key, record["results/cycle_diagnostics.csv"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("sources", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    run(args.solver, args.sources, args.directory, args.resume)
