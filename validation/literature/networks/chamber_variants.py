"""Keep the Müller S1 literal input and controlled cross-paper changes distinct."""

import argparse
import json
from pathlib import Path

from cases import PINNED, check


def variant(source, kind):
    check(source, PINNED["model.json"])
    doc = json.loads(source.read_text())
    a = doc["S1_cardiac_chambers_cgs"]
    if a["order"] != ["RA", "RV", "LA", "LV"] or a["T_s"] != 0.8:
        raise ValueError("S1 layout")
    if kind in ("timing", "combined"):
        for i in (1, 3):
            if a["tau2_over_T"][i] != 3:
                raise ValueError("S1 time ratio")
            a["tau2_over_T"][i] = 0.362 / a["T_s"]
    if kind in ("av", "combined"):
        doc["mynard2016_atrial_cgs"] = {"LA": 0.033, "RA": 0.05}
    doc["sensitivity_only"] = kind
    return doc


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source", type=Path)
    cli.add_argument("kind", choices=["av", "timing", "combined"])
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    with args.output.open("x") as f:
        json.dump(variant(args.source, args.kind), f, indent=2)
