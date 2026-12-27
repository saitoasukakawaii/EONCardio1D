#!/usr/bin/env python3
"""Summarize a complete Kroon sweep. No fitting or release receipts."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

from kroon_network import (cases, digest, load_case, station_slices, trace_error,
                           write_rows)


def checked_json(path):
    return json.loads(path.read_text())


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


# Qualitative landmarks from Kroon Fig. 5 projected onto Mulder Fig. 5.1.
# Fractions are approximate and the PDF stroke order is not a site key.
# No numerical optimization over position, scale, time shift or flow sign.
SITE_HYPOTHESES = {
    "aorta": [(20, 1.), (18, .5), (9, .5), (5, .5), (3, .5), (1, 0.)],
    "arm": [(29, 1.), (29, .33), (27, .875), (27, .55), (27, .25), (25, .5)],
    "brain": [(54, .5), (60, .5), (40, 1.)],
}


def station(waves, sl, fraction):
    index = (sl.stop-sl.start-1)*fraction
    j = min(int(index), sl.stop-sl.start-2)
    t = index-j
    return waves[:, sl.start+j]*(1.-t)+waves[:, sl.start+j+1]*t


def sites(source, out):
    diagnostics = []
    for name in ("inlet-pressure-01", "inlet_mulder-pressure-01", "inlet_mulder-implicit-01"):
        mesh, waves, _ = load_case(out/name)
        index = dict(station_slices(mesh))
        for group, sites in SITE_HYPOTHESES.items():
            for i, (v, fraction) in enumerate(sites, 1):
                label = "v"+str(v)
                data = station(waves, index[label], fraction)
                for field, unit in enumerate(("p", "q")):
                    key = f"{group}_{unit}{i}"
                    ref = np.loadtxt(source/(key+".csv"), delimiter=",", skiprows=1)
                    diagnostics.append(dict(case=name, reference=key, vessel=label, fraction=fraction,
                                            **trace_error(data[:, field], ref)))
    return diagnostics


def file_digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def summarize(source, out, destination):
    run = checked_json(out/"provenance.json")
    if run["source"] != checked_json(source/"source.json"):
        raise ValueError("different source and run metadata")
    for name, sha in run["source"]["output_sha256"].items():
        if digest(source/name) != sha:
            raise ValueError("modified source "+name)
    data = {name: rows(out/(name+".csv")) for name in ("runs", "fig6b", "grid", "sensitivity")}
    expected = list(cases(source))
    if [r["case"] for r in data["runs"]] != [n for n, _, _ in expected]:
        raise ValueError("incomplete run list")
    if len(data["grid"]) != sum(i is not None and i > 1 for _, _, i in expected):
        raise ValueError("incomplete grid comparison")
    raw = {}
    for name, config, _ in expected:
        if config != checked_json(out/name/"case.json"):
            raise ValueError(f"stale configuration for {name}")
        raw[name] = {f: file_digest(out/name/f) for f in
                     ("case.json", "results/cycles.csv", "results/stations.csv", "results/waveforms.csv",
                      "results/capacitors.csv")}
    site_data = sites(source, out)
    write_rows(out/"site_hypotheses.csv", site_data)
    data["site_hypotheses"] = rows(out/"site_hypotheses.csv")
    base = Path(__file__).resolve().parents[2]
    paths = ["Kroon.cpp", "KroonRun.cpp", "PressureAssembly.hpp", "PressureRun.hpp", "include/eoncardio1d/Kroon.hpp",
             "include/eoncardio1d/KroonMomentum.hpp",
             *("validation/literature/kroon_"+key+".py" for key in ("network", "sources", "report", "reference"))]
    run["source_code_sha256"] = {p: digest(base/p) for p in paths}
    run["artifacts_sha256"] = raw
    run["note"] = ("Local numerical study. Figure-derived inputs and comparison series. "
                   "All Fig. 5 positions are hypotheses. No qualification or clinical use.")
    run["cycles"] = sum(int(r["cycles"]) for r in data["runs"])
    run["time_steps"] = sum(int(r["cycles"])*int(r["steps"]) for r in data["runs"])
    destination.mkdir(parents=True, exist_ok=True)
    for name, results in data.items():
        write_rows(destination/(name+".csv"), results)
    run["tables_sha256"] = {name: digest(destination/(name+".csv")) for name in data}
    (destination/"summary.json").write_text(json.dumps(run, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("sweep", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    summarize(args.source, args.sweep, args.out)
