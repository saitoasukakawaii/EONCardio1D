"""Reconstruct the WK3 acceptance and extended-run metrics from compact tables.

The raw trajectories and solver are unnecessary. --current additionally
checks the inputs and implementation against the recorded study.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import re

from audit_windkessel import REPORT, require, near
from windkessel_sweep import (CASES, SOURCES, STRATEGIES, applies, case_setup, inventory,
                              sha, source_ids)

HERE = Path(__file__).resolve().parent


def hashes(items, names):
    require(set(items) == set(names) and all(isinstance(h, str) and re.fullmatch("[a-f0-9]{64}", h)
                                           for h in items.values()), "file inventory or checksum")


def tables(folder, receipt, names):
    outputs = receipt["outputs"]
    hashes(outputs, {n+".csv" for n in names})
    records = {}
    for name in names:
        file = folder/(name+".csv")
        require(sha(file) == outputs[file.name], "changed table "+name)
        with file.open() as stream:
            reader = csv.DictReader(stream)
            fields = reader.fieldnames
            values = list(reader)
        require(values and len(fields) == len(set(fields)) and
                all(None not in r and None not in r.values() for r in values), "malformed "+name)
        records[name] = values
    return records


def indexed(rows, fields, expected):
    data = {tuple(r[k] for k in fields): r for r in rows}
    require(len(data) == len(rows) and set(data) == set(expected), "missing or duplicate "+str(fields))
    return data


def finite(rows, skip, optional=()):
    for row in rows:
        for key, x in row.items():
            if key not in skip and not (key in optional and x == ""):
                require(math.isfinite(float(x)), "nonfinite "+key)


def holdout(case, rows):
    release, count = int(case["cold"]), int(case["holdout"])
    require(count == max(CASES[case["network"]][1], release+15) and 2 <= release <= count,
            "holdout duration")
    require([int(r["cycle"]) for r in rows] == list(range(1, count+1)), "cycle sequence")
    for j, r in enumerate(rows, 1):
        require(int(r["released"]) == int(j == release) and
                ((r["load"] != "") == (j <= release)), "wrong acceptance marker")
        require(min(float(r["error_"+f]) for f in ("pd", "pulse", "split")) >= 0., "negative error")
    tail = rows[release-1:]
    near(float(tail[0]["load"]), float(case["load_cold"]), "load at acceptance")
    for k, item in (("release", tail[0]), ("final", tail[-1])):
        for f in ("pd", "pulse"):
            near(float(item["error_"+f]), float(case[k+"_"+f+"_error"]), k+" "+f)
    error = [max(float(r["error_pd"]), float(r["error_pulse"])) for r in tail]
    tol = float(case["tolerance"])
    require(error[0] < tol, "pressure at release")
    first = next((str(i) for i, v in enumerate(error, release) if v >= tol), "")
    require(first == case["first_miss"], "first missed target")
    near(max(error), float(case["max_tail_error"]), "largest pressure error")
    splits = [float(r["error_split"]) for r in tail]
    near(max(splits), float(case["tail_split_error"]), "largest split error")
    near(splits[-1], float(case["final_split_error"]), "final split error")
    if case["split_tolerance"]:
        require(max(splits) < float(case["split_tolerance"]), "late split error")


def terminals(case, ends, cfg):
    vessels = cfg["network"]
    expected = {str(i): v for i, v in enumerate(vessels) if v.get("outletType") == "wk3"}
    indexed(ends, ("vessel",), [(v,) for v in expected])
    total = sum(float(v.get("flowPercent", 1.)) for v in expected.values())
    conductance, times = [], []
    absolute = relative = 0.
    for row in ends:
        v = expected[row["vessel"]]
        require(row["label"] == v["label"], "outlet name")
        target, measured = (float(row[k+"_fraction"]) for k in ("prescribed", "measured"))
        near(target, float(v.get("flowPercent", 1.)), "request")
        absolute = max(absolute, abs(target-measured))
        relative = max(relative, abs(measured*total/target-1.))
        r1, r2, c = [float(row[k]) for k in ("R1", "R2", "Cc")]
        require(min(r1, r2, c) > 0., "nonpositive terminal component")
        conductance.append(1./(r1+r2))
        times.append(r2*c)
        for name in ("R1", "R2", "Cc"):
            ref = row[name+"_paper"]
            change = row[name+"_relative_change"]
            if case["network"] == "adan17":
                require(not ref and not change, "unexpected ADAN reference")
            else:
                near(float(row[name])/float(ref)-1., float(change), "parameter deviation")
    near(1./math.fsum(conductance), float(case["RT"]), "parallel resistance")
    near(max(times), min(times), "common R2 C")
    near(absolute, float(case["max_split_error"]), "absolute flow share")
    near(relative, float(case["final_split_error"]), "relative flow share")


def verify(folder=REPORT, current=False):
    info = json.loads((folder/"summary.json").read_text())
    manifest = info["manifest"]
    hashes(manifest["sources"], SOURCES)
    hashes({"solver": manifest["solver"], "audit": info["audit"]}, ("solver", "audit"))
    require(manifest["threads"] in (1, 2), "unspecified threads")
    if current:
        require(source_ids() == manifest["sources"] and sha(HERE/"audit_windkessel.py") == info["audit"],
                "changed WK3 study implementation")
    for key, options in (("cases", CASES), ("strategies", STRATEGIES)):
        values = manifest[key]
        require(set(values) == set(options) and len(values) == len(options), "incomplete "+key)
    data = tables(folder, info, ("cases", "holdout", "terminals"))
    identity = ("network", "strategy")
    finite(data["cases"], identity, ("first_miss", "split_tolerance"))
    finite(data["holdout"], identity, ("load",))
    finite(data["terminals"], (*identity, "label"),
           [k+x for k in ("R1", "R2", "Cc") for x in ("_paper", "_relative_change")])
    keys = [(n, s) for n in manifest["cases"] for s in manifest["strategies"] if applies(n, s)]
    cases = indexed(data["cases"], identity, keys)
    require(len(keys) == info["runs"] == 44 and len(data["holdout"]) == info["replays"]
            and set(info["input_hashes"]) == {"/".join(k) for k in keys}, "experiment count")
    for tag in ("terminals", "holdout"):
        require({(r["network"], r["strategy"]) for r in data[tag]} == set(keys), "orphan "+tag)
    misses = []
    for n, s in keys:
        case = cases[n, s]
        cfg, inlet = case_setup(n, s)
        files = info["input_hashes"][n+"/"+s]
        hashes(files, inventory(cfg, inlet))
        require(files[inlet.name] == files["hold/"+inlet.name], "holdout waveform changed")
        if current:
            require(sha(inlet) == files[inlet.name], "inflow changed")
            import yaml
            import hashlib
            expected = hashlib.sha256(yaml.safe_dump(cfg, sort_keys=False).encode()).hexdigest()
            require(expected == files["case.yaml"], "case serialization changed")
        opt = cfg["tuneWindKessel"]
        near(float(case["tolerance"]), opt.get("tolerance", .01), "pressure tolerance")
        if "splitTol" in opt:
            near(float(case["split_tolerance"]), opt["splitTol"], "split tolerance")
            require(int(case["corrections"]) >= 1, "no share correction")
        else:
            require(not case["split_tolerance"] and int(case["corrections"]) == 0,
                    "unexpected share correction")
        if s != "legacy":
            tol = opt.get("tolerance", .01)
            final = opt.get("finalLoadTol", min(.1*opt.get("periodicTol", .001), .01*tol,
                                                 .1*opt.get("splitTol", 1.)))
            require(max(float(case["load_"+k]) for k in ("warm", "cold")) < final,
                    "terminal loads still changing")
        for k, limit in (("replay_pa", 1.e-7), ("warm_start_difference_pa", 1.e-7),
                         ("capacitor_difference_pa", 1.e-7), ("mean_difference_pa", 1.e-6),
                         ("extrema_difference_pa", 1.e-7), ("volume_residual_m3", 1.e-15),
                         ("junction_flow_residual_m3_s", 1.e-13), ("network_volume_residual_m3", 1.e-13)):
            require(0. <= float(case[k]) < limit, "residual "+k)
        require(int(case["warm_steps"])+int(case["cold_steps"]) == int(case["tuning_steps"])
                and 1 <= int(case["evaluations"]) <= int(case["warm"]), "tuning work")
        if "dt" in cfg["solver"]:
            steps = round(cfg["solver"]["Period"]/cfg["solver"]["dt"])
            for stage in ("warm", "cold", "holdout"):
                require(int(case[stage])*steps == int(case[stage+"_steps"]), "clock "+stage)
        for tag, check in (("holdout", holdout), ("terminals", terminals)):
            rows = [r for r in data[tag] if (r["network"], r["strategy"]) == (n, s)]
            if tag == "holdout":
                check(case, rows)
            else:
                check(case, rows, cfg)
        if case["first_miss"]:
            misses.append(n+"/"+s)
    require(misses == info["misses"] == ["adan17/loose_shift"], "late pressure misses")
    require(cases["adan17", "loose_shift"]["first_miss"] == "29", "negative control changed")
    return info, data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, default=REPORT)
    parser.add_argument("--current", action="store_true")
    args = parser.parse_args()
    report, _ = verify(args.directory, args.current)
    print(report["runs"], "tuning runs and", report["replays"], "cold replay cycles verified")
