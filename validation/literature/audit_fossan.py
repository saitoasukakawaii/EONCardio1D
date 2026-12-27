"""Compile the full-network, lesion and reduction study without rerunning it.

Use --partial only for an interim report in a separate directory. A complete
report needs all experiments, all nine independent replays and both unaltered
papers. The public verifier does not need the large original data files.
"""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

import fossan_accounting as account
import fossan_balance as balances
import fossan_fields as fields
import fossan_figure4 as fig4
import fossan_ica as ica
import fossan_metrics as metrics
import fossan_replay as replay
from fossan_conditions import VARIANTS, setup_variant
from fossan_figures import extract
from fossan_lesion import EXPERIMENTS, lesion_case, lesion_code
from fossan_network import RUNS, setup
from fossan_pulse import PULSES, pulse_code, setup_pulse
from fossan_reduced_study import experiment, matrix, reduction_code
from fossan_reduction import MASKS, cuts, reductions
from fossan_source import (IDENTITIES, T, archive, endpoints, inlet, model, require, sha, tables)
from fossan_steady import ageing, steady
from fossan_study import HERE, code, validate
from fossan_variants import variant_code

REPORT = HERE/"fossan-results"
AUDIT = ("audit_fossan.py", "fossan_metrics.py", "fossan_accounting.py", "fossan_figures.py",
         "fossan_figure4.py")
ARCHIVE = ("healthy_4", "healthy_2", "healthy_1", "healthy_05", "split", "first", "linear",
           "exponential", "csl", "half_dt")
STATES = {k: k+"_2" if k in metrics.MODES else k for k in (*metrics.MODES, "slow", "fast")}
# Which plots have the corresponding retained topology? Only 31, 25, 5
# and 15 are accessible here. Never relabel extra cerebral vessels as 38 or 15.
FLOW_PANEL = {25: 0, 38: 1, 5: 2, 15: 3}
TARGET = {31: .4, 25: .9, 38: .6, 5: 3.4, 15: 1.6}
# Table 1, lower five rows only. Column order follows the caption on p. 6.
COLUMNS = ("healthy", "ageing", "coarctation", "slow", "fast")
PRINTED = {31: (.33, .47, .24, .41, .85), 25: (.87, 1.53, 1.09, .81, 2.97),
           5: (3.35, 5.2, None, 2.93, 6.3), 38: (.59, 1.13, .66, .66, 2.88),
           15: (1.58, 2.64, None, 1.72, 4.38)}
TABLES = ("runs", "axes", "panels", "archive", "branches", "lesions", "changes", "reductions",
          "work", "impulse", "losses", "ica", "harmonics")


def identifiers():
    return {**replay.replay_code(), **pulse_code(), **ica.ica_code(), **lesion_code(),
            **{k: sha(HERE/k) for k in AUDIT}}


def state(key):
    if key in ica.MODELS:
        return "healthy"
    if key in RUNS:
        mode = RUNS[key].mode
        if mode in ("inertial", "retained"):
            return "coarctation"
        return mode if mode in metrics.MODES else "healthy"
    if key in EXPERIMENTS:
        return "coarctation"
    if key in (*VARIANTS, *PULSES):
        return "ageing" if key.startswith("age_") else key.split("_")[0]
    return key.split("_")[-1]


def select(size, z):
    if size == 31:
        return z.figure in (13, 15, 16)
    return z.figure in (6, 14, 17) and z.panel == FLOW_PANEL.get(size)


def target(rows, size):
    if size == 31:
        observed = [r["mean_pct"] for r in rows if r["field"] == "mmHg"]
        require(len(observed) == 4, "incomplete four-pressure comparison")
    else:
        site = 5 if size in (25, 5) else 68
        observed = [r["mean_pct"] for r in rows if r["field"] == "mL/s" and r["vessel"] == site]
        require(len(observed) == 1, "missing flow target")
    return float(np.mean(observed))


def paired(available):
    for mode in metrics.MODES:
        for coarse, fine in zip(metrics.GRIDS, metrics.GRIDS[1:]):
            yield f"{mode}_{coarse}", f"{mode}_{fine}", "grid"
    for key in ("first", "linear", "exponential", "csl", "half_dt", "split"):
        yield key, "healthy_2", "control"
    for key in (*VARIANTS, "retained", "inertial", *EXPERIMENTS):
        ref = STATES[state(key)]
        if key != ref:
            yield key, ref, "control"
    for key in PULSES:
        yield key, state(key)+"_support", "pulse"
    for key in ("healthy_2", "coarctation_2", "ageing_2"):
        yield key, key.split("_")[0]+"_05", "reference_grid"
    for key in ("coarctation_2", "ageing_2"):
        yield key, "healthy_2", "condition"
    for key in ("long_quarter", "long_three_quarters", "long_4", "long_1", "short_centre", "long_gap"):
        yield key, "retained", "lesion"
    for key in available:
        if key.startswith(("m1_", "m2_")):
            yield key, STATES[state(key)], "reduction"


def changes(data, signals):
    for key, ref, why in paired(signals):
        if key not in signals or ref not in signals:
            continue
        rows = [dict(kind=why, **r) for r in metrics.compare_networks(key, ref, signals[key], signals[ref])]
        data["changes"].extend(rows)
        if why != "reduction":
            continue
        method, size, mode = key.split("_")
        size = int(size)
        average = target(rows, size)
        threshold = TARGET.get(size) if mode == "healthy" else None
        printed = PRINTED[size][COLUMNS.index(mode)] if method == "m2" and size in PRINTED else None
        data["reductions"].append(dict(run=key, method=method, arteries=size, state=mode,
              target="pressure" if size == 31 else "carotid" if size in (25, 5) else "MCA",
              expanded=int(size in (28, 43)), mean_pct=average, threshold_pct=threshold,
              within=int(average <= threshold) if threshold else None, paper_pct=printed,
              difference_pp=average-printed if printed is not None else None))


def records(folder, sources, binary, partial, meta):
    # Regenerate every YAML file and prescribed inlet independently of the
    # archived outputs. The reduction only sees healthy_2.
    for group, cases in (*replay.GROUPS.items(), ("variants", list(VARIANTS)),
                          ("lesions", list(EXPERIMENTS)), ("pulses", list(PULSES)),
                          ("reduced", None), ("carotid", list(ica.MODELS))):
        path = folder/group
        if partial and not (path/"manifest.json").is_file():
            continue
        identity = dict(binary=binary, author=IDENTITIES, threads=1, code=code(), cases=cases)
        if group == "variants":
            identity.update(code=variant_code())
        elif group == "pulses":
            identity.update(code=pulse_code())
        elif group == "lesions":
            identity.update(code=lesion_code())
        elif group == "carotid":
            inputs, flow, details, healthy = ica.prepare(sources, folder/"baseline/healthy_2")
            identity = ica.identity(binary, healthy)
            expected = json.dumps(details, sort_keys=True, indent=2, allow_nan=False)+"\n"
            require((path/"fits.json").read_text() == expected, "modified ICA fits")
            meta["figure4"]["network"] = details
        elif group == "reduced":
            networks, flow, fits, healthy = reductions(sources, folder/"baseline/healthy_2")
            mapping = matrix(networks)
            cases = list(mapping)
            identity.update(code=reduction_code(), cases=cases, healthy=healthy)
            expected = json.dumps(fits, sort_keys=True, indent=2, allow_nan=False)+"\n"
            require((path/"fits.json").read_text() == expected, "modified RCR fits")
            meta["fits"] = fits
            meta["masks"] = {n: dict(ids=ids, terminals=cuts(model(sources), ids))
                             for n, ids in MASKS.items()}
        require(json.loads((path/"manifest.json").read_text()) == identity, "changed "+group+" manifest")
        meta["groups"][group] = dict(cases=cases, sha256=sha(path/"manifest.json"))
        for key in cases:
            dest = path/key
            if partial and not dest.exists():
                continue
            notes = None
            if group == "variants":
                cfg, original, notes = setup_variant(sources, key)
            elif group == "pulses":
                cfg, original, notes = setup_pulse(sources, key)
            elif group == "lesions":
                cfg, original = lesion_case(sources, key)
            elif group == "carotid":
                cfg, original = inputs[key], flow
            elif group == "reduced":
                tag, mode = mapping[key]
                cfg, original = experiment(networks[tag], flow, mode)
            else:
                cfg, original = setup(sources, RUNS[key])
            if notes:
                meta["adjustments"][key] = notes
            yield group, key, dest, cfg, original


def lesion_info(key, cfg, waves):
    up, down = (next(v for v in cfg["network"] if v["label"] == k) for k in ("v18", "v18d"))
    fraction = EXPERIMENTS[key][3] if key in EXPERIMENTS else .5
    return dict(run=key, fraction=fraction, propagation_m=up["L"]+down["L"],
                left_radius_m=up["Rd"], right_radius_m=down["Rp"], **balances.stenosis(cfg, waves))


def read_archives(sources, meta, data):
    segments = model(sources)
    with archive(sources) as file:
        t, waves, stats = fields.reference(file, segments)
        original = inlet(file)
    plots = extract(sources)
    data["axes"].extend(metrics.axis_rows(plots))
    data["branches"].extend(fields.short_branches("archive", t, waves))
    q = float(np.trapezoid(original[:, 1], original[:, 0])/T)
    healthy, static = steady(segments, q), steady(segments, q, dynamic=False)
    _, age = ageing(segments, q)
    meta["adjustments"]["ageing_2"] = age
    meta.update(source=dict(**stats, **fields.junctions(endpoints(segments), waves),
                            speed_gap_m_s=tables(sources, segments), inlet_ml_s=1e6*q),
                steady={i: dict(q_ml_s=1e6*r.q, static_ml_s=1e6*static[i].q,
                                pin_pa=r.pin, pout_pa=r.pout, resistance=r.resistance,
                                c=r.compliance) for i, r in healthy.items()})
    return t, waves, plots


def digest(group, key, path, cfg, original, reference, meta, data, carotid):
    t, star, plots = reference
    proof = validate(path, cfg, original)
    x, waves, drifts = fields.native(path, cfg)
    audit = balances.budgets(path, cfg, original, waves)
    mode = state(key)
    period = cfg["solver"]["Period"]
    data["runs"].append(dict(run=key, group=group, state=mode, T_s=period, dt_s=cfg["solver"]["dt"],
                             **drifts, **audit, **balances.face_audit(cfg, waves)))
    meta["raw"][key] = dict(files=len(proof), index=sha(path/"files.json"),
                            case=proof["case.yaml"], inlet=proof["inlet.dat"],
                            diagnostics=proof["results/cycle_diagnostics.csv"])
    if key in ARCHIVE:
        rows = list(metrics.archive_rows(key, x, waves, t, star))
        data["archive"].extend(rows)
        meta["errors"][key] = metrics.archive_summary(rows)
    if any(v.get("stenosis") for v in cfg["network"]):
        data["lesions"].append(lesion_info(key, cfg, waves))
    if group == "carotid" or key.startswith("healthy_"):
        carotid[key] = fig4.signals(x, waves, key)
        fig4.compare(key, carotid[key], carotid["axes"], data,
                     carotid["healthy_2"] if group == "carotid" else None)
    if group == "reduced":
        size = int(key.split("_")[1])
        data["panels"].extend(metrics.panels(key, x, waves, mode, plots, period, "reduced",
                                             lambda z: select(size, z)))
    elif group != "carotid":
        data["branches"].extend(fields.short_branches(key, x, waves, period))
        data["panels"].extend(metrics.panels(key, x, waves, mode, plots, period))
    return metrics.summary_traces(waves), proof


def save(dest, data, meta):
    dest.mkdir(parents=True, exist_ok=False)
    manifest = {}
    for name, rows in data.items():
        if not rows:
            require(meta["partial"], f"missing {name}")
            continue
        output = dest/(name+".csv")
        with output.open("x", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            for row in rows:
                require(row.keys() == rows[0].keys() and all(math.isfinite(x) for x in row.values()
                    if isinstance(x, (float, int))), f"invalid data in {name}")
                writer.writerow(row)
        manifest[name] = dict(rows=len(rows), sha256=sha(output))
    meta.update(tables=manifest, cycles=sum(r["cycles"] for r in data["runs"]),
                steps=sum(r["steps"] for r in data["runs"]),
                replay_steps=sum(int(r["steps"]) for r in data["work"]))
    (dest/"summary.json").write_text(json.dumps(meta, indent=2, allow_nan=False, sort_keys=True)+"\n",
                                     encoding="utf-8")


def report(folder, sources, dest, partial=False):
    require(not dest.exists() and (not partial or dest.resolve() != REPORT.resolve()),
            "use a fresh directory and keep interim reports separate")
    binary = json.loads((folder/"baseline/manifest.json").read_text())["binary"]
    meta = dict(partial=partial, solver=binary, author=IDENTITIES, code=identifiers(), groups={},
                raw={}, adjustments={}, errors={}, replays={})
    data = {k: [] for k in TABLES}
    reference = read_archives(sources, meta, data)
    signals = {}
    carotid = {"axes": fig4.initialize(sources, reference, data, meta)}
    replays = folder/"budgets"
    if not partial or (replays/"manifest.json").is_file():
        header = json.loads((replays/"manifest.json").read_text())
        require(header == replay.manifest(folder, header["binary"]), "changed replay manifest")
        meta.update(observer=header["binary"], observer_manifest=sha(replays/"manifest.json"))
    for group, key, path, cfg, original in records(folder, sources, binary, partial, meta):
        signals[key], proof = digest(group, key, path, cfg, original, reference, meta, data, carotid)
        if key in replay.REPLAY and (not partial or (replays/key).is_dir()):
            evidence, system, branches, losses = account.audit(replays, key, cfg, proof)
            meta["replays"][key] = evidence
            data["work"].extend(system)
            data["impulse"].extend(branches)
            data["losses"].extend(losses)
        case = data["runs"][-1]
        print(key, case["vessels"], case["steps"], round(case["inlet_mmhg"], 4), flush=True)
    changes(data, signals)
    save(dest, data, meta)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("sources", type=Path)
    parser.add_argument("--output", type=Path, default=REPORT)
    parser.add_argument("--partial", action="store_true")
    args = parser.parse_args()
    report(args.folder, args.sources, args.output, args.partial)
