#!/usr/bin/env python3
"""Audit native branching benchmark coverage and reported numerical gates.

This reads the CSV only. It does not call the solver or independently
recompute its numerical solution. Timings are observations, never gates.
"""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re
import statistics
import sys


COLUMNS = (
    "topology,depth,vessels,leaves,ports,junctions,cells,dofs,dt_s,"
    "committed_cfl_dt_s,dt_over_committed_cfl,repeat,pc,endpoint_rows,"
    "reduced_entries,factor_entries,local_solves,iterations,inverse_calls,"
    "jvp_calls,setup_ms,solve_ms,inverse_ms,jvp_ms,relative_residual,"
    "relative_solution_error,dense_comparison_error,inventory_jvp_error,"
    "checkpoint_unchanged"
).split(",")
PCS = (
    "cellJacobi", "vesselTridiagonal", "vesselSchur", "junctionSchur",
    "junctionSparseSchur",
)
TOPOLOGIES = {"binary_tree": (2, (1, 3, 6)), "ternary_tree": (3, (1, 2, 4))}
RATIOS = (0.5, 2.0)
SPARSE_FIELDS = ("endpoint_rows", "reduced_entries", "factor_entries", "local_solves")
TIMINGS = ("setup_ms", "solve_ms", "inverse_ms", "jvp_ms")
INTEGER_FIELDS = (
    "depth", "vessels", "leaves", "ports", "junctions", "cells", "dofs", "repeat",
    *SPARSE_FIELDS, "iterations", "inverse_calls", "jvp_calls", "checkpoint_unchanged",
)
FLOAT_FIELDS = (
    "dt_s", "committed_cfl_dt_s", "dt_over_committed_cfl", *TIMINGS,
    "relative_residual", "relative_solution_error", "inventory_jvp_error",
)
MAX_ENTRIES = 2_000_000


class AuditError(ValueError):
    pass


def require(condition, message):
    if not condition:
        raise AuditError(message)


def topology_counts(topology, depth):
    require(topology in TOPOLOGIES, "unknown topology")
    branching, depths = TOPOLOGIES[topology]
    require(depth in depths, "unexpected tree depth")
    vessels = sum(branching ** level for level in range(depth + 1))
    leaves = branching ** depth
    junctions = vessels - leaves
    return vessels, leaves, junctions, 2 * (branching + 1) * junctions


def eligible_pcs(endpoint_rows):
    return tuple(pc for pc in PCS if pc != "junctionSchur" or endpoint_rows <= 256)


def integer(value, column):
    require(isinstance(value, str) and re.fullmatch(r"[0-9]+", value) is not None,
            f"invalid integer in {column}")
    return int(value)


def real(value, column):
    try:
        number = float(value)
    except (TypeError, ValueError):
        raise AuditError(f"invalid number in {column}") from None
    require(math.isfinite(number), f"nonfinite number in {column}")
    return number


def audit_bytes(data, mode="smoke"):
    require(mode in ("smoke", "extended"), "unknown audit mode")
    repeats = 1 if mode == "smoke" else 3
    expected = set()
    for topology, (_, depths) in TOPOLOGIES.items():
        for depth in depths:
            endpoint_rows = topology_counts(topology, depth)[3]
            for ratio in RATIOS:
                for repeat in range(repeats):
                    for pc in eligible_pcs(endpoint_rows):
                        expected.add((topology, depth, ratio, repeat, pc))
    try:
        source = data.decode("utf-8")
    except UnicodeDecodeError:
        raise AuditError("CSV is not UTF-8") from None
    reader = csv.DictReader(io.StringIO(source, newline=""), strict=True)
    require(reader.fieldnames == COLUMNS, "CSV schema mismatch")
    seen, groups, frozen_context, cfl_context = set(), {}, {}, {}
    rows = []
    for line, row in enumerate(reader, 2):
        require(None not in row and all(value is not None for value in row.values()),
                f"CSV row {line} has missing or extra fields")
        values = {name: integer(row[name], name) for name in INTEGER_FIELDS}
        values.update({name: real(row[name], name) for name in FLOAT_FIELDS})
        topology, pc = row["topology"], row["pc"]
        depth, ratio, repeat = values["depth"], values["dt_over_committed_cfl"], values["repeat"]
        key = (topology, depth, ratio, repeat, pc)
        require(key in expected, f"unexpected sample {key}")
        require(key not in seen, f"duplicate sample {key}")
        seen.add(key)
        vessels, leaves, junctions, endpoint_rows = topology_counts(topology, depth)
        metadata = {
            "vessels": vessels, "leaves": leaves, "ports": leaves + 1,
            "junctions": junctions, "cells": 5 * vessels, "dofs": 10 * vessels + 6,
        }
        for field, expected_value in metadata.items():
            require(values[field] == expected_value, f"incorrect {field} for {key}")
        dt, cfl = values["dt_s"], values["committed_cfl_dt_s"]
        require(dt > 0 and cfl > 0 and math.isclose(dt / cfl, ratio, rel_tol=3e-14),
                f"inconsistent time-step ratio for {key}")
        tree_key = (topology, depth)
        require(cfl_context.setdefault(tree_key, cfl) == cfl,
                f"committed CFL changed across samples for {tree_key}")
        dense_error = None
        if endpoint_rows <= 256:
            dense_error = real(row["dense_comparison_error"], "dense_comparison_error")
            require(0 <= dense_error <= 2e-10, f"dense/sparse comparison failed for {key}")
        else:
            require(row["dense_comparison_error"] == "", f"unsupported dense comparison for {key}")
        case_key = (topology, depth, ratio)
        context = (dt, cfl, dense_error, values["inventory_jvp_error"])
        require(frozen_context.setdefault(case_key, context) == context,
                f"frozen context changed across PCs or repeats for {case_key}")
        if pc == "junctionSparseSchur":
            require(values["endpoint_rows"] == endpoint_rows and values["local_solves"] == endpoint_rows,
                    f"incorrect sparse endpoint/setup count for {key}")
            for field in ("reduced_entries", "factor_entries"):
                require(endpoint_rows <= values[field] <= MAX_ENTRIES,
                        f"sparse entry budget failed in {field} for {key}")
        else:
            require(all(values[field] == 0 for field in SPARSE_FIELDS),
                    f"sparse statistics attached to another PC for {key}")
        require(1 <= values["iterations"] <= 480, f"invalid GMRES iteration count for {key}")
        require(values["jvp_calls"] >= values["iterations"] and
                values["inverse_calls"] == values["jvp_calls"] + 1,
                f"inverse/JVP call accounting failed for {key}")
        require(all(values[field] >= 0 for field in TIMINGS), f"negative timing for {key}")
        for field, limit in (("relative_residual", 2e-9), ("relative_solution_error", 5e-6),
                             ("inventory_jvp_error", 5e-12)):
            require(0 <= values[field] <= limit, f"numerical gate failed in {field} for {key}")
        require(values["checkpoint_unchanged"] == 1, f"accepted state changed for {key}")
        values.update(topology=topology, pc=pc, dense_comparison_error=dense_error)
        rows.append(values)
        groups.setdefault(case_key, []).append(values)
    missing = expected - seen
    require(not missing, f"missing {len(missing)} benchmark samples")
    cases = []
    for (topology, depth, ratio), samples in sorted(groups.items()):
        vessels, leaves, junctions, endpoint_rows = topology_counts(topology, depth)
        sparse = [row for row in samples if row["pc"] == "junctionSparseSchur"]
        require(len({tuple(row[field] for field in SPARSE_FIELDS) for row in sparse}) == 1,
                "sparse structural counts changed between repeats")
        pcs = []
        for pc in eligible_pcs(endpoint_rows):
            measured = [row for row in samples if row["pc"] == pc]
            pcs.append({
                "pc": pc, "samples": len(measured),
                "iterations_min": min(row["iterations"] for row in measured),
                "iterations_max": max(row["iterations"] for row in measured),
                **{field + "_median": statistics.median(row[field] for row in measured) for field in TIMINGS},
                "relative_residual_max": max(row["relative_residual"] for row in measured),
                "relative_solution_error_max": max(row["relative_solution_error"] for row in measured),
            })
        cases.append({
            "topology": topology, "depth": depth, "vessels": vessels, "leaves": leaves,
            "ports": leaves + 1, "junctions": junctions, "dt_over_committed_cfl": ratio,
            **{field: sparse[0][field] for field in SPARSE_FIELDS},
            "dense_comparison_error": samples[0]["dense_comparison_error"],
            "inventory_jvp_error": samples[0]["inventory_jvp_error"], "preconditioners": pcs,
        })
    sparse_rows = [row for row in rows if row["pc"] == "junctionSparseSchur"]
    return {
        "schema_version": 1, "accepted": True, "mode": mode,
        "csv_sha256": hashlib.sha256(data).hexdigest(), "samples": len(rows),
        "cases": len(cases), "repeats": repeats, "timings_are_observations": True,
        "max_endpoint_rows": max(row["endpoint_rows"] for row in sparse_rows),
        "max_factor_entries": max(row["factor_entries"] for row in sparse_rows),
        "max_relative_residual": max(row["relative_residual"] for row in rows),
        "max_relative_solution_error": max(row["relative_solution_error"] for row in rows),
        "max_dense_comparison_error": max(row["dense_comparison_error"] for row in rows
                                            if row["dense_comparison_error"] is not None),
        "max_inventory_jvp_error": max(row["inventory_jvp_error"] for row in rows),
        "results": cases,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("--mode", choices=("smoke", "extended"), default="smoke")
    parser.add_argument("--json", type=Path, help="write the audit receipt, including failures")
    args = parser.parse_args(argv)
    try:
        report = audit_bytes(args.csv.read_bytes(), args.mode)
    except (OSError, ValueError, csv.Error) as error:
        report = {"schema_version": 1, "accepted": False, "mode": args.mode, "error": str(error)}
    output = json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
    if args.json:
        args.json.write_text(output, encoding="utf-8")
    print(output, end="")
    return 0 if report["accepted"] else 1


if __name__ == "__main__":
    sys.exit(main())
