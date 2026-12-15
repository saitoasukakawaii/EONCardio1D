"""Compare monitored junction heads on two adaptive time grids (SI units)."""
import argparse
from bisect import bisect_left
import csv
import json
import math
from pathlib import Path


def read_nodes(directory):
    series = {}
    with (Path(directory) / "cuff_nodes.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            node, degree = int(row["node"]), int(row["degree"])
            t, head = float(row["last_mid_s"]), float(row["last_head_Pa"])
            begin, end = float(row["start_s"]), float(row["end_s"])
            times, heads, previous, ports = series.setdefault(node, ([], [], 0., degree))
            if (not all(map(math.isfinite, (t, head, begin, end))) or
                    not begin <= t <= end or end <= begin or begin != previous or
                    (times and t <= times[-1]) or degree != ports):
                raise ValueError(f"invalid or noncontiguous history for node {node}")
            times.append(t)
            heads.append(head)
            series[node] = times, heads, end, degree
    if not series or len({item[2] for item in series.values()}) != 1:
        raise ValueError("missing or incomplete node history")
    return series


def compare(loaded, control, start, stop, threshold):
    """First sampled threshold crossing, with no extrapolation of either run."""
    if not (all(map(math.isfinite, (start, stop, threshold))) and 0 <= start < stop and threshold > 0):
        raise ValueError("invalid time range or pressure threshold")
    active, reference = read_nodes(loaded), read_nodes(control)
    if active.keys() != reference.keys():
        raise ValueError("mismatched monitored nodes")
    report = []
    for node, (times, heads, end, degree) in active.items():
        base, values, other_end, ports = reference[node]
        if degree != ports or stop > min(end, other_end):
            raise ValueError(f"mismatched degree or insufficient duration at node {node}")
        first, peak, count = None, 0., 0
        for t, head in zip(times, heads):
            if not start <= t <= stop or t < base[0] or t > base[-1]:
                continue
            k = bisect_left(base, t)
            ref = values[k]
            if base[k] != t:
                weight = (t-base[k-1])/(base[k]-base[k-1])
                ref = values[k-1] + weight*(values[k]-values[k-1])
            delta = abs(head-ref)
            count += 1
            peak = max(peak, delta)
            if first is None and delta >= threshold:
                first = t
        if not count:
            raise ValueError(f"no overlapping samples at node {node}")
        report.append(dict(node=node, degree=degree, samples=count,
                           first_s=first, max_abs_delta_Pa=peak))
    return dict(start_s=start, stop_s=stop, threshold_Pa=threshold, nodes=report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("loaded", type=Path)
    parser.add_argument("control", type=Path)
    parser.add_argument("--start", type=float, required=True)
    parser.add_argument("--stop", type=float, required=True)
    parser.add_argument("--threshold-pa", dest="threshold", type=float, default=10.)
    print(json.dumps(compare(**vars(parser.parse_args())), indent=2, allow_nan=False))
