#!/usr/bin/env python3
"""Read two specific TU/e PDFs offline. Emit SI inputs and figure traces.

Kroon et al. 2012 doi:10.1155/2012/156094
Mulder 2011 thesis ch. 5 (doi:10.1016/j.medengphy.2010.09.021)
The topology is a manual reading of Fig. 5.1. See kroon.md for conventions.
Only numerical data are extracted. No downloaded PDFs are needed by the solver.
"""
import argparse
import csv
import hashlib
import json
import logging
import math
from pathlib import Path

from kroon_reference import Wall

# Zero-based page indices include the portal cover. Check decoded page content
# streams, since the date in the additional cover changes on each download.
KROON = {
    3: "593fe9683ca454ea6ff0a4c37811f7014171f5f25d165947c717bda1dc6ed073",
    6: "9890e9e74ae83bd32f1966f6a74805cfd9b05cf2896e7380386519f7cc65e083",
    7: "d11bdcf7a497fa6e695b9268ec4d8e123f75c80a2486ee3663d9788ca9c87040",
}
MULDER = {
    76: "87e73d03d6557ffda4e8d5ecd920baec836e759fe6d1bda9ed8cd9cec9e75f4a",
    77: "9f0ff24a777684ffabd4d84cc2d1c961c67ce77acc0d5f205ba8ccd23fec4ae7",
    85: "f39925ac0946fcea272c317a8344446b810b6527c47189f160adff6959d90938",
    86: "2d24b72f81c4c9f97f55c3a49d7cb75ec108c793c173e1e190eec530d22233ee",
}
# Junctions identified by the first vessel ending there. Root node 0.
UPSTREAM = (0, 1, 2, 3, 4, 4, 5, 7, 7, 9,
            12, 9, 12, 13, 13, 15, 15, 17, 17, 18,
            19, 19, 18, 1, 3, 24, 25, 26, 27, 27,
            30, 30, 28, 28, 34, 34, 2, 24, 37, 37,
            38, 38, 26, 25, 43, 45, 45, 46, 47, 46,
            47, 40, 42, 52, 53, 52, 53, 56, 57, 57)
MERGES = {44: 43, 50: 40, 51: 42, 60: 56}


def checked_pages(path, hashes):
    from pypdf import PdfReader
    logging.getLogger("pypdf").setLevel(logging.ERROR)
    pdf = PdfReader(path)
    for i, digest in hashes.items():
        if (len(pdf.pages) <= i or
                hashlib.sha256(pdf.pages[i].get_contents().get_data()).hexdigest() != digest):
            raise ValueError(f"{path} page {i+1} differs from the audited TU/e source")
    return {i: pdf.pages[i] for i in hashes}


def table(text, skip, factors):
    rows = {}
    for line in text.strip().splitlines()[skip:]:
        columns = line.split()
        fields = [float(s) * factor for s, factor in
                  zip(columns[-len(factors):], factors, strict=True)]
        if any(not math.isfinite(x) or x <= 0 for x in fields):
            raise ValueError(f"bad numerical row {line}")
        for item in columns[0].split("/"):
            key = int(item)
            if key in rows:
                raise ValueError(f"repeated vessel {key}")
            rows[key] = fields
    return rows


def network(geometry, loads):
    if set(geometry) != set(range(1, 61)):
        raise ValueError("expected 60 vessel IDs")
    leaves = set(geometry) - set(UPSTREAM) - set(MERGES)
    if set(loads) != leaves or len(leaves) != 24:
        raise ValueError("expected Windkessels on exactly 24 terminal vessels")
    edges = []
    for i, sn in enumerate(UPSTREAM, 1):
        length, rp, rd, h0, young = geometry[i]
        edge = dict(label=f"v{i}", sn=sn, tn=MERGES.get(i, i), L=length,
                    Rp=rp, Rd=rd, h0=h0, E=young)
        if i in loads:
            z, r, c = loads[i]
            edge["wk3"] = dict(Z=z, R=r, C=c)
        edges.append(edge)
    return edges


def vertices(ops, begin, end):
    points = []
    for args, op in ops[begin:end]:
        if op not in (b"l", b"m") or len(args) != 2:
            raise ValueError(f"unexpected PDF graphics operator {op}")
        x, y = map(float, args)
        if points and points[-1] == (x, y):
            continue  # duplicated vertex where the illustrator split a stroke
        if points and x <= points[-1][0]:
            raise ValueError("non-increasing abscissas")
        points.append((x, y))
    return points


def calibrated(points, ya, yb, lo, hi):
    x0, x1 = points[0][0], points[-1][0]
    return [((x-x0)/(x1-x0), lo+(y-ya)*(hi-lo)/(yb-ya)) for x, y in points]


def stroke(ops, start, end):
    # Dashed strokes in publication order can consist of many reversed-order
    # subpaths. Retain just the drawn points, coalescing rounded abscissas.
    rows = {}
    for args, op in ops[start:end]:
        if op not in (b"m", b"l") or len(args) != 2:
            raise ValueError(f"unexpected PDF stroke operator {op}")
        x, y = map(float, args)
        rows.setdefault(x, set()).add(y)
    if max(max(v)-min(v) for v in rows.values()) > .06:
        raise ValueError("overlapping figure traces")
    return [(x, sum(y)/len(y)) for x, y in sorted(rows.items())]


def fig5(ops):
    # (pressure breaks, flow breaks, lower/upper pressure ticks,
    #  lower/upper flow ticks, flow range mL/s, x limits for dashes)
    groups = {
        "aorta": ((2961, 3830, 4692, 5592, 6465, 7378, 8271),
                  (19, 276, 569, 1091, 1659, 2273, 2921),
                  403.306, 527.091, 403.306, 526.610, -100, 500, 194.796, 315.585),
        "arm": ((9071, 9979, 10894, 11822, 12756, 13679, 14583),
                (14583, 14910, 15302, 15878, 16505, 17161, 17833),
                402.236, 525.906, 402.236, 526.020, -10, 50, 364.225, 484.946),
        "brain": ((17833, 18715, 19601, 20483), (20483, 21102, 21461, 22173),
                  589.285, 713.070, 600.762, 713.070, 0, 10, 225.822, 347.176),
    }
    traces = {}
    for name, (pb, qb, pa, pz, qa, qz, lo, hi, x0, x1) in groups.items():
        for i, (a, b) in enumerate(zip(pb, pb[1:]), 1):
            series = calibrated(stroke(ops, a, b), pa, pz, -5000, 25000)
            traces[f"{name}_p{i}"] = ("p_Pa", series)
        for i, (a, b) in enumerate(zip(qb, qb[1:]), 1):
            points = stroke(ops, a, b)
            series = [((x-x0)/(x1-x0), (lo+(y-qa)*(hi-lo)/(qz-qa))*1.e-6) for x, y in points]
            if series[0][0] != 0. or not .98 < series[-1][0] < 1.:
                raise ValueError(f"unexpected {name} flow axis")
            traces[f"{name}_q{i}"] = ("q_m3_s", series)
    return traces


def fig6a(ops):
    # Alternating light (q) and dark (p) columns, sorted left to right.
    bars = sorted((float(v[0]), float(v[3])) for v, op in ops[109:241]
                  if op == b"re" and float(v[3]) > 0)
    if len(bars) != 22:
        raise ValueError("expected eleven pressure-flow pairs")
    def error(h):
        return 10**(-4+4*h/(709.890-545.392))
    return [(i+2, error(bars[2*i+1][1]), error(bars[2*i][1])) for i in range(11)]


def figure_traces(kroon, mulder):
    # Fig. 1(b), 0 to 500 mL/s. A separate endpoint-zero calibration
    # quantifies the effect of the slight offset of the drawn horizontal axis.
    inlet = vertices(kroon[3].get_contents().operations, 954, 1757)
    ops = kroon[7].get_contents().operations
    p = vertices(ops, 381, 504)
    q = vertices(ops, 887, 1010)
    if (len(inlet), len(p), len(q)) != (801, 123, 123) or inlet[0][1] != inlet[-1][1]:
        raise ValueError("unexpected Fig. 1(b) or Fig. 6(b) geometry")
    traces = fig5(kroon[6].get_contents().operations)
    root = traces["aorta_q6"][1]
    # Separate sensitivity experiments, never averaged with the primary Fig. 1.
    # Close the last gap of the dashed stroke by periodic interpolation.
    root_periodic = root + [(1., root[0][1])]
    other = calibrated(vertices(mulder[77].get_contents().operations, 1319, 1420),
                       2981.16, 3827.95, 0, 500e-6)
    if len(other) != 101 or abs(other[-1][1]-other[0][1]) > 1.e-8:
        raise ValueError("unexpected Mulder Fig. 5.2 root stroke")
    other[-1] = (1., other[0][1])  # 0.01 PDF units of ordinate rounding
    def dashed(a, b, axis, ya, yb, lo, hi):
        x0, x1 = axis[0][0], axis[-1][0]
        return [((x-x0)/(x1-x0), lo+(y-ya)*(hi-lo)/(yb-ya)) for x, y in stroke(ops, a, b)]
    return {
        **traces,
        "inlet": ("q_m3_s", calibrated(inlet, 616.485, 679.690, 0, 500e-6)),
        "inlet_zero": ("q_m3_s", calibrated(inlet, inlet[0][1], 679.690, 0, 500e-6)),
        "inlet_aorta": ("q_m3_s", root_periodic),
        "inlet_mulder": ("q_m3_s", other),
        "ulnar": ("p_Pa", calibrated(p, 536.938, 700.278, -5000, 25000)),
        "acom": ("q_m3_s", calibrated(q, 536.817, 700.157, -.2e-6, 1.e-6)),
        "ulnar12": ("p_Pa", dashed(504, 667, p, 536.938, 700.278, -5000, 25000)),
        "acom12": ("q_m3_s", dashed(719, 887, q, 536.817, 700.157, -.2e-6, 1.e-6)),
    }


def startup(edges):
    """Audit Eq. 5 primitive where negative areas make normal evaluation fail."""
    records = []
    for edge in edges:
        for side in ("Rp", "Rd"):
            w = Wall(edge[side], edge["h0"], edge["E"])
            def ratio(p):
                return 1 + w.ca/w.a0 * (w.beta1*(p-w.p0) + w.beta2*w.p2 *
                       (math.atan((p-w.p1)/w.p2)-math.atan((w.p0-w.p1)/w.p2)))
            if ratio(0.) <= 0:
                lo, hi = 0., w.p0
                for _ in range(60):
                    mid = (lo+hi)/2
                    if ratio(mid) <= 0:
                        lo = mid
                    else:
                        hi = mid
                records.append([edge["label"], side, ratio(0.), hi])
    return records


def extract(kroon_path, mulder_path, out):
    mulder = checked_pages(mulder_path, MULDER)
    geometry = table(mulder[85].extract_text(), 4, [.01, .01, .01, 1e-4, 1e6])
    loads = table(mulder[86].extract_text(), 3, [1e9, 1e9, 1e-10])
    edges = network(geometry, loads)
    kroon = checked_pages(kroon_path, KROON)
    traces = figure_traces(kroon, mulder)
    bars = fig6a(kroon[7].get_contents().operations)
    out.mkdir(exist_ok=True, parents=True)
    with (out / "bars.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["simulation", "p_rel_l2", "q_rel_l2"])
        writer.writerows(bars)
    for label, (unit, trace) in traces.items():
        with (out / f"{label}.csv").open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(["phase", unit])
            writer.writerows(trace)
    with (out / "startup.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["label", "radius", "A_zero_over_A0", "zero_area_Pa"])
        writer.writerows(startup(edges))
    (out / "network.json").write_text(json.dumps(edges, indent=2, allow_nan=False)+"\n")
    (out / "source.json").write_text(json.dumps({
        "kroon": KROON, "mulder": MULDER,
        "input_sha256": [hashlib.sha256(p.read_bytes()).hexdigest()
                         for p in (kroon_path, mulder_path)],
        "output_sha256": {name: hashlib.sha256((out/name).read_bytes()).hexdigest()
                          for name in ["network.json", "startup.csv", "bars.csv",
                                       *(label+".csv" for label in traces)]}
    }, indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kroon", type=Path)
    parser.add_argument("mulder", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    extract(args.kroon, args.mulder, args.out)
