#!/usr/bin/env python3
"""Deterministic closed stress fixture for the 396-file reader and time stepper.

All dimensions and parameters are synthetic. No site matches an author label.
Exercise both serial circuits, shortcuts, load taps, 24 layers and 4 valves.
"""
import argparse
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from mynard_validate import audit_raw


def fixture(path):
    nodes = [(4., 0.), (8., 0.), (10., 0.), (4., 0.)]
    cells, edges, sites, layers = [], [], [], []

    def node(p, c=0.):
        nodes.append((p, c))
        return len(nodes)-1

    def edge(*args):
        edges.append(args)
        return len(edges)-1

    def tube(left, right, length, area, p0, c0):
        copies = 2 if len(sites) < 40 else 1
        mid = node(p0)
        cells.append((mid, length, area/copies, copies, c0, p0, 250.))
        start = edge(left, mid, 0)
        edge(mid, right, 0)
        sites.append((f"fixture{len(sites)}", mid, start, start+1, copies, 1))

    valves = [edge(0, 3, 4, 0), edge(1, 2, 4, 1)]
    for circuit, (ventricle, atrium, pa, pv, ca, cv) in enumerate(
            [(2, 0, 82., 4., 520., 220.), (3, 1, 13., 8., 280., 200.)]):
        gate = node(pa)
        artery = [node(pa) for _ in range(97)]
        vein = [node(pv) for _ in range(96)]+[atrium]
        tube(ventricle, gate, 2., 5., pa, ca)
        valves.append(edge(gate, artery[0], 4, 2+circuit))
        for i in range(96):
            tube(artery[i], artery[i+1], .55, 4.-i/100, pa, ca)
            tube(vein[i], vein[i+1], .54, 5.+i/100, pv, cv)
        for i in range(5):
            tube(artery[4+15*i], artery[11+15*i], 4., .3, pa, ca)
        for j in range(24):
            a = node(pa, .035 if not circuit else .09)
            b = node(pv, .8 if not circuit else .16)
            multiplicity = 2 if 24*circuit+j < 43 else 1
            for k in range(multiplicity):
                edge(artery[96-k], a, 1, (.45 if circuit else 2.)*multiplicity)
                edge(b, vein[k], 1, (.18 if circuit else .7)*multiplicity)
            edge(a, b, 2, 1.5 if circuit else 23., pa)
        if circuit == 0:
            for region in range(8):
                a, b = node(pa, .003), node(pv, .01)
                edge(artery[8+region], a, 1, 3.)
                edge(b, vein[66+region], 1, 1.)
                for j in range(3):
                    left, right = node(46., .001), node(20., .004)
                    layer = len(layers)
                    layers.append((left, right, region % 3, (2*j+1)/6, 1., 2., .125))
                    edge(a, left, 3, 135., layer, 0)
                    edge(left, right, 3, 115., layer, 1)
                    edge(right, b, 3, 70., layer, 2)
    with path.open("x") as f:
        print(len(nodes), len(edges), len(cells), len(layers), len(sites), file=f)
        for group in (nodes, edges, cells, layers, sites):
            for values in group:
                print(*values, file=f)
        print(*valves, file=f)
    return nodes, edges, cells, layers, sites


def run(executable, root):
    source = root/"fixture.dat"
    nodes, edges, cells, layers, sites = fixture(source)

    def solve(key, mode=None, expect_error=False, data=source):
        folder = root/key
        command = [executable, data, folder, "2", "1600", "0", "1"]
        if mode is not None:
            command.append(mode)
        proc = subprocess.run(command, capture_output=True, text=True, timeout=90)
        if expect_error != (proc.returncode != 0):
            raise AssertionError((command, proc.stderr))
        if expect_error:
            return
        result, _, signals, cycles = audit_raw(folder)
        expected = "erratum" if mode in (None, "text") else mode
        if (result["settings"]["mode"] != expected or result["paper_qualified"]
                or result["junction_and_storage_error_ml"] > 1e-9 or len(cycles) != 2):
            raise AssertionError(result)
        print(key, result["segment_error_ml"], result["junction_and_storage_error_ml"])
        return np.stack([signals[k] for k in ("RA", "LA", "Vlv", "Vrv")])

    correct = solve("default")
    np.testing.assert_array_equal(correct, solve("alias", "text"))
    for mode in ("net", "table"):
        alternate = solve(mode, mode)
        if np.max(np.abs(alternate[:2]-correct[:2])) < .01:
            raise AssertionError("atrium did not respond to "+mode)
    solve("default", expect_error=True)
    solve("wrong", "typo", expect_error=True)

    def damaged(index, field, value, expected):
        lines = source.read_text().splitlines()
        values = lines[index].split()
        values[field] = str(value)
        lines[index] = " ".join(values)
        path = root/"broken.dat"
        path.write_text("\n".join(lines)+"\n")
        dest = root/"bad-output"
        proc = subprocess.run([executable, path, dest, "2", "1600", "0", "1"],
                              text=True, capture_output=True, timeout=10)
        if proc.returncode == 0 or expected not in proc.stderr or dest.exists():
            raise AssertionError((expected, proc.stderr))

    edge0 = 1+len(nodes)
    cell0 = edge0+len(edges)
    layer0 = cell0+len(cells)
    site0 = layer0+len(layers)
    first_layer = next(i for i, edge in enumerate(edges) if edge[2] == 3)
    damaged(edge0, 1, 2, "atrioventricular")
    damaged(cell0, 3, 1.25, "multiplicity")
    damaged(site0, 4, 3, "site mapping")
    damaged(layer0, 0, layers[1][0], "layer pressure node")
    damaged(layer0, 3, 1.5, "depth or weight")
    damaged(edge0+first_layer, 1, layers[1][0], "layer direction")
    damaged(site0+1, 2, len(edges), "site")

    def reject(name, edit):
        file = root/"default"/name
        original = file.read_text()
        modified = edit(original.splitlines())
        if modified == original.splitlines():
            raise AssertionError("unchanged fixture")
        try:
            file.write_text("\n".join(modified)+"\n")
            try:
                audit_raw(root/"default")
            except ValueError:
                return
            raise AssertionError("corrupt "+name+" accepted")
        finally:
            file.write_text(original)

    reject("settings.csv", lambda s: [s[0], s[1].replace(",0.05,", ",0.005,")])
    reject("ledger.csv", lambda s: [*s[:2], s[2].split(",")[0]+","+s[1].split(",",1)[1], *s[3:]])
    reject("transfers.csv", lambda s: [s[0], s[1].replace("0,0,3,", "0,0.1,3,"), *s[2:]])
    reject("convergence.csv", lambda s: [s[0], s[1], "2,nan,"+s[2].split(",",2)[2]])
    print("Synthetic fixture only. Passed alias, mode, conservation and corruption checks.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        run(args.exe.resolve(), Path(folder))
