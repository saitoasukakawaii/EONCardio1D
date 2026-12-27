"""Optional, offline TBADFlow print-mesh cross-check (NumPy only).

Use transverse slices to identify which end actually changed. These are
print-wall intersections, not normal-to-centerline lumen or orifice areas.
"""
import argparse
import io
import json
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np
from tbadflow_data import MESH_SHA, verified


def contours(tri, z):
    """Intersect an oriented wall mesh with a horizontal plane off vertices."""
    d = tri[:, :, 2]-z
    if (d == 0.).any():
        raise ValueError("choose a plane which avoids mesh vertices")
    sel = (d.min(axis=1) < 0.) & (d.max(axis=1) > 0.)
    if not sel.any():
        raise ValueError("empty section")
    t, d = tri[sel, :, :2], d[sel]
    i, j = np.nonzero((d < 0.) != np.roll(d < 0., -1, axis=1))
    k = (j+1) % 3
    xy = t[i, j]+(t[i, k]-t[i, j])*(d[i, j]/(d[i, j]-d[i, k]))[:, None]
    # Joining pairs of the same geometric point from neighboring triangles
    # makes the loop order independent of triangle order and winding.
    points, inv = np.unique(xy.round(7), axis=0, return_inverse=True)
    adjacency = {}
    for left, right in inv.reshape(-1, 2):
        if left != right:
            adjacency.setdefault(left, []).append(right)
            adjacency.setdefault(right, []).append(left)
    if any(len(v) != 2 for v in adjacency.values()):
        raise ValueError("open or nonmanifold contour")
    result = []
    while adjacency:
        path = [next(iter(adjacency))]
        while True:
            u, v = adjacency.pop(path[-1])
            nxt = u if len(path) == 1 or u != path[-2] else v
            if nxt == path[0]:
                break
            path.append(nxt)
        p = points[path]
        q = np.roll(p, -1, axis=0)
        cross = p[:, 0]*q[:, 1]-p[:, 1]*q[:, 0]
        area = cross.sum()/2
        center = (cross[:, None]*(p+q)).sum(0)/(6*area)
        result.append((float(abs(area)), center, p))
    return sorted(result, key=lambda item: -item[0])


def polygons(tri, z):
    return [(area, center) for area, center, _ in contours(tri, z)]


def estimate(tri):
    # Approximate axial distances only. Near the arch, select the descending
    # contour rather than the separate ascending aorta. The endpoint and
    # landmark levels are estimates based on Fig. 2 and the reference mesh.
    levels = [1732, 1706, 1676, 1640, 1620, 1589, 1558]
    path = [np.array([25., 51., 1751.])]
    distances = []
    total = 0.
    for level in sorted(set(range(1560, 1741, 5)) | set(levels), reverse=True):
        z = level+.1
        rings = polygons(tri, z)
        xy = next(center for _, center in rings if level < 1690 or center[1] > 30.)
        path.append(np.r_[xy, z])
        total += float(np.linalg.norm(path[-1]-path[-2]))
        if level in levels:
            distances.append(round(total, 2))
    return distances


def meshes(path):
    with ZipFile(io.BytesIO(verified(path, MESH_SHA))) as z:
        for name in ("OR", "EN", "EX"):
            filename, = (f for f in z.namelist() if "/TBAD_"+name+"_" in f)
            raw = z.read(filename)
            vertices = re.findall(rb"vertex ([^\r\n]+)", raw)
            tri = np.fromstring(b" ".join(vertices), sep=" ").reshape(-1, 3, 3)
            if not np.isfinite(tri).all() or len(tri) != raw.count(b"facet normal"):
                raise ValueError(f"unexpected mesh in {filename}")
            yield name, filename, tri


def check(path):
    report = {}
    for name, filename, tri in meshes(path):
        item = {"file": filename, "triangles": len(tri)}
        for pos, height in (("upstream", 1751.1), ("downstream", 1589.1)):
            item[pos] = [round(a, 2) for a, _ in polygons(tri, height) if a > 1.]
        if name == "OR":
            item["approximate_station_tear_outlet_mm"] = estimate(tri)
        report[name] = item
    for site, changed, unchanged in (("upstream", "EX", "EN"), ("downstream", "EN", "EX")):
        original = report["OR"][site]
        if (len(original) != 2 or len(report[changed][site]) != 3
                or not np.allclose(original, report[unchanged][site], rtol=0., atol=.1)):
            raise ValueError("unexpected opening topology")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh", type=Path)
    args = parser.parse_args()
    print(json.dumps(check(args.mesh), indent=2))
