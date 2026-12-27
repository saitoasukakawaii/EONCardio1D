"""Read Xiao Figs. 13 and 14 directly from the author's vector PDF.

Source-dependent indices refer to fill operators only on pages 23 and 24. The black
trace has gaps. Read the midpoints of its flat caps, never a connector across
a gap. Independently sample the envelope of the continuous red trace.
"""
import hashlib
from pathlib import Path

import numpy as np

from xiao_network import PAPER_SHA256


SITES = {
    "A": ("Ao1", 0), "B": ("Brachiocephalic", 1), "C": ("L_carotid", 1),
    "D": ("L_subclavian", 1), "E": ("SMA", 1), "F": ("R_renal", 1),
    "G": ("IMA", 1), "H": ("R_iliac", 1),
}
# Black paths following the red ones. These are indices of paint/end-path
# operations, not raw PDF object IDs. Group pressure first, flow second.
BLACK = (23, 55, 87, 119, 151, 183, 215, 249, 278, 306, 338, 366, 394, 422, 454, 486)
GRID = (1, 33, 65, 97, 129, 161, 193, 225, 260, 288, 316, 348, 376, 404, 432, 464)
YMARKS = ([[8, 10, 12, 14, 16]]*7 + [[8, 10, 12, 14, 16, 18]] +
          [[0, 200, 400], [0, 20, 40], [-5, 0, 5, 10, 15], [0, 20, 40],
           [0, 20, 40], [0, 20, 40], [-5, 0, 5, 10, 15], [-20, 0, 20, 40, 60]])
# Printed avg, max, sys and dias values in percent. No use in calibration.
PRINTED = (
    (1.26, 5.12, -2.90, .98), (1.27, 4.86, -3.80, .89),
    (1.26, 4.67, -3.48, .80), (1.21, 4.35, -3.12, .74),
    (1.08, 4.54, -.51, -.45), (1.11, 4.26, -.55, -.34),
    (1.39, 5.41, -4.05, -.93), (2.06, 7.54, -4.76, -.99),
    (0., 0., 0., 0.), (4.17, 15., -6.44, 7.43), (4., 13.4, -6.30, 4.15),
    (3.46, 11.7, -9.18, 4.22), (1.98, 7.36, .72, .24), (1.49, 5.39, -.89, -.18),
    (3.03, 12.4, -3.16, .46), (4.94, 21.5, -4.07, .32),
)


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def paint(pdf, page=23):
    require(page in (23, 24), "expected Fig. 13 or 14")
    path = Path(pdf)
    require(hashlib.sha256(path.read_bytes()).hexdigest() == PAPER_SHA256, "unexpected Xiao source")
    from pypdf import PdfReader
    doc = PdfReader(path)
    graphics = {}
    stack = []
    state = 0., 0., (0., 0., 0.)
    parts, poly = [], []
    index = 0
    for args, op in doc.pages[page-1].get_contents().operations:
        x, y, colour = state
        if op == b"q":
            stack.append(state)
        elif op == b"Q":
            state = stack.pop()
        elif op == b"cm":
            a, b, c, d, dx, dy = map(float, args)
            # The only scaled object on this page is the central raster.
            require((a, b, c, d) == (1., 0., 0., 1.) or index == 1, "unexpected transform")
            state = x+dx, y+dy, colour
        elif op == b"rg":
            state = x, y, tuple(map(float, args))
        elif op == b"g":
            state = x, y, (float(args[0]),)*3
        elif op in (b"m", b"l", b"c", b"re"):
            if op in (b"m", b"re"):
                if len(poly) > 1:
                    parts.append(poly)
                poly = []
            if op == b"re":
                p, q, w, h = map(float, args)
                poly = [(x+p, y+q), (x+p+w, y+q+h)]
            else:
                end = x+float(args[-2]), y+float(args[-1])
                if op == b"c" and (page == 24 or index+1 in BLACK):
                    # Subdivide the red contours before vertical intersection.
                    p0 = poly[-1]
                    p1 = x+float(args[0]), y+float(args[1])
                    p2 = x+float(args[2]), y+float(args[3])
                    for s in (.25, .5, .75):
                        a = 1.-s
                        poly.append(tuple(a**3*p0[i]+3*a*a*s*p1[i]+3*a*s*s*p2[i]+s**3*end[i]
                                          for i in (0, 1)))
                poly.append(end)
        elif op in (b"f", b"n", b"S", b"f*"):
            if len(poly) > 1:
                parts.append(poly)
            if parts:
                graphics[index] = (colour, parts)
            parts, poly = [], []
            index += 1
            if index > (BLACK[-1] if page == 23 else 153):
                break
    return graphics


def caps(contour, width=.8315):
    """The path closes on its first cap. The other cap faces back across
    the stroke. A side can also have the stroke length (Fig. 13, P at G).
    Use the orientation to disambiguate only if that actually happens.
    """
    v = np.asarray(contour, dtype=float)
    require(v.ndim == 2 and v.shape[1] == 2 and len(v) >= 4 and np.isfinite(v).all(),
            "invalid outline")
    if np.linalg.norm(v[0]-v[-1]) > .004:
        v = np.vstack([v, v[0]])
    side = np.diff(v, axis=0)
    lengths = np.linalg.norm(side, axis=1)
    candidates = np.flatnonzero(abs(lengths-width) < .004)
    require(len(candidates) >= 2, "cannot identify two dash caps at the printed stroke width")
    start, other = candidates[-1], candidates[:-1]
    require(np.linalg.norm(v[start+1]-v[0]) < .004, "expected cap at outline closure")
    if len(other) > 1:
        orientation = (side[other]@side[start])/(lengths[other]*lengths[start])
        other = other[orientation < -.5]
    require(len(other) == 1, "ambiguous cap direction")
    indices = np.array([start, other[0]])
    xy = (v[indices]+v[indices+1])*.5
    return xy[np.argsort(xy[:, 0])]


def black_points(parts, width=.8315):
    points = []
    for part in parts:
        if len(part) == 2 and width == .382:
            # Fig. 14 includes three isolated lines with zero filled area.
            continue
        start, end = caps(part, width)
        # A single dash split between two PDF paths has two coincident caps.
        if points and np.linalg.norm(points[-1]-start) < .004:
            points[-1] = (points[-1]+start)*.5
        else:
            points.append(start)
        points.append(end)
    require(len(points) >= 2, "no usable dashes")
    array = np.array(points)
    require(np.all(np.diff(array[:, 0]) > 0.), "ambiguous cap order")
    return array


def red(parts, xpos):
    xpos = np.asarray(xpos, dtype=float)
    require(xpos.ndim == 1 and len(xpos) > 0 and np.isfinite(xpos).all()
            and np.all(np.diff(xpos) > 0.), "invalid sampling axis")
    pairs = np.concatenate([np.stack([v, np.roll(v, -1, axis=0)], axis=1) for v in parts])
    x0, x1 = pairs[:, 0, 0], pairs[:, 1, 0]
    y0, y1 = pairs[:, 0, 1], pairs[:, 1, 1]
    # Vertical half-open scan lines. Use both outer contours of the red ink.
    low = np.searchsorted(xpos, np.minimum(x0,x1), side="left")
    high = np.searchsorted(xpos, np.maximum(x0,x1), side="left")
    indices = np.repeat(np.arange(len(x0)), high-low)
    jj = np.arange(len(indices))+low[indices]-np.repeat(np.cumsum(high-low)-(high-low), high-low)
    y = y0[indices]+(y1[indices]-y0[indices])*(xpos[jj]-x0[indices])/(x1[indices]-x0[indices])
    top = np.full_like(xpos,-np.inf)
    bottom = np.full_like(xpos,np.inf)
    np.maximum.at(top,jj,y)
    np.minimum.at(bottom,jj,y)
    require(np.all(top > bottom), "missing red stroke")
    return (top+bottom)/2, (top-bottom)/2


def axes(graphics, grid, path, ymarks, tolerance=.015):
    def tick(i):
        colour, parts = graphics[i]
        require(colour == (0., 0., 0.) and len(parts) == 1 and len(parts[0]) == 2,
                "expected a single black tick rectangle")
        return np.array(parts[0])

    tx = [tick(grid+11)[0, 0]] + [tick(grid+j)[:, 0].mean() for j in (3, 5, 7, 9)]
    ty = [tick(j)[:, 1].mean() for j in range(grid+11, path-1, 2)]
    x, y = np.arange(5)*.2, np.array(ymarks)
    require(len(y) == len(ty), "ordinate marks")
    full, outer, deviations = [], [], []
    for unit, width in ((x, tx), (y, ty)):
        fit = np.polyfit(unit, width, 1)
        full.append(fit)
        outer.append(np.polyfit(unit[[0, -1]], [width[0], width[-1]], 1))
        deviations.append(float(max(abs(np.polyval(fit, unit)-width))))
    require(all(v[0] > 0. for v in full) and max(deviations) < tolerance,
            "nonlinear or inverted chart calibration")
    return np.array(full), np.array(outer), deviations


def extract(pdf):
    graphics = paint(pdf)
    refs = {}
    for i, path in enumerate(BLACK):
        field, site = "P" if i < 8 else "Q", list(SITES)[i % 8]
        black, dashes = graphics[path]
        solid, parts = graphics[path-1]
        require(black == (0., 0., 0.) and solid[0] > .9 and max(solid[1:]) < .2, "trace colour")
        ink = black_points(dashes)
        full, outer, deviations = axes(graphics, GRID[i], path, YMARKS[i])
        values = (ink-full[:, 1])/full[:, 0]
        alternative = (ink-outer[:, 1])/outer[:, 0]
        require(values[0, 0] >= 0. and values[-1, 0] < .955, "time outside cycle")
        t = (np.arange(955)+.5)*.001
        line, half = red(parts, np.polyval(full[0], t))
        red_values = (line-full[1, 1])/full[1, 0]
        refs[field+site] = dict(black=values, outer=alternative,
                                red=np.column_stack([t, red_values]), printed=PRINTED[i],
                                fragments=len(dashes), axes=full, residual=deviations,
                                half=half/full[1, 0])
    return refs
