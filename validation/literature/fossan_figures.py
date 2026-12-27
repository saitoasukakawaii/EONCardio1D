"""Extract vector curves from the pinned paper. Never infer hidden pixels.

The journal PDF stores each continuous trace as one filled outline, and each
dashed trace as a group of disjoint filled outlines, even where the red
reduced network obscures the black baseline. Retain both layers separately.
"""
from dataclasses import dataclass

from fossan_source import PAPER, T, check, require

# Printed scales checked against the tick marks. The limits in Fig. 15
# extend half a tick beyond the 70 and 140 mmHg labels.
PRESSURE = (1, 5, 7, 46)
FLOW = (5, 68)  # outlet of right common carotid, inlet of right MCA
PAGES = {6: 8, 13: 12, 14: 13, 15: 13}
CLIPS = {6: (0, 1, 2, 3), 13: (0, 1, 2, 3), 14: (0, 1, 2, 3), 15: (4, 5, 6, 7)}


@dataclass(frozen=True)
class Trace:
    figure: int
    panel: int
    site: int
    mode: str
    layer: str
    box: tuple
    limits: tuple
    time: object
    value: object
    # Sensitivity of reading a dash by bounding-box centre vs. area centroid.
    alt_time: object
    alt_value: object


def limits(figure, panel):
    if figure == 13:
        return 60., 170.
    if figure == 15:
        return 65., 145.
    if panel % 2 == 0:
        return 0., 25.
    return (2., 4.5) if figure == 6 else (1.5, 4.5)


def clips(ops):
    for i, (args, operator) in enumerate(ops):
        if operator != b"W":
            continue
        if ops[i-1][1] == b"re":
            box = tuple(map(float, ops[i-1][0]))
        elif [op for _, op in ops[i-5:i]] == [b"m", b"l", b"l", b"l", b"l"]:
            x, y = map(float, ops[i-5][0])
            right, top = map(float, ops[i-3][0])
            box = (x, y, right-x, top-y)
        else:
            continue
        if 100 < box[2] < 130 and 90 < box[3] < 135:
            yield i, box


def paths(ops, start, resolution=96):
    """Decode the simple translated cubic paths inside one axes clip."""
    import numpy as np
    stack = []
    translation = np.zeros(2)
    color = "full"
    polygons, path = [], []
    t = np.arange(1, resolution+1)[:, None]/resolution
    for args, op in ops[start+1:]:
        if op == b"q":
            stack.append((translation, color))
        elif op == b"Q":
            if not stack:
                require(not polygons and not path, "unfinished curve")
                return
            translation, color = stack.pop()
        elif op == b"cm":
            require(list(args[:4]) == [1, 0, 0, 1], "unexpected curve transform")
            translation = translation+np.array(args[4:], dtype=float)
        elif op == b"scn":
            color = "full" if float(args[0]) < .2 else "reduced"
        elif op in (b"m", b"l"):
            if op == b"m" and path:
                polygons.append(np.array(path))
                path = []
            path.append(translation+np.array(args, dtype=float))
        elif op == b"c":
            a = path[-1]
            b, c, d = np.array(args, dtype=float).reshape(3, 2)+translation
            path.extend((1-t)**3*a+3*t*(1-t)**2*b+3*t*t*(1-t)*c+t**3*d)
        elif op == b"f":
            require(len(path) >= 3, "empty filled polygon")
            polygons.append(np.array(path))
            yield color, polygons
            polygons, path = [], []
        else:
            require(op in (b"h", b"cs", b"gs", b"n"), f"unexpected path operator {op}")
    raise ValueError("unclosed clip")


def centroid(points):
    """Translation-stable shoelace centroid for a single dash."""
    import numpy as np
    p = points-points[0]
    q = np.roll(p, -1, axis=0)
    weights = p[:, 0]*q[:, 1]-p[:, 1]*q[:, 0]
    require(abs(weights.sum()) > 1e-8, "degenerate dash")
    return points[0]+((p+q)*weights[:, None]).sum(0)/(3*weights.sum())


def continuous(polygon, x):
    """Midpoint of the upper and lower outline at interior abscissae."""
    import numpy as np
    a, b = polygon, np.roll(polygon, -1, axis=0)
    values = []
    for u in x:
        mask = (a[:, 0] <= u) != (b[:, 0] <= u)
        left, right = a[mask], b[mask]
        require(len(left) >= 2 and len(left) % 2 == 0, "missing cross section")
        y = left[:, 1]+(u-left[:, 0])*(right[:, 1]-left[:, 1])/(right[:, 0]-left[:, 0])
        values.append(.5*(min(y)+max(y)))
    return np.column_stack((x, values))


def read(figure, panel, box, curves):
    import numpy as np
    pressure = figure in (13, 15)
    site = PRESSURE[panel] if pressure else FLOW[panel % 2]
    lo, hi = limits(figure, panel)
    x, y, w, h = box

    def convert(points):
        a = (points[:, 0]-x)*T/w
        b = (points[:, 1]-y)*(hi-lo)/h+lo
        require(np.all(np.diff(a) > 0.) and 0 <= a[0] < .025 and .775 < a[-1] <= T
                and np.min(b) >= lo-1 and np.max(b) <= hi+1, "curve outside axes")
        return a, b

    require(len(curves) == (4 if pressure else 2), "unexpected number of plotted curves")
    for k, (color, polygons) in enumerate(curves):
        require(color == ("full" if k % 2 == 0 else "reduced"), "wrong layer order")
        if k < 2:
            mode = "ageing" if figure == 14 else "healthy"
            require(len(polygons) == 1, "expected one solid trace")
            # Omit the clipped end caps. Never fill in the missing endpoints.
            xy = alt = continuous(polygons[0], np.linspace(x+1, x+w-1, 401))
        else:
            mode = "ageing" if figure == 13 else "coarctation"
            require(40 <= len(polygons) <= 80, "unexpected dash count")
            xy = np.array([centroid(p) for p in polygons])
            alt = np.array([.5*(p.min(0)+p.max(0)) for p in polygons])
        yield Trace(figure, panel, site, mode, color, box, (lo, hi),
                    *convert(xy), *convert(alt))


def extract(folder, resolution=96):
    from pypdf import PdfReader
    doc = PdfReader(check(folder/PAPER, PAPER))
    traces = []
    for page in sorted(set(PAGES.values())):
        ops = doc.pages[page-1].get_contents().operations
        boxes = list(clips(ops))
        for figure in PAGES:
            if PAGES[figure] != page:
                continue
            for panel, j in enumerate(CLIPS[figure]):
                start, box = boxes[j]
                traces.extend(read(figure, panel, box, list(paths(ops, start, resolution))))
    traces.extend(rate_curves(doc.pages[13].get_contents().operations, resolution))
    return traces


def rate_curves(ops, resolution=96):
    """Figures 16 and 17 use open stroked paths. Two cycles share each axis."""
    import numpy as np
    lines = []
    before = None
    color = None
    u = np.arange(1, resolution+1)[:, None]/resolution
    for j, (a, op) in enumerate(ops):
        if op == b"SCN":
            color = "full" if a[0] < .2 else "reduced"
        elif op == b"m":
            before = j
        elif op == b"S" and before is not None and j-before > 25:
            trans, op0 = ops[before-1]
            require(op0 == b"cm" and list(trans[:4]) == [1, 0, 0, 1], "unexpected path origin")
            line = [np.array(ops[before][0], dtype=float)]
            for args, command in ops[before+1:j]:
                if command == b"l":
                    line.append(np.array(args, dtype=float))
                else:
                    require(command == b"c", "unknown pulse drawing command")
                    b, c, d = np.array(args, dtype=float).reshape(3, 2)
                    line.extend((1-u)**3*line[-1]+3*u*(1-u)**2*b+3*u*u*(1-u)*c+u**3*d)
            lines.append((color, np.array(line)+np.array(trans[4:], dtype=float)))
            if len(lines) % 4 == 0:
                # Each four strokes are followed by the horizontal and vertical frame.
                panel = (len(lines)//4-1) % 4
                figure = 16 if len(lines) <= 16 else 17
                site = PRESSURE[panel] if figure == 16 else FLOW[panel % 2]
                lo, hi = (50., 140.) if figure == 16 else ((0., 30.) if not panel % 2 else (1., 4.5))
                edge = next(k for k in range(j+1, len(ops))
                            if ops[k][1] == b"l" and ops[k][0][0] > 90)
                x, top = map(float, ops[edge-2][0][4:])
                width, height = float(ops[edge][0][0]), float(ops[edge+4][0][1])
                box = x, top-height, width, height
                for ix, (layer, points) in enumerate(lines[-4:]):
                    mode = "slow" if ix < 2 else "fast"
                    period = 60./56 if ix < 2 else .5
                    offset = 0. if ix < 2 else 60./56+.05
                    require(layer == ("full" if ix % 2 == 0 else "reduced"), "wrong pulse layer")
                    seconds = (points[:, 0]-x)*1.8/width-offset
                    mm = (points[:, 1]-top)*(hi-lo)/height+hi
                    # Source coordinates have 0.001 pt precision. Bound cumulative
                    # translation and frame rounding by 0.003 pt (about 48 us).
                    require(max(abs(seconds[0]), abs(seconds[-1]-period))*width/1.8 < .003
                            and np.all(np.diff(seconds) > 0), "invalid pulse coordinates")
                    grid = np.linspace(.001, period-.001, 401)
                    value = np.interp(grid, seconds, mm)
                    yield Trace(figure, panel, site, mode, layer, box, (lo, hi), grid, value, grid, value)
            before = None
        elif op == b"S":
            before = None
    require(len(lines) == 32, "missing inflow comparison")
