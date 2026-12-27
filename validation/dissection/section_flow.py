"""Steady laminar flow in a measured polygon, with no-slip on the actual contour.

Dimensionless Poiseuille resistance divided by that of a circle of equal area.
See Mortensen et al., https://arxiv.org/abs/physics/0412015. Distances to
the enclosing edges enter the two one-sided spacings in a Shortley-Weller
stencil. Input is a simple polygon in order, without holes.
"""
import math

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


def _intervals(points, axis, grid, h):
    """Lengths to the adjacent wall or axial neighbor, in units of h."""
    x, y = points[:, axis], points[:, 1-axis]
    x1, y1 = np.roll(x, -1), np.roll(y, -1)
    left = np.zeros((grid.size, grid.size))
    right = np.zeros_like(left)
    for j, height in enumerate(grid):
        hits = (y <= height) != (y1 <= height)
        if not hits.any():
            continue
        t = (height-y[hits])/(y1[hits]-y[hits])
        cut = np.sort(x[hits]+t*(x1[hits]-x[hits]))
        # Multiple intervals are allowed, e.g. across a crescent.
        k = np.searchsorted(cut, grid, side="right")
        inside = k % 2 == 1
        left[j, inside] = (grid[inside]-cut[k[inside]-1])/h
        right[j, inside] = (cut[k[inside]]-grid[inside])/h
    return (left, right) if axis == 0 else (left.T, right.T)


def solve(contour, resolution):
    """Solve -laplacian(u)=1, u=0 at the polygon. Return shape metrics.

    The longest bounding-box dimension has unit length during solution.
    Input units enter only the reported area and perimeter. Grid point
    values are integrated by midpoint quadrature; check grid convergence.
    """
    p = np.asarray(contour, dtype=float)
    if (p.ndim != 2 or p.shape[1] != 2 or len(p) < 3 or not np.isfinite(p).all()
            or not isinstance(resolution, int) or resolution < 8):
        raise ValueError("expected a polygon and at least eight grid points")
    size = float(np.ptp(p, axis=0).max())
    if size <= 0.:
        raise ValueError("degenerate contour")
    p = (p-.5*(p.min(axis=0)+p.max(axis=0)))/size
    q = np.roll(p, -1, axis=0)
    area = float(.5*abs((p[:, 0]*q[:, 1]-p[:, 1]*q[:, 0]).sum()))
    perimeter = float(np.linalg.norm(q-p, axis=1).sum())
    if not area > 0.:
        raise ValueError("zero polygon area")
    n = resolution
    h = 1./n
    grid = (np.arange(n)+.5)*h-.5
    distances = [_intervals(p, a, grid, h) for a in (0, 1)]
    # A grid point on the no-slip boundary is a prescribed zero.
    mask = np.minimum.reduce([s for pair in distances for s in pair]) > 1.e-9
    j, i = np.nonzero(mask)
    total = i.size
    if total < 20 or abs(total*h*h-area) > .1*area:
        raise ValueError("section is underresolved or not a simple polygon")
    indices = np.full((n, n), -1, dtype=int)
    block = np.arange(total)
    indices[j, i] = block
    diag = np.zeros(total)
    rows, cols, values = [block], [block], [diag]
    for axis, (a, b) in enumerate(distances):
        a, b = a[mask], b[mask]
        al, bl = np.minimum(a, 1.), np.minimum(b, 1.)
        diag += 2./(al*bl)
        for sign, d, step in ((-1, a, al), (1, b, bl)):
            connect = d > 1.+1.e-9
            neighbor = indices[j[connect]+sign*axis, i[connect]+sign*(1-axis)]
            if (neighbor < 0).any():
                raise ValueError("inconsistent boundary crossing")
            rows.append(block[connect])
            cols.append(neighbor)
            values.append(-2./(step[connect]*(al[connect]+bl[connect])))
    operator = coo_matrix((np.concatenate(values), (np.concatenate(rows), np.concatenate(cols))),
                          shape=(total, total)).tocsc()
    u = spsolve(operator, np.full(total, h*h))
    if not np.isfinite(u).all() or not (u > 0.).all():
        raise ArithmeticError("non-positive flow in a driven cross section")
    flux = h*h*float(u.sum())
    return dict(area=area*size**2, perimeter=perimeter*size, points=int(total),
                resistance=area**2/(8.*math.pi*flux),
                momentum=area*h*h*float(u @ u)/flux**2)
