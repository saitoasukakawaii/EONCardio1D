"""Passive oscillatory laminar friction for a single simply connected polygon.

Diffusion problem: https://arxiv.org/abs/physics/0511056. The reduction,
mesh and time-domain parametrization here are specific to this project.
Lengths are in equal-area radii, z = Laplace frequency * R0**2 / nu.
"""
import argparse
from dataclasses import dataclass
import json
import math
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.spatial import Delaunay, cKDTree


def _inside(p, points):
    """Even-odd ray intersections. Visit only points in each edge's y range."""
    order = points[:, 1].argsort()
    x, y = points[order].T
    a, b = p, np.roll(p, -1, axis=0)
    low = np.minimum(a[:, 1], b[:, 1])
    high = np.maximum(a[:, 1], b[:, 1])
    hit = np.zeros(len(order), dtype=bool)
    for (x0, y0), (x1, y1), i, j in zip(a, b, y.searchsorted(low), y.searchsorted(high)):
        if i < j:
            hit[i:j] ^= x[i:j] < x0 + (y[i:j]-y0)*((x1-x0)/(y1-y0))
    result = np.empty_like(hit)
    result[order] = hit
    return result


def _mesh(p, n):
    """Refine four times near no-slip walls. Require the full boundary."""
    refinements = 4
    h = 1./n
    lo, hi = p.min(axis=0), p.max(axis=0)
    nx, ny = (math.ceil(width/h) for width in hi-lo)
    if nx*ny > 2_000_000 or nx < 1 or ny < 1:
        raise ValueError("section bounding box too large for this grid")
    edges = np.roll(p, -1, axis=0)-p
    # The hydraulic diameter 4A/P must span at least eight finest cells.
    lengths = np.linalg.norm(edges, axis=1)
    if 4.*math.pi/lengths.sum() < 8.*h/2**refinements:
        raise ValueError("thin section is underresolved, increase n")
    counts = np.ceil(lengths*2**refinements/h).astype(int)
    if counts.sum() > 500_000:
        raise ValueError("unresolved or excessively long contour")
    wall = np.concatenate([v+(np.arange(k)/k)[:, None]*d for v, d, k in zip(p, edges, counts)])
    tree = cKDTree(wall)
    centers = .5*(lo+hi) + h*(np.indices((nx, ny)).reshape(2, -1).T - .5*(np.array([nx, ny])-1))
    nodes = []
    for level in range(refinements+1):
        dist = tree.query(centers)[0]
        keep = dist > (2. if level < refinements else .65)*h
        q = centers[keep]
        nodes.append(q[_inside(p, q)])
        if level < refinements:
            children = .25*h*np.array([[-1, -1], [1, -1], [-1, 1], [1, 1]])
            centers = (centers[~keep, None, :]+children).reshape(-1, 2)
            h *= .5
    x = np.concatenate([wall, *nodes])
    t = Delaunay(x).simplices
    # Qhull may report roundoff-sized triangles along subdivided straight
    # edges. Never integrate them. The edge audit below must still pass.
    a, b, c = x[t].transpose(1, 0, 2)
    u, v = b-a, c-a
    det = u[:, 0]*v[:, 1]-u[:, 1]*v[:, 0]
    tol = 64.*np.finfo(float).eps*np.max(abs(x))*np.max(abs(u)+abs(v), axis=1)
    t = t[(det > tol) & _inside(p, x[t].mean(axis=1))]
    # P2 nodes are ordered by vertices, then edges opposite those vertices.
    i, j = np.roll(t, -1, axis=1), np.roll(t, 1, axis=1)
    edge_id = len(x)*np.minimum(i, j)+np.maximum(i, j)
    ids, inv, uses = np.unique(edge_id.ravel(), return_inverse=True, return_counts=True)
    ring = np.arange(len(wall))
    boundary = np.r_[ring[:-1]*(len(x)+1)+1, len(wall)-1]
    if (not np.array_equal(ids[uses == 1], np.sort(boundary)) or (uses > 2).any()
            or len(np.unique(t)) != len(x)):
        raise ValueError("triangulation did not recover the polygon, refine or check the contour")
    interior = np.r_[np.arange(len(x)) >= len(wall), uses == 2]
    dofs = np.where(interior, np.cumsum(interior)-1, -1)
    return x[t], dofs[np.column_stack([t, len(x)+inv.reshape(t.shape)])]


@dataclass
class Diffusion:
    stiffness: object
    mass: object
    load: np.ndarray
    perimeter_ratio: float

    def solution(self, z):
        return spsolve(self.stiffness+z*self.mass, self.load)

    def gain(self, z):
        """Independent full complex solve, including the discrete mass defect."""
        return .5*(1./(self.load @ self.solution(z))-z)


def discretize(contour, n):
    """Continuous quadratic triangles. n is the bulk cells per area radius."""
    p = np.asarray(contour, dtype=float)
    if (p.ndim != 2 or p.shape[1] != 2 or len(p) < 3 or not np.isfinite(p).all()
            or not isinstance(n, int) or n < 3):
        raise ValueError("expected a finite polygon and integer resolution >= 3")
    p = p-.5*(p.max(axis=0)+p.min(axis=0))
    q = np.roll(p, -1, axis=0)
    area = .5*abs((p[:, 0]*q[:, 1]-p[:, 1]*q[:, 0]).sum())
    lengths = np.linalg.norm(p-q, axis=1)
    if not (np.isfinite(area) and area > 0. and np.min(lengths) > 0. and len(np.unique(p, axis=0)) == len(p)):
        raise ValueError("degenerate section edge or area")
    radius = math.sqrt(area/math.pi)
    x, cells = _mesh(p/radius, n)
    opposite = np.roll(x, 1, axis=1)-np.roll(x, -1, axis=1)
    twice = opposite[:, 1, 0]*opposite[:, 2, 1]-opposite[:, 1, 1]*opposite[:, 2, 0]
    weight = twice/(2.*math.pi)
    if (weight <= 0.).any() or abs(weight.sum()-1.) > 1.e-10:
        raise ValueError("invalid or overlapping section elements")
    # Gradients of the three barycentric coordinates up to common rotation.
    grad = opposite/twice[:, None, None]
    k = np.zeros((len(x), 6, 6))
    # Mid-edge quadrature is exact for products of P2 gradients.
    for l in .5*(1.-np.eye(3)):
        d = np.zeros((6, 3))
        d[:3] = np.diag(4.*l-1.)
        for i in range(3):
            d[3+i, i-1] = 4.*l[i-2]
            d[3+i, i-2] = 4.*l[i-1]
        gradients = d @ grad
        k += gradients @ gradients.transpose(0, 2, 1)/3.
    eye = np.eye(3)
    m = np.block([[7.*eye-1., -4.*eye], [-4.*eye, 16.*(1.+eye)]])/180.
    count = cells.max()+1
    rows, cols = np.broadcast_arrays(cells[:, :, None], cells[:, None, :])
    mask = (rows >= 0) & (cols >= 0)

    def assemble(a):
        values = (weight[:, None, None]*a)[mask]
        return coo_matrix((values, (rows[mask], cols[mask])), shape=(count, count)).tocsc()

    mid = cells[:, 3:]
    load = np.bincount(mid[mid >= 0], np.repeat(weight/3., 3)[(mid >= 0).ravel()], minlength=count)
    return Diffusion(assemble(k), assemble(m), load, float(lengths.sum()/(2.*math.pi*radius)))


def reduce_kernel(problem):
    """Project onto the unit-mean steady solution and zero-mean perturbations.

    Eliminate the latter in mass eigenvectors orthonormal in stiffness.
    This gives positive real rates and nonnegative gains without curve fits.
    """
    v = problem.solution(0.)
    chi = 1./(8.*(problem.load @ v))
    v *= 8.*chi
    columns = []
    for s in np.geomspace(2., 2.e5, 15):
        u = problem.solution(s)
        columns.append(u/(problem.load @ u)-v)
    b = np.column_stack(columns)
    k = b.T @ (problem.stiffness @ b)
    scale = np.sqrt(np.diag(k))
    eig, rot = np.linalg.eigh(k/scale[:, None]/scale[None, :])
    keep = eig > 1.e-12*eig[-1]
    b = (b/scale) @ (rot[:, keep]/np.sqrt(eig[keep]))
    mass_v = problem.mass @ v
    eig, rot = np.linalg.eigh(b.T @ (problem.mass @ b))
    rates = 1./eig
    coupling = (rot.T @ (b.T @ mass_v))**2
    defect = v @ mass_v-1.-rates @ coupling
    if not (np.isfinite(chi) and chi >= 1. and (rates > 0.).all() and defect >= -1.e-10):
        raise ArithmeticError("invalid steady gain, diffusion rates or mass defect")
    gains = .5*rates**2*coupling
    modes = [[float(r), float(g)] for r, g in zip(rates, gains) if g > 0.]
    # Represent the small residual inertance in-band with one fast relaxation.
    if defect > 0.:
        r = max(1.e8, 2.*float(rates.max()))
        modes.append([r, float(.5*r*defect)])
    return dict(resistance_ratio=float(chi), perimeter_ratio=problem.perimeter_ratio,
                modes=sorted(modes))


def gain(kernel, z):
    return 4.*kernel["resistance_ratio"]+sum(b*z/(z+p) for p, b in kernel["modes"])


def blend(a, b, t):
    """Convex interpolation of complete gains. Merge any shared poles."""
    if not 0. <= t <= 1.:
        raise ValueError("expected interpolation weight in [0,1]")
    out = {key: (1.-t)*a[key]+t*b[key] for key in ("resistance_ratio", "perimeter_ratio")}
    terms = {}
    for weight, kernel in [(1.-t, a), (t, b)]:
        if weight > 0.:
            for p, g in kernel["modes"]:
                terms[p] = terms.get(p, 0.)+weight*g
    if len(terms) > 34:
        raise ValueError("interpolated wall kernel exceeds solver capacity")
    out["modes"] = [[p, terms[p]] for p in sorted(terms)]
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("contour", type=Path, help="two-column x,y CSV in boundary order, no header "
                        "or repeated endpoint, any consistent length unit")
    parser.add_argument("--resolution", type=int, default=24, help="bulk cells per equal-area radius")
    parser.add_argument("--out", type=Path, help="write wall_kernel mapping in JSON, default stdout")
    args = parser.parse_args()
    points = np.loadtxt(args.contour, delimiter=",", ndmin=2)
    kernel = reduce_kernel(discretize(points, args.resolution))
    encoded = json.dumps(kernel, allow_nan=False)
    if args.out is None:
        print(encoded)
    else:
        args.out.write_text(encoded+"\n", encoding="utf-8")
