# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshes and exact forces of the electrostatic force tests (galerkin.electrostatic_force)."""
import numpy as np

from galerkin import Mesh, annulus_mesh
from galerkin.mesh3d import Mesh3D

A, B, OFFSET = 1.0, 3.0, 0.8
# F/(eps0 V^2) = (1/2) dC/dc: closed form (cylinders, per metre) and image series (spheres), registered.
CYLINDERS = 0.680148092045635
SPHERES = 1.118075103013507


def _shifted(points, axis, scale, offset):
    p = np.array(points, dtype=float)
    p[:, axis] += offset*(B - np.linalg.norm(points, axis=1))/(B - A)
    return p*scale


def cylinders(n, scale=1.0, offset=OFFSET):
    m = annulus_mesh(A, B, n, 6*n)
    return Mesh(_shifted(m.nodes, 0, scale, offset), m.triangles, m.boundary, m.boundary_edges)


def cylinder_curves(scale=1.0):
    return {"inner": ((OFFSET*scale, 0.0), A*scale), "outer": ((0.0, 0.0), B*scale)}


def spheres_rz(n, scale=1.0, offset=OFFSET):
    from test_electrostatics_p2_curved_patch import sphere_capacitor
    m = sphere_capacitor(n, A, B)
    return Mesh(_shifted(m.nodes, 1, scale, offset), m.triangles, m.boundary, m.boundary_edges)


def sphere_curves(scale=1.0):
    return {"inner": ((0.0, OFFSET*scale), A*scale), "outer": ((0.0, 0.0), B*scale)}


def spheres_3d(level, layers):
    """Eccentric spheres: an icosahedron split ``level`` times, extruded in geometric radial steps."""
    g = (1 + np.sqrt(5))/2
    p = [(-1, g, 0), (1, g, 0), (-1, -g, 0), (1, -g, 0), (0, -1, g), (0, 1, g), (0, -1, -g), (0, 1, -g), (g, 0, -1),
         (g, 0, 1), (-g, 0, -1), (-g, 0, 1)]
    f = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6),
         (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9), (4, 9, 5), (2, 4, 11), (6, 2, 10), (8, 6, 7),
         (9, 8, 1)]
    p, f = np.array(p, dtype=float), np.array(f)
    p /= np.linalg.norm(p, axis=1)[:, None]
    for _ in range(level):
        e = np.sort(np.concatenate([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]]), axis=1)
        edges, inv = np.unique(e, axis=0, return_inverse=True)
        a, b, c = (len(p) + inv.reshape(-1)).reshape(3, -1)
        mid = p[edges].sum(axis=1)
        p = np.concatenate([p, mid/np.linalg.norm(mid, axis=1)[:, None]])
        f = np.concatenate([np.stack(t, axis=1) for t in ((f[:, 0], a, c), (f[:, 1], b, a), (f[:, 2], c, b), (a, b, c))])
    n, f = len(p), np.sort(f, axis=1)
    radii = A*(B/A)**(np.arange(layers + 1)/layers)
    points = (radii[:, None, None]*p[None]).reshape(-1, 3)
    tets = []
    for k in range(layers):                                 # each prism in three, by global node order
        lo, hi = f + k*n, f + (k + 1)*n
        tets += [np.stack([lo[:, 0], lo[:, 1], lo[:, 2], hi[:, 2]], 1), np.stack([lo[:, 0], lo[:, 1], hi[:, 1], hi[:, 2]], 1),
                 np.stack([lo[:, 0], hi[:, 0], hi[:, 1], hi[:, 2]], 1)]
    tets = np.concatenate(tets)
    x = _shifted(points, 0, 1.0, OFFSET)
    q = x[tets]
    flip = np.linalg.det(q[:, 1:] - q[:, :1]) < 0
    tets[flip] = tets[flip][:, [0, 2, 1, 3]]
    return Mesh3D(x, tets), np.arange(n), np.arange(layers*n, (layers + 1)*n)


def grid(xs, ys, keep=None, region=None, region_names=None):
    """A tensor mesh of the points xs, ys, each cell cut in two, without the cells whose centre fails ``keep``; the
    exterior edges are tagged by side for a rectangle and node sets are left to the caller."""
    xs, ys = np.asarray(xs, dtype=float), np.asarray(ys, dtype=float)
    nx, ny = len(xs), len(ys)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    p = np.column_stack([X.ravel(), Y.ravel()])
    i, j = (v.ravel() for v in np.meshgrid(np.arange(nx - 1), np.arange(ny - 1), indexing="ij"))
    a, b, c, d = i*ny + j, (i + 1)*ny + j, (i + 1)*ny + j + 1, i*ny + j + 1
    t = np.concatenate([np.stack([a, b, c], 1), np.stack([a, c, d], 1)])
    centre = np.stack([(xs[i] + xs[i + 1])/2, (ys[j] + ys[j + 1])/2], axis=1)
    centre = np.concatenate([centre, centre])
    if keep is not None:
        chosen = keep(centre[:, 0], centre[:, 1])
        t, centre = t[chosen], centre[chosen]
    used = np.unique(t)
    new = np.full(len(p), -1)
    new[used] = np.arange(len(used))
    regions = None if region is None else np.asarray(region(centre[:, 0], centre[:, 1]), dtype=int)
    return Mesh(p[used], new[t], {}, {}, regions, region_names)


def comb(thickness, n, length=8.0):
    """The upper half of a semi-infinite plate (half ``thickness``) ending at x = 0 midway in a grounded channel,
    gap 1: (mesh, plate nodes, ground nodes, end nodes). The axial force on it is eps0 V^2/2 for any end shape."""
    top = 1.0 + thickness
    m = grid(np.linspace(-length, length, int(2*length*n) + 1), np.linspace(0, top, int(round(top*n)) + 1),
             None if thickness == 0 else lambda x, y: ~((x < 0) & (y < thickness)))
    x, y = np.asarray(m.nodes).T
    tol = 1e-9
    plate = np.flatnonzero((x <= tol) & (y <= thickness + tol))
    return m, plate, np.flatnonzero(y >= top - tol)


def block(n):
    """The block [1, 2] x [0.75, 1.75] in the grounded box [0, 4] x [0, 3], n cells per unit (n divisible by 4)."""
    m = grid(np.linspace(0, 4, 4*n + 1), np.linspace(0, 3, 3*n + 1),
             lambda x, y: ~((x > 1) & (x < 2) & (y > .75) & (y < 1.75)))
    x, y = np.asarray(m.nodes).T
    tol = 1e-9
    inner = (x >= 1 - tol) & (x <= 2 + tol) & (y >= .75 - tol) & (y <= 1.75 + tol)
    outer = (x < tol) | (x > 4 - tol) | (y < tol) | (y > 3 - tol)
    return m, np.flatnonzero(inner), np.flatnonzero(outer)


def surface_sum(result, nodes, axis):
    """The one-layer force: the nodal forces summed over a conductor's degrees of freedom."""
    f = getattr(result, "applied_force_per_depth", None)
    f = result.applied_force if f is None else f
    total = f[nodes, axis].sum()
    if getattr(result, "edges", None) is not None:
        on = np.all(np.isin(result.edges, nodes), axis=1)
        total += f[len(f) - len(on):][on, axis].sum()
    return total
