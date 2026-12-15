# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshes, closed forms and error norms of the curved P2 heat and elasticity validation.

The mesh recipes are the registered ones (counter-clockwise triangles in the listed vertex order, so
galerkin keeps them as given):

- ``annulus(a, b, n)`` A: full annulus, n radial and 4n angular divisions; tags inner, outer.
- ``quarter(a, b, n)`` Q: quarter annulus, n radial and 2n angular divisions; tags inner, outer, bottom
  (theta = 0), left (theta = pi/2).
- ``shell(rho1, rho2, n)`` S: (r, z) meridian of a spherical shell, polar angle phi from +z in 4n divisions;
  tags inner, outer, axis_top, axis_bottom.
- ``kirsch(a, L, n)`` K: quarter plate [0, L]^2 without r < a; tags hole, right, top, bottom, left.
- ``layered(a, c, b, n)`` T: two-layer annulus, regions core (a..c) and shell (c..b), interior tag interface.

Errors are relative L2 and H1 (semi)norms on the discrete domain, with the 36-point rule on every mapped
triangle and the exact solution (and its gradient, by complex step) at the mapped points.
"""
import numpy as np

from galerkin import Mesh
from galerkin import _p2_geometry as p2
from galerkin.core.quadrature import triangle_product_rule


def _grid(n_i, n_j, node, periodic, order):
    """Triangles of an (i, j) grid; ``order`` lists the two triangles as tuples of corner names."""
    tris = []
    width = n_j if periodic else n_j + 1
    for i in range(n_i):
        for j in range(n_j):
            corner = {"00": node(i, j), "01": node(i, (j + 1) % width if periodic else j + 1),
                      "10": node(i + 1, j), "11": node(i + 1, (j + 1) % width if periodic else j + 1)}
            for tri in order:
                tris.append([corner[c] for c in tri])
    return np.array(tris)


def _check_kept(mesh, tris):
    assert np.array_equal(mesh.triangles, tris), "galerkin reordered a registered triangle"


def annulus(a, b, n, angular=None):
    nt = 4*n if angular is None else angular
    r = a + (b - a)*np.arange(n + 1)/n
    th = 2*np.pi*np.arange(nt)/nt
    nodes = np.stack([np.outer(r, np.cos(th)), np.outer(r, np.sin(th))], axis=-1).reshape(-1, 2)
    node = lambda i, j: i*nt + j                                                   # noqa: E731
    tris = _grid(n, nt, node, True, (("00", "10", "11"), ("00", "11", "01")))
    ring = lambda i: [[node(i, j), node(i, (j + 1) % nt)] for j in range(nt)]     # noqa: E731
    edges = {"inner": ring(0), "outer": ring(n)}
    mesh = Mesh(nodes, tris, {k: np.unique(v) for k, v in edges.items()}, edges)
    _check_kept(mesh, tris)
    return mesh


def _polar_quarter(radii, angles, point, order, tags):
    """A polar (i radial, j angular, not periodic) grid with the given point map."""
    n, m = len(radii) - 1, len(angles) - 1
    width = m + 1
    nodes = np.array([point(radii[i], angles[j], i, j) for i in range(n + 1) for j in range(m + 1)])
    node = lambda i, j: i*width + j                                                # noqa: E731
    tris = _grid(n, m, node, False, order)
    edges = {name: [[node(*f(k)), node(*g(k))] for k in range(count)] for name, (f, g, count) in tags(n, m, node).items()}
    return nodes, tris, edges


def _quarter_tags(n, m, node, inner="inner", outer="outer", low="bottom", high="left"):
    return {inner: (lambda k: (0, k), lambda k: (0, k + 1), m), outer: (lambda k: (n, k), lambda k: (n, k + 1), m),
            low: (lambda k: (k, 0), lambda k: (k + 1, 0), n), high: (lambda k: (k, m), lambda k: (k + 1, m), n)}


def quarter(a, b, n):
    radii = a + (b - a)*np.arange(n + 1)/n
    angles = (np.pi/2)*np.arange(2*n + 1)/(2*n)
    nodes, tris, edges = _polar_quarter(radii, angles, lambda r, t, i, j: (r*np.cos(t), r*np.sin(t)),
                                        (("00", "10", "11"), ("00", "11", "01")), _quarter_tags)
    mesh = Mesh(nodes, tris, {k: np.unique(v) for k, v in edges.items()}, edges)
    _check_kept(mesh, tris)
    return mesh


def shell(rho1, rho2, n):
    radii = rho1 + (rho2 - rho1)*np.arange(n + 1)/n
    angles = np.pi*np.arange(4*n + 1)/(4*n)
    nodes, tris, edges = _polar_quarter(
        radii, angles, lambda r, t, i, j: (r*np.sin(t), r*np.cos(t)), (("00", "11", "10"), ("00", "01", "11")),
        lambda n_, m_, node: _quarter_tags(n_, m_, node, low="axis_top", high="axis_bottom"))
    nodes[:, 0] = np.where(np.abs(nodes[:, 0]) < 1e-15, 0.0, nodes[:, 0])      # the axis exactly at r = 0
    p = nodes[tris]
    d1, d2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    assert np.all(d1[:, 0]*d2[:, 1] - d1[:, 1]*d2[:, 0] > 0)
    mesh = Mesh(nodes, tris, {k: np.unique(v) for k, v in edges.items()}, edges)
    _check_kept(mesh, tris)
    return mesh


def kirsch(a, L, n):
    angles = (np.pi/2)*np.arange(2*n + 1)/(2*n)

    def point(s, t, i, j):
        outer = (L, L) if j == n else ((L, L*np.tan(t)) if j < n else (L/np.tan(t), L))
        return tuple((1 - s)*a*np.array([np.cos(t), np.sin(t)]) + s*np.array(outer))

    def tags(n_, m_, node):
        return {"hole": (lambda k: (0, k), lambda k: (0, k + 1), m_),
                "right": (lambda k: (n_, k), lambda k: (n_, k + 1), n),
                "top": (lambda k: (n_, n + k), lambda k: (n_, n + k + 1), n),
                "bottom": (lambda k: (k, 0), lambda k: (k + 1, 0), n_),
                "left": (lambda k: (k, m_), lambda k: (k + 1, m_), n_)}
    nodes, tris, edges = _polar_quarter(np.arange(n + 1)/n, angles, point,
                                        (("00", "10", "11"), ("00", "11", "01")), tags)
    nodes[np.abs(nodes) < 1e-14*L] = 0.0                                          # cos(pi/2) exactly 0
    mesh = Mesh(nodes, tris, {k: np.unique(v) for k, v in edges.items()}, edges)
    _check_kept(mesh, tris)
    return mesh


def layered(a, c, b, n):
    nt = 4*n
    r = np.concatenate([a + (c - a)*np.arange(n)/n, c + (b - c)*np.arange(n + 1)/n])
    th = 2*np.pi*np.arange(nt)/nt
    nodes = np.stack([np.outer(r, np.cos(th)), np.outer(r, np.sin(th))], axis=-1).reshape(-1, 2)
    node = lambda i, j: i*nt + j                                                   # noqa: E731
    tris = _grid(2*n, nt, node, True, (("00", "10", "11"), ("00", "11", "01")))
    ring = lambda i: [[node(i, j), node(i, (j + 1) % nt)] for j in range(nt)]     # noqa: E731
    edges = {"inner": ring(0), "interface": ring(n), "outer": ring(2*n)}
    regions = np.repeat(np.arange(2*n) >= n, 2*nt).astype(int)
    mesh = Mesh(nodes, tris, {k: np.unique(v) for k, v in edges.items()}, edges, regions=regions,
                region_names=["core", "shell"])
    _check_kept(mesh, tris)
    return mesh


def circles(**radii):
    """{tag: ((0, 0), radius)} for curved_edges."""
    return {tag: ((0.0, 0.0), float(r)) for tag, r in radii.items()}


class Captured:
    """Every P2 unknown of the solves run inside ``with Captured(galerkin._heat_p2) as seen:``.

    The public results keep their P1 shapes (the field at the nodes); the private P2 body returns every
    unknown, which the error norms need. ``seen.last`` is the last solve's dict of fields."""

    def __init__(self, module):
        self.module, self.last = module, None

    def __enter__(self):
        self.original = self.module.solve

        def solve(*args, **kwargs):
            self.last = self.original(*args, **kwargs)
            return self.last
        self.module.solve = solve
        return self

    def __exit__(self, *exc):
        self.module.solve = self.original


# -- exact gradients and error norms ------------------------------------------------------------

def gradient(f, points, step=1e-30):
    """(..., 2) gradient of a scalar f, or (..., k, 2) of a (..., k) one, by complex step."""
    points = np.asarray(points, dtype=complex)
    out = []
    for d in range(2):
        shifted = points.copy()
        shifted[..., d] += 1j*step
        out.append(np.imag(f(shifted))/step)
    return np.stack(out, axis=-1)


def dof_points(mesh, curved_edges):
    """(N + E, 2) point of every P2 unknown, as the solves place them."""
    from galerkin import _p2_boundary
    return _p2_boundary.dof_points(mesh, geometry(mesh, curved_edges)[0])


def geometry(mesh, curved_edges):
    """The P2 space and the (T, 6, 2) element nodes, as the solves build them."""
    sp = p2.curve(p2.space(mesh), mesh, curved_edges)
    return sp, p2.element_nodes(mesh, sp, sp.moved or {})


def errors(mesh, curved_edges, values, exact, axisymmetric=False):
    """(relative L2, relative H1 seminorm) of the P2 field ``values`` (N+E,) or (N+E, k) against ``exact``."""
    sp, X = geometry(mesh, curved_edges)
    bary, weights = triangle_product_rule()
    points, grad, det = p2.iso_geometry(X, bary)
    w = weights[None, :]*det/2*p2.measure(points, axisymmetric)
    local = np.asarray(values)[sp.cells]                                          # (T, 6[, k])
    uh = np.einsum("qi,ti...->tq...", p2.basis(bary), local)
    duh = np.einsum("tqid,ti...->tq...d", grad, local)
    u = np.real(exact(points + 0j))
    du = gradient(exact, points)
    sq = lambda a: a.reshape(a.shape[0], a.shape[1], -1)                            # noqa: E731
    l2 = np.sqrt(np.sum(w*np.sum(sq(uh - u)**2, axis=2))/np.sum(w*np.sum(sq(u)**2, axis=2)))
    h1 = np.sqrt(np.sum(w*np.sum(sq(duh - du)**2, axis=2))/np.sum(w*np.sum(sq(du)**2, axis=2)))
    return l2, h1


def orders(values):
    """log2 of successive ratios (each level halves h)."""
    values = np.asarray(values, dtype=float)
    return np.log2(values[:-1]/values[1:])


def lattice_min_det(mesh, curved_edges, k=20):
    """Smallest det J / (2 straight area) of every curved triangle on the (k+1)(k+2)/2 barycentric lattice."""
    sp, X = geometry(mesh, curved_edges)
    curved = np.isin(sp.cells[:, 3:], list((sp.moved or {}).keys())).any(axis=1)
    pts = [(i/k, j/k) for i in range(k + 1) for j in range(k + 1 - i)]
    bary = np.array([(1 - a - b, a, b) for a, b in pts])
    ref = p2.reference_gradients(bary)
    J = np.einsum("tka,qkb->tqab", X[curved], ref)
    det = J[..., 0, 0]*J[..., 1, 1] - J[..., 0, 1]*J[..., 1, 0]
    v = X[curved, :3]
    straight = (v[:, 1, 0] - v[:, 0, 0])*(v[:, 2, 1] - v[:, 0, 1]) - (v[:, 1, 1] - v[:, 0, 1])*(v[:, 2, 0] - v[:, 0, 0])
    return float((det/straight[:, None]).min()), int(curved.sum())
