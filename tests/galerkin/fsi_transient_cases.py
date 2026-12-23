# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases of the transient fluid–structure gates (registered 2026-12-22): structured meshes with a fluid and a solid
region, built from tensor grids (alternating diagonals; fluid triangles with every vertex on a boundary or the
interface are split at their centroid, as in fsi_cases)."""
import numpy as np

import fsi_cases as fc
from galerkin.fsi import solve_st_venant_kirchhoff_2d, region_submesh


def tensor_mesh(xs, ys, solid_box, tag):
    """Mesh of the grid xs x ys; triangles whose centroid lies in solid_box (x0, x1, y0, y1) are the solid region;
    tag(xm, ym) names the exterior edge with midpoint (xm, ym)."""
    xs, ys = np.asarray(xs, float), np.asarray(ys, float)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    nodes = np.stack([X.ravel(), Y.ravel()], axis=1)
    nx, ny = len(xs) - 1, len(ys) - 1
    idx = lambda i, j: i * (ny + 1) + j                                       # noqa: E731
    tri = []
    for i in range(nx):
        for j in range(ny):
            a, b, c, d = idx(i, j), idx(i + 1, j), idx(i + 1, j + 1), idx(i, j + 1)
            tri += [[a, b, c], [a, c, d]] if (i + j) % 2 == 0 else [[a, b, d], [b, c, d]]
    tri = np.array(tri)
    cen = nodes[tri].mean(axis=1)
    x0, x1, y0, y1 = solid_box
    regions = ((cen[:, 0] > x0) & (cen[:, 0] < x1) & (cen[:, 1] > y0) & (cen[:, 1] < y1)).astype(int)
    names = ["fluid", "solid"]
    edges = np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
    uniq, count = np.unique(edges, axis=0, return_counts=True)
    boundary_edges = {}
    for e in uniq[count == 1]:
        m = nodes[e].mean(axis=0)
        boundary_edges.setdefault(tag(m[0], m[1]), []).append(e.tolist())
    boundary_edges = {k: np.array(v, dtype=int) for k, v in boundary_edges.items()}
    return fc._galerkin_mesh(nodes, tri, regions, names, boundary_edges)


# --- E and T: a cantilever plate in a cavity open on its right side ------------------------------------------------
PLATE = dict(length=0.4, thickness=0.05, y0=0.475)
RHO_F, MU_F = 1.0, 0.01
RHO_S, E_S, NU_S = 10.0, 2.0e3, 0.3
TIP_DEFLECTION = 0.03


def plate_cavity():
    xs = np.concatenate([np.linspace(0.0, 0.4, 9), [0.5, 0.6, 0.7, 0.8, 0.9, 1.0]])
    ys = np.array([0.0, 0.1, 0.2, 0.3, 0.4, 0.45, 0.475, 0.4875, 0.5, 0.5125, 0.525, 0.55, 0.6, 0.7, 0.8, 0.9, 1.0])

    def tag(x, y):
        if abs(x) < 1e-12:
            return "clamp" if 0.475 < y < 0.525 else "left"
        if abs(x - 1.0) < 1e-12:
            return "open"
        return "bottom" if y < 0.5 else "top"
    return tensor_mesh(xs, ys, (0.0, 0.4, 0.475, 0.525), tag)


def plate_start(mesh, straight=False):
    """The plate's static deflection (P2 dofs of the solid region) under a uniform load on its top face, scaled so
    that the tip (0.4, 0.5) moves TIP_DEFLECTION, and its strain energy is the start energy E(0)."""
    solid, _map = region_submesh(mesh, "solid")
    from galerkin import _p2_geometry as p2
    space = p2.space(solid)
    nodes = np.asarray(solid.nodes)
    top = [e for e in np.asarray(solid.boundary_edges["interface"]).tolist()
           if abs(nodes[e[0], 1] - 0.525) < 1e-12 and abs(nodes[e[1], 1] - 0.525) < 1e-12]
    def load(q):
        f = np.zeros((space.size, 2))
        for a, b in top:
            L = abs(nodes[b, 0] - nodes[a, 0])
            f[a, 1] -= q * L / 6
            f[b, 1] -= q * L / 6
            f[space.edge_dof[(min(a, b), max(a, b))], 1] -= q * L * 2 / 3
        return f
    kw = dict(youngs_modulus=E_S, poisson_ratio=NU_S, prescribed_displacement={"clamp": (0.0, 0.0)},
              straight_edges=("interface",) if straight else None)
    tip = lambda r: float(r.evaluate([(0.4, 0.5)])[0, 1])                    # noqa: E731
    q = 1.0
    for _ in range(6):                                                         # secant on the (nearly linear) tip
        q *= -TIP_DEFLECTION / tip(solve_st_venant_kirchhoff_2d(solid, force_per_depth=load(q), **kw))
    r = solve_st_venant_kirchhoff_2d(solid, force_per_depth=load(q), **kw)
    return solid, np.asarray(r.displacement), q


# --- M: an elastic block pushing a fluid column ----------------------------------------------------------------------
CHANNEL = dict(H=1.0, L=10.0, block=0.1)
RHO_B, E_B, NU_B = 1.0, 1.0e3, 0.3
MU_M = 0.047


def block_channel(refine=1):
    yb = np.array([0.0, 0.012, 0.03, 0.06, 0.1, 0.2, 0.3, 0.4, 0.5])
    ys = np.concatenate([yb, 1.0 - yb[-2::-1]])
    xs_s = np.linspace(-0.1, 0.0, 5)
    xs_f = np.array([0.05, 0.1, 0.2, 0.35, 0.55, 0.8, 1.1, 1.5, 2.0, 2.6, 3.3, 4.1, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0])
    xs = np.concatenate([xs_s, xs_f])
    for _ in range(refine - 1):
        xs = np.sort(np.concatenate([xs, 0.5 * (xs[1:] + xs[:-1])]))
        ys = np.sort(np.concatenate([ys, 0.5 * (ys[1:] + ys[:-1])]))

    def tag(x, y):
        if x < 0:
            return "clamp"
        if abs(x - 10.0) < 1e-12:
            return "outlet"
        return "wall"
    return tensor_mesh(xs, ys, (-0.1, 0.0, 0.0, 1.0), tag)


def block_start(mesh, pressure, straight=False):
    """The block's static displacement (P2 dofs of the solid region) under a uniform pressure on its face x = 0, and
    the face's mean x-displacement as a function of a (..., N + E, 2) displacement array."""
    solid, _map = region_submesh(mesh, "solid")
    from galerkin import _p2_geometry as p2
    space = p2.space(solid)
    nodes = np.asarray(solid.nodes)
    face = [e for e in np.asarray(solid.boundary_edges["interface"]).tolist()
            if abs(nodes[e[0], 0]) < 1e-12 and abs(nodes[e[1], 0]) < 1e-12]
    f = np.zeros((space.size, 2))
    for a, b in face:
        L = abs(nodes[b, 1] - nodes[a, 1])
        mid = space.edge_dof[(min(a, b), max(a, b))]
        f[a, 0] -= pressure * L / 6
        f[b, 0] -= pressure * L / 6
        f[mid, 0] -= pressure * L * 2 / 3

    def face_mean(U):
        U = np.asarray(U)
        s = 0.0
        for a, b in face:
            L = abs(nodes[b, 1] - nodes[a, 1])
            mid = space.edge_dof[(min(a, b), max(a, b))]
            s = s + L * (U[..., a, 0] + 4 * U[..., mid, 0] + U[..., b, 0]) / 6
        return s / CHANNEL["H"]
    r = solve_st_venant_kirchhoff_2d(solid, force_per_depth=f, youngs_modulus=E_B, poisson_ratio=NU_B,
                                     prescribed_displacement={"clamp": (0.0, 0.0)},
                                     straight_edges=("interface",) if straight else None)
    return solid, np.asarray(r.displacement), face_mean
