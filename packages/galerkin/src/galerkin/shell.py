# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Curved shells as flat triangular facets in 3D: membrane, bending and transverse shear.

Import this submodule explicitly; docs/packages/galerkin/shell.md holds the contract. Static, linear;
solve_shell for one isotropic layer, solve_laminated_shell for a ply stack (galerkin.laminated_plate's plies)
with temperature loads. Each triangle carries a local frame (e1, e2, n): e1 along its first edge, n the
normal of its vertex order. Unknowns at every vertex and edge midpoint: the displacement u and the
rotation vector theta, both in global axes. On a facet:

- membrane: the in-plane displacement (u . e1, u . e2) in P2, energy 1/2 int eps:A:eps;
- bending and shear: galerkin.mindlin_plate's Duran-Liberman type element with w = u . n at the
  vertices (P1) and beta = n x theta in P2 (beta is the plate's rotation, u_a(z) = -z beta_a), the
  transverse shear reduced onto the lowest-order Nedelec space;
- drilling: the Hughes-Brezzi term 1/2 int G h (theta . n - omega)^2, omega the facet's in-plane
  rotation 1/2 (d u2/d x1 - d u1/d x2), consistent with the exact solution.

The normal displacement at an edge midpoint follows its two vertices: u_m . n_m = 1/2 (u_a + u_b) . n_m,
n_m the mean normal of the facets that share the edge. Supports and these ties enter as linear
constraints with Lagrange multipliers.

SI units, keyword-only registry names. JAX or PyTorch values raise TypeError.
"""
from __future__ import annotations

import copy
import warnings
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.sparse.csgraph import connected_components

from .core.checks import contains_live
from .core.quadrature import congruence_integral
from . import _laminate_common
from ._public import ResultSurface, refuse_text
from .large_deflection import NEGLIGIBLE, amplitude
from .laminated_plate import IsotropicPly, OrthotropicPly
from .mesh import ShellMesh
from ._plate_common import (MID_RULE, SEVEN_RULE, SOUND, PlateGeometry, bending_operator, element_unknowns, pivoted_solver, refine,
                            settle, shear_operator, strain_forces, symmetric_factor)
from .core.solve import splu

__all__ = ["COMPONENTS", "planar_shell_mesh", "ShellResult", "solve_shell", "solve_laminated_shell"]

#: names of the held components: displacement and rotation in global axes
COMPONENTS = ("ux", "uy", "uz", "rx", "ry", "rz")


def planar_shell_mesh(mesh, *, orientation=None, offset=None) -> ShellMesh:
    """A 2D galerkin.Mesh as a flat shell: (x, y) -> R (x, y, 0) + offset, R = ``orientation`` (a proper 3 x 3
    rotation matrix; default identity); offset in m."""
    refuse_text("offset", offset)
    p = np.column_stack([np.asarray(mesh.nodes, dtype=float), np.zeros(len(mesh.nodes))])
    if orientation is not None:
        r = np.asarray(orientation, dtype=float)
        if r.shape != (3, 3) or not np.allclose(r @ r.T, np.eye(3), atol=1e-12) or np.linalg.det(r) <= 0:
            raise ValueError("orientation must be a proper 3 x 3 rotation matrix")
        p = p @ r.T
    if offset is not None:
        p = p + np.asarray(offset, dtype=float).reshape(3)
    return ShellMesh(p, mesh.triangles, mesh.boundary_edges)


class ShellGeometry(PlateGeometry):
    """PlateGeometry on facet-local 2D coordinates, plus the frames and the 3D P2 points."""

    def __init__(self, mesh):
        p = mesh.nodes
        t = mesh.triangles
        x3 = p[t]                                                  # (T, 3, 3)
        a, b = x3[:, 1] - x3[:, 0], x3[:, 2] - x3[:, 0]
        nrm = np.cross(a, b)
        area2 = np.linalg.norm(nrm, axis=1)
        if np.any(area2 <= 1e-14 * np.max(np.linalg.norm(a, axis=1)) ** 2) or not np.all(np.isfinite(area2)):
            raise ValueError("shell mesh has degenerate triangles")
        n = nrm / area2[:, None]
        e1 = a / np.linalg.norm(a, axis=1)[:, None]
        e2 = np.cross(n, e1)
        self.frame = np.stack([e1, e2, n], axis=1)                 # (T, 3, 3) rows e1, e2, n
        rel = x3 - x3[:, :1]
        x = np.stack([np.einsum("tvc,tc->tv", rel, e1), np.einsum("tvc,tc->tv", rel, e2)], axis=-1)   # (T, 3, 2)
        j, l = (1, 2, 0), (2, 0, 1)
        d = x[:, l] - x[:, j]
        self.area = 0.5 * area2
        self.grad = np.stack([-d[..., 1], d[..., 0]], axis=-1) / area2[:, None, None]
        pairs = np.sort(np.stack([t[:, j], t[:, l]], axis=-1).reshape(-1, 2), axis=1)
        self.edges, inverse, counts = np.unique(pairs, axis=0, return_inverse=True, return_counts=True)
        if np.any(counts > 2):
            raise ValueError("an edge is shared by more than two triangles (branched surfaces are not taken)")
        self.tri_edges = inverse.reshape(-1, 3)
        self.d = d
        self.nodes3, self.tri, self.x = p, t, x
        nn, ne = len(p), len(self.edges)
        self.nodes = p                                             # for len(); 3D
        self.n_p2 = nn + ne
        self.p2 = np.concatenate([t, nn + self.tri_edges], axis=1)
        self.dofs = np.concatenate([t, nn + self.p2, nn + self.n_p2 + self.p2], axis=1)
        # mean normal of the facets sharing each edge; a facet that runs the edge in the same direction as the
        # edge's first facet (mixed triangle orientation) enters with its normal reversed. A pressure checks
        # the orientation itself (check_orientation).
        ends = np.stack([t[:, j], t[:, l]], axis=-1).reshape(-1, 2)
        forward = np.where(ends[:, 0] < ends[:, 1], 1.0, -1.0)
        flat = self.tri_edges.ravel()
        _, first = np.unique(flat, return_index=True)
        side = np.where(forward == forward[first][flat], -1.0, 1.0)
        side[first] = 1.0
        en = np.zeros((ne, 3))
        np.add.at(en, flat, side[:, None] * np.repeat(n, 3, axis=0))
        self.edge_normal = en / np.linalg.norm(en, axis=1)[:, None]
        self.edge_count = counts

    def p2_points(self):
        p = self.nodes3
        return np.concatenate([p, 0.5 * (p[self.edges[:, 0]] + p[self.edges[:, 1]])])


@dataclass(frozen=True)
class ShellResult(ResultSurface):
    """Displacement and rotation (N + E, 3) in global axes: vertices, then the midpoints of ``edges``;
    per triangle at the centroid in its local frame (``frame`` rows e1, e2, n): membrane_force_per_width
    [N_11, N_22, N_12] (N/m), moment_per_width [M_11, M_22, M_12] (N m/m), shear_force_per_width
    [Q_1, Q_2] (N/m), and strain [e_11, e_22, e_12] and curvature [k_11, k_22, k_12] (1/m) of the reference
    surface (tensor components, k of the plate's rotation beta); applied_force and reaction_force (N, 3) at the
    vertices (N); strain_energy (J).

    ``rounding_error_estimate`` is the last correction of the refinement as a part of the answer. It says about how much
    rounding still leaves in the displacement and rotation, and nothing about the error of the mesh.

    ``support_force`` (N) and ``support_moment`` (N m, about the origin) {tag or held vertex: (3,)} are what each support
    exerts on the shell in total, its edge midpoints included, so with the loads they balance; ``reaction_force`` leaves
    the midpoints out and does not. A component that several entries fix at a point counts at the first: held, then
    prescribed, then held_vertices.

    ``large_deflection_ratio`` estimates the deflection of large-deformation theory over this one
    (galerkin.large_deflection), None with a prescribed displacement or a temperature load."""
    UNITS = MappingProxyType({"displacement": "m", "rotation": "rad", "membrane_force_per_width": "N/m",
                              "moment_per_width": "N", "shear_force_per_width": "N/m", "applied_force": "N",
                              "reaction_force": "N", "strain_energy": "J", "strain": "1", "curvature": "1/m",
                              "support_force": "N", "support_moment": "N m", "rounding_error_estimate": "1",
                              "large_deflection_ratio": "1"})
    BASIS = "3d"
    PER_DEPTH_KIND = "forces"

    displacement: np.ndarray
    rotation: np.ndarray
    edges: np.ndarray
    frame: np.ndarray
    membrane_force_per_width: np.ndarray
    moment_per_width: np.ndarray
    shear_force_per_width: np.ndarray
    applied_force: np.ndarray
    reaction_force: np.ndarray
    strain_energy: float
    strain: np.ndarray | None = None
    curvature: np.ndarray | None = None
    support_force: Mapping | None = None
    support_moment: Mapping | None = None
    rounding_error_estimate: float | None = None
    large_deflection_ratio: float | None = None


def _positive(value, name):
    v = float(value)
    if not np.isfinite(v) or v <= 0:
        raise ValueError(f"{name} must be a finite number above zero")
    return v


def _local_operator(geo):
    """(T, 33, 36) map from the element's global unknowns to the local ones.

    Global per P2 node j (vertices 0-2, midpoints 3-5): [u (3), theta (3)] at 6 j. Local:
    [w (3 vertices), beta_x (6), beta_y (6), u_1 (6), u_2 (6), theta_n (6)].
    """
    fr = geo.frame
    e1, e2, n = fr[:, 0], fr[:, 1], fr[:, 2]
    t = np.zeros((len(fr), 33, 36))
    for j in range(6):
        u, th = 6 * j, 6 * j + 3
        if j < 3:
            t[:, j, u:u + 3] = n
        t[:, 3 + j, th:th + 3] = -e2                 # beta_x = (n x theta) . e1 = -theta . e2
        t[:, 9 + j, th:th + 3] = e1                  # beta_y = (n x theta) . e2 = theta . e1
        t[:, 15 + j, u:u + 3] = e1
        t[:, 21 + j, u:u + 3] = e2
        t[:, 27 + j, th:th + 3] = n
    return t


def _turned(kloc, tmap):
    """(T, 36, 36) of the local stiffness in the global unknowns, tmap^T kloc tmap: two factors at a time, a block of
    triangles at a time to keep the intermediate products small."""
    out = np.empty((len(kloc), tmap.shape[2], tmap.shape[2]))
    for i in range(0, len(kloc), 128):
        t = tmap[i:i + 128]
        out[i:i + 128] = np.transpose(t, (0, 2, 1)) @ (kloc[i:i + 128] @ t)
    return out


def element_stiffness(geo, e, nu, h, k):
    """(T, 36, 36) element stiffness in global unknowns, and the shear operator for results."""
    g = e / (2.0 * (1.0 + nu))
    c = np.array([[1.0, nu, 0.0], [nu, 1.0, 0.0], [0.0, 0.0, (1.0 - nu) / 2.0]])
    a_mat = e * h / (1 - nu ** 2) * c
    d_mat = e * h ** 3 / (12 * (1 - nu ** 2)) * c
    s_mat = k * g * h * np.eye(2)
    ntri = len(geo.tri)
    lam, wq = MID_RULE
    bb = bending_operator(geo.p2_gradients(lam))                        # (T, Q, 3, 12)
    area = geo.area
    kloc = np.zeros((ntri, 33, 33))
    kloc[:, 3:15, 3:15] = congruence_integral(wq, bb, d_mat) * area[:, None, None]
    kloc[:, 15:27, 15:27] = congruence_integral(wq, bb, a_mat) * area[:, None, None]
    nw = geo.whitney(lam)
    mw = congruence_integral(wq, np.swapaxes(nw, 2, 3), s_mat) * area[:, None, None]
    bs = shear_operator(geo)                                             # (T, 3, 15)
    kloc[:, :15, :15] += np.swapaxes(bs, 1, 2) @ mw @ bs
    # drilling: (theta_n - omega), omega = 1/2 (d u2/d x1 - d u1/d x2)
    l7, w7 = SEVEN_RULE
    grads = geo.p2_gradients(l7)                                         # (T, 7, 6, 2)
    nfun = np.concatenate([l7 * (2 * l7 - 1), 4 * l7[:, [1, 2, 0]] * l7[:, [2, 0, 1]]], axis=1)   # (7, 6)
    bd = np.zeros((ntri, len(w7), 18))
    bd[:, :, 12:] = nfun[None]                                           # theta_n
    bd[:, :, :6] = 0.5 * grads[..., 1]                                    # + 1/2 d u1/d x2
    bd[:, :, 6:12] = -0.5 * grads[..., 0]                                 # - 1/2 d u2/d x1
    kd = (np.swapaxes(w7[None, :, None] * bd, 1, 2) @ bd) * (g * h * area)[:, None, None]
    kloc[:, 15:, 15:] += kd
    del bb, grads, bd                                                     # done with, before the largest arrays
    tmap = _local_operator(geo)
    return _turned(kloc, tmap), tmap, bs, a_mat, d_mat, s_mat


def surface_load(geo, gauge_pressure, traction):
    """(N, 3) consistent P1 vertex forces of a pressure on the facets' n side and a surface force density."""
    n = len(geo.nodes3)
    f = np.zeros((n, 3))
    l7, w7 = SEVEN_RULE
    pts = np.einsum("qa,tac->tqc", l7, geo.nodes3[geo.tri]).reshape(-1, 3)
    ntri = len(geo.tri)
    if gauge_pressure is not None:
        if callable(gauge_pressure):
            p = np.asarray(gauge_pressure(pts), dtype=float)
            if p.shape != (len(pts),) or not np.all(np.isfinite(p)):
                raise ValueError("gauge_pressure callable must return finite values of shape (Q,)")
            p = p.reshape(ntri, len(w7))
        else:
            if not np.isfinite(float(gauge_pressure)):
                raise ValueError("gauge_pressure must be finite")
            p = np.full((ntri, len(w7)), float(gauge_pressure))
        normal_load = -p[..., None] * geo.frame[:, None, 2, :]              # (T, Q, 3)
        fe = np.einsum("q,tqc,qa->tac", w7, normal_load, l7) * geo.area[:, None, None]
        np.add.at(f, geo.tri, fe)
    if traction is not None:
        if callable(traction):
            s = np.asarray(traction(pts), dtype=float)
            if s.shape != (len(pts), 3) or not np.all(np.isfinite(s)):
                raise ValueError("traction callable must return finite values of shape (Q, 3)")
            s = s.reshape(ntri, len(w7), 3)
        else:
            s = np.broadcast_to(np.asarray(traction, dtype=float).reshape(3), (ntri, len(w7), 3))
            if not np.all(np.isfinite(s)):
                raise ValueError("traction must be finite")
        fe = np.einsum("q,tqc,qa->tac", w7, s, l7) * geo.area[:, None, None]
        np.add.at(f, geo.tri, fe)
    return f


def check_orientation(geo):
    """ValueError when two facets sharing an edge run it in the same direction (inconsistent normals)."""
    t = geo.tri
    j, l = (1, 2, 0), (2, 0, 1)
    directed = np.stack([t[:, j], t[:, l]], axis=-1).reshape(-1, 2)
    _, counts = np.unique(directed, axis=0, return_counts=True)
    if np.any(counts > 1):
        raise ValueError("the mesh's triangles are not consistently oriented; a pressure needs one normal side")


def _single_components(tag, entry, points):
    """[(component index, (n,) values)] of a prescribed entry {component: number or callable(points) -> (n,)}."""
    if not entry:
        raise ValueError(f"prescribed[{tag!r}] is empty: name at least one of {COMPONENTS}")
    out = []
    for c, value in entry.items():
        if c not in COMPONENTS:
            raise ValueError(f"prescribed[{tag!r}]: unknown component {c!r}; use {COMPONENTS}")
        if callable(value):
            v = np.asarray(value(points), dtype=float)
            if v.shape != (len(points),):
                raise ValueError(f"prescribed[{tag!r}][{c!r}] must return shape (n,) for n points, not {v.shape}")
        else:
            if isinstance(value, (bool, np.bool_)) or np.ndim(value) != 0:
                raise ValueError(f"prescribed[{tag!r}][{c!r}] must be a number or a function of the points")
            v = np.full(len(points), float(value))
        if not np.all(np.isfinite(v)):
            raise ValueError(f"prescribed[{tag!r}][{c!r}] has non-finite values")
        out.append((COMPONENTS.index(c), v))
    return out


def _largest_prescribed(prescribed, nodes_of, points):
    """The largest size of the values that ``prescribed`` gives each of the six components anywhere; entries that are not
    valid count as 0 and are refused where they are used."""
    out = np.zeros(6)
    for tag, entry in (prescribed or {}).items():
        at = points[np.array(nodes_of(tag, "prescribed"))]
        if isinstance(entry, Mapping):
            for c, v in _single_components(tag, entry, at):
                out[c] = max(out[c], np.abs(v).max())
        elif isinstance(entry, tuple) and len(entry) == 2 and all(callable(f) for f in entry):
            for first, f in zip((0, 3), entry):
                v = np.asarray(f(at), dtype=float)
                if v.shape == (len(at), 3) and np.all(np.isfinite(v)):
                    out[first:first + 3] = np.maximum(out[first:first + 3], np.abs(v).max(axis=0))
    return out


def constraint_rows(mesh, geo, held, prescribed, held_vertices):
    """Rows (dof list, coefficient list, value) of the midpoint ties, {fixed unknown: value} and
    {fixed unknown: the tag or vertex that fixed it first}."""
    nn = len(geo.nodes3)
    rows = []
    p2 = geo.p2_points()
    # midpoint normal ties: u_m . n_m - 1/2 (u_a + u_b) . n_m = 0
    for i, (a, b) in enumerate(geo.edges):
        m = nn + i
        nm = geo.edge_normal[i]
        dofs = [6 * m + c for c in range(3)] + [6 * a + c for c in range(3)] + [6 * b + c for c in range(3)]
        rows.append((dofs, list(nm) + list(-0.5 * nm) + list(-0.5 * nm), 0.0))
    edge_index = {(int(a), int(b)): i for i, (a, b) in enumerate(geo.edges)}

    def nodes_of(tag, what):
        if tag not in mesh.boundary_edges:
            raise ValueError(f"{what}: unknown boundary_edges tag {tag!r}")
        e = mesh.boundary_edges[tag]
        out = set(int(v) for v in e.ravel())
        for a, b in e:
            key = (min(int(a), int(b)), max(int(a), int(b)))
            if key not in edge_index:
                raise ValueError(f"{what}: boundary edge {key} is not an edge of the mesh")
            out.add(nn + edge_index[key])
        return sorted(out)

    for name, value in (("held", held), ("prescribed", prescribed), ("held_vertices", held_vertices)):
        if value is not None and not isinstance(value, Mapping):
            raise ValueError(f"{name} must be a mapping, such as held={{'left': 'clamped'}}, not {type(value).__name__}")
    fixed, owner, last, told = {}, {}, {}, set()       # global dof -> value, first entry, last entry; pairs warned of
    largest = _largest_prescribed(prescribed, nodes_of, p2)     # values this much smaller are rounding, as sin(pi) for 0

    def fix(entry, single, node, c, value):
        """Entry ``entry`` = (argument, key) gives component ``c`` of a point a value; ``single``: named one by one."""
        dof, value = 6 * node + c, float(value)
        before = fixed.get(dof)
        if before is not None and abs(value - before) > 1e-12 * max(abs(value), abs(before), largest[c]):
            other, other_single = last[dof]
            names = [f"{name}[{key!r}]" for name, key in (other, entry)]
            place = ", ".join(f"{v:.6g}" for v in p2[node])
            text = (f"{names[0]} and {names[1]} give {COMPONENTS[c]} different values, {before:.6g} and {value:.6g}, at "
                    f"their common point ({place})")
            if single or other_single:
                raise ValueError(text + "; give that point one value")
            if (other, entry, c) not in told:
                told.add((other, entry, c))
                warnings.warn(text + "; the second one is used there", UserWarning, stacklevel=2)
        fixed[dof] = value
        owner.setdefault(dof, entry[1])
        last[dof] = (entry, single)

    for tag, comps in (held or {}).items():
        comps = COMPONENTS if comps == "clamped" else ((comps,) if isinstance(comps, str) else tuple(comps))
        for c in comps:
            if c not in COMPONENTS:
                raise ValueError(f"held[{tag!r}]: unknown component {c!r}; use {COMPONENTS} or 'clamped'")
        for node in nodes_of(tag, "held"):
            for c in comps:
                fix(("held", tag), False, node, COMPONENTS.index(c), 0.0)
    for tag, pair in (prescribed or {}).items():
        if isinstance(pair, Mapping):
            nodes = np.array(nodes_of(tag, "prescribed"))
            for c, values in _single_components(tag, pair, p2[nodes]):
                for node, value in zip(nodes, values):
                    fix(("prescribed", tag), True, int(node), c, value)
            continue
        if not (isinstance(pair, tuple) and len(pair) == 2 and all(callable(f) for f in pair)):
            raise ValueError(f"prescribed[{tag!r}] must be (displacement, rotation) callables, or a mapping such as "
                             "{'ux': 1e-3} that leaves the other components free")
        nodes = np.array(nodes_of(tag, "prescribed"))
        uv = np.asarray(pair[0](p2[nodes]), dtype=float)
        tv = np.asarray(pair[1](p2[nodes]), dtype=float)
        if uv.shape != (len(nodes), 3) or tv.shape != (len(nodes), 3):
            raise ValueError(f"prescribed[{tag!r}]: both callables must return shape (n, 3) for n points")
        if not (np.all(np.isfinite(uv)) and np.all(np.isfinite(tv))):
            raise ValueError(f"prescribed[{tag!r}] returned non-finite values")
        for node, u, th in zip(nodes, uv, tv):
            for c in range(3):
                fix(("prescribed", tag), False, int(node), c, u[c])
                fix(("prescribed", tag), False, int(node), 3 + c, th[c])
    for v, comps in (held_vertices or {}).items():
        if not (isinstance(v, (int, np.integer)) and not isinstance(v, bool) and 0 <= v < nn):
            raise ValueError(f"held_vertices: {v!r} is not a vertex index of the mesh")
        comps = COMPONENTS if comps == "clamped" else ((comps,) if isinstance(comps, str) else tuple(comps))
        for c in comps:
            if c not in COMPONENTS:
                raise ValueError(f"held_vertices[{v}]: unknown component {c!r}")
            fix(("held_vertices", int(v)), False, int(v), COMPONENTS.index(c), 0.0)
    return rows, fixed, owner


def _rigid_modes(p2):
    """(6 n, 6) unknowns of the points ``p2`` in the three translations and the three rotations about the origin."""
    npts = len(p2)
    r = np.zeros((6 * npts, 6))
    for c in range(3):
        r[c::6, c] = 1.0                                         # translations
    for k in range(3):
        w = np.zeros(3)
        w[k] = 1.0
        r[0::6, 3 + k], r[1::6, 3 + k], r[2::6, 3 + k] = np.cross(w, p2).T
        r[3 + k::6, 3 + k] = 1.0
    return r


def _free_motions(cmat, points):
    """In words, the rigid motions of a part that its fixed components ``cmat`` (rows, 6) leave free."""
    middle = points.mean(axis=0)
    size = max(float(np.linalg.norm(points - middle, axis=1).max()), 1e-300)
    # unknowns: the motion of the middle and the rotation times the part's size, so that all have one unit
    shift = np.eye(6)
    for k in range(3):
        shift[:3, 3 + k] = np.cross(middle, np.eye(3)[k]) / size
    shift[3:, 3:] /= size
    scaled = cmat @ shift if len(cmat) else np.zeros((1, 6))
    norms = np.linalg.norm(scaled, axis=1)
    scaled = scaled / np.where(norms > 0, norms, 1.0)[:, None]
    values, basis = np.linalg.svd(scaled, full_matrices=True)[1:]
    free = basis[int((values > 1e-9).sum()):]                         # (k, 6) rows
    _, turning, mix = np.linalg.svd(free[:, 3:])
    rank = int((turning > 1e-9).sum())
    rotated = np.linalg.svd(free[:, 3:].T, full_matrices=True)[2] @ free
    turns, moves = rotated[:rank], rotated[rank:, :3]

    def direction(v):
        v = v / np.linalg.norm(v)
        axis = int(np.argmax(np.abs(v)))
        if abs(v[axis]) > 1.0 - 1e-9:
            return "xyz"[axis]
        v = v * np.sign(v[axis])
        return "(" + ", ".join(f"{c:.3g}" for c in v) + ")"

    def aligned(rows):
        """The same space by vectors along the axes where it contains them."""
        space = np.linalg.svd(rows, full_matrices=False)[2]
        inside = [e for e in np.eye(3) if np.linalg.norm(space @ e) > 1.0 - 1e-9]
        rest = space - (space @ np.array(inside).T @ np.array(inside) if inside else 0.0)
        left = np.linalg.svd(rest)[2][:len(space) - len(inside)]
        return np.array([*inside, *left])

    said = []
    if len(moves):
        moves = aligned(moves)
        said += [f"it can move along {direction(v)}" for v in moves]
    if rank:
        axes = aligned(turns[:, 3:])
        weights = axes @ np.linalg.pinv(turns[:, 3:])
        for w, v in zip(axes, weights @ turns[:, :3]):
            if len(moves):
                v = v - moves.T @ (moves @ v)
            at = middle + size * np.cross(w, v)
            at[np.abs(at) < 1e-9 * (size + np.abs(middle).max())] = 0.0
            text = f"it can turn about the axis along {direction(w)} through ({', '.join(f'{c + 0.0:.3g}' for c in at)})"
            said.append(text + (" while it moves along it" if abs(w @ v) > 1e-9 else ""))
    return "; ".join(said)


def check_rigid(geo, fixed):
    """ValueError when the held components leave a rigid motion of some connected part free."""
    nn = len(geo.nodes3)
    adj = sp.coo_matrix((np.ones(geo.tri.size), (np.repeat(np.arange(len(geo.tri)), 3), geo.tri.ravel())),
                        shape=(len(geo.tri), nn)).tocsr()
    count, label = connected_components(adj.T @ adj, directed=False)
    p2_label = np.concatenate([label, label[geo.edges[:, 0]]])
    points = geo.p2_points()
    held = np.fromiter(fixed.keys(), dtype=int, count=len(fixed))
    for comp in range(count):
        # about the part's own middle and in units of its size: turning is then as large as shifting at any length and place
        part = points[p2_label == comp]
        low, high = part.min(axis=0), part.max(axis=0)
        modes = _rigid_modes((points - (low + high) / 2) / np.max(high - low))
        mine = held[p2_label[held // 6] == comp]
        cmat = modes[mine]
        if cmat.size == 0 or np.linalg.matrix_rank(cmat, tol=1e-9 * max(np.max(np.abs(cmat)), 1e-300)) < 6:
            first = int(np.flatnonzero(label == comp)[0])
            motions = _free_motions(_rigid_modes(points)[mine], geo.nodes3[label == comp])
            raise ValueError(f"supports leave a rigid motion of the shell free (the part containing node {first}"
                             + (f": {motions}" if motions else "") + "): "
                             "hold displacement and rotation components on enough edges or vertices")


def _through_inclined_edge(pull, normal, held):
    """(9,) what a midpoint hands on (its own three components, then those of its two vertices) where a support holds a part
    of the edge's normal. ``pull``: the force that holds the facets there.

    The hold and the tie then lock a shift within the edge's plane by two forces far larger than ``pull`` that nearly cancel.
    At a corner half of the tie's force would count for the neighbouring side. So the support takes of ``pull`` only the held
    components of its part along the locked shift, and the vertices take the rest in halves: all of it stays with the support
    where the shift lies along the held components, and nothing where it lies across them."""
    first = np.cross(normal, np.eye(3)[np.argmin(np.abs(normal))])
    first /= np.linalg.norm(first)
    plane = np.stack([first, np.cross(normal, first)], axis=1)
    _, size, right = np.linalg.svd(plane[held], full_matrices=True)
    locked = (plane @ right.T)[:, :int((size > 1e-9).sum())]
    rest = pull - np.where(held, locked @ (locked.T @ pull), 0.0)
    return np.concatenate([-rest, 0.5 * rest, 0.5 * rest])


def _support_reactions(geo, owner, support):
    """({tag or vertex: total force (3,)}, {the same: total moment about the origin (3,)}) that the supports exert on the
    shell, from the ``support`` forces (6 (N + E),) of all points; each fixed component counts at its first owner."""
    points, names = geo.p2_points(), list(dict.fromkeys(owner.values()))
    force, moment = {}, {}
    dofs = np.fromiter(owner.keys(), dtype=int, count=len(owner))
    whose = np.array([names.index(v) for v in owner.values()], dtype=int)
    for i, name in enumerate(names):
        part = np.zeros_like(support)
        mine = dofs[whose == i]
        part[mine] = support[mine]
        part = part.reshape(-1, 6)
        force[name] = part[:, :3].sum(axis=0)
        moment[name] = part[:, 3:].sum(axis=0) + np.cross(points, part[:, :3]).sum(axis=0)
    return force, moment


_QUANTITIES = ("youngs_modulus", "poisson_ratio", "thickness", "shear_correction_factor", "gauge_pressure",
               "traction", "force", "prescribed")


def stiffness_matrix(mesh, *, youngs_modulus, poisson_ratio, thickness, shear_correction_factor=5.0 / 6.0):
    """The unconstrained stiffness (6 unknowns per P2 node: u, theta) and the geometry; not in ``__all__``."""
    geo = ShellGeometry(mesh)
    ke, *_ = element_stiffness(geo, _positive(youngs_modulus, "youngs_modulus"), float(poisson_ratio),
                                _positive(thickness, "thickness"), _positive(shear_correction_factor,
                                                                              "shear_correction_factor"))
    gd = (6 * geo.p2[:, :, None] + np.arange(6)).reshape(len(geo.tri), 36)
    rows = np.repeat(gd, 36, axis=1).ravel()
    cols = np.tile(gd, (1, 36)).ravel()
    return sp.csr_matrix((ke.ravel(), (rows, cols)), shape=(6 * geo.n_p2, 6 * geo.n_p2)), geo


def _tied_solver(stiffness, ties):
    """``solve(rhs)`` for [[K, T^T], [T, 0]] from the factors of a positive definite matrix, or None when there are none
    to trust (the caller then factorizes the whole matrix, with pivoting).

    Each tie gives one unknown that no other tie holds, a component of its midpoint's displacement, in terms of the
    others: x = B y satisfies T x = 0, and B^T K B is factorized in a symmetric order, which fills in far less than the
    whole matrix does. Its diagonal is scaled to one, so that displacements and rotations are alike at any length."""
    size = stiffness.shape[0]
    nties = ties.shape[0]
    coo = ties.tocoo()
    own = np.bincount(coo.col, minlength=size)[coo.col] == 1
    row, col, val = coo.row[own], coo.col[own], coo.data[own]
    order = np.lexsort((-np.abs(val), row))                      # the largest coefficient first in each tie
    row, first = np.unique(row[order], return_index=True)
    if len(row) != nties:
        return None
    eliminated, pivot = col[order][first], val[order][first]
    kept = np.ones(size, dtype=bool)
    kept[eliminated] = False
    kept = np.flatnonzero(kept)
    lift = sp.diags(-1.0 / pivot) @ ties[:, kept]
    basis = sp.vstack([sp.identity(len(kept), format="csr"), lift], format="csr")
    basis = basis[np.argsort(np.concatenate([kept, eliminated]))]
    reduced = (basis.T @ stiffness @ basis).tocsr()
    diagonal = reduced.diagonal()
    if not np.all(diagonal > 0.0):
        return None
    scale = sp.diags(1.0 / np.sqrt(diagonal))
    basis, reduced = (basis @ scale).tocsr(), (scale @ reduced @ scale).tocsr()
    factored = symmetric_factor(0.5 * (reduced + reduced.T), SOUND)
    if factored is None or factored[1]:
        return None
    lu, across = factored[0], basis.T.tocsr()

    def solve(rhs):
        force, gap = rhs[:size], rhs[size:]
        x = np.zeros(size)
        x[eliminated] = gap / pivot
        x = x + basis @ lu.solve(across @ (force - stiffness @ x))
        return np.concatenate([x, (force - stiffness @ x)[eliminated] / pivot])

    return solve


#: the displacement components among the 36 global unknowns of an element
_TRANSLATIONS = tuple(slice(c, 36, 6) for c in range(3))


def _whole_solver(matrix, size):
    """``solve(rhs)`` for [[K, T^T], [T, 0]] from the factors of the whole matrix with pivoting; ``size`` unknowns, then the
    multipliers. Its rows and columns are scaled first (``pivoted_solver``)."""
    diagonal = matrix.diagonal()[:size]
    unknowns = 1.0 / np.sqrt(np.where(diagonal > 0.0, diagonal, 1.0))
    ties = abs(matrix[size:, :size] @ sp.diags(unknowns)).max(axis=1).toarray().ravel()
    return pivoted_solver(matrix, np.concatenate([unknowns, 1.0 / np.where(ties > 0.0, ties, 1.0)]))


def solve_loaded(mesh, geo, ke, tmap, element, extra_load, gauge_pressure, traction, force, held, prescribed, held_vertices,
                 second_load=None, stretching=None):
    """Assemble ke (T, 36, 36), the loads and the constraints, and solve: x (6 (N + E),), the elements' own unknowns
    (T, 33), the strain energy, the vertex forces (N, 3), the reactions (N, 3), the estimate of the rounding error (``settle``) and what
    each support exerts (``_support_reactions``). ``element`` gives the forces of the local unknowns (``strain_forces``), which
    ``tmap`` takes from the global ones. With ``second_load`` the last value is instead (the internal forces of x,
    x of that load alone with prescribed values at zero, its elements' own unknowns, its internal forces), from the same
    factorization. ``stretching(x, stiffness, relax)`` is called with the solution and with ``relax(load)``, the unrefined x
    of another load from the same factorization."""
    if gauge_pressure is not None:
        check_orientation(geo)
    nn, ntri, npts = len(geo.nodes3), len(geo.tri), geo.n_p2
    ndof = 6 * npts
    gd = (6 * geo.p2[:, :, None] + np.arange(6)).reshape(ntri, 36)
    stiffness = sp.csr_matrix((ke.ravel(), (np.repeat(gd, 36, axis=1).ravel(), np.tile(gd, (1, 36)).ravel())),
                              shape=(ndof, ndof))
    fv = surface_load(geo, gauge_pressure, traction)
    for v, value in (force or {}).items():
        if not (isinstance(v, (int, np.integer)) and not isinstance(v, bool) and 0 <= v < nn):
            raise ValueError(f"force: {v!r} is not a vertex index of the mesh")
        vec = np.asarray(value, dtype=float).reshape(3)
        if not np.all(np.isfinite(vec)):
            raise ValueError("force values must be finite")
        fv[int(v)] += vec
    load = np.zeros(ndof)
    for c in range(3):
        load[6 * np.arange(nn) + c] = fv[:, c]
    if extra_load is not None:
        load = load + extra_load

    ties, fixed, owner = constraint_rows(mesh, geo, held, prescribed, held_vertices)
    check_rigid(geo, fixed)
    held_dofs = np.fromiter(fixed.keys(), dtype=int, count=len(fixed))
    held_vals = np.fromiter(fixed.values(), dtype=float, count=len(fixed))
    is_held = np.zeros(ndof, dtype=bool)
    is_held[held_dofs] = True
    free = np.flatnonzero(~is_held)
    position = -np.ones(ndof, dtype=int)
    position[free] = np.arange(len(free))
    xh = np.zeros(ndof)
    xh[held_dofs] = held_vals
    # midpoint ties on the free unknowns; a tie whose free part vanishes is implied by the holds
    t_rows, t_cols, t_vals, t_rhs, tied = [], [], [], [], []
    for edge, (dofs, coef, _) in enumerate(ties):
        dofs, coef = np.asarray(dofs), np.asarray(coef)
        on_free = ~is_held[dofs]
        if not np.any(np.abs(coef[on_free]) > 1e-12):
            continue
        i = len(t_rhs)
        tied.append(edge)
        t_rows += [i] * int(on_free.sum())
        t_cols += list(position[dofs[on_free]])
        t_vals += list(coef[on_free])
        t_rhs.append(-float(coef[~on_free] @ xh[dofs[~on_free]]))
    kff = stiffness[free][:, free]
    rhs_f = load[free] - stiffness[free][:, held_dofs] @ held_vals
    t_rhs, tied = np.asarray(t_rhs, dtype=float), np.asarray(tied, dtype=int)
    tmat = sp.csr_matrix((t_vals, (t_rows, t_cols)), shape=(len(t_rhs), len(free)))
    size, ties_of = len(free), tmat.T.tocsr()

    def unknowns(y, low, xh):
        """All displacements and rotations of the free ones, and what does not fit into their digits."""
        v, fine = xh.copy(), np.zeros(ndof)
        v[free], fine[free] = y[:size], low[:size]
        return v, fine

    def local(v, fine):
        """(T, 33) unknowns of the elements in their own axes."""
        return np.einsum("tai,ti->ta", tmap, element_unknowns(gd, v, fine, _TRANSLATIONS))

    def forces(own):
        out = np.zeros(ndof)
        np.add.at(out, gd, np.einsum("tai,ta->ti", tmap, element(own)))
        return out

    def gaps(v, fine):
        """How far each tied midpoint is from the mean of its edge's ends along the normal."""
        u, f = v.reshape(npts, 6)[:, :3], fine.reshape(npts, 6)[:, :3]
        m, a, b = nn + tied, geo.edges[tied, 0], geo.edges[tied, 1]
        return np.einsum("ec,ec->e", geo.edge_normal[tied],
                         ((u[m] - u[a]) - 0.5 * (u[b] - u[a])) + ((f[m] - f[a]) - 0.5 * (f[b] - f[a])))

    # the multipliers are forces: they follow from the unknowns and are not judged
    weight = np.zeros(size + len(t_rhs))
    weight[:size] = np.where(free % 6 < 3, 1.0, np.ptp(geo.nodes3, axis=0).max())
    solve = _tied_solver(kff, tmat)
    if solve is None:
        solve = _whole_solver(sp.bmat([[kff, tmat.T], [tmat, None]], format="csc"), size)

    def settled(rhs, load, xh):
        """(x, the elements' own unknowns, their forces, the ties' multipliers, the estimate) of one load."""
        def residual(y, low):
            v, fine = unknowns(y, low, xh)
            pull = ties_of @ y[size:] + ties_of @ low[size:]
            return np.concatenate([(load - forces(local(v, fine)))[free] - pull, -gaps(v, fine)])

        sol, low, estimate = settle(solve, rhs, residual, weight, "shell")
        x, fine = unknowns(sol, low, xh)
        if not np.all(np.isfinite(x)):
            raise ValueError("the shell solve produced non-finite values")
        own = local(x, fine)
        return x, own, forces(own), sol[size:] + low[size:], estimate

    x, own, internal, multipliers, estimate = settled(np.concatenate([rhs_f, t_rhs]), load, xh)
    if stretching is not None:
        def relax(another):
            out = np.zeros(ndof)
            out[free] = solve(np.concatenate([another[free], np.zeros(len(t_rhs))]))[:size]
            return out
        stretching(x, stiffness, relax)
    reaction = np.zeros((nn, 3))
    for c in range(3):
        dofs = 6 * np.arange(nn) + c
        held_here = dofs[is_held[dofs]]
        reaction[is_held[dofs], c] = internal[held_here] - load[held_here]
    energy = 0.5 * float(x @ internal)
    if second_load is not None:
        rhs = np.concatenate([second_load[free], np.zeros(len(t_rhs))])
        return x, own, energy, fv, reaction, estimate, (internal, *settled(rhs, second_load, np.zeros(ndof))[:3])
    # a support also takes what the kept midpoint ties pass on to its points
    passed = np.zeros(ndof)
    unbalanced = internal - load
    for multiplier, edge in zip(multipliers, tied):
        dofs, coef = np.asarray(ties[edge][0]), np.asarray(ties[edge][1])
        if np.any(is_held[dofs[:3]] & (np.abs(coef[:3]) > 1e-12)):
            passed[dofs] += _through_inclined_edge(unbalanced[dofs[:3]], coef[:3], is_held[dofs[:3]])
        else:
            passed[dofs] += multiplier * coef
    return x, own, energy, fv, reaction, estimate, _support_reactions(geo, owner, unbalanced + passed)


class _Stretching:
    """The estimate of ``galerkin.large_deflection`` for a shell: ``solve_loaded`` calls it, and ``ratio`` holds it. The strain
    1/2 grad u^T grad u is taken at each facet's mean slope; a, b are its section matrices (3, 3) or (T, 3, 3)."""

    def __init__(self, geo, tmap, a, b):
        self.geo, self.tmap = geo, tmap
        self.a, self.b = (np.broadcast_to(m, (len(geo.tri), 3, 3)) for m in (a, b))

    def load(self, x, stiffness):
        """The global load that relaxes that strain, or None while the ratio cannot be further than about 5 % from 1."""
        geo = self.geo
        gd = (6 * geo.p2[:, :, None] + np.arange(6)).reshape(len(geo.tri), 36)
        local = np.einsum("tai,ti->ta", self.tmap, x[gd])
        grads = geo.p2_gradients(np.full((1, 3), 1.0 / 3.0))
        slope = np.stack([np.einsum("tk,tka->ta", local[:, :3], geo.grad),
                          np.einsum("tk,tka->ta", local[:, 15:21], grads[:, 0]),
                          np.einsum("tk,tka->ta", local[:, 21:27], grads[:, 0])], axis=1)          # (T, w u1 u2, d/dx1 d/dx2)
        square = np.einsum("tca,tcb->tab", slope, slope)
        extra = np.column_stack([square[:, 0, 0] / 2, square[:, 1, 1] / 2, square[:, 0, 1]])
        operator = bending_operator(grads)[:, 0]
        stretch = np.einsum("tai,ti->ta", operator, local[:, 15:27])
        bend = np.einsum("tai,ti->ta", operator, local[:, 3:15])
        force = np.einsum("tab,tb->ta", self.a, stretch) - np.einsum("tab,tb->ta", self.b, bend)
        dropped = np.einsum("tab,tb->ta", self.a, extra)
        self.whole = float(x @ (stiffness @ x))
        if not self.whole > 0:
            self.ratio = 1.0
            return None
        self.cubic = float(np.einsum("t,ta,ta->", geo.area, force, extra)) / self.whole
        self.quartic = float(np.einsum("t,ta,ta->", geo.area, dropped, extra)) / self.whole + self.cubic**2
        if 3 * abs(self.cubic) + 2 * self.quartic < NEGLIGIBLE:
            self.ratio = 1.0
            return None
        element = np.zeros((len(geo.tri), 33))
        element[:, 15:27] = -np.einsum("t,ta,tai->ti", geo.area, dropped, operator)
        element[:, 3:15] = np.einsum("t,ta,tai->ti", geo.area, np.einsum("tab,tb->ta", self.b, extra), operator)
        return np.bincount(gd.ravel(), np.einsum("ta,tai->ti", element, self.tmap).ravel(), len(x))

    def __call__(self, x, stiffness, relax):
        load = self.load(x, stiffness)
        if load is not None:
            self.ratio = amplitude(self.cubic, max(self.quartic - float(load @ relax(load)) / self.whole, 0.0))


def solve_shell(mesh, *, youngs_modulus, poisson_ratio, thickness, shear_correction_factor=5.0 / 6.0,
                gauge_pressure=None, traction=None, force=None, held=None, prescribed=None,
                held_vertices=None) -> ShellResult:
    """Solve the static shell on a ShellMesh; see the module docstring and docs/packages/galerkin/shell.md.

    youngs_modulus (Pa), poisson_ratio, thickness (m) scalars; gauge_pressure (Pa) acts on the facets' n side
    (traction -p n); traction (Pa = N/m^2 surface force density, global (3,) or callable(points (Q, 3)) -> (Q, 3));
    force = {vertex: (Fx, Fy, Fz)} N; held = {tag: component names or "clamped"}; prescribed = {tag:
    (displacement(points) -> (n, 3), rotation(points) -> (n, 3))}, which fixes all six components, or {tag: {component:
    number or callable(points) -> (n,)}} (m, rad), which leaves the others free; held_vertices = {vertex: components}.
    """
    for name, value in zip(_QUANTITIES, (youngs_modulus, poisson_ratio, thickness, shear_correction_factor,
                                         gauge_pressure, traction, force, prescribed)):
        refuse_text(name, value)
        inner = list(value.values()) if isinstance(value, Mapping) else [value]
        if any(contains_live(v) for v in inner):
            raise TypeError(f"{name}: solve_shell takes NumPy or Python numbers (no JAX or PyTorch values)")
    if not isinstance(mesh, ShellMesh):
        raise ValueError("solve_shell needs a galerkin.mesh.ShellMesh (see parametric_shell_mesh and planar_shell_mesh)")
    e = _positive(youngs_modulus, "youngs_modulus")
    nu = float(poisson_ratio)
    if not -1.0 < nu < 0.5:
        raise ValueError("poisson_ratio must lie in (-1, 0.5)")
    h = _positive(thickness, "thickness")
    k = _positive(shear_correction_factor, "shear_correction_factor")
    geo = ShellGeometry(mesh)
    ke, tmap, bs, a_mat, d_mat, s_mat = element_stiffness(geo, e, nu, h, k)
    stretching = None if prescribed else _Stretching(geo, tmap, a_mat, np.zeros((3, 3)))
    element = strain_forces(geo, d_mat[None], s_mat[None], membrane=a_mat[None],
                            drilling=np.full(len(geo.tri), a_mat[2, 2]))
    x, loc, energy, fv, reaction, estimate, supports = solve_loaded(
        mesh, geo, ke, tmap, element, None, gauge_pressure, traction, force, held, prescribed, held_vertices,
        stretching=stretching)
    npts = geo.n_p2
    u = x.reshape(npts, 6)
    centroid = np.full((1, 3), 1.0 / 3.0)
    bc = bending_operator(geo.p2_gradients(centroid))[:, 0]          # (T, 3, 12)
    kv = np.einsum("tai,ti->ta", bc, loc[:, 3:15])
    ev = np.einsum("tai,ti->ta", bc, loc[:, 15:27])
    m_edge = np.einsum("tai,ti->ta", bs, loc[:, :15])
    gamma = -np.einsum("ta,tac->tc", m_edge, geo.whitney(centroid)[:, 0])
    return ShellResult(u[:, :3].copy(), u[:, 3:].copy(), geo.edges.copy(), geo.frame.copy(), ev @ a_mat.T,
                       -kv @ d_mat.T, gamma @ s_mat.T, fv, reaction, energy, ev * [1.0, 1.0, 0.5], kv * [1.0, 1.0, 0.5],
                       *supports, estimate, None if stretching is None else stretching.ratio)


def material_rotation(geo, material_axis):
    """Per facet (T,) cosine and sine of the angle from e1 to the material axis projected on the facet."""
    return _laminate_common.material_rotation(geo.frame, material_axis)


def facet_section(c, s, section):
    """A, B, D, A_s (T, ...) and the thermal resultants per unit temperature (T, 3) in each facet's frame.

    Material-axis strains are eps_m = T eps_f ([xx, yy, engineering xy]) and gamma_m = R gamma_f, so a stiffness
    becomes T^T K T and a resultant T^T v."""
    a, b, d, sm, _, thermal = section
    tm = np.zeros((len(c), 3, 3))
    tm[:, 0] = np.stack([c * c, s * s, c * s], 1)
    tm[:, 1] = np.stack([s * s, c * c, -c * s], 1)
    tm[:, 2] = np.stack([-2 * c * s, 2 * c * s, c * c - s * s], 1)
    r = np.zeros((len(c), 2, 2))
    r[:, 0] = np.stack([c, s], 1)
    r[:, 1] = np.stack([-s, c], 1)
    rot = lambda k: np.einsum("tia,ij,tjb->tab", tm, k, tm)     # noqa: E731
    vec = lambda v: np.einsum("tia,i->ta", tm, v)               # noqa: E731
    return (rot(a), rot(b), rot(d), np.einsum("tia,ij,tjb->tab", r, sm, r), tuple(vec(v) for v in thermal))


def laminate_local_stiffness(geo, a_t, b_t, d_t, s_t, drilling=None):
    """(T, 33, 33) stiffness of a laminated facet in the local unknowns of ``_local_operator`` (per-facet A, B, D, A_s),
    and the shear operator. Energy 1/2 e.A e - e.B k + 1/2 k.D k + shear + drilling with modulus ``drilling`` (T,), by
    default A_66 (G h)."""
    drilling = a_t[:, 2, 2] if drilling is None else drilling
    ntri = len(geo.tri)
    lam, wq = MID_RULE
    bb = bending_operator(geo.p2_gradients(lam))                        # (T, Q, 3, 12)
    area = geo.area[:, None, None]
    kloc = np.zeros((ntri, 33, 33))
    kloc[:, 3:15, 3:15] = congruence_integral(wq, bb, d_t) * area
    kloc[:, 15:27, 15:27] = congruence_integral(wq, bb, a_t) * area
    cross = -congruence_integral(wq, bb, b_t) * area   # membrane rows, bending columns
    kloc[:, 15:27, 3:15] = cross
    kloc[:, 3:15, 15:27] = np.transpose(cross, (0, 2, 1))
    nw = geo.whitney(lam)
    mw = congruence_integral(wq, np.swapaxes(nw, 2, 3), s_t) * area
    bs = shear_operator(geo)
    kloc[:, :15, :15] += np.swapaxes(bs, 1, 2) @ mw @ bs
    l7, w7 = SEVEN_RULE
    grads = geo.p2_gradients(l7)
    nfun = np.concatenate([l7 * (2 * l7 - 1), 4 * l7[:, [1, 2, 0]] * l7[:, [2, 0, 1]]], axis=1)
    bd = np.zeros((ntri, len(w7), 18))
    bd[:, :, 12:] = nfun[None]
    bd[:, :, :6] = 0.5 * grads[..., 1]
    bd[:, :, 6:12] = -0.5 * grads[..., 0]
    kloc[:, 15:, 15:] += (np.swapaxes(w7[None, :, None] * bd, 1, 2) @ bd) * (drilling * geo.area)[:, None, None]
    return kloc, bs


def laminate_element_stiffness(geo, a_t, b_t, d_t, s_t, drilling=None):
    """(T, 36, 36) element stiffness of ``laminate_local_stiffness`` in global unknowns, the local map and the shear
    operator."""
    kloc, bs = laminate_local_stiffness(geo, a_t, b_t, d_t, s_t, drilling)
    tmap = _local_operator(geo)
    return _turned(kloc, tmap), tmap, bs


def temperature_at(geo, value, name, l7):
    """(T, Q) values of a temperature field: a scalar, or callable(points (T Q, 3)) -> (T Q,)."""
    ntri = len(geo.tri)
    if callable(value):
        pts = np.einsum("qa,tac->tqc", l7, geo.nodes3[geo.tri]).reshape(-1, 3)
        v = np.asarray(value(pts), dtype=float)
        if v.shape != (len(pts),) or not np.all(np.isfinite(v)):
            raise ValueError(f"{name} callable must return finite values of shape (Q,) for (Q, 3) points")
        return v.reshape(ntri, len(l7))
    v = float(value)
    if not np.isfinite(v):
        raise ValueError(f"{name} must be finite")
    return np.full((ntri, len(l7)), v)


def thermal_load(geo, tmap, gd, ndof, thermal_t, temperature_change, temperature_gradient):
    """Global load of the thermal resultants (work e.N_T - k.M_T) and their centroid values (T, 3) each; without ``tmap``
    the loads (T, 33) on the facets' local unknowns alone."""
    n0, m0, ng, mg = thermal_t
    callables = callable(temperature_change) or callable(temperature_gradient)
    if callables:
        l7, w7 = SEVEN_RULE
    else:
        l7, w7 = np.full((1, 3), 1.0 / 3.0), np.ones(1)
    zero = 0.0
    dt = temperature_at(geo, zero if temperature_change is None else temperature_change, "temperature_change", l7)
    dg = temperature_at(geo, zero if temperature_gradient is None else temperature_gradient,
                         "temperature_gradient", l7)
    nt = dt[..., None] * n0[:, None, :] + dg[..., None] * ng[:, None, :]      # (T, Q, 3)
    mt = dt[..., None] * m0[:, None, :] + dg[..., None] * mg[:, None, :]
    bb = bending_operator(geo.p2_gradients(l7))                                # (T, Q, 3, 12)
    floc = np.zeros((len(geo.tri), 33))
    floc[:, 15:27] = np.einsum("q,tqai,tqa->ti", w7, bb, nt) * geo.area[:, None]
    floc[:, 3:15] = -np.einsum("q,tqai,tqa->ti", w7, bb, mt) * geo.area[:, None]
    if tmap is None:
        return floc
    load = np.zeros(ndof)
    np.add.at(load, gd, np.einsum("tai,ta->ti", tmap, floc))
    centroid = np.full((1, 3), 1.0 / 3.0)
    tc = temperature_at(geo, zero if temperature_change is None else temperature_change, "temperature_change",
                         centroid)[:, 0]
    gc = temperature_at(geo, zero if temperature_gradient is None else temperature_gradient,
                         "temperature_gradient", centroid)[:, 0]
    return load, tc[:, None] * n0 + gc[:, None] * ng, tc[:, None] * m0 + gc[:, None] * mg


_LAMINATE_QUANTITIES = ("shear_correction_factor", "gauge_pressure", "traction", "force", "prescribed",
                        "temperature_change", "temperature_gradient")


def laminate_stiffness_matrix(mesh, *, layers, material_axis, shear_correction_factor=None):
    """The unconstrained laminated stiffness and the geometry; not in ``__all__`` (checks)."""
    geo = ShellGeometry(mesh)
    c, s = material_rotation(geo, material_axis)
    a_t, b_t, d_t, s_t, _ = facet_section(c, s, layer_section(layers, shear_correction_factor))
    ke, _, _ = laminate_element_stiffness(geo, a_t, b_t, d_t, s_t)
    gd = (6 * geo.p2[:, :, None] + np.arange(6)).reshape(len(geo.tri), 36)
    return sp.csr_matrix((ke.ravel(), (np.repeat(gd, 36, axis=1).ravel(), np.tile(gd, (1, 36)).ravel())),
                         shape=(6 * geo.n_p2, 6 * geo.n_p2)), geo


def layer_section(layers, shear_correction_factor, intact=None):
    """The section of a stack. ``intact``: the stack before its plies failed, whose equilibrium gives the shear stiffness when there is
    no factor (``_laminate_common.damaged_shear``)."""
    if isinstance(layers, (str, bytes)) or not isinstance(layers, Sequence) or len(layers) == 0:
        raise ValueError("layers must be a non-empty sequence of IsotropicPly or OrthotropicPly")
    for ply in layers:
        if not isinstance(ply, (IsotropicPly, OrthotropicPly)):
            raise ValueError("layers must hold galerkin.laminated_plate.IsotropicPly or OrthotropicPly")
    k = shear_correction_factor
    if k is not None:
        return _laminate_common.section(layers, _positive(k, "shear_correction_factor"))
    if intact is None or tuple(layers) == tuple(intact):
        return _laminate_common.section(layers, None)
    if _laminate_common.uniform(intact):
        return _laminate_common.section(layers, 5.0 / 6.0)
    a, b, d, _, *rest = _laminate_common.section(layers, 1.0)
    left = np.array([_laminate_common.ply_matrices(ply)[1] for ply in layers])
    return a, b, d, _laminate_common.damaged_shear(intact)(left), *rest


def check_laminated(mesh, material_axis, values, caller):
    for name, value in zip(_LAMINATE_QUANTITIES, values):
        refuse_text(name, value)
        inner = list(value.values()) if isinstance(value, Mapping) else [value]
        if any(contains_live(v) for v in inner):
            raise TypeError(f"{name}: {caller} takes NumPy or Python numbers (no JAX or PyTorch values)")
    if contains_live(material_axis):
        raise TypeError(f"material_axis: {caller} takes NumPy or Python numbers (no JAX or PyTorch values)")
    if not isinstance(mesh, ShellMesh):
        raise ValueError(f"{caller} needs a galerkin.mesh.ShellMesh")


class FacetLaminates:
    """A shell whose facets carry different ply stacks, for galerkin.laminate_failure's discount path; not in
    ``__all__``. ``solve(stacks, state)`` takes the stacks in use and the stack number of every facet and returns
    the response to the loads and prescribed values and, apart from it, to the temperatures. ``slot`` names a
    sequence of solves: within it only the elements whose section changed are formed again. ``intact``: the layers before any failed."""

    def __init__(self, mesh, *, material_axis, shear_correction_factor, gauge_pressure, traction, force,
                 temperature_change, temperature_gradient, held, prescribed, held_vertices, caller, intact=None):
        check_laminated(mesh, material_axis, (shear_correction_factor, gauge_pressure, traction, force, prescribed,
                                               temperature_change, temperature_gradient), caller)
        self.mesh, self.geo = mesh, ShellGeometry(mesh)
        self.axis = material_rotation(self.geo, material_axis)
        self.k, self.intact = shear_correction_factor, intact
        self.loads = (gauge_pressure, traction, force, held, prescribed, held_vertices)
        self.temperatures = (temperature_change, temperature_gradient)
        self.heated = temperature_change is not None or temperature_gradient is not None
        centroid = np.full((1, 3), 1.0 / 3.0)
        self.centroid = tuple(temperature_at(self.geo, 0.0 if v is None else v, name, centroid)[:, 0] for name, v in
                              zip(("temperature_change", "temperature_gradient"), self.temperatures))
        operator = bending_operator(self.geo.p2_gradients(centroid))[:, 0]
        c, s = self.axis
        self.to_material = np.stack([np.stack([c * c, s * s, c * s], 1), np.stack([s * s, c * c, -c * s], 1),
                                     np.stack([-2 * c * s, 2 * c * s, c * c - s * s], 1)], axis=1)
        self.operator = self.to_material @ operator
        self.map = _local_operator(self.geo)
        self.formed, self._nonzero = {}, None

    def _driven(self):
        if self._nonzero is None:
            self._nonzero = bool(self.loads[4]) and any(
                v != 0.0 for v in constraint_rows(self.mesh, self.geo, None, self.loads[4], None)[1].values())
        return self._nonzero

    def _elements(self, slot, a, b, d, shear):
        """The element stiffness of the given sections, kept per ``slot``."""
        section = np.concatenate([v.reshape(len(v), -1) for v in (a, b, d, shear)], axis=1)
        if slot not in self.formed:
            self.formed[slot] = (np.full_like(section, np.nan), np.empty((len(section), 36, 36)))
        last, ke = self.formed[slot]
        at = np.flatnonzero(np.any(section != last, axis=1))
        if len(at):
            part = copy.copy(self.geo)
            for name in ("area", "grad", "d", "x", "frame", "tri"):
                setattr(part, name, getattr(self.geo, name)[at])
            ke[at] = laminate_element_stiffness(part, a[at], b[at], d[at], shear[at])[0]
            last[at] = section[at]
        return ke

    def solve(self, stacks, state, slot="present"):
        """dict: strains (e, k) (T, 3) of the ``mechanical`` and the ``thermal`` part in material axes with
        engineering shear, their ``displacement`` (N + E, 3) and total ``reaction`` (3,) pairs, the ``applied``
        vertex forces, the mechanical strain ``energy``, whether the ``prescribed`` values alone load the shell and
        whether any of them is nonzero on its own boundary (``driven``)."""
        geo, (c, s) = self.geo, self.axis
        ntri, npts = len(geo.tri), geo.n_p2
        a, b, d = (np.zeros((ntri, 3, 3)) for _ in range(3))
        shear, thermal = np.zeros((ntri, 2, 2)), tuple(np.zeros((ntri, 3)) for _ in range(4))
        for i, layers in enumerate(stacks):
            at = np.flatnonzero(state == i)
            part = facet_section(c[at], s[at], layer_section(layers, self.k, self.intact))
            a[at], b[at], d[at], shear[at] = part[:4]
            for whole, v in zip(thermal, part[4]):
                whole[at] = v
        ke, tmap = self._elements(slot, a, b, d, shear), self.map
        gd = (6 * geo.p2[:, :, None] + np.arange(6)).reshape(ntri, 36)
        heat = thermal_load(geo, tmap, gd, 6 * npts, thermal, *self.temperatures)[0] if self.heated else None
        element = strain_forces(geo, d, shear, membrane=a, coupling=b, drilling=a[:, 2, 2])
        x, own, energy, fv, _, _, (internal, x2, own2, internal2) = solve_loaded(
            self.mesh, geo, ke, tmap, element, None, *self.loads, second_load=np.zeros(6 * npts) if heat is None else heat)

        def total(force):                                    # vertices and edge midpoints; the ties sum to zero
            return force.reshape(npts, 6)[:, :3].sum(axis=0)

        def strains(loc):
            return tuple(np.einsum("tai,ti->ta", self.operator, loc[:, cut])
                         for cut in (slice(15, 27), slice(3, 15)))

        values = x.reshape(npts, 6)
        return dict(mechanical=strains(own), thermal=strains(own2),
                    displacement=(values[:, :3], x2.reshape(npts, 6)[:, :3]),
                    reaction=(total(internal) - fv.sum(axis=0),
                              total(internal2 - (0.0 if heat is None else heat))),
                    applied=fv, energy=energy, driven=self._driven(),
                    prescribed=bool(np.any(x) and not np.any(fv)))


class DamagedFacets(FacetLaminates):
    """A shell whose facet sections change a few at a time, for galerkin.laminate_crack_band; not in ``__all__``.

    ``update(at, a, b, d, shear, thermal, constant)`` gives the facets ``at`` new sections in material axes
    (``_laminate_common.section``'s terms; ``constant`` (n, 3): the integrals of alpha.Q alpha times 1, z and z^2)
    and returns two functions of the load factor: the free energy that the shell releases at held loads, and the part
    that the facets take at fixed strain. ``x`` (6 (N + E), 2)
    are the responses to the loads and prescribed values and to the temperatures. A solve reuses the last
    factorization as long as at most ``REUSED`` unknowns belong to facets changed since.

    The drilling stiffness ties the rotation about a facet's normal to its in-plane rotation. It stores nothing where
    the strains are smooth, but across a crack it would carry load that no ply carries. A changed facet therefore
    keeps ``DRILLING`` of it, enough to leave no rotation free, and it is no part of what a facet dissipates."""

    REUSED, DRILLING = 600, 1e-6

    def start(self, a, b, d, shear, thermal, constant):
        geo, (gauge_pressure, traction, force, held, prescribed, held_vertices) = self.geo, self.loads
        if gauge_pressure is not None:
            check_orientation(geo)
        n, npts, ntri = len(geo.nodes3), geo.n_p2, len(geo.tri)
        self.gd = (6 * geo.p2[:, :, None] + np.arange(6)).reshape(ntri, 36)
        fv = surface_load(geo, gauge_pressure, traction)
        for v, value in (force or {}).items():
            if not (isinstance(v, (int, np.integer)) and not isinstance(v, bool) and 0 <= v < n):
                raise ValueError(f"force: {v!r} is not a vertex index of the mesh")
            vec = np.asarray(value, dtype=float).reshape(3)
            if not np.all(np.isfinite(vec)):
                raise ValueError("force values must be finite")
            fv[int(v)] += vec
        self.load = np.zeros(6 * npts)
        self.load.reshape(npts, 6)[:n, :3] = fv
        ties, fixed, _ = constraint_rows(self.mesh, geo, held, prescribed, held_vertices)
        check_rigid(geo, fixed)
        self.x_held = np.zeros(6 * npts)
        self.x_held[list(fixed)] = list(fixed.values())
        is_held = np.zeros(6 * npts, dtype=bool)
        is_held[list(fixed)] = True
        self.free = np.flatnonzero(~is_held)
        self.position = np.full(6 * npts, -1)
        self.position[self.free] = np.arange(len(self.free))
        rows, cols, vals, rhs = [], [], [], []
        for dofs, coef, _ in ties:
            dofs, coef = np.asarray(dofs), np.asarray(coef)
            on = ~is_held[dofs]
            if np.any(np.abs(coef[on]) > 1e-12):              # else the tie is implied by the holds
                rows += [len(rhs)] * int(on.sum())
                cols += list(self.position[dofs[on]])
                vals += list(coef[on])
                rhs.append(-float(coef[~on] @ self.x_held[dofs[~on]]))
        self.tie = sp.csr_matrix((vals, (rows, cols)), shape=(len(rhs), len(self.free)))
        self.tie_value = np.asarray(rhs, dtype=float)
        self.rows, self.cols = np.repeat(self.gd, 36, axis=1).ravel(), np.tile(self.gd, (1, 36)).ravel()
        callables = any(callable(v) for v in self.temperatures)
        self.rule = SEVEN_RULE if callables else (np.full((1, 3), 1.0 / 3.0), np.ones(1))
        self.dt, self.dg = (temperature_at(geo, 0.0 if v is None else v, name, self.rule[0]) for name, v in
                            zip(("temperature_change", "temperature_gradient"), self.temperatures))
        # generalised strains [e, k, gamma] in material axes from a facet's 36 unknowns: at MID_RULE for the stiffness,
        # at the temperature's points for its load
        c, s = self.axis
        turn = np.stack([np.stack([c, s], 1), np.stack([-s, c], 1)], axis=1)
        self.strain = np.concatenate([self._bending(MID_RULE[0]), np.einsum(
            "tab,tqcb,tci->tqai", turn, geo.whitney(MID_RULE[0]), shear_operator(geo) @ self.map[:, :15])], axis=2)
        self.heating = self._bending(self.rule[0]) if self.heated else None
        a66 = facet_section(c, s, (a[0], b[0], d[0], shear[0], None, tuple(v[0] for v in thermal)))[0][:, 2, 2]
        none = np.zeros((ntri, 3, 3))
        self.drilling = laminate_element_stiffness(geo, none, none, none, none[:, :2, :2], a66)[0]
        self.whole = np.ones(ntri, dtype=bool)
        plies, self.he, self.ce = self._formed(np.arange(ntri), a, b, d, shear, thermal, constant)
        self.ke = plies + self.drilling
        self._factor()

    def _bending(self, points):
        """(T, Q, 6, 36) membrane strain and curvature in material axes at barycentric points."""
        operator = np.einsum("tab,tqbi->tqai", self.to_material, bending_operator(self.geo.p2_gradients(points)))
        return np.concatenate([np.einsum("tqai,tij->tqaj", operator, self.map[:, cut])
                               for cut in (slice(15, 27), slice(3, 15))], axis=2)

    def _formed(self, at, a, b, d, shear, thermal, constant):
        """Stiffness without drilling, thermal load and thermal energy constant of the facets ``at``."""
        n, area = len(at), self.geo.area[at]
        section = np.zeros((n, 1, 8, 8))
        section[:, 0, :3, :3], section[:, 0, 3:6, 3:6], section[:, 0, 6:, 6:] = a, d, shear
        section[:, 0, :3, 3:6] = section[:, 0, 3:6, :3] = -b
        strain, weight = self.strain[at], (MID_RULE[1] * area[:, None])[..., None, None]
        ke = np.swapaxes(strain.reshape(n, -1, 36), 1, 2) @ (weight * (section @ strain)).reshape(n, -1, 36)
        if not self.heated:
            return ke, np.zeros((n, 36)), np.zeros(n)
        dt, dg, weight = self.dt[at], self.dg[at], self.rule[1]
        n0, m0, ng, mg = (v[:, None] for v in thermal)
        force = np.concatenate([dt[..., None] * n0 + dg[..., None] * ng, -dt[..., None] * m0 - dg[..., None] * mg], axis=2)
        held = (dt ** 2 * constant[:, :1] + 2.0 * dt * dg * constant[:, 1:2] + dg ** 2 * constant[:, 2:]) @ weight
        return ke, np.einsum("q,tqai,tqa->ti", weight, self.heating[at], force) * area[:, None], held * area

    def heat(self):
        return np.bincount(self.gd.ravel(), self.he.ravel(), len(self.load))

    def times(self, x):
        """K x for x (dofs,)."""
        return np.bincount(self.gd.ravel(), (self.ke @ x[self.gd][..., None]).ravel(), len(x))

    def _factor(self):
        n = len(self.load)
        stiffness = sp.csr_matrix((self.ke.ravel(), (self.rows, self.cols)), shape=(n, n))
        kff = stiffness[self.free][:, self.free]
        self.big = sp.bmat([[kff, self.tie.T], [self.tie, None]], format="csc")
        self.lu = splu(self.big).solve
        self.x = np.zeros((n, 2))
        self.x[:, 0] = self.x_held
        rhs = np.stack([self.load, self.heat()], axis=1) - (stiffness @ self.x)
        for k in range(2):
            if k == 0 or self.heated:
                right = np.concatenate([rhs[self.free, k], self.tie_value if k == 0 else 0.0 * self.tie_value])
                self.x[self.free, k] = refine(self.lu, self.big, right)[:len(self.free)]
        if not np.all(np.isfinite(self.x)):
            raise ValueError("the shell solve produced non-finite values")
        self.touched = np.empty(0, dtype=int)                       # free unknowns of the facets changed since
        self.slot = np.full(len(self.free), -1)
        self.inverse = np.empty((len(self.free), 0))
        self.change = np.empty((0, 0))

    def update(self, at, a, b, d, shear, thermal, constant):
        ke, he, ce = self._formed(at, a, b, d, shear, thermal, constant)
        ke += self.DRILLING * self.drilling[at]
        dk, dh, dc = ke - self.ke[at], he - self.he[at], ce - self.ce[at]
        plies = dk + ((1.0 - self.DRILLING) * self.whole[at])[:, None, None] * self.drilling[at]
        self.whole[at] = False
        before = self.x[self.gd[at]]
        self.ke[at], self.he[at], self.ce[at] = ke, he, ce
        dofs = self.position[self.gd[at]]                           # (n, 36), -1 where held
        new = np.unique(dofs[dofs >= 0])
        new = new[self.slot[new] < 0]
        if len(self.touched) + len(new) > self.REUSED:
            self._factor()
        else:
            if len(new):
                unit = np.zeros((self.big.shape[0], len(new)))
                unit[new, np.arange(len(new))] = 1.0
                self.inverse = np.concatenate([self.inverse, self.lu(unit)[:len(self.free)]], axis=1)
                self.slot[new] = len(self.touched) + np.arange(len(new))
                self.touched = np.concatenate([self.touched, new])
                size = len(self.touched)
                grown = np.zeros((size, size))
                grown[:size - len(new), :size - len(new)] = self.change
                self.change = grown
            right = np.zeros((len(self.touched), 2))
            unbalanced = -np.einsum("tij,tjk->tik", dk, before)
            unbalanced[..., 1] += dh
            for i, row in enumerate(dofs):
                on = row >= 0
                s = self.slot[row[on]]
                self.change[np.ix_(s, s)] += dk[i][np.ix_(on, on)]
                np.add.at(right, s, unbalanced[i][on])
            small = np.eye(len(self.touched)) + self.change @ self.inverse[self.touched]
            self.x[self.free] += self.inverse @ np.linalg.solve(small, right)
        after = self.x[self.gd[at]]
        # the free energy 1/2 x.K x - x.(F + h) + c/2 falls by (x1.dK x2 - (x1 + x2).dh + dc) / 2, d = old - new
        # (released); the facets themselves take the same with x2 = x1, at fixed strain (dissipated)
        def energy(second, change):
            quad = -0.5 * np.einsum("tik,tij,tjl->kl", before, change, second)
            lin = 0.5 * np.einsum("tik,ti->k", before + second, dh)
            con = -0.5 * float(dc.sum())
            return lambda level: float(level ** 2 * quad[0, 0] + level * (quad[0, 1] + quad[1, 0] + lin[0])
                                       + quad[1, 1] + lin[1] + con)

        return energy(after, dk), energy(before, plies)

    def strains(self):
        """((e, k), (e, k)) (T, 3, 3) of the mechanical and the thermal response, in material axes, at the three points
        of MID_RULE (equal weights, exact for the square of these linear strains)."""
        at = (self.strain[:, :, :6].reshape(len(self.gd), 18, 36) @ self.x[self.gd]).reshape(-1, 3, 6, 2)
        return tuple((at[..., :3, k], at[..., 3:, k]) for k in range(2))


def solve_laminated_shell(mesh, *, layers, material_axis, shear_correction_factor=None, gauge_pressure=None,
                          traction=None, force=None, temperature_change=None, temperature_gradient=None, held=None,
                          prescribed=None, held_vertices=None) -> ShellResult:
    """Solve a laminated shell: plies (galerkin.laminated_plate IsotropicPly / OrthotropicPly, bottom to top,
    the bottom on the facets' -n side) with each ply's rotation measured about n from ``material_axis``
    projected on the facet. N = A e - B k - N_T, M = B e - D k - M_T, Q = A_s gamma in each facet's frame.
    temperature_change (K) and temperature_gradient (K/m, through the thickness along n): scalars or
    callable(points (Q, 3)) -> (Q,). Other inputs and the result as in solve_shell; strain_energy is the
    mechanical quadratic form 1/2 x.K.x."""
    check_laminated(mesh, material_axis, (shear_correction_factor, gauge_pressure, traction, force, prescribed,
                                           temperature_change, temperature_gradient), "solve_laminated_shell")
    section = layer_section(layers, shear_correction_factor)
    _laminate_common.require_expansion(layers, temperature_change, temperature_gradient)
    geo = ShellGeometry(mesh)
    c, s = material_rotation(geo, material_axis)
    a_t, b_t, d_t, s_t, thermal_t = facet_section(c, s, section)
    ke, tmap, bs = laminate_element_stiffness(geo, a_t, b_t, d_t, s_t)
    ntri, npts = len(geo.tri), geo.n_p2
    gd = (6 * geo.p2[:, :, None] + np.arange(6)).reshape(ntri, 36)
    extra, nt_c, mt_c = None, np.zeros((ntri, 3)), np.zeros((ntri, 3))
    if temperature_change is not None or temperature_gradient is not None:
        extra, nt_c, mt_c = thermal_load(geo, tmap, gd, 6 * npts, thermal_t, temperature_change, temperature_gradient)
    stretching = None if prescribed or extra is not None else _Stretching(geo, tmap, a_t, b_t)
    element = strain_forces(geo, d_t, s_t, membrane=a_t, coupling=b_t, drilling=a_t[:, 2, 2])
    x, loc, energy, fv, reaction, estimate, supports = solve_loaded(
        mesh, geo, ke, tmap, element, extra, gauge_pressure, traction, force, held, prescribed, held_vertices,
        stretching=stretching)
    u = x.reshape(npts, 6)
    centroid = np.full((1, 3), 1.0 / 3.0)
    bc = bending_operator(geo.p2_gradients(centroid))[:, 0]
    kv = np.einsum("tai,ti->ta", bc, loc[:, 3:15])
    ev = np.einsum("tai,ti->ta", bc, loc[:, 15:27])
    m_edge = np.einsum("tai,ti->ta", bs, loc[:, :15])
    gamma = -np.einsum("ta,tac->tc", m_edge, geo.whitney(centroid)[:, 0])
    mv = lambda k, v: np.einsum("tab,tb->ta", k, v)             # noqa: E731
    return ShellResult(u[:, :3].copy(), u[:, 3:].copy(), geo.edges.copy(), geo.frame.copy(),
                       mv(a_t, ev) - mv(b_t, kv) - nt_c, mv(b_t, ev) - mv(d_t, kv) - mt_c, mv(s_t, gamma), fv,
                       reaction, energy, ev * [1.0, 1.0, 0.5], kv * [1.0, 1.0, 0.5], *supports, estimate,
                       None if stretching is None else stretching.ratio)


def tied_basis(geo):
    """(6 (N + E), m) sparse basis of the unknowns that satisfy the midpoint normal ties (each midpoint's
    normal displacement replaced by its vertices' mean); internal helper for checks, not in ``__all__``."""
    nn, npts = len(geo.nodes3), geo.n_p2
    rows, cols, vals = [], [], []
    col = 0
    index = {}
    for node in range(npts):
        for c in range(6):
            if node >= nn and c < 3:
                continue
            index[(node, c)] = col
            col += 1
    for i, (a, b) in enumerate(geo.edges):
        m = nn + i
        nm = geo.edge_normal[i]
        # tangential basis of the midpoint
        t1 = np.cross(nm, [1.0, 0.0, 0.0] if abs(nm[0]) < 0.9 else [0.0, 1.0, 0.0])
        t1 /= np.linalg.norm(t1)
        t2 = np.cross(nm, t1)
        for k, tv in enumerate((t1, t2)):
            index[(m, "t", k)] = col
            for c in range(3):
                rows.append(6 * m + c)
                cols.append(col)
                vals.append(tv[c])
            col += 1
        for v in (a, b):
            for c in range(3):
                for cc in range(3):
                    rows.append(6 * m + c)
                    cols.append(index[(int(v), cc)])
                    vals.append(0.5 * nm[c] * nm[cc])
    for key, j in list(index.items()):
        if len(key) == 2:
            node, c = key
            rows.append(6 * node + c)
            cols.append(j)
            vals.append(1.0)
    return sp.csr_matrix((vals, (rows, cols)), shape=(6 * npts, col))
