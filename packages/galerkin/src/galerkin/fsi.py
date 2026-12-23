# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady 2D fluid–structure interaction and a plane-strain St. Venant–Kirchhoff solid (per metre of depth, SI).

``solve_st_venant_kirchhoff_2d`` solves large-deformation plane-strain elasticity in the total Lagrangian form on
straight-sided P2 triangles: div P(F) + b = 0 in the reference configuration, P = F S,
S = lambda tr(E) I + 2 mu E, E = (F^T F - I)/2, F = I + grad u. Newton's method with the exact element tangent
(complex-step differentiation of the element residual), with load stepping when a step fails.

``solve_st_venant_kirchhoff_dynamic_2d`` adds inertia, rho u'' - div P = b, integrated in time by Newmark's
average-acceleration rule (second order, no numerical damping) with Newton's method in every step.

``solve_fsi_steady_2d`` couples the steady incompressible Navier–Stokes flow of ``galerkin.navier_stokes`` with
that solid on one conforming mesh holding a fluid and a solid region. Partitioned Dirichlet–Neumann iteration with
Aitken relaxation:

- the interface displacement moves the fluid mesh: it is extended into the fluid region by a Laplace problem whose
  element stiffness is scaled by 1/area (small cells near the interface move almost rigidly), zero on every other
  fluid boundary (an arbitrary Lagrangian–Eulerian map; the flow is steady, so the mesh velocity is zero);
- the flow is solved on the moved mesh, no-slip on the interface; its viscous term is 2 mu eps(u):eps(v), so a
  boundary without data is stress free (sigma n = 0 with the symmetric gradient);
- the fluid force on the interface is the discrete momentum residual at the interface degrees of freedom
  (consistent nodal forces), applied to the solid as nodal loads;
- the coupling stops when the change of the interface displacement is at most ``relative_tolerance`` of its
  size.

``fluid_boundary_force`` returns the force the fluid exerts on boundary tags of a flow result by the same residual
method (drag and lift of a body).
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse import csgraph
from scipy.sparse.linalg import splu

from . import _p2_geometry as _p2
from ._public import ResultSurface, refuse_text
from ._rigid_parts import rank_by_parts
from .core.checks import readonly_copy, uniform_step
from .core.quadrature import triangle_symmetric_rule
from .mesh import Mesh
from .navier_stokes import solve_navier_stokes

__all__ = ["SolidConvergenceError", "FsiConvergenceError", "StVenantKirchhoff2DResult", "SteadyFsi2DResult",
           "StVenantKirchhoffDynamic2DResult", "solve_st_venant_kirchhoff_2d", "solve_st_venant_kirchhoff_dynamic_2d",
           "solve_fsi_steady_2d", "fluid_boundary_force", "fluid_boundary_force_history", "region_submesh"]

_STEP = 1e-30                       # the complex step
_NEWTON_TOL = 1e-10                 # the solid residual relative to the load
_NEWTON_MAX = 30
_STATIC_ROUNDING = 16 * np.finfo(float).eps   # times the norm of _Solid.rounding_forces: the static residual's floor
_DYNAMIC_TOL = 1e-10                # a dynamic step's residual relative to its force magnitudes
_ROUNDING = 1e3 * np.finfo(float).eps   # times the magnitudes at which a dynamic step's residual rounds
_RULE = triangle_symmetric_rule(6)


class SolidConvergenceError(RuntimeError):
    """The St. Venant–Kirchhoff Newton iteration did not converge; ``history`` holds the residual norms."""

    def __init__(self, message, history=()):
        super().__init__(message)
        self.history = tuple(history)


class FsiConvergenceError(RuntimeError):
    """The fluid–structure coupling did not converge; ``history`` holds the interface changes."""

    def __init__(self, message, history=()):
        super().__init__(message)
        self.history = tuple(history)


def _positive(value, name):
    if isinstance(value, str):
        refuse_text(name, value)
    if isinstance(value, bool) or not np.isscalar(value) or not np.isreal(value):
        raise ValueError(f"{name} must be a real number")
    value = float(value)
    if not (np.isfinite(value) and value > 0):
        raise ValueError(f"{name} must be finite and > 0")
    return value


def _poisson(value):
    if isinstance(value, str):
        refuse_text("poisson_ratio", value)
    if isinstance(value, bool) or not np.isscalar(value) or not np.isreal(value):
        raise ValueError("poisson_ratio must be a real number")
    value = float(value)
    if not (np.isfinite(value) and -1.0 < value < 0.5):
        raise ValueError("poisson_ratio must lie in (-1, 0.5)")
    return value


def _lame(youngs_modulus, poisson_ratio):
    E = _positive(youngs_modulus, "youngs_modulus")
    nu = _poisson(poisson_ratio)
    return E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))


def _vector_values(value, x, y, name):
    raw = value(x, y) if callable(value) else value
    if isinstance(raw, str):
        refuse_text(name, raw)
    arr = np.broadcast_to(np.asarray(raw, dtype=float), x.shape + (2,)).astype(float)
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"{name} must be finite")
    return arr


# ============================================================================= submeshes

def region_submesh(mesh, region):
    """(submesh, node_map) of the triangles of one named region of ``mesh``: node_map (n_sub,) holds the parent node
    of every submesh node. The submesh keeps the parent's boundary_edges tags that lie on its own exterior and adds
    the tag "interface" for its edges shared with triangles of other regions."""
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    if mesh.regions is None or mesh.region_names is None:
        raise ValueError("mesh must have regions and region_names")
    if region not in mesh.region_names:
        raise ValueError(f"region {region!r} is not one of the mesh's region_names {list(mesh.region_names)}")
    rid = mesh.region_names.index(region)
    tri = np.asarray(mesh.triangles)
    inside = np.asarray(mesh.regions) == rid
    if not np.any(inside):
        raise ValueError(f"region {region!r} has no triangles")
    sub = tri[inside]
    nodes_used = np.unique(sub)
    new = -np.ones(len(mesh.nodes), dtype=int)
    new[nodes_used] = np.arange(len(nodes_used))
    edges_of = lambda t: np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1)   # noqa: E731
    mine = {tuple(e) for e in edges_of(sub).tolist()}
    others = {tuple(e) for e in edges_of(tri[~inside]).tolist()}
    interface = np.array(sorted(mine & others), dtype=int).reshape(-1, 2)
    boundary_edges = {}
    for tag, e in mesh.boundary_edges.items():
        e = np.sort(np.asarray(e, dtype=int).reshape(-1, 2), axis=1)
        keep = np.array([tuple(x) in mine and tuple(x) not in others for x in e.tolist()], dtype=bool)
        if np.any(keep):
            boundary_edges[tag] = new[e[keep]]
    if len(interface):
        boundary_edges["interface"] = new[interface]
    boundary = {tag: np.unique(e) for tag, e in boundary_edges.items()}
    out = Mesh(np.asarray(mesh.nodes, dtype=float)[nodes_used], new[sub], boundary, boundary_edges)
    return out, nodes_used


# ============================================================================= the solid

@dataclass(frozen=True, eq=False)
class StVenantKirchhoff2DResult(ResultSurface):
    """A plane-strain St. Venant–Kirchhoff equilibrium, per metre of depth.

    displacement (N + E, 2) m at the P2 degrees of freedom of ``mesh`` (the nodes, then the midpoints of
    ``edges``); residual_history, the Newton residual norms of the last load step; load_steps, the number of load
    steps used. ``evaluate(points)`` interpolates the displacement at reference points (M, 2)."""
    mesh: Mesh
    edges: np.ndarray
    displacement: np.ndarray
    residual_history: tuple
    load_steps: int

    UNITS = MappingProxyType({"displacement": "m", "residual_history": "N/m", "load_steps": "1"})

    def evaluate(self, points):
        return _interpolate_p2(self.mesh, self.displacement, points)


def _interpolate_p2(mesh, values, points):
    pts = np.asarray(points, dtype=float).reshape(-1, 2)
    nodes = np.asarray(mesh.nodes, dtype=float)
    tri = np.asarray(mesh.triangles)
    p0, p1, p2 = nodes[tri[:, 0]], nodes[tri[:, 1]], nodes[tri[:, 2]]
    det = (p1[:, 0] - p0[:, 0]) * (p2[:, 1] - p0[:, 1]) - (p2[:, 0] - p0[:, 0]) * (p1[:, 1] - p0[:, 1])
    space = _p2.space(mesh)
    out = []
    for q in pts:
        l1 = ((q[0] - p0[:, 0]) * (p2[:, 1] - p0[:, 1]) - (p2[:, 0] - p0[:, 0]) * (q[1] - p0[:, 1])) / det
        l2 = ((p1[:, 0] - p0[:, 0]) * (q[1] - p0[:, 1]) - (q[0] - p0[:, 0]) * (p1[:, 1] - p0[:, 1])) / det
        lam = np.stack([1 - l1 - l2, l1, l2], axis=1)
        worst = lam.min(axis=1)
        t = int(np.argmax(worst))
        if worst[t] < -1e-9:
            raise ValueError(f"point {q.tolist()} is outside the mesh")
        lt = lam[t]
        n6 = np.concatenate([lt * (2 * lt - 1), [4 * lt[i] * lt[j] for i, j in _p2.LOCAL_EDGES]])
        out.append(n6 @ np.asarray(values)[space.cells[t]])
    return np.array(out)


def _green_strain(H):
    """(F^T F - I)/2 for F = I + H, formed from H: F^T F - I would lose strains near and below eps."""
    return 0.5 * (H + np.swapaxes(H, -1, -2) + np.einsum("...ki,...kj->...ij", H, H))


class _Solid:
    def __init__(self, mesh, lam, mu):
        self.mesh = mesh
        self.lam, self.mu = lam, mu
        self.space = _p2.space(mesh)
        grad, area, _b, _w, _p = _p2.affine_geometry(mesh)
        bary, weights = _RULE
        self.G = _p2.basis_gradients(grad, bary)                            # (T, Q, 6, 2)
        self.N = _p2.basis(bary)                                            # (Q, 6)
        self.w = area[:, None] * weights[None, :]
        nodes = np.asarray(mesh.nodes, dtype=float)
        self.points = np.einsum("qa,tad->tqd", bary, nodes[np.asarray(mesh.triangles)])
        n2 = self.space.size
        self.n2 = n2
        cells = self.space.cells
        self.dofs = np.concatenate([cells, cells + n2], axis=1)            # (T, 12): u_x then u_y
        self.coords = np.concatenate([nodes, 0.5 * (nodes[self.space.edges[:, 0]] + nodes[self.space.edges[:, 1]])])

    def stress(self, H):
        """First Piola–Kirchhoff stress P = F S of St. Venant–Kirchhoff, H = F - I (..., 2, 2) real or complex."""
        E = _green_strain(H)
        tr = E[..., 0, 0] + E[..., 1, 1]
        S = self.lam * tr[..., None, None] * np.eye(2) + 2 * self.mu * E
        return S + np.einsum("...ik,...kj->...ij", H, S)

    def residual(self, L, body):
        """Element residuals (T, 12) of the internal minus the body forces for local displacements L (T, 12)."""
        U = np.stack([L[:, :6], L[:, 6:]], axis=-1)                         # (T, 6, 2)
        P = self.stress(np.einsum("tqid,tic->tqcd", self.G, U))             # H[c, d] = du_c/dX_d
        inner = np.einsum("tq,tqcd,tqid->tic", self.w, P, self.G)          # (T, 6, 2)
        if body is not None:
            inner = inner - np.einsum("tq,qi,tqc->tic", self.w, self.N, body)
        return np.concatenate([inner[..., 0], inner[..., 1]], axis=1)

    def jacobian(self, L):
        J = np.empty((L.shape[0], 12, 12))
        base = L.astype(complex)
        for k in range(12):
            Lc = base.copy()
            Lc[:, k] += 1j * _STEP
            J[:, :, k] = self.residual(Lc, None).imag / _STEP
        return J

    def rounding_forces(self):
        """(2 (N + E),) N/m: (lambda + 2 mu) int |grad N_i| dA, the size at which the internal forces round.

        A strain of order one rounds at eps, and so do the internal forces at eps times this. At smaller strains
        they round less, so a residual at this level need not be converged: the solvers accept it only after a
        Newton step.
        """
        gsum = np.einsum("tq,tqid->ti", self.w, np.abs(self.G))
        return (self.lam + 2.0 * self.mu) * np.bincount(
            self.dofs.ravel(), weights=np.concatenate([gsum, gsum], axis=1).ravel(), minlength=2 * self.n2)


def _held_displacement(solid, prescribed):
    if not isinstance(prescribed, Mapping) or not prescribed:
        raise ValueError("prescribed_displacement must map at least one boundary tag to a displacement (m)")
    held = {}
    space = solid.space
    for tag, value in prescribed.items():
        if tag not in solid.mesh.boundary_edges:
            raise ValueError(f"prescribed_displacement tag {tag!r} is not a tag of mesh.boundary_edges")
        edges = np.sort(np.asarray(solid.mesh.boundary_edges[tag], dtype=int).reshape(-1, 2), axis=1)
        dofs = sorted(set(edges.ravel().tolist()) | {space.edge_dof[(a, b)] for a, b in edges.tolist()})
        x, y = solid.coords[dofs, 0], solid.coords[dofs, 1]
        vals = _vector_values(value, x, y, f"prescribed_displacement[{tag!r}]")
        for d, v in zip(dofs, vals):
            held[d] = v
    dofs = np.array(sorted(held), dtype=int)
    return dofs, np.array([held[d] for d in dofs.tolist()])


def _refuse_free_parts(mesh, prescribed, unstressed):
    """Every separate part of the mesh needs a held edge: two of its nodes then hold it against rigid motion.

    unstressed: the solve starts from the undeformed body. A part that meets the rest at single nodes only can then
    turn about them without a force, so it needs a hold too; stress in a given start may hold it."""
    corners = np.asarray(mesh.triangles)
    graph = sp.coo_matrix((np.ones(2 * len(corners)), (np.repeat(corners[:, 0], 2), corners[:, 1:].ravel())),
                          shape=(len(mesh.nodes),) * 2)
    part = csgraph.connected_components(graph, directed=False)[1]
    separate = np.unique(part[corners[:, 0]])
    edges = [np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2) for tag in prescribed]
    held = np.unique(np.concatenate(edges))
    loose = np.setdiff1d(separate, part[held])
    if len(loose):
        x, y = mesh.nodes[part == loose[0]].mean(axis=0)
        if len(separate) == 1:
            raise ValueError("prescribed_displacement holds no edge of the mesh, which could be anywhere; hold a tagged edge")
        raise ValueError(f"prescribed_displacement holds no edge of {len(loose)} separate part{'s' if len(loose) > 1 else ''} "
                         f"of the mesh (one about x = {x:.6g} m, y = {y:.6g} m), which could be anywhere; hold a "
                         "tagged edge of every separate part")
    if not unstressed:
        return
    sides = np.sort(np.concatenate([corners[:, [0, 1]], corners[:, [1, 2]], corners[:, [2, 0]]]), axis=1)
    side = np.unique(sides, axis=0, return_inverse=True)[1].ravel()
    order = np.argsort(side, kind="stable")
    same = side[order][1:] == side[order][:-1]
    owner = np.tile(np.arange(len(corners)), 3)[order]
    joined = sp.coo_matrix((np.ones(int(same.sum())), (owner[:-1][same], owner[1:][same])), shape=(len(corners),) * 2)
    bodies, body = csgraph.connected_components(joined, directed=False)
    if bodies == len(separate):                                  # every separate part is one body, joined by its edges
        return
    nodes = np.asarray(mesh.nodes, dtype=float)
    scale = np.ptp(nodes[np.unique(corners)], axis=0).max()
    pairs = np.unique(np.column_stack((corners.ravel(), np.repeat(body, 3))), axis=0)       # (node, body), node first
    centres = np.column_stack([np.bincount(pairs[:, 1], nodes[pairs[:, 0], c]) for c in (0, 1)])
    centres /= np.bincount(pairs[:, 1])[:, None]

    def motion(node, b):                                 # of the node, by two translations and a turn of the body
        x, y = (nodes[node] - centres[b]) / scale
        return np.array([[1.0, 0.0, -y], [0.0, 1.0, x]])

    first, blocks = {}, []
    for node, b in pairs.tolist():
        if node in first:
            blocks.append(((first[node], b), np.hstack((motion(node, first[node]), -motion(node, b)))))
        else:
            first[node] = b
    # holding a node of one body holds it for the others that share it
    blocks += [((first[node],), motion(node, first[node])) for node in held.tolist() if node in first]
    free = 3 * bodies - rank_by_parts(blocks, bodies, 3)
    if free:
        raise ValueError(f"prescribed_displacement leaves {free} free motion{'s' if free > 1 else ''} of parts of the mesh "
                         "that meet the rest only at a point; join them to the rest by an edge, or hold a tagged edge of "
                         "each of them. The stress of an initial_displacement may also hold them")


def solve_st_venant_kirchhoff_2d(mesh, *, youngs_modulus, poisson_ratio, prescribed_displacement,
                                 body_force_density=None, force_per_depth=None, initial_displacement=None,
                                 load_steps=1):
    """Plane-strain St. Venant–Kirchhoff equilibrium on ``mesh`` (straight-sided triangles, m); returns a
    :class:`StVenantKirchhoff2DResult`.

    youngs_modulus (Pa) > 0 and poisson_ratio in (-1, 0.5): constants. prescribed_displacement {tag: (u_x, u_y) or
    callable (X, Y) -> (..., 2)} (m), at least one tag. body_force_density (N/m^3 per reference volume): a constant
    2-vector or a callable (X, Y) -> (..., 2). force_per_depth: an (N + E, 2) array of nodal loads (N per metre of
    depth) at the P2 degrees of freedom. initial_displacement: an (N + E, 2) start. load_steps: the loads are applied
    in this many equal increments; a failed increment is halved (at most 8 times)."""
    for name, value in (("prescribed_displacement", prescribed_displacement), ("body_force_density", body_force_density),
                        ("force_per_depth", force_per_depth), ("initial_displacement", initial_displacement)):
        refuse_text(name, value)
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    lam, mu = _lame(youngs_modulus, poisson_ratio)
    if isinstance(load_steps, bool) or not isinstance(load_steps, (int, np.integer)) or load_steps < 1:
        raise ValueError("load_steps must be an integer >= 1")
    solid = _Solid(mesh, lam, mu)
    n2 = solid.n2
    held_dofs, held_vals = _held_displacement(solid, prescribed_displacement)
    _refuse_free_parts(mesh, prescribed_displacement, initial_displacement is None or not np.any(initial_displacement))
    body = (None if body_force_density is None else
            _vector_values(body_force_density, solid.points[..., 0], solid.points[..., 1], "body_force_density"))
    f_nodal = np.zeros((n2, 2))
    if force_per_depth is not None:
        f_nodal = np.asarray(force_per_depth, dtype=float)
        if f_nodal.shape != (n2, 2) or not np.all(np.isfinite(f_nodal)):
            raise ValueError(f"force_per_depth must be a finite ({n2}, 2) array")
    u = np.zeros((n2, 2)) if initial_displacement is None else np.array(initial_displacement, dtype=float)
    if u.shape != (n2, 2):
        raise ValueError(f"initial_displacement must be an ({n2}, 2) array")
    size = 2 * n2
    held = np.concatenate([held_dofs, held_dofs + n2])
    free = np.ones(size, dtype=bool)
    free[held] = False
    rows = np.repeat(solid.dofs, 12, axis=1).ravel()
    cols = np.tile(solid.dofs, (1, 12)).ravel()
    ext_body = (np.bincount(solid.dofs.ravel(), weights=(-solid.residual(np.zeros((len(solid.dofs), 12)), body)
                                                         + solid.residual(np.zeros((len(solid.dofs), 12)), None)).ravel(),
                            minlength=size) if body is not None else np.zeros(size))
    ext_nodal = np.concatenate([f_nodal[:, 0], f_nodal[:, 1]])
    load_norm = float(np.linalg.norm((ext_body + ext_nodal)[free]))
    floor = _STATIC_ROUNDING * float(np.linalg.norm(solid.rounding_forces()[free]))
    x = np.concatenate([u[:, 0], u[:, 1]])

    def residual(xv, factor):
        R = np.bincount(solid.dofs.ravel(), weights=solid.residual(xv[solid.dofs], None).ravel(), minlength=size)
        return R - factor * (ext_body + ext_nodal)

    done, step = 0.0, 1.0 / load_steps
    history = []
    halvings, increments = 0, 0
    while done < 1.0 - 1e-14:
        target = min(1.0, done + step)
        trial = x.copy()
        trial[held] = target * np.concatenate([held_vals[:, 0], held_vals[:, 1]])
        history = []
        ok = False
        for _it in range(_NEWTON_MAX):
            R = residual(trial, target)
            norm = float(np.linalg.norm(R[free]))
            history.append(norm)
            if not np.isfinite(norm):
                break
            # at the rounding floor only after a step: a load below the floor would otherwise leave the start as it is
            if norm <= _NEWTON_TOL * target * load_norm or norm == 0.0 or (_it and norm <= floor):
                ok = True
                break
            Je = solid.jacobian(trial[solid.dofs])
            K = sp.csr_matrix((Je.ravel(), (rows, cols)), (size, size)).tocsc()
            Kff = K[free][:, free]
            trial[free] -= splu(Kff.tocsc()).solve(R[free])
        if ok:
            x, done = trial, target
            increments += 1
            continue
        halvings += 1
        if halvings > 8:
            raise SolidConvergenceError("the St. Venant–Kirchhoff Newton iteration did not converge "
                                        f"(load factor {target:.4g}, last residual {history[-1]:.3e})", history)
        step /= 2.0
    disp = np.stack([x[:n2], x[n2:]], axis=1)
    return StVenantKirchhoff2DResult(mesh=mesh, edges=readonly_copy(solid.space.edges),
                                     displacement=readonly_copy(disp), residual_history=tuple(history),
                                     load_steps=increments)


# ============================================================================= solid dynamics

@dataclass(frozen=True, eq=False)
class StVenantKirchhoffDynamic2DResult(ResultSurface):
    """A plane-strain St. Venant–Kirchhoff motion, per metre of depth.

    time (S+1,) s; displacement and velocity (S+1, N + E, 2), m and m/s, at the P2 degrees of freedom of ``mesh``
    (the nodes, then the midpoints of ``edges``); kinetic_energy and strain_energy (S+1,) J/m; newton_iterations
    (S,) the Newton solves of every step. ``evaluate(points)`` interpolates the displacement at reference points
    (M, 2) for every instant, (S+1, M, 2)."""
    mesh: Mesh
    edges: np.ndarray
    time: np.ndarray
    displacement: np.ndarray
    velocity: np.ndarray
    kinetic_energy: np.ndarray
    strain_energy: np.ndarray
    newton_iterations: tuple

    UNITS = MappingProxyType({"time": "s", "displacement": "m", "velocity": "m/s", "kinetic_energy": "J/m",
                              "strain_energy": "J/m", "newton_iterations": "1"})

    def evaluate(self, points):
        return np.stack([_interpolate_p2(self.mesh, u, points) for u in self.displacement])


def _held_tags(solid, prescribed):
    """[(dofs, value)] per prescribed tag in order (later tags win where they share degrees of freedom)."""
    if not isinstance(prescribed, Mapping) or not prescribed:
        raise ValueError("prescribed_displacement must map at least one boundary tag to a displacement (m)")
    out = []
    for tag, value in prescribed.items():
        if tag not in solid.mesh.boundary_edges:
            raise ValueError(f"prescribed_displacement tag {tag!r} is not a tag of mesh.boundary_edges")
        edges = np.sort(np.asarray(solid.mesh.boundary_edges[tag], dtype=int).reshape(-1, 2), axis=1)
        dofs = np.array(sorted(set(edges.ravel().tolist()) | {solid.space.edge_dof[(a, b)] for a, b in edges.tolist()}))
        out.append((dofs, value))
    return out


def _timed_vectors(value, x, y, t, name):
    """A constant 2-vector, or a callback (X, Y, t) -> (..., 2), at the points and time t."""
    if callable(value):
        return _vector_values(lambda a, b: value(a, b, t), x, y, name)
    return _vector_values(value, x, y, name)


def _time_derivatives(value, x, y, t, h, name):
    """(velocity, acceleration) of a prescribed motion by five-point central differences of step h; zero for a
    constant."""
    if not callable(value):
        zero = np.zeros(x.shape + (2,))
        return zero, zero
    f = [_timed_vectors(value, x, y, t + k * h, name) for k in (-2, -1, 0, 1, 2)]
    vel = (f[0] - 8 * f[1] + 8 * f[3] - f[4]) / (12 * h)
    acc = (-f[0] + 16 * f[1] - 30 * f[2] + 16 * f[3] - f[4]) / (12 * h * h)
    return vel, acc


def _times(time):
    t = np.asarray(time, dtype=float)
    if t.ndim != 1 or len(t) < 2 or not np.all(np.isfinite(t)):
        raise ValueError("time must be a finite 1D array of at least two instants (s)")
    if np.any(np.diff(t) <= 0):
        raise ValueError("time must be strictly increasing")
    return t, uniform_step(t)


def solve_st_venant_kirchhoff_dynamic_2d(mesh, *, youngs_modulus, poisson_ratio, mass_density, time,
                                         prescribed_displacement, body_force_density=None, force_per_depth=None,
                                         initial_displacement=None, initial_velocity=None):
    """Plane-strain St. Venant–Kirchhoff elastodynamics on ``mesh`` (straight-sided triangles, m), total
    Lagrangian, P2: rho u'' - div P(F) = b. Returns a :class:`StVenantKirchhoffDynamic2DResult`.

    Time integration: Newmark's average-acceleration rule (beta = 1/4, gamma = 1/2; second order, no numerical
    damping) on the uniform grid ``time`` (S+1,) s, Newton's method with the exact tangent in every step, to a
    largest free residual of at most 1e-10 times the largest sum at a degree of freedom of the magnitudes of the
    inertia, internal and external forces, or of 1e3 eps times the magnitudes at which the residual rounds (the
    operands of the inertia term, 4/dt^2 M times the new and the predicted displacements, and (lambda + 2 mu)
    int |grad N|, the scale at which the Green–Lagrange strain rounds), whichever is larger; at most 30 solves, else
    SolidConvergenceError names the step).
    youngs_modulus (Pa) > 0, poisson_ratio in (-1, 0.5), mass_density (kg/m^3) > 0: constants.
    prescribed_displacement {tag: (u_x, u_y) or callable (X, Y, t) -> (..., 2)} (m), at least one tag; the
    velocity and acceleration of a callable are taken by central differences in time of step dt/100, so the callable
    is also evaluated up to dt/50 before time[0] and after time[-1]: a callable with a jump there, or undefined
    before time[0], gives a wrong start velocity and acceleration. Make it constant before time[0]: a ramp that starts
    with zero slope then starts at rest up to the stencil's error (of order dt/100 times its acceleration), with the
    mean of the one-sided accelerations. body_force_density
    (N/m^3 per reference volume): a constant 2-vector or a callable (X, Y, t) -> (..., 2). force_per_depth: nodal
    loads (N per metre of depth) at the P2 degrees of freedom, an (N + E, 2) array or a callable t -> (N + E, 2).
    initial_displacement and initial_velocity: (N + E, 2) arrays (zero by default); the initial acceleration is the
    one in equilibrium with them."""
    for name, value in (("prescribed_displacement", prescribed_displacement), ("body_force_density", body_force_density),
                        ("force_per_depth", force_per_depth), ("initial_displacement", initial_displacement),
                        ("initial_velocity", initial_velocity), ("time", time)):
        refuse_text(name, value)
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    lam, mu = _lame(youngs_modulus, poisson_ratio)
    rho = _positive(mass_density, "mass_density")
    t, dt = _times(time)
    solid = _Solid(mesh, lam, mu)
    n2, size = solid.n2, 2 * solid.n2
    tags = _held_tags(solid, prescribed_displacement)
    held_dofs = np.array(sorted(set(np.concatenate([d for d, _v in tags]).tolist())), dtype=int)
    held = np.concatenate([held_dofs, held_dofs + n2])
    free = np.ones(size, dtype=bool)
    free[held] = False

    def held_state(tk, derivatives):
        u = np.zeros((n2, 2))
        v = np.zeros((n2, 2))
        a = np.zeros((n2, 2))
        for dofs, value in tags:
            x, y = solid.coords[dofs, 0], solid.coords[dofs, 1]
            u[dofs] = _timed_vectors(value, x, y, tk, "prescribed_displacement")
            if derivatives:
                v[dofs], a[dofs] = _time_derivatives(value, x, y, tk, 1e-2 * dt, "prescribed_displacement")
        flat = lambda z: np.concatenate([z[:, 0], z[:, 1]])                # noqa: E731
        return flat(u)[held], flat(v)[held], flat(a)[held]

    def start(value, name):
        if value is None:
            return np.zeros(size)
        arr = np.asarray(value, dtype=float)
        if arr.shape != (n2, 2) or not np.all(np.isfinite(arr)):
            raise ValueError(f"{name} must be a finite ({n2}, 2) array")
        return np.concatenate([arr[:, 0], arr[:, 1]])

    rows = np.repeat(solid.dofs, 12, axis=1).ravel()
    cols = np.tile(solid.dofs, (1, 12)).ravel()
    nn = rho * np.einsum("tq,qi,qj->tij", solid.w, solid.N, solid.N)
    Me = np.zeros((len(solid.dofs), 12, 12))
    Me[:, :6, :6] = nn
    Me[:, 6:, 6:] = nn
    M = sp.csr_matrix((Me.ravel(), (rows, cols)), (size, size)).tocsc()
    Mff, Mfh = M[free][:, free], M[free][:, held]

    def nodal(tk):
        raw = force_per_depth(tk) if callable(force_per_depth) else force_per_depth
        if isinstance(raw, str):
            refuse_text("force_per_depth", raw)
        arr = np.asarray(raw, dtype=float)
        if arr.shape != (n2, 2) or not np.all(np.isfinite(arr)):
            raise ValueError(f"force_per_depth must be a finite ({n2}, 2) array (or a callable t returning one)")
        return np.concatenate([arr[:, 0], arr[:, 1]])

    def external(tk):
        out = np.zeros(size)
        if body_force_density is not None:
            b = _timed_vectors(body_force_density, solid.points[..., 0], solid.points[..., 1], tk, "body_force_density")
            local = np.einsum("tq,qi,tqc->tic", solid.w, solid.N, b)
            out = np.bincount(solid.dofs.ravel(), weights=np.concatenate([local[..., 0], local[..., 1]], axis=1).ravel(),
                              minlength=size)
        if force_per_depth is not None:
            out = out + nodal(tk)
        return out

    def internal(x):
        """The assembled internal forces and the assembled sums of their element contributions' magnitudes."""
        Re = solid.residual(x[solid.dofs], None).ravel()
        return (np.bincount(solid.dofs.ravel(), weights=Re, minlength=size),
                np.bincount(solid.dofs.ravel(), weights=np.abs(Re), minlength=size))

    def strain_energy(x):
        L = x[solid.dofs]
        U = np.stack([L[:, :6], L[:, 6:]], axis=-1)
        E = _green_strain(np.einsum("tqid,tic->tqcd", solid.G, U))
        tr = E[..., 0, 0] + E[..., 1, 1]
        W = 0.5 * lam * tr ** 2 + mu * np.einsum("tqij,tqij->tq", E, E)
        return float(np.sum(solid.w * W))

    u = start(initial_displacement, "initial_displacement")
    v = start(initial_velocity, "initial_velocity")
    uh, vh, ah = held_state(t[0], True)
    u[held], v[held] = uh, vh
    a = np.zeros(size)
    a[held] = ah
    a[free] = splu(Mff).solve((external(t[0]) - internal(u)[0])[free] - Mfh @ ah)
    absM = abs(M)
    stiff = solid.rounding_forces()
    displacements, velocities = [u.copy()], [v.copy()]
    kinetic, strain = [0.5 * float(v @ (M @ v))], [strain_energy(u)]
    counts = []
    for step in range(1, len(t)):
        uh, vh, ah = held_state(t[step], True)
        f_ext = external(t[step])
        predictor = u + dt * v + 0.25 * dt * dt * a
        x = u + dt * v                  # Newton starts without the acceleration: u + dt v + dt^2 a / 2 is an explicit
        x[held] = uh                    # step, unstable for the stiff modes (omega dt >> 1) a large step or a point load excites
        history = []
        for _it in range(_NEWTON_MAX):
            acc = 4.0 / (dt * dt) * (x - predictor)                  # a^{n+1} of the Newmark rule
            acc[held] = ah
            fi, fi_abs = internal(x)
            R = (M @ acc + fi - f_ext)[free]
            forces = float(np.max((absM @ np.abs(acc) + fi_abs + np.abs(f_ext))[free]))
            operands = 4.0 / (dt * dt) * (np.abs(x) + np.abs(predictor))       # forming a^{n+1} rounds at this size
            rounding = _ROUNDING * float(np.max((absM @ operands + stiff)[free]))
            largest = float(np.max(np.abs(R)))
            norm = largest / max(forces, np.finfo(float).tiny)                    # normalized residual
            history.append(norm)
            if not np.isfinite(norm):
                break
            # at the rounding level only after a step, as in the static solve
            if largest <= _DYNAMIC_TOL * forces or (_it and largest <= rounding):
                break
            Je = solid.jacobian(x[solid.dofs])
            K = sp.csr_matrix((Je.ravel(), (rows, cols)), (size, size)).tocsc()
            x[free] -= splu((K[free][:, free] + 4.0 / (dt * dt) * Mff).tocsc()).solve(R)
        else:
            raise SolidConvergenceError(f"the St. Venant–Kirchhoff Newton iteration did not converge in time step {step} "
                                        f"(t = {t[step]:.6g} s, last residual {history[-1]:.3e})", history)
        if not np.isfinite(history[-1]):
            raise SolidConvergenceError(f"the St. Venant–Kirchhoff Newton iteration diverged in time step {step} "
                                        f"(t = {t[step]:.6g} s)", history)
        a_new = 4.0 / (dt * dt) * (x - predictor)
        a_new[held] = ah
        v = v + 0.5 * dt * (a + a_new)
        v[held] = vh
        u, a = x, a_new
        counts.append(len(history) - 1)
        displacements.append(u.copy())
        velocities.append(v.copy())
        kinetic.append(0.5 * float(v @ (M @ v)))
        strain.append(strain_energy(u))
    D, V = np.array(displacements), np.array(velocities)
    return StVenantKirchhoffDynamic2DResult(
        mesh=mesh, edges=readonly_copy(solid.space.edges), time=readonly_copy(t),
        displacement=readonly_copy(np.stack([D[:, :n2], D[:, n2:]], axis=-1)),
        velocity=readonly_copy(np.stack([V[:, :n2], V[:, n2:]], axis=-1)),
        kinetic_energy=readonly_copy(np.array(kinetic)), strain_energy=readonly_copy(np.array(strain)),
        newton_iterations=tuple(counts))


# ============================================================================= fluid forces

def _fluid_element_residual(mesh, velocity, pressure, edges, rho, mu, weight, advecting=None, rate=None):
    """Assembled momentum residual (N + E, 2) of a flow solution tested with w = weight (N + E,) per component;
    with ``advecting`` (N + E, 2) the convecting velocity (u - w on a moving mesh, else u) and with ``rate``
    (N + E, 2) the discrete time derivative of the nodal velocities (the inertia term of a transient step)."""
    space = _p2.space(mesh)
    n = len(mesh.nodes)
    own = {tuple(e): n + k for k, e in enumerate(np.asarray(edges).tolist())}
    remap = np.arange(space.size)
    for k, e in enumerate(space.edges.tolist()):
        remap[n + k] = own[tuple(e)]
    cells = remap[space.cells]                                               # dofs in the result's numbering
    grad, area, _b, _w, _p = _p2.affine_geometry(mesh)
    bary, weights = _RULE
    G = _p2.basis_gradients(grad, bary)
    N = _p2.basis(bary)
    W = area[:, None] * weights[None, :]
    U = velocity[cells]                                                     # (T, 6, 2)
    u = np.einsum("qi,tic->tqc", N, U)
    gu = np.einsum("tqid,tic->tqcd", G, U)
    p = np.einsum("qa,ta->tq", bary, pressure[np.asarray(mesh.triangles)])
    a = u if advecting is None else np.einsum("qi,tic->tqc", N, np.asarray(advecting)[cells])
    conv = np.einsum("tqd,tqcd->tqc", a, gu)
    if rate is not None:
        conv = conv + np.einsum("qi,tic->tqc", N, np.asarray(rate)[cells])
    sym = gu + np.swapaxes(gu, -1, -2)
    Re = (np.einsum("tq,qi,tqc->tic", W * rho, N, conv) + np.einsum("tq,tqcd,tqid->tic", W * mu, sym, G)
          - np.einsum("tq,tq,tqic->tic", W, p, G))
    out = np.zeros((space.size, 2))
    np.add.at(out, cells, Re * weight[cells][..., None])
    return out, cells


def _tag_dofs(mesh, edges, tags):
    n = len(mesh.nodes)
    own = {tuple(e): n + k for k, e in enumerate(np.asarray(edges).tolist())}
    on = np.zeros(n + len(edges), dtype=bool)
    for tag in tags:
        if tag not in mesh.boundary_edges:
            raise ValueError(f"tag {tag!r} is not a tag of mesh.boundary_edges")
        e = np.sort(np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2), axis=1)
        on[e.ravel()] = True
        on[[own[tuple(x)] for x in e.tolist()]] = True
    return on


def fluid_boundary_force(result, tags, *, mass_density, dynamic_viscosity):
    """The force (F_x, F_y) in N per metre that the fluid of a ``galerkin.navier_stokes`` result exerts on the
    boundary ``tags`` (a tag or a sequence), from the discrete momentum residual tested with w = e on their degrees
    of freedom (consistent with the discrete solution). The residual has no body-force term: for a flow driven by
    ``body_force_density`` the result leaves out the body force's share on those degrees of freedom."""
    if isinstance(tags, str):
        tags = (tags,)
    rho = _positive(mass_density, "mass_density")
    mu = _positive(dynamic_viscosity, "dynamic_viscosity")
    on = _tag_dofs(result.mesh, result.edges, tags)
    R, _cells = _fluid_element_residual(result.mesh, np.asarray(result.velocity), np.asarray(result.pressure),
                                        result.edges, rho, mu, on.astype(float))
    return -R[on].sum(axis=0)


def fluid_boundary_force_history(result, tags, *, mass_density, dynamic_viscosity):
    """The forces (S, 2) in N per metre that the fluid of a ``galerkin.transient_navier_stokes`` result exerts on
    the boundary ``tags`` at time[1:], each from the discrete momentum residual of its time step tested with w = e
    on their degrees of freedom: the steady terms on the step's mesh (moved, if the result has node positions, with
    the convecting velocity u - w) plus the inertia rho D_t u of the scheme (backward Euler in the first step, BDF2
    after). The residual has no body-force term: for a flow driven by ``body_force_density`` the forces leave out the
    body force's share on those degrees of freedom."""
    if isinstance(tags, str):
        tags = (tags,)
    rho = _positive(mass_density, "mass_density")
    mu = _positive(dynamic_viscosity, "dynamic_viscosity")
    t = np.asarray(result.time)
    dt = float(t[1] - t[0])
    U = np.asarray(result.velocity)
    positions = getattr(result, "node_coordinates", None)
    base = result.mesh
    on = _tag_dofs(base, result.edges, tags)
    edges = np.asarray(result.edges)
    out = np.zeros((len(t) - 1, 2))
    for k in range(1, len(t)):
        if positions is None:
            mesh, adv = base, None
        else:
            mesh = Mesh(np.asarray(positions[k]), base.triangles, base.boundary, base.boundary_edges)
            w = np.asarray(result.mesh_velocity[k])
            w2 = np.concatenate([w, 0.5 * (w[edges[:, 0]] + w[edges[:, 1]])])
            adv = U[k] - w2
        rate = (U[k] - U[k - 1]) / dt if k == 1 else (1.5 * U[k] - 2.0 * U[k - 1] + 0.5 * U[k - 2]) / dt
        R, _cells = _fluid_element_residual(mesh, U[k], np.asarray(result.pressure[k - 1]), edges, rho, mu,
                                            on.astype(float), advecting=adv, rate=rate)
        out[k - 1] = -R[on].sum(axis=0)
    return out


# ============================================================================= mesh motion

def _extend(mesh, fixed_nodes, fixed_values, weighting):
    """The displacement (N, 2) of a P1 Laplace extension with element stiffness 1/area ("area") or 1 ("uniform")."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    tri = np.asarray(mesh.triangles)
    p = nodes[tri]
    d1, d2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    area = 0.5 * np.abs(d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0])
    grad, _a, _b, _w, _pp = _p2.affine_geometry(mesh)
    k = np.einsum("tad,tbd->tab", grad, grad) * area[:, None, None]
    if weighting == "area":
        k = k / area[:, None, None]
    K = sp.csr_matrix((k.ravel(), (np.repeat(tri, 3, axis=1).ravel(), np.tile(tri, (1, 3)).ravel())),
                      (len(nodes), len(nodes)))
    free = np.ones(len(nodes), dtype=bool)
    free[fixed_nodes] = False
    out = np.zeros((len(nodes), 2))
    out[fixed_nodes] = fixed_values
    if np.any(free):
        rhs = -K[free][:, ~free] @ out[~free]
        out[free] = splu(K[free][:, free].tocsc()).solve(rhs)
    return out


# ============================================================================= the coupled problem

@dataclass(frozen=True, eq=False)
class SteadyFsi2DResult(ResultSurface):
    """A steady fluid–structure equilibrium, per metre of depth.

    flow: the ``galerkin.navier_stokes`` result on the deformed fluid mesh; solid: the
    :class:`StVenantKirchhoff2DResult` on the solid region (reference configuration); fluid_node_map and
    solid_node_map: the parent node of each submesh node; interface_force (N + E, 2) N/m: the force of the fluid on
    the solid at its P2 degrees of freedom; coupling_history: the relative interface changes of the iterations."""
    flow: object
    solid: StVenantKirchhoff2DResult
    fluid_node_map: np.ndarray
    solid_node_map: np.ndarray
    interface_force: np.ndarray
    coupling_history: tuple

    UNITS = MappingProxyType({"interface_force": "N/m", "coupling_history": "1"})


def solve_fsi_steady_2d(mesh, *, mass_density, dynamic_viscosity, prescribed_velocity, youngs_modulus,
                        poisson_ratio, prescribed_displacement, fluid_region="fluid", solid_region="solid",
                        relative_tolerance=1e-8, iteration_limit=50, mesh_stiffness="area"):
    """Steady fluid–structure interaction; returns a :class:`SteadyFsi2DResult`.

    mesh: a ``galerkin.mesh.Mesh`` with the regions ``fluid_region`` and ``solid_region`` sharing nodes on their
    interface. mass_density (kg/m^3) and dynamic_viscosity (Pa s) of the fluid; prescribed_velocity {tag: value}
    for the fluid as in ``galerkin.navier_stokes`` (the interface is no-slip; other fluid boundaries without data
    are stress free). youngs_modulus, poisson_ratio and prescribed_displacement {tag: value} of the solid
    (St. Venant–Kirchhoff, plane strain). relative_tolerance: the coupling stops when the change of the interface
    displacement is at most this fraction of its size. mesh_stiffness "area" (the extension's element stiffness
    1/area) or "uniform"."""
    for name, value in (("prescribed_velocity", prescribed_velocity), ("prescribed_displacement", prescribed_displacement)):
        refuse_text(name, value)
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    rho = _positive(mass_density, "mass_density")
    mu = _positive(dynamic_viscosity, "dynamic_viscosity")
    _lame(youngs_modulus, poisson_ratio)
    if isinstance(iteration_limit, str):
        refuse_text("iteration_limit", iteration_limit)
    if isinstance(iteration_limit, bool) or not isinstance(iteration_limit, (int, np.integer)) or iteration_limit < 1:
        raise ValueError("iteration_limit must be an integer >= 1")
    tolerance = _positive(relative_tolerance, "relative_tolerance")
    if mesh_stiffness not in ("area", "uniform"):
        raise ValueError('mesh_stiffness must be "area" or "uniform"')
    if not isinstance(prescribed_velocity, Mapping):
        raise ValueError("prescribed_velocity must map boundary tags to velocities (m/s)")
    fluid, fmap = region_submesh(mesh, fluid_region)
    solid, smap = region_submesh(mesh, solid_region)
    if "interface" not in fluid.boundary_edges:
        raise ValueError(f"the regions {fluid_region!r} and {solid_region!r} share no interface edges")
    solid_space = _p2.space(solid)
    # interface correspondence: parent node -> fluid node, solid node
    f_of = {int(g): k for k, g in enumerate(fmap.tolist())}
    s_of = {int(g): k for k, g in enumerate(smap.tolist())}
    iface_f = np.unique(fluid.boundary_edges["interface"])
    iface_s = np.array([s_of[int(fmap[k])] for k in iface_f.tolist()], dtype=int)
    fixed_f = np.unique(np.concatenate([np.asarray(e).ravel() for t, e in fluid.boundary_edges.items()]))
    other_f = np.setdiff1d(fixed_f, iface_f)
    velocity_bc = dict(prescribed_velocity)
    velocity_bc["interface"] = (0.0, 0.0)
    disp_s = np.zeros((solid_space.size, 2))
    history, flow, prev_r, omega, iface_force = [], None, None, 0.5, None
    fluid_nodes0 = np.asarray(fluid.nodes, dtype=float)
    for it in range(iteration_limit + 1):
        d_iface = disp_s[iface_s]
        motion = _extend(fluid, np.concatenate([other_f, iface_f]),
                         np.concatenate([np.zeros((len(other_f), 2)), d_iface]), mesh_stiffness)
        moved = Mesh(fluid_nodes0 + motion, np.asarray(fluid.triangles), fluid.boundary, fluid.boundary_edges)
        flow = solve_navier_stokes(moved, mass_density=rho, dynamic_viscosity=mu, prescribed_velocity=velocity_bc,
                                   initial_velocity=None if flow is None else np.asarray(flow.velocity))
        on = _tag_dofs(flow.mesh, flow.edges, ("interface",))
        R, _c = _fluid_element_residual(flow.mesh, np.asarray(flow.velocity), np.asarray(flow.pressure), flow.edges,
                                        rho, mu, on.astype(float))
        force_f = -R                                                         # on the body, fluid P2 numbering
        # to solid P2 dofs
        n_f = len(fluid.nodes)
        f_edge = {tuple(e): n_f + k for k, e in enumerate(np.asarray(flow.edges).tolist())}
        nodal = np.zeros((solid_space.size, 2))
        for kf, ks in zip(iface_f.tolist(), iface_s.tolist()):
            nodal[ks] = force_f[kf]
        for a, b in np.sort(np.asarray(fluid.boundary_edges["interface"]), axis=1).tolist():
            sa, sb = s_of[int(fmap[a])], s_of[int(fmap[b])]
            nodal[solid_space.edge_dof[(min(sa, sb), max(sa, sb))]] = force_f[f_edge[(a, b)]]
        iface_force = nodal
        sres = solve_st_venant_kirchhoff_2d(solid, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                                            prescribed_displacement=prescribed_displacement, force_per_depth=nodal,
                                            initial_displacement=disp_s)
        new = np.asarray(sres.displacement)
        r = (new - disp_s)[iface_s].ravel()
        size_ = max(float(np.linalg.norm(new[iface_s])), np.finfo(float).tiny)
        change = float(np.linalg.norm(r)) / size_
        history.append(change)
        if change <= tolerance:
            disp_s = new
            break
        if it == iteration_limit:
            raise FsiConvergenceError(f"the coupling did not converge in {iteration_limit} iterations "
                                      f"(last change {change:.3e})", history)
        if prev_r is not None:
            dr = r - prev_r
            denom = float(dr @ dr)
            if denom > 0:
                omega = -omega * float(prev_r @ dr) / denom
        prev_r = r
        disp_s = disp_s + omega * (new - disp_s)
    solid_out = StVenantKirchhoff2DResult(mesh=solid, edges=readonly_copy(solid_space.edges),
                                          displacement=readonly_copy(disp_s),
                                          residual_history=sres.residual_history, load_steps=sres.load_steps)
    return SteadyFsi2DResult(flow=flow, solid=solid_out, fluid_node_map=readonly_copy(fmap),
                             solid_node_map=readonly_copy(smap), interface_force=readonly_copy(iface_force),
                             coupling_history=tuple(history))
