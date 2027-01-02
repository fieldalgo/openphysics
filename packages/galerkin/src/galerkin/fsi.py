# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady 2D fluid–structure interaction and a plane-strain St. Venant–Kirchhoff solid (per metre of depth, SI).

``solve_st_venant_kirchhoff_2d`` solves large-deformation plane-strain elasticity in the total Lagrangian form on
straight-sided P2 triangles: div P(F) + b = 0 in the reference configuration, P = F S,
S = lambda tr(E) I + 2 mu E, E = (F^T F - I)/2, F = I + grad u. Newton's method with the exact element tangent
in closed form, with load stepping when a step fails.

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
import warnings

import numpy as np
import scipy.sparse as sp
from .core.solve import arpack_inverse, splu

from . import _fsi_energy as _energy
from . import _fsi_time_step as _time_step
from . import _p2_geometry as _p2
from ._fsi_energy import (ENERGY_DRIVEN_STEPS, ENERGY_EXCESS, ENERGY_EXCESS_DRIVEN,  # noqa: F401  (the shared check)
                          EnergyBalanceWarning)
from . import _pressure_error
from . import _stokes_common as _stokes
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from ._p2_recovery import elastic_product, fluid_shares, green_strain, recovery_shares
from ._rigid_parts import free_motions_2d, separate_parts_2d, where_2d
from .core.checks import readonly_copy, uniform_step
from .core.quadrature import triangle_symmetric_rule
from .mesh import Mesh, refuse_untagged
from .navier_stokes import NavierStokesConvergenceError, solve_navier_stokes

__all__ = ["SolidConvergenceError", "FsiConvergenceError", "FsiMeshWarning", "StVenantKirchhoff2DResult", "SteadyFsi2DResult",
           "StVenantKirchhoffDynamic2DResult", "solve_st_venant_kirchhoff_2d", "solve_st_venant_kirchhoff_dynamic_2d",
           "solve_fsi_steady_2d", "fluid_boundary_force", "fluid_boundary_force_history", "region_submesh",
           "TransientFsi2DResult", "solve_transient_fsi_2d", "EnergyBalanceWarning", "check_time_step_2d",
           "interface_peak_2d", "solid_first_period_2d"]

_NEWTON_TOL = 1e-10                 # the solid residual relative to the load
_NEWTON_MAX = 30
_STATIC_ROUNDING = 16 * np.finfo(float).eps   # times the norm of _Solid.rounding_forces: the static residual's floor
_DYNAMIC_TOL = 1e-10                # a dynamic step's residual relative to its force magnitudes
_ROUNDING = 1e3 * np.finfo(float).eps   # times the magnitudes at which a dynamic step's residual rounds
_RULE = triangle_symmetric_rule(6)
#: above these a steady solve warns of its mesh (chosen on 150 documents, judged on 200 others)
_SOLID_SHARE = 0.02
_FLUID_PRODUCT = 0.35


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


class FsiMeshWarning(UserWarning):
    """The mesh of a steady solve looks too coarse: ``part`` is "solid" or "fluid", ``measured`` what was found and
    ``limit`` the value above which it is told."""

    def __init__(self, message, part=None, measured=None, limit=None):
        super().__init__(message)
        self.part, self.measured, self.limit = part, measured, limit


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
    if "interface" in mesh.boundary_edges or "interface" in mesh.boundary:
        raise ValueError('the boundary tag "interface" is reserved for the edges between regions, which region_submesh '
                         "tags itself; rename the mesh's own \"interface\" tag")
    refuse_untagged(mesh.regions)                          # they would be left out and the rim of the hole taken for the interface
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


def _only_two_regions(mesh, fluid_region, solid_region):
    """Refuse triangles of any region other than the fluid and the solid: the coupling treats every edge the fluid
    shares with another region as its interface with the solid."""
    if mesh.regions is None or mesh.region_names is None:
        return
    names = [mesh.region_names[k] for k in np.unique(np.asarray(mesh.regions)).tolist()]
    extra = [n for n in names if n not in (fluid_region, solid_region)]
    if extra:
        raise ValueError(f"the mesh has triangles of regions {extra} besides the fluid {fluid_region!r} and the solid "
                         f"{solid_region!r}; the coupling takes two regions: merge or remove the others")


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
        # w grad N_i as one row per shape function, (T, 6, 2 Q): products over the points and directions at once
        self.weighted = (self.w[..., None, None] * self.G).transpose(0, 2, 1, 3).reshape(len(self.w), 6, -1)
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
        """The element tangents (T, 12, 12), d residual / d L, in closed form.

        With B_i = F grad N_i, the derivative of int P : grad v by u_jd in the row of v_ic is int
        (grad N_i . S grad N_j) d_cd + lam B_ic B_jd + mu ((F F^T)_cd grad N_i . grad N_j + B_jc B_id)."""
        U = np.stack([L[:, :6], L[:, 6:]], axis=-1)                         # (T, 6, 2)
        H = U.transpose(0, 2, 1)[:, None] @ self.G                          # (T, Q, 2, 2), du_c/dX_d
        E = _green_strain(H)
        S = self.lam * (E[..., 0, 0] + E[..., 1, 1])[..., None, None] * np.eye(2) + 2 * self.mu * E
        F = H + np.eye(2)
        B = self.G @ F.swapaxes(-1, -2)                                     # (T, Q, 6, 2)
        FF = F @ F.swapaxes(-1, -2)
        count = len(self.w)

        def integral(weights):
            """int grad N_i . weights grad N_j, ``weights`` a number or a symmetric (2, 2) at each point."""
            return self.weighted @ (self.G @ weights if weights.ndim == 4 else weights[..., None, None] * self.G
                                    ).transpose(0, 1, 3, 2).reshape(count, -1, 6)
        geometric = integral(S)
        sides = (self.w[..., None] * B[..., 0]).transpose(0, 2, 1), (self.w[..., None] * B[..., 1]).transpose(0, 2, 1)
        J = np.empty((count, 12, 12))
        for c in range(2):
            for d in range(c, 2):
                block = self.mu * integral(FF[..., c, d])
                block += self.lam * (sides[c] @ B[..., d]) + self.mu * (sides[d] @ B[..., c])
                if c == d:
                    block += geometric
                J[:, 6 * c:6 * c + 6, 6 * d:6 * d + 6] = block
        J[:, 6:, :6] = J[:, :6, 6:].transpose(0, 2, 1)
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


def _refuse_separate_parts(mesh, prescribed):
    """Every separate part of the mesh needs a held edge: two of its nodes then hold it against rigid motion."""
    triangles = np.asarray(mesh.triangles)
    part = separate_parts_2d(triangles, len(mesh.nodes))
    held = np.unique(np.concatenate([np.asarray(mesh.boundary_edges[tag], dtype=int).ravel() for tag in prescribed]))
    loose = np.setdiff1d(part, part[np.isin(triangles, held).any(axis=1)])
    if len(loose):
        if not part.any():
            raise ValueError("prescribed_displacement holds no edge of the mesh, which could be anywhere; hold a tagged edge")
        x, y = mesh.nodes[np.unique(triangles[part == loose[0]])].mean(axis=0)
        raise ValueError(f"prescribed_displacement holds no edge of {len(loose)} separate part{'s' if len(loose) > 1 else ''} "
                         f"of the mesh (one about x = {x:.6g} m, y = {y:.6g} m), which could be anywhere; hold a "
                         "tagged edge of every separate part")


def _hanging_parts(mesh, prescribed, some_load_carried):
    """Words on the parts that hang on the rest at a point, for a solve that did not converge; "" without one.

    The undeformed body does not resist their turning. A load that pulls straight on the point can hold them, so they are
    not refused beforehand."""
    triangles = np.asarray(mesh.triangles)
    held = np.unique(np.concatenate([np.asarray(mesh.boundary_edges[tag], dtype=int).ravel() for tag in prescribed]))
    owner = np.empty(len(mesh.nodes), dtype=int)
    owner[triangles] = np.arange(len(triangles))[:, None]
    both = np.repeat(held, 2)
    free, moving = free_motions_2d(mesh.nodes, triangles, separate_parts_2d(triangles, len(mesh.nodes)),
                                   (mesh.nodes[both], np.tile([0, 1], len(held)), owner[both]))
    if not free:
        return ""
    count = sum(free.values())
    either = " The load may be too large: a part of it was carried. Or:" if some_load_carried else ""
    return (f".{either} The supports leave {count} free motion{'s' if count > 1 else ''} of parts that meet the rest only at a point, one of "
            f"{where_2d(mesh, moving, 'the part')}: join it to the rest by an edge, hold a tagged edge of it, or start from an "
            "initial_displacement whose stress holds it")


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
    _refuse_separate_parts(mesh, prescribed_displacement)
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
            try:
                trial[free] -= splu(Kff.tocsc()).solve(R[free])
            except RuntimeError as exc:                                  # exactly singular
                hanging = _hanging_parts(mesh, prescribed_displacement, increments > 0)
                if not hanging:
                    raise
                raise SolidConvergenceError(f"the St. Venant–Kirchhoff tangent is singular ({exc}){hanging}", history) from exc
        if ok:
            x, done = trial, target
            increments += 1
            continue
        halvings += 1
        if halvings > 8:
            raise SolidConvergenceError("the St. Venant–Kirchhoff Newton iteration did not converge "
                                        f"(load factor {target:.4g}, last residual {history[-1]:.3e})"
                                        + _hanging_parts(mesh, prescribed_displacement, increments > 0), history)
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
def _generalized_alpha(spectral_radius):
    """(alpha_m, alpha_f, gamma, beta) of generalized-alpha for the high-frequency spectral radius rho_inf
    (Chung and Hulbert 1993): second order, and the least dissipation at low frequency for that rho_inf."""
    r = float(spectral_radius)
    am, af = (2.0 * r - 1.0) / (r + 1.0), r / (r + 1.0)
    gamma = 0.5 - am + af
    return am, af, gamma, 0.25 * (1.0 - am + af) ** 2


def _flag(value, name):
    if not isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{name} must be True or False")
    return bool(value)


def _spectral_radius(value):
    if value is None:
        return None
    if isinstance(value, str):
        refuse_text("spectral_radius", value)
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise ValueError("spectral_radius must be None (Newmark's average acceleration) or a number in [0, 1]")
    r = float(value)
    if not np.isfinite(r) or r < 0.0 or r > 1.0:
        raise ValueError("spectral_radius must be None (Newmark's average acceleration) or a number in [0, 1]")
    return r


class _Newmark:
    """The St. Venant–Kirchhoff Newmark (average acceleration) step with its state u, v, a kept between steps.
    ``trial`` solves one step without changing the state; ``accept`` commits a trial. The public dynamic solver and the
    transient coupling both step through it."""

    def __init__(self, mesh, lam, mu, rho, dt, prescribed_displacement, body_force_density, t0, initial_displacement,
                 initial_velocity, nodal_load=None, spectral_radius=None):
        self.solid = solid = _Solid(mesh, lam, mu)
        self.lam, self.mu, self.rho, self.dt = lam, mu, rho, dt
        self.n2 = n2 = solid.n2
        self.size = size = 2 * n2
        self.tags = _held_tags(solid, prescribed_displacement)
        held_dofs = np.array(sorted(set(np.concatenate([d for d, _v in self.tags]).tolist())), dtype=int)
        self.held_dofs = held_dofs
        self.held = held = np.concatenate([held_dofs, held_dofs + n2])
        free = np.ones(size, dtype=bool)
        free[held] = False
        self.free = free
        self.body_force_density = body_force_density
        self.nodal_load = nodal_load
        self.rows = np.repeat(solid.dofs, 12, axis=1).ravel()
        self.cols = np.tile(solid.dofs, (1, 12)).ravel()
        nn = rho * np.einsum("tq,qi,qj->tij", solid.w, solid.N, solid.N)
        Me = np.zeros((len(solid.dofs), 12, 12))
        Me[:, :6, :6] = nn
        Me[:, 6:, 6:] = nn
        self.M = M = sp.csr_matrix((Me.ravel(), (self.rows, self.cols)), (size, size)).tocsc()
        self.Mff, self.Mfh = M[free][:, free], M[free][:, held]
        self.absM = abs(M)
        self.stiff = solid.rounding_forces()
        u = self._start(initial_displacement, "initial_displacement")
        v = self._start(initial_velocity, "initial_velocity")
        uh, vh, ah = self.held_state(t0)
        u[held], v[held] = uh, vh
        a = np.zeros(size)
        a[held] = ah
        f0 = self.external(t0, None if nodal_load is None else self.nodal_at(t0))
        a[free] = splu(self.Mff).solve((f0 - self.internal(u)[0])[free] - self.Mfh @ ah)
        self.u, self.v, self.a, self.t = u, v, a, t0
        self.alpha = None if spectral_radius is None else _generalized_alpha(spectral_radius)
        self.f_prev = f0                # the external forces of the committed state (generalized-alpha mixes them)

    def _start(self, value, name):
        if value is None:
            return np.zeros(self.size)
        arr = np.asarray(value, dtype=float)
        if arr.shape != (self.n2, 2) or not np.all(np.isfinite(arr)):
            raise ValueError(f"{name} must be a finite ({self.n2}, 2) array")
        return np.concatenate([arr[:, 0], arr[:, 1]])

    def held_state(self, tk):
        n2, solid = self.n2, self.solid
        u = np.zeros((n2, 2))
        v = np.zeros((n2, 2))
        a = np.zeros((n2, 2))
        for dofs, value in self.tags:
            x, y = solid.coords[dofs, 0], solid.coords[dofs, 1]
            u[dofs] = _timed_vectors(value, x, y, tk, "prescribed_displacement")
            v[dofs], a[dofs] = _time_derivatives(value, x, y, tk, 1e-2 * self.dt, "prescribed_displacement")
        flat = lambda z: np.concatenate([z[:, 0], z[:, 1]])                # noqa: E731
        return flat(u)[self.held], flat(v)[self.held], flat(a)[self.held]

    def nodal_at(self, tk):
        raw = self.nodal_load(tk)
        if isinstance(raw, str):
            refuse_text("force_per_depth", raw)
        arr = np.asarray(raw, dtype=float)
        if arr.shape != (self.n2, 2) or not np.all(np.isfinite(arr)):
            raise ValueError(f"force_per_depth must be a finite ({self.n2}, 2) array (or a callable t returning one)")
        return arr

    def external(self, tk, nodal):
        """Assembled external forces at time tk: the body force plus nodal loads (N + E, 2) or None."""
        solid, size = self.solid, self.size
        out = np.zeros(size)
        if self.body_force_density is not None:
            b = _timed_vectors(self.body_force_density, solid.points[..., 0], solid.points[..., 1], tk,
                               "body_force_density")
            local = np.einsum("tq,qi,tqc->tic", solid.w, solid.N, b)
            out = np.bincount(solid.dofs.ravel(), weights=np.concatenate([local[..., 0], local[..., 1]], axis=1).ravel(),
                              minlength=size)
        if nodal is not None:
            arr = np.asarray(nodal, dtype=float)
            out = out + np.concatenate([arr[:, 0], arr[:, 1]])
        return out

    def internal(self, x):
        """The assembled internal forces and the assembled sums of their element contributions' magnitudes."""
        solid = self.solid
        Re = solid.residual(x[solid.dofs], None).ravel()
        return (np.bincount(solid.dofs.ravel(), weights=Re, minlength=self.size),
                np.bincount(solid.dofs.ravel(), weights=np.abs(Re), minlength=self.size))

    def strain_energy(self, x):
        solid = self.solid
        L = x[solid.dofs]
        U = np.stack([L[:, :6], L[:, 6:]], axis=-1)
        E = _green_strain(np.einsum("tqid,tic->tqcd", solid.G, U))
        tr = E[..., 0, 0] + E[..., 1, 1]
        W = 0.5 * self.lam * tr ** 2 + self.mu * np.einsum("tqij,tqij->tq", E, E)
        return float(np.sum(solid.w * W))

    def kinetic(self, v):
        return 0.5 * float(v @ (self.M @ v))

    def trial(self, t_new, nodal, step):
        """One Newmark step from the committed state to t_new with nodal loads (N + E, 2) or None; returns the new
        state without committing it. With a spectral radius, a generalized-alpha step instead."""
        if self.alpha is not None:
            return self._trial_alpha(t_new, nodal, step)
        dt, M, held, free, solid = self.dt, self.M, self.held, self.free, self.solid
        u, v, a = self.u, self.v, self.a
        uh, vh, ah = self.held_state(t_new)
        f_ext = self.external(t_new, nodal)
        predictor = u + dt * v + 0.25 * dt * dt * a
        x = u + dt * v                  # Newton starts without the acceleration: u + dt v + dt^2 a / 2 is an explicit
        x[held] = uh                    # step, unstable for the stiff modes (omega dt >> 1) a large step or a point load excites
        history = []
        for _it in range(_NEWTON_MAX):
            acc = 4.0 / (dt * dt) * (x - predictor)                  # a^{n+1} of the Newmark rule
            acc[held] = ah
            fi, fi_abs = self.internal(x)
            R = (M @ acc + fi - f_ext)[free]
            forces = float(np.max((self.absM @ np.abs(acc) + fi_abs + np.abs(f_ext))[free]))
            operands = 4.0 / (dt * dt) * (np.abs(x) + np.abs(predictor))       # forming a^{n+1} rounds at this size
            rounding = _ROUNDING * float(np.max((self.absM @ operands + self.stiff)[free]))
            largest = float(np.max(np.abs(R)))
            norm = largest / max(forces, np.finfo(float).tiny)                    # normalized residual
            history.append(norm)
            if not np.isfinite(norm):
                break
            # the rounding floor applies only after one Newton update: a small load whose residual at the start guess
            # is already below it would otherwise be accepted unsolved, and the solid would not move at all
            if largest <= _DYNAMIC_TOL * forces or (_it > 0 and largest <= rounding):
                break
            Je = solid.jacobian(x[solid.dofs])
            K = sp.csr_matrix((Je.ravel(), (self.rows, self.cols)), (self.size, self.size)).tocsc()
            x[free] -= splu((K[free][:, free] + 4.0 / (dt * dt) * self.Mff).tocsc()).solve(R)
        else:
            raise SolidConvergenceError(f"the St. Venant–Kirchhoff Newton iteration did not converge in time step {step} "
                                        f"(t = {t_new:.6g} s, last residual {history[-1]:.3e})", history)
        if not np.isfinite(history[-1]):
            raise SolidConvergenceError(f"the St. Venant–Kirchhoff Newton iteration diverged in time step {step} "
                                        f"(t = {t_new:.6g} s)", history)
        a_new = 4.0 / (dt * dt) * (x - predictor)
        a_new[held] = ah
        v_new = v + 0.5 * dt * (a + a_new)
        v_new[held] = vh
        return {"u": x, "v": v_new, "a": a_new, "t": t_new, "newton": len(history) - 1}

    def accept(self, state):
        self.u, self.v, self.a, self.t = state["u"], state["v"], state["a"], state["t"]
        if "f_ext" in state:
            self.f_prev = state["f_ext"]

    def _trial_alpha(self, t_new, nodal, step):
        """One generalized-alpha step (Chung and Hulbert 1993): M a_(n+1-am) + f_int(u_(n+1-af)) = f_ext mixed
        (1 - af) f^(n+1) + af f^n, with x_(n+1-a) = (1 - a) x_(n+1) + a x_n and Newmark's update in beta, gamma."""
        am, af, gamma, beta = self.alpha
        dt, M, held, free, solid = self.dt, self.M, self.held, self.free, self.solid
        u, v, a = self.u, self.v, self.a
        uh, vh, ah = self.held_state(t_new)
        # the mixed inertia term stands for the acceleration at the force level t_(n+1-af): the prescribed degrees of
        # freedom take theirs there (mixing the exact accelerations of t_n and t_(n+1) with am would be first order)
        ah_mid = self.held_state(t_new - af * dt)[2]
        f_new = self.external(t_new, nodal)
        f_mix = (1.0 - af) * f_new + af * self.f_prev
        predictor = u + dt * v + (0.5 - beta) * dt * dt * a
        c = 1.0 / (beta * dt * dt)
        x = u + dt * v
        x[held] = uh
        history = []
        for _it in range(_NEWTON_MAX):
            acc = c * (x - predictor)
            mixed = (1.0 - am) * acc + am * a
            mixed[held] = ah_mid
            xm = (1.0 - af) * x + af * u
            fi, fi_abs = self.internal(xm)
            R = (M @ mixed + fi - f_mix)[free]
            forces = float(np.max((self.absM @ np.abs(mixed) + fi_abs + np.abs(f_mix))[free]))
            operands = (1.0 - am) * c * (np.abs(x) + np.abs(predictor)) + abs(am) * np.abs(a)
            rounding = _ROUNDING * float(np.max((self.absM @ operands + self.stiff)[free]))
            largest = float(np.max(np.abs(R)))
            norm = largest / max(forces, np.finfo(float).tiny)
            history.append(norm)
            if not np.isfinite(norm):
                break
            # the rounding floor applies only after one Newton update: a small load whose residual at the start guess
            # is already below it would otherwise be accepted unsolved, and the solid would not move at all
            if largest <= _DYNAMIC_TOL * forces or (_it > 0 and largest <= rounding):
                break
            Je = solid.jacobian(xm[solid.dofs])
            K = sp.csr_matrix((Je.ravel(), (self.rows, self.cols)), (self.size, self.size)).tocsc()
            x[free] -= splu(((1.0 - af) * K[free][:, free] + (1.0 - am) * c * self.Mff).tocsc()).solve(R)
        else:
            raise SolidConvergenceError(f"the St. Venant–Kirchhoff Newton iteration did not converge in time step {step} "
                                        f"(t = {t_new:.6g} s, last residual {history[-1]:.3e})", history)
        if not np.isfinite(history[-1]):
            raise SolidConvergenceError(f"the St. Venant–Kirchhoff Newton iteration diverged in time step {step} "
                                        f"(t = {t_new:.6g} s)", history)
        a_new = c * (x - predictor)
        a_new[held] = ah
        v_new = v + dt * ((1.0 - gamma) * a + gamma * a_new)
        v_new[held] = vh
        return {"u": x, "v": v_new, "a": a_new, "t": t_new, "newton": len(history) - 1, "f_ext": f_new}

    def displacement(self, x):
        return np.stack([x[:self.n2], x[self.n2:]], axis=-1)


def solid_first_period_2d(mesh, *, youngs_modulus, poisson_ratio, solid_mass_density, prescribed_displacement,
                          solid_region="solid"):
    """The first natural period (s) of the solid region alone, without fluid: the lowest eigenvalue of its P2
    stiffness at rest and its consistent mass, the tags of ``prescribed_displacement`` held and the interface free.
    None when it cannot be found (no held degrees of freedom, or the eigensolver fails). The fluid's added mass only
    makes the coupled period longer."""
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("solid_mass_density", solid_mass_density),
                        ("prescribed_displacement", prescribed_displacement)):
        refuse_text(name, value)
    try:
        return _solid_first_period_2d(mesh, youngs_modulus, poisson_ratio, solid_mass_density, prescribed_displacement,
                                      solid_region)
    except Exception:                                      # noqa: BLE001 — the check then says nothing of ringing
        return None


def _solid_first_period_2d(mesh, youngs_modulus, poisson_ratio, solid_mass_density, prescribed_displacement,
                           solid_region):
    from scipy.sparse.linalg import eigsh
    from .core.eigen import arpack_search
    part, _map = region_submesh(mesh, solid_region)
    lam, mu = _lame(youngs_modulus, poisson_ratio)
    rho = _positive(solid_mass_density, "solid_mass_density")
    solid = _Solid(part, lam, mu)
    size = 2 * solid.n2
    rows = np.repeat(solid.dofs, 12, axis=1).ravel()
    cols = np.tile(solid.dofs, (1, 12)).ravel()
    stiffness = sp.csr_matrix((solid.jacobian(np.zeros((len(solid.dofs), 12))).ravel(), (rows, cols)), (size, size))
    nn = rho * np.einsum("tq,qi,qj->tij", solid.w, solid.N, solid.N)
    Me = np.zeros((len(solid.dofs), 12, 12))
    Me[:, :6, :6] = nn
    Me[:, 6:, 6:] = nn
    mass = sp.csr_matrix((Me.ravel(), (rows, cols)), (size, size))
    held = np.array(sorted(set(np.concatenate([d for d, _v in _held_tags(solid, prescribed_displacement)]).tolist())),
                    dtype=int)
    if not len(held):
        return None
    free = np.ones(size, dtype=bool)
    free[np.concatenate([held, held + solid.n2])] = False
    stiffness, mass = stiffness[free][:, free].tocsc(), mass[free][:, free].tocsc()
    value = arpack_search(eigsh, stiffness, k=1, M=mass, sigma=0.0, which="LM",
                          OPinv=arpack_inverse(stiffness, M=mass, sigma=0.0, hermitian=True),
                          return_eigenvectors=False)[0]
    return float(2 * np.pi / np.sqrt(value)) if value > 0 and np.isfinite(value) else None


def solve_st_venant_kirchhoff_dynamic_2d(mesh, *, youngs_modulus, poisson_ratio, mass_density, time,
                                         prescribed_displacement, body_force_density=None, force_per_depth=None,
                                         initial_displacement=None, initial_velocity=None, spectral_radius=None):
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
    one in equilibrium with them.
    spectral_radius: None (default) for Newmark's average acceleration as above, or rho_inf in [0, 1] for
    generalized-alpha (Chung and Hulbert 1993; alpha_m = (2 rho_inf - 1)/(rho_inf + 1), alpha_f =
    rho_inf/(rho_inf + 1), gamma = 1/2 - alpha_m + alpha_f, beta = (1 - alpha_m + alpha_f)^2 / 4): second order,
    and a mode with omega dt -> infinity is multiplied by about -rho_inf per step, so the step-to-step oscillation
    that a wrong start or a stiff mode leaves is damped; rho_inf = 1 damps nothing (it is not the same arithmetic as
    None: the internal forces are taken at the mid level). The balance M a_(n+1-alpha_m) + f_int(u_(n+1-alpha_f)) =
    (1 - alpha_f) f^(n+1) + alpha_f f^n is solved by Newton's method with the tangent (1 - alpha_f) K +
    (1 - alpha_m)/(beta dt^2) M, to the stopping rule above."""
    for name, value in (("prescribed_displacement", prescribed_displacement), ("body_force_density", body_force_density),
                        ("force_per_depth", force_per_depth), ("initial_displacement", initial_displacement),
                        ("initial_velocity", initial_velocity), ("time", time), ("spectral_radius", spectral_radius)):
        refuse_text(name, value)
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    lam, mu = _lame(youngs_modulus, poisson_ratio)
    rho = _positive(mass_density, "mass_density")
    t, dt = _times(time)
    stepper = _Newmark(mesh, lam, mu, rho, dt, prescribed_displacement, body_force_density, t[0],
                       initial_displacement, initial_velocity,
                       None if force_per_depth is None else (lambda tk: force_per_depth(tk) if callable(force_per_depth)
                                                             else force_per_depth),
                       spectral_radius=_spectral_radius(spectral_radius))
    n2 = stepper.n2
    displacements, velocities = [stepper.u.copy()], [stepper.v.copy()]
    kinetic, strain = [stepper.kinetic(stepper.v)], [stepper.strain_energy(stepper.u)]
    counts = []
    for step in range(1, len(t)):
        state = stepper.trial(t[step], None if force_per_depth is None else stepper.nodal_at(t[step]), step)
        stepper.accept(state)
        counts.append(state["newton"])
        displacements.append(stepper.u.copy())
        velocities.append(stepper.v.copy())
        kinetic.append(stepper.kinetic(stepper.v))
        strain.append(stepper.strain_energy(stepper.u))
    D, V = np.array(displacements), np.array(velocities)
    return StVenantKirchhoffDynamic2DResult(
        mesh=mesh, edges=readonly_copy(stepper.solid.space.edges), time=readonly_copy(t),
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


def _wall_share(mesh, velocity, pressure, edges, mu, tags, near):
    """int (sigma_h n) phi_a ds (N + E, 2) over the boundary edges of ``tags`` that touch a node of ``near``:
    sigma_h = -p_h I + mu (grad u_h + grad u_h^T) of the triangle that owns the edge, n out of the fluid (the discrete
    traction of those edges on the fluid), three-point Gauss (exact for a linear stress)."""
    n = len(mesh.nodes)
    space = _p2.space(mesh)
    out = np.zeros((space.size, 2))
    near = np.asarray(near, dtype=int)
    touch = np.zeros(n, dtype=bool)
    touch[near] = True
    wanted = set()
    for tag in tags:
        e = np.sort(np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2), axis=1)
        wanted |= {tuple(x) for x in e[touch[e].any(axis=1)].tolist()}
    if not wanted:
        return out
    own = {tuple(e): n + k for k, e in enumerate(np.asarray(edges).tolist())}
    remap = np.arange(space.size)
    for k, e in enumerate(space.edges.tolist()):
        remap[n + k] = own[tuple(e)]
    cells = remap[space.cells]
    tri = np.asarray(mesh.triangles)
    nodes = np.asarray(mesh.nodes, dtype=float)
    grad, _area, _b, _w, _p = _p2.affine_geometry(mesh)
    s = np.array([0.5 - np.sqrt(15) / 10, 0.5, 0.5 + np.sqrt(15) / 10])
    ws = np.array([5.0, 8.0, 5.0]) / 18.0
    for i, j in _p2.LOCAL_EDGES:
        pair = np.sort(tri[:, [i, j]], axis=1)
        sel = np.array([k for k, e in enumerate(pair.tolist()) if tuple(e) in wanted], dtype=int)
        if not len(sel):
            continue
        bary = np.zeros((3, 3))
        bary[:, i], bary[:, j] = 1.0 - s, s
        N = _p2.basis(bary)                                                     # (Q, 6)
        G = _p2.basis_gradients(grad[sel], bary)                                # (S, Q, 6, 2)
        U = np.asarray(velocity, dtype=float)[cells[sel]]                       # (S, 6, 2)
        gu = np.einsum("sqid,sic->sqcd", G, U)
        p = np.einsum("qa,sa->sq", bary, np.asarray(pressure, dtype=float)[tri[sel]])
        sigma = mu * (gu + np.swapaxes(gu, -1, -2)) - p[..., None, None] * np.eye(2)
        vec = nodes[tri[sel, j]] - nodes[tri[sel, i]]
        length = np.hypot(vec[:, 0], vec[:, 1])
        normal = np.stack([vec[:, 1], -vec[:, 0]], axis=1) / length[:, None]
        third = nodes[tri[sel, 3 - i - j]] - nodes[tri[sel, i]]
        normal[np.einsum("sd,sd->s", third, normal) > 0] *= -1.0                 # out of the fluid
        t = np.einsum("sqcd,sd->sqc", sigma, normal)
        np.add.at(out, cells[sel], np.einsum("q,s,qa,sqc->sac", ws, length, N, t))
    return out


def _steady_interface_force(flow, rho, mu, share_tags, iface_f):
    """The force (N + E, 2) of a steady flow on the interface, in the flow's P2 numbering (rows off the interface are
    not used): minus the momentum residual at the interface degrees of freedom, less, at an interface node on a
    boundary of ``share_tags`` (the prescribed velocities), that boundary's share. The residual at such a node is the
    reaction of the boundary around it; the share of a boundary with a prescribed velocity is the integral of its
    discrete traction and goes to no solid (a boundary without data has the share zero, its traction)."""
    on = _tag_dofs(flow.mesh, flow.edges, ("interface",))
    U, P = np.asarray(flow.velocity), np.asarray(flow.pressure)
    R, _c = _fluid_element_residual(flow.mesh, U, P, flow.edges, rho, mu, on.astype(float))
    return -(R - _wall_share(flow.mesh, U, P, flow.edges, mu, share_tags, iface_f))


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


def _boundary_conditions(mesh, tags, prescribed_velocity, traction):
    """The tags (a set) and the faces beside them: the prescribed-velocity and traction tags not in ``tags``, checked
    against ``mesh.boundary_edges``."""
    own = set(tags)
    for name, given in (("prescribed_velocity", prescribed_velocity), ("traction", traction)):
        refuse_tagged_text(name, given)
        if given is not None and not isinstance(given, Mapping):
            raise ValueError(f"{name} must map boundary tags to values")
        for tag in given or {}:
            if tag not in mesh.boundary_edges:
                raise ValueError(f"{name} names {tag!r}, which is not a tag of the result's mesh.boundary_edges")
    walls = tuple(t for t in (prescribed_velocity or {}) if t not in own)
    loads = {t: v for t, v in (traction or {}).items() if t not in own}
    return walls, loads


def _traction_load(mesh, edges, traction, near, time=None):
    """The consistent load int t phi_a ds (N + E, 2) of the tractions {tag: t} (a constant 2-vector or a callback
    (x, y) -> (..., 2), or (x, y, t) -> (..., 2) at ``time``) over their edges that touch a node of ``near``, in the
    numbering of ``edges``, on the flow solver's own edge rule (galerkin._stokes_common)."""
    n = len(mesh.nodes)
    out = np.zeros((n + len(edges), 2))
    touch = np.zeros(n, dtype=bool)
    touch[np.asarray(near, dtype=int)] = True
    own = {tuple(e): n + k for k, e in enumerate(np.asarray(edges).tolist())}
    nodes = np.asarray(mesh.nodes, dtype=float)
    s, ws = _stokes.EDGE_POINTS, _stokes.EDGE_WEIGHTS
    phi = np.stack([(1 - s) * (1 - 2 * s), s * (2 * s - 1), 4 * s * (1 - s)], axis=1)        # (Q, 3)
    for tag, value in traction.items():
        e = np.sort(np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2), axis=1)
        e = e[touch[e].any(axis=1)]
        if not len(e):
            continue
        a, b = nodes[e[:, 0]], nodes[e[:, 1]]
        pts = a[:, None, :] + s[None, :, None] * (b - a)[:, None, :]                          # (B, Q, 2)
        field = value if time is None or not callable(value) else (lambda x, y, f=value: f(x, y, time))
        t = _stokes.vector_field(field, pts[..., 0], pts[..., 1], f"traction[{tag!r}]")
        length = np.hypot(*(b - a).T)
        dofs = np.stack([e[:, 0], e[:, 1], [own[tuple(x)] for x in e.tolist()]], axis=1)
        np.add.at(out, dofs, np.einsum("q,b,qi,bqc->bic", ws, length, phi, t))
    return out


def _shares(mesh, velocity, pressure, edges, mu, on, walls, loads, time=None):
    """N + B (N + E, 2) at the degrees of freedom ``on``: the loads of the neighbouring tractions and the discrete
    traction of the neighbouring prescribed-velocity tags (both components: a 2D prescribed velocity holds both)."""
    n = len(mesh.nodes)
    near = np.flatnonzero(on[:n])
    out = np.zeros((n + len(edges), 2))
    if loads:
        out = out + _traction_load(mesh, edges, loads, near, time)
    if walls:
        out = out + _wall_share(mesh, velocity, pressure, edges, mu, walls, near)
    return out


def fluid_boundary_force(result, tags, *, mass_density, dynamic_viscosity, prescribed_velocity=None, traction=None):
    """The force (F_x, F_y) in N per metre that the fluid of a ``galerkin.navier_stokes`` result exerts on the
    boundary ``tags`` (a tag or a sequence), from the discrete momentum residual tested with w = e on their degrees
    of freedom (consistent with the discrete solution). The residual has no body-force term: for a flow driven by
    ``body_force_density`` the result leaves out the body force's share on those degrees of freedom.

    prescribed_velocity and traction (the flow's own, {tag: value} on tags of ``mesh.boundary_edges``; the interface
    of a coupled flow is a tag with the value (0, 0)): when either is given, the other faces' share is taken out at
    the nodes the tags share with them, as the coupling does for its interface force: F = -sum_a (R_a - N_a - B_a),
    with N the consistent load of the tractions on tags not in ``tags`` and B, on the prescribed-velocity tags not in
    ``tags``, the integral of their discrete traction sigma_h n against the node's P2 basis. Without them (the
    default) the residual at a shared node holds the neighbouring faces' reaction as well."""
    if isinstance(tags, str):
        tags = (tags,)
    rho = _positive(mass_density, "mass_density")
    mu = _positive(dynamic_viscosity, "dynamic_viscosity")
    on = _tag_dofs(result.mesh, result.edges, tags)
    U, P = np.asarray(result.velocity), np.asarray(result.pressure)
    R, _cells = _fluid_element_residual(result.mesh, U, P, result.edges, rho, mu, on.astype(float))
    if prescribed_velocity is None and traction is None:
        return -R[on].sum(axis=0)
    walls, loads = _boundary_conditions(result.mesh, tags, prescribed_velocity, traction)
    R = R - _shares(result.mesh, U, P, result.edges, mu, on, walls, loads)
    return -R[on].sum(axis=0)


def fluid_boundary_force_history(result, tags, *, mass_density, dynamic_viscosity, prescribed_velocity=None,
                                 traction=None):
    """The forces (S, 2) in N per metre that the fluid of a ``galerkin.transient_navier_stokes`` result exerts on
    the boundary ``tags`` at time[1:], each from the discrete momentum residual of its time step tested with w = e
    on their degrees of freedom: the steady terms on the step's mesh (moved, if the result has node positions, with
    the convecting velocity u - w) plus the inertia rho D_t u of the scheme (backward Euler in the first step, BDF2
    after). The residual has no body-force term: for a flow driven by ``body_force_density`` the forces leave out the
    body force's share on those degrees of freedom.

    prescribed_velocity and traction: as in ``fluid_boundary_force``, each step's shares on its own mesh (a traction
    callback takes (x, y, t), at the step's time). The inertia, a volume term, stays with ``tags``."""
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
    shared = prescribed_velocity is not None or traction is not None
    if shared:
        walls, loads = _boundary_conditions(base, tags, prescribed_velocity, traction)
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
        if shared:
            R = R - _shares(mesh, U[k], np.asarray(result.pressure[k - 1]), edges, mu, on, walls, loads,
                            float(t[k]))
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
    the solid at its P2 degrees of freedom; coupling_history: the relative interface changes of the iterations.

    solid_recovery_share: the elastic energy of the solid's Green-Lagrange strain minus its average at the nodes, over the elastic energy;
    fluid_recovery_share: the same of the flow's shear, over the viscous dissipation; fluid_inertia_ratio: rho int |u|^2 |eps| /
    int 2 mu eps:eps. The solve warns (:class:`FsiMeshWarning`) from these three. interface_work_ratio: |sum F.u| / sum |F.u| of
    the interface force and the solid's displacement, or of that force without its mean pressure, whichever is larger: 1 where the
    load pushes one way, near 0 where the loads on the two sides of a plate almost cancel and its displacement is their small
    difference."""
    flow: object
    solid: StVenantKirchhoff2DResult
    fluid_node_map: np.ndarray
    solid_node_map: np.ndarray
    interface_force: np.ndarray
    coupling_history: tuple
    solid_recovery_share: float = float("nan")
    fluid_recovery_share: float = float("nan")
    fluid_inertia_ratio: float = float("nan")
    interface_work_ratio: float = float("nan")

    UNITS = MappingProxyType({"interface_force": "N/m", "coupling_history": "1", "solid_recovery_share": "1",
                              "fluid_recovery_share": "1", "fluid_inertia_ratio": "1", "interface_work_ratio": "1"})


def _interface_work_ratio(mesh, space, displacement, force):
    """|sum F.u| / sum |F.u| of the interface force, or of it without its mean pressure, whichever is larger.

    A pressure common to all sides, which a far outlet sets, does work in and out and hides a load that pushes one way; a wall
    that is wet on one side has little but its mean pressure. The mean pressure is the multiple of the nodal normals of the
    deformed interface that fits the force best."""
    n = len(mesh.nodes)
    place = np.asarray(mesh.nodes) + displacement[:n]
    triangles, normals = np.asarray(mesh.triangles), np.zeros_like(force)
    inner = {frozenset((t[i], t[i - 2])): t[i - 1] for t in triangles.tolist() for i in range(3)}
    for a, b in np.asarray(mesh.boundary_edges["interface"]).tolist():
        edge = place[b] - place[a]
        normal = np.array([edge[1], -edge[0]])
        if normal @ (place[inner[frozenset((a, b))]] - place[a]) > 0:
            normal = -normal
        normals[[a, b, space.edge_dof[(min(a, b), max(a, b))]]] += np.array([[1.0], [1.0], [4.0]])/6*normal
    size = float(np.sum(normals*normals))
    pressure = float(np.sum(force*normals))/size if size > 0 else 0.0

    def ratio(load):
        work = load*displacement
        gross = float(np.abs(work).sum())
        return abs(float(work.sum()))/gross if gross > 0 else 1.0
    return max(ratio(force), ratio(force - pressure*normals))


def _warn_mesh(solid, fluid, inertia):
    """``FsiMeshWarning`` for a solid whose strain, or a flow whose shear, jumps too much between cells."""
    if solid > _SOLID_SHARE:
        warnings.warn(FsiMeshWarning(
            f"the strain of the solid jumps between its cells by {solid:.1%} of the elastic energy (told above "
            f"{_SOLID_SHARE:.0%}): the solid can be too stiff, by up to about 20 %, most often a thin or nearly incompressible one "
            "with less than two cells through its thickness", "solid", solid, _SOLID_SHARE), stacklevel=3)
    if fluid*inertia > _FLUID_PRODUCT:
        warnings.warn(FsiMeshWarning(
            f"the shear of the flow jumps between the fluid's cells by {fluid:.1%} of the dissipation while inertia is "
            f"{inertia:.3g} times the viscous stress (told where their product exceeds {_FLUID_PRODUCT:g}): forces and "
            "displacements can be off, by up to about 40 %", "fluid", fluid*inertia, _FLUID_PRODUCT), stacklevel=3)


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
    1/area) or "uniform". Warns (:class:`FsiMeshWarning`) when the solution's own jumps between cells say that the mesh of
    the solid or of the fluid is too coarse."""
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
    if "interface" in prescribed_velocity:
        raise ValueError('prescribed_velocity must not name "interface": the coupling sets the fluid velocity there '
                         "from the solid")
    fluid, fmap = region_submesh(mesh, fluid_region)
    solid, smap = region_submesh(mesh, solid_region)
    _only_two_regions(mesh, fluid_region, solid_region)
    if "interface" not in fluid.boundary_edges:
        raise ValueError(f"the regions {fluid_region!r} and {solid_region!r} share no interface edges")
    exterior = [tag for tag in fluid.boundary_edges if tag != "interface"]
    if not [tag for tag in exterior if tag not in prescribed_velocity]:
        raise ValueError(f"the fluid region {fluid_region!r} is enclosed: every one of its boundary tags "
                         f"{sorted(exterior)} has a prescribed velocity, and the solid closes the rest; the fluid's "
                         "pressure level is then fixed only by a gauge, so the solid's load is arbitrary. Leave one "
                         "boundary without data (stress free)")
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
    latest = _pressure_error.Latest()
    fluid_nodes0 = np.asarray(fluid.nodes, dtype=float)
    for it in range(iteration_limit + 1):
        d_iface = disp_s[iface_s]
        motion = _extend(fluid, np.concatenate([other_f, iface_f]),
                         np.concatenate([np.zeros((len(other_f), 2)), d_iface]), mesh_stiffness)
        moved = Mesh(fluid_nodes0 + motion, np.asarray(fluid.triangles), fluid.boundary, fluid.boundary_edges)
        try:
            flow = latest(solve_navier_stokes, moved, mass_density=rho, dynamic_viscosity=mu, prescribed_velocity=velocity_bc,
                          initial_velocity=None if flow is None else np.asarray(flow.velocity))
        except NavierStokesConvergenceError as error:
            text = str(error).replace("; a Reynolds-number continuation through initial_velocity may help", "")
            raise FsiConvergenceError(f"the flow solve failed in coupling iteration {it}: {text}", history) from error
        force_f = _steady_interface_force(flow, rho, mu, list(prescribed_velocity), iface_f)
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
    latest.warn()
    solid_out = StVenantKirchhoff2DResult(mesh=solid, edges=readonly_copy(solid_space.edges),
                                          displacement=readonly_copy(disp_s),
                                          residual_history=sres.residual_history, load_steps=sres.load_steps)
    difference, energy, _area, _values = recovery_shares(solid, solid_space.edges, disp_s, green_strain,
                                                         elastic_product(float(poisson_ratio)))
    solid_share = float(difference.sum()/energy.sum()) if energy.sum() > 0 else 0.0
    fluid_share, inertia = fluid_shares(flow.mesh, flow.edges, flow.velocity, mu/rho)
    _warn_mesh(solid_share, fluid_share, inertia)
    work_ratio = _interface_work_ratio(solid, solid_space, disp_s, iface_force)
    return SteadyFsi2DResult(solid_recovery_share=solid_share, fluid_recovery_share=fluid_share,
                             fluid_inertia_ratio=inertia, interface_work_ratio=work_ratio, flow=flow, solid=solid_out, fluid_node_map=readonly_copy(fmap),
                             solid_node_map=readonly_copy(smap), interface_force=readonly_copy(iface_force),
                             coupling_history=tuple(history))


# ============================================================================= the transient coupled problem

@dataclass(frozen=True, eq=False)
class TransientFsi2DResult(ResultSurface):
    """A transient fluid–structure interaction, per metre of depth.

    time (S+1,) s. flow: a ``galerkin.transient_navier_stokes.TransientNavierStokesResult`` on the fluid region (moving
    mesh: node_coordinates and mesh_velocity at every instant). solid: a :class:`StVenantKirchhoffDynamic2DResult`
    on the solid region. fluid_node_map, solid_node_map: the parent mesh node of every node of the two regions.
    coupling_iterations (S,), coupling_histories (S tuples of the relative interface changes) and coupling_restarts
    (S,) of every step; a restarted step's iterations and history include its restarted attempts. Energies and
    powers per metre of depth at every instant: fluid_kinetic_energy (J/m), viscous_dissipation (W/m, the rate int 2
    mu eps:eps), outflow_kinetic_flux (W/m, int 1/2 rho |u|^2 (u - w).n over the fluid boundaries without prescribed
    velocity, w the mesh velocity), inflow_kinetic_flux (W/m, the same over the boundaries with a prescribed
    velocity: negative where the flow enters), interface_power_solid (W/m, the fluid force on the solid's interface
    degrees of freedom times the solid velocity) and interface_power_fluid (W/m, the same force times the mesh
    velocity the fluid used there); zero at time[0] except the fluid's kinetic energy. load_power (W/m): the power
    of the given loads, the reactions of the fluid where a velocity is prescribed times that velocity (the step's
    momentum residual with its inertia, over every fluid degree of freedom but the interface's), plus the solid's
    body force and the reactions of its prescribed displacements times its velocity. energy_excess: the largest,
    over the instants, of E(t) + int dissipation + int outflow + int inflow - int load_power - E(0) (E the solid's
    kinetic and strain and the fluid's kinetic energy, all per metre; trapezoid rule) against the larger of E(0) and
    int |load_power|; 0 when it never exceeds E(0). A run warns (EnergyBalanceWarning, W-FSI-ENERGY) as
    ``galerkin.fsi3d_transient`` does: against E(0) at the first step above 1e-2, against the loads' work when the
    excess has stayed above 2e-2 for 5 steps in a row."""
    time: np.ndarray
    flow: object
    solid: StVenantKirchhoffDynamic2DResult
    fluid_node_map: np.ndarray
    solid_node_map: np.ndarray
    coupling_iterations: tuple
    coupling_histories: tuple
    coupling_restarts: tuple
    fluid_kinetic_energy: np.ndarray
    viscous_dissipation: np.ndarray
    outflow_kinetic_flux: np.ndarray
    interface_power_solid: np.ndarray
    interface_power_fluid: np.ndarray
    load_power: np.ndarray = None
    energy_excess: float = 0.0
    inflow_kinetic_flux: np.ndarray = None

    UNITS = MappingProxyType({"load_power": "W/m", "energy_excess": "1",
                              "time": "s", "fluid_kinetic_energy": "J/m", "viscous_dissipation": "W/m",
                              "outflow_kinetic_flux": "W/m", "inflow_kinetic_flux": "W/m",
                              "interface_power_solid": "W/m",
                              "interface_power_fluid": "W/m"})


_IQN_FILTER = 1e-3                  # IQN-ILS: drop columns whose R diagonal is below this fraction of the largest
_IQN_FIRST_RELAXATION = 0.1         # the update when no columns exist
_AITKEN_START = 0.5
_RESTART_GROWTH = 10.0              # a restart when the interface residual grows by more than this between iterates
_RESTART_RELAXATION = 0.1           # the first update of a restarted attempt (IQN-ILS and Aitken)
_update_hook = None                 # tests only: a callable (step, attempt, iteration, d) -> d after every update


def _interface_maps(fluid, fmap, solid, smap):
    """Fluid interface nodes, their solid nodes, and (fluid edge dof, solid edge dof) pairs of the interface edges."""
    s_of = {int(g): k for k, g in enumerate(smap.tolist())}
    iface_f = np.unique(fluid.boundary_edges["interface"])
    iface_s = np.array([s_of[int(fmap[k])] for k in iface_f.tolist()], dtype=int)
    fspace, sspace = _p2.space(fluid), _p2.space(solid)
    n_f = len(fluid.nodes)
    f_edge = {tuple(e): n_f + k for k, e in enumerate(np.asarray(fspace.edges).tolist())}
    pairs = []
    for a, b in np.sort(np.asarray(fluid.boundary_edges["interface"]), axis=1).tolist():
        sa, sb = s_of[int(fmap[a])], s_of[int(fmap[b])]
        pairs.append((f_edge[(a, b)], sspace.edge_dof[(min(sa, sb), max(sa, sb))]))
    return iface_f, iface_s, np.array(pairs, dtype=int).reshape(-1, 2)


def _interface_force(fstep, state, fluid, edges, rho, mu, on, iface_f, iface_s, pairs, n2s, share_tags=()):
    """The force (n2s, 2) the fluid of a coupled step exerts on the solid's interface degrees of freedom: the step's
    discrete momentum residual (steady terms on the new mesh with the convecting velocity u - w, plus the scheme's
    inertia) tested with w = e on the fluid interface degrees of freedom, less, at an interface node on a boundary
    of ``share_tags`` (the prescribed velocities), that boundary's share: the integral of its discrete traction on
    the new mesh (the reaction that holds a moving wall or inflow node is not the solid's; the inertia, a volume
    term, stays with the interface). Every interface force of the coupling is computed here."""
    n2 = len(state["u"]) // 2
    U1 = np.stack([state["u"][:n2], state["u"][n2:]], axis=-1)
    w2 = state["w"]
    W = np.stack([w2[:n2], w2[n2:]], axis=-1)
    rate = fstep.rate_of(state)
    rate = np.stack([rate[:n2], rate[n2:]], axis=-1)
    moved = Mesh(state["x"], fluid.triangles, fluid.boundary, fluid.boundary_edges)
    R, _c = _fluid_element_residual(moved, U1, np.asarray(state["pressure"]), edges, rho, mu, on.astype(float),
                                    advecting=U1 - W, rate=rate)
    if share_tags:
        R = R - _wall_share(moved, U1, np.asarray(state["pressure"]), edges, mu, share_tags, iface_f)
    force_f = -R
    nodal = np.zeros((n2s, 2))
    nodal[iface_s] = force_f[iface_f]
    if len(pairs):
        nodal[pairs[:, 1]] = force_f[pairs[:, 0]]
    return nodal


_UNTIED_REMEDY_2D = ("the fluid sees the solid's interface nodes and the solid's P2 interface midpoints take the fluid's "
                     "midpoint forces; the work of those forces on the bowing of the edges grows below a critical "
                     "time step (the plate cavity at 0.00125 s): rerun with a larger time step")


def _fluid_load_power(fstep, state, on):
    """The power (W/m) of the given loads on the fluid: the step's momentum residual with its inertia (the reaction
    where a velocity is prescribed) times the velocity, over every degree of freedom but the interface's."""
    problem, u = state["problem"], state["u"]
    reaction = (problem.M @ fstep.rate_of(state) + problem.A @ u + problem.oseen(u - state["w"]) @ u
                + problem.B.T @ state["pressure"] - problem.load)
    keep = ~np.concatenate([on, on])
    return float(u[keep] @ reaction[keep])


def _solid_load_power(sstep, t_new, interface_load):
    """The power (W/m) of the solid's given loads in its committed state: the body force times the velocity, and the
    reactions of the prescribed displacements times their velocity (zero where they are held still)."""
    v = sstep.v
    power = 0.0
    if sstep.body_force_density is not None:
        power += float(sstep.external(t_new, None) @ v)
    held = sstep.held
    if np.any(v[held]):
        reaction = sstep.M @ sstep.a + sstep.internal(sstep.u)[0] - sstep.external(t_new, interface_load)
        power += float(reaction[held] @ v[held])
    return power


def _open_kinetic_flux(state, fluid, edges, rho, open_tags):
    """int 1/2 rho |u|^2 (u - w).n over the given fluid boundaries of a step's mesh (w the mesh velocity), 3-point
    Gauss: the kinetic energy the flow carries out through them."""
    if not open_tags:
        return 0.0
    x = state["x"]
    n2 = len(state["u"]) // 2
    U = np.stack([state["u"][:n2], state["u"][n2:]], axis=-1)
    W = np.stack([state["w"][:n2], state["w"][n2:]], axis=-1)
    n_f = len(fluid.nodes)
    own = {tuple(e): n_f + k for k, e in enumerate(np.asarray(edges).tolist())}
    tri = np.asarray(fluid.triangles)
    total = 0.0
    g = np.array([0.5 - np.sqrt(15) / 10, 0.5, 0.5 + np.sqrt(15) / 10])
    gw = np.array([5, 8, 5]) / 18.0
    for tag in open_tags:
        for a, b in np.asarray(fluid.boundary_edges[tag]).tolist():
            m = own[(min(a, b), max(a, b))]
            pa, pb = x[a], x[b]
            vec = pb - pa
            length = float(np.hypot(*vec))
            normal = np.array([vec[1], -vec[0]]) / length
            k = np.nonzero(np.any(tri == a, axis=1) & np.any(tri == b, axis=1))[0][0]
            third = [v for v in tri[k] if v not in (a, b)][0]
            if (x[third] - pa) @ normal > 0:
                normal = -normal                                         # outward from the fluid
            for s, wq in zip(g, gw):
                shape = ((1 - s) * (1 - 2 * s), s * (2 * s - 1), 4 * s * (1 - s))
                u = shape[0] * U[a] + shape[1] * U[b] + shape[2] * U[m]
                w = shape[0] * W[a] + shape[1] * W[b] + shape[2] * W[m]
                total += wq * length * 0.5 * rho * float(u @ u) * float((u - w) @ normal)
    return total


class _Coupling(_energy.EnergyCheck):
    """The state and one time step of the transient coupling (``solve_transient_fsi_2d``): both steppers, the IQN-ILS
    columns kept over steps and the records. It holds arrays only, so a long run can be pickled between steps and
    continued."""

    def __init__(self, fluid, fmap, solid, smap, t, dt, rho, mu, prescribed_velocity, open_tags, lam, mus, rhos,
                 prescribed_displacement, body_force_density, initial_velocity, initial_displacement,
                 initial_solid_velocity, coupling, tol, iteration_limit, reuse_steps, mesh_stiffness, restarts=2,
                 spectral_radius=None, consistent_start=False, inflow_tags=()):
        from . import _transient_flow as _flow
        self.fluid, self.fmap, self.solid, self.smap = fluid, fmap, solid, smap
        self.t, self.dt, self.rho, self.mu = t, dt, rho, mu
        self.open_tags, self.inflow_tags, self.coupling, self.tol = open_tags, inflow_tags, coupling, tol
        self.iteration_limit, self.reuse_steps, self.mesh_stiffness = iteration_limit, reuse_steps, mesh_stiffness
        self.restarts = restarts
        self.iface_f, self.iface_s, self.pairs = _interface_maps(fluid, fmap, solid, smap)
        fixed_f = np.unique(np.concatenate([np.asarray(e).ravel() for e in fluid.boundary_edges.values()]))
        self.other_f = np.setdiff1d(fixed_f, self.iface_f)
        self.X0 = np.asarray(fluid.nodes, dtype=float)
        self.tri = np.asarray(fluid.triangles, dtype=int)
        e1 = self.X0[self.tri[:, 1]] - self.X0[self.tri[:, 0]]
        e2 = self.X0[self.tri[:, 2]] - self.X0[self.tri[:, 0]]
        self.orientation = np.sign(e1[:, 0] * e2[:, 1] - e1[:, 1] * e2[:, 0])
        self.extent = float(np.max(np.ptp(self.X0, axis=0)))
        self.edges = edges = np.asarray(_p2.space(fluid).edges)
        self.on = _tag_dofs(fluid, edges, ("interface",))
        self.sstep = sstep = _Newmark(solid, lam, mus, rhos, dt, prescribed_displacement, body_force_density, t[0],
                                      initial_displacement, initial_solid_velocity, spectral_radius=spectral_radius)
        self.n2s = sstep.n2
        x0 = self.positions(self.d_of(sstep.u))
        self.n2f = n2f = len(fluid.nodes) + len(edges)
        if initial_velocity is None:
            U0 = np.zeros((n2f, 2))
        elif callable(initial_velocity):
            pts = np.concatenate([x0, 0.5 * (x0[edges[:, 0]] + x0[edges[:, 1]])])
            U0 = _vector_values(initial_velocity, pts[:, 0], pts[:, 1], "initial_velocity")
        else:
            U0 = np.asarray(initial_velocity, dtype=float)
            if U0.shape != (n2f, 2) or not np.all(np.isfinite(U0)):
                raise ValueError(f"initial_velocity must be a finite ({n2f}, 2) array at the fluid's P2 degrees of freedom")
        self.base_bc = dict(prescribed_velocity)
        self.fstep = fstep = _flow.AleStepper(fluid, rho, mu, self.base_bc, None, None, t[0], dt, x0,
                                         np.concatenate([U0[:, 0], U0[:, 1]]))
        self.ie = np.sort(np.asarray(fluid.boundary_edges["interface"]), axis=1)
        self.pos_in_iface = {int(k): i for i, k in enumerate(self.iface_f.tolist())}
        start_bc = dict(self.base_bc)
        start_bc["interface"] = (0.0, 0.0)
        M0 = _flow.Transient(_flow.moved(fluid, x0), rho, mu, start_bc, None, None, t[0]).M
        self.velocities, self.pressures, self.finals, self.counts = [fstep.us[-1]], [], [], []
        self.coordinates, self.mesh_vel = [x0], [np.zeros_like(x0)]
        self.displacements, self.svel = [sstep.u.copy()], [sstep.v.copy()]
        self.skin, self.sstrain, self.snewton = [sstep.kinetic(sstep.v)], [sstep.strain_energy(sstep.u)], []
        self.fke = [0.5 * float(fstep.us[-1] @ (M0 @ fstep.us[-1]))]
        self.diss, self.flux, self.p_solid, self.p_fluid = [0.0], [0.0], [0.0], [0.0]
        self.influx = [0.0]
        self.iterations, self.histories, self.restart_counts = [], [], []
        self.old_V, self.old_W = [], []
        self.v_prev = None
        self.start_iterations = 0
        self.start_energy_check(consistent_start, False, spectral_radius is not None, _UNTIED_REMEDY_2D)
        if consistent_start:
            if np.any(self.d_of(sstep.v)):
                # on a mesh that moves at time[0] the fluid's start acceleration satisfies B a_f = -(dB/dt) u0, not
                # B a_f = 0; that shape-derivative term is not implemented, so such a start is refused
                raise ValueError("consistent_start=True needs the interface at rest at time[0]: initial_solid_velocity "
                                 "moves the interface, and the coupled start on a moving mesh is not implemented; "
                                 "start with the interface at rest or pass consistent_start=False")
            self._consistent_start()

    def _interface_values(self, x, nodal):
        """A callable (x, y, t) giving the interface nodes' values ``nodal`` (in iface_f order) at the nodes and their
        averages at the edge midpoints of the interface at positions x."""
        from scipy.spatial import cKDTree
        ie, pos = self.ie, self.pos_in_iface
        mids = 0.5 * (nodal[[pos[a] for a in ie[:, 0]]] + nodal[[pos[b] for b in ie[:, 1]]])
        tree = cKDTree(np.concatenate([x[self.iface_f], 0.5 * (x[ie[:, 0]] + x[ie[:, 1]])]))
        vals = np.concatenate([nodal, mids])

        def value(px, py, _t):
            _dist, idx = tree.query(np.stack([np.ravel(px), np.ravel(py)], axis=-1))
            return vals[idx].reshape(np.shape(px) + (2,))
        return value

    def _consistent_start(self):
        """The coupled accelerations at time[0]: the solid's interface acceleration alpha is the unknown; the fluid's
        acceleration a_f (equal to alpha on the interface, to the time derivative of the prescribed velocity
        elsewhere) solves rho M a_f + B^T p = load - (A + C(u0 - w0)) u0 with B a_f = 0 on the start mesh, its
        force on the interface (the stepping's residual with inertia) loads the solid, whose acceleration
        M a_s = f_ext - f_int(u0) + F closes the loop; IQN-ILS on alpha, to the coupling tolerance. Replaces the
        solid's dry start acceleration and, for generalized-alpha, adds the start's fluid force to its forces."""
        from . import _transient_flow as _flow
        sstep, fstep, fluid, t0 = self.sstep, self.fstep, self.fluid, self.t[0]
        x0, u0 = fstep.xs[-1], fstep.us[-1]
        n2f = self.n2f
        w_nodes = _extend(fluid, np.concatenate([self.other_f, self.iface_f]),
                          np.concatenate([np.zeros((len(self.other_f), 2)), self.d_of(sstep.v)]), self.mesh_stiffness)
        w_full = np.concatenate([w_nodes, 0.5 * (w_nodes[self.edges[:, 0]] + w_nodes[self.edges[:, 1]])])
        w = np.concatenate([w_full[:, 0], w_full[:, 1]])
        h = 1e-2 * self.dt

        def rate_of_value(value):
            if not callable(value):
                return (0.0, 0.0)
            return lambda px, py, t: (np.asarray(value(px, py, t + h)) - np.asarray(value(px, py, t - h))) / (2 * h)
        rates = {tag: rate_of_value(v) for tag, v in self.base_bc.items()}
        held, free = sstep.held, sstep.free
        _uh, _vh, ah = sstep.held_state(t0)
        f0 = sstep.f_prev
        fi = sstep.internal(sstep.u)[0]
        mff = splu(sstep.Mff)

        class _Rate:
            def __init__(self, a):
                self.a = a

            def rate_of(self, _state):
                return self.a

        def response(alpha):
            bc = dict(rates)
            bc["interface"] = self._interface_values(x0, alpha)
            problem = _flow.Transient(_flow.moved(fluid, x0), self.rho, self.mu, bc, None, None, t0)
            problem.at_time(t0)
            C = problem.oseen(u0 - w)
            a_f, pressure, _m, _r = problem.solve(problem.M, problem.load - (problem.A + C) @ u0)
            state = {"u": u0, "w": w, "pressure": pressure, "x": x0}
            load = _interface_force(_Rate(a_f), state, fluid, self.edges, self.rho, self.mu, self.on, self.iface_f,
                                    self.iface_s, self.pairs, self.n2s, share_tags=tuple(self.base_bc))
            nodal = np.concatenate([load[:, 0], load[:, 1]])
            a = np.zeros(sstep.size)
            a[held] = ah
            a[free] = mff.solve((f0 + nodal - fi)[free] - sstep.Mfh @ ah)
            return a, nodal

        alpha = np.zeros((len(self.iface_f), 2))
        res_hist, out_hist, change = [], [], []
        for k in range(self.iteration_limit + 1):
            a, nodal = response(alpha)
            out = self.d_of(a)
            r = (out - alpha).ravel()
            size_ = float(np.linalg.norm(out))
            change.append(float(np.linalg.norm(r)) / max(size_, np.finfo(float).tiny))
            if float(np.linalg.norm(r)) <= self.tol * size_ or not np.any(r):
                break
            if k == self.iteration_limit:
                raise FsiConvergenceError(f"the consistent start did not converge in {self.iteration_limit} iterations "
                                          f"(last change {change[-1]:.3e})", change)
            res_hist.append(r)
            out_hist.append(out.ravel())
            V = [res_hist[i] - res_hist[i - 1] for i in range(len(res_hist) - 1, 0, -1)][:len(r)]
            W = [out_hist[i] - out_hist[i - 1] for i in range(len(out_hist) - 1, 0, -1)][:len(r)]
            while V:
                Q, Rm = np.linalg.qr(np.stack(V, axis=1))
                diag = np.abs(np.diag(Rm))
                bad = np.nonzero(diag < _IQN_FILTER * max(float(diag.max()), np.finfo(float).tiny))[0]
                if not len(bad):
                    break
                del V[int(bad.max())], W[int(bad.max())]
            if V:
                alpha = (out.ravel() + np.stack(W, axis=1) @ np.linalg.solve(Rm, -(Q.T @ r))).reshape(alpha.shape)
            else:
                alpha = alpha + _IQN_FIRST_RELAXATION * (out - alpha)
        sstep.a = a
        sstep.f_prev = f0 + nodal
        self.start_iterations = len(change)
        self.start_history = tuple(change)

    def _sliding_message(self, step, x_new):
        """The refusal when an interface node that is also on a prescribed fluid boundary moves: the solid slides along
        that boundary, which holds the fluid at its own velocity while the interface moves it."""
        moved = self.iface_f[np.any(x_new[self.iface_f] != self.X0[self.iface_f], axis=1)]
        tags = sorted(tag for tag, e in self.fluid.boundary_edges.items()
                      if tag != "interface" and tag in self.base_bc and np.intersect1d(np.unique(e), moved).size)
        return (f"time step {step} (t = {self.t[step]:.6g} s): the solid slides along the prescribed fluid boundary "
                f"{tags}: an interface node on it moves, so the boundary and the interface give the fluid two "
                "different velocities there. Hold the solid's displacement where it meets that boundary "
                "(prescribed_displacement), or end the interface away from it")

    def d_of(self, flat):
        return np.stack([flat[:self.n2s], flat[self.n2s:]], axis=-1)[self.iface_s]

    def positions(self, d):
        motion = _extend(self.fluid, np.concatenate([self.other_f, self.iface_f]),
                         np.concatenate([np.zeros((len(self.other_f), 2)), d]), self.mesh_stiffness)
        return self.X0 + motion

    def interface_velocity(self, x_new):
        """The fluid's prescribed velocity on the interface: the mesh velocity there (exact zero where it does not
        move), at the nodes and the edge midpoints of the moved interface."""
        from scipy.spatial import cKDTree
        iface_f, ie, pos = self.iface_f, self.ie, self.pos_in_iface
        wn = self.fstep.mesh_velocity(x_new)[iface_f]
        mids = 0.5 * (wn[[pos[a] for a in ie[:, 0]]] + wn[[pos[b] for b in ie[:, 1]]])
        pts = np.concatenate([x_new[iface_f], 0.5 * (x_new[ie[:, 0]] + x_new[ie[:, 1]])])
        vals = np.concatenate([wn, mids])
        tree = cKDTree(pts)

        def value(x, y, _t):
            q = np.stack([np.ravel(x), np.ravel(y)], axis=-1)
            _dist, idx = tree.query(q)
            return vals[idx].reshape(np.shape(x) + (2,))
        return value

    def step(self, step):
        """Advance the coupled state from time[step - 1] to time[step]. An attempt that overshoots (the interface
        residual grows more than tenfold between iterates) or whose fluid or solid trial fails is restarted from the
        predictor with no columns and relaxation 0.1, at most ``restarts`` times; a failure that remains, or one at
        the predictor itself, raises FsiConvergenceError naming the step."""
        t, dt, sstep, coupling = self.t, self.dt, self.sstep, self.coupling
        d_of = self.d_of
        d_n = d_of(sstep.u)
        v_n = d_of(sstep.v)
        d0 = d_n + dt * (v_n if self.v_prev is None else 1.5 * v_n - 0.5 * self.v_prev)
        change_hist = []
        restarted = 0
        while True:
            first = _AITKEN_START if coupling == "aitken" else _IQN_FIRST_RELAXATION
            outcome = self._attempt(step, d0, first if restarted == 0 else _RESTART_RELAXATION, restarted,
                                    change_hist)
            if outcome[0] == "converged":
                break
            if outcome[0] == "limit":
                raise FsiConvergenceError(
                    f"the coupling did not converge in time step {step} (t = {t[step]:.6g} s) within "
                    f"{self.iteration_limit} iterations (last change {change_hist[-1]:.3e}, {restarted} restart"
                    f"{'' if restarted == 1 else 's'})" + self._failure_note(step), change_hist)
            _kind, cause, at_predictor, error = outcome
            if at_predictor or restarted >= self.restarts:
                last = f"last change {change_hist[-1]:.3e}" if change_hist else "no interface change computed"
                where = " at the predictor" if at_predictor else ""
                raise FsiConvergenceError(
                    f"the coupling failed in time step {step} (t = {t[step]:.6g} s){where}: {cause} ({last}, "
                    f"{restarted} restart{'' if restarted == 1 else 's'} of at most {self.restarts})"
                    + self._failure_note(step), change_hist) from error
            restarted += 1
        fs, ss, load, x_new, res_hist, out_hist = outcome[1]
        fstep, n2s, n2f = self.fstep, self.n2s, self.n2f
        iface_f, iface_s, pairs = self.iface_f, self.iface_s, self.pairs
        if coupling == "iqn-ils" and self.reuse_steps > 0 and len(res_hist) > 1:
            self.old_V = ([[res_hist[i] - res_hist[i - 1] for i in range(len(res_hist) - 1, 0, -1)]]
                          + self.old_V)[:self.reuse_steps]
            self.old_W = ([[out_hist[i] - out_hist[i - 1] for i in range(len(out_hist) - 1, 0, -1)]]
                          + self.old_W)[:self.reuse_steps]
        self.restart_counts.append(restarted)
        self.v_prev = v_n
        problem = fs["problem"]
        u_new = fs["u"]
        self.fke.append(0.5 * float(u_new @ (problem.M @ u_new)))
        self.diss.append(float(u_new @ (problem.A @ u_new)))
        self.flux.append(_open_kinetic_flux(fs, self.fluid, self.edges, self.rho, self.open_tags))
        self.influx.append(_open_kinetic_flux(fs, self.fluid, self.edges, self.rho, self.inflow_tags))
        sv = np.stack([ss["v"][:n2s], ss["v"][n2s:]], axis=-1)
        self.p_solid.append(float(np.sum(load * sv)))
        wf = np.stack([fs["w"][:n2f], fs["w"][n2f:]], axis=-1)
        pf = float(np.sum(load[iface_s] * wf[iface_f]))
        if len(pairs):
            pf += float(np.sum(load[pairs[:, 1]] * wf[pairs[:, 0]]))
        self.p_fluid.append(pf)
        fluid_load = _fluid_load_power(fstep, fs, self.on)
        fstep.accept(fs)
        sstep.accept(ss)
        self.load.append(fluid_load + _solid_load_power(sstep, t[step], load))
        self.velocities.append(u_new)
        self.pressures.append(fs["pressure"])
        self.finals.append(fs["residuals"][-1])
        self.counts.append(len(fs["residuals"]))
        self.coordinates.append(x_new)
        self.mesh_vel.append(fs["w_nodes"])
        self.displacements.append(sstep.u.copy())
        self.svel.append(sstep.v.copy())
        self.skin.append(sstep.kinetic(sstep.v))
        self.sstrain.append(sstep.strain_energy(sstep.u))
        self.snewton.append(ss["newton"])
        self.iterations.append(len(change_hist))
        self.histories.append(tuple(change_hist))
        self._check_energy(step)

    def _inverted(self, x_new):
        """The first fluid triangle the moved positions invert or collapse, or None."""
        tri = self.tri
        e1, e2 = x_new[tri[:, 1]] - x_new[tri[:, 0]], x_new[tri[:, 2]] - x_new[tri[:, 0]]
        bad = np.nonzero((e1[:, 0] * e2[:, 1] - e1[:, 1] * e2[:, 0]) * self.orientation <= 0)[0]
        return int(bad[0]) if len(bad) else None

    def _attempt(self, step, d, omega, attempt, change_hist):
        """One attempt at a time step from the interface displacement d. Returns ("converged", states),
        ("limit",) or ("failed", cause, at_predictor, error)."""
        from .transient_navier_stokes import TransientNavierStokesConvergenceError as _FluidConvergenceError
        t, sstep, fstep, coupling = self.t, self.sstep, self.fstep, self.coupling
        d_of, n2s = self.d_of, self.n2s
        iface_f, iface_s, pairs = self.iface_f, self.iface_s, self.pairs
        restart = attempt > 0
        old_V, old_W = ([], []) if restart else (self.old_V, self.old_W)
        if restart:
            self.old_V, self.old_W = [], []
        res_hist, out_hist = [], []
        prev_r = None
        prev_norm = None
        for k in range(self.iteration_limit + 1):
            x_new = self.positions(d)
            bad = self._inverted(x_new)
            if bad is not None:
                return ("failed", f"the moved fluid mesh inverts or collapses triangle {bad}", k == 0, None)
            bc = dict(self.base_bc)
            bc["interface"] = self.interface_velocity(x_new)
            try:
                fs = fstep.trial(t[step], x_new, step, prescribed=bc)
            except _FluidConvergenceError as error:
                return ("failed", f"the fluid step failed ({error})", k == 0, error)
            except ValueError as error:
                if "two different values" not in str(error):
                    raise
                raise ValueError(self._sliding_message(step, x_new)) from error
            load = _interface_force(fstep, fs, self.fluid, self.edges, self.rho, self.mu, self.on, iface_f, iface_s,
                                    pairs, n2s, share_tags=tuple(self.base_bc))
            try:
                ss = sstep.trial(t[step], load, step)
            except SolidConvergenceError as error:
                return ("failed", f"the solid step failed ({error})", k == 0, error)
            out = d_of(ss["u"])
            r = (out - d).ravel()
            size_ = max(float(np.linalg.norm(out)), 1e-14 * self.extent)
            norm = float(np.linalg.norm(r))
            change = norm / size_
            change_hist.append(change)
            if change <= self.tol:
                return ("converged", (fs, ss, load, x_new, res_hist, out_hist))
            if self.restarts and prev_norm is not None and norm > _RESTART_GROWTH * prev_norm:
                return ("failed", f"the interface residual grew {norm / prev_norm:.3g}-fold in one iteration",
                        False, None)
            prev_norm = norm
            if k == self.iteration_limit:
                return ("limit",)
            if coupling == "aitken":
                if prev_r is not None:
                    dr = r - prev_r
                    den = float(dr @ dr)
                    if den > 0:
                        omega = -omega * float(prev_r @ dr) / den
                prev_r = r
                d = d + omega * (out - d)
            else:
                res_hist.append(r)
                out_hist.append(out.ravel())
                V_cur = [res_hist[i] - res_hist[i - 1] for i in range(len(res_hist) - 1, 0, -1)]
                W_cur = [out_hist[i] - out_hist[i - 1] for i in range(len(out_hist) - 1, 0, -1)]
                V_cols = V_cur + [c for block in old_V for c in block]
                W_cols = W_cur + [c for block in old_W for c in block]
                del V_cols[len(r):], W_cols[len(r):]                  # at most as many columns as unknowns, newest kept
                while V_cols:
                    Q, Rm = np.linalg.qr(np.stack(V_cols, axis=1))
                    diag = np.abs(np.diag(Rm))
                    bad = np.nonzero(diag < _IQN_FILTER * max(float(diag.max()), np.finfo(float).tiny))[0]
                    if not len(bad):
                        break
                    drop = int(bad.max())                             # the oldest offending column
                    del V_cols[drop]
                    del W_cols[drop]
                if V_cols:
                    c = np.linalg.solve(Rm, -(Q.T @ r))
                    d = (out.ravel() + np.stack(W_cols, axis=1) @ c).reshape(d.shape)
                else:
                    d = d + omega * (out - d)
            if _update_hook is not None:
                d = _update_hook(step, attempt, k, d)

    def result(self):
        from .transient_navier_stokes import TransientNavierStokesResult
        fluid, n2f, n2s = self.fluid, self.n2f, self.n2s
        steps = len(self.velocities)
        t = self.t[:steps]
        Vf = np.array(self.velocities)
        flow = TransientNavierStokesResult(
            Mesh(self.X0.copy(), np.asarray(fluid.triangles).copy(), {k: v.copy() for k, v in fluid.boundary.items()},
                 {k: v.copy() for k, v in fluid.boundary_edges.items()}),
            readonly_copy(t), readonly_copy(np.stack([Vf[:, :n2f], Vf[:, n2f:]], axis=-1)), readonly_copy(self.edges),
            readonly_copy(np.array(self.pressures)), tuple(self.finals), int(sum(self.counts)),
            readonly_copy(np.array(self.coordinates)), readonly_copy(np.array(self.mesh_vel)))
        D, Vs = np.array(self.displacements), np.array(self.svel)
        solid_out = StVenantKirchhoffDynamic2DResult(
            mesh=self.solid, edges=readonly_copy(self.sstep.solid.space.edges), time=readonly_copy(t),
            displacement=readonly_copy(np.stack([D[:, :n2s], D[:, n2s:]], axis=-1)),
            velocity=readonly_copy(np.stack([Vs[:, :n2s], Vs[:, n2s:]], axis=-1)),
            kinetic_energy=readonly_copy(np.array(self.skin)), strain_energy=readonly_copy(np.array(self.sstrain)),
            newton_iterations=tuple(self.snewton))
        return TransientFsi2DResult(
            time=readonly_copy(t), flow=flow, solid=solid_out, fluid_node_map=readonly_copy(self.fmap),
            solid_node_map=readonly_copy(self.smap), coupling_iterations=tuple(self.iterations),
            coupling_histories=tuple(self.histories), coupling_restarts=tuple(self.restart_counts),
            fluid_kinetic_energy=readonly_copy(np.array(self.fke)), viscous_dissipation=readonly_copy(np.array(self.diss)),
            outflow_kinetic_flux=readonly_copy(np.array(self.flux)),
            interface_power_solid=readonly_copy(np.array(self.p_solid)),
            interface_power_fluid=readonly_copy(np.array(self.p_fluid)), load_power=readonly_copy(np.array(self.load)),
            energy_excess=float(max(self.excess)), inflow_kinetic_flux=readonly_copy(np.array(self.influx)))


def solve_transient_fsi_2d(mesh, *, mass_density, dynamic_viscosity, prescribed_velocity, youngs_modulus,
                           poisson_ratio, solid_mass_density, prescribed_displacement, time, body_force_density=None,
                           initial_velocity=None, initial_displacement=None, initial_solid_velocity=None,
                           fluid_region="fluid", solid_region="solid", coupling="iqn-ils", relative_tolerance=1e-6,
                           iteration_limit=100, reuse_steps=8, mesh_stiffness="area", restarts=2,
                           spectral_radius=None, consistent_start=False):
    """Transient fluid–structure interaction on one conforming mesh with a fluid and a solid region; returns a
    :class:`TransientFsi2DResult`.

    The fluid is the moving-mesh flow of ``galerkin.transient_navier_stokes`` (backward Euler first, BDF2 after, with
    its history kept between steps); the solid is the St. Venant–Kirchhoff Newmark step of
    ``solve_st_venant_kirchhoff_dynamic_2d``. Every time step is a partitioned Dirichlet–Neumann iteration on the
    displacement d of the interface nodes: the fluid mesh follows d by the Laplace extension of the steady coupling,
    the fluid's velocity on the interface is the mesh velocity there (the scheme's difference of the interface
    positions), the fluid's force on the interface (its step residual) loads the solid, and the solid's new
    interface displacement closes the loop. ``coupling`` "iqn-ils" (interface quasi-Newton with an inverse
    least-squares Jacobian, columns kept from the last ``reuse_steps`` steps and filtered by QR; relaxation 0.1 when
    there are none) or "aitken" (Aitken relaxation from 0.5 in every step). A step stops when the change of d is at
    most ``relative_tolerance`` of its size (or 1e-14 of the mesh's extent). An attempt whose interface residual grows
    more than tenfold between two iterates, or whose fluid or solid trial fails (a Newton failure, or a moved fluid
    mesh that inverts a triangle), restarts the step from the prediction with no columns and relaxation 0.1, at most
    ``restarts`` times per step (0: never; the step's count is in ``coupling_restarts``, and when nothing restarts
    the result is the same, bit for bit, as with 0). ``spectral_radius`` selects the solid's time integration as in
    ``solve_st_venant_kirchhoff_dynamic_2d`` (None, the default: Newmark's average acceleration; a number in [0, 1]:
    generalized-alpha, the fluid's force mixed between the two levels like any external force).
    ``consistent_start``: False (default) starts the solid from the acceleration in equilibrium with its own loads
    (no fluid force at time[0]); True solves the coupled accelerations at time[0] instead (the fluid's acceleration
    problem on the start mesh and the solid's, iterated by IQN-ILS on the interface acceleration to
    ``relative_tolerance``), so that a start loaded or moving begins with the fluid's force and added mass. More than
    ``iteration_limit`` iterations in an attempt, a
    failure after the last restart, or one at the prediction itself raise FsiConvergenceError naming the step and
    the cause (the fluid's or solid's own error chained); fluid and solid errors never escape on their own. The first step's prediction is d + dt v, later ones
    d + dt (3 v^n - v^(n-1)) / 2 from the solid velocity.

    mass_density, dynamic_viscosity: the fluid's constants; prescribed_velocity {tag: value or callable (x, y, t)}
    on the fluid's exterior boundary tags (the interface is set by the coupling; a fluid boundary without data is
    stress free). The fluid must have such a boundary: an incompressible fluid enclosed by prescribed velocities and
    a deforming solid has no solution, and is refused. youngs_modulus, poisson_ratio, solid_mass_density,
    prescribed_displacement {tag: value or callable (X, Y, t)} and body_force_density (the solid's, N/m^3) as in
    ``solve_st_venant_kirchhoff_dynamic_2d``. time: (S+1,) uniform instants, s. initial_velocity: the fluid's, an
    array at its P2 degrees of freedom or a callable (x, y) evaluated on the initial mesh (zero by default);
    initial_displacement, initial_solid_velocity: the solid's (N + E, 2) arrays (zero by default); the fluid mesh
    starts at the extension of the initial interface displacement. The solid's initial acceleration is in
    equilibrium with its own loads (no fluid force at time[0]). The fluid has no body force here."""
    for name, value in (("prescribed_velocity", prescribed_velocity), ("prescribed_displacement", prescribed_displacement),
                        ("body_force_density", body_force_density), ("initial_velocity", initial_velocity),
                        ("initial_displacement", initial_displacement), ("initial_solid_velocity", initial_solid_velocity),
                        ("time", time), ("iteration_limit", iteration_limit), ("reuse_steps", reuse_steps),
                        ("restarts", restarts), ("spectral_radius", spectral_radius)):
        refuse_text(name, value)
    from . import _transient_flow as _flow
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    rho = _positive(mass_density, "mass_density")
    mu = _positive(dynamic_viscosity, "dynamic_viscosity")
    lam, mus = _lame(youngs_modulus, poisson_ratio)
    rhos = _positive(solid_mass_density, "solid_mass_density")
    tol = _positive(relative_tolerance, "relative_tolerance")
    if coupling not in ("iqn-ils", "aitken"):
        raise ValueError('coupling must be "iqn-ils" or "aitken"')
    for name, value in (("iteration_limit", iteration_limit), ("reuse_steps", reuse_steps), ("restarts", restarts)):
        if isinstance(value, bool) or not isinstance(value, (int, np.integer)) or value < (1 if name == "iteration_limit" else 0):
            raise ValueError(f"{name} must be an integer >= {1 if name == 'iteration_limit' else 0}")
    if mesh_stiffness not in ("area", "uniform"):
        raise ValueError('mesh_stiffness must be "area" or "uniform"')
    if not isinstance(prescribed_velocity, Mapping):
        raise ValueError("prescribed_velocity must map boundary tags to velocities (m/s)")
    if "interface" in prescribed_velocity:
        raise ValueError('prescribed_velocity must not name "interface": the coupling sets the fluid velocity there '
                         "from the solid")
    t, dt = _flow.times(time)
    fluid, fmap = region_submesh(mesh, fluid_region)
    solid, smap = region_submesh(mesh, solid_region)
    _only_two_regions(mesh, fluid_region, solid_region)
    if "interface" not in fluid.boundary_edges:
        raise ValueError(f"the regions {fluid_region!r} and {solid_region!r} share no interface edges")
    exterior = [tag for tag in fluid.boundary_edges if tag != "interface"]
    open_tags = [tag for tag in exterior if tag not in prescribed_velocity]
    if not open_tags:
        raise ValueError(f"the fluid region {fluid_region!r} is enclosed: every one of its boundary tags "
                         f"{sorted(exterior)} has a prescribed velocity, and the deforming solid closes the rest; an "
                         "incompressible fluid there has no solution for a moving interface. Leave one boundary "
                         "without data (stress free)")
    # the kinetic energy carried through the boundaries with a prescribed velocity is not in the loads' work (the
    # reaction times the velocity), so the balance adds it
    inflow_tags = [tag for tag in exterior if tag in prescribed_velocity]
    coupled = _Coupling(fluid, fmap, solid, smap, t, dt, rho, mu, prescribed_velocity, open_tags, lam, mus, rhos,
                        prescribed_displacement, body_force_density, initial_velocity, initial_displacement,
                        initial_solid_velocity, coupling, tol, iteration_limit, reuse_steps, mesh_stiffness,
                        int(restarts), _spectral_radius(spectral_radius), _flag(consistent_start, "consistent_start"),
                        inflow_tags=inflow_tags)
    for step in range(1, len(t)):
        coupled.step(step)
    return coupled.result()


def interface_peak_2d(result, time_index=None):
    """The largest displacement magnitude (m) of the solid's interface vertices over the instants 0 … ``time_index`` (all
    when None) of a :class:`TransientFsi2DResult`."""
    solid_map = np.asarray(result.solid_node_map)
    shared = np.flatnonzero(np.isin(solid_map, np.asarray(result.fluid_node_map)))
    last = len(result.time) - 1 if time_index is None else int(time_index)
    return _time_step.peak(result.solid.displacement, shared, last)


def _time_step_others_2d(result, upto, start, kwargs):
    """The information-only quantities of the time-step check on a 2D run, up to instant ``upto``: the RMS of the
    largest interface displacement from the time ``start`` on, and the largest interface force magnitude (N/m)."""
    solid_map = np.asarray(result.solid_node_map)
    shared = np.flatnonzero(np.isin(solid_map, np.asarray(result.fluid_node_map)))
    sizes = _time_step.magnitudes(result.solid.displacement, shared, upto)
    force = fluid_boundary_force_history(result.flow, ["interface"], mass_density=kwargs["mass_density"],
                                         dynamic_viscosity=kwargs["dynamic_viscosity"],
                                         prescribed_velocity=kwargs["prescribed_velocity"])[:upto]
    return {"last_window": _time_step.window_rms(np.asarray(result.time)[:upto + 1], sizes, start),
            "force": float(np.max(np.linalg.norm(force, axis=1))) if len(force) else None}


def check_time_step_2d(mesh, result, *, arguments, sudden_inflow=False):
    """The time-step check of a transient 2D run (``galerkin._fsi_time_step``): ``result`` is what
    ``solve_transient_fsi_2d(mesh, **arguments)`` returned. Solves the case once more at twice the step and returns a
    ``TimeStepCheck`` whose ``codes`` are the (code, text) to report; the run's arrays are not touched."""
    period = solid_first_period_2d(mesh, youngs_modulus=arguments["youngs_modulus"],
                                   poisson_ratio=arguments["poisson_ratio"],
                                   solid_mass_density=arguments["solid_mass_density"],
                                   prescribed_displacement=arguments["prescribed_displacement"],
                                   solid_region=arguments.get("solid_region", "solid"))
    return _time_step.check_time_step(lambda **kw: solve_transient_fsi_2d(mesh, **kw), arguments,
                                      lambda upto: interface_peak_2d(result, upto), interface_peak_2d,
                                      first_period=period, sudden=sudden_inflow,
                                      fine_others_of=lambda upto, start: _time_step_others_2d(
                                          result, upto, start, arguments),
                                      coarse_others_of=lambda coarse, start: _time_step_others_2d(
                                          coarse, len(coarse.time) - 1, start, arguments))
