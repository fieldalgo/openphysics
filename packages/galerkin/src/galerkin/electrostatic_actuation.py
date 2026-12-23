# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Electrostatic actuation of an elastic electrode in 2D: voltage-displacement curves and pull-in.

A conducting solid at the voltage V faces a grounded electrode across a gap. The electric force bends the solid, the
gap closes and the force grows; above the pull-in voltage no equilibrium exists. Everything is per metre of depth and
lives on one conforming reference mesh with a solid region and a gap region.

- Solid: plane-strain St. Venant-Kirchhoff (geometrically nonlinear, linear material law), P2 displacement.
- Gap: P2 potential on the deformed gap, pulled back to the reference mesh,
  ``W* = 1/2 int eps J |F^-T grad phi|^2`` with ``F = I + grad u``.
- Gap displacement: a Laplace extension of the surface displacement, element stiffness 1/area (or uniform), held by a
  multiplier.

All three follow from one potential, ``U(u) - W*(u, phi; V)``, whose stationary point is solved by Newton's method with
the exact tangent. The force on the solid is therefore the exact derivative of the discrete co-energy, the motion of
the gap's interior nodes included; it is not the sum of the nodal forces of one element layer.

The curve starts at V = 0 and is followed by pseudo-arc-length steps in (surface displacement / gap, V^2). Pull-in is
the first maximum of V on it, located by root finding on the slope along the arc. Stability is decided at every state by
counting the negative eigenvalues of the condensed stiffness, without a search, and the state where it is first lost
is located too.
States asked for by voltage are found on the curve before both, never by a jump. A state is returned only when Newton's method
converged to it. Stability is judged over the surface motions the mesh resolves and, for shorter waves, point by point from
the local strain and field, because the shortest motions of a mesh are wrong on every refinement (_surface_waves).

solve_electrostatic_actuation_modes_2d gives the natural frequencies of small vibration about such a state with the voltage
held. The bias softens the solid through the force that grows as the gap closes, and stiffens it through stretching; the
square of the lowest frequency reaches zero where stability is lost. At a fixed charge the frequencies differ; they are
not computed.

Internally all lengths are divided by one length of the mesh, stresses by Young's modulus and potentials by V, so the
result does not depend on the units of the model. NumPy and SciPy only. The contract is
docs/packages/galerkin/electrostatic_actuation.md.
"""
import warnings
from collections.abc import Mapping
from dataclasses import dataclass
from functools import lru_cache
from types import MappingProxyType
from typing import NamedTuple

import numpy as np
import scipy.sparse as sp
from scipy.constants import epsilon_0
from scipy.optimize import brentq
from scipy.sparse.linalg import splu

from . import _actuation_vibration as _vibration
from . import _p2_geometry as _p2
from . import _surface_waves as _waves
from ._public import ResultSurface, refuse_text
from ._rigid_parts import free_motions_2d, separate_parts_2d
from .core.checks import positive_integer, readonly_copy
from .core.quadrature import triangle_symmetric_rule
from .mesh import Mesh
from ._wording import told_apart

__all__ = ["UnjudgedMotionWarning", "ActuationConvergenceError", "PullInError", "ElectrostaticActuation2DResult",
           "ElectrostaticActuationModes2DResult", "solve_electrostatic_actuation_2d", "electrostatic_actuation_path_2d",
           "solve_electrostatic_actuation_modes_2d"]

_COMPLEX = 1e-30                    # the complex step
_NEWTON_STEP = 1e-7                 # the last Newton step, relative: its error is of the order of its square
_NEWTON_MAX = 12
_STEP_MAX = 0.05                    # the largest arc step (surface displacement / gap)
_STEP_MIN = 1e-5
_LIMIT_WIDTH = 1e-6                 # how closely the loss of stability is located along the curve (travel)
_PULL_IN_MARGIN = 1e-4              # stability is checked this far before pull-in; V differs there by about 1e-8
_STATES_MAX = 2000                  # a curve that has not reached an end by then is reported as failed
_RULE = triangle_symmetric_rule(6)


SYMMETRY_NOTE = ("stable within the symmetry of the model only: a sliding_boundary, or a side of the solid held in some directions only, may be "
                 "a plane of symmetry. Motions that are not symmetric about it, such as tilting, are not judged and may lose their stability "
                 "at a lower voltage; the whole structure shows them")


#: a motion with an unresolved share from here on, where it is first lost, is one of single elements if the solid itself ripples
_SINGLE_ELEMENTS = 0.5
# A curve that ended before any limit is followed on to this travel when a motion taken for one of single elements has been lost
_LOOK_ON_TO = 0.9
_NEAR_THE_MAXIMUM = 0.05            # and nothing is said when it is lost this close to the voltage maximum


class UnjudgedMotionWarning(RuntimeWarning):
    """A state is called stable although a motion has lost its stiffness that this mesh resolves too poorly to tell a motion of the solid
    from an error of the mesh. The limit may be too high, on the unsafe side; give each overhang at least two
    cells along it and the air beside it shorter ones, and avoid distorted cells: those can also raise it falsely, and refining alone does not help."""


class ActuationConvergenceError(RuntimeError):
    """The curve could not be continued: ``path`` holds the result up to the last converged state."""

    def __init__(self, message, path=None):
        super().__init__(message)
        self.path = path


class PullInError(ValueError):
    """No stable equilibrium at a requested voltage: it is above the voltage maximum of the curve (pull-in), or above
    the lower voltage at which another mode loses its stiffness. ``path`` holds the curve, with ``pull_in_index`` and
    ``stability_limit_index``."""

    def __init__(self, message, path=None):
        super().__init__(message)
        self.path = path


@dataclass(frozen=True, eq=False)
class ElectrostaticActuation2DResult(ResultSurface):
    """Equilibria of an electrostatically actuated solid, per metre of depth, in the order of the curve.

    mesh: the reference mesh; edges (E, 2): its edges, whose midpoints follow the nodes in every P2 array;
    electric_potential (S,) V: the solid's voltage against the ground (>= 0); displacement (S, N + E, 2) m, in the solid
    the motion of the material and in the gap that of the mesh; charge_per_depth (S,) C/m on the solid;
    reaction_force_per_depth (S, 2) N/m: the force of the supports on the solid, minus the total electric force on it
    (loads that only push the solid against a gap wall in the wall's normal direction are left out); travel (S,):
    the largest displacement of the solid's surface over ``gap`` (m), the smallest initial distance between it and the
    ground; stable (S,) bool: whether no resolved motion and no short wave has lost its stiffness at a fixed voltage (false
    also at the pull-in and stability-limit states and where V falls along the curve); resolved_unstable_modes (S,) int:
    the number of negative eigenvalues of the solid's tangent stiffness, with the field and the gap condensed, over the
    surface motions with wavelengths of at least twice the longest edge of the elements there, motions of the body such as
    a tilt included; short_wave_stiffness (S,): the
    smallest stiffness of a surface wave much shorter than the solid and the gap, over its wavenumber and Young's
    modulus, from the local strain and field at the surface (infinite when no point is far enough from a corner);
    unstable_modes (S,) int and stiffness_eigenvalue (S,): the number of negative eigenvalues, and the smallest one of the
    stiffness condensed onto the surface over Young's modulus, for all motions of the mesh, single elements included: a
    mesh diagnostic, not the criterion; pull_in_index: the index of the voltage maximum, or None when the curve has
    none up to its end; stability_limit_index: the index of the last state before stability is first lost, or None. The
    two are the same state unless another mode, such as surface ripples, gives way before the voltage has its maximum:
    the stability limit is then the usable limit, and it is the lower of the two voltages. stability_limit_reason:
    "pull_in", "resolved_motions" or "short_waves" (None without a limit); mesh_stability_limit_electric_potential (V): the
    limit over all motions of the mesh, or None; its distance from the stability limit is an error of the mesh, which
    refining need not reduce; surface_edges_near_corners: of the surface_edge_count edges of the surface, those within two edges of a corner of more than 30
    degrees, where short waves are not judged (the field or the stress is singular there); longest_surface_element_edge (m):
    of the elements at the surface, on both of its sides, and their neighbours. symmetry_note: with a sliding_boundary or a
    side of the solid held in one direction only, that
    "stable" means stable within that symmetry; otherwise None. unjudged_motion_electric_potential (V): the voltage
    from which a motion has lost its stiffness that the mesh resolves too poorly to judge, or None: states above it are
    called stable and the limit may be too high (UnjudgedMotionWarning); stability_limit_electric_potential is not lowered to it."""
    mesh: Mesh
    edges: np.ndarray
    electric_potential: np.ndarray
    displacement: np.ndarray
    charge_per_depth: np.ndarray
    reaction_force_per_depth: np.ndarray
    travel: np.ndarray
    gap: float
    unstable_modes: np.ndarray
    resolved_unstable_modes: np.ndarray
    short_wave_stiffness: np.ndarray
    stable: np.ndarray
    stiffness_eigenvalue: np.ndarray
    pull_in_index: object
    stability_limit_index: object
    stability_limit_reason: object
    mesh_stability_limit_electric_potential: object
    surface_edge_count: int
    surface_edges_near_corners: int
    longest_surface_element_edge: float
    symmetry_note: object = None
    unjudged_motion_electric_potential: object = None

    PER_DEPTH_KIND = "charges"
    UNITS = MappingProxyType({"electric_potential": "V", "displacement": "m", "charge_per_depth": "C/m",
                              "reaction_force_per_depth": "N/m", "gap": "m",
                              "mesh_stability_limit_electric_potential": "V", "longest_surface_element_edge": "m",
                              "unjudged_motion_electric_potential": "V"})

    @property
    def pull_in_electric_potential(self):
        """The maximum of the voltage on the curve (V), or None."""
        return None if self.pull_in_index is None else float(self.electric_potential[self.pull_in_index])

    @property
    def stability_limit_electric_potential(self):
        """The voltage at which the solid first loses its stability (V), at most the pull-in voltage; or None."""
        return (None if self.stability_limit_index is None
                else float(self.electric_potential[self.stability_limit_index]))


@dataclass(frozen=True, eq=False)
class ElectrostaticActuationModes2DResult(ResultSurface):
    """Small vibration about the static states ``static``, one row per voltage, lowest frequency first.

    frequency (S, m) Hz; mode_shapes (S, m, N + E, 2): displacement of the solid at the nodes and edge midpoints
    of ``static`` with unit generalized mass per metre of depth, zero in the gap; their sign, and the basis of a repeated
    frequency, have no meaning. unbiased_frequency (m,) Hz: those at zero voltage. unresolved_fraction (S, m):
    the share of a mode's squared surface motion in waves shorter than twice the longest edge of the elements at the
    surface: near one, the mode is a motion of single elements and an error of the mesh. relative_residual (S, m): the norm of
    phi - (2 pi f)^2 K_c^-1 M phi, for phi of unit norm, in the mass norm."""
    static: ElectrostaticActuation2DResult
    frequency: np.ndarray
    mode_shapes: np.ndarray
    unbiased_frequency: np.ndarray
    unresolved_fraction: np.ndarray
    relative_residual: np.ndarray

    PER_DEPTH_KIND = "modal masses"
    UNITS = MappingProxyType({"frequency": "Hz", "mode_shapes": "(m/kg)^(1/2)",
                              "unbiased_frequency": "Hz"})


# ============================================================================= element energies

def _solid_stress(F, lam, mu):
    """The first Piola-Kirchhoff stress of St. Venant-Kirchhoff; F and the result hold (xx, xy, yx, yy) first."""
    a, b, c, d = F
    exx, eyy, exy = 0.5*(a*a + c*c - 1), 0.5*(b*b + d*d - 1), 0.5*(a*b + c*d)
    tr = lam*(exx + eyy)
    sxx, syy, sxy = tr + 2*mu*exx, tr + 2*mu*eyy, 2*mu*exy
    return np.stack([a*sxx + b*sxy, a*sxy + b*syy, c*sxx + d*sxy, c*sxy + d*syy])


def _field_flux(q):
    """The derivatives of ``J |F^-T grad phi|^2 / 2`` to (F_xx, F_xy, F_yx, F_yy, phi_x, phi_y)."""
    a, b, c, d, px, py = q
    J = a*d - b*c
    g1, g2 = d*px - c*py, a*py - b*px
    W = 0.5*(g1*g1 + g2*g2)/J
    return np.stack([(g2*py - W*d)/J, (W*c - g2*px)/J, (W*b - g1*py)/J, (g1*px - W*a)/J,
                     (g1*d - g2*b)/J, (g2*a - g1*c)/J])


def _derivative(function, q):
    """(m, m, ...) d function_i / d q_j by the complex step."""
    out = np.empty((len(q),) + q.shape)
    for j in range(len(q)):
        z = q.astype(complex)
        z[j] += 1j*_COMPLEX
        out[:, j] = function(z).imag/_COMPLEX
    return out


@lru_cache(maxsize=256)
def _contraction(subscripts, shapes):
    return np.einsum_path(subscripts, *(np.empty(shape) for shape in shapes), optimize=True)[0]


def _einsum(subscripts, *operands):
    """``np.einsum(.., optimize=True)`` with its order of contraction, the same for the same shapes, looked up once."""
    return np.einsum(subscripts, *operands, optimize=_contraction(subscripts, tuple(a.shape for a in operands)))


class _Block:
    """The P2 elements of one region: gradient operator, weights and scatter indices."""

    def __init__(self, mesh, space, chosen, unknowns):
        sub = Mesh(np.asarray(mesh.nodes), np.asarray(mesh.triangles)[chosen], {})
        grad, area, _b, _w, _p = _p2.affine_geometry(sub)
        bary, weights = _RULE
        G = _p2.basis_gradients(grad, bary)                                 # (T, Q, 6, 2)
        self.cells = space.cells[chosen]
        self.area = area
        self.w = area[:, None]*weights[None, :]
        n = space.size
        self.dofs = np.concatenate([self.cells + k*n for k in range(unknowns)], axis=1)
        T, Q = self.w.shape
        self.B = np.zeros((T, Q, 2*unknowns, 6*unknowns))                   # gradients in the order (u_x,x u_x,y ...)
        for k in range(unknowns):
            for d in range(2):
                self.B[:, :, 2*k + d, 6*k:6*k + 6] = G[..., d]
        self.G = G
        m = 6*unknowns
        self.rows, self.cols = np.repeat(self.dofs, m, axis=1).ravel(), np.tile(self.dofs, (1, m)).ravel()

    def gradients(self, z):
        return np.moveaxis(np.einsum("tqij,tj->tqi", self.B, z[self.dofs]), -1, 0)

    def vector(self, p, size):
        local = _einsum("tq,itq,tqij->tj", self.w, p, self.B)
        return np.bincount(self.dofs.ravel(), weights=local.ravel(), minlength=size)

    def matrix(self, D, size):
        DB = _einsum("tq,iktq,tqkj->tqij", self.w, D, self.B)
        local = _einsum("tqia,tqib->tab", self.B, DB)
        return sp.csr_matrix((local.ravel(), (self.rows, self.cols)), (size, size))


# ============================================================================= the discrete problem

def _positive(value, name):
    refuse_text(name, value)
    if (isinstance(value, (bool, np.bool_)) or np.ndim(value) or not np.isreal(value) or not np.isfinite(value)
            or value <= 0):
        raise ValueError(f"{name} must be a finite real number > 0")
    return float(value)


def _edge_dofs(space, edges):
    edges = np.sort(np.asarray(edges, dtype=int).reshape(-1, 2), axis=1)
    return np.array(sorted(set(edges.ravel().tolist()) | {space.edge_dof[tuple(e)] for e in edges.tolist()}), dtype=int)


class _Model:
    """The nondimensional equations. Unknowns: displacement (2 n), potential over V (n), multiplier (2 n); parameter
    beta = eps0 V^2 / (E L^2)."""

    def __init__(self, mesh, *, youngs_modulus, poisson_ratio, relative_permittivity, ground, prescribed_displacement,
                 solid_region, gap_region, sliding_boundary, mesh_stiffness):
        if not isinstance(mesh, Mesh):
            raise ValueError("mesh must be a galerkin.mesh.Mesh")
        names = list(mesh.region_names or ())
        for label, name in (("solid_region", solid_region), ("gap_region", gap_region)):
            if name not in names:
                raise ValueError(f"{label} {name!r} is not one of the mesh's region_names {names}")
        if len(names) != 2 or solid_region == gap_region:
            raise ValueError("the mesh must have exactly two regions, the solid and the gap")
        self.mesh = mesh
        self.E = _positive(youngs_modulus, "youngs_modulus")
        refuse_text("poisson_ratio", poisson_ratio)
        nu = float(poisson_ratio)
        if not -1.0 < nu < 0.5:
            raise ValueError("poisson_ratio must lie in (-1, 0.5)")
        self.eps_r = _positive(relative_permittivity, "relative_permittivity")
        lam, mu = nu/((1 + nu)*(1 - 2*nu)), 0.5/(1 + nu)                    # over E
        nodes, tri = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.triangles)
        self.L = float(np.max(np.ptp(nodes, axis=0)))
        if not np.isfinite(self.L) or self.L <= 0:
            raise ValueError("mesh coordinates must be finite and span a positive length")
        X = (nodes - nodes.min(axis=0))/self.L
        unit = Mesh(X, tri, {})
        space = self.space = _p2.space(unit)
        n = self.n = space.size
        self.points = np.concatenate([X, X[space.edges].mean(axis=1)])
        in_solid = np.asarray(mesh.regions) == names.index(solid_region)
        self.solid, self.field = _Block(unit, space, in_solid, 2), _Block(unit, space, ~in_solid, 3)
        self.stress = lambda F: _solid_stress(F, lam, mu)

        # boundary of the regions
        edges = np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
        owner = np.tile(in_solid, 3)
        unique, inverse, counts = np.unique(edges, axis=0, return_inverse=True, return_counts=True)
        solids = np.bincount(inverse.reshape(-1), weights=owner, minlength=len(unique))
        surface_edges = unique[(counts == 2) & (solids == 1)]
        surface = _edge_dofs(space, surface_edges)
        gap_exterior = {tuple(e) for e in unique[(counts == 1) & (solids == 0)].tolist()}
        if not len(surface):
            raise ValueError("the solid and the gap share no edges")
        self.surface = surface
        solid_dofs, field_dofs = np.unique(self.solid.cells), np.unique(self.field.cells)

        # potential: 1 on the solid's surface, 0 on the ground
        ground = np.unique(np.asarray(ground))
        if not ground.size or ground.dtype.kind not in "iu" or ground.min() < 0 or ground.max() >= len(nodes):
            raise ValueError("ground must be a nonempty set of node ids")
        member = np.zeros(len(nodes), dtype=bool)
        member[ground] = True
        ground = np.concatenate([ground, len(nodes) + np.flatnonzero(np.all(member[space.edges], axis=1))])
        if not np.all(np.isin(ground, field_dofs)):
            raise ValueError("ground nodes must lie on the gap region")
        if np.any(np.isin(ground, surface)):
            raise ValueError("the ground must not touch the solid")
        ground_edges = np.array([e for e in gap_exterior if member[e[0]] and member[e[1]]], dtype=int).reshape(-1, 2)
        if not len(ground_edges):
            raise ValueError("ground must hold at least one exterior edge of the gap")

        size = self.size = 5*n
        start = np.zeros(size)
        free = np.zeros(size, dtype=bool)
        for k in (0, 1):
            free[solid_dofs + k*n] = True
        self._hold_solid(prescribed_displacement, free, set(solid_dofs.tolist()))
        self._check_supports(free, tri, in_solid, ground, surface)
        moving = self._moving_gap(sliding_boundary, gap_exterior, surface, field_dofs)
        for k in (0, 1):
            free[moving[k] + k*n] = True
            free[moving[k] + (3 + k)*n] = True
        potential = np.setdiff1d(field_dofs, np.concatenate([surface, ground]))
        free[potential + 2*n] = True
        start[surface + 2*n] = 1.0
        self.free = np.flatnonzero(free)
        self.solid_free = np.flatnonzero(np.isin(self.free, np.concatenate([solid_dofs, solid_dofs + n])))
        self.start = start
        self.solid_nodes = solid_dofs
        # surface nodes at a gap wall that is not parallel to axis k: a motion along k there is no motion of the solid
        self.at_wall = []
        for k in (0, 1):
            crossing = [e for e in gap_exterior if not (member[e[0]] and member[e[1]])
                        and abs(self.points[e[0], 1 - k] - self.points[e[1], 1 - k]) > 1e-12]
            touched = _edge_dofs(space, np.array(crossing)) if crossing else np.zeros(0, dtype=int)
            self.at_wall.append(np.intersect1d(surface, touched))
        on_surface = np.isin(self.free, np.concatenate([surface, surface + n]))
        self.surface_free, self.surface_other = np.flatnonzero(on_surface), np.flatnonzero(~on_surface)
        self.solid_inside = np.setdiff1d(self.solid_free, self.surface_free)
        self._set_surface(surface_edges)

        # the extension: K over the gap, its rows kept only where the gap's nodes are free to move
        if mesh_stiffness not in ("area", "uniform"):
            raise ValueError('mesh_stiffness must be "area" or "uniform"')
        f = self.field
        weight = f.w/f.area[:, None] if mesh_stiffness == "area" else f.w/np.mean(f.area)
        local = _einsum("tq,tqid,tqjd->tij", weight, f.G, f.G)
        K = sp.coo_matrix((local.ravel(), (np.repeat(f.cells, 6, axis=1).ravel(), np.tile(f.cells, (1, 6)).ravel())),
                          (n, n)).tocsr()
        rows = []
        for k in (0, 1):
            keep = np.zeros(n)
            keep[moving[k]] = 1.0
            rows.append(sp.diags(keep) @ K)
        self.C = sp.block_diag(rows, format="csr")                          # (2n, 2n)
        zero = sp.csr_matrix((n, n))
        self.constraint = sp.bmat([[None, None, self.C.T], [None, zero, None], [self.C, None, None]], format="csr")

        a, b = self.points[ground_edges[:, 0]], self.points[ground_edges[:, 1]]
        p = self.points[surface][:, None, :]
        t = np.clip(np.einsum("spd,pd->sp", p - a[None], b - a)/np.einsum("pd,pd->p", b - a, b - a), 0, 1)
        self.gap = float(np.min(np.linalg.norm(p - (a[None] + t[..., None]*(b - a)[None]), axis=-1)))
        self._set_scales()

    def _set_surface(self, edges):
        edges = np.column_stack([edges, [self.space.edge_dof[tuple(e)] for e in edges.tolist()]])
        moving = self.free[self.surface_free]
        size = _waves.local_size(self.points, edges, self.solid.cells, self.field.cells)
        self.resolved = _waves.resolved_motions(self.points, edges, self.surface,
                                                np.stack([moving // self.n, moving % self.n], axis=1), size)
        self.surface_element_size = float(size.max())*self.L
        self.surface_points = _waves.SurfacePoints(self.points, edges, self.solid.cells, self.field.cells)

    def _hold_solid(self, prescribed, free, solid):
        refuse_text("prescribed_displacement", prescribed)
        if not isinstance(prescribed, Mapping) or not prescribed:
            raise ValueError("prescribed_displacement must map boundary tags of the solid to (0 or None, 0 or None)")
        for tag, value in prescribed.items():
            if tag not in self.mesh.boundary_edges:
                raise ValueError(f"prescribed_displacement tag {tag!r} is not a tag of mesh.boundary_edges")
            try:
                pair = tuple(value)
                fine = len(pair) == 2 and all(v is None or float(v) == 0.0 for v in pair)
            except (TypeError, ValueError):
                fine = False
            if not fine:
                raise ValueError(f"prescribed_displacement[{tag!r}] must be a pair of 0 (held) or None (free)")
            dofs = _edge_dofs(self.space, self.mesh.boundary_edges[tag])
            if not set(dofs.tolist()) <= solid:
                raise ValueError(f"prescribed_displacement tag {tag!r} is not on the solid")
            for k, v in enumerate(pair):
                if v is not None:
                    free[dofs + k*self.n] = False
        # a side held in one direction only may be a plane of symmetry, whether or not the gap slides along it
        middles = np.array([self.space.edge_dof[tuple(e)] for tag in prescribed for e in np.sort(np.asarray(
            self.mesh.boundary_edges[tag], dtype=int).reshape(-1, 2), axis=1).tolist()], dtype=int)
        self.partly_held = bool(np.any(free[middles] != free[middles + self.n]))

    def _check_supports(self, free, tri, in_solid, ground, surface):
        """Every connected part of the solid must be held against its three rigid motions; every part of the gap must
        touch an electrode."""
        from scipy.sparse.csgraph import connected_components
        n = len(self.mesh.nodes)
        for cells, solid in ((tri[in_solid], True), (tri[~in_solid], False)):
            graph = sp.coo_matrix((np.ones(3*len(cells)), (cells.ravel(), np.roll(cells, 1, axis=1).ravel())), (n, n))
            labels = connected_components(graph, directed=False)[1]
            for label in np.unique(labels[cells]):
                part = np.flatnonzero(labels == label)
                if solid:
                    x = self.points[part] - self.points[part].mean(axis=0)
                    x = x/np.max(np.abs(x))
                    one, none = np.ones(len(part)), np.zeros(len(part))
                    rows = np.concatenate([np.stack([one, none, -x[:, 1]], 1)[~free[part]],
                                           np.stack([none, one, x[:, 0]], 1)[~free[part + self.n]]])
                    if len(rows) < 3 or np.linalg.svd(rows, compute_uv=False)[-1] < 1e-9:
                        raise ValueError("prescribed_displacement leaves a part of the solid free to move rigidly")
                elif not np.any(np.isin(part, ground)) and not np.any(np.isin(part, surface)):
                    raise ValueError("a part of the gap touches neither electrode")
        # parts of one component that meet at a node only turn about it: the solid's stiffness is singular at 0 V
        cells = tri[in_solid]
        owner = np.full(n, -1)
        owner[cells] = np.arange(len(cells))[:, None]
        held = [np.flatnonzero(~free[k*self.n:k*self.n + n] & (owner >= 0)) for k in (0, 1)]
        nodes = np.concatenate(held)
        loose, moving = free_motions_2d(self.points[:n], cells, separate_parts_2d(cells, n),
                                        (self.points[nodes], np.repeat([0, 1], [len(h) for h in held]), owner[nodes]))
        if loose:
            count = sum(loose.values())
            x, y = np.asarray(self.mesh.nodes)[np.unique(cells[moving])].mean(axis=0)
            raise ValueError(f"prescribed_displacement leaves {count} free motion{'s' if count > 1 else ''} of parts of the solid that "
                             f"meet the rest only at a point (one about x = {x:.6g} m, y = {y:.6g} m): join such a part to the "
                             "rest by an edge or hold a tagged edge of it")

    def _moving_gap(self, sliding, exterior, surface, field_dofs):
        """Per axis, the gap's dofs that follow the extension: the interior, and along ``sliding`` walls."""
        sliding = (sliding,) if isinstance(sliding, str) else tuple(sliding or ())
        fixed = _edge_dofs(self.space, np.array(sorted(exterior), dtype=int)) if exterior else np.zeros(0, dtype=int)
        walls = [np.zeros(0, dtype=int), np.zeros(0, dtype=int)]
        held = [set(), set()]
        slid = set()
        self.slides = len(sliding) > 0
        for tag in sliding:
            if tag not in self.mesh.boundary_edges:
                raise ValueError(f"sliding_boundary tag {tag!r} is not a tag of mesh.boundary_edges")
            for e in np.sort(np.asarray(self.mesh.boundary_edges[tag], dtype=int).reshape(-1, 2), axis=1).tolist():
                if tuple(e) not in exterior:
                    raise ValueError(f"sliding_boundary tag {tag!r} is not on the exterior boundary of the gap")
                slid.add(tuple(e))
        for k in (0, 1):
            along = [e for e in slid
                     if abs(self.points[e[0], 1 - k] - self.points[e[1], 1 - k]) <= 1e-12]     # parallel to axis k
            if along:
                walls[k] = _edge_dofs(self.space, np.array(along))
        if len(slid) and not np.array_equal(np.union1d(*walls), _edge_dofs(self.space, np.array(sorted(slid)))):
            raise ValueError("sliding_boundary edges must be parallel to the x or the y axis")
        rest = np.array(sorted(exterior - slid), dtype=int).reshape(-1, 2)
        for k in (0, 1):
            held[k] = set(_edge_dofs(self.space, rest).tolist()) if len(rest) else set()
            held[k] |= set(walls[1 - k].tolist())
        inside = np.setdiff1d(field_dofs, np.concatenate([fixed, surface]))
        return [np.setdiff1d(np.concatenate([inside, walls[k]]),
                             np.concatenate([np.array(sorted(held[k]), dtype=int), surface])) for k in (0, 1)]

    # -- equations ---------------------------------------------------------------------------

    def _kinematics(self, z):
        F = self.solid.gradients(z)
        F[0] += 1.0
        F[3] += 1.0
        q = self.field.gradients(z)
        q[0] += 1.0
        q[3] += 1.0
        return F, q

    def inverted(self, z):
        """Whether an element of the gap or the solid is folded, at the quadrature points or the vertices."""
        F, q = self._kinematics(z)
        if np.any(q[0]*q[3] - q[1]*q[2] <= 0) or np.any(F[0]*F[3] - F[1]*F[2] <= 0):
            return True
        x = self.points + np.stack([z[:self.n], z[self.n:2*self.n]], axis=1)
        for cells in (self.solid.cells, self.field.cells):
            p = x[cells[:, :3]]
            d1, d2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
            if np.any(d1[:, 0]*d2[:, 1] - d1[:, 1]*d2[:, 0] <= 0):
                return True
        return False

    def field_vector(self, z):
        return self.eps_r*self.field.vector(_field_flux(self._kinematics(z)[1]), self.size)

    def residual(self, z, beta):
        """The gradient of U - beta W* + multiplier . C u; the potential's rows divided by -beta."""
        F, q = self._kinematics(z)
        r = self.solid.vector(self.stress(F), self.size)
        f = self.eps_r*self.field.vector(_field_flux(q), self.size)
        n = self.n
        r[:2*n] -= beta*f[:2*n]
        r[2*n:3*n] = f[2*n:3*n]
        r += self.constraint @ z
        return r

    def reaction(self, z, beta):
        """(2,) the force of the supports on the solid over E L: the residual at its held degrees of freedom."""
        full = self.residual(z, beta)
        inner = self.solid.vector(self.stress(self._kinematics(z)[0]), self.size)
        out = np.zeros(2)
        for k in (0, 1):
            force = full[self.solid_nodes + k*self.n]
            walled = np.isin(self.solid_nodes, self.at_wall[k])
            force[walled] = inner[self.solid_nodes[walled] + k*self.n]
            held = ~np.isin(self.solid_nodes + k*self.n, self.free)
            out[k] = np.sum(force[held])
        return out

    def tangent(self, z, beta):
        """(K, d residual / d beta) on the free unknowns."""
        F, q = self._kinematics(z)
        n = self.n
        K = self.solid.matrix(_derivative(self.stress, F), self.size)
        H = self.eps_r*self.field.matrix(_derivative(_field_flux, q), self.size)
        scale = np.zeros(self.size)
        scale[:2*n], scale[2*n:3*n] = -beta, 1.0
        K = (K + sp.diags(scale) @ H + self.constraint).tocsr()[self.free][:, self.free]
        d = np.zeros(self.size)
        d[:2*n] = -(self.eps_r*self.field.vector(_field_flux(q), self.size))[:2*n]
        return K, d[self.free]

    def energy(self, z):
        """(U, W*) over E L^2 and eps0 V^2."""
        F, q = self._kinematics(z)
        P = self.stress
        # U = int S : E / 2 from the Piola stress: S = F^-1 P
        p = P(F)
        J = F[0]*F[3] - F[1]*F[2]
        s = np.stack([F[3]*p[0] - F[1]*p[2], F[3]*p[1] - F[1]*p[3], F[0]*p[2] - F[2]*p[0], F[0]*p[3] - F[2]*p[1]])/J
        e = np.stack([0.5*(F[0]**2 + F[2]**2 - 1), 0.5*(F[0]*F[1] + F[2]*F[3]), 0.5*(F[0]*F[1] + F[2]*F[3]),
                      0.5*(F[1]**2 + F[3]**2 - 1)])
        J = q[0]*q[3] - q[1]*q[2]
        g1, g2 = q[3]*q[4] - q[2]*q[5], q[0]*q[5] - q[1]*q[4]
        return (float(np.sum(self.solid.w*0.5*np.sum(s*e, axis=0))),
                float(self.eps_r*np.sum(self.field.w*0.5*(g1*g1 + g2*g2)/J)))

    # -- scales, solves ----------------------------------------------------------------------

    def _set_scales(self):
        """The potential at V = 0 and the parameter at which the linear response would move the surface by the gap."""
        z = self.start.copy()
        K, d = self.tangent(z, 0.0)
        step = self.factor(K).solve(-self.residual(z, 0.0)[self.free])
        only = self.free[(self.free >= 2*self.n) & (self.free < 3*self.n)]   # u = 0 there exactly
        full = np.zeros(self.size)
        full[self.free] = step
        z[only] += full[only]
        self.start = z
        K, d = self.tangent(z, 0.0)
        rate = np.zeros(self.size)
        rate[self.free] = self.factor(K).solve(-d)
        largest = np.max(self.travel_of(rate))
        if not np.isfinite(largest) or largest <= 0:
            raise ValueError("the electric force does not move the solid's surface")
        self.beta_scale = 1.0/largest
        count = np.zeros(self.size)
        count[self.surface] = count[self.surface + self.n] = 1.0/(self.gap**2*len(self.surface))
        self.metric = count[self.free]                                      # mean square surface displacement / gap^2

    @staticmethod
    def factor(K):
        try:
            return splu(K.tocsc())
        except RuntimeError as exc:
            raise ValueError("singular stiffness of the actuated solid") from exc

    def travel_of(self, z):
        return np.hypot(z[self.surface], z[self.surface + self.n])/self.gap

    def bordered(self, K, d, tangent_z, tangent_b):
        row = sp.csr_matrix((self.metric*tangent_z)[None, :])
        # the parameter column and the arc row are scaled so that every block is of order one
        A = sp.bmat([[K, sp.csr_matrix((d*self.beta_scale)[:, None])], [row, np.array([[tangent_b]])]], format="csc")
        return splu(A)

    def stability(self, z, beta):
        """(number of negative eigenvalues of the solid's tangent with the gap and the potential condensed, smallest
        eigenvalue of its surface stiffness), over all motions of the mesh."""
        check = self.check(z, beta)
        return check.modes, check.value

    def condensed(self, K):
        """(negative eigenvalues of the solid's interior block, dense stiffness of the surface) of a matrix K on the free
        unknowns, with everything but the surface eliminated. By Sylvester's law of inertia the negative eigenvalues of the
        solid's part of K, field and gap condensed, are the first number plus those of the second. No iteration."""
        K = K.tocsc()
        inside = self.solid_inside
        interior = 0
        if len(inside):
            # L D L^T of the symmetric interior block: with every pivot on the diagonal, D is the diagonal of U
            lu = splu(K[inside][:, inside], permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                      options=dict(SymmetricMode=True))
            pivots = lu.U.diagonal()
            if not np.array_equal(lu.perm_r, lu.perm_c) or not np.all(np.isfinite(pivots)) or np.any(pivots == 0):
                raise ActuationConvergenceError("the stability of a state could not be decided: the solid's interior "
                                                "stiffness has no symmetric factorization")
            interior = int(np.sum(pivots < 0))
        on, off = self.surface_free, self.surface_other
        S = K[on][:, on].toarray() - K[on][:, off] @ self.factor(K[off][:, off]).solve(K[off][:, on].toarray())
        return interior, 0.5*(S + S.T)

    def check(self, z, beta):
        """The _Check of a state. The motions of the surface that the mesh resolves are counted apart, and waves shorter than
        those are judged point by point (_surface_waves).

        A motion counts as resolved in two ways. The stiffness on the span of the resolved motions is a bound from above, which a
        motion of the whole body with kinks at corners, such as a tilt, can pass unseen because its small remainder is stiff. So
        the eigenvectors with negative eigenvalues are looked at as well: the directions of their span that lie in the resolved
        motions but for a share UNRESOLVED count too."""
        interior, S = self.condensed(self.tangent(z, beta)[0])
        values, vectors = np.linalg.eigh(S)
        smooth = np.linalg.eigvalsh(self.resolved.T @ S @ self.resolved)
        lost = max(1, int(np.sum(values < 0)))                          # the lowest one also while all are positive
        share = self.unresolved_share(vectors[:, :lost])
        count, lowest = int(np.sum(smooth < 0)), float(smooth[0])
        if share[0] <= _vibration.UNRESOLVED:
            lowest = min(lowest, float(values[0]))
            if values[0] < 0:
                count = max(count, int(np.sum(share <= _vibration.UNRESOLVED)))
        return _Check(interior + int(np.sum(values < 0)), float(values[0]), interior + count, lowest, self.short_waves(z, beta),
                      float(share[0]))

    def unresolved_share(self, vectors):
        """Ascending, for the span of orthonormal surface motions: the shares of the squared motion outside the resolved ones."""
        rest = vectors - self.resolved @ (self.resolved.T @ vectors)
        return np.linalg.eigvalsh(rest.T @ rest)

    def short_waves(self, z, beta):
        """The smallest stiffness of a short surface wave over its wavenumber and Young's modulus; infinity when every
        surface edge is near a corner."""
        at, n = self.surface_points, self.n
        if not at.count:
            return np.inf
        F = np.eye(2) + np.stack([at.gradient(at.solid, z[k*n:(k + 1)*n]) for k in (0, 1)], axis=1)
        G = np.eye(2) + np.stack([at.gradient(at.field, z[k*n:(k + 1)*n]) for k in (0, 1)], axis=1)
        field = np.linalg.solve(G.transpose(0, 2, 1), at.gradient(at.field, z[2*n:3*n])[..., None])[..., 0]
        A = _derivative(self.stress, F.reshape(-1, 4).T).transpose(2, 0, 1).reshape(-1, 2, 2, 2, 2)
        return float(np.min(_waves.short_wave_stiffness(A, F, 0.5*beta*self.eps_r*np.sum(field**2, axis=1), at.tangent,
                                                        at.inward)))


class _Check(NamedTuple):
    """The stability of one state: negative eigenvalues and the smallest one over all motions of the mesh (modes, value)
    and over the surface motions it resolves (resolved, smooth), and the stiffness of short waves."""
    modes: int
    value: float
    resolved: int
    smooth: float
    short: float
    share: float                    # the smallest unresolved share among the lost motions, or of the softest one

    @property
    def lost(self):
        return self.resolved > 0 or not self.short > 0

    @property
    def lost_on_mesh(self):
        return self.modes > 0

    @property
    def unjudged(self):
        """Just past the first loss over the mesh: whether the lost motion is neither counted nor one of single elements."""
        return self.modes > 0 and not self.lost and self.share < _SINGLE_ELEMENTS

    @property
    def single_elements(self):
        """Just past the first loss over the mesh: whether the lost motion looks like one of single elements."""
        return self.modes > 0 and not self.lost and self.share >= _SINGLE_ELEMENTS


# ============================================================================= the curve

class _State:
    __slots__ = ("z", "beta", "tz", "tb")

    def __init__(self, z, beta, tz, tb):
        self.z, self.beta, self.tz, self.tb = z, beta, tz, tb


def _advance(model, state, ds):
    """The state at arc distance ds along the tangent of ``state``, or None when Newton's method fails there."""
    z, b = state.z.copy(), state.beta/model.beta_scale
    b0 = b
    z[model.free] += ds*state.tz
    b += ds*state.tb
    for _ in range(_NEWTON_MAX):
        if model.inverted(z):
            return None
        r = model.residual(z, b*model.beta_scale)[model.free]
        arc = np.sum(model.metric*state.tz*(z - state.z)[model.free]) + state.tb*(b - b0) - ds
        K, d = model.tangent(z, b*model.beta_scale)
        try:
            lu = model.bordered(K, d, state.tz, state.tb)
            step = lu.solve(-np.append(r, arc))
        except RuntimeError:
            return None
        if not np.all(np.isfinite(step)):
            return None
        full = np.zeros(model.size)
        full[model.free] = step[:-1]
        z += full
        b += step[-1]
        n = model.n
        size = max(np.max(np.abs(full[:2*n]))/model.gap, np.max(np.abs(full[2*n:3*n])), abs(step[-1]))
        if not size < 1e3:
            return None
        if size <= _NEWTON_STEP:
            if model.inverted(z):
                return None
            # the unit tangent in the arc metric, from the factor of the last step (off by that step's size)
            t = lu.solve(np.append(np.zeros(len(model.free)), 1.0))
            t /= np.sqrt(np.sum(model.metric*t[:-1]**2) + t[-1]**2)
            return _State(z, b*model.beta_scale, t[:-1], float(t[-1]))
    return None


def _between(model, state, ds, function, xtol=1e-16):
    """The state between ``state`` and arc distance ds where ``function(state)`` is zero (it changes sign)."""
    found = {}

    def value(s):
        if s not in found:
            found[s] = state if s == 0.0 else _advance(model, state, s)
            if found[s] is None:
                raise ActuationConvergenceError("Newton's method failed while a point of the curve was located")
        return function(found[s])
    root = brentq(value, 0.0, ds, xtol=xtol, rtol=1e-14, maxiter=100)
    value(root)
    return found[root]


def _trace(model, *, stop_beta, stop_travel, targets, step, start=None):
    """(states, pull-in index or None, reason, target states), from V = 0 or from the state ``start`` of the curve."""
    state = start
    if start is None:
        z = model.start.copy()
        K, d = model.tangent(z, 0.0)
        rate = model.factor(K).solve(-d)*model.beta_scale
        length = np.sqrt(np.sum(model.metric*rate**2) + 1.0)
        state = _State(z, 0.0, rate/length, 1.0/length)
    states, pull_in, found = [state], None, []
    waiting = list(targets)
    ds = step
    while len(states) < _STATES_MAX:
        new = _advance(model, state, ds)
        if new is None:
            ds /= 2.0
            if ds < _STEP_MIN:
                return states, pull_in, "failed", found
            continue
        fold = None
        if pull_in is None and new.tb <= 0.0 < state.tb:
            fold = _between(model, state, ds, lambda s: s.tb, 1e-9)      # V is flat there: an error of 1e-18
        upper = fold or new
        while pull_in is None and waiting and waiting[0] <= upper.beta:
            target = waiting.pop(0)
            found.append(state if target == state.beta else upper if target == upper.beta else
                         _between_beta(model, state, ds, upper, target))
        if fold is not None:
            states.append(fold)
            pull_in = len(states) - 1
        if targets and not waiting:
            if fold is None:
                states.append(new)                              # the curve then covers every requested voltage
            return states, pull_in, "targets", found
        if targets and pull_in is not None:
            return states, pull_in, "pull-in", found
        if pull_in is None and stop_beta is not None and new.beta >= stop_beta:
            states.append(new if new.beta == stop_beta else _between_beta(model, state, ds, new, stop_beta))
            return states, pull_in, "voltage", found
        if stop_travel is not None and np.max(model.travel_of(new.z)) >= stop_travel:
            end = _between(model, state, ds, lambda s: float(np.max(model.travel_of(s.z))) - stop_travel)
            if fold is not None and _distance(model, state, end) < _distance(model, state, fold):
                states.insert(pull_in, end)                     # the maximum just past the end is kept, in its place
                pull_in += 1
            else:
                states.append(end)
            return states, pull_in, "travel", found
        states.append(new)
        state = new
        ds = min(step, 1.5*ds)
    return states, pull_in, "failed", found


def _between_beta(model, state, ds, upper, target):
    """The state with parameter ``target`` between ``state`` and ``upper``, both before the maximum."""
    reach = (np.sum(model.metric*state.tz*(upper.z - state.z)[model.free])
             + state.tb*(upper.beta - state.beta)/model.beta_scale)
    return _between(model, state, float(min(reach, ds)), lambda s: (s.beta - target)/model.beta_scale
                    if s is not upper else 0.0) if target < upper.beta else upper


def _stiffness(check, first):
    """A number that is positive for a stable state and passes zero where stability is lost."""
    return min(check.smooth/first.smooth, check.short/first.short if np.isfinite(first.short) else np.inf)


def _loss(model, states, checks, pull_in, lost, value):
    """(k, state, check beyond): the last state for which ``lost(check)`` is false before pull-in, to be put before state k;
    (pull_in, None, None) when it holds up to pull-in and None when it holds up to the end of a curve without one."""
    before = len(states) if pull_in is None else pull_in
    at = next((k for k in range(before) if lost(checks[k])), None)
    if at == 0:
        return 0, None, checks[0]
    if at is None and pull_in is None:
        return None
    # between the last regular state and pull-in another mode can still give way first
    k = pull_in if at is None else at
    limit, there, beyond = states[k - 1], states[k], checks[k]
    if at is None:
        high = _distance(model, limit, there) - _PULL_IN_MARGIN
        there = _advance(model, limit, high) if high > 0 else limit
        if there is None:
            raise ActuationConvergenceError("Newton's method failed while the stability before pull-in was checked")
        beyond = model.check(there.z, there.beta)
        if not lost(beyond):
            return pull_in, None, None
    # The state itself sits where the equations are singular, so the last stable one within 1e-6 of it is kept. The
    # secant of the stiffness narrows the bracket, bisection guards it. Every step starts at the last stable state: near
    # the singular one Newton's method diverges from a prediction made farther away.
    f_low, f_high = value(checks[k - 1]), value(beyond)
    for turn in range(60):
        width = _distance(model, limit, there)
        if width <= _LIMIT_WIDTH:
            break
        s = 0.5*width
        if turn % 3 < 2 and np.isfinite(f_high) and f_low > 0 > f_high:
            s = width*f_low/(f_low - f_high) + (0.4 if turn % 3 == 0 else -0.4)*_LIMIT_WIDTH
            s = min(max(s, 0.1*_LIMIT_WIDTH), width - 0.1*_LIMIT_WIDTH)
        middle = next((m for m in (_advance(model, limit, x) for x in (s, 0.5*s, 0.25*s)) if m is not None), None)
        if middle is None:
            raise ActuationConvergenceError("Newton's method failed while the stability limit was located")
        check = model.check(middle.z, middle.beta)
        if lost(check):
            there, f_high, beyond = middle, value(check), check
        else:
            limit, f_low = middle, value(check)
    return k, limit, beyond


def _distance(model, state, other):
    """The arc distance of another state along the tangent of ``state``."""
    return float(np.sum(model.metric*state.tz*(other.z - state.z)[model.free])
                 + state.tb*(other.beta - state.beta)/model.beta_scale)


def _volts(model, beta):
    return float(np.sqrt(max(beta, 0.0)/epsilon_0*model.E)*model.L)


def _ripples(model, states, checks, pull_in, step, at):
    """Whether single elements can have lost their stiffness at the voltage ``at``: the solid itself gives way to a counted motion or to short
    waves before the voltage has its maximum, or it has that maximum within _NEAR_THE_MAXIMUM of ``at``. A curve that ended earlier is
    followed on to the travel _LOOK_ON_TO."""
    if pull_in is None:
        states, pull_in, _, _ = _trace(model, stop_beta=None, stop_travel=_LOOK_ON_TO, targets=[np.inf], step=step, start=states[-1])
        checks = [model.check(s.z, s.beta) for s in states]
    found = _loss(model, states, checks, pull_in, lambda c: c.lost, lambda c: _stiffness(c, checks[0]))
    if found is None:
        return False
    return found[2] is not None or _volts(model, states[pull_in].beta)*(1 - _NEAR_THE_MAXIMUM) <= at


def _path(model, states, pull_in, step, mesh_limit=True, up_to=np.inf):
    """The result of a curve: the check of every state, with the state where stability is first lost before pull-in located
    on the curve and put into it. mesh_limit: also locate the loss over all motions of the mesh. up_to: the highest
    voltage asked for; whether single elements give way above it is not looked into."""
    checks = [model.check(s.z, s.beta) for s in states]
    on_mesh = unjudged = first = None
    # judged where the motion is first lost: its unresolved share grows with the voltage
    if mesh_limit or any(c.modes > 0 and not c.lost for c in checks):
        first = _loss(model, states, checks, pull_in, lambda c: c.lost_on_mesh, lambda c: c.value)
        if first is not None:
            at = _volts(model, (first[1] or states[first[0]]).beta)
            on_mesh = at if mesh_limit else None
            unjudged = at if first[2] is not None and first[2].unjudged else None
    found = _loss(model, states, checks, pull_in, lambda c: c.lost, lambda c: _stiffness(c, checks[0]))
    if first is not None and first[2] is not None and first[2].lost and (
            found is None or _volts(model, (found[1] or states[found[0]]).beta) > at*(1 + 1e-4)):
        found = first                       # counted where it is lost, and not at the next state, where its share has grown
    # single elements give way in solids that ripple; where the solid does not, the motion may be a tilt on a very coarse mesh
    if first is not None and first[2] is not None and first[2].single_elements and at <= up_to and (
            found is None or found[2] is None):
        try:
            unjudged = None if _ripples(model, states, checks, pull_in, step, at) else at
        except ActuationConvergenceError:
            unjudged = at
    if found is None:
        return _result(model, states, None, None, checks, mesh_limit=on_mesh, unjudged=unjudged)
    k, limit, beyond = found
    if beyond is None:
        return _result(model, states, pull_in, k, checks, "pull_in", on_mesh, unjudged)
    kind = "resolved_motions" if beyond.resolved else "short_waves"
    if limit is not None:
        states = states[:k] + [limit] + states[k:]
        checks = checks[:k] + [model.check(limit.z, limit.beta)] + checks[k:]
        pull_in = None if pull_in is None else pull_in + 1
    return _result(model, states, pull_in, k, checks, kind, on_mesh, unjudged)


def _result(model, states, pull_in, limit, checks, kind=None, mesh_limit=None, unjudged=None):
    n = model.n
    beta = np.array([max(s.beta, 0.0) for s in states])
    volts = np.sqrt(beta/epsilon_0*model.E)*model.L
    # where V falls along the curve the state is unstable at a fixed voltage, whichever motions are counted
    stable = np.array([not c.lost and s.tb > 0 for c, s in zip(checks, states)])
    for k in (pull_in, limit):
        if k is not None:
            stable[k] = False
    charge = np.array([2.0*model.energy(s.z)[1] for s in states])*epsilon_0*volts
    return ElectrostaticActuation2DResult(
        mesh=model.mesh, edges=readonly_copy(model.space.edges), electric_potential=readonly_copy(volts),
        displacement=readonly_copy(np.stack([np.stack([s.z[:n], s.z[n:2*n]], axis=1) for s in states])*model.L),
        charge_per_depth=readonly_copy(charge),
        reaction_force_per_depth=readonly_copy(np.stack([model.reaction(s.z, s.beta) for s in states])
                                               *model.E*model.L),
        travel=readonly_copy(np.array([np.max(model.travel_of(s.z)) for s in states])), gap=model.gap*model.L,
        unstable_modes=readonly_copy(np.array([c.modes for c in checks], dtype=int)),
        resolved_unstable_modes=readonly_copy(np.array([c.resolved for c in checks], dtype=int)),
        short_wave_stiffness=readonly_copy(np.array([c.short for c in checks])), stable=readonly_copy(stable),
        stiffness_eigenvalue=readonly_copy(np.array([c.value for c in checks])), pull_in_index=pull_in,
        stability_limit_index=limit, stability_limit_reason=kind, mesh_stability_limit_electric_potential=mesh_limit,
        surface_edge_count=len(model.surface_points.left_out),
        surface_edges_near_corners=int(np.sum(model.surface_points.left_out)),
        longest_surface_element_edge=model.surface_element_size, 
        symmetry_note=SYMMETRY_NOTE if model.slides or model.partly_held else None,
        unjudged_motion_electric_potential=unjudged)


def _step(value):
    refuse_text("arc_step", value)
    if isinstance(value, bool) or not np.isfinite(value) or not _STEP_MIN < value <= 0.2:
        raise ValueError(f"arc_step must lie in ({_STEP_MIN}, 0.2]")
    return float(value)


def solve_electrostatic_actuation_2d(mesh, *, youngs_modulus, poisson_ratio, ground, prescribed_displacement,
                                     electric_potential, relative_permittivity=1.0, solid_region="solid",
                                     gap_region="gap", sliding_boundary=(), mesh_stiffness="area", arc_step=_STEP_MAX):
    """The stable equilibria of a conducting elastic solid at the given voltages against a grounded electrode.

    mesh: a galerkin.mesh.Mesh (straight-sided triangles, m) with exactly the regions ``solid_region`` and
    ``gap_region``. youngs_modulus (Pa) > 0 and poisson_ratio in (-1, 0.5): plane strain, St. Venant-Kirchhoff.
    ground: node ids of the grounded electrode, on the exterior boundary of the gap. The whole surface of the solid on
    the gap carries the voltage. prescribed_displacement: {boundary tag of the solid: (0 or None, 0 or None)}, 0 holds
    the component and None leaves it free. electric_potential: the voltage of the solid (V), a number or an increasing
    sequence, >= 0 (the force depends on its square). relative_permittivity: of the gap. sliding_boundary: tags of
    exterior gap walls, parallel to an axis, along which the gap's mesh slides (rollers of a unit cell); the other gap
    walls stay in place. mesh_stiffness: "area" or "uniform", the element stiffness of the gap's extension.
    arc_step: the largest step along the curve, in units of the gap.

    Returns an ElectrostaticActuation2DResult with one stable state per voltage. PullInError when a voltage is above the
    first maximum of the curve or above the voltage where stability is lost before it; ActuationConvergenceError when
    the curve cannot be continued that far."""
    volts = _requested(electric_potential)
    model = _Model(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, ground=ground,
                   relative_permittivity=relative_permittivity, prescribed_displacement=prescribed_displacement,
                   solid_region=solid_region, gap_region=gap_region, sliding_boundary=sliding_boundary,
                   mesh_stiffness=mesh_stiffness)
    found, checks, unjudged = _judged_states(model, volts, _step(arc_step))
    result = _result(model, found, None, None, checks, unjudged=unjudged)
    _warn_unjudged(result)
    return result


def _requested(electric_potential):
    refuse_text("electric_potential", electric_potential)
    volts = np.atleast_1d(np.asarray(electric_potential, dtype=float))
    if (volts.ndim != 1 or not len(volts) or not np.all(np.isfinite(volts)) or volts[0] < 0
            or np.any(np.diff(volts) <= 0)):
        raise ValueError("electric_potential must be a number >= 0 or an increasing sequence of them")
    return volts


def _warn_unjudged(result, stacklevel=3):
    volts = result.unjudged_motion_electric_potential
    if volts is not None:
        warnings.warn(f"from {volts:.6g} V on a motion has lost its stiffness that this mesh resolves too poorly to judge: it may be a tilt of "
                      "the solid. States above that voltage are called stable and the limit may be too high, on the unsafe side; give "
                      "each overhang at least two cells along it, shorten long cells beside the solid, and avoid distorted ones",
                      UnjudgedMotionWarning, stacklevel=stacklevel)


def _stable_states(model, volts, step):
    """(states, checks) of _judged_states."""
    return _judged_states(model, volts, step)[:2]


def _judged_states(model, volts, step):
    """(states, checks, the voltage from which a motion is not judged when one of them is at or above it, or None) at the voltages, all of the
    states stable; the errors of solve_electrostatic_actuation_2d otherwise."""
    targets = epsilon_0/model.E*(volts/model.L)**2
    states, pull_in, reason, found = _trace(model, stop_beta=None, stop_travel=None, targets=targets.tolist(),
                                            step=step)
    path = _path(model, states, pull_in, step, mesh_limit=False, up_to=volts[-1])
    limit = path.stability_limit_electric_potential
    checks = [model.check(s.z, s.beta) for s in found]
    # the first requested voltage without a stable state: past the loss of stability, or not reached at all
    refused = next((k for k in range(len(volts)) if k >= len(found) or checks[k].lost
                    or (limit is not None and volts[k] >= limit)), None)
    if refused is None:
        unjudged = path.unjudged_motion_electric_potential
        return found, checks, None if unjudged is None or volts[-1] < unjudged else unjudged
    if limit is not None and volts[refused] >= limit or refused < len(found):
        if path.stability_limit_index == path.pull_in_index and limit is not None:
            told = told_apart(volts[refused], limit)
            raise PullInError(f"electric_potential {told[0]} V is above the pull-in voltage {told[1]} V: "
                              "no equilibrium exists on this curve", path)
        below = "" if limit is None else f" of {limit:.6g} V, although the voltage has no maximum there"
        raise PullInError(f"electric_potential {volts[refused]:.6g} V is above the stability limit{below}: another "
                          "mode than the one the curve follows, such as a tilt or surface ripples, has lost its stiffness", path)
    last = np.sqrt(states[-1].beta*model.E/epsilon_0)*model.L
    raise ActuationConvergenceError(f"the curve stopped at {last:.6g} V, before electric_potential "
                                    f"{volts[refused]:.6g} V (an element of the gap folds, or Newton's method fails at "
                                    "the smallest step)", path)


def electrostatic_actuation_path_2d(mesh, *, youngs_modulus, poisson_ratio, ground, prescribed_displacement,
                                    maximum_travel=0.6, electric_potential=None, relative_permittivity=1.0,
                                    solid_region="solid", gap_region="gap", sliding_boundary=(), mesh_stiffness="area",
                                    arc_step=_STEP_MAX):
    """The voltage-displacement curve from V = 0, through pull-in when there is one.

    The arguments are those of solve_electrostatic_actuation_2d, with these ends: maximum_travel, the largest surface
    displacement over the smallest initial gap, in (0, 1); electric_potential (V), a voltage at which the curve ends if
    it gets there before any pull-in (None: no such end).

    Returns an ElectrostaticActuation2DResult whose states follow the curve; the pull-in state is one of them
    (``pull_in_index``), and those after it are unstable at a fixed voltage. ``pull_in_index`` is None when V has no
    maximum up to the end of the curve: that says nothing about what lies beyond. The last state before stability is
    first lost is also one of them (``stability_limit_index``). For a thick, soft solid it comes before pull-in (surface
    ripples): a RuntimeWarning says so, and ``stability_limit_electric_potential`` is then the usable limit.
    ActuationConvergenceError when the curve cannot be continued to an end, with the converged part in ``path``. An UnjudgedMotionWarning
    when a state is called stable although a motion has lost its stiffness that the mesh resolves too poorly to judge."""
    if isinstance(maximum_travel, bool) or not 0.0 < maximum_travel < 1.0:
        raise ValueError("maximum_travel must lie in (0, 1)")
    model = _Model(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, ground=ground,
                   relative_permittivity=relative_permittivity, prescribed_displacement=prescribed_displacement,
                   solid_region=solid_region, gap_region=gap_region, sliding_boundary=sliding_boundary,
                   mesh_stiffness=mesh_stiffness)
    stop = None
    if electric_potential is not None:
        stop = epsilon_0/model.E*(_positive(electric_potential, "electric_potential")/model.L)**2
    states, pull_in, reason, _ = _trace(model, stop_beta=stop, stop_travel=float(maximum_travel), targets=[],
                                        step=_step(arc_step))
    result = _path(model, states, pull_in, _step(arc_step))
    _warn_unjudged(result)
    if result.stability_limit_index != result.pull_in_index:
        limit, top = result.stability_limit_electric_potential, result.pull_in_electric_potential
        where = "before the voltage has a maximum" if top is None else f"below the voltage maximum {top:.6g} V"
        warnings.warn(f"the solid loses its stability at {limit:.6g} V, {where}: "
                      "use stability_limit_electric_potential as the limit, not the pull-in voltage",
                      RuntimeWarning, stacklevel=2)
    if reason == "failed":
        raise ActuationConvergenceError(f"the curve stopped at travel {result.travel[-1]:.4g} (an element of the gap "
                                        "folds, or Newton's method fails at the smallest step)", result)
    return result


def solve_electrostatic_actuation_modes_2d(mesh, *, youngs_modulus, poisson_ratio, mass_density, ground,
                                           prescribed_displacement, electric_potential, mode_count=1,
                                           electrical_condition="fixed_voltage", relative_permittivity=1.0,
                                           solid_region="solid", gap_region="gap", sliding_boundary=(),
                                           mesh_stiffness="area", arc_step=_STEP_MAX):
    """The lowest natural frequencies of the solid about its stable static state at each voltage.

    The arguments are those of solve_electrostatic_actuation_2d and: mass_density (kg/m^3) of the solid; mode_count, how
    many frequencies; electrical_condition: only "fixed_voltage" (the source holds the voltage while the solid vibrates).

    Returns an ElectrostaticActuationModes2DResult. The errors are those of the static solve; and a ValueError for a voltage
    at which the mesh is already unstable to motions of single elements although the solid is stable (soft layers that
    ripple before pull-in): the lowest modes there would be errors of the mesh. A RuntimeWarning when such motions are
    among the modes of a stable state (``unresolved_fraction`` above 0.1)."""
    if electrical_condition != "fixed_voltage":
        why = ("at a fixed charge (open circuit) the voltage follows the gap, the electric softening differs and the frequencies "
               "are others" if electrical_condition == "fixed_charge" else "it is not a known condition")
        raise ValueError(f'electrical_condition {electrical_condition!r} is not computed: {why}; only "fixed_voltage" is')
    volts = _requested(electric_potential)
    refuse_text("mode_count", mode_count)
    count = positive_integer(mode_count, "mode_count")
    density = _positive(mass_density, "mass_density")
    model = _Model(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, ground=ground,
                   relative_permittivity=relative_permittivity, prescribed_displacement=prescribed_displacement,
                   solid_region=solid_region, gap_region=gap_region, sliding_boundary=sliding_boundary,
                   mesh_stiffness=mesh_stiffness)
    states, checks, unjudged = _judged_states(model, volts, _step(arc_step))
    for v, check in zip(volts, checks):
        if unjudged is not None and v >= unjudged:
            raise ValueError(f"no frequencies at {v:.6g} V: a motion has lost its stiffness there that this mesh resolves too poorly to judge; it "
                             "may be a tilt of the solid. Refine the mesh, first where cells beside the solid are long")
        if check.lost_on_mesh:
            raise ValueError(f"no frequencies at {v:.6g} V: the solid is stable there, but this mesh is already unstable to "
                             "motions of single elements (surface ripples that no mesh resolves), so its lowest modes would be "
                             "errors of the mesh; ask below mesh_stability_limit_electric_potential of the path")
    problem = _vibration.Vibration(model)
    scale = np.sqrt(model.E/density)/model.L                                # rad/s
    free = problem.solid
    solved = [problem.modes(model.start, 0.0, count)] + [problem.modes(s.z, s.beta, count) for s in states]
    if any(np.any(values <= 0) for values, _, _ in solved):
        raise ValueError("a stable state gave a frequency whose square is not positive: it is too close to the loss of "
                         "stability")
    hertz = np.array([np.sqrt(values) for values, _, _ in solved])*scale/(2*np.pi)
    shapes = np.zeros((len(volts), count, 2, model.n))
    for k, (_, vectors, _) in enumerate(solved[1:]):
        full = np.zeros((count, model.size))
        full[:, model.free[free]] = vectors.T
        shapes[k] = full[:, :2*model.n].reshape(count, 2, model.n)
    rough = np.array([problem.unresolved(vectors) for _, vectors, _ in solved[1:]])
    if np.any(rough > _vibration.UNRESOLVED):
        k, m = np.argwhere(rough > _vibration.UNRESOLVED)[0]
        warnings.warn(f"mode {m + 1} at {volts[k]:.6g} V moves single elements of the surface (unresolved_fraction "
                      f"{rough[k, m]:.2g}): its frequency is an error of the mesh, not of the solid", RuntimeWarning, stacklevel=2)
    return ElectrostaticActuationModes2DResult(
        static=_result(model, states, None, None, checks), frequency=readonly_copy(hertz[1:]),
        mode_shapes=readonly_copy(np.moveaxis(shapes, 2, 3)/(np.sqrt(density)*model.L)),
        unbiased_frequency=readonly_copy(hertz[0]), unresolved_fraction=readonly_copy(rough),
        relative_residual=readonly_copy(np.array([r for _, _, r in solved[1:]])))
