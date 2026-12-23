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
the first maximum of V on it, located by root finding on the slope along the arc. States asked for by voltage are found
on the curve before that maximum, never by a jump. A state is returned only when Newton's method converged to it.

Internally all lengths are divided by one length of the mesh, stresses by Young's modulus and potentials by V, so the
result does not depend on the units of the model. NumPy and SciPy only. The contract is
docs/packages/galerkin/electrostatic_actuation.md.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.constants import epsilon_0
from scipy.optimize import brentq
from scipy.sparse.linalg import LinearOperator, eigsh, splu

from . import _p2_geometry as _p2
from ._public import ResultSurface, refuse_text
from .core.checks import readonly_copy
from .core.quadrature import triangle_symmetric_rule
from .mesh import Mesh

__all__ = ["ActuationConvergenceError", "PullInError", "ElectrostaticActuation2DResult",
           "solve_electrostatic_actuation_2d", "electrostatic_actuation_path_2d"]

_COMPLEX = 1e-30                    # the complex step
_NEWTON_STEP = 1e-7                 # the last Newton step, relative: its error is of the order of its square
_NEWTON_MAX = 12
_STEP_MAX = 0.05                    # the largest arc step (surface displacement / gap)
_STEP_MIN = 1e-5
_STATES_MAX = 2000                  # a curve that has not reached an end by then is reported as failed
_RULE = triangle_symmetric_rule(6)


class ActuationConvergenceError(RuntimeError):
    """The curve could not be continued: ``path`` holds the result up to the last converged state."""

    def __init__(self, message, path=None):
        super().__init__(message)
        self.path = path


class PullInError(ValueError):
    """No stable equilibrium at a requested voltage. It is above the pull-in voltage (``path`` holds the curve up to
    pull-in, its state ``path.pull_in_index``), or the state there has lost its stability to another mode before
    the voltage has a maximum (``path`` holds the requested states and ``path.pull_in_index`` is None)."""

    def __init__(self, message, path=None):
        super().__init__(message)
        self.path = path


@dataclass(frozen=True, eq=False)
class ElectrostaticActuation2DResult(ResultSurface):
    """Equilibria of an electrostatically actuated solid, per metre of depth, in the order of the curve.

    mesh: the reference mesh; edges (E, 2): its edges, whose midpoints follow the nodes in every P2 array;
    electric_potential (S,) V: the solid's voltage against the ground (>= 0); displacement (S, N + E, 2) m, in the solid
    the motion of the material and in the gap that of the mesh; charge_per_depth (S,) C/m on the solid; travel (S,):
    the largest displacement of the solid's surface over ``gap`` (m), the smallest initial distance between it and the
    ground; stable (S,) bool: at a fixed voltage; stiffness_eigenvalue (S,): the eigenvalue nearest zero of the solid's
    tangent stiffness over Young's modulus, zero at pull-in; pull_in_index: the index of the pull-in state, or None when
    the curve has no maximum up to its end."""
    mesh: Mesh
    edges: np.ndarray
    electric_potential: np.ndarray
    displacement: np.ndarray
    charge_per_depth: np.ndarray
    travel: np.ndarray
    gap: float
    stable: np.ndarray
    stiffness_eigenvalue: np.ndarray
    pull_in_index: object

    PER_DEPTH_KIND = "charges"
    UNITS = MappingProxyType({"electric_potential": "V", "displacement": "m", "charge_per_depth": "C/m", "gap": "m"})

    @property
    def pull_in_electric_potential(self):
        """The pull-in voltage (V), or None."""
        return None if self.pull_in_index is None else float(self.electric_potential[self.pull_in_index])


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
        local = np.einsum("tq,itq,tqij->tj", self.w, p, self.B, optimize=True)
        return np.bincount(self.dofs.ravel(), weights=local.ravel(), minlength=size)

    def matrix(self, D, size):
        DB = np.einsum("tq,iktq,tqkj->tqij", self.w, D, self.B, optimize=True)
        local = np.einsum("tqia,tqib->tab", self.B, DB, optimize=True)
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
        surface = _edge_dofs(space, unique[(counts == 2) & (solids == 1)])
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

        # the extension: K over the gap, its rows kept only where the gap's nodes are free to move
        if mesh_stiffness not in ("area", "uniform"):
            raise ValueError('mesh_stiffness must be "area" or "uniform"')
        f = self.field
        weight = f.w/f.area[:, None] if mesh_stiffness == "area" else f.w/np.mean(f.area)
        local = np.einsum("tq,tqid,tqjd->tij", weight, f.G, f.G, optimize=True)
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

    def _moving_gap(self, sliding, exterior, surface, field_dofs):
        """Per axis, the gap's dofs that follow the extension: the interior, and along ``sliding`` walls."""
        sliding = (sliding,) if isinstance(sliding, str) else tuple(sliding or ())
        fixed = _edge_dofs(self.space, np.array(sorted(exterior), dtype=int)) if exterior else np.zeros(0, dtype=int)
        walls = [np.zeros(0, dtype=int), np.zeros(0, dtype=int)]
        held = [set(), set()]
        slid = set()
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

    def smallest_eigenvalue(self, z, beta):
        """The eigenvalue nearest zero of the solid's tangent, with the gap and the potential condensed, and whether
        none of the three nearest zero is negative."""
        K, _ = self.tangent(z, beta)
        lu = self.factor(K)
        m = len(self.solid_free)

        def apply(b):
            rhs = np.zeros(len(self.free))
            rhs[self.solid_free] = np.ravel(b)
            return lu.solve(rhs)[self.solid_free]
        k = min(3, m - 1)
        values = 1.0/eigsh(LinearOperator((m, m), matvec=apply, dtype=float), k=k, which="LM",
                           v0=np.ones(m)/np.sqrt(m), return_eigenvectors=False)
        return float(values[np.argmin(np.abs(values))]), bool(np.all(values > 0))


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


def _trace(model, *, stop_beta, stop_travel, targets, step):
    """(states, pull-in index or None, reason, target states)."""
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
            return states, pull_in, "targets", found
        if targets and pull_in is not None:
            return states, pull_in, "pull-in", found
        if pull_in is None and stop_beta is not None and new.beta >= stop_beta:
            states.append(new if new.beta == stop_beta else _between_beta(model, state, ds, new, stop_beta))
            return states, pull_in, "voltage", found
        if stop_travel is not None and np.max(model.travel_of(new.z)) >= stop_travel:
            states.append(_between(model, state, ds, lambda s: float(np.max(model.travel_of(s.z))) - stop_travel))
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


def _result(model, states, pull_in):
    n = model.n
    beta = np.array([max(s.beta, 0.0) for s in states])
    volts = np.sqrt(beta/epsilon_0*model.E)*model.L
    eigen, stable = [], []
    for k, s in enumerate(states):
        value, positive = model.smallest_eigenvalue(s.z, s.beta)
        eigen.append(value)
        stable.append(positive and k != pull_in)
    charge = np.array([2.0*model.energy(s.z)[1] for s in states])*epsilon_0*volts
    return ElectrostaticActuation2DResult(
        mesh=model.mesh, edges=readonly_copy(model.space.edges), electric_potential=readonly_copy(volts),
        displacement=readonly_copy(np.stack([np.stack([s.z[:n], s.z[n:2*n]], axis=1) for s in states])*model.L),
        charge_per_depth=readonly_copy(charge),
        travel=readonly_copy(np.array([np.max(model.travel_of(s.z)) for s in states])), gap=model.gap*model.L,
        stable=readonly_copy(np.array(stable)), stiffness_eigenvalue=readonly_copy(np.array(eigen)),
        pull_in_index=pull_in)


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

    Returns an ElectrostaticActuation2DResult with one state per voltage. PullInError when a voltage is above the first
    maximum of the curve or its state is not stable; ActuationConvergenceError when the curve cannot be continued that
    far."""
    refuse_text("electric_potential", electric_potential)
    volts = np.atleast_1d(np.asarray(electric_potential, dtype=float))
    if (volts.ndim != 1 or not len(volts) or not np.all(np.isfinite(volts)) or volts[0] < 0
            or np.any(np.diff(volts) <= 0)):
        raise ValueError("electric_potential must be a number >= 0 or an increasing sequence of them")
    model = _Model(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, ground=ground,
                   relative_permittivity=relative_permittivity, prescribed_displacement=prescribed_displacement,
                   solid_region=solid_region, gap_region=gap_region, sliding_boundary=sliding_boundary,
                   mesh_stiffness=mesh_stiffness)
    targets = epsilon_0/model.E*(volts/model.L)**2
    states, pull_in, reason, found = _trace(model, stop_beta=None, stop_travel=None, targets=targets.tolist(),
                                            step=_step(arc_step))
    if reason == "pull-in":
        path = _result(model, states, pull_in)
        raise PullInError(f"electric_potential {volts[len(found)]:.6g} V is above the pull-in voltage "
                          f"{path.pull_in_electric_potential:.6g} V: no equilibrium exists on this curve", path)
    if reason == "failed":
        last = np.sqrt(states[-1].beta*model.E/epsilon_0)*model.L
        raise ActuationConvergenceError(f"the curve stopped at {last:.6g} V, "
                                        f"before electric_potential {volts[len(found)]:.6g} V (an element of the gap "
                                        "folds, or Newton's method fails at the smallest step)",
                                        _result(model, states, pull_in))
    result = _result(model, found, None)
    if not np.all(result.stable):
        k = int(np.argmin(result.stable))
        raise PullInError(f"the equilibrium at electric_potential {volts[k]:.6g} V is not stable at a fixed voltage, "
                          "although the voltage has no maximum before it: another mode than the one the curve follows "
                          "has lost its stiffness (path.stable, path.stiffness_eigenvalue)", result)
    return result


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
    maximum up to the end of the curve: that says nothing about what lies beyond. ``stable`` can turn false before
    pull-in when the solid is thick and soft (surface ripples); the physical limit is then that state.
    ActuationConvergenceError when the curve cannot be continued to an end, with the converged part in ``path``."""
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
    result = _result(model, states, pull_in)
    if reason == "failed":
        raise ActuationConvergenceError(f"the curve stopped at travel {result.travel[-1]:.4g} (an element of the gap "
                                        "folds, or Newton's method fails at the smallest step)", result)
    return result
