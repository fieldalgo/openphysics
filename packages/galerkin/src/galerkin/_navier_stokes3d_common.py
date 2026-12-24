# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 3D Taylor-Hood Navier-Stokes system behind galerkin.navier_stokes3d and galerkin.transient_navier_stokes3d:
the convection operator C(w) and its Newton part on a galerkin._stokes3d_common.Setup, the linear solves, the
normalized residual and the mass-density input.

Package-private: both solvers import it so that neither reads the other's private names. Moved unchanged from
galerkin.navier_stokes3d.
"""
import numpy as np
import scipy.sparse as sp

from . import _flow_residual, _saddle_point
from . import _stokes3d_adapter as adapter
from . import _stokes3d_common as common
from ._public import refuse_text
from ._tetra_materials import region_property

_ORDERING = "COLAMD"
_REFINEMENT_STEPS = 2
_CHUNK = 2048                   # tetrahedra per block of the convection assembly (bounds the work arrays)

_POINTS, _WEIGHTS = common.duffy(4)                   # exact for degree 5 (P2 . grad P2 . P2) on affine tetrahedra


class System:
    """The Taylor-Hood Navier-Stokes system on a common.Setup: the convection operator C(w), its Newton part N(u)
    (C(w) u = N(u) w), the linear solves and the normalized residual. Velocity vectors are node-major (3 n2,)."""

    def __init__(self, setup, density):
        self.setup = setup
        problem = setup.problem
        self.problem, self.n2, self.nv = problem, problem.n2, problem.nv
        mesh = problem.mesh
        self.tets = mesh.tets
        values, deriv = adapter.tet10_basis(_POINTS)                             # (Q, 10), (Q, 10, 4)
        self.values = values
        self.deriv = deriv
        self.weights = _WEIGHTS[None, :]*(6*problem.volumes*density)[:, None]   # (T, Q)
        self.density = density
        self.pairs = None
        self.aspect = None                      # the thinness of the domain, for the direct solve
        self.elimination = None                 # of its systems, which share a pattern

    def _blocks(self, u, newton):
        """COO triples of C(u) (newton False) or N(u) (newton True), assembled per block of tetrahedra."""
        U = u.reshape(-1, 3)
        rows, cols, vals = [], [], []
        comp = np.arange(3)
        points, n = self.values.shape
        slopes = self.deriv.transpose(1, 0, 2).reshape(n, -1)                              # (10, 4 Q)
        pairs = (self.values[:, :, None]*self.values[:, None, :]).reshape(points, -1).T    # (100, Q)
        for start in range(0, len(self.tets), _CHUNK):
            sl = slice(start, start + _CHUNK)
            tets = self.tets[sl]
            weights = self.weights[sl]
            gradients = self.problem.gradients[sl]                                         # (t, 4, 3)
            local_u = U[tets]                                                              # (t, 10, 3)
            if newton:
                along = np.swapaxes(local_u, 1, 2) @ slopes                                # d u_i / d barycentric_k
                g = along.reshape(len(tets), 3*points, 4) @ gradients                      # du_i/dx_j at (i q, j)
                g = g.reshape(len(tets), 3, points, 3).transpose(0, 2, 1, 3).reshape(len(tets), points, 9)
                local = pairs @ (weights[:, :, None]*g)
                local = local.reshape(len(tets), n, n, 3, 3).transpose(0, 1, 3, 2, 4)
                r = 3*tets[:, :, None, None, None] + comp[None, None, :, None, None]
                c = 3*tets[:, None, None, :, None] + comp[None, None, None, None, :]
            else:                                                     # the same scalar block on each component
                w = self.values @ local_u                                                  # (t, Q, 3)
                along = w @ np.swapaxes(gradients, 1, 2)                                   # (t, Q, 4)
                advected = (self.deriv @ along[..., None])[..., 0]                         # (t, Q, 10): w . grad N_b
                scalar = self.values.T @ (weights[:, :, None]*advected)
                local = np.broadcast_to(scalar[:, :, :, None], scalar.shape + (3,))
                r = 3*tets[:, :, None, None] + comp[None, None, None, :]
                c = 3*tets[:, None, :, None] + comp[None, None, None, :]
            shape = local.shape
            rows.append(np.broadcast_to(r, shape).ravel())
            cols.append(np.broadcast_to(c, shape).ravel())
            vals.append(local.ravel())
        size = 3*self.n2
        return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(size, size))

    def oseen(self, u):
        """C(u): entries int rho N_a (u . grad N_b) on matching components."""
        return self._blocks(u, newton=False)

    def newton_part(self, u):
        """N(u): entries int rho N_a N_b du_i/dx_j at row (a, i), column (b, j)."""
        return self._blocks(u, newton=True)

    #: the factors of the last direct ``solve``, released before the next computes its own, and what the state of
    #: the last ``residual`` leaves of the equations
    factors, defect, estimate, terms, keep_factors = (), None, None, None, False
    earlier_speed = 0.0                         # the largest speed of the states a time step starts from
    solver = "Navier–Stokes"                    # the flow's name in a refusal

    def error(self):
        """The estimated errors (velocity at the free components, pressure) of that state, or None without factors."""
        if self.estimate is None and self.factors:
            self.estimate = self.factors[-1].error(self.defect)
        return self.estimate

    def rounding(self):
        """What roundings of the usual size do to the solution of that state: [(velocity, pressure)]."""
        return self.factors[-1].samples(self.terms)

    @property
    def at_rest(self):
        """Whether the last solve accepted its answer as a fluid at rest."""
        return bool(self.factors) and self.factors[-1].at_rest

    def solve(self, matrix, rhs):
        """Velocity (with the prescribed values), pressure and multiplier of [[matrix, B^T], [B, 0]] x = [rhs, 0]."""
        setup, problem = self.setup, self.problem
        u, free = setup.u.copy(), setup.free
        B = problem.B
        self.factors = []
        if self.aspect is None:
            self.aspect = _saddle_point.thinness(B, [slice(c, None, 3) for c in range(3)])
            self.elimination = _saddle_point.elimination_3d(problem.mesh.nodes, free, self.nv, setup.enclosed)
        u[free], pressure, multiplier = _saddle_point.solve(matrix[free][:, free], B[:, free],
                                                            problem.mean if setup.enclosed else None,
                                                            (rhs - matrix @ u)[free], -(B @ u), self.aspect, _ORDERING,
                                                            _REFINEMENT_STEPS, held=u,
                                                            keep=self.factors if self.keep_factors else None,
                                                            solver=self.solver, speed=self.earlier_speed,
                                                            elimination=self.elimination)
        return u, pressure, multiplier

    def residual(self, u, pressure, multiplier):
        """The normalized residual of the nonlinear system: momentum at the free velocity components, continuity
        and (enclosed) the gauge, each relative to the largest magnitude of the terms that make it up."""
        setup, problem = self.setup, self.problem
        A, B, load, free = problem.A, problem.B, setup.load, setup.free
        C = self.oseen(u)
        momentum = A @ u + C @ u + B.T @ pressure - load
        scale = abs(A) @ np.abs(u) + abs(C) @ np.abs(u) + abs(B.T) @ np.abs(pressure) + np.abs(load)
        gauge = setup.enclosed
        parts = [momentum[free], B @ u + (multiplier*problem.mean if gauge else 0.0)]
        scales = [scale[free], abs(B) @ np.abs(u) + (abs(multiplier)*problem.mean if gauge else 0.0)]
        if gauge:
            parts.append(np.array([problem.mean @ pressure]))
            scales.append(np.array([problem.mean @ np.abs(pressure)]))
        self.defect, self.estimate = (parts[0], parts[1], float(parts[2][0]) if gauge else 0.0), None
        self.terms = scales[0], scales[1]
        return _flow_residual.normalized(parts, scales)


def density(mesh, value):
    refuse_text("mass_density", value)
    try:
        rho = region_property(mesh.linear_mesh, value, "mass_density", positive=False)
    except TypeError as exc:
        raise ValueError(str(exc)) from exc
    if np.any(rho < 0) or not np.all(np.isfinite(rho)):
        raise ValueError("mass_density must be finite and >= 0 (0 is Stokes flow)")
    return rho
