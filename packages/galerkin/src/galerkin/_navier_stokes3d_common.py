# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 3D Taylor-Hood Navier-Stokes system behind galerkin.navier_stokes3d and galerkin.transient_navier_stokes3d:
the convection operator C(w) and its Newton part on a galerkin._stokes3d_common.Setup, the linear solves, the
normalized residual (its momentum part against the pressure measured from its reference, galerkin._flow_residual)
and the mass-density input.

Package-private: both solvers import it so that neither reads the other's private names. Moved unchanged from
galerkin.navier_stokes3d.
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import _flow_residual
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
        self.pressure_groups = _flow_residual.pressure_groups(mesh.linear_mesh.tets, problem.nv)
        self.rounding = _flow_residual.NONE

    def _blocks(self, u, newton):
        """COO triples of C(u) (newton False) or N(u) (newton True), assembled per block of tetrahedra."""
        U = u.reshape(-1, 3)
        rows, cols, vals = [], [], []
        comp = np.arange(3)
        for start in range(0, len(self.tets), _CHUNK):
            sl = slice(start, start + _CHUNK)
            tets = self.tets[sl]
            weights = self.weights[sl]
            grad = np.einsum("qnk,tki->tqni", self.deriv, self.problem.gradients[sl])     # (t, Q, 10, 3)
            local_u = U[tets]                                                              # (t, 10, 3)
            if newton:
                g = np.einsum("tqnj,tni->tqij", grad, local_u)                            # du_i/dx_j
                local = np.einsum("tq,qa,qb,tqij->taibj", weights, self.values, self.values, g)
                r = 3*tets[:, :, None, None, None] + comp[None, None, :, None, None]
                c = 3*tets[:, None, None, :, None] + comp[None, None, None, None, :]
            else:                                                     # the same scalar block on each component
                w = np.einsum("qn,tnd->tqd", self.values, local_u)
                scalar = np.einsum("tq,qa,tqd,tqbd->tab", weights, self.values, w, grad)
                local = np.broadcast_to(scalar[:, :, :, None], scalar.shape + (3,))
                r = 3*tets[:, :, None, None] + comp[None, None, None, :]
                c = 3*tets[:, None, :, None] + comp[None, None, None, :]
            shape = local.shape
            rows.append(np.broadcast_to(r, shape).ravel())
            cols.append(np.broadcast_to(c, shape).ravel())
            vals.append(local.ravel())
        n = 3*self.n2
        return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))

    def oseen(self, u):
        """C(u): entries int rho N_a (u . grad N_b) on matching components."""
        return self._blocks(u, newton=False)

    def newton_part(self, u):
        """N(u): entries int rho N_a N_b du_i/dx_j at row (a, i), column (b, j)."""
        return self._blocks(u, newton=True)

    def solve(self, matrix, rhs):
        """Velocity (with the prescribed values), pressure and multiplier of [[matrix, B^T], [B, 0]] x = [rhs, 0]."""
        setup, problem = self.setup, self.problem
        u, free = setup.u.copy(), setup.free
        B = problem.B
        blocks = [[matrix[free][:, free], B[:, free].T], [B[:, free], None]]
        parts = [(rhs - matrix @ u)[free], -(B @ u)]
        if setup.enclosed:
            c = sp.csr_matrix(problem.mean[None, :])
            blocks = [[blocks[0][0], blocks[0][1], None], [blocks[1][0], None, c.T], [None, c, None]]
            parts.append(np.zeros(1))
        system = sp.bmat(blocks, format="csc")
        b = np.concatenate(parts)
        lu = splu(system, permc_spec=_ORDERING)
        x = lu.solve(b)
        for _ in range(_REFINEMENT_STEPS):
            x += lu.solve(b - system @ x)
        residual = system @ x - b
        scale = max(np.max(abs(system) @ np.abs(x) + np.abs(b)), np.finfo(float).tiny)
        u[free] = x[:len(free)]
        pressure = x[len(free):len(free) + self.nv]
        # the momentum rows against the pressure measured from its reference, with the rounding floor (as the
        # nonlinear stop): a large constant pressure fills |B^T| |p| + |rhs| but not the solve's information
        rows = np.zeros(len(u))
        rows[free] = residual[:len(free)]
        part = _flow_residual.momentum(rows, abs(matrix) @ np.abs(u), B.T, pressure, self.pressure_groups, rhs,
                                       free) if np.all(np.isfinite(x)) else None
        if (part is None or _flow_residual.ratio(part, _flow_residual.TOLERANCE) > 1.0
                or np.max(np.abs(residual[len(free):]), initial=0.0) > 1e-10*scale):
            raise ValueError("Navier-Stokes linear solve failed the normalized residual tolerance (singular or "
                             "ill-conditioned)")
        multiplier = float(x[-1]) if setup.enclosed else 0.0
        return u, pressure, multiplier

    def residual(self, u, pressure, multiplier):
        """The normalized residual of the nonlinear system: momentum at the free velocity components, continuity
        and (enclosed) the gauge, each relative to the largest magnitude of the terms that make it up; the momentum
        against the pressure measured from its reference, with the rounding floor (galerkin._flow_residual). Sets
        ``rounding``, the state of this iterate."""
        setup, problem = self.setup, self.problem
        A, B, load, free = problem.A, problem.B, setup.load, setup.free
        C = self.oseen(u)
        momentum = A @ u + C @ u + B.T @ pressure - load
        part = self.momentum_part(momentum, abs(A) @ np.abs(u) + abs(C) @ np.abs(u), pressure, load)
        gauge = setup.enclosed
        parts = [B @ u + (multiplier*problem.mean if gauge else 0.0)]
        scales = [abs(B) @ np.abs(u) + (abs(multiplier)*problem.mean if gauge else 0.0)]
        if gauge:
            parts.append(np.array([problem.mean @ pressure]))
            scales.append(np.array([problem.mean @ np.abs(pressure)]))
        return max(_flow_residual.ratio(part, _flow_residual.TOLERANCE), _flow_residual.normalized(parts, scales))

    def momentum_part(self, momentum, terms, pressure, load):
        """The momentum part at the free components against the pressure measured from its reference; sets
        ``rounding`` (galerkin._flow_residual)."""
        part = _flow_residual.momentum(momentum, terms, self.problem.B.T, pressure, self.pressure_groups, load,
                                       self.setup.free)
        self.rounding = _flow_residual.rounding(part, _flow_residual.TOLERANCE)
        return part


def density(mesh, value):
    refuse_text("mass_density", value)
    try:
        rho = region_property(mesh.linear_mesh, value, "mass_density", positive=False)
    except TypeError as exc:
        raise ValueError(str(exc)) from exc
    if np.any(rho < 0) or not np.all(np.isfinite(rho)):
        raise ValueError("mass_density must be finite and >= 0 (0 is Stokes flow)")
    return rho
