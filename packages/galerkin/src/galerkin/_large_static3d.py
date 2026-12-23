# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal module, consistent units: static equilibrium of a spinning solid at large displacements.

Total Lagrangian form on the undeformed mesh, for large rotations and small strains: the St. Venant-Kirchhoff law
S = lame tr(E) I + 2 mu E with the Green strain E = (F^T F - I) / 2 and the moduli of linear elasticity. With the
centrifugal force taken at the deformed positions, u solves

    F_int(u) = t [Omega^2 M_c (x - x0 + u) + f],    t from 0 to 1,

M_c the mass on the components across the spin axis and f dead loads. ``tangent`` is the exact derivative of F_int.
One point per linear tetrahedron and 14 per ten-node tetrahedron integrate both exactly.
"""
import numpy as np
from scipy import sparse

from . import _elasticity3d, _pencil3d, buckling3d
from ._quadratic_bulk3d import QuadraticBulk
from .mesh3d import Mesh3D

#: a Newton step below this fraction of the largest displacement ends the iteration
STEP = 1e-9
#: Newton steps per load step, and the smallest load step before the solve is refused
ITERATIONS, SMALLEST = 15, 1 / 256


class LargeStatic:
    """Internal forces and tangent of one solid, and its equilibrium at a speed."""

    def __init__(self, mesh, *, youngs_modulus, poisson_ratio):
        linear = mesh if isinstance(mesh, Mesh3D) else mesh.linear_mesh
        gradients, volumes = _elasticity3d.element_geometry(linear)
        _, _, shear, lame = _elasticity3d.elastic_moduli(linear, youngs_modulus, poisson_ratio)
        self.shear, self.lame = (np.broadcast_to(v, len(volumes)) for v in (shear, lame))
        self.mesh, self.tets = mesh, mesh.tets
        if linear is mesh:
            self.grad, self.weights = gradients[:, None], volumes[:, None]
        else:
            self.grad = np.einsum("qak,tkj->tqaj", _pencil3d.D14, gradients)
            self.weights = volumes[:, None] * buckling3d.RULE14[1]
        self.size = 3 * mesh.num_nodes
        dofs = (3 * self.tets[:, :, None] + np.arange(3)).reshape(len(self.tets), -1)
        n = dofs.shape[1]
        self.dofs, self.rows, self.cols = dofs, np.repeat(dofs, n, axis=1).ravel(), np.tile(dofs, (1, n)).ravel()

    def displacement_gradient(self, u):
        """d u_i / d x_j at the quadrature points (T, Q, 3, 3)."""
        local = u.reshape(-1, 3)[self.tets]
        return np.einsum("tqaj,tai->tqij", self.grad, local - local[:, :1])

    def stress(self, du):
        """The second Piola-Kirchhoff stress."""
        green = (du + du.swapaxes(-1, -2) + du.swapaxes(-1, -2) @ du) / 2
        trace = np.trace(green, axis1=-2, axis2=-1)
        return (self.lame[:, None, None, None] * trace[:, :, None, None] * np.eye(3)
                + 2 * self.shear[:, None, None, None] * green)

    def internal(self, u):
        du = self.displacement_gradient(u)
        first = self.stress(du)
        first = first + du @ first
        local = np.einsum("tq,tqij,tqaj->tai", self.weights, first, self.grad)
        force = np.zeros((self.size // 3, 3))
        np.add.at(force, self.tets, local)
        return force.ravel()

    def tangent(self, u, stress=None):
        """The derivative of ``internal`` at u; ``stress`` replaces the stress that belongs to u."""
        du = self.displacement_gradient(u)
        stress = self.stress(du) if stress is None else stress
        f = np.eye(3) + du
        pushed = np.einsum("tqij,tqaj->tqai", f, self.grad)
        left = f @ f.swapaxes(-1, -2)
        dot = np.einsum("tqai,tqbi->tqab", self.grad, self.grad)
        lame, shear = self.weights * self.lame[:, None], self.weights * self.shear[:, None]
        block = (np.einsum("tq,tqai,tqbj->taibj", lame, pushed, pushed, optimize=True)
                 + np.einsum("tq,tqaj,tqbi->taibj", shear, pushed, pushed, optimize=True)
                 + np.einsum("tq,tqab,tqij->taibj", shear, dot, left, optimize=True))
        geometric = np.einsum("tq,tqai,tqij,tqbj->tab", self.weights, self.grad, stress, self.grad, optimize=True)
        for i in range(3):
            block[:, :, i, :, i] += geometric
        return sparse.coo_matrix((block.ravel(), (self.rows, self.cols)), shape=(self.size, self.size)).tocsr()

    def equilibrium(self, *, elastic, across, squared_speed, offset, dead, fixed):
        """u (3 N,) at Omega^2 = ``squared_speed``. ``across`` is M_c on all components, ``offset`` x - x0,
        ``dead`` the nodal dead loads and ``fixed`` the supports {component index: metres}."""
        held = np.fromiter(fixed, dtype=int)
        given = np.array([fixed[i] for i in held])
        free = np.setdiff1d(np.arange(self.size), held)
        spin = squared_speed * across
        constant = spin @ offset.ravel() + dead
        u, reached, step = np.zeros(self.size), 0.0, 1.0
        if not np.any(constant) and not np.any(given):
            return u
        while reached < 1:
            target = min(1.0, reached + step)
            # the last equilibrium scaled up is a good start: the response is nearly linear in t
            trial = u * (target / reached if reached else 1.0)
            trial[held] = target * given
            if self._newton(trial, target, constant, spin, elastic, free):
                u, reached, step = trial, target, 2 * step
            else:
                step /= 2
                if step < SMALLEST:
                    raise ValueError(f"no static equilibrium of the spinning solid was found beyond {reached:.4g} of its "
                                     "loads: it may buckle or its strains may be too large")
        return u

    def _newton(self, u, t, constant, spin, elastic, free):
        previous = np.inf
        for _ in range(ITERATIONS):
            residual = (t * (constant + spin @ u) - self.internal(u))[free]
            matrix = (self.tangent(u) - t * spin)[free][:, free]
            scale, (matrix,) = _pencil3d.scaled(elastic[free][:, free], (matrix,))
            try:
                move = scale * _pencil3d.factorize(matrix)[0](scale * residual)
            except _pencil3d.Singular:
                return False
            u[free] += move
            size, largest = np.max(np.abs(move)), np.max(np.abs(u))
            if not np.isfinite(size) or size > 1e3 * previous:
                return False
            if size <= STEP * largest:
                return True
            previous = size
        return False


def dead_load(mesh, traction, body_force_density, *, youngs_modulus, poisson_ratio):
    """Consistent nodal forces (3 N,) of tractions and a constant body force."""
    if traction is None and body_force_density is None:
        return np.zeros(3 * mesh.num_nodes)
    if isinstance(mesh, Mesh3D):
        _, volumes = _elasticity3d.element_geometry(mesh)
        return _elasticity3d.applied_load(mesh, volumes, body_force_density, traction).ravel()
    return QuadraticBulk(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                         body_force_density=body_force_density, traction=traction).applied.ravel()
