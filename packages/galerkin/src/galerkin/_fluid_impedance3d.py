# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The force of an unbounded fluid on a closed surface that moves in it, at one frequency.

Private numerical core of galerkin.vibroacoustics3d_exterior. With q = dp/dn = rho omega^2 u_n constant per triangle and
the boundary elements of galerkin._boundary_elements3d, A p = R q, the normal force on every triangle is area times the
mean pressure, a p with a sparse. The impedance Z = a A^-1 R splits into a reactive part (Z + Z^H)/2 and a dissipative
one (Z - Z^H)/(2i). The fluid takes the power -(rho omega^3/2) u^H [(Z - Z^H)/(2i)] u, which must be that of the far
field, (1/(2 rho c)) int |F|^2, F = Phi q the far-field amplitude:

    (Z - Z^H)/(2i) = -k Phi^H W Phi,   W the weights of a rule over all directions.

Below ka of about 1 the dissipative part is far smaller than the discretization error of Z, so that the raw Z can give
energy to the structure. The operator here keeps the reactive part and takes the dissipative one from the far field:

    Z' = (Z + Z^H)/2 - i k Phi^H W Phi,

which never gives energy, differs from Z by the discretization error only, and makes the fluid's power exactly that
which radiates. ``correction`` measures the difference on a solution.
"""
import numpy as np
import scipy.sparse as sp
from scipy.linalg import lu_factor, lu_solve

from . import _boundary_elements3d as elements


def workspace_bytes(geometry, k):
    """Estimated peak bytes: A and R, the far-field matrices, and the integration's temporary arrays."""
    nodes, triangles = geometry.num_nodes, len(geometry.triangles)
    directions = 2 * _count(geometry, k) ** 2
    return int(elements.workspace_bytes(triangles, nodes) + 16 * nodes * triangles
               + 16 * directions * (nodes + triangles) * 1.5)


def _star(array):
    """The entrywise conjugate, for the adjoints A^-H, R^H and Phi^H."""
    return array.conj()


def _count(geometry, k):
    return elements.far_degree(k * np.sqrt(np.max(np.sum(geometry.nodes ** 2, axis=1)))) + 1


def _far_matrices(geometry, k, directions):
    """(D, N) and (D, T): F = Lp p + Lq q for the pressure at the nodes and dp/dn per triangle."""
    g = geometry
    points, weights = elements.FAR_RULES[6]
    y = g.points(points)
    size = len(g.triangles)
    from_pressure = np.empty((len(directions), g.num_nodes), dtype=complex)
    from_derivative = np.empty((len(directions), size), dtype=complex)
    gather = sp.csr_matrix((np.ones(3 * size), (g.triangles.ravel(), np.arange(3 * size))), shape=(g.num_nodes, 3 * size))
    weight = g.area[:, None] * weights / (4.0 * np.pi)
    for n, direction in enumerate(directions):
        phase = np.exp(-1j * k * (y @ direction)) * weight
        from_derivative[n] = -phase.sum(axis=1)
        local = np.einsum("tq,qv->tv", phase, points) * (-1j * k * (g.normal @ direction))[:, None]
        from_pressure[n] = gather @ local.ravel()
    return from_pressure, from_derivative


class FluidImpedance:
    """Z' of one surface, wavenumber and quadrature; ``wave`` loads enter through ``blocked``."""

    def __init__(self, geometry, k, quadrature=elements.DEFAULT, dissipation=True):
        g = self.geometry = geometry
        self.k, self.dissipation = k, dissipation
        self.alpha = elements.coupling(k, g.equivalent_radius)
        matrix, self.loads = elements.assemble(g, k, self.alpha, elements.EACH, quadrature)
        self.factor = lu_factor(matrix.T, overwrite_a=True, check_finite=False)              # of the transpose
        size = len(g.triangles)
        self.gather = sp.csr_matrix((np.repeat(g.area / 3.0, 3), (np.repeat(np.arange(size), 3), g.triangles.ravel())),
                                    shape=(size, g.num_nodes))
        directions, self.weights = elements.sphere_rule(_count(g, k))
        self.from_pressure, self.from_derivative = _far_matrices(g, k, directions)

    def pressure(self, derivative):
        """A^-1 R q, the surface pressure of the motion."""
        return self._solve(self.loads @ derivative)

    def blocked(self, load):
        """A^-1 b: the pressure on the body held rigid, of an incident load."""
        return self._solve(load)

    def _solve(self, load):
        return lu_solve(self.factor, load, trans=1, check_finite=False)

    def _solve_adjoint(self, load):
        return _star(lu_solve(self.factor, _star(load), trans=0, check_finite=False))

    def amplitude(self, pressure, derivative):
        return self.from_pressure @ pressure + self.from_derivative @ derivative

    def force(self, derivative):
        """(Z' q, Z q): normal force per triangle, positive against the body."""
        pressure = self.pressure(derivative)
        raw = self.gather @ pressure
        if not self.dissipation:
            return raw, raw
        weighted = self.weights * self.amplitude(pressure, derivative)
        back = 0.5 * (self.gather.T @ derivative) - 1j * self.k * _star(_star(weighted) @ self.from_pressure)
        adjoint = _star(_star(self._solve_adjoint(back)) @ self.loads)
        return 0.5 * raw + adjoint - 1j * self.k * _star(_star(weighted) @ self.from_derivative), raw
