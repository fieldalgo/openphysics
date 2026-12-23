# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Small vibration of an actuated 3D solid about a static state at a fixed voltage: K_c phi = (2 pi f)^2 M phi.

Internal to electrostatic_actuation3d. K_c is the tangent of the state with the quasi-static field and the motion of the gap
condensed (_actuation3d.Model.coupled), M the consistent mass of the solid's ten-node tetrahedra in the given shape. K_c is
only applied, so its inverse is applied by conjugate gradients with the solid's factor.
"""
import numpy as np
import scipy.linalg
from scipy.sparse.linalg import ArpackNoConvergence, LinearOperator, eigsh

from ._actuation3d import KrylovStall
from ._pencil3d import vector_mass
from ._quadratic_bulk3d import tet10_basis
from .buckling3d import RULE14
from .core.eigen import arpack_rng

DENSE = 60                          # solids with fewer unknowns are solved with a dense eigensolver
INNER = 1e-12                       # relative error of an inverse in the energy norm of its preconditioner
INNER_MAX = 200
RESIDUAL = 1e-6
_N = tet10_basis(RULE14[0])[0]


def inverted(apply, precondition, right):
    """x of apply(x) = right by preconditioned conjugate gradients, both operators symmetric and positive definite."""
    x, r = np.zeros(len(right)), np.array(right, dtype=float)
    z = precondition(r)
    p, size = z, r @ z
    goal = INNER**2*size
    for _ in range(INNER_MAX):
        if size <= goal:
            return x
        q = apply(p)
        curvature = p @ q
        if not curvature > 0:
            raise KrylovStall("the stiffness of a state is not positive definite: it is too close to the loss of stability")
        x, r = x + size/curvature*p, r - size/curvature*q
        z = precondition(r)
        size, last = r @ z, size
        p = z + size/last*p
    raise KrylovStall(f"the stiffness of a state was not inverted to {INNER:g} in {INNER_MAX} iterations")


class Vibration:
    """The nondimensional eigenproblem of a curve (electrostatic_actuation3d._Curve): stiffness over E, mass over the density
    and L^3."""

    def __init__(self, curve):
        self.curve, self.model = curve, curve.model
        solid = self.model.solid
        self.mass = vector_mass(solid.pattern(solid.volume[:, None, None]*np.einsum("q,qa,qb->ab", RULE14[1], _N, _N)))[self.model.free][:, self.model.free]
        self.lowest = 0.0                                  # the first eigenvalue without a voltage, once it is known

    def modes(self, state, count):
        """(eigenvalues, mass-normalized vectors on the free unknowns, relative residuals) of a complete state, none missed."""
        m, mass, n = self.model, self.mass, len(self.model.free)
        if count > n:
            raise ValueError(f"mode_count must not exceed the number of free displacement components ({n})")
        stiffness = m.coupled(m.solid_stiffness(state.u), state.beta, state.gap)
        shift = 0.1*self.lowest                             # K_c + shift M stays regular up to the loss of stability
        apply = (lambda x: stiffness @ x + shift*(mass @ x)) if shift else (lambda x: stiffness @ x)

        def inverse(x):
            return inverted(apply, state.factor.solve, np.ravel(x))
        wanted = min(n, count + 1)                          # the next one places the shift of the count below
        if n <= DENSE or 3*wanted >= n:
            dense = np.stack([stiffness @ c for c in np.eye(n)], axis=1)
            values, vectors = scipy.linalg.eigh(0.5*(dense + dense.T), mass.toarray(), subset_by_index=(0, count - 1))
        else:
            for more in (0, 4, 12, 28):
                k = min(n - 1, wanted + more)
                try:
                    values, vectors = eigsh(stiffness, k=k, M=mass, sigma=-shift, tol=0, ncv=min(n, max(2*k + 1, 24)),
                                            OPinv=LinearOperator((n, n), matvec=inverse, dtype=float),
                                            v0=np.random.default_rng(1).standard_normal(n), **arpack_rng("eigsh"))
                except ArpackNoConvergence as exc:
                    raise KrylovStall("the natural frequencies of a state did not converge") from exc
                order = np.argsort(values)
                values, vectors = values[order], vectors[:, order]
                # as many eigenvalues below a shift between two found ones as were found there, by a separate iteration
                gaps = np.diff(values[count - 1:])/np.abs(values[count:])
                at = count - 1 + int(np.argmax(gaps > 1e-6))
                if np.any(gaps > 1e-6) and self.below(stiffness, 0.5*(values[at] + values[at + 1]), at + 2) == at + 1:
                    break
            else:
                raise ValueError("the eigensolver missed a natural frequency; ask for another mode_count")
            values, vectors = values[:count], vectors[:, :count]
        # in displacements: the residual in forces drowns in the rounding of the stiff motions
        error = vectors - np.column_stack([inverse(c) for c in (mass @ vectors).T])*(values + shift)
        residual = np.sqrt(np.sum(error*(mass @ error), axis=0))
        if not np.all(residual <= RESIDUAL):
            raise KrylovStall(f"a vibration mode has the residual {np.max(residual):.2g}, above {RESIDUAL:g}")
        return values, vectors, residual

    def below(self, stiffness, value, count):
        """How many eigenvalues lie below ``value``: by the law of inertia, the negative ones of K_c - value M."""
        curve = self.curve
        shifted = LinearOperator(stiffness.shape, matvec=lambda x: stiffness @ np.ravel(x) - value*(self.mass @ np.ravel(x)), dtype=float)
        return self.model.lowest(shifted, curve.reference, curve.reference_factor, count)[1]
