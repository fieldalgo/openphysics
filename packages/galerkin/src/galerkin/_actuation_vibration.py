# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Small vibration of an actuated solid about a static state at a fixed voltage: K_c phi = (2 pi f)^2 M phi.

Internal to electrostatic_actuation. K_c is the tangent stiffness of the state with the quasi-static field and the gap's
mesh condensed (elastic, geometric and electrostatic parts), M the consistent P2 mass of the reference configuration.
"""
import numpy as np
import scipy.linalg
import scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, eigsh

from . import _p2_geometry as _p2
from .core.eigen import arpack_search
from .core.quadrature import triangle_symmetric_rule

DENSE = 40                          # solids with fewer unknowns are solved with a dense eigensolver
RESIDUAL = 1e-6
UNRESOLVED = 0.1                    # the share of the surface motion that no mesh resolves, above which a mode is reported


class RefinedSolve:
    """K^-1 f by the factors of K and iterative refinement, the residual f - K x computed in twice the working precision.

    The low modes of a slender solid need it: their stiffness is smaller than that of an element by (length/element)^4,
    which at a length of 400 thicknesses leaves three digits of a plain solve, and residuals in working precision stop the
    refinement at five. The doubled precision is Dekker's product and Knuth's sum, the same on every platform."""
    STEPS = 12

    def __init__(self, matrix, factors):
        K = matrix.tocsr()
        K.sum_duplicates()
        self.factors = factors
        count = np.diff(K.indptr)
        inside = np.arange(count.max())[None, :] < count[:, None]
        self.values, self.columns = np.zeros(inside.shape), np.zeros(inside.shape, dtype=int)     # rows padded with zeros
        self.values[inside], self.columns[inside] = K.data, K.indices
        self.high = self._high(self.values)
        self.low = self.values - self.high

    @staticmethod
    def _high(a):
        c = 134217729.0*a                                   # 2^27 + 1
        return c - (c - a)

    def residual(self, f, x):
        y = x[self.columns]
        p = self.values*y
        high = self._high(y)
        low = y - high
        lost = ((self.high*high - p) + self.high*low + self.low*high) + self.low*low        # p + lost = values*y exactly
        total, rest = f.copy(), -np.sum(lost, axis=1)
        for q in p.T:
            new = total - q
            b = new - total
            rest += (total - (new - b)) - (q + b)
            total = new
        return total + rest

    def __call__(self, f):
        x = self.factors.solve(f)
        last = np.inf
        for _ in range(self.STEPS):
            step = self.factors.solve(self.residual(f, x))
            size = np.max(np.abs(step))
            if not size < 0.5*last:
                break
            x, last = x + step, size
            if size <= 1e-15*np.max(np.abs(x)):
                break
        return x


class Vibration:
    """The nondimensional eigenproblem of an actuation model (electrostatic_actuation._Model): stiffness over E,
    mass over the density and L^2."""

    def __init__(self, model):
        self.model, n = model, model.n
        block, (bary, weights) = model.solid, triangle_symmetric_rule(6)
        shape = _p2.basis(bary)
        local = np.einsum("t,q,qi,qj->tij", block.area, weights, shape, shape)
        rows, cols = np.repeat(block.cells, 6, axis=1).ravel(), np.tile(block.cells, (1, 6)).ravel()
        mass = sp.csr_matrix((local.ravel(), (rows, cols)), (n, n))
        full = sp.block_diag([mass, mass, sp.csr_matrix((3*n, 3*n))], format="csr")
        self.on_free = full[model.free][:, model.free]
        self.solid = model.solid_free
        self.rest = np.setdiff1d(np.arange(len(model.free)), self.solid)
        self.mass = self.on_free[self.solid][:, self.solid].tocsc()

    def modes(self, z, beta, count):
        """(eigenvalues, mass-normalized vectors on the solid's free unknowns, relative residuals), none missed."""
        model, s, g, n = self.model, self.solid, self.rest, len(self.solid)
        if count > n:
            raise ValueError(f"mode_count must not exceed the number of free displacement components ({n})")
        K = model.tangent(z, beta)[0].tocsc()
        solve = RefinedSolve(K, model.factor(K))

        def inverse(x):
            """K_c^-1 x: the full tangent solved with a load on the solid alone, refined until it no longer improves."""
            f = np.zeros(K.shape[0])
            f[s] = x
            return solve(f)[s]
        wanted = min(n, count + 1)                          # the next one places the shift of the count below
        if n <= DENSE or 3*wanted >= n:
            # the largest eigenvalues of L^T K_c^-1 L are 1/values: the low modes keep their digits
            L = np.linalg.cholesky(self.mass.toarray())
            C = L.T @ np.column_stack([inverse(column) for column in L.T])
            values, vectors = np.linalg.eigh(0.5*(C + C.T))
            values, vectors = 1.0/values[::-1][:count], scipy.linalg.solve_triangular(L.T, vectors[:, ::-1][:, :count])
        else:
            to_gap, inner = K[s][:, g], model.factor(K[g][:, g])

            def stiffness(x):
                return K[s][:, s] @ x - to_gap @ inner.solve(to_gap.T @ x)
            for more in (0, 4, 12, 28):
                k = min(n - 1, wanted + more)
                values, vectors = arpack_search(
                    eigsh, LinearOperator((n, n), matvec=stiffness, dtype=float), k=k, M=self.mass, sigma=0.0,
                    OPinv=LinearOperator((n, n), matvec=lambda x: inverse(np.ravel(x)), dtype=float),
                    ncv=min(n, max(2*k + 1, 24)), v0=np.random.default_rng(0).standard_normal(n), tol=0)
                order = np.argsort(values)
                values, vectors = values[order], vectors[:, order]
                # by inertia: as many eigenvalues below a shift between two found ones as were found there
                gaps = np.diff(values[count - 1:])/np.abs(values[count:])
                at = count - 1 + int(np.argmax(gaps > 1e-8))
                if not np.any(gaps > 1e-8):
                    continue
                interior, S = model.condensed(K - 0.5*(values[at] + values[at + 1])*self.on_free)
                if interior + int(np.sum(np.linalg.eigvalsh(S) < 0)) == at + 1:
                    break
            else:
                raise ValueError("the eigensolver missed a natural frequency; ask for another mode_count")
            values, vectors = values[:count], vectors[:, :count]
        # in displacements: the residual in forces drowns in the rounding of the stiff motions
        error = vectors - np.column_stack([inverse(column) for column in (self.mass @ vectors).T])*values
        residual = np.sqrt(np.sum(error*(self.mass @ error), axis=0))
        if not np.all(residual <= RESIDUAL):
            raise ValueError(f"an eigenpair has the residual {np.max(residual):.2g}, above {RESIDUAL:g}: the stiffness is too close to "
                             "singular for double precision, because the solid is very slender, a mesh element very flat or the state very "
                             "near the loss of stability")
        return values, vectors, residual

    def unresolved(self, vectors):
        """The share of each vector's squared surface motion outside the motions the mesh resolves."""
        model = self.model
        full = np.zeros((len(model.free), vectors.shape[1]))
        full[self.solid] = vectors
        u = full[model.surface_free]
        total = np.sum(u**2, axis=0)
        # a mode that hardly moves the surface is not a surface wave
        whole = np.max(np.abs(vectors), axis=0)**2*len(u)
        rough = np.sum((u - model.resolved @ (model.resolved.T @ u))**2, axis=0)
        return np.where(total > 1e-12*whole, rough/np.maximum(total, 1e-300), 0.0)
