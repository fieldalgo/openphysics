# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The eigenvalue a vector of a complex symmetric pencil gives, against rational arithmetic."""
from fractions import Fraction

import numpy as np
import pytest
import scipy.sparse as sp

from galerkin import _waveguide_kernels as waveguide
from galerkin.core import eigen
from galerkin.mesh import rectangle_mesh

UNIT = np.finfo(float).eps


def exact_bilinear(matrix, x):
    real, imag = Fraction(0), Fraction(0)
    matrix = matrix.tocoo()
    for i, j, d in zip(matrix.row, matrix.col, matrix.data):
        ar, ai = Fraction(float(x[i].real)), Fraction(float(x[i].imag))
        br, bi = Fraction(float(x[j].real)), Fraction(float(x[j].imag))
        pr, pi = ar * br - ai * bi, ar * bi + ai * br
        dr, di = Fraction(float(d.real)), Fraction(float(d.imag))
        real += dr * pr - di * pi
        imag += dr * pi + di * pr
    return real, imag


def exact_quotient(a, b, x):
    (ar, ai), (br, bi) = exact_bilinear(a, x), exact_bilinear(b, x)
    size = br * br + bi * bi
    return complex(float((ar * br + ai * bi) / size), float((ai * br - ar * bi) / size))


def pencil(seed, cancel):
    """A random complex symmetric pencil and a vector whose x^T B x is about ``cancel`` of its terms."""
    rng = np.random.default_rng(seed)
    n = 40

    def symmetric():
        m = sp.random(n, n, 0.2, random_state=rng, data_rvs=rng.standard_normal).toarray()
        m = m + 1j * (m != 0) * rng.standard_normal((n, n))
        return m + m.T + np.diag(rng.standard_normal(n) + 3.0)

    a, b = symmetric(), symmetric()
    u, v = rng.standard_normal(n) + 1j * rng.standard_normal(n), rng.standard_normal(n) + 0j
    # x = u + t v with x^T B x = cancel * |u|^2
    t = np.roots([v @ b @ v, 2 * (u @ b @ v), u @ b @ u - cancel * np.linalg.norm(u) ** 2])[0]
    return sp.csc_matrix(a), sp.csc_matrix(b), u + t * v


@pytest.mark.parametrize("cancel", [1.0, 1e-3, 1e-6])
def test_the_quotient_is_the_exact_one_rounded(cancel):
    plain = []
    for seed in range(6):
        a, b, x = pencil(seed, cancel)
        exact = exact_quotient(a, b, x)
        assert abs(eigen.symmetric_rayleigh(a, b, x, 0.0) - exact) <= 8 * UNIT * abs(exact)
        plain.append(abs((x @ (a @ x)) / (x @ (b @ x)) - exact) / abs(exact))
    if cancel == 1e-6:      # what the plain sums lose, so that the bound above says something
        assert max(plain) > 1e-11


def test_a_vector_without_a_norm_keeps_the_eigenvalue_of_the_solver():
    # x = (1, i) lies in the eigenspace of a double eigenvalue and x^T x = 0
    b = sp.identity(2, dtype=complex, format="csc")
    assert eigen.symmetric_rayleigh(3.0 * b, b, np.array([1.0, 1.0j]), 2.5) == 2.5
    assert eigen.symmetric_rayleigh(3.0 * b, b, np.array([1.0, 0.5j]), 2.5) == 3.0


def test_the_solver_returns_the_eigenvalue_of_its_vector(monkeypatch):
    """An error put on the roots of the search leaves the indices of a lossy guide where they were."""
    mesh = rectangle_mesh(2.0, 1.0, 12, 6)
    centre = mesh.nodes[mesh.triangles].mean(axis=1)
    eps = np.where(abs(centre[:, 1] - 0.5) < 0.2, 9.0 - 0.5j, 2.0 + 0.0j)
    walls = np.unique(np.concatenate(list(mesh.boundary.values())))

    def solve():
        return waveguide.solve_modes(mesh, eps, 4.0, 2.5, 3, pec_nodes=walls)[0]
    before, search = solve(), waveguide.spla.eigs
    assert len(before)

    def disturbed(*args, **options):
        nu, vectors = search(*args, **options)
        return nu * (1 + 1e-9), vectors

    monkeypatch.setattr(waveguide.spla, "eigs", disturbed)
    after = solve()
    assert np.max(abs(after - before) / abs(before)) <= 4 * UNIT
