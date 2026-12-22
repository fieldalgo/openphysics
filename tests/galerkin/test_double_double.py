# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin._double_double against exact rational arithmetic, and the porous solvers' independence of long double."""
from fractions import Fraction

import numpy as np
import pytest
import scipy.sparse as sp

from galerkin import _double_double as dd
from galerkin.poroelasticity import solve_poroelasticity
from galerkin.mesh import rectangle_mesh


def exact(pair, k):
    return Fraction(float(pair[0][k])) + Fraction(float(pair[1][k]))


def spread_values(rng, n):
    return rng.standard_normal(n) * 10.0 ** rng.integers(-8, 9, n)


def test_sum_and_product_are_error_free():
    rng = np.random.default_rng(1)
    a, b = spread_values(rng, 500), spread_values(rng, 500)
    for pair, combine in ((dd.two_sum(a, b), lambda x, y: x + y), (dd.two_product(a, b), lambda x, y: x * y)):
        assert all(exact(pair, k) == combine(Fraction(a[k]), Fraction(b[k])) for k in range(len(a)))


def test_a_sparse_product_is_exact_to_1e_31_of_its_terms():
    """Rows with cancelling terms over 16 decades, an empty row, repeated entries, and x a true pair."""
    rng = np.random.default_rng(2)
    rows, cols = rng.integers(0, 39, 600), rng.integers(0, 30, 600)
    A = sp.coo_matrix((spread_values(rng, 600), (rows, cols)), shape=(40, 30))
    x = rng.standard_normal(30), 1e-17 * rng.standard_normal(30)
    got = dd.Product(A)(x)
    for i in range(40):
        terms = [Fraction(v) * exact(x, c) for v, r, c in zip(A.data.tolist(), rows, cols) if r == i]
        assert abs(exact(got, i) - sum(terms, Fraction(0))) <= Fraction(1, 10 ** 31) * sum(map(abs, terms), Fraction(0))


def test_scale_add_and_concatenate():
    x = np.array([1.0, -3.0]), np.array([1e-17, 2e-17])
    y = dd.add(dd.scale(x, 3.0), dd.scale(x, -3.0))
    assert np.all(y[0] == 0) and np.all(y[1] == 0)
    joined = dd.concatenate([x, y])
    assert joined[0].tolist() == [1.0, -3.0, 0.0, 0.0] and joined[1].tolist() == [1e-17, 2e-17, 0.0, 0.0]


@pytest.mark.parametrize("scheme", ["backward_euler", "bdf2"])
def test_a_poroelastic_run_has_the_same_bits_without_an_extended_long_double(scheme, monkeypatch):
    def run():
        mesh = rectangle_mesh(1.0, 1.0, 6, 6)
        r = solve_poroelasticity(
            mesh, youngs_modulus=1e7, poisson_ratio=0.3, biot_coefficient=1.0, storage_coefficient=0.0,
            permeability=1e-12, dynamic_viscosity=1e-3, time=np.linspace(0.0, 1.0, 5), time_integration=scheme,
            prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0}, prescribed_pore_pressure={"top": 1e5},
            traction={"top": (0.0, -1e4)}, initial_pore_pressure=1e5)
        return [r.displacement, r.pore_pressure, r.fluid_balance_residual,
                *r.outward_volumetric_flow_rate_per_depth.values(), *r.reaction_force_per_depth.values()]
    here = run()
    monkeypatch.setattr(np, "longdouble", np.float64)
    assert all(np.array_equal(a, b) for a, b in zip(here, run()))
