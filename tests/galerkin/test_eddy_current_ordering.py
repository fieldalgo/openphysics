# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Which column order the 2D eddy-current factor takes (galerkin.eddy_current): SciPy's default below ``_SYMMETRIC_ORDER``
free nodes, so that small solves keep their bits, and the minimum-degree order of A + A^T from there on."""
import numpy as np
import pytest

import eddy_current_cases as cases
from galerkin import eddy_current as ec


@pytest.mark.parametrize("element_order", [1, 2])
def test_a_large_solve_takes_the_minimum_degree_order_with_the_answer_of_the_default(monkeypatch, element_order):
    mesh = cases.wire_mesh(1e-3, 3e-3, 5e-4, 0)
    problem = ec.Problem(mesh, cases.SIGMA, 1.0, {"wire": "wire"}, {"outer": 0.0}, None, element_order, None)
    orders, factor = [], ec.splu

    def spy(matrix, **options):
        orders.append(options.get("permc_spec"))
        return factor(matrix, **options)
    monkeypatch.setattr(ec, "splu", spy)
    free, results = len(problem.free), []
    for limit in (free + 1, free):                           # one node short of the limit, and at it
        monkeypatch.setattr(ec, "_SYMMETRIC_ORDER", limit)
        results.append(problem.impedance(2 * np.pi * 50.0)[0])
    assert orders == ["COLAMD", "MMD_AT_PLUS_A"]
    assert np.abs(results[1] - results[0]).max() <= 1e-12 * np.abs(results[0]).max()


def test_a_large_solve_is_factored_in_the_symmetric_mode(monkeypatch):
    """From _SYMMETRIC_ORDER free nodes on the complex symmetric operator is factored in SuperLU's symmetric mode: the fill
    of the minimum-degree order, made some 300 times faster with a fifth of the memory on the two bars' 21,026 unknowns."""
    mesh = cases.wire_mesh(1e-3, 3e-3, 5e-4, 0)
    problem = ec.Problem(mesh, cases.SIGMA, 1.0, {"wire": "wire"}, {"outer": 0.0}, None, 1, None)
    asked, factor = [], ec.splu

    def spy(matrix, **options):
        asked.append(options)
        return factor(matrix, **options)
    monkeypatch.setattr(ec, "splu", spy)
    monkeypatch.setattr(ec, "_SYMMETRIC_ORDER", len(problem.free))
    problem.impedance(2 * np.pi * 50.0)
    assert asked == [{"permc_spec": "MMD_AT_PLUS_A", "options": {"SymmetricMode": True}}]
