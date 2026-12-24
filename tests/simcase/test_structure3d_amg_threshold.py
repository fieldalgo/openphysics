# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Which preconditioner a first-order elastic problem solved once takes (``simcase.structure3d``): the diagonal,
then AMG where the diagonal does not converge, from ``AMG_FROM_FREE`` free unknowns on; below it the diagonal, then a
factorization. The threshold is the smallest measured size from which AMG was never more than 10 % slower than the
factorization on any measured model, slowest of three runs each (its comment gives the table)."""
import pytest

import simcase.structure3d_p2 as p2
from simcase import structure3d


def test_the_threshold_is_the_measured_one():
    assert structure3d.AMG_FROM_FREE == 262_116


@pytest.mark.parametrize("free, expected", [(262_115, "diagonal"), (262_116, "diagonal_then_amg"),
                                            (10_086, "diagonal"), (438_204, "diagonal_then_amg")])
def test_each_side_of_the_threshold(monkeypatch, free, expected):
    monkeypatch.setattr(p2, "amg_available", lambda: True)
    assert structure3d.one_solve_preconditioner(free) == expected


def test_without_pyamg_the_diagonal_and_a_factorization(monkeypatch):
    monkeypatch.setattr(p2, "amg_available", lambda: False)
    assert structure3d.one_solve_preconditioner(10 ** 7) == "diagonal"
