# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""solve_steady_heat_3d(..., element_order=2, before_factorization=...): the caller's word before the
factorization that follows an iteration whose result was not accepted.

The iteration is made to refuse by a stand-in for ``_spd_solve.iterate_dirichlet`` that returns None (not
accepted); the fallback is then galerkin's direct solve, as on a system whose iteration stalls."""
import numpy as np
import pytest

import galerkin._spd_solve as spd
import galerkin._thermal3d_p2 as p2
from galerkin.mesh3d import box_mesh
from galerkin.thermal3d import solve_steady_heat_3d

from test_thermal3d_p2_iterate import N_BELOW, N_CI, harmonic


class Refused(Exception):
    pass


def _not_accepted(monkeypatch):
    calls = {"iterated": 0, "direct": 0}
    direct = p2._solve_dirichlet

    def iteration(*args, **kwargs):
        calls["iterated"] += 1
        return None

    def direct_call(*args):
        calls["direct"] += 1
        return direct(*args)
    monkeypatch.setattr(spd, "iterate_dirichlet", iteration)
    monkeypatch.setattr(p2, "_solve_dirichlet", direct_call)
    return calls


def test_a_refusal_before_the_factorization_ends_the_solve(monkeypatch):
    mesh, _, keywords = harmonic(N_CI)
    calls = _not_accepted(monkeypatch)
    asked = []

    def refuse(free):
        asked.append(free)
        raise Refused(free)
    with pytest.raises(Refused):
        solve_steady_heat_3d(mesh, element_order=2, before_factorization=refuse, **keywords)
    assert asked == [12_167] and calls == {"iterated": 1, "direct": 0}


def test_a_return_lets_the_factorization_go_on_to_the_same_bits(monkeypatch):
    mesh, _, keywords = harmonic(N_CI)
    plain = solve_steady_heat_3d(mesh, element_order=2, **keywords)        # the iteration accepted, today's path
    calls = _not_accepted(monkeypatch)
    fallback = solve_steady_heat_3d(mesh, element_order=2, **keywords)
    asked = []
    guarded = solve_steady_heat_3d(mesh, element_order=2, before_factorization=asked.append, **keywords)
    assert asked == [12_167] and calls == {"iterated": 2, "direct": 2}
    assert np.array_equal(guarded.full_temperature, fallback.full_temperature)
    assert np.array_equal(guarded.full_reaction_heat_rate, fallback.full_reaction_heat_rate)
    scale = np.abs(plain.full_temperature).max()
    assert np.abs(guarded.full_temperature - plain.full_temperature).max() <= 1e-9 * scale


def test_it_is_not_asked_where_the_iteration_is_accepted_or_not_asked_for(monkeypatch):
    mesh, _, keywords = harmonic(N_CI)
    asked = []
    out = solve_steady_heat_3d(mesh, element_order=2, before_factorization=asked.append, **keywords)
    plain = solve_steady_heat_3d(mesh, element_order=2, **keywords)
    assert asked == [] and np.array_equal(out.full_temperature, plain.full_temperature)
    small, _, low = harmonic(N_BELOW)                                         # at or below 10,000: direct at once
    out = solve_steady_heat_3d(small, element_order=2, before_factorization=asked.append, **low)
    assert asked == [] and np.array_equal(out.full_temperature,
                                          solve_steady_heat_3d(small, element_order=2, **low).full_temperature)


def test_before_factorization_is_a_callable_for_element_order_2():
    mesh = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    keywords = dict(thermal_conductivity=1.0, prescribed_temperature={0: 300.0})
    with pytest.raises(ValueError, match="element_order=2"):
        solve_steady_heat_3d(mesh, before_factorization=lambda free: None, **keywords)
    with pytest.raises(ValueError, match="callable"):
        solve_steady_heat_3d(mesh, element_order=2, before_factorization=1, **keywords)

