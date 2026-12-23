# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A steady species problem whose level nothing fixes is refused, before and after the solve (independent review,
2026-12-23).

Before the fix, A -> B with only A prescribed returned B of about 1e14 mol/m^3 with a scaled residual of 1e-16:
B has no sink, so no steady state exists. Closed A <=> B with no boundary condition has the same root: A + B is
conserved and nothing sets its level."""
import numpy as np
import pytest

from galerkin import species_transport as st
from species_transport_cases import strip


def species(*names):
    return [st.DilutedSpecies(name=n, diffusion_coefficient=1e-9) for n in names]


def a_to_b(reverse=None):
    return st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=1e-4,
                                 reverse_rate_constant=reverse)


def test_a_species_without_a_sink_is_refused_before_the_solve():
    with pytest.raises(ValueError, match="species 'B' has no sink"):
        st.solve_species_transport(strip(0.01, 0.002, 10, 2), species=species("A", "B"), reactions=[a_to_b()],
                                   prescribed_concentration={"left": {"A": 1.0}})


def test_a_closed_reversible_pair_is_refused_by_its_conserved_combination():
    with pytest.raises(ValueError, match="the combination A \\+ B is conserved"):
        st.solve_species_transport(strip(0.01, 0.002, 10, 2), species=species("A", "B"), reactions=[a_to_b(2e-4)])


def test_the_same_problems_are_solved_once_a_boundary_holds_the_species():
    mesh = strip(0.01, 0.002, 10, 2)
    held = st.solve_species_transport(mesh, species=species("A", "B"), reactions=[a_to_b()],
                                      prescribed_concentration={"left": {"A": 1.0}, "right": {"B": 0.0}})
    b = held.balance["B"]
    assert abs(b["closure"]) <= 1e-8 * b["production"] and np.max(held.concentration["B"]) < 10.0
    closed = st.solve_species_transport(mesh, species=species("A", "B"), reactions=[a_to_b(2e-4)],
                                        prescribed_concentration={"left": {"A": 1.0}})
    assert np.allclose(closed.concentration["B"], 0.5, rtol=1e-8)       # equilibrium B/A = kf/kr everywhere


def test_the_rule_lists_each_undetermined_level():
    rule = st.undetermined_levels
    assert rule(["A", "B"], [({"A": -1, "B": 1}, False)], {"A"}) == [("no sink", {"B": 1.0})]
    assert rule(["A", "B"], [({"A": -1, "B": 1}, True)], set()) == [("conserved", {"A": 1.0, "B": 1.0})]
    assert rule(["B", "C"], [({"B": -1, "C": -1}, False)], set()) == [("conserved", {"B": 1.0, "C": -1.0})]
    assert rule(["A"], [], set()) == [("no sink", {"A": 1.0})]
    assert rule(["A", "B", "C"], [({"A": -1, "B": -1, "C": 1}, False)], {"A", "B", "C"}) == []


def test_the_closure_is_checked_after_the_solve(monkeypatch):
    """With the rule switched off, the solve of A -> B reports convergence; the closure check refuses it."""
    monkeypatch.setattr(st, "undetermined_levels", lambda *args: [])
    with pytest.raises(st.SpeciesTransportConvergenceError, match="the balance of 'B' does not close"):
        st.solve_species_transport(strip(0.01, 0.002, 10, 2), species=species("A", "B"), reactions=[a_to_b()],
                                   prescribed_concentration={"left": {"A": 1.0}})
