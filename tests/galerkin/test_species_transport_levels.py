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


# ---- independent review, 2026-12-23: tags that share edges --------------------------------------------------------

def with_rim(mesh):
    """The mesh with an extra tag 'rim' on every exterior edge (as a selection on the domain sides gives)."""
    from galerkin.mesh import Mesh
    edges = {k: np.array(v, copy=True) for k, v in mesh.boundary_edges.items()}
    edges["rim"] = np.concatenate([np.asarray(v) for v in mesh.boundary_edges.values()])
    nodes = {k: np.array(v, copy=True) for k, v in mesh.boundary.items()}
    nodes["rim"] = np.unique(edges["rim"])
    return Mesh(mesh.nodes, mesh.triangles, nodes, edges, mesh.regions, mesh.region_names)


def test_two_tags_on_the_same_edges_may_not_both_give_a_species_a_condition():
    mesh = with_rim(strip(0.01, 0.002, 10, 2))
    sink = st.MassActionReaction(stoichiometry={"A": -1}, forward_rate_constant=1e-3)
    with pytest.raises(ValueError, match="share|same mesh edges"):
        st.solve_species_transport(mesh, species=species("A"), reactions=[sink],
                                   inward_species_flux={"left": {"A": 1e-7}, "rim": {"A": 1e-7}})


def test_an_unused_tag_on_the_same_edges_counts_no_edge_twice():
    plain = strip(0.01, 0.002, 10, 2)
    kwargs = dict(species=species("A"), reactions=[st.MassActionReaction(stoichiometry={"A": -1},
                                                                          forward_rate_constant=1e-3)],
                  advection_velocity=(1e-6, 0.0), prescribed_concentration={"left": {"A": 1.0}})
    a = st.solve_species_transport(with_rim(plain), **kwargs).balance["A"]
    b = st.solve_species_transport(plain, **kwargs).balance["A"]
    assert "rim" not in a["advective_inflow"]
    assert sum(a["advective_inflow"].values()) == sum(b["advective_inflow"].values())


# ---- independent review, 2026-12-23, item 3: a NaN on one species is not convergence -----------------------------

@pytest.mark.parametrize("transient", [False, True])
def test_a_nan_source_on_the_second_species_is_refused(transient):
    """Python's max((x, nan)) is x: before the fix, a NaN source on B left the stopping measure at A's value and the
    solve reported convergence with B = NaN."""
    nan_source = {"B": lambda points, time: np.full(points.shape[:-1], np.nan)}
    extra = dict(time=[0.0, 1.0], initial_concentration={"A": 0.0, "B": 0.0}) if transient else {}
    with pytest.raises(st.SpeciesTransportConvergenceError, match="not finite"):
        st.solve_species_transport(strip(0.01, 0.002, 10, 2), species=species("A", "B"),
                                   prescribed_concentration={"left": {"A": 1.0, "B": 0.0}},
                                   species_source_density=nan_source, **extra)


# ---- independent review, 2026-12-23, item 4: default orders follow the order rule ---------------------------------

def test_a_default_non_integer_order_below_one_is_refused_like_a_given_one():
    """H2 + 0.5 O2 -> H2O with default orders ran with order 0.5 in O2, which forward_orders refuses."""
    names = ("H2", "O2", "H2O")
    rx = st.MassActionReaction(stoichiometry={"H2": -1, "O2": -0.5, "H2O": 1}, forward_rate_constant=1.0)
    with pytest.raises(ValueError, match="default order of 'O2' is \\|nu\\| = 0.5"):
        st.solve_species_transport(strip(0.01, 0.002, 4, 1), species=species(*names), reactions=[rx],
                                   prescribed_concentration={"left": {n: 1.0 for n in names}})
    given = st.MassActionReaction(stoichiometry={"H2": -1, "O2": -0.5, "H2O": 1}, forward_rate_constant=1.0,
                                  forward_orders={"H2": 1, "O2": 0.5})
    with pytest.raises(ValueError, match="non-integer order must be at least 1"):
        st.solve_species_transport(strip(0.01, 0.002, 4, 1), species=species(*names), reactions=[given],
                                   prescribed_concentration={"left": {n: 1.0 for n in names}})
