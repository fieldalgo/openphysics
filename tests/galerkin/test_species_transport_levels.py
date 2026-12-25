# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A steady species problem whose level nothing fixes is refused, before and after the solve (independent review,
2026-12-23).

Before the fix, A -> B with only A prescribed returned B of about 1e14 mol/m^3 with a scaled residual of 1e-16:
B has no sink, so no steady state exists. Closed A <=> B with no boundary condition has the same root: A + B is
conserved and nothing sets its level."""
import numpy as np
import pytest

from galerkin import _species_core as core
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


def test_the_closure_check_reads_this_modules_limit(monkeypatch):
    """species_transport.STEADY_CLOSURE_LIMIT (public, in __all__) is the limit the check uses, read when the solve
    is called; after the move of the time loop into the shared core it had no effect (review, 2026-12-23). With the
    level rule off, A -> B is refused at the shipped 1e-2 and returned at a limit of 1e3 (its closure share is about
    1). The same holds for NEWTON_TOLERANCE."""
    monkeypatch.setattr(st, "undetermined_levels", lambda *args: [])
    kwargs = dict(species=species("A", "B"), reactions=[a_to_b()], prescribed_concentration={"left": {"A": 1.0}})
    monkeypatch.setattr(st, "STEADY_CLOSURE_LIMIT", 1e3)
    st.solve_species_transport(strip(0.01, 0.002, 10, 2), **kwargs)
    monkeypatch.setattr(st, "STEADY_CLOSURE_LIMIT", 1e-2)
    monkeypatch.setattr(st, "NEWTON_TOLERANCE", 0.0)                       # no iterate reaches 0: Newton runs out
    with pytest.raises(st.SpeciesTransportConvergenceError, match="did not reach 0 in|line search"):
        st.solve_species_transport(strip(0.01, 0.002, 10, 2), species=species("A"),
                                   reactions=[st.MassActionReaction(stoichiometry={"A": -2}, forward_rate_constant=1e-3)],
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
    solve reported convergence with B = NaN. In a transient run the time-data probe reads the source first and
    refuses it by name and time (ValueError)."""
    nan_source = {"B": lambda points, time: np.full(points.shape[:-1], np.nan)}
    extra = dict(time=[0.0, 1.0], initial_concentration={"A": 0.0, "B": 0.0}) if transient else {}
    refusal = (ValueError, r"species_source_density\['B'\] is not finite at t = ") if transient else \
        (st.SpeciesTransportConvergenceError, "not finite")
    with pytest.raises(refusal[0], match=refusal[1]):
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


# ---- independent review, 2026-12-23, item 5: TR-BDF2 with SUPG and a velocity that varies in time --------------

def test_tr_bdf2_with_supg_and_a_time_varying_velocity_is_second_order_and_closes():
    """The SUPG weight (tau and the weighting velocity) is held for both stages and the mass matrix of a step. Before,
    the mass matrix followed each stage's time: the review measured orders 1.87, 1.49, 0.98, 1.03, and the step
    balance closed only to 7e-4; this case gave 2.18, 1.74, 0.76 and closures 1e-5. With the weight at the step's
    start: 2.03, 1.98; at the middle of the step (the scheme now): 2.06, 2.04; closures about 1e-14. Gates fixed
    after the first of those measurements (post hoc): both orders >= 1.85, closures <= 1e-10."""
    mesh = strip(0.01, 0.002, 40, 8)

    def velocity(x, y, t):
        return np.stack([1e-3 * (1 + 0.5 * np.sin(2 * np.pi * t)) * np.ones_like(x), 0 * x], axis=-1)
    kwargs = dict(species=[st.DilutedSpecies(name="A", diffusion_coefficient=1e-8)],
                  reactions=[st.MassActionReaction(stoichiometry={"A": -1}, forward_rate_constant=0.5)],
                  advection_velocity=velocity, prescribed_concentration={"left": {"A": 1.0}},
                  initial_concentration={"A": lambda p: np.exp(-p[:, 0] / 0.005)}, stabilization="supg",
                  time_stepping="fixed")
    finals = []
    for n in (8, 16, 32, 64):
        result = st.solve_species_transport(mesh, time=np.linspace(0.0, 1.0, n + 1), **kwargs)
        finals.append(result.states[-1].concentration["A"])
        b = result.balance["A"]
        assert abs(b["closure"]) <= 1e-10 * abs(b["production"]), (n, b["closure"])
    d = [np.max(np.abs(finals[i] - finals[i + 1])) for i in range(3)]
    orders = [np.log2(d[0] / d[1]), np.log2(d[1] / d[2])]
    assert min(orders) >= 1.85, orders


# ---- independent review, 2026-12-23, item 6: the documented sign of a diffusive boundary flux ----------------------

def test_an_inward_species_flux_is_n_dot_d_grad_c_with_n_outward():
    """A flux q on the left of a strip held at 0 on the right gives c = q (L - x) / D exactly (P1 holds it), so
    n . D grad c = (-1) D (-q / D) = q > 0 on the left: inward is +n.D grad c with the outward normal (the pages said
    -n.D grad c; the code was right)."""
    L, D, q = 0.01, 1e-9, 2e-7
    mesh = strip(L, 0.002, 10, 2)
    result = st.solve_species_transport(mesh, species=[st.DilutedSpecies(name="A", diffusion_coefficient=D)],
                                        inward_species_flux={"left": {"A": q}},
                                        prescribed_concentration={"right": {"A": 0.0}})
    x = mesh.nodes[:, 0]
    assert np.allclose(result.concentration["A"], q * (L - x) / D, rtol=1e-9, atol=1e-12 * q * L / D)
    gradient = -q / D                                                        # dc/dx
    assert (-1.0) * D * gradient == pytest.approx(q)
    assert result.balance["A"]["diffusive_inflow"]["left"] == pytest.approx(q * 0.002, rel=1e-9)


# ---- independent review, 2026-12-23, item 7: an enthalpy on a surface reaction -------------------------------------

def test_a_surface_reaction_enthalpy_is_refused_not_ignored():
    rx = st.MassActionReaction(stoichiometry={"A": -1}, forward_rate_constant=1e-6, reaction_enthalpy=-5e4)
    with pytest.raises(ValueError, match="reaction_enthalpy is taken on volume reactions only"):
        st.solve_species_transport(strip(0.01, 0.002, 4, 1), species=species("A"), surface_reactions={"top": [rx]},
                                   prescribed_concentration={"left": {"A": 1.0}})


# ---- independent review, 2026-12-23, item 8: surface reactions are element-checked --------------------------------

def test_a_surface_reaction_that_does_not_conserve_elements_is_refused():
    elements = [st.DilutedSpecies(name="A", diffusion_coefficient=1e-9, elements={"X": 1}),
                st.DilutedSpecies(name="B", diffusion_coefficient=1e-9, elements={"X": 2})]
    rx = st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=1e-6)
    with pytest.raises(ValueError, match="surface_reactions\\['top'\\]\\[0\\] does not conserve the elements"):
        st.solve_species_transport(strip(0.01, 0.002, 4, 1), species=elements, surface_reactions={"top": [rx]},
                                   prescribed_concentration={"left": {"A": 1.0, "B": 0.0}})


# ---- independent review, 2026-12-23, item 9: a second-order reactant fed only by a flux ----------------------------

@pytest.mark.parametrize("nx", [40, 80])
def test_a_second_order_reactant_fed_only_by_a_flux_starts_above_zero(nx):
    """2A -> 0 (k 1, D 1, L 1) fed by a unit flux on the left failed from c = 0 (the Jacobian's reaction part
    vanishes there and the operator is pure Neumann). It now starts at q l / D and converges; the result matches
    scipy's solve_bvp of D c'' = 2 k c^2, -D c'(0) = q, c'(L) = 0. At nx = 80 Newton stops at a scaled residual of
    4e-11 whose rows sum to a closure of 1.2e-6 of the production: the steady closure check of 45f089e3b (1e-6) refused
    that converged solve, so its limit is 1e-2."""
    from scipy.integrate import solve_bvp
    mesh = strip(1.0, 0.1, nx, 4)
    result = st.solve_species_transport(mesh, species=[st.DilutedSpecies(name="A", diffusion_coefficient=1.0)],
                                        reactions=[st.MassActionReaction(stoichiometry={"A": -2},
                                                                         forward_rate_constant=1.0)],
                                        inward_species_flux={"left": {"A": 1.0}})
    b = result.balance["A"]
    assert abs(b["production"] + 0.1) <= 1e-6 and abs(b["closure"]) <= 1e-5 * 0.1
    x = np.linspace(0.0, 1.0, 201)
    ref = solve_bvp(lambda x, y: np.vstack([y[1], 2.0 * y[0] ** 2]), lambda a, b: np.array([a[1] + 1.0, b[1]]),
                    x, np.vstack([np.ones_like(x), np.zeros_like(x)]), tol=1e-10, max_nodes=100000)
    assert ref.success
    nodes = mesh.nodes[:, 0]
    error = np.max(np.abs(result.concentration["A"] - ref.sol(nodes)[0]))
    assert error <= 2e-3, error


# ---- independent review, 2026-12-23, item 10: output times below zero ---------------------------------------------

@pytest.mark.parametrize("stepping", ["fixed", "adaptive"])
def test_negative_output_times_end_and_match_the_shifted_run(stepping):
    """time = [-1, -0.5, 0, 0.5] never ended (target * (1 - 1e-14) is above a negative target). The run now ends and
    equals the same run shifted to [0, 0.5, 1, 1.5] (the problem does not depend on time)."""
    kwargs = dict(species=species("A"), reactions=[st.MassActionReaction(stoichiometry={"A": -1},
                                                                         forward_rate_constant=1.0)],
                  prescribed_concentration={"left": {"A": 1.0}}, initial_concentration={"A": 0.0},
                  time_stepping=stepping)
    mesh = strip(0.01, 0.002, 4, 1)
    negative = st.solve_species_transport(mesh, time=[-1.0, -0.5, 0.0, 0.5], **kwargs)
    shifted = st.solve_species_transport(mesh, time=[0.0, 0.5, 1.0, 1.5], **kwargs)
    assert negative.accepted_steps == shifted.accepted_steps
    for a, b in zip(negative.states, shifted.states):
        assert np.allclose(a.concentration["A"], b.concentration["A"], rtol=1e-12, atol=1e-14)


# ---- independent review, 2026-12-23, item 11: warnings that were missing --------------------------------------------

def test_a_cell_peclet_number_above_one_without_supg_warns():
    kwargs = dict(species=[st.DilutedSpecies(name="A", diffusion_coefficient=1e-9)],
                  reactions=[st.MassActionReaction(stoichiometry={"A": -1}, forward_rate_constant=1e-3)],
                  advection_velocity=(1e-3, 0.0), prescribed_concentration={"left": {"A": 1.0}})
    mesh = strip(0.01, 0.002, 10, 2)
    with pytest.warns(st.CellPecletWarning, match="cell Peclet number is .* > 1 without stabilization"):
        st.solve_species_transport(mesh, **kwargs)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("error", st.CellPecletWarning)
        st.solve_species_transport(mesh, stabilization="supg", **kwargs)


def test_a_species_left_out_of_the_initial_state_warns():
    with pytest.warns(st.MissingInitialConcentrationWarning, match="does not give B: it starts at 0"):
        st.solve_species_transport(strip(0.01, 0.002, 4, 1), species=species("A", "B"), time=[0.0, 1.0],
                                   initial_concentration={"A": 1.0}, prescribed_concentration={"left": {"A": 1.0}})


# ---- independent re-check, 2026-12-23: an outflow does not set a level ---------------------------------------------

def _carried(stabilization="supg", **kwargs):
    """The re-check's channel: 10 x 2 m, D 1, k 0.1, u = (1, 0)."""
    from galerkin.mesh import rectangle_mesh
    return st.solve_species_transport(rectangle_mesh(10.0, 2.0, 20, 4), advection_velocity=(1.0, 0.0),
                                      stabilization=stabilization,
                                      species=[st.DilutedSpecies(name=n, diffusion_coefficient=1.0) for n in "AB"],
                                      **kwargs)


A_TO_B = st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=0.1)
A_FROM_B = st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=0.1, reverse_rate_constant=0.2)


@pytest.mark.filterwarnings("ignore::galerkin.species_transport.InflowWithoutInletValueWarning")
@pytest.mark.parametrize("kwargs, text", [
    (dict(reactions=[A_TO_B], prescribed_concentration={"left": {"A": 1.0}}), "species 'B' has no sink"),
    (dict(reactions=[st.MassActionReaction(stoichiometry={"A": -1}, forward_rate_constant=0.1)],
          prescribed_concentration={"left": {"A": 1.0}}, inward_species_flux={"top": {"B": 1.0}}),
     "species 'B' has no sink"),
    (dict(reactions=[A_FROM_B]), "the combination A \\+ B is conserved"),
])
def test_an_advective_outflow_does_not_set_a_level(kwargs, text):
    """With zero diffusive flux on every edge without a condition, a constant solves the homogeneous problem at any
    velocity: the entering fluid brings the unknown level with it. Before the fix these returned B = -9.68e13 and
    -2.37e13 mol/m^3 and, for closed A <=> B, 0 for an arbitrary level, all reported as converged."""
    with pytest.raises(ValueError, match=text):
        _carried(**kwargs)


def test_the_held_cases_with_a_velocity_are_unchanged():
    held = _carried(reactions=[A_TO_B], prescribed_concentration={"left": {"A": 1.0, "B": 0.0}})
    assert held.concentration["B"].min() >= 0.0 and held.concentration["B"].max() < 1.0
    danckwerts = _carried(reactions=[A_TO_B], mass_transfer={"left": {
        "A": st.MassTransfer(mass_transfer_coefficient=1.0, bulk_concentration=1.0),
        "B": st.MassTransfer(mass_transfer_coefficient=1.0, bulk_concentration=0.0)}})
    assert np.all(danckwerts.concentration["A"] + danckwerts.concentration["B"] <= 1.0 + 1e-9)
    equilibrium = _carried(reactions=[A_FROM_B], prescribed_concentration={"left": {"A": 1.0}})
    assert np.allclose(equilibrium.concentration["B"], 0.5, rtol=1e-8)


@pytest.mark.filterwarnings("ignore::galerkin.species_transport.InflowWithoutInletValueWarning")
def test_the_closure_check_guards_the_velocity_case_too(monkeypatch):
    """With the rule switched off, the closure check refuses A -> B with a velocity (Galerkin; with SUPG on this mesh
    Newton stops in its line search instead): its scale is production, sources and diffusive inflows, not the
    advective terms, which grow with the drifted level."""
    monkeypatch.setattr(st, "undetermined_levels", lambda *args: [])
    with pytest.raises(st.SpeciesTransportConvergenceError, match="the balance of 'B' does not close"):
        _carried(stabilization="none", reactions=[A_TO_B], prescribed_concentration={"left": {"A": 1.0}})


# ---- second review, 2026-12-23: the SUPG weight at the middle of the step ------------------------------------------

def test_tr_bdf2_with_supg_keeps_order_two_for_a_strongly_varying_velocity():
    """u = (0.6 + 0.5 sin 6t, 0.2 cos 5t), SUPG, fixed steps on a 12 x 12 unit square. With the SUPG weight at the
    step's start the orders were about 1 (the second review: 1.33 to 1.48); with the weight at the middle of the step
    they are 1.90 and 2.06 here, and the step balance still closes to round-off. Gates fixed after that measurement
    (post hoc): both orders >= 1.8, closures <= 1e-10."""
    from galerkin.mesh import rectangle_mesh
    mesh = rectangle_mesh(1.0, 1.0, 12, 12)

    def velocity(x, y, t):
        return np.stack([(0.6 + 0.5 * np.sin(6 * t)) * np.ones_like(x), 0.2 * np.cos(5 * t) * np.ones_like(x)],
                        axis=-1)
    kwargs = dict(species=[st.DilutedSpecies(name="A", diffusion_coefficient=1e-3)],
                  reactions=[st.MassActionReaction(stoichiometry={"A": -1}, forward_rate_constant=1.0)],
                  advection_velocity=velocity, prescribed_concentration={"left": {"A": 1.0}, "bottom": {"A": 1.0}},
                  initial_concentration={"A": lambda p: np.exp(-3 * p[:, 0])}, stabilization="supg",
                  time_stepping="fixed")
    finals = []
    for n in (10, 20, 40, 80):
        result = st.solve_species_transport(mesh, time=np.linspace(0.0, 1.0, n + 1), **kwargs)
        finals.append(result.states[-1].concentration["A"])
        b = result.balance["A"]
        assert abs(b["closure"]) <= 1e-10 * abs(b["production"]), (n, b["closure"])
    d = [np.max(np.abs(finals[i] - finals[i + 1])) for i in range(3)]
    orders = [np.log2(d[0] / d[1]), np.log2(d[1] / d[2])]
    assert min(orders) >= 1.8, orders


# ---- review, 2026-12-23: a short first interval in a long run -------------------------------------------------------

@pytest.mark.parametrize("stepping", ["fixed", "adaptive"])
def test_a_short_first_output_interval_is_not_skipped(stepping):
    """time = [0, 1e-3, 1, 1e12]: the loop ended an interval when what was left fell below 1e-14 of the run's span
    (1e-2 s here), so the first interval was never stepped. Now the end test is 4 ulp of the times, and a step that
    reaches its output time lands on it exactly."""
    result = st.solve_species_transport(strip(0.01, 0.002, 4, 1), species=species("A"),
                                        reactions=[st.MassActionReaction(stoichiometry={"A": -1},
                                                                         forward_rate_constant=1.0)],
                                        initial_concentration={"A": 1.0}, time=[0.0, 1e-3, 1.0, 1e12],
                                        time_stepping=stepping)
    c = [s.concentration["A"].mean() for s in result.states]
    assert c[1] == pytest.approx(np.exp(-1e-3), rel=1e-6) and c[1] != c[0]
    assert c[2] == pytest.approx(np.exp(-1.0), rel=0.1 if stepping == "fixed" else 1e-4)    # one step, or adaptive


# ---- review, 2026-12-23: a singular step-estimate factorization is the engine's error ----------------------------

def _failing_estimate(monkeypatch, times):
    """SuperLU raises in the step estimate's factorization (after the BDF2 stage's Newton) the first ``times`` times."""
    state = {"armed": False, "left": times}
    newton = core.newton

    def armed_newton(problem, stage, c0, what, **more):
        out = newton(problem, stage, c0, what, **more)
        state["armed"] = what.startswith("BDF2")
        return out
    factor = st._Problem.factor

    def failing(self, matrix):
        if state["armed"]:
            state["armed"] = False
            if state["left"] > 0:
                state["left"] -= 1
                raise RuntimeError("Factor is exactly singular")
        return factor(self, matrix)
    monkeypatch.setattr(core, "newton", armed_newton)
    monkeypatch.setattr(st._Problem, "factor", failing)


def _decay(stepping):
    return st.solve_species_transport(strip(0.01, 0.002, 4, 1), species=species("A"),
                                      reactions=[st.MassActionReaction(stoichiometry={"A": -1},
                                                                       forward_rate_constant=1.0)],
                                      initial_concentration={"A": 1.0}, time=[0.0, 1.0], time_stepping=stepping)


def test_a_singular_estimate_under_fixed_steps_raises_the_named_error(monkeypatch):
    """Before, SuperLU's RuntimeError escaped the step unconverted."""
    _failing_estimate(monkeypatch, times=10 ** 9)
    with pytest.raises(st.SpeciesTransportConvergenceError, match="the error estimate of the step from t = 0 s"):
        _decay("fixed")


def test_a_singular_estimate_under_adaptive_steps_is_rejected_and_halved(monkeypatch):
    _failing_estimate(monkeypatch, times=3)
    result = _decay("adaptive")
    assert result.rejected_steps >= 3
    assert result.states[-1].concentration["A"].mean() == pytest.approx(np.exp(-1.0), rel=1e-4)


def test_a_singular_estimate_that_persists_halves_to_the_floor_then_raises(monkeypatch):
    _failing_estimate(monkeypatch, times=10 ** 9)
    with pytest.raises(st.SpeciesTransportConvergenceError, match="the error estimate of the step from t = 0 s"):
        _decay("adaptive")


# ---- a mesh with very flat elements: the scaled residual is met by a state far from the solution -------------------

def flat_strip(cells, width, smallest):
    """Unit length, columns that grow geometrically from ``smallest`` at the left, one cell across."""
    return columns(np.concatenate([[0.0], np.geomspace(smallest, 1.0, cells)]), width)


def columns(x, width):
    from galerkin.mesh import Mesh
    n = len(x)
    nodes = np.concatenate([np.stack([x, np.zeros(n)], axis=1), np.stack([x, np.full(n, width)], axis=1)])
    i = np.arange(n - 1)
    triangles = np.concatenate([np.stack([i, i + 1, n + i + 1], axis=1), np.stack([i, n + i + 1, n + i], axis=1)])
    edges = {"left": np.array([[0, n]]), "right": np.array([[n - 1, 2*n - 1]]), "bottom": np.stack([i, i + 1], axis=1),
             "top": np.stack([n + i, n + i + 1], axis=1)}
    return Mesh(nodes, triangles, {k: np.unique(v) for k, v in edges.items()}, edges, np.zeros(len(triangles), int), ["a"])


def consumed(phi=1.5, width=2e-4, smallest=5e-10, order=2):
    return st.solve_species_transport(
        flat_strip(39, width, smallest), species=[st.DilutedSpecies(name="A", diffusion_coefficient=1.0)],
        reactions=[st.MassActionReaction(stoichiometry={"A": -order}, forward_rate_constant=phi**2/order)],
        prescribed_concentration={"left": {"A": 1.0}}).balance["A"]


def test_a_steady_run_balances_before_it_is_returned(monkeypatch):
    """The first cell is 5e-10 long, and its rows set the scale: the start met the residual's 1e-10 after no step, with an
    inflow of 1e-13 where the reaction consumed 4.5e-4, and the check after the solve allowed for a hundredth of D c."""
    b = consumed()
    inflow = b["diffusive_inflow"]["left"]
    assert abs(b["closure"]) <= 1e-5*inflow and abs(inflow/-b["production"] - 1) <= 1e-5
    even = st.solve_species_transport(
        strip(1.0, 2e-4, 400, 1), species=[st.DilutedSpecies(name="A", diffusion_coefficient=1.0)],
        reactions=[st.MassActionReaction(stoichiometry={"A": -2}, forward_rate_constant=1.125)],
        prescribed_concentration={"left": {"A": 1.0}}).balance["A"]["diffusive_inflow"]["left"]
    assert abs(inflow/even - 1) <= 0.03                                      # the columns near 1 are coarse
    judge = core._Unbalanced.__call__
    monkeypatch.setattr(core._Unbalanced, "__call__", lambda self, c, G, J: judge(self, c, G, J) or True)
    with pytest.raises(st.SpeciesTransportConvergenceError, match="does not close"):
        consumed()


def test_the_step_for_an_open_balance_follows_the_balance_test(monkeypatch):
    """The balance test accepts a strip whose first cell is 1e-6 long at 1e-5, and the step for an open balance then closes
    it to rounding, which is where the solve taken on ends."""
    def share(b):
        return abs(b["closure"]) / b["diffusive_inflow"]["left"]
    after = consumed(smallest=1e-6)
    monkeypatch.setattr(st, "BALANCE", np.inf)
    before = consumed(smallest=1e-6)
    monkeypatch.setattr(core, "STEADY_UNBALANCED", 1e-14)
    end = consumed(smallest=1e-6)["diffusive_inflow"]["left"]                              # taken on to its rounding
    assert 1e-10 < share(before) <= 1e-5 and share(after) <= 1e-2 * share(before)
    assert abs(after["diffusive_inflow"]["left"] - end) <= 1e-2 * abs(before["diffusive_inflow"]["left"] - end)


def test_a_balance_that_gains_slowly_at_first_is_not_refused(monkeypatch):
    """3A -> 0 (k = 100, D = 1) on ten even cells with a column of 1e-11 before them: the first steps gain less than a half
    each. Ended at the first of them, the solve was refused. The even cells alone give the same inflow."""
    x = np.linspace(0.0, 1.0, 11)

    def inflow(x):
        b = st.solve_species_transport(
            columns(x, 0.02), species=[st.DilutedSpecies(name="A", diffusion_coefficient=1.0)],
            reactions=[st.MassActionReaction(stoichiometry={"A": -3}, forward_rate_constant=100.0)],
            prescribed_concentration={"left": {"A": 1.0}}).balance["A"]
        assert abs(b["closure"]) <= 1e-5 * -b["production"]
        return b["diffusive_inflow"]["left"]
    thin = np.insert(x, 1, 1e-11)
    assert abs(inflow(thin) / inflow(x) - 1) <= 1e-4
    monkeypatch.setattr(core, "BALANCE_PATIENCE", 1)
    with pytest.raises(st.SpeciesTransportConvergenceError, match="very flat elements"):
        inflow(thin)


def test_an_equilibrium_whose_terms_are_all_near_zero_is_not_refused():
    """A <=> B held at its equilibrium at one end of the same strip: nothing flows, and what is left is rounding."""
    result = st.solve_species_transport(
        flat_strip(39, 2e-4, 5e-10), species=[st.DilutedSpecies(name=n, diffusion_coefficient=1.0) for n in "AB"],
        reactions=[st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=4.0, reverse_rate_constant=2.0)],
        prescribed_concentration={"left": {"A": 1.0, "B": 2.0}})
    assert np.abs(result.concentration["A"] - 1.0).max() < 1e-6 and np.abs(result.concentration["B"] - 2.0).max() < 1e-6
