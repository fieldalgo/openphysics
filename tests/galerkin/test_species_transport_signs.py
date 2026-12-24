# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Signs, roots and starts of the 2D species solve (independent review, 2026-12-23).

An even-order rate ``c^2`` consumed a negative concentration further: a closed box at c = -0.1 with 2A -> 0 (k = 1)
fell to -0.125 at t = 1 (blow-up at t = 5) instead of decaying to -0.0833. The rate is now continued oddly,
``c |c|^(a-1)``, and a result with concentrations clearly below zero warns."""
import numpy as np
import pytest

from galerkin import _species_core as core
from galerkin import species_transport as st
from galerkin.mesh import rectangle_mesh


def one(name="A", d=1.0):
    return st.DilutedSpecies(name=name, diffusion_coefficient=d)


def second_order(name="A"):
    return st.MassActionReaction(stoichiometry={name: -2}, forward_rate_constant=1.0)


def test_an_even_order_does_not_consume_a_negative_concentration():
    """dc/dt = -2 c |c| from c = -0.1: c(t) = -0.1 / (1 + 0.2 t); c^2 gave -0.1 / (1 - 0.2 t)."""
    with pytest.warns(st.NegativeConcentrationWarning, match="'A' to -0.1 mol/m"):
        result = st.solve_species_transport(rectangle_mesh(1.0, 1.0, 2, 2), species=[one()],
                                            reactions=[second_order()], initial_concentration={"A": -0.1},
                                            time=[0.0, 1.0, 2.0])
    for t, state in zip(result.time[1:], result.states[1:]):
        assert np.allclose(state.concentration["A"], -0.1 / (1 + 0.2 * t), rtol=1e-4)


def test_the_odd_continuation_keeps_the_jacobian_exact_across_zero():
    """Orders 2 and 1.5 at states of both signs: the analytic Jacobian matches central differences."""
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    N = mesh.nodes.shape[0]
    rx = st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=2.0,
                               forward_orders={"A": 2, "B": 1.5})
    kwargs = dict(species=[one("A"), one("B")], reactions=[rx, second_order("B")])
    rng = np.random.default_rng(3)
    c = rng.uniform(-1.0, 1.0, 2 * N)
    split = lambda v: {"A": v[:N], "B": v[N:]}  # noqa: E731
    F, J, _ = st.species_transport_residual(mesh, concentration=split(c), **kwargs)
    fd = np.zeros(J.shape)
    for j in range(c.size):
        e = np.zeros_like(c)
        e[j] = 1e-6
        fd[:, j] = (st.species_transport_residual(mesh, concentration=split(c + e), **kwargs)[0]
                    - st.species_transport_residual(mesh, concentration=split(c - e), **kwargs)[0]) / 2e-6
    assert np.linalg.norm(J.toarray() - fd) <= 1e-7 * np.linalg.norm(fd)
    # at a uniform negative state, 2B -> 0 produces B (towards zero): the residual's reaction part is negative
    F, _, _ = st.species_transport_residual(mesh, concentration={"A": np.zeros(N), "B": np.full(N, -0.5)},
                                            reactions=[second_order("B")], species=kwargs["species"])
    assert np.all(F[N:] < 0)


def test_an_unresolved_bar_warns_of_its_undershoot():
    """2A -> 0 (D = 1e-3) entering an 8-cell bar from c = 1: the minimum is -0.18 at t = 1 (-0.19 with c^2)."""
    with pytest.warns(st.NegativeConcentrationWarning, match="'A' to -0.17"):
        st.solve_species_transport(rectangle_mesh(1.0, 0.1, 8, 1), species=[one(d=1e-3)], reactions=[second_order()],
                                   prescribed_concentration={"left": {"A": 1.0}}, initial_concentration={"A": 0.0},
                                   time=[0.0, 1.0])


# ---- a steady root with negative concentrations -------------------------------------------------------------------

@pytest.mark.parametrize("nx, bound", [(16, 3e-3), (32, 1e-3)])
def test_an_autocatalytic_steady_solve_returns_the_physical_root(nx, bound):
    """A + B -> 2B (k = 50, D = 1) from an inlet A = 1, B = 0.01 on a 1 m bar: Newton from the inlet values found a
    root with B between -0.014 and 0.014. The restart from the batch composition (A 0, B 1.01) finds the physical
    one, which matches SciPy's solve_bvp of B'' = -50 B (1.01 - B), B(0) = 0.01, B'(1) = 0 (A + B = 1.01)."""
    import warnings
    from scipy.integrate import solve_bvp
    x = np.linspace(0.0, 1.0, 401)
    ref = solve_bvp(lambda x, y: np.vstack([y[1], -50.0 * y[0] * (1.01 - y[0])]),
                    lambda a, b: np.array([a[0] - 0.01, b[1]]),
                    x, np.vstack([np.minimum(1.0, 0.01 + 5 * x), np.zeros_like(x)]), tol=1e-10, max_nodes=100000)
    assert ref.success and abs(ref.sol(1.0)[0] - 1.00738) < 1e-5
    mesh = rectangle_mesh(1.0, 0.1, nx, 1)
    rx = st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=50.0,
                               forward_orders={"A": 1, "B": 1})
    with warnings.catch_warnings():
        warnings.simplefilter("error", st.NegativeConcentrationWarning)
        result = st.solve_species_transport(mesh, species=[one("A"), one("B")], reactions=[rx],
                                            prescribed_concentration={"left": {"A": 1.0, "B": 0.01}})
    assert result.minimum_concentration["B"] >= 0.01 - 1e-12 and result.minimum_concentration["A"] > 0
    error = np.max(np.abs(result.concentration["B"] - ref.sol(mesh.nodes[:, 0])[0]))
    assert error <= bound, error


@pytest.mark.parametrize("scale", [1e-15, 1e-12, 1e-6, 1e6])
def test_the_physical_root_is_found_at_every_concentration(scale):
    """The flow above with concentrations ``scale`` times as large and the rate constant as much smaller."""
    def root(scale):
        rx = st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=50.0 / scale,
                                   forward_orders={"A": 1, "B": 1})
        return st.solve_species_transport(rectangle_mesh(1.0, 0.1, 16, 1), species=[one("A"), one("B")], reactions=[rx],
                                          prescribed_concentration={"left": {"A": scale, "B": 0.01 * scale}})
    assert np.max(np.abs(root(scale).concentration["B"] / scale - root(1.0).concentration["B"])) <= 1e-9


@pytest.mark.parametrize("duration", [1e-12, 1e-10, 1e-6])
def test_a_short_run_is_not_refused_for_its_steps(duration):
    """Diffusion into a strip of 1 um: the smallest step was measured by 1 s, and runs of 0.1 ns were refused."""
    def run(length, duration):
        result = st.solve_species_transport(
            rectangle_mesh(length, 0.5 * length, 16, 8), species=[one(d=1e-2 * length**2 / duration)],
            prescribed_concentration={"left": {"A": 1.0}, "right": {"A": 0.0}}, initial_concentration={"A": 0.0},
            time=[0.0, duration])
        return result.states[-1].concentration["A"]
    assert np.max(np.abs(run(1e-6, duration) - run(1.0, 1.0))) <= 1e-9


@pytest.mark.parametrize("start, duration, bound, mode", [
    (1.0, 1e-10, 1e-5, "adaptive"), (-1.0, 1e-10, 1e-5, "adaptive"), (1e6, 1.0, 1e-9, "adaptive"), (1e8, 1.0, 1e-7, "fixed")])
def test_a_run_that_starts_late_is_the_run_that_starts_at_zero(start, duration, bound, mode):
    """Its steps are far below the rounding of the time itself; the bound is that of its duration, end minus start. A source
    that is switched on halfway needs the times of the data too: with fixed steps it was read on the wrong side, 4.7e-2 off."""
    def run(start):
        half = start + 0.5 * duration
        result = st.solve_species_transport(
            rectangle_mesh(1e-6, 0.5e-6, 8, 4), species=[one(d=1e-14 / duration)], time=start + duration*np.linspace(0, 1, 9 if mode == "fixed" else 2),
            time_stepping=mode, prescribed_concentration={"left": {"A": 1.0}}, initial_concentration={"A": 0.0}, breakpoint_times=[half],
            species_source_density={"A": lambda points, t: np.full(points.shape[:-1], (t > half) / duration)})
        assert result.states[-1] is not None and result.time[-1] == start + duration
        return result.states[-1].concentration["A"]
    assert np.max(np.abs(run(start) - run(0.0))) <= bound


def test_slow_chemistry_and_a_large_inert_species_still_find_the_physical_root():
    """A + B -> 2B with k = 5e-7 m^3/(mol s), D = 1e-12 m^2/s on a 10 mm x 2 mm strip (0.5 mm cells; the same
    Damkoehler number k L^2 / D = 50 as above), inlet A 1, B 0.01, beside an inert N held at 1000 mol/m^3. The restart
    integrated its batch to a fixed 1e6 s, before slow chemistry converts (about 1e7 s here), and returned B between
    -0.014 and 0.014; the warning scaled every species by the largest |c| of any (1000), so it stayed silent. The batch
    now runs to its steady state and each species is judged on its own scale."""
    import warnings
    mesh = rectangle_mesh(0.01, 0.002, 20, 4)
    rx = st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=5e-7,
                               forward_orders={"A": 1, "B": 1})
    with warnings.catch_warnings():
        warnings.simplefilter("error", st.NegativeConcentrationWarning)
        result = st.solve_species_transport(mesh, species=[one("A", 1e-12), one("B", 1e-12), one("N", 1e-12)],
                                            reactions=[rx], prescribed_concentration={
                                                "left": {"A": 1.0, "B": 0.01, "N": 1000.0}})
    assert result.minimum_concentration["B"] >= 0.01 - 1e-12
    assert abs(float(result.concentration["B"].max()) - 1.00738) <= 3e-3


def test_a_fast_reversible_batch_ends_with_its_solve(monkeypatch):
    """A <-> B at 1.2e5 and 3.3e5 1/s in a flow (cells too coarse for its layer): the steady root undershoots and the solve
    restarts. With exactly these constants round-off at the equilibrium held the batch's steps near 2e-5 s, on the way to
    1e6 s. It now ends at BATCH_EVALUATIONS (few here, so that every machine stops there), at the equilibrium
    B / A = 0.383, and the root is judged as before."""
    kept, start = [], core._batch_start
    monkeypatch.setattr(core, "_batch_start", lambda *a: kept.append(start(*a)) or kept[-1])
    monkeypatch.setattr(core, "BATCH_EVALUATIONS", 200)
    rx = st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=124611.8247405197,
                               reverse_rate_constant=325409.34473010065)
    with pytest.warns(st.NegativeConcentrationWarning):
        result = st.solve_species_transport(rectangle_mesh(1.0, 0.2858, 14, 1), species=[one("A"), one("B", 13.84)], reactions=[rx],
                                            prescribed_concentration={"left": {"A": 1.0, "B": 0.0}},
                                            advection_velocity=(21.27, 0.0))
    (batch,) = kept
    assert batch is not None and np.allclose(batch.reshape(2, -1)[1] / batch.reshape(2, -1)[0], 1.2461 / 3.2541, rtol=1e-4)
    assert result.relative_residual <= st.NEWTON_TOLERANCE


def test_a_source_that_switches_on_does_not_hold_the_steps(monkeypatch):
    """A held at 1 mol/m^3 diffuses into an empty 1 mm strip (D = 1e-7 m^2/s) and a source of 1 mol/(m^3 s) switches on at
    0.3137 s, without breakpoint_times. A step of 6e-12 s changes A by less than Newton's 1e-10 of the largest value, so it was
    returned unsolved, while its estimate, judged where A is nearly 0, held the next step at the same 6e-12 s for good. The run
    now ends, at the answer of the run whose breakpoint is given."""
    on = 0.3137

    def solved(**given):
        return st.solve_species_transport(
            rectangle_mesh(1e-3, 0.5e-3, 8, 4), species=[one("A", 1e-9)], prescribed_concentration={"left": {"A": 1.0}},
            species_source_density={"A": lambda p, t: np.full(p.shape[:-1], 1.0 if t >= on else 0.0)},
            initial_concentration={"A": 0.0}, time=[0.0, 1.0], **given)
    result, exact = solved(), solved(breakpoint_times=[on])
    assert np.abs(result.states[-1].concentration["A"] - exact.states[-1].concentration["A"]).max() <= 1e-6
    assert abs(result.balance["A"]["source"] / (0.5e-6 * (1 - on)) - 1) <= 1e-6 and result.accepted_steps < 300
    monkeypatch.setattr(core, "HELD_STEPS", 10**9)                 # as before: the steps stay where they are
    sizes, step = [], st._tr_bdf2

    class Held(Exception):
        pass

    def counted(problem, c, t, h, *args, **kwargs):
        sizes.append(float(h))
        if len(sizes) == 400:
            raise Held
        return step(problem, c, t, h, *args, **kwargs)
    monkeypatch.setattr(st, "_tr_bdf2", counted)
    with pytest.raises(Held):
        solved()
    assert max(sizes[-50:]) < 1e-11


def test_a_large_inert_species_does_not_hide_an_undershoot():
    """2A -> 0 entering an 8-cell bar from c = 1 (min -0.18 at t = 1) beside an inert N at 1000 mol/m^3: the warning
    scaled A by N's size and stayed silent."""
    with pytest.warns(st.NegativeConcentrationWarning, match="'A' to -0.1"):
        st.solve_species_transport(rectangle_mesh(1.0, 0.1, 8, 1), species=[one(d=1e-3), one("N", 1e-3)],
                                   reactions=[second_order()], initial_concentration={"A": 0.0, "N": 1000.0},
                                   prescribed_concentration={"left": {"A": 1.0, "N": 1000.0}}, time=[0.0, 1.0])


# ---- a consumption of order 0 holds no level ----------------------------------------------------------------------

ZERO_ORDER_SINK = st.MassActionReaction(stoichiometry={"A": -1}, forward_rate_constant=1.0, forward_orders={})


@pytest.mark.parametrize("kwargs", [dict(species_source_density={"A": 1.0}),
                                    dict(inward_species_flux={"left": {"A": 1.0}})])
def test_a_balanced_zero_order_sink_is_refused_by_name(kwargs):
    """A -> 0 of order 0 (k = 1) on the unit square against a source 1 or an inward flux 1 on the left: every level
    is a root, and the solve returned its start (the flux case's minimum 0.876, 0.844 and 0.870 on 4, 8 and 16
    cells a side)."""
    with pytest.raises(ValueError, match="species 'A' has no sink: .*a consumption of order 0 does not hold a level"):
        st.solve_species_transport(rectangle_mesh(1.0, 1.0, 4, 4), species=[one()], reactions=[ZERO_ORDER_SINK],
                                   **kwargs)
    rule = st.undetermined_levels
    assert rule(["A"], [({"A": -1}, False, {}, None)], set()) == [("no sink", {"A": 1.0})]
    assert rule(["A"], [({"A": -1}, False, None, None)], set()) == []          # the default order |nu| = 1
    assert rule(["A"], [({"A": -1}, False)], set()) == []
    assert rule(["A", "B"], [({"A": 1, "B": -1}, True, {"B": 1}, {})], {"B"}) == [("no sink", {"A": 1.0})]


# ---- a condition on a held boundary -------------------------------------------------------------------------------

SURFACE_A_TO_B = st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=2.0)


@pytest.mark.parametrize("extra, text", [
    (dict(inward_species_flux={"left": {"A": 5.0}}),
     r"prescribed_concentration\['left'\] and inward_species_flux\['left'\] give species 'A' .* would be ignored"),
    (dict(mass_transfer={"left": {"A": st.MassTransfer(mass_transfer_coefficient=3.0, bulk_concentration=7.0)}}),
     r"prescribed_concentration\['left'\] and mass_transfer\['left'\] give species 'A' .* would be ignored"),
    (dict(surface_reactions={"left": [SURFACE_A_TO_B]}),
     r"prescribed_concentration\['left'\] and surface_reactions\['left'\] act on species 'A' .* would be ignored"),
])
def test_a_condition_on_a_held_boundary_of_the_same_tag_is_refused(extra, text):
    """With A prescribed on 'left', a flux 5 or a mass transfer there left the field unchanged to the bit, and a
    surface reaction's consumption of A there was absorbed by the prescribed nodes."""
    with pytest.raises(ValueError, match=text):
        st.solve_species_transport(rectangle_mesh(1.0, 0.1, 10, 1), species=[one("A"), one("B")],
                                   prescribed_concentration={"left": {"A": 1.0}, "right": {"A": 0.0, "B": 0.0}},
                                   **extra)


def test_a_surface_reaction_is_refused_only_on_a_species_held_where_it_acts():
    """B held on 'left' with A -> C there is taken; holding A there too is refused."""
    rx = st.MassActionReaction(stoichiometry={"A": -1, "C": 1}, forward_rate_constant=2.0)
    kwargs = dict(species=[one("A"), one("B"), one("C")], surface_reactions={"left": [rx]},
                  reactions=[st.MassActionReaction(stoichiometry={"B": -1}, forward_rate_constant=1.0)])
    mesh = rectangle_mesh(1.0, 0.1, 10, 1)
    result = st.solve_species_transport(mesh, prescribed_concentration={"left": {"B": 1.0},
                                                                        "right": {"A": 1.0, "C": 0.0}}, **kwargs)
    assert result.balance["C"]["closure"] == pytest.approx(0.0, abs=1e-9)
    with pytest.raises(ValueError, match=r"surface_reactions\['left'\] act on species 'A'"):
        st.solve_species_transport(mesh, prescribed_concentration={"left": {"A": 1.0, "B": 1.0},
                                                                   "right": {"C": 0.0}}, **kwargs)


def test_the_refusal_of_a_consuming_surface_reaction_names_the_way_out():
    """A -> C on 'left' where A is held: the refusal says to write only the product with A's order, and that form is
    taken: C enters at k A_held times the edge length (0.2), booked as the inflow of the reaction's boundary."""
    rx = st.MassActionReaction(stoichiometry={"A": -1, "C": 1}, forward_rate_constant=2.0)
    mesh = rectangle_mesh(1.0, 0.1, 10, 1)
    common = dict(species=[one("A"), one("C")], prescribed_concentration={"left": {"A": 1.0}, "right": {"C": 0.0}})
    with pytest.raises(ValueError, match=r"stoichiometry \{'C': 1\} with forward_orders \{'A': 1\}"):
        st.solve_species_transport(mesh, surface_reactions={"left": [rx]}, **common)
    product = st.MassActionReaction(stoichiometry={"C": 1}, forward_rate_constant=2.0, forward_orders={"A": 1})
    result = st.solve_species_transport(mesh, surface_reactions={"left": [product]}, **common)
    assert result.balance["C"]["diffusive_inflow"]["left"] == pytest.approx(2.0 * 1.0 * 0.1, rel=1e-12)


# ---- a steady start above zero for species fed by sources and reactions ------------------------------------------

def test_a_uniform_source_against_second_order_consumption_gives_the_closed_form():
    """2A -> 0 (k = 1) with a uniform source s and no-flux walls: c = sqrt(s / 2) everywhere; from c = 0 the line
    search found no decrease (the Jacobian is the pure Neumann diffusion operator there)."""
    for s in (1e-4, 2.0):
        result = st.solve_species_transport(rectangle_mesh(1.0, 0.1, 8, 1), species=[one()],
                                            reactions=[second_order()], species_source_density={"A": s})
        assert np.allclose(result.concentration["A"], np.sqrt(s / 2), rtol=1e-10)


@pytest.mark.parametrize("nx, bound", [(16, 5e-4), (32, 2e-4)])
def test_steady_kinetics_fed_by_a_source_or_a_reaction_converge_to_the_reference(nx, bound):
    """2A -> 0 with the source 1 + x, and A -> B, 2B -> 0 with A = 1 on the left (k = 1, D = 1, 1 m bar, no-flux
    elsewhere), against SciPy's solve_bvp. Both were refused with "the line search found no decrease"."""
    from scipy.integrate import solve_bvp
    x = np.linspace(0.0, 1.0, 201)
    fed = solve_bvp(lambda x, y: np.vstack([y[1], 2 * y[0] ** 2 - (1 + x)]), lambda a, b: np.array([a[1], b[1]]),
                    x, np.vstack([np.ones_like(x), np.zeros_like(x)]), tol=1e-10, max_nodes=100000)
    chain = solve_bvp(lambda x, y: np.vstack([y[1], y[0], y[3], -y[0] + 2 * y[2] ** 2]),
                      lambda a, b: np.array([a[0] - 1, b[1], a[3], b[3]]),
                      x, np.vstack([np.ones_like(x), 0 * x, 0.5 + 0 * x, 0 * x]), tol=1e-10, max_nodes=100000)
    assert fed.success and chain.success
    mesh = rectangle_mesh(1.0, 0.1, nx, 1)
    nodes = mesh.nodes[:, 0]
    result = st.solve_species_transport(mesh, species=[one()], reactions=[second_order()],
                                        species_source_density={"A": lambda p, t: 1 + p[..., 0]})
    assert np.max(np.abs(result.concentration["A"] - fed.sol(nodes)[0])) <= bound
    result = st.solve_species_transport(mesh, species=[one("A"), one("B")], reactions=[
        st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=1.0), second_order("B")],
        prescribed_concentration={"left": {"A": 1.0}})
    assert np.max(np.abs(result.concentration["B"] - chain.sol(nodes)[2])) <= bound
    assert np.max(np.abs(result.concentration["A"] - chain.sol(nodes)[0])) <= bound


# ---- a source pulse between output times -------------------------------------------------------------------------

def _pulse(**kwargs):
    """A closed box with a uniform source 1 mol/(m^3 s) for 5 <= t <= 6 s and outputs [0, 10]: the amount added is 1."""
    result = st.solve_species_transport(
        rectangle_mesh(1.0, 1.0, 4, 4), species=[one(d=1e-3)], initial_concentration={"A": 0.0}, time=[0.0, 10.0],
        species_source_density={"A": lambda p, t: np.full(p.shape[:-1], 1.0 if 5.0 <= t <= 6.0 else 0.0)}, **kwargs)
    assert result.balance["A"]["source"] == pytest.approx(result.balance["A"]["accumulation"], rel=1e-9)
    return result


@pytest.mark.parametrize("stepping", ["adaptive", "fixed"])
def test_a_source_pulse_at_breakpoints_is_added_exactly(stepping):
    """With breakpoint_times [5, 6] a step edge lies at each switch, and the data of a step that starts or ends there
    are taken just inside it: the amount is 1 to 1e-12 (adaptive, 17 steps; fixed, 3 steps)."""
    result = _pulse(breakpoint_times=[5.0, 6.0], time_stepping=stepping)
    assert abs(result.balance["A"]["accumulation"] - 1.0) <= 1e-12
    assert np.any(np.isclose(np.cumsum(result.step_sizes), 5.0, rtol=0, atol=1e-12))


def test_the_default_step_bound_no_longer_misses_a_pulse():
    """Before, the adaptive controller grew its steps from 1e-5 s to 5.1 s over [0, 10] and added nothing (amount 0).
    With the default bound MAX_STEP_SHARE = 1/8 of the output interval the amount is 1.0000024; time_step_limit bounds
    every step, and a fixed run with time_step_limit takes equal steps."""
    result = _pulse()
    assert abs(result.balance["A"]["accumulation"] - 1.0) <= 1e-5
    assert result.step_sizes.max() <= 10.0 / 8 * (1 + 1e-12)
    assert _pulse(time_step_limit=0.5).step_sizes.max() <= 0.5 * (1 + 1e-12)
    fixed = _pulse(time_stepping="fixed", time_step_limit=0.3)
    assert fixed.accepted_steps == 34 and np.allclose(fixed.step_sizes, 10.0 / 34)


# ---- what a held boundary takes up at the first time ----------------------------------------------------------------

def content(result, name):
    mesh = MESH
    return float(np.sum(mesh.areas()*result.states[-1].concentration[name][mesh.triangles].mean(axis=1)))


MESH = rectangle_mesh(1.0, 0.25, 8, 2)


@pytest.mark.parametrize("stepping", ["adaptive", "fixed"])
def test_the_inflow_counts_what_a_held_end_takes_up_at_the_first_time(stepping):
    """A slab at 0 with an end held at 1 from time 0. The steps start from the held value: half a cell of it was in no
    reported term, the inflow was 22 % low at 8 cells, and the closure was at rounding."""
    result = st.solve_species_transport(MESH, species=[one()], time=np.linspace(0.0, 0.05, 6), time_stepping=stepping,
                                        initial_concentration={"A": 0.0}, prescribed_concentration={"left": {"A": 1.0}})
    b = result.balance["A"]
    assert b["first_instant_inflow"] == pytest.approx({"left": 0.5*0.125*0.25}, rel=1e-14)
    assert b["diffusive_inflow"]["left"] == pytest.approx(content(result, "A"), rel=1e-12)
    assert abs(b["closure"]) <= 1e-12*b["accumulation"]
    k = np.pi*(np.arange(200) + 0.5)
    exact = 0.25*(1 - 2*np.sum(np.exp(-k**2*0.05)/k**2))
    assert abs(b["diffusive_inflow"]["left"] - exact) <= 0.04*exact < 0.2*exact < exact - (b["diffusive_inflow"]["left"] - b["first_instant_inflow"]["left"])


def test_the_first_instant_belongs_to_the_side_that_holds_the_value_and_to_the_elements():
    """Two held sides, one of them at the initial value; an element table adds its species with their counts."""
    species = [st.DilutedSpecies(name="A", diffusion_coefficient=1.0, elements={"X": 1}),
               st.DilutedSpecies(name="B", diffusion_coefficient=0.5, elements={"X": 2})]
    result = st.solve_species_transport(
        MESH, species=species, time=[0.0, 0.02], initial_concentration={"A": 0.5, "B": 0.1},
        reactions=[st.MassActionReaction(stoichiometry={"A": -2, "B": 1}, forward_rate_constant=1.0)],
        prescribed_concentration={"left": {"A": 2.0, "B": 0.0}, "right": {"A": 0.5}})
    a, b, x = result.balance["A"], result.balance["B"], result.balance["element X"]
    cell = 0.5*0.125*0.25
    assert a["first_instant_inflow"] == pytest.approx({"left": 1.5*cell, "right": 0.0}, rel=1e-13)
    assert b["first_instant_inflow"] == pytest.approx({"left": -0.1*cell}, rel=1e-13)
    assert x["first_instant_inflow"] == pytest.approx({"left": 1.3*cell, "right": 0.0}, rel=1e-13)
    for name, start in (("A", 0.5), ("B", 0.1)):
        assert result.balance[name]["accumulation"] == pytest.approx(content(result, name) - 0.25*start, rel=1e-12)
    for table in (a, b, x):
        assert abs(table["closure"]) <= 1e-11*max(map(abs, a["diffusive_inflow"].values()))


def test_a_run_that_starts_at_the_held_value_has_no_first_instant():
    result = st.solve_species_transport(MESH, species=[one()], time=[0.0, 0.05], initial_concentration={"A": 1.0},
                                        prescribed_concentration={"left": {"A": 1.0}}, inward_species_flux={"right": {"A": 1.0}})
    b = result.balance["A"]
    assert b["first_instant_inflow"] == {"left": 0.0} and abs(b["closure"]) <= 1e-12
