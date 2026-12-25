# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 3D species engine with the 2D engine's refinements (registered 2026-12-25 before the code, with six changes of
the review; the cases are those of an independent review of the 3D engine, each measured on the code before as its
negative control).

R1, a steady negative root: box_mesh(1, .1, .1, 40, 1, 1), A + B -> 2B as {A: -1, B: 1} with orders 1 and 1, D 0.1,
u = (1, 0, 0), x0 held at A 1 and B 0.001. Before, the 3D solve returned B down to -0.254 (k = 10), -0.039 (20) and
-0.139 (50) without a word, with A above its inlet value. k = 10: a non-negative root without a warning, A and B along
x within 1e-2 of the 2D engine on the same 40 x 1 line, the exit within 1e-2 of the 3D run in time at 20 s (A 0.00997,
B 0.99103). k = 20 and 50: the branch is recorded, the profile compared where no warning is given.

R2, data that switch, the closed unit cube 2 x 2 x 2, D 1, from 0, outputs 0 and 10 s: a source pulse of 1 from 5 to
5.4 s gives a mean 0.4 within 1e-3 (before: 0); a source on 0.3 s of every second gives 3 within 1e-2 (before: 0.900);
a flux pulse of the same integral through x0 gives 0.4 within 1e-3 (before: 0); with breakpoint_times at the switches
the pulse is 0.4 within 1e-6 (before: no such argument). A velocity of 10 m/s on 0.02 s of every second in a 1 x .1 x
.1 channel (20 x 1 x 1, x0 held at 1, D 0.01, SUPG, [0, 5]) is within 1e-3 of the 2D engine (before: 0.632 for 0.902).
"The same warnings as the 2D engine" for the switching source is registered, not met (see the page).

R3, the first instant: 0.1 long, 10 cells, x0 held at 1, D 0.01, 0.01 s: the run's inflow per unit section within
1e-3 of the 2D engine's 0.012365, of which 0.005 at the first instant (before: 0.007353). The shares of the nodes add
up to the volume (1e-12), and on a jittered mesh the first-instant inflow is the held value times the held nodes'
shares (1e-12)."""
import numpy as np
import pytest

from galerkin import species_transport as st
from galerkin import species_transport3d as st3
from galerkin.mesh import rectangle_mesh
from galerkin.mesh3d import Mesh3D, box_mesh


def by_x(nodes, c):
    x = np.round(np.asarray(nodes)[:, 0] * 1e9).astype(np.int64)
    return np.array([np.mean(np.asarray(c)[x == k]) for k in np.unique(x)])


def r1(k):
    reactions = [st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=k,
                                       forward_orders={"A": 1, "B": 1})]
    species = [st.DilutedSpecies(name=n, diffusion_coefficient=0.1) for n in "AB"]
    m3, m2 = box_mesh(1.0, 0.1, 0.1, 40, 1, 1), rectangle_mesh(1.0, 0.1, 40, 1)
    with _record() as caught:
        three = st3.solve_species_transport_3d(m3, species=species, reactions=reactions,
                                              advection_velocity=(1.0, 0.0, 0.0),
                                              prescribed_concentration={"x0": {"A": 1.0, "B": 0.001}})
    two = st.solve_species_transport(m2, species=species, reactions=reactions, advection_velocity=(1.0, 0.0),
                                     prescribed_concentration={"left": {"A": 1.0, "B": 0.001}})
    return m3, three, m2, two, caught


class _record:
    def __enter__(self):
        import warnings
        self._cm = warnings.catch_warnings(record=True)
        found = self._cm.__enter__()
        warnings.simplefilter("always")
        return found

    def __exit__(self, *exc):
        return self._cm.__exit__(*exc)


def negative(caught):
    return [w for w in caught if issubclass(w.category, st.NegativeConcentrationWarning)]


def test_r1_a_non_negative_steady_root_at_k_10():
    m3, three, m2, two, caught = r1(10.0)
    assert not negative(caught)
    for n in "AB":
        c = np.asarray(three.concentration[n])
        assert c.min() >= -st3.NEGATIVE_CONCENTRATION_TOLERANCE * np.abs(c).max()
        assert np.max(np.abs(by_x(m3.nodes, c) - by_x(m2.nodes, two.concentration[n]))) <= 1e-2
    exit_a, exit_b = by_x(m3.nodes, three.concentration["A"])[-1], by_x(m3.nodes, three.concentration["B"])[-1]
    assert abs(exit_a - 0.00997) <= 1e-2 and abs(exit_b - 0.99103) <= 1e-2


@pytest.mark.parametrize("k", [20.0, 50.0])
def test_r1_the_branch_at_higher_rates(k, record_property):
    m3, three, m2, two, caught = r1(k)
    warned = bool(negative(caught))
    record_property("negative_warning", warned)
    if not warned:
        for n in "AB":
            assert np.max(np.abs(by_x(m3.nodes, three.concentration[n]) - by_x(m2.nodes, two.concentration[n]))) <= 1e-2


def on_off(t):
    return 1.0 if (t % 1.0) < 0.3 else 0.0


def pulse(t):
    return 1.0 if 5.0 <= t < 5.4 else 0.0


def cube_mean(switch, through="source", **extra):
    data = (lambda p, t: np.full(np.shape(p)[:-1], switch(t)))
    kwargs = ({"species_source_density": {"A": data}} if through == "source"
              else {"inward_species_flux": {"x0": {"A": data}}})
    result = st3.solve_species_transport_3d(box_mesh(1.0, 1.0, 1.0, 2, 2, 2),
                                            species=[st.DilutedSpecies(name="A", diffusion_coefficient=1.0)],
                                            initial_concentration={"A": 0.0}, time=[0.0, 10.0], **kwargs, **extra)
    return float(np.mean(np.asarray(result.states[-1].concentration["A"])))


@pytest.mark.slow                    # this piece's default budget
def test_r2_a_source_pulse_a_switching_source_and_a_flux_pulse():
    assert abs(cube_mean(pulse) - 0.4) <= 1e-3 * 0.4
    assert abs(cube_mean(on_off) - 3.0) <= 1e-2 * 3.0
    assert abs(cube_mean(pulse, through="flux") - 0.4) <= 1e-3 * 0.4
    assert abs(cube_mean(pulse, breakpoint_times=[5.0, 5.4]) - 0.4) <= 1e-6 * 0.4


@pytest.mark.slow                    # over 15 s
def test_r2_a_switching_velocity_as_in_2d():
    def speed(t):
        return 10.0 if (t % 1.0) < 0.02 else 0.0
    species = [st.DilutedSpecies(name="A", diffusion_coefficient=0.01)]
    three = st3.solve_species_transport_3d(
        box_mesh(1.0, 0.1, 0.1, 20, 1, 1), species=species, stabilization="supg",
        advection_velocity=lambda x, y, z, t: np.stack([np.full(np.shape(x), speed(t)), 0 * x, 0 * x], axis=-1),
        prescribed_concentration={"x0": {"A": 1.0}}, initial_concentration={"A": 0.0}, time=[0.0, 5.0])
    two = st.solve_species_transport(
        rectangle_mesh(1.0, 0.1, 20, 1), species=species, stabilization="supg",
        advection_velocity=lambda x, y, t: np.stack([np.full(np.shape(x), speed(t)), 0 * x], axis=-1),
        prescribed_concentration={"left": {"A": 1.0}}, initial_concentration={"A": 0.0}, time=[0.0, 5.0])
    a = float(np.mean(np.asarray(three.states[-1].concentration["A"])))
    b = float(np.mean(np.asarray(two.states[-1].concentration["A"])))
    assert abs(a - b) <= 1e-3 * b


def first_instant(mesh, tag):
    return st3.solve_species_transport_3d(mesh, species=[st.DilutedSpecies(name="A", diffusion_coefficient=0.01)],
                                          prescribed_concentration={tag: {"A": 1.0}},
                                          initial_concentration={"A": 0.0}, time=[0.0, 0.01])


@pytest.mark.slow                    # this piece's default budget
def test_r3_the_first_instant_as_in_2d():
    three = first_instant(box_mesh(0.1, 0.1, 0.1, 10, 1, 1), "x0")
    two = st.solve_species_transport(rectangle_mesh(0.1, 0.1, 10, 1),
                                     species=[st.DilutedSpecies(name="A", diffusion_coefficient=0.01)],
                                     prescribed_concentration={"left": {"A": 1.0}},
                                     initial_concentration={"A": 0.0}, time=[0.0, 0.01])
    per_3d = three.balance["A"]["diffusive_inflow"]["x0"] / 0.01
    per_2d = two.balance["A"]["diffusive_inflow"]["left"] / 0.1
    assert abs(per_3d - per_2d) <= 1e-3 * per_2d
    assert abs(three.balance["A"]["first_instant_inflow"]["x0"] / 0.01 - 0.005) <= 1e-12


def test_r3_shares_on_a_jittered_mesh():
    base = box_mesh(0.1, 0.1, 0.1, 4, 4, 4)
    nodes = np.array(base.nodes)
    inner = np.all((nodes > 1e-12) & (nodes < 0.1 - 1e-12), axis=1)
    nodes[inner] += np.random.default_rng(7).uniform(-0.2, 0.2, (int(inner.sum()), 3)) * 0.025
    mesh = Mesh3D(nodes, base.tets, tagged_faces=base.tagged_faces)
    result = first_instant(mesh, "x0")
    problem = st3._Problem(mesh, [st.DilutedSpecies(name="A", diffusion_coefficient=0.01)], [], None, None,
                           {"x0": {"A": 1.0}}, None, None, None, None, "none", True, "auto")
    shares = problem.node_shares()
    volume = float(np.sum(problem.geo.volume))
    assert abs(float(np.sum(shares)) - volume) <= 1e-12 * volume
    held = problem.dirichlet[(0, "x0")][0]
    expected = float(np.sum(shares[held]))
    assert abs(result.balance["A"]["first_instant_inflow"]["x0"] - expected) <= 1e-12 * expected


def test_r5_bitwise_equal_where_the_step_share_does_not_bind(monkeypatch):
    """R5: a run without callback data whose adaptive steps stay below MAX_STEP_SHARE of their interval is the same
    to the bit with the share unbounded."""
    def run():
        reaction = st.MassActionReaction(stoichiometry={"A": -1}, forward_rate_constant=1.0, forward_orders={"A": 1})
        return st3.solve_species_transport_3d(box_mesh(1e-3, 1e-3, 1e-3, 2, 2, 2),
                                              species=[st.DilutedSpecies(name="A", diffusion_coefficient=1e-9)],
                                              reactions=[reaction], initial_concentration={"A": 1.0},
                                              time=[0.0, 0.5, 1.0], relative_tolerance=1e-8)
    bounded = run()
    assert np.max(bounded.step_sizes) < st3.MAX_STEP_SHARE * 0.5
    monkeypatch.setattr(st3, "MAX_STEP_SHARE", None)
    free = run()
    assert np.array_equal(bounded.step_sizes, free.step_sizes)
    for a, b in zip(bounded.states, free.states):
        assert np.array_equal(np.asarray(a.concentration["A"]), np.asarray(b.concentration["A"]))
