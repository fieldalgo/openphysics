# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Nodes where boundaries prescribe different concentrations: the inlet beside a wall carries what it prescribes,
whatever the order of the tags; what two inlets lose where they meet is reported; the balance counts a node at the
tag that set its value."""
import itertools

import numpy as np
import pytest

from galerkin import species_transport as st
from galerkin.mesh import Mesh, rectangle_mesh

D = 1e-3
A = [st.DilutedSpecies(name="A", diffusion_coefficient=D)]
#: inlet values on the other two sides
OPEN = {t: {"A": st.MassTransfer(mass_transfer_coefficient=1.0, bulk_concentration=0.0)} for t in ("right", "top")}
WALLS_FIRST = ("bottom", "top", "left")


def solve(mesh, values, velocity, **options):
    given = {t: {"A": v} for t, v in values.items()}
    return st.solve_species_transport(mesh, species=A, advection_velocity=velocity, prescribed_concentration=given,
                                      **options)


def channel(order, velocity=(1.0, 0.0), n=8, **options):
    values = {"left": 1.0, "bottom": 0.0, "top": 0.0}
    return solve(rectangle_mesh(2.0, 1.0, 2 * n, n), {t: values[t] for t in order}, velocity, stabilization="supg",
                 **options)


def corners_agree(order=WALLS_FIRST, n=8, **options):
    """The same channel with the walls' own data equal to the inlet's at the shared corners: nothing to decide."""
    def wall(nodes):
        return np.where(nodes[:, 0] == 0.0, 1.0, 0.0)
    values = {"left": 1.0, "bottom": wall, "top": wall}
    return solve(rectangle_mesh(2.0, 1.0, 2 * n, n), {t: values[t] for t in order}, (1.0, 0.0), stabilization="supg",
                 **options)


@pytest.mark.parametrize("n", [4, 8, 16])
def test_an_inlet_beside_walls_carries_its_concentration_in_every_order(n):
    # Newton starts from the mean of the given values, which differs here: equal to rounding
    expected = corners_agree(n=n).concentration["A"]
    walls_first = channel(WALLS_FIRST, n=n).concentration["A"]
    assert np.allclose(walls_first, expected, rtol=0, atol=1e-14)
    for order in itertools.permutations(("left", "bottom", "top")):
        r = channel(order, n=n)
        assert np.array_equal(r.concentration["A"], walls_first)
        inlet = r.prescribed_inflow["A"]["left"]
        assert inlet["requested"] == pytest.approx(1.0, rel=1e-12)          # u c H = 1 mol/(m s)
        assert inlet["actual"] == pytest.approx(1.0, rel=1e-10)
        assert r.balance["A"]["advective_inflow"]["left"] == pytest.approx(1.0, rel=1e-10)
        assert r.shared_nodes == {"A": {"bottom": {"left": 1}, "top": {"left": 1}}}
        assert set(r.prescribed_inflow["A"]) == {"left"}


def test_a_transient_run_carries_it_at_every_time():
    options = {"time": np.linspace(0.0, 0.5, 6), "time_stepping": "fixed", "initial_concentration": {"A": 0.0}}
    expected = corners_agree(**options)
    for order in itertools.permutations(("left", "bottom", "top")):
        run = channel(order, **options)
        for state, other in zip(run.states, expected.states, strict=True):
            assert np.array_equal(state.concentration["A"], other.concentration["A"])
            assert state.prescribed_inflow["A"]["left"]["actual"] == pytest.approx(1.0, rel=1e-10)
        assert run.balance["A"]["advective_inflow"]["left"] == pytest.approx(0.5, rel=1e-10)


def test_a_velocity_that_starts_later_is_seen():
    """The velocity is zero at the first time: the inlet is found from the output times that follow."""
    def ramp(x, y, t):
        return np.stack([np.full(np.shape(x), t / 0.5), np.zeros(np.shape(x))], axis=-1)
    times = np.linspace(0.0, 0.5, 6)
    runs = [channel(order, ramp, time=times, time_stepping="fixed", initial_concentration={"A": 0.0})
            for order in itertools.permutations(("left", "bottom", "top"))]
    for run in runs:
        for t, state in zip(times[1:], run.states[1:], strict=True):
            assert state.prescribed_inflow["A"]["left"]["actual"] == pytest.approx(t / 0.5, rel=1e-10)
            assert np.array_equal(state.concentration["A"], runs[0].states[list(times).index(t)].concentration["A"])
        assert not run.states[0].prescribed_inflow


@pytest.mark.parametrize("velocity, winner, loser, lost", [
    ((2.0, 1.0), "left", "bottom", 1.0), ((1.0, 2.0), "bottom", "left", 1.0),
    ((1.0, 1.0), "bottom", "left", 1.0)])                             # equal inflows: the larger concentration
def test_two_inlets_at_a_corner_report_what_one_of_them_loses(velocity, winner, loser, lost):
    n, values = 8, {"left": 1.0, "bottom": 3.0}
    results = [solve(rectangle_mesh(1.0, 1.0, n, n), {t: values[t] for t in order}, velocity, stabilization="supg")
               for order in (("left", "bottom"), ("bottom", "left"))]
    assert np.array_equal(results[0].concentration["A"], results[1].concentration["A"])
    speed = dict(zip(("left", "bottom"), velocity))
    for r in results:
        inflow = r.prescribed_inflow["A"]
        for tag in values:
            assert inflow[tag]["requested"] == pytest.approx(speed[tag] * values[tag], rel=1e-12)
        assert inflow[winner]["actual"] == pytest.approx(inflow[winner]["requested"], rel=1e-10)
        # one end node of one edge of length 1/n: u (c_winner - c_loser) h / 2
        change = speed[loser] * (values[winner] - values[loser]) / n / 2
        assert inflow[loser]["actual"] - inflow[loser]["requested"] == pytest.approx(change * lost, rel=1e-10)
        assert r.shared_nodes == {"A": {loser: {winner: 1}}}


def test_without_inflow_the_last_tag_given_sets_the_value():
    mesh = rectangle_mesh(1.0, 1.0, 4, 4)
    corner = int(np.flatnonzero((mesh.nodes == 0.0).all(axis=1))[0])
    for velocity in (None, (0.0, 0.0), (-1.0, -1.0)):
        for order in (("left", "bottom"), ("bottom", "left")):
            values = {"left": 1.0, "bottom": 3.0}
            r = solve(mesh, {t: values[t] for t in order}, velocity,
                      **({} if velocity is None else {"mass_transfer": OPEN}))
            assert r.concentration["A"][corner] == values[order[-1]]
            assert r.shared_nodes == {"A": {order[0]: {order[1]: 1}}}
            assert not r.prescribed_inflow


def with_patch(side):
    """A unit square with ``patch``, the half of ``side`` that ends at the corner (0, 0), over it."""
    m = rectangle_mesh(1.0, 1.0, 4, 4)
    edges = np.asarray(m.boundary_edges[side])
    patch = edges[(m.nodes[edges].max(axis=2) <= 0.5).all(axis=1)]
    return Mesh(m.nodes, m.triangles, {**m.boundary, "patch": np.unique(patch)}, {**m.boundary_edges, "patch": patch})


def test_a_selection_over_a_side_is_set_by_the_last_one_given():
    mesh = with_patch("left")
    nodes = np.unique(mesh.boundary_edges["patch"])
    values = {"left": 1.0, "patch": 2.0, "bottom": 0.0}
    for order in itertools.permutations(values):                       # the bottom is a wall: the inlet keeps the corner
        r = solve(mesh, {t: values[t] for t in order}, (1.0, 0.0))
        expected = 2.0 if order.index("patch") > order.index("left") else 1.0
        assert np.all(r.concentration["A"][nodes] == expected)


def test_a_selection_over_a_wall_leaves_the_corner_to_the_inlet():
    mesh = with_patch("bottom")
    x, y = mesh.nodes.T
    values = {"left": 1.0, "bottom": 0.0, "patch": 0.2}
    for order in itertools.permutations(values):
        r = solve(mesh, {t: values[t] for t in order}, (1.0, 0.0))
        c = r.concentration["A"]
        assert c[(x == 0) & (y == 0)] == 1.0
        assert r.prescribed_inflow["A"]["left"]["actual"] == pytest.approx(1.0, rel=1e-12)
        expected = 0.2 if order.index("patch") > order.index("bottom") else 0.0
        assert np.all(c[(y == 0) & (x > 0) & (x <= 0.5)] == expected)


def test_the_inflow_counts_what_enters_and_not_what_leaves_through_the_same_tag():
    m = rectangle_mesh(1.0, 1.0, 4, 4)
    lid = np.concatenate([m.boundary_edges["left"], m.boundary_edges["top"]])
    mesh = Mesh(m.nodes, m.triangles, {**m.boundary, "lid": np.unique(lid)}, {**m.boundary_edges, "lid": lid})
    for up in (0.2, 3.0):                                              # with 3.0 more leaves by the top than enters
        # the solver names "left", whose edges the lid also holds: it looks for a value tag by tag
        with pytest.warns(st.InflowWithoutInletValueWarning, match="'left'"):
            r = solve(mesh, {"lid": 1.0, "right": 0.0}, (1.0, up), mass_transfer={"bottom": OPEN["top"]})
        assert r.shared_nodes == {"A": {"lid": {"right": 1}}}          # no inflow there: the one given last
        assert r.prescribed_inflow["A"] == {"lid": {"requested": pytest.approx(1.0, rel=1e-12),
                                                    "actual": pytest.approx(1.0, rel=1e-12)}}


def test_the_choice_follows_the_inflow_in_time_and_not_the_number_of_output_times():
    """u_y is 3 for the first tenth of the run and 0 after it; u_x is 1 throughout: more enters by the left."""
    def velocity(x, y, t):
        return np.stack([np.ones(np.shape(x)), np.full(np.shape(x), 3.0 * max(0.0, 1.0 - t / 0.1))], axis=-1)
    mesh = rectangle_mesh(1.0, 1.0, 4, 4)
    corner = (mesh.nodes == 0.0).all(axis=1)
    for early in (3, 21):
        times = np.concatenate([np.linspace(0.0, 0.1, early), [0.5, 1.0]])
        r = solve(mesh, {"left": 1.0, "bottom": 3.0}, velocity, time=times, time_stepping="fixed",
                  initial_concentration={"A": 0.0})
        assert r.states[-1].concentration["A"][corner] == 1.0


def test_the_balance_counts_a_corner_at_the_tag_that_set_its_value():
    mesh = rectangle_mesh(2.0, 1.0, 16, 8)
    r = channel(("left", "bottom", "top"))
    residual, _jacobian, _free = st.species_transport_residual(
        mesh, species=A, concentration={"A": r.concentration["A"]}, advection_velocity=(1.0, 0.0),
        prescribed_concentration={"left": {"A": 1.0}, "bottom": {"A": 0.0}, "top": {"A": 0.0}}, stabilization="supg")
    x, y = mesh.nodes.T
    held = {"left": x == 0.0, "bottom": (y == 0.0) & (x > 0.0), "top": (y == 1.0) & (x > 0.0)}
    inflow = r.balance["A"]["diffusive_inflow"]
    assert set(inflow) == set(held)
    for tag, nodes in held.items():
        assert inflow[tag] == pytest.approx(residual[nodes].sum(), rel=1e-12)
    terms = r.balance["A"]
    assert abs(terms["closure"]) <= 1e-10 * max(abs(terms["assembled_advection"]), *map(abs, inflow.values()))


def test_tags_that_agree_divide_the_node_by_the_length_of_their_edges():
    """Two mirrored pads side by side on the bottom, at one concentration below a top at 0: equal inflows."""
    m = rectangle_mesh(1.0, 0.5, 8, 4)
    x, y = m.nodes.T
    # mirrored about x = 1/2: the right half's diagonals turned over
    left = m.triangles[m.nodes[m.triangles][:, :, 0].max(axis=1) <= 0.5]
    index = {(round(a, 9), round(b, 9)): i for i, (a, b) in enumerate(m.nodes.tolist())}
    turned = np.array([[index[round(1.0 - x[i], 9), round(y[i], 9)] for i in t[::-1]] for t in left.tolist()])
    bottom = np.asarray(m.boundary_edges["bottom"])
    middle = x[bottom].mean(axis=1)
    pads = {"a": bottom[(middle > 0.25) & (middle < 0.5)], "b": bottom[(middle > 0.5) & (middle < 0.75)],
            "top": np.asarray(m.boundary_edges["top"])}
    mesh = Mesh(m.nodes, np.concatenate([left, turned]), {t: np.unique(e) for t, e in pads.items()}, pads)
    found = []
    for order in itertools.permutations(pads):
        r = solve(mesh, {t: {"a": 1.0, "b": 1.0, "top": 0.0}[t] for t in order}, None)
        inflow = r.balance["A"]["diffusive_inflow"]
        assert inflow["a"] == pytest.approx(inflow["b"], rel=1e-10)
        assert inflow["a"] + inflow["b"] == pytest.approx(-inflow["top"], rel=1e-10)
        assert not r.shared_nodes
        found.append(inflow["a"])
    assert found == pytest.approx([found[0]] * len(found), rel=1e-12)
