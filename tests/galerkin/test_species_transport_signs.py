# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Signs, roots and starts of the 2D species solve (independent review, 2026-12-23).

An even-order rate ``c^2`` consumed a negative concentration further: a closed box at c = -0.1 with 2A -> 0 (k = 1)
fell to -0.125 at t = 1 (blow-up at t = 5) instead of decaying to -0.0833. The rate is now continued oddly,
``c |c|^(a-1)``, and a result with concentrations clearly below zero warns."""
import numpy as np
import pytest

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
