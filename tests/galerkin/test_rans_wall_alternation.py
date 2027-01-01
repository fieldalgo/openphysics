# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin._rans_common.alternating_wall_shear: the warning for a wall shear that alternates from edge to edge
(registered 2027-01-01).

On the level-3 flat plate at nu = 5e-8 the shear from the owning triangle's P2 gradient alternated from one wall edge
to the next over 93 % of the plate by about +-18 % of its local value, with no warning. The measure: d_i = |c_i - m_i|
over max(|m_i|, 0.5 S), m_i the mean of the two neighbours, S the chain's median |c|; a run of at least 5 edges with
alternating signs of c_i - m_i and d_i >= 0.05, covering at least 5 % of the wall, warns. Synthetic walls check each
condition; the recorded level-3 plate (K) warns and the level-2 plate at the same nu (a short real sawtooth behind
the leading edge, 0.9 % of the wall) does not. Both solves call it.
"""
import json
import types
import warnings
from pathlib import Path

import numpy as np
import pytest

import galerkin._rans_common as common
import rans_cases as rc
import rans_sst_solver_cases as sc
from galerkin.rans import RansResolutionWarning, solve_rans_spalart_allmaras_2d

RECORDS = json.loads((Path(__file__).parent / "data" / "rans_wall_alternation_records.json").read_text(encoding="utf-8"))


def straight_wall(x):
    """A mesh stand-in with one wall 'w' along y = 0 through the points x, its edges listed out of order."""
    nodes = np.column_stack([x, np.zeros_like(x)])
    edges = [[i, i + 1] for i in range(len(x) - 1)]
    order = np.random.default_rng(0).permutation(len(edges))
    mesh = types.SimpleNamespace(nodes=nodes, boundary_edges={"w": [edges[i] for i in order]})
    mids = 0.5 * (x[:-1] + x[1:])
    return mesh, order, np.column_stack([mids, np.zeros_like(mids)])[order]


def warns(x, c):
    """The warning texts for the values c at the edge midpoints of the wall through x (c in order along the wall)."""
    mesh, order, points = straight_wall(np.asarray(x, dtype=float))
    return common.alternating_wall_shear(mesh, {"w": points}, {"w": np.asarray(c, dtype=float)[order]}, ("w",))


X = np.linspace(0.0, 2.0, 101)
MID = 0.5 * (X[:-1] + X[1:])
SMOOTH = 2e-3 * (1 + 0.1 * MID)
SIGN = (-1.0) ** np.arange(len(MID))


def test_a_smooth_wall_and_a_two_percent_sawtooth_are_quiet():
    assert warns(X, SMOOTH) == []
    assert warns(X, SMOOTH * (1 + 0.02 * SIGN)) == []


def test_a_five_percent_sawtooth_warns_and_says_where_and_how_much():
    texts = warns(X, SMOOTH * (1 + 0.05 * SIGN))
    assert len(texts) == 1
    assert "over 98 edges" in texts[0] and "by up to 5." in texts[0] and "not usable" in texts[0]


@pytest.mark.parametrize("edges, expect", [(4, 0), (5, 1)])
def test_a_sawtooth_needs_five_edges(edges, expect):
    # on a wall of 40 edges (5 edges are 12.5 % of it): values 10..10+edges+1 alternate, so ``edges`` interior ones do
    x = np.linspace(0.0, 1.0, 41)
    c = np.full(40, 2e-3)
    c[10:12 + edges] *= 1 + 0.05 * (-1.0) ** np.arange(edges + 2)
    c[10], c[11 + edges] = 2e-3 * 1.004, 2e-3 * 1.004
    assert len(warns(x, c)) == expect


def test_a_long_sawtooth_is_not_hidden_by_a_short_one_with_more_edges():
    # 30 edges over the first 1 % of the wall and 40 over the rest; a 20 % sawtooth on either part or on both
    x = np.concatenate([np.linspace(0.0, 0.01, 31), np.linspace(0.01, 1.0, 41)[1:]])
    mid = 0.5 * (x[:-1] + x[1:])
    smooth, sign = 2e-3 * (1 + 0.1 * mid), (-1.0) ** np.arange(len(mid))
    short, long_ = np.arange(len(mid)) < 30, np.arange(len(mid)) >= 45
    assert warns(x, smooth * (1 + 0.2 * sign * short)) == []
    alone = warns(x, smooth * (1 + 0.2 * sign * long_))
    assert len(alone) == 1
    assert warns(x, smooth * (1 + 0.2 * sign * (short | long_))) == alone


@pytest.mark.parametrize("seed", range(5))
def test_the_direction_in_which_an_edge_is_listed_is_not_an_alternation(seed):
    # wall_shear_stress is signed along each edge as listed: flip the listing of random edges and the sign with it
    x = np.linspace(0.0, 2.0, 101)
    nodes = np.column_stack([x, np.zeros_like(x)])
    flip = np.random.default_rng(seed).random(100) < 0.5
    edges = [[i + 1, i] if f else [i, i + 1] for i, f in enumerate(flip)]
    mesh = types.SimpleNamespace(nodes=nodes, boundary_edges={"w": edges})
    points = np.column_stack([MID, np.zeros_like(MID)])
    signed = np.where(flip, -1.0, 1.0)
    assert common.alternating_wall_shear(mesh, {"w": points}, {"w": SMOOTH * signed}, ("w",)) == []
    sawtooth = SMOOTH * (1 + 0.05 * SIGN) * signed
    assert len(common.alternating_wall_shear(mesh, {"w": points}, {"w": sawtooth}, ("w",))) == 1


def test_a_growing_profile_without_alternation_is_quiet():
    # c grows by e^0.4 per edge: d = 1 - 1/cosh(0.4) = 0.075 >= 0.05 on every edge, but c_i - m_i never changes sign
    assert warns(np.arange(31.0), 1e-3 * np.exp(0.4 * np.arange(30))) == []


def test_a_one_percent_sawtooth_around_reattachment_is_quiet():
    # c near 0 over 30 % of the wall: against the floor 0.5 S the sawtooth of 1 % of the outer value stays below 0.05
    c = 2e-3 * np.clip((np.abs(MID - 1.0) - 0.3) / 0.1, 0.0, 1.0) + 2e-5 * SIGN
    assert warns(X, c) == []


@pytest.mark.parametrize("level, name, expect", [(3, "K_level3_nu5e-8", 1), (2, "level2_nu5e-8", 0)])
def test_the_level_3_plate_at_nu_5e_8_warns_and_the_level_2_plate_does_not(level, name, expect):
    mesh = rc.plate_mesh(level)
    nodes = np.asarray(mesh.nodes, dtype=float)
    edges = np.asarray(mesh.boundary_edges["plate"], dtype=int).reshape(-1, 2)
    points = 0.5 * (nodes[edges[:, 0]] + nodes[edges[:, 1]])
    texts = common.alternating_wall_shear(mesh, {"plate": points}, {"plate": np.asarray(RECORDS[name])}, ("plate",))
    assert len(texts) == expect, texts
    assert all("over 93 edges" in t for t in texts)


def test_a_wall_is_cut_where_it_turns_and_a_ring_is_one_chain():
    nodes = np.array([[0, 0], [1, 0], [2, 0], [3, 0], [3, 1], [3, 2]], dtype=float)
    mesh = types.SimpleNamespace(nodes=nodes, boundary_edges={"w": [[2, 3], [0, 1], [3, 4], [1, 2], [4, 5]]})
    assert sorted(map(sorted, common.wall_chains(mesh, "w"))) == [[0, 1, 3], [2, 4]]
    t = np.linspace(0, 2 * np.pi, 40, endpoint=False)
    ring = types.SimpleNamespace(nodes=np.column_stack([np.cos(t), np.sin(t)]),
                                 boundary_edges={"c": [[i, (i + 1) % 40] for i in range(40)]})
    assert [len(c) for c in common.wall_chains(ring, "c")] == [40]


def _sawtooth_shear(monkeypatch):
    original = common.wall_shear

    def planted(problem, u, wall_tags, rho, characteristic_velocity):
        pts, shear, cf = original(problem, u, wall_tags, rho, characteristic_velocity)
        tag = wall_tags[0]
        base = np.full(len(shear[tag]), 1.0)
        chain = common.wall_chains(problem.mesh, tag)[0]
        base[chain] *= 1 + 0.2 * (-1.0) ** np.arange(len(chain))
        return pts, {**shear, tag: base}, cf

    monkeypatch.setattr(common, "wall_shear", planted)


def _sa_channel():
    """The Spalart-Allmaras flow in the SST test's short channel (8 x 6 cells, a wall of 8 edges below)."""
    ramp = lambda x, y: np.minimum(1.0, 8 * y)
    return solve_rans_spalart_allmaras_2d(
        sc.rectangle_mesh(2.0, 0.5, 8, 6), mass_density=998.0, dynamic_viscosity=998.0 * 2.0**-10, wall_tags="bottom",
        prescribed_velocity={"left": lambda x, y: np.stack([ramp(x, y), 0 * y], axis=-1), "top": (None, 0.0)},
        prescribed_spalart_allmaras_working_variable={"left": lambda x, y: 3 * 2.0**-10 * ramp(x, y)},
        initial_velocity=(1.0, 0.0), characteristic_velocity=1.0)


def test_both_solves_warn_on_an_alternating_wall_shear(monkeypatch):
    _sawtooth_shear(monkeypatch)
    for solve in (_sa_channel, lambda: sc.short_channel(columns=8)):
        with warnings.catch_warnings(record=True) as seen:
            warnings.simplefilter("always")
            solve()
        assert any(issubclass(w.category, RansResolutionWarning) and "alternates from one wall edge" in str(w.message)
                   for w in seen)
