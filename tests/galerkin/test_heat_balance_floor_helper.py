# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The heat-balance acceptance with its rounding floor (galerkin._heat_balance).

Registered 2026-12-07 before the code (openphysics-lab notes/heat-balance-rounding-floor-2026-12-07/registration.md):
|sum rates| <= 1e-10 sum|rates| + 4 eps sum(nodal scale). F5 here: on the exact discrete solution of the rod
(box_mesh(cells mm, 1 mm, 1 mm, cells, 1, 1), 300 / 310 K at the ends, k = 130 W/(m K), Q = 1e6 W/m^3), add
delta * sum|rates| to one fixed node's reaction, with the sign of the existing imbalance. Registered outcomes:
delta = 1e-8 and 1e-6 rejected at 500, 2000 and 4000 cells; delta = 1e-9 rejected at 500 cells and accepted (inside
the floor) at 2000 and 4000 cells.
"""
import numpy as np
import pytest
from scipy.sparse.linalg import spsolve

from galerkin._heat_balance import BALANCE_TOLERANCE, ROUNDING_FACTOR, balance_accepted
from galerkin.assembly3d import assemble_stiffness_3d
from galerkin.core.tets import tet_gradients
from galerkin.mesh3d import box_mesh

EPS = np.finfo(float).eps


def test_the_constants_are_the_registered_ones():
    assert BALANCE_TOLERANCE == 1e-10 and ROUNDING_FACTOR == 4


@pytest.mark.parametrize("imbalance, throughput, nodal, accepted", [
    (1e-10, 1.0, 0.0, True), (1.0000001e-10, 1.0, 0.0, False),
    (1e-10 + 4 * EPS * 1e6, 1.0, 1e6, True), (1e-10 + 5 * EPS * 1e6, 1.0, 1e6, False),
    (-2e-10, 1.0, 0.0, False), (0.0, 0.0, 0.0, True), (1e-300, 0.0, 0.0, False),
    (np.nan, 1.0, 0.0, False), (0.0, np.inf, 0.0, False), (0.0, 1.0, np.nan, False),
])
def test_the_limit(imbalance, throughput, nodal, accepted):
    assert balance_accepted(imbalance, throughput, nodal) is accepted


def rod(cells):
    length = cells * 1e-3
    mesh = box_mesh(length, 1e-3, 1e-3, cells, 1, 1)
    stiffness = assemble_stiffness_3d(mesh, np.full(mesh.num_tets, 130.0)).tocsr()
    _, volumes = tet_gradients(mesh)
    load = np.zeros(mesh.num_nodes)
    np.add.at(load, mesh.tets.ravel(), np.repeat(1e6 * volumes / 4, 4))
    x = mesh.nodes[:, 0]
    fixed = np.flatnonzero((x == 0) | (np.abs(x - length) <= 1e-12 * length))
    free = np.setdiff1d(np.arange(mesh.num_nodes), fixed)
    u = np.zeros(mesh.num_nodes)
    u[fixed] = np.where(x[fixed] == 0, 0.0, 10.0)
    u[free] = spsolve(stiffness[free][:, free].tocsc(), load[free] - stiffness[free][:, fixed] @ u[fixed])
    residual = stiffness @ u - load
    reaction = np.zeros_like(u)
    reaction[fixed] = residual[fixed]
    nodal = abs(stiffness) @ np.abs(u) + np.abs(load)
    return load, reaction, fixed, nodal


@pytest.fixture(scope="module")
def rods():
    return {cells: rod(cells) for cells in (500, 2000, 4000)}


@pytest.mark.parametrize("cells", [500, 2000, 4000])
def test_f5_the_exact_rod_is_accepted(rods, cells):
    load, reaction, _, nodal = rods[cells]
    imbalance = float(load.sum() + reaction.sum())
    throughput = float(np.abs(load).sum() + np.abs(reaction).sum())
    assert balance_accepted(imbalance, throughput, float(nodal.sum()))


@pytest.mark.parametrize("cells, delta, accepted", [
    (500, 1e-6, False), (2000, 1e-6, False), (4000, 1e-6, False),
    (500, 1e-8, False), (2000, 1e-8, False), (4000, 1e-8, False),
    (500, 1e-9, False), (2000, 1e-9, True), (4000, 1e-9, True),
])
def test_f5_an_injected_imbalance(rods, cells, delta, accepted):
    load, reaction, fixed, nodal = rods[cells]
    throughput = float(np.abs(load).sum() + np.abs(reaction).sum())
    imbalance = float(load.sum() + reaction.sum())
    wrong = reaction.copy()
    wrong[fixed[0]] += np.copysign(delta, imbalance) * throughput
    imbalance = float(load.sum() + wrong.sum())
    throughput = float(np.abs(load).sum() + np.abs(wrong).sum())
    assert balance_accepted(imbalance, throughput, float(nodal.sum())) is accepted
