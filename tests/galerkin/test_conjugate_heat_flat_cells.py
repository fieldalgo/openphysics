# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""P2 with SUPG in flat wall cells (2026-12-23).

A heated channel, inlet 300 K and walls 310 K, Poiseuille flow, wall cells 5e-4 high and 1 long: the 1D SUPG parameter
took the streamwise length also in its diffusive limit, and P2 rose to 313.61 K at the walls of the first column (P1
stayed at 310.00 K). P2 now uses the metric parameter [2 u.G u + 2 alpha^2 G:G]^(-1/2).
"""
import warnings

import numpy as np
import pytest

import galerkin._electrostatics_p2 as p2
from galerkin.conjugate_heat import TemperatureBoundsWarning, solve_conjugate_heat
from galerkin.mesh import Mesh


def _channel():
    half = np.concatenate([[0.0], np.geomspace(5e-4, 1.0, 20)])
    ys = np.concatenate([half, 2.0 - half[::-1][1:]])
    xs = np.linspace(0.0, 30.0, 31)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    nodes = np.stack([X.ravel(), Y.ravel()], axis=1)
    nx, ny = len(xs) - 1, len(ys) - 1
    node = lambda i, j: i * (ny + 1) + j                                              # noqa: E731
    tris = []
    for i in range(nx):
        for j in range(ny):
            a, b, c, d = node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)
            tris += [[a, b, c], [a, c, d]]
    edges = {"inlet": np.array([[node(0, j), node(0, j + 1)] for j in range(ny)]),
             "outlet": np.array([[node(nx, j), node(nx, j + 1)] for j in range(ny)]),
             "bottom": np.array([[node(i, 0), node(i + 1, 0)] for i in range(nx)]),
             "top": np.array([[node(i, ny), node(i + 1, ny)] for i in range(nx)])}
    return Mesh(nodes, np.array(tris), {k: np.unique(v) for k, v in edges.items()}, edges), edges


@pytest.fixture(scope="module")
def channel():
    return _channel()


def _solve(channel, order, k=1.4e-4):
    mesh, edges = channel
    nodes = np.asarray(mesh.nodes, dtype=float)
    space = p2.space(mesh)
    inlet = {int(i): 300.0 for i in np.flatnonzero(np.isclose(nodes[:, 0], 0) & (nodes[:, 1] > 0) & (nodes[:, 1] < 2))}
    if order == 2:                                     # the inlet without its two corners, which the walls hold
        inlet.update({int(space.edge_dof[(min(a, b), max(a, b))]): 300.0 for a, b in edges["inlet"].tolist()})
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = solve_conjugate_heat(mesh, thermal_conductivity=k, volumetric_heat_capacity=1.0,
                                 prescribed_velocity=lambda x, y: np.stack([1.5 * (1 - (y - 1) ** 2), 0 * y], axis=-1),
                                 prescribed_temperature={**inlet, "bottom": 310.0, "top": 310.0}, element_order=order)
    return np.asarray(r.temperature), [w for w in caught if w.category is TemperatureBoundsWarning]


@pytest.mark.parametrize("order", [1, 2])
def test_a_heated_channel_with_flat_wall_cells_stays_within_its_temperatures(channel, order):
    T, bounds = _solve(channel, order)
    assert T.max() <= 310.0 + 1e-3                  # before: 313.61 K with P2
    assert T.min() >= 300.0 - 0.05                  # P1 and P2 dip 0.05 and 0.01 K below at the inlet
    assert not bounds


def test_an_overshoot_warns_with_its_place_and_amount():
    from galerkin.mesh import rectangle_mesh
    mesh = rectangle_mesh(1.0, 1.0, 8, 4)                     # Galerkin at a cell Peclet number of 60 wiggles
    with pytest.warns(TemperatureBoundsWarning, match=r"leaves the range 0 to 1 K .* at \["):
        solve_conjugate_heat(mesh, thermal_conductivity=1e-3, volumetric_heat_capacity=1.0,
                             prescribed_velocity=lambda x, y: np.stack([1 + 0 * x, 0 * y], axis=-1),
                             prescribed_temperature={"left": 0.0, "right": 1.0}, element_order=1, stabilization="none")
