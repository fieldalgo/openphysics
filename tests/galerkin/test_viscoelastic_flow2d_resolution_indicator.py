# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Unit tests of the resolution indicators of galerkin.viscoelastic_flow2d (registration S1 v2.1, section 7): B is
zero on a linear Psi and exact on a quadratic one; all four are unchanged by rotation, scaling and mirroring of the
mesh with the field (to 1e-12); the weight w lies in [0, 1]; held vertices get 0."""
import numpy as np
import pytest

import galerkin._viscoelastic_resolution as vr
from galerkin.mesh import rectangle_mesh


def _tensor(xx, xy, yy):
    out = np.zeros((len(xx), 2, 2))
    out[:, 0, 0], out[:, 0, 1], out[:, 1, 0], out[:, 1, 1] = xx, xy, xy, yy
    return out


def _fields(nodes):
    x, y = nodes.T
    psi = _tensor(np.exp(x) * np.sin(2 * y), x * y - 0.3 * x * x, np.cos(x + y) * y)
    tau = _tensor(1 + x, 0.4 * y, x * y)
    return psi, tau


@pytest.mark.parametrize("diagonals", ["uniform", "alternating"])
def test_the_jump_indicator_is_zero_on_a_linear_log_conformation(diagonals):
    mesh = rectangle_mesh(1.0, 1.0, 5, 4, diagonals=diagonals)
    x, y = mesh.nodes.T
    psi = _tensor(1 + 2 * x - y, 0.3 * x + y, 0.5 * y)
    values = vr.indicators(mesh.nodes, mesh.triangles, psi, _fields(mesh.nodes)[1])
    assert np.max(values["B"]) <= 1e-12 and np.max(values["B_w"]) <= 1e-12
    assert np.max(values["A"]) > 0.1                    # A sees the change itself, not its change


def test_the_jump_indicator_is_exact_on_a_quadratic():
    """Psi_xx = x^2 on 4 x 4 cells of side d = 1/4: the P1 slope in x is (2 i + 1) d in the cell column i, so the
    largest jump is 2 d = 0.5, h_v = sqrt(2) d and B = sqrt(2) / 8 at every vertex between two columns."""
    mesh = rectangle_mesh(1.0, 1.0, 4, 4)
    x = mesh.nodes[:, 0]
    values = vr.indicators(mesh.nodes, mesh.triangles, _tensor(x * x, 0 * x, 0 * x), _tensor(1 + 0 * x, 0 * x, 0 * x))
    inner = (x > 1e-9) & (x < 1 - 1e-9)
    assert np.allclose(values["B"][inner], np.sqrt(2) / 8, rtol=1e-13, atol=0)
    assert np.all(values["B"][~inner] <= np.sqrt(2) / 8 * (1 + 1e-13))
    # the off-diagonal part counts twice in the Frobenius norm: Psi_xy = x^2 / sqrt(2) gives the same value
    values = vr.indicators(mesh.nodes, mesh.triangles, _tensor(0 * x, x * x / np.sqrt(2), 0 * x),
                           _tensor(1 + 0 * x, 0 * x, 0 * x))
    assert np.allclose(values["B"][inner], np.sqrt(2) / 8, rtol=1e-13, atol=0)


@pytest.mark.parametrize("change", ["rotation", "scale", "mirror"])
def test_the_indicators_do_not_depend_on_the_frame(change):
    mesh = rectangle_mesh(1.0, 1.0, 6, 5, diagonals="alternating")
    psi, tau = _fields(mesh.nodes)
    triangles = mesh.triangles
    if change == "rotation":
        t = 0.7
        Q = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
        nodes, psi2, tau2 = mesh.nodes @ Q.T, Q @ psi @ Q.T, Q @ tau @ Q.T
    elif change == "scale":
        nodes, psi2, tau2 = 3.7 * mesh.nodes, psi, 5.0 * tau
    else:
        M = np.diag([-1.0, 1.0])
        nodes, psi2, tau2 = mesh.nodes @ M, M @ psi @ M, M @ tau @ M
        triangles = triangles[:, ::-1]
    a = vr.indicators(mesh.nodes, mesh.triangles, psi, tau)
    b = vr.indicators(nodes, triangles, psi2, tau2)
    for name in vr.NAMES:
        assert np.max(np.abs(a[name] - b[name])) <= 1e-12 * np.max(np.abs(a[name])), name


def test_the_weight_lies_in_zero_one_and_held_vertices_get_zero():
    mesh = rectangle_mesh(1.0, 1.0, 4, 4)
    psi, tau = _fields(mesh.nodes)
    w = vr.weight(tau)
    assert np.all(w >= 0) and np.all(w <= 1) and np.isclose(np.max(w), 1.0)
    assert np.all(vr.weight(0 * tau) == 0)
    held = np.flatnonzero(mesh.nodes[:, 0] == 0.0)
    values = vr.indicators(mesh.nodes, mesh.triangles, psi, tau, excluded=held)
    for name in vr.NAMES:
        assert np.all(values[name][held] == 0) and np.max(values[name]) > 0, name
    full = vr.indicators(mesh.nodes, mesh.triangles, psi, tau)
    free = np.setdiff1d(np.arange(len(mesh.nodes)), held)
    assert np.array_equal(values["B_w"][free], full["B_w"][free])
