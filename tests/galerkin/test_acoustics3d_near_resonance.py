# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The pressure in a long duct beside an undamped resonance, where the rounding of the assembled stiffness moves the
resonance itself.

The reference is a dense solve written here in extended precision from the nodes of the linear tetrahedra.
"""
import numpy as np
import pytest

from galerkin import acoustics3d
from galerkin.acoustics3d import PMLBox, solve_acoustic_pressure_3d
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

EXTENDED = np.longdouble
DENSITY, SPEED, CELLS = 1.2, 343.0, 12


def solve(matrix, rhs):
    a = np.column_stack([matrix, rhs])
    n = len(a)
    for k in range(n):
        i = k + int(np.argmax(np.abs(a[k:, k])))
        a[[k, i]] = a[[i, k]]
        a[k + 1:] -= np.outer(a[k + 1:, k] / a[k, k], a[k])
    x = np.zeros(n, dtype=EXTENDED)
    for k in range(n - 1, -1, -1):
        x[k] = (a[k, n] - a[k, k + 1:n] @ x[k + 1:]) / a[k, k]
    return x


class Duct:
    """A duct 1 m long and 1/ratio wide, 1 Pa at x = 0 and rigid elsewhere."""

    def __init__(self, ratio):
        self.mesh = box_mesh(1.0, 1 / ratio, 1 / ratio, CELLS, 1, 1)
        n = self.mesh.num_nodes
        self.stiffness, self.mass = (np.zeros((n, n), dtype=EXTENDED) for _ in range(2))
        for tet in self.mesh.tets:
            x = self.mesh.nodes[tet].astype(EXTENDED)
            a, b, c = x[1:] - x[0]
            det = a @ np.cross(b, c)
            g = np.array([np.cross(b, c), np.cross(c, a), np.cross(a, b)]) / det
            g = np.vstack([-g.sum(axis=0), g])
            volume = abs(det) / 6
            self.stiffness[np.ix_(tet, tet)] += volume / EXTENDED(DENSITY) * (g @ g.T)
            self.mass[np.ix_(tet, tet)] += volume / (EXTENDED(DENSITY) * EXTENDED(SPEED) ** 2) / 20 * (np.ones((4, 4)) + np.eye(4))
        self.free = np.flatnonzero(self.mesh.nodes[:, 0] > 0)
        self.held = np.where(self.mesh.nodes[:, 0] == 0, EXTENDED(1), EXTENDED(0))

    def pressure(self, frequency):
        operator = self.stiffness - EXTENDED(2 * np.pi * frequency) ** 2 * self.mass
        p = self.held.copy()
        p[self.free] = solve(operator[np.ix_(self.free, self.free)], -(operator @ p)[self.free])
        return p

    def resonance(self):
        k, m = (a[np.ix_(self.free, self.free)] for a in (self.stiffness, self.mass))
        x = np.sin(np.pi / 2 * self.mesh.nodes[self.free, 0]).astype(EXTENDED)
        value = x @ k @ x / (x @ m @ x)
        for _ in range(4):
            x = solve(k - value * (1 - EXTENDED(1e-4)) * m, m @ x)
            x = x / np.abs(x).max()
            value = x @ k @ x / (x @ m @ x)
        return float(np.sqrt(value) / (2 * np.pi))


@pytest.mark.skipif(np.finfo(EXTENDED).eps > 1e-18, reason="needs 80-bit extended precision")
@pytest.mark.parametrize("ratio", [300, 1000])
def test_the_pressure_beside_a_resonance_is_right(ratio):
    duct = Duct(ratio)
    first = duct.resonance()
    for distance in (-1e-5, 1e-6, -1e-7):
        frequency = first * (1 + distance)
        found = solve_acoustic_pressure_3d(duct.mesh, frequency=frequency, mass_density=DENSITY, speed_of_sound=SPEED,
                                           prescribed_acoustic_pressure={"x0": 1.0}).acoustic_pressure
        expected = duct.pressure(frequency)
        assert np.abs(found - expected).max() <= 1e-6 * np.abs(expected).max()


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("extra", [{}, {"specific_acoustic_impedance": {"x1": 400.0 + 100.0j}},
                                   {"pml": PMLBox(lower_corner_position=(0.0, 0.0, 0.0), upper_corner_position=(0.75, 0.3, 0.3),
                                                  pml_thickness={"x1": 0.25}, pml_absorption_rate={"x1": 3000.0})}])
def test_a_right_solution_is_returned_as_solved(order, extra, monkeypatch):
    mesh = box_mesh(1.0, 0.3, 0.3, 8, 3, 3)
    mesh = mesh if order == 1 else QuadraticMesh3D(mesh)
    inputs = dict(frequency=120.0, mass_density=DENSITY, speed_of_sound=SPEED, prescribed_acoustic_pressure={"x0": 1.0}, **extra)
    pressure = solve_acoustic_pressure_3d(mesh, **inputs).acoustic_pressure
    monkeypatch.setattr(acoustics3d, "_corrected_pressure", lambda solved, *a: (solved, 0.0))
    assert np.array_equal(pressure, solve_acoustic_pressure_3d(mesh, **inputs).acoustic_pressure)


def test_the_differences_are_the_product_with_the_matrix():
    from galerkin.acoustics3d import _Differences, _matrices, _space
    linear, quad, _ = _space(QuadraticMesh3D(box_mesh(1.0, 0.8, 0.7, 2, 2, 2)))
    stiffness, _mass = _matrices(linear, quad, np.full(linear.num_tets, DENSITY), np.full(linear.num_tets, SPEED))
    random = np.random.default_rng(0)
    p = random.normal(size=quad.num_nodes) + 1j * random.normal(size=quad.num_nodes)
    expected = stiffness @ p
    assert np.abs(_Differences(stiffness)(p) - expected).max() <= 1e-13 * np.abs(expected).max()


def test_a_frequency_that_cannot_be_resolved_is_refused():
    duct = Duct(1000)
    with pytest.raises(ValueError, match="singular acoustic system"):
        solve_acoustic_pressure_3d(duct.mesh, frequency=duct.resonance() * (1 + 1e-14), mass_density=DENSITY,
                                   speed_of_sound=SPEED, prescribed_acoustic_pressure={"x0": 1.0})
