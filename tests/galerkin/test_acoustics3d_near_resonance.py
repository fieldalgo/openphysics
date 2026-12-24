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
from galerkin.mesh3d import Mesh3D, box_mesh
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
    """A duct 1 m long and 1/ratio wide, 1 Pa at its start and rigid elsewhere; askew: turned out of the axes."""

    def __init__(self, ratio, askew=False):
        self.mesh = box_mesh(1.0, 1 / ratio, 1 / ratio, CELLS, 1, 1)
        along = self.mesh.nodes[:, 0]
        if askew:
            turn = np.linalg.qr(np.random.default_rng(5).normal(size=(3, 3)))[0]
            turn[:, 0] *= np.sign(np.linalg.det(turn))
            self.mesh = Mesh3D(self.mesh.nodes @ turn.T + [0.3, -0.2, 0.1], self.mesh.tets, tagged_faces=self.mesh.tagged_faces)
        n = self.mesh.num_nodes
        self.stiffness, self.mass = (np.zeros((n, n), dtype=EXTENDED) for _ in range(2))
        self.elements = []
        for tet in self.mesh.tets:
            x = self.mesh.nodes[tet].astype(EXTENDED)
            a, b, c = x[1:] - x[0]
            det = a @ np.cross(b, c)
            g = np.array([np.cross(b, c), np.cross(c, a), np.cross(a, b)]) / det
            g = np.vstack([-g.sum(axis=0), g])
            volume = abs(det) / 6
            self.elements.append((tet, volume / EXTENDED(DENSITY) * g, g))
            self.stiffness[np.ix_(tet, tet)] += volume / EXTENDED(DENSITY) * (g @ g.T)
            self.mass[np.ix_(tet, tet)] += volume / (EXTENDED(DENSITY) * EXTENDED(SPEED) ** 2) / 20 * (np.ones((4, 4)) + np.eye(4))
        self.along = along
        self.free = np.flatnonzero(along > 0)
        self.held = np.where(along == 0, EXTENDED(1), EXTENDED(0))

    def pressure(self, frequency):
        operator = self.stiffness - EXTENDED(2 * np.pi * frequency) ** 2 * self.mass
        p = self.held.copy()
        p[self.free] = solve(operator[np.ix_(self.free, self.free)], -(operator @ p)[self.free])
        for _ in range(4):               # the assembled matrix is not exact enough in extended precision either
            left = -EXTENDED(2 * np.pi * frequency) ** 2 * (self.mass @ p) + self.forces(p)
            p[self.free] -= solve(operator[np.ix_(self.free, self.free)], left[self.free])
        return p

    def forces(self, p):
        """The stiffness times p, from the gradients of the pressure differences in each element."""
        out = np.zeros(len(p), dtype=EXTENDED)
        for tet, weighted, g in self.elements:
            out[tet] += weighted @ (g.T @ (p[tet] - p[tet[0]]))
        return out

    def resonance(self):
        k, m = (a[np.ix_(self.free, self.free)] for a in (self.stiffness, self.mass))
        x = np.sin(np.pi / 2 * self.along[self.free]).astype(EXTENDED)
        value = x @ k @ x / (x @ m @ x)
        for _ in range(4):
            x = solve(k - value * (1 - EXTENDED(1e-4)) * m, m @ x)
            x = x / np.abs(x).max()
            full = np.zeros(len(self.along), dtype=EXTENDED)
            full[self.free] = x
            value = x @ self.forces(full)[self.free] / (x @ m @ x)
        return float(np.sqrt(value) / (2 * np.pi))


@pytest.mark.skipif(np.finfo(EXTENDED).eps > 1e-18, reason="needs 80-bit extended precision")
@pytest.mark.parametrize("ratio, askew", [(300, False), (1000, False), (1000, True), (3000, True)])
def test_the_pressure_beside_a_resonance_is_right(ratio, askew, monkeypatch):
    kept, original = [], acoustics3d._corrected_pressure

    def corrected(*arguments):
        kept.append(original(*arguments)[1])
        return original(*arguments)
    monkeypatch.setattr(acoustics3d, "_corrected_pressure", corrected)
    duct = Duct(ratio, askew)
    first = duct.resonance()
    for distance in (-1e-5, 1e-6, -1e-7):
        frequency = first * (1 + distance)
        found = solve_acoustic_pressure_3d(duct.mesh, frequency=frequency, mass_density=DENSITY, speed_of_sound=SPEED,
                                           prescribed_acoustic_pressure={"x0": 1.0}).acoustic_pressure
        expected = duct.pressure(frequency)
        error = np.abs(found - expected).max() / np.abs(expected).max()
        assert error <= 1e-6 and (kept[-1] == 0 or error <= 10 * kept[-1])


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


@pytest.mark.parametrize("order", [1, 2])
def test_both_products_are_those_of_the_matrix(order):
    from galerkin.acoustics3d import _Differences, _Gradients, _matrices, _space
    mesh = box_mesh(1.0, 0.8, 0.7, 2, 2, 2)
    linear, quad, _ = _space(mesh if order == 1 else QuadraticMesh3D(mesh))
    random = np.random.default_rng(0)
    density = random.uniform(1.0, 5.0, linear.num_tets)
    stiffness, _mass = _matrices(linear, quad, density, np.full(linear.num_tets, SPEED))
    n = stiffness.shape[0]
    p = random.normal(size=n) + 1j * random.normal(size=n)
    expected = stiffness @ p
    for product in (_Differences(stiffness), _Gradients(linear, quad, 1 / density)):
        assert np.abs(product(p) - expected).max() <= 1e-13 * np.abs(expected).max()
        assert product.cancellation(p) >= 1


@pytest.mark.parametrize("order", [1, 2])
def test_the_products_know_the_density_in_an_absorber(order, monkeypatch):
    """With the gas density in the foam the correction would ask for more, and change a right answer."""
    from galerkin.porous_acoustics import DelanyBazleyMiki
    mesh = box_mesh(1.0, 0.3, 0.3, 8, 3, 3)
    foam = (mesh.nodes[mesh.tets].mean(axis=1)[:, 0] > 0.6).astype(int)
    mesh = Mesh3D(mesh.nodes, mesh.tets, tagged_faces=mesh.tagged_faces, regions=foam, region_names=["air", "foam"])
    mesh = mesh if order == 1 else QuadraticMesh3D(mesh)
    inputs = dict(frequency=120.0, mass_density=DENSITY, speed_of_sound=SPEED, prescribed_acoustic_pressure={"x0": 1.0},
                  porous_regions={"foam": DelanyBazleyMiki(airflow_resistivity=1e4)})
    pressure = solve_acoustic_pressure_3d(mesh, **inputs).acoustic_pressure
    monkeypatch.setattr(acoustics3d, "_corrected_pressure", lambda solved, *a: (solved, 0.0))
    assert np.array_equal(pressure, solve_acoustic_pressure_3d(mesh, **inputs).acoustic_pressure)


def test_the_refusal_far_below_every_resonance_does_not_blame_one(monkeypatch):
    monkeypatch.setattr(acoustics3d, "_corrected_pressure", lambda solved, *a: (solved, 1e-4))
    mesh = box_mesh(1.0, 1e-3, 1e-3, 12, 1, 1)
    layer = PMLBox(lower_corner_position=(0.0, 0.0, 0.0), upper_corner_position=(0.75, 1e-3, 1e-3), pml_thickness={"x1": 0.25},
                   pml_absorption_rate={"x1": 3000.0})
    inputs = dict(mass_density=DENSITY, speed_of_sound=SPEED, prescribed_acoustic_pressure={"x0": 1.0})
    with pytest.raises(ValueError, match="the wavelength is 343 times the length of this long, thin mesh"):
        solve_acoustic_pressure_3d(mesh, frequency=1.0, pml=layer, **inputs)
    for more in (dict(frequency=343.0, pml=layer), dict(frequency=1.0)):
        with pytest.raises(ValueError, match="too close to a resonance of the cavity"):
            solve_acoustic_pressure_3d(mesh, **more, **inputs)


def test_a_frequency_that_cannot_be_resolved_is_refused():
    duct = Duct(1000)
    with pytest.raises(ValueError, match="singular acoustic system"):
        solve_acoustic_pressure_3d(duct.mesh, frequency=duct.resonance() * (1 + 1e-14), mass_density=DENSITY,
                                   speed_of_sound=SPEED, prescribed_acoustic_pressure={"x0": 1.0})
