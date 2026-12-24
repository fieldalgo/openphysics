# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Harmonic response of slender piezoelectric bars beside an undamped resonance, where the rounding of the assembled
matrices moves the resonance itself.

The reference is a dense solve written here in extended precision: element matrices of the linear tetrahedron from the
nodes, with no part of the solver but the mesh.
"""
import itertools

import numpy as np
import pytest
from scipy.constants import epsilon_0

from galerkin import piezoelectric3d
from galerkin.mesh3d import box_mesh
from galerkin.piezoelectric3d import solve_piezoelectric_harmonic_3d

EXTENDED = np.longdouble
pytestmark = pytest.mark.skipif(np.finfo(EXTENDED).eps > 1e-18, reason="needs 80-bit extended precision")
STIFFNESS = np.zeros((6, 6))
STIFFNESS[:3, :3] = [[12.03e10, 7.52e10, 7.51e10], [7.52e10, 12.03e10, 7.51e10], [7.51e10, 7.51e10, 11.09e10]]
STIFFNESS[3:, 3:] = np.diag([2.11e10, 2.11e10, 2.26e10])
COUPLING = np.zeros((3, 6))
COUPLING[2, :3], COUPLING[0, 4], COUPLING[1, 3] = [-5.35, -5.35, 15.78], 12.29, 12.29
PERMITTIVITY, DENSITY = np.diag([919.1, 919.1, 826.6]), 7750.0
CELLS = 10


def lu_solver(matrix):
    a, n = matrix.copy(), len(matrix)
    order = np.arange(n)
    for k in range(n - 1):
        i = k + int(np.argmax(np.abs(a[k:, k])))
        a[[k, i]], order[[k, i]] = a[[i, k]], order[[i, k]]
        a[k + 1:, k] /= a[k, k]
        a[k + 1:, k + 1:] -= np.outer(a[k + 1:, k], a[k, k + 1:])

    def solve(rhs):
        x = rhs[order].copy()
        for k in range(1, n):
            x[k] -= a[k, :k] @ x[:k]
        for k in range(n - 1, -1, -1):
            x[k] = (x[k] - a[k, k + 1:] @ x[k + 1:]) / a[k, k]
        return x
    return solve


class Bar:
    """A bar 1 m long, clamped at x = 0, 0 V below and 1 V above, pulled at its end; unknowns (u at 3 n + c, then phi)."""

    def __init__(self, ratio):
        from galerkin.piezoelectric3d import _problem
        self.mesh = mesh = box_mesh(1.0, 1 / ratio, 1 / ratio, CELLS, 1, 1)
        self.inputs = dict(elasticity_tensor=STIFFNESS, piezoelectric_stress_coefficient=COUPLING,
                           relative_permittivity=PERMITTIVITY, mass_density=DENSITY,
                           electrodes={"low": ("z0", 0.0), "high": ("z1", 1.0)},
                           prescribed_displacement={"x0": (0.0, 0.0, 0.0)}, traction={"x1": (100.0, 0.0, 100.0 / ratio)})
        static = {k: v for k, v in self.inputs.items() if k != "mass_density"}
        load = _problem(mesh, prescribed_electric_potential=None, surface_charge_density=None, body_force_density=None,
                        free_charge_density=None, element_order=1, supports_required=False, **static).load_u
        n = self.n = mesh.num_nodes
        self.stiffness, self.mass = (np.zeros((4 * n, 4 * n), dtype=EXTENDED) for _ in range(2))
        c, e = STIFFNESS.astype(EXTENDED), COUPLING.astype(EXTENDED)
        eps = PERMITTIVITY.astype(EXTENDED) * EXTENDED(epsilon_0)
        for tet in mesh.tets:
            x = mesh.nodes[tet].astype(EXTENDED)
            a, b, d = x[1:] - x[0]
            det = a @ np.cross(b, d)
            g = np.array([np.cross(b, d), np.cross(d, a), np.cross(a, b)]) / det
            g = np.vstack([-g.sum(axis=0), g])
            strain = np.zeros((6, 12), dtype=EXTENDED)
            for i, (gx, gy, gz) in enumerate(g):
                strain[:, 3 * i:3 * i + 3] = [[gx, 0, 0], [0, gy, 0], [0, 0, gz], [0, gz, gy], [gz, 0, gx], [gy, gx, 0]]
            field = np.zeros((3, 4), dtype=EXTENDED) + g.T
            rows = np.concatenate([(3 * tet[:, None] + np.arange(3)).ravel(), 3 * n + tet])
            both = np.zeros((9, 16), dtype=EXTENDED)
            both[:6, :12], both[6:, 12:] = strain, field
            law = np.block([[c, e.T], [e, -eps]])
            volume = abs(det) / 6
            self.stiffness[np.ix_(rows, rows)] += volume * both.T @ law @ both
            for (i, p), (j, q) in itertools.product(enumerate(tet), repeat=2):
                for k in range(3):
                    self.mass[3 * p + k, 3 * q + k] += EXTENDED(DENSITY) * volume * (1 + (i == j)) / 20
        z, top = mesh.nodes[:, 2], mesh.nodes[:, 2].max()
        known = np.zeros(4 * n, dtype=bool)
        known[:3 * n] = np.repeat(mesh.nodes[:, 0] == 0, 3)
        known[3 * n:] = True                                              # every node lies on one of the electrodes
        self.free = np.flatnonzero(~known)
        self.start = np.zeros(4 * n, dtype=EXTENDED)
        self.start[3 * n:] = z == top
        self.load = np.zeros(4 * n, dtype=EXTENDED)
        self.load[:3 * n] = load.reshape(3, n).T.ravel()

    def resonance(self):
        k, m = (a[np.ix_(self.free, self.free)] for a in (self.stiffness, self.mass))
        solve, x = lu_solver(k), np.random.default_rng(0).normal(size=(2, len(self.free))).astype(EXTENDED)
        for _ in range(60):
            x = np.array([solve(m @ v) for v in x])
            x[1] -= x[0] * (x[0] @ m @ x[1]) / (x[0] @ m @ x[0])
            x = x / np.abs(x).max(axis=1)[:, None]
        value = x[0] @ k @ x[0] / (x[0] @ m @ x[0])
        for _ in range(3):
            v = lu_solver(k - value * (1 - EXTENDED(1e-6)) * m)(m @ x[0])
            x[0] = v / np.abs(v).max()
            value = x[0] @ k @ x[0] / (x[0] @ m @ x[0])
        return float(np.sqrt(value) / (2 * np.pi))

    def solve(self, frequency):
        operator = self.stiffness - EXTENDED(2 * np.pi * frequency) ** 2 * self.mass
        x = self.start.copy()
        x[self.free] = lu_solver(operator[np.ix_(self.free, self.free)])((self.load - operator @ x)[self.free])
        charge = -(operator @ x)[3 * self.n:]
        return x[:3 * self.n].reshape(-1, 3), charge[self.start[3 * self.n:] == 1]


@pytest.mark.parametrize("ratio", [100, 300])
def test_the_response_beside_an_undamped_resonance_is_right(ratio):
    bar = Bar(ratio)
    first = bar.resonance()
    for distance in (-1e-4, 1e-5, -1e-6):
        frequency = first * (1 + distance)
        result = solve_piezoelectric_harmonic_3d(bar.mesh, frequency=[frequency], **bar.inputs)
        displacement, charge = bar.solve(frequency)
        assert np.abs(result.displacement[0] - displacement).max() <= 1e-6 * np.abs(displacement).max()
        # the parts of the charge nearly cancel at some frequencies
        assert abs(result.charge["high"][0] - charge.sum()) <= 1e-6 * np.abs(charge).sum()


def test_a_right_solution_is_returned_as_solved(monkeypatch):
    bar = Bar(10)
    result = solve_piezoelectric_harmonic_3d(bar.mesh, frequency=[1.0, 50.0], mechanical_loss_factor=0.02, **bar.inputs)
    monkeypatch.setattr(piezoelectric3d, "corrected", lambda y, *a: (y, 0.0))
    plain = solve_piezoelectric_harmonic_3d(bar.mesh, frequency=[1.0, 50.0], mechanical_loss_factor=0.02, **bar.inputs)
    for name in ("displacement", "electric_potential", "reaction_force"):
        assert np.array_equal(getattr(result, name), getattr(plain, name))
    assert np.array_equal(result.charge["high"], plain.charge["high"])


@pytest.mark.parametrize("order", [1, 2])
def test_the_element_forces_are_those_of_the_assembled_matrices(order):
    from galerkin.piezoelectric3d import _problem
    mesh = box_mesh(1.0, 0.8, 0.7, 2, 2, 2)
    static = {k: v for k, v in Bar(10).inputs.items() if k != "mass_density"}
    problem = _problem(mesh, prescribed_electric_potential=None, surface_charge_density=None, body_force_density=None,
                       free_charge_density=None, element_order=order, supports_required=False, **static)
    random = np.random.default_rng(1)
    u, phi = random.normal(size=3 * problem.n) * 1e-9, random.normal(size=problem.n)
    eta, delta = random.uniform(0, 0.1, (2, mesh.num_tets))
    k, m = problem.loss_matrices(eta, delta)
    for losses, stiffness, permittivity in (((None, None), problem.K, problem.M), ((eta, delta), problem.K - 1j * k, problem.M + 1j * m)):
        forces, charges, _ = problem.element_forces(u, phi, *losses)
        expected = stiffness @ u + problem.G @ phi, problem.G.T @ u - permittivity @ phi
        for found, wanted in zip((forces, charges), expected):
            assert np.abs(found - wanted).max() <= 1e-12 * np.abs(wanted).max()


def test_a_frequency_that_cannot_be_resolved_is_refused():
    bar = Bar(1000)
    with pytest.raises(ValueError, match="is singular at .* to double precision"):
        solve_piezoelectric_harmonic_3d(bar.mesh, frequency=[bar.resonance() * (1 + 1e-12)], **bar.inputs)


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("cells", [(3, 3, 3), (12, 1, 1)])
def test_a_field_that_is_zero_but_for_rounding_is_no_resonance(order, cells):
    # Uniaxial stress between two shorted electrodes: no potential. A clamped block with 1 V: no displacement.
    size = 0.01
    mesh = box_mesh(cells[0] / cells[1] * size, size, size, *cells)
    material = {k: v for k, v in Bar(10).inputs.items() if k in ("elasticity_tensor", "piezoelectric_stress_coefficient",
                                                                "relative_permittivity", "mass_density")} | {"element_order": order}
    rollers = {"x0": (0.0, None, None), "y0": (None, 0.0, None), "z0": (None, None, 0.0)}
    shorted = solve_piezoelectric_harmonic_3d(
        mesh, frequency=[0.0, 1e-3, 1.0, 100.0], electrodes={"low": ("z0", 0.0), "high": ("z1", 0.0)},
        prescribed_displacement=rollers, traction={"x1": (1e6, 0.0, 0.0)}, **material)
    stretch = shorted.displacement[:3, :, 0].real.max(axis=1)                 # at 100 Hz inertia adds 1e-4 to it
    assert stretch == pytest.approx(np.full(3, np.linalg.inv(STIFFNESS)[0, 0] * 1e6 * cells[0] / cells[1] * size), rel=1e-5)
    assert np.abs(shorted.electric_potential[:3]).max() <= 1e-6
    if cells[1] == 1:                                                         # clamped all round it has no unknown
        return
    walls = {tag: (0.0, 0.0, 0.0) for tag in ("x0", "x1", "y0", "y1", "z0", "z1")}
    clamped = solve_piezoelectric_harmonic_3d(mesh, frequency=[0.0, 1.0, 100.0], prescribed_displacement=walls,
                                              electrodes={"low": ("z0", 0.0), "high": ("z1", 1.0)}, **material)
    assert np.abs(clamped.displacement).max() <= 1e-20
    if order == 2:
        middle = np.isclose(clamped.dof_coordinates[:, 2], size / 2)
        assert not middle.any() or np.abs(clamped.electric_potential[:, middle] - 0.5).max() <= 1e-9
