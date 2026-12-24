# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The magnetic energy and the inductance of planar eddy currents where a constant is much the largest part of the potential.
A constant has no field, but ``A^T K A`` and ``Im Z / omega`` kept its rounding: -7 times the value for two 1.7 um traces at 50 Hz."""
import numpy as np
import pytest
from scipy.constants import mu_0

import circuit_eddy_cases as cases
from galerkin import eddy_current
from galerkin.circuit_eddy_current import CircuitInterruptionError, FieldBranch, Resistor, Switch, VoltageSource
from galerkin.eddy_current import impedance_matrix, solve_eddy_current
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.transient_eddy_current import solve_transient_eddy_current

WIDTH, SIGMA = 1e-5, 5.8e7
WALLS = ("left", "right", "top", "bottom")


def _traces(shift=0.0):
    """Two copper traces, go and return, of 4 by 4 cells in a box of 24 by 12."""
    m = rectangle_mesh(WIDTH, WIDTH/2, 24, 12)
    i, j = np.floor(m.nodes[m.triangles].mean(axis=1)/(WIDTH/24)).astype(int).T
    row = (j >= 4) & (j < 8)
    regions = np.where(row & (i >= 4) & (i < 8), 1, np.where(row & (i >= 16) & (i < 20), 2, 0))
    return Mesh(m.nodes + shift, m.triangles, m.boundary, m.boundary_edges, regions, ["air", "go", "back"])


SETUP = dict(electrical_conductivity={"air": 0.0, "go": SIGMA, "back": SIGMA}, conductors={"go": "go", "back": "back"})


def _from_flux_density(r, mesh):
    p = mesh.nodes[mesh.triangles]
    u, v = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    area = np.abs(u[:, 0]*v[:, 1] - u[:, 1]*v[:, 0])/2
    return np.sum(np.abs(r.magnetic_flux_density)**2*area[:, None], axis=(-2, -1))/(2*mu_0)


@pytest.mark.parametrize("order", [1, 2])
def test_the_energy_with_a_return_conductor_is_that_of_the_inductance(order):
    mesh = _traces()
    for frequency in (1e6, 1e3, 50.0):
        extra = dict(SETUP, frequency=frequency, ground="back", element_order=order)
        r = solve_eddy_current(mesh, current={"go": 2.0}, **extra)
        inductance = impedance_matrix(mesh, **extra).inductance_per_length[0, 0, 0]
        assert r.magnetic_energy_per_depth == pytest.approx(inductance*2.0**2/4, rel=1e-6)
        if order == 1:
            assert r.magnetic_energy_per_depth == pytest.approx(_from_flux_density(r, mesh)/2, rel=1e-9)


def test_the_inductance_with_a_return_conductor_does_not_depend_on_a_low_frequency():
    """Far below the skin effect L is that of direct current, which is solved without the constant."""
    direct, *low = impedance_matrix(_traces(), frequency=[0.0, 1.0, 50.0, 1e3], ground="back", **SETUP).inductance_per_length
    for found in low:
        assert found == pytest.approx(direct, rel=1e-6)
    z = impedance_matrix(_traces(), frequency=50.0, ground="back", **SETUP)
    assert z.impedance_per_length[0].imag == pytest.approx(-2*np.pi*50.0*direct, rel=1e-6)


def test_the_energy_of_an_applied_field_does_not_depend_on_the_origin():
    near, far = (solve_eddy_current(_traces(shift), frequency=1e9, current={}, applied_magnetic_flux_density=(1.0, 0.5),
                                    prescribed_magnetic_vector_potential=dict.fromkeys(WALLS, 0.0), **SETUP)
                 .magnetic_energy_per_depth for shift in (0.0, 2.0**20*WIDTH))
    assert far == pytest.approx(near, rel=1e-6)


def _pulse(constant):
    return solve_transient_eddy_current(
        _traces(), time=np.linspace(0, 1e-8, 4), current={"go": 1.0, "back": -1.0},
        prescribed_magnetic_vector_potential=dict.fromkeys(WALLS, constant), **SETUP)


def test_a_constant_on_the_flux_walls_adds_no_energy():
    """The constant jumps in the first step, so the traces see its field then; the energy is always that of B."""
    r = _pulse(10.0)
    assert r.magnetic_energy_per_depth[1:] == pytest.approx(_from_flux_density(r, _traces())[1:], rel=1e-6)
    assert np.all(r.magnetic_energy_per_depth >= 0)


def _cut(constant, monkeypatch):
    """A solenoid without metal, its current cut in the sixth step; the constant acts on it as one more jump of the source."""
    monkeypatch.setattr(cases, "WALL", {"left": constant})
    return cases.solenoid(8, [VoltageSource("v", "a", "0", electric_potential=1.0), Resistor("r", "a", "b", resistance=1.0),
                              Switch("s", "b", "c", resistance=1e-3, blocking_resistance=1e7, closed=True, time=(5e-3,)),
                              FieldBranch("w", "c", "0")], np.linspace(0, 1e-2, 11))


@pytest.mark.parametrize("constant", [0.0, 1e4])
def test_the_interruption_rule_does_not_see_the_constant(constant, monkeypatch):
    with pytest.raises(CircuitInterruptionError):
        _cut(constant, monkeypatch)


def test_the_assembled_form_is_caught(monkeypatch):
    def assembled(problem, a):
        return 0.5*np.sum(a*(problem.stiffness @ a.T).T, axis=-1)
    monkeypatch.setattr(eddy_current, "field_energy", assembled)
    with pytest.raises(AssertionError):
        test_the_energy_of_an_applied_field_does_not_depend_on_the_origin()
    with pytest.raises(AssertionError):
        test_a_constant_on_the_flux_walls_adds_no_energy()


def test_the_constant_in_the_solve_is_caught(monkeypatch):
    """The constant of A and what it does to E put back before L, B and the energy are taken."""
    without = eddy_current.Problem._loops

    def loops(self, omega, operator):
        a, e = without(self, omega, operator)
        return self.with_constant(omega, a, e)
    monkeypatch.setattr(eddy_current.Problem, "_loops", loops)
    with pytest.raises(AssertionError):
        test_the_inductance_with_a_return_conductor_does_not_depend_on_a_low_frequency()
