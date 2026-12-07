# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.eddy_current_axisymmetric: discrete identities and the 0 Hz limit (work in progress).

The pre-registered reference cases (infinite cylinder, coil over plate, manufactured solution,
independent forms) are added once their criteria are approved.
"""
import numpy as np
import pytest

import eddy_current_cases as cases
from galerkin.eddy_current_axisymmetric import coil_impedance_matrix, solve_axisymmetric_eddy_current
from galerkin.magnetostatics import inductance_matrix
from galerkin.mesh import Mesh


def _coil_over_plate():
    xs, zs = np.linspace(0, 10e-3, 41), np.linspace(-5e-3, 8e-3, 53)

    def region_of(r, z):
        out = np.full(r.shape, 2)
        out[(r > 2e-3) & (r < 4e-3) & (z > 0.5e-3) & (z < 2.5e-3)] = 0
        out[(z < 0) & (z > -1e-3)] = 1
        return out

    nodes, triangles, regions = cases.tensor_mesh(xs, zs, region_of)
    box = np.flatnonzero((nodes[:, 0] == xs[-1]) | (nodes[:, 1] == zs[0]) | (nodes[:, 1] == zs[-1]))
    mesh = Mesh(nodes, triangles, {"box": box}, None, regions, ["coil", "plate", "air"])
    return mesh, dict(electrical_conductivity={"coil": 0.0, "plate": 3.5e7, "air": 0.0}, coils={"c": ("coil", 100)},
                      prescribed_magnetic_vector_potential={"box": 0.0})


def test_zero_frequency_is_the_magnetostatic_inductance_times_turns_squared():
    mesh, arguments = _coil_over_plate()
    z = coil_impedance_matrix(mesh, frequency=0.0, **arguments)
    static = inductance_matrix(mesh, relative_permeability=1.0, conductors={"c": "coil"},
                               prescribed_magnetic_vector_potential={"box": 0.0}, coordinate_system="axisymmetric")
    assert abs(z.inductance[0, 0, 0] - 100 ** 2 * static[0, 0]) <= 1e-10 * 100 ** 2 * static[0, 0]
    assert z.resistance[0, 0, 0] == 0


@pytest.mark.parametrize("frequency", [1e3, 1e4])
def test_loss_and_energy_equal_the_impedance_forms(frequency):
    mesh, arguments = _coil_over_plate()
    i = np.array([0.3 + 0.2j])
    z = coil_impedance_matrix(mesh, frequency=frequency, **arguments)
    result = solve_axisymmetric_eddy_current(mesh, frequency=frequency, current={"c": i[0]}, **arguments)
    loss = 0.5 * np.real(np.conj(i) @ z.impedance[0] @ i)
    energy = 0.25 * np.real(np.conj(i) @ z.inductance[0] @ i)
    assert abs(result.joule_power - loss) <= 1e-10 * loss
    assert abs(result.magnetic_energy - energy) <= 1e-10 * energy
    assert z.impedance[0, 0, 0].imag < 0 < z.resistance[0, 0, 0]
