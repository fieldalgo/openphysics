# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Nonlinear B-H magnetostatics against refsol.magnetostatics_nonlinear (N1-N3).

refsol.magnetostatics_nonlinear (derived without the solver) gives the energy W, coenergy W' and
flux linkage of the cases N1-N3 of the pre-registration (openphysics-lab
notes/magnetostatics-nonlinear-2026-12-07/README.md). Here the solver's sequences (the meshes of
test_magnetostatics_nonlinear_solver.py) are judged against those values with criterion 2 (finest
relative error <= 2e-3, last two orders >= 1.8, Richardson <= 2e-4), W' as well as W, at both
saturation levels; the references of the two test files are also compared with each other.
"""
import numpy as np
import pytest

from galerkin.mesh import disk_mesh
from galerkin.magnetostatics import solve_magnetostatics
from refsol import magnetostatics_nonlinear as ref

from test_magnetostatics_nonlinear_solver import DEEP, IRON, LIGHT, MM, _graded_slab, _solenoid, field_at
from test_magnetostatics_solver import orders

CURVE = dict(initial_relative_permeability=1000.0, saturation_flux_density=1.6)


def check_sequence(values, reference):
    """Criterion 2 on one quantity: finest error <= 2e-3, last two orders >= 1.8, Richardson <= 2e-4."""
    error = np.abs(np.asarray(values) - reference)/abs(reference)
    assert error[-1] <= 2e-3, error
    assert np.all(orders(error)[-2:] >= 1.8), orders(error)
    richardson = values[-1] + (values[-1] - values[-2])/3
    assert abs(richardson - reference)/abs(reference) <= 2e-4


def test_the_curves_agree():
    B = np.array([0.0, 1e-4, 0.5, 1.5, 1.6, 2.4, 3.2, 5.0])
    point = ref.froehlich_curve(magnetic_flux_density=B, **CURVE)
    H = IRON._h(B)
    assert np.allclose(point.magnetic_field, H, rtol=1e-12, atol=0)
    assert np.allclose(point.energy_density, IRON._w(B), rtol=1e-11, atol=1e-300)
    assert np.allclose(point.coenergy_density, IRON._coenergy(B, H), rtol=1e-11, atol=1e-300)


@pytest.mark.parametrize("level", [DEEP, LIGHT])
def test_n1_slab_energy_and_coenergy(level):
    J = field_at(level)/MM
    expected = ref.slab_integrals(position=(0.0, MM, 2*MM), current_density=J, length=MM, relative_permeability=1.0,
                                  **CURVE)
    energies, coenergies = [], []
    for k in range(4):
        result = solve_magnetostatics(_graded_slab(k), relative_permeability={"air": 1.0},
                                      magnetic_material={"iron": IRON}, current_density=J,
                                      prescribed_magnetic_vector_potential={"left": 0.0})
        energies.append(result.magnetic_energy_per_depth)
        coenergies.append(result.magnetic_coenergy_per_depth)
    check_sequence(energies, expected.magnetic_energy_per_depth)
    check_sequence(coenergies, expected.magnetic_coenergy_per_depth)


@pytest.mark.parametrize("level", [DEEP, LIGHT])
def test_n2_coax_energy_coenergy_and_flux_linkage(level):
    a, b = MM, 3*MM
    current = 2*np.pi*a*field_at(level)
    expected = ref.coax_integrals(position=(a, b), current=current, relative_permeability=1.0, **CURVE)
    energies, coenergies, linkages = [], [], []
    for k in (1, 2, 4, 8):
        mesh = disk_mesh([a, b], [2*k, 4*k], 32*k, ["core", "iron"])
        result = solve_magnetostatics(mesh, relative_permeability={"core": 1.0}, magnetic_material={"iron": IRON},
                                      conductors={"core": ("core", current)},
                                      prescribed_magnetic_vector_potential={"outer": 0.0})
        energies.append(result.magnetic_energy_per_depth)
        coenergies.append(result.magnetic_coenergy_per_depth)
        linkages.append(result.flux_linkage_per_depth["core"])
    check_sequence(energies, expected.magnetic_energy_per_depth)
    check_sequence(coenergies, expected.magnetic_coenergy_per_depth)
    check_sequence(linkages, expected.flux_linkage_per_depth)


# At the light level the energy error crosses zero near level 16 (-2.0e-3, -9.9e-5, +1.1e-6, +1.9e-6, +5.8e-7 on
# levels 4..64: two O(h^2) parts of opposite sign), so an observed order of the energy means nothing below ~1e-6;
# the energy and Lambda are judged on levels 2..16 as in test_magnetostatics_nonlinear_solver.py. The coenergy,
# judged here only, is I Lambda - W and carries the flux linkage's slower approach (2.97e-3 off on levels 2..16,
# 7.4e-4 on 4..32), so it is judged on 4..32.
@pytest.mark.parametrize("level, levels, coenergy_levels", [(DEEP, (1, 2, 4, 8), (1, 2, 4, 8)),
                                                            (LIGHT, (2, 4, 8, 16), (4, 8, 16, 32))])
def test_n3_solenoid_energy_coenergy_and_flux_linkage(level, levels, coenergy_levels):
    a, b, height = 2*MM, 3*MM, 2*MM
    J = field_at(level)/(b - a)
    expected = ref.solenoid_integrals(position=(a, b), current_density=J, length=height, **CURVE)
    assert expected.current == pytest.approx(J*(b - a)*height, rel=1e-15, abs=0)
    results = {}
    for k in sorted(set(levels) | set(coenergy_levels)):
        mesh, kwargs = _solenoid(k, IRON)
        results[k] = solve_magnetostatics(mesh, conductors={"coil": ("coil", J*(b - a)*height)}, **kwargs)
    check_sequence([results[k].magnetic_energy for k in levels], expected.magnetic_energy)
    check_sequence([results[k].flux_linkage["coil"] for k in levels], expected.flux_linkage)
    check_sequence([results[k].magnetic_coenergy for k in coenergy_levels], expected.magnetic_coenergy)
