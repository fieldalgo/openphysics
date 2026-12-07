# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.magnetostatics against refsol.magnetostatics: the analytic cases P1-P3 and X2.

Pre-registered criteria 2 and 4 (openphysics-lab ``notes/magnetostatics-2026-12-07/README.md``, lab
e75605e): on a sequence of meshes whose size halves, the finest relative inductance or energy error
<= 2e-3, the last two observed orders >= 1.8 (energy, A in L2) and >= 0.9 (H1 seminorm), the
Richardson value within 2e-4; the mu_r contrast cases P1(ii), P3 and X2 (mu_r = 1000) pass the same
criterion. Material interfaces lie on mesh edges; the circles of P1 and P2 are the inscribed
polygons of galerkin.mesh.disk_mesh. The reference values come from refsol.magnetostatics, derived
independently of the solver.
"""
import numpy as np
import pytest

from galerkin.mesh import disk_mesh
from galerkin.magnetostatics import inductance_matrix, solve_magnetostatics
from refsol import magnetostatics as ref

from test_magnetostatics_solver import check_criterion_2, grid, norms

MM = 1e-3


def _gradient_from(fields, axisymmetric):
    """grad A of a refsol field: planar B = (dA/dy, -dA/dx); axisymmetric B = (-dA/dz, dA/dr + A/r)."""
    def exact(x, y):
        return fields(np.column_stack([x, y])).magnetic_vector_potential

    def gradient(x, y):
        f = fields(np.column_stack([x, y]))
        b = f.magnetic_flux_density
        if axisymmetric:
            return b[:, 1] - f.magnetic_vector_potential/x, -b[:, 0]
        return -b[:, 1], b[:, 0]
    return exact, gradient


@pytest.mark.parametrize("core", [1.0, 50.0])
def test_p1_coax_inductance_converges(core):
    a, b, current = 1*MM, 3*MM, 1.0
    reference = ref.coax_inductance_per_depth(position=(a, b), relative_permeability=(core, 1.0))
    exact, gradient = _gradient_from(lambda p: ref.coax_fields(p, position=(a, b), current=current,
                                                               relative_permeability=(core, 1.0)), False)
    values, l2, h1 = [], [], []
    for k in (1, 2, 4, 8):
        mesh = disk_mesh([a, b], [2*k, 4*k], 32*k, ["core", "gap"])
        mu_r = {"core": core, "gap": 1.0}
        L = inductance_matrix(mesh, relative_permeability=mu_r, conductors={"core": "core"},
                              prescribed_magnetic_vector_potential={"outer": 0.0})
        values.append(L[0, 0])
        result = solve_magnetostatics(mesh, relative_permeability=mu_r, conductors={"core": ("core", current)},
                                      prescribed_magnetic_vector_potential={"outer": 0.0})
        assert 2*result.magnetic_energy_per_depth == pytest.approx(L[0, 0]*current**2, rel=1e-10, abs=0)
        e = norms(mesh, result.magnetic_vector_potential, exact, gradient)
        l2.append(e[0])
        h1.append(e[1])
    check_criterion_2(values, reference, l2, h1)


def test_p2_thick_coax_with_a_gauge_converges():
    a, b, c, current = 1*MM, 3*MM, 3.5*MM, 1.0
    reference = ref.thick_coax_energy_per_depth(position=(a, b, c), current=current)
    exact, gradient = _gradient_from(lambda p: ref.thick_coax_fields(p, position=(a, b, c), current=current), False)
    energies, l2, h1 = [], [], []
    for k in (1, 2, 4, 8):
        mesh = disk_mesh([a, b, c], [2*k, 4*k, k], 32*k, ["core", "gap", "shield"])
        outer = int(mesh.boundary["outer"][0])                 # on r = c, where the reference gauge is A = 0
        result = solve_magnetostatics(mesh, relative_permeability=1.0,
                                      conductors={"go": ("core", current), "return": ("shield", -current)},
                                      reference_magnetic_vector_potential={outer: 0.0})
        energies.append(result.magnetic_energy_per_depth)
        e = norms(mesh, result.magnetic_vector_potential, exact, gradient)
        l2.append(e[0])
        h1.append(e[1])
    check_criterion_2(energies, reference, l2, h1)
    L = 2*energies[-1]/current**2
    assert L == pytest.approx(ref.thick_coax_inductance_per_depth(position=(a, b, c)), rel=2e-3, abs=0)


def test_p3_layered_slab_with_mu_r_100_converges():
    J = 1e6
    layers = dict(position=(0.0, 1*MM, 2*MM), relative_permeability=(1.0, 100.0), current_density=J)
    reference = ref.layered_slab_energy_per_depth(**layers, length=1*MM)
    exact, gradient = _gradient_from(lambda p: ref.layered_slab_fields(p, **layers), False)
    energies, l2, h1 = [], [], []
    for k in (1, 2, 4, 8):
        mesh = grid(np.linspace(0, 2*MM, 8*k + 1), np.linspace(0, 1*MM, 4*k + 1),
                    lambda x, y: (x > 1*MM).astype(int), ["air", "iron"])
        result = solve_magnetostatics(mesh, relative_permeability={"air": 1.0, "iron": 100.0}, current_density=J,
                                      prescribed_magnetic_vector_potential={"left": 0.0})
        energies.append(result.magnetic_energy_per_depth)
        e = norms(mesh, result.magnetic_vector_potential, exact, gradient)
        l2.append(e[0])
        h1.append(e[1])
    check_criterion_2(energies, reference, l2, h1)


@pytest.mark.parametrize("core, levels", [(1.0, (1, 2, 4, 8)), (1000.0, (4, 8, 16, 32))])
def test_x2_long_solenoid_converges(core, levels):
    # A mu_r = 1000 core enters the asymptotic range later: the outside A = Phi/(2 pi r) is needed to a
    # relative accuracy that the core permeability multiplies (orders 1.0, 1.6, 1.9 from levels 1-8), so
    # that case starts four levels finer; the criterion is the same.
    a, b, height, J = 2*MM, 3*MM, 2*MM, 1e6
    reference = ref.solenoid_energy(position=(a, b), current_density=J, length=height, relative_permeability=core)
    exact, gradient = _gradient_from(lambda p: ref.solenoid_fields(p, position=(a, b), current_density=J,
                                                                   relative_permeability=core), True)
    energies, l2, h1 = [], [], []
    for k in levels:
        mesh = grid(np.linspace(0, 6*MM, 12*k + 1), np.linspace(0, height, 2*k + 1),
                    lambda r, z: np.where(r < a, 0, np.where(r < b, 1, 2)), ["core", "coil", "air"])
        result = solve_magnetostatics(mesh, relative_permeability={"core": core, "coil": 1.0, "air": 1.0},
                                      conductors={"coil": ("coil", J*(b - a)*height)},
                                      coordinate_system="axisymmetric")
        energies.append(result.magnetic_energy)
        e = norms(mesh, result.magnetic_vector_potential, exact, gradient, axisymmetric=True)
        l2.append(e[0])
        h1.append(e[1])
    check_criterion_2(energies, reference, l2, h1)
    L = 2*energies[-1]/(J*(b - a)*height)**2
    assert L == pytest.approx(ref.solenoid_inductance(position=(a, b), length=height, relative_permeability=core),
                              rel=2e-3, abs=0)
