# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``CyclicModes3DResult.nodal_diameters`` against the closed form of a ring in plane strain, whose modes have one order each: a harmonic index
holds the orders n, N - n, N + n and so on, and the frequency tells which one a mode must have (gate K6, registered on 2026-12-24)."""
import cyclic_cases as C
import numpy as np
import pytest

from galerkin.cyclic_symmetry3d import CoriolisWarning, solve_cyclic_modes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D

UNIT = dict(youngs_modulus=1.0, poisson_ratio=0.3, mass_density=1.0)


@pytest.mark.parametrize("count, angular, indices", [(3, 16, [0, 1]), pytest.param(5, 10, [0, 1, 2], marks=pytest.mark.slow), (48, 2, [0, 1, 7, 24])])
def test_k6_the_order_of_a_ring_in_plane_strain(count, angular, indices):
    inner, highest = 0.6, 4.5
    held = [order for order in range(max(24, count + 1)) if any((order - n) % count == 0 or (order + n) % count == 0 for n in indices)]
    table = [(w, order) for order in held for w in C.plane_strain_frequencies(order, inner, highest)]
    wheel = C.Wheel(count, np.linspace(inner, 1, 5), angular, [0, 0.1])
    mesh = QuadraticMesh3D(wheel.sector)
    result = solve_cyclic_modes_3d(mesh, **wheel.geometry, **UNIT, harmonic_indices=indices, mode_count=6,
                                   prescribed_displacement={(n, 2): 0.0 for n in range(mesh.num_nodes)})
    diameters, share = result.nodal_diameters()
    judged = set()
    for row, n in enumerate(indices):
        for mode in range(result.rigid_mode_count[row], 6):
            omega = 2 * np.pi * result.frequency[row, mode]
            if omega < 0.97 * highest:
                error, order = min((abs(omega / w - 1), m) for w, m in table if (m - n) % count == 0 or (m + n) % count == 0)
                assert diameters[row, mode] == order and share[row, mode] >= 0.95 and error < 0.01, (n, mode, order, error)
                judged.add(order)
    assert max(judged) > (count // 2 if count < 9 else 6)


def test_an_in_plane_mode_is_judged_by_radial_and_circumferential_motion():
    """x and y of a mode with two diameters hold one and three periods: a series of x would say 1 or 3."""
    wheel = C.Wheel(6, [0.6, 0.8, 1.0], 6, [0, 0.1])
    mesh = QuadraticMesh3D(wheel.sector)
    result = solve_cyclic_modes_3d(mesh, **wheel.geometry, **UNIT, harmonic_indices=[2], mode_count=1,
                                   prescribed_displacement={(n, 2): 0.0 for n in range(mesh.num_nodes)})
    diameters, share = result.nodal_diameters()
    assert diameters[0, 0] == 2 and share[0, 0] > 0.999


def test_the_two_waves_of_n_and_of_n_minus_index():
    """The first ``coriolis_shift`` belongs to the wave whose phase runs with the axis from sector to sector: two diameters are index 2 of twelve
    sectors and run with it, but index 1 of three sectors, and run against it."""
    shift = {}
    for count, index in ((3, 1), (12, 2)):
        wheel = C.Wheel(count, [0.5, 0.75, 1.0], 24 // count, [0, 0.1])
        mesh = QuadraticMesh3D(wheel.sector)
        held = {(int(n), c): 0.0 for n in range(mesh.num_nodes) for c in range(3) if c == 2 or np.hypot(*mesh.nodes[n, :2]) < 0.5001}
        with pytest.warns(CoriolisWarning):
            result = solve_cyclic_modes_3d(mesh, **wheel.geometry, **UNIT, harmonic_indices=[index], mode_count=2, prescribed_displacement=held,
                                           angular_velocity=0.05)
        mode = int(np.flatnonzero(result.nodal_diameters()[0][0] == 2)[0])
        shift[count] = result.coriolis_shift[0, mode]
    np.testing.assert_allclose(shift[3], shift[12][::-1], rtol=1e-6)
    assert shift[12][0] < 0 < shift[12][1]
