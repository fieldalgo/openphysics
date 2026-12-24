# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``higher_mode_error`` of ``scattering_matrix_3d``: the higher modes on ports near a dielectric that fills half the width,
against mode matching with the same first-order port condition."""
import numpy as np
import pytest
from scipy.constants import speed_of_light

from galerkin.maxwell3d import scattering_matrix_3d, solve_time_harmonic_electric_field_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from partly_filled_guide import partly_filled_guide

A, B, CELL, EPS, FREQUENCY = 0.02, 0.008, 0.002, 6.0, 11e9
K0 = 2.0 * np.pi * FREQUENCY / speed_of_light


def solved(before, after, fill, order=2, frequency=FREQUENCY, **options):
    """A slab 6 mm long over ``fill`` of the width, ``before`` and ``after`` cells of 2 mm from the ports."""
    cells = before + 3 + after
    mesh = box_mesh(A, B, cells * CELL, 10, 4, cells)
    x, _, z = mesh.nodes[mesh.tets].mean(axis=1).T
    slab = (x < fill * A) & (z > before * CELL) & (z < (before + 3) * CELL)
    mesh = Mesh3D(mesh.nodes, mesh.tets, regions=slab.astype(int), region_names=["air", "slab"], tagged_faces=mesh.tagged_faces)
    result = scattering_matrix_3d(mesh, frequency=frequency, relative_permittivity={"air": 1.0, "slab": EPS},
                                  port_faces=["z0", "z1"], element_order=order, **options)
    here = (A, 2.0 * np.pi * frequency / speed_of_light, EPS, 0.0, fill * A, before * CELL, 3 * CELL, after * CELL)
    return result, partly_filled_guide(*here), partly_filled_guide(*here, first_order_ports=True)


def test_the_solve_is_that_of_the_first_order_ports_and_the_estimate_its_modes():
    result, true, first_order = solved(2, 3, 0.5)
    s = result.scattering_parameter[:, 0]
    assert abs(s - first_order[:, 0]).max() < 0.02 < 0.2 < abs(s - true[:, 0]).max()      # not a matter of the mesh
    k = np.pi / A * np.arange(1, 6)                                                       # the modes up to 5.5 pi / a
    beta = np.sqrt(K0 ** 2 - k ** 2 + 0j)
    expected = abs(first_order[:, :5]) ** 2 @ (abs(beta - beta[0]) / (2.0 * beta[0].real))
    assert result.higher_mode_error[:, 0] == pytest.approx(expected, rel=0.05)
    assert not result.higher_mode_error.flags.writeable


@pytest.mark.parametrize("order", [1, 2])
def test_far_ports_and_an_even_slab_have_none(order):
    assert solved(1, 1, 1.0, order)[0].higher_mode_error.max() < 5e-3                      # the whole width, 2 mm away
    assert solved(12, 12, 0.5, order)[0].higher_mode_error.max() < 5e-3


@pytest.mark.parametrize("frequency", [FREQUENCY, 14.7e9])                                # 14.7 GHz is 0.98 of the next cutoff
def test_ports_that_absorb_their_higher_modes(frequency):
    result, true, _ = solved(2, 3, 0.5, frequency=frequency, higher_modes=True)
    s = result.scattering_parameter
    assert abs(s[:, 0] - true[:, 0]).max() < 0.03 and abs(s - s.T).max() < 1e-12
    assert abs((abs(s) ** 2).sum(axis=0) - 1.0).max() < 1e-3 and result.higher_mode_error.max() < 1e-4
    field = solve_time_harmonic_electric_field_3d(
        box_mesh(A, B, 6 * CELL, 6, 2, 6), frequency=frequency, relative_permittivity=1.0, port_faces=["z0", "z1"],
        driven_port="z0", higher_modes=True)
    assert abs(field.scattering_parameter[0]) < 0.05


def test_higher_modes_is_refused_where_it_is_not_offered():
    mesh = box_mesh(A, B, 0.01, 4, 2, 4)
    kw = dict(frequency=FREQUENCY, relative_permittivity=1.0, port_faces=["z0", "z1"])
    with pytest.raises(ValueError, match="higher_modes is not offered with solver='gmres'"):
        scattering_matrix_3d(mesh, solver="gmres", higher_modes=True, **kw)
    with pytest.raises(TypeError, match="higher_modes must be a bool"):
        scattering_matrix_3d(mesh, higher_modes=1, **kw)


@pytest.mark.parametrize("order, b, frequency, permittivity, cells, slab", [
    # the lossless power is kept and no higher mode reaches the ports: nothing else shows it
    (1, 0.0092718, 14.68075016e9, 4.572605, (12, 6, 8), (1, 2, 4, 6)),
    # nine elements per guided wavelength at order 2, which an estimate from the wavelength alone passes
    (2, 0.0083913, 13.27278419e9, 9.922660, (6, 3, 7), (3, 4, 2, 5))])
def test_mesh_error_finds_a_thin_slab_on_a_coarse_mesh(order, b, frequency, permittivity, cells, slab):
    h, (first, last, low, high) = A / cells[0], slab
    estimate, error = [], []
    for refined in (1, 2) if order == 1 else (1,):
        mesh = box_mesh(A, b, cells[2] * h, *(refined * n for n in cells))
        x, _y, z = mesh.nodes[mesh.tets].mean(axis=1).T / h
        inside = (x > first) & (x < last) & (z > low) & (z < high)
        mesh = Mesh3D(mesh.nodes, mesh.tets, regions=inside.astype(int), region_names=["air", "slab"],
                      tagged_faces=mesh.tagged_faces)
        result = scattering_matrix_3d(mesh, frequency=frequency, relative_permittivity={"air": 1.0, "slab": permittivity},
                                      port_faces=["z0", "z1"], element_order=order, higher_modes=True)
        exact = partly_filled_guide(A, 2.0 * np.pi * frequency / speed_of_light, permittivity, first * h, last * h, low * h,
                                    (high - low) * h, (cells[2] - high) * h)
        error.append(np.abs(result.scattering_parameter[:, 0] - exact[:, 0]).max())
        estimate.append(result.mesh_error.max())
    assert error[0] > 0.2 and estimate[0] > 0.1
    assert all(0.3 < e / s < 4.0 for e, s in zip(error, estimate)) and error[-1] <= error[0]
    assert result.mesh_error.shape == (2, 2) and not result.mesh_error.flags.writeable
