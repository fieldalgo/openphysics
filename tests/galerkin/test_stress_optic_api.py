# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The input contract of galerkin.stress_optic and of the kernel's permittivity tensor."""

import numpy as np
import pytest

from galerkin import mode_confinement_factor, rectangle_mesh, solve_waveguide_modes
from galerkin._waveguide_kernels import _solve_modes_numpy
from galerkin.mode_overlap import confinement_factor
from galerkin.stress_optic import photoelastic_permittivity, solve_stress_optic_modes

MESH = rectangle_mesh(2e-6, 1e-6, 6, 3)
COUNT = MESH.num_triangles
STRAIN = np.tile([1e-4, -2e-4, 5e-5], (COUNT, 1))
BASE = dict(relative_permittivity=2.25, strain=STRAIN, photoelastic_p11=0.121, photoelastic_p12=0.270)
SOLVE = dict(BASE, vacuum_wavelength=1.55e-6, target_effective_index=1.45, search_mode_count=2)


def test_tensor_is_symmetric_block_diagonal_and_complex_for_a_lossy_medium():
    tensor = photoelastic_permittivity(**BASE, strain_zz=1e-4)
    assert tensor.shape == (COUNT, 3, 3) and tensor.dtype == np.float64
    assert np.all(tensor[:, :2, 2] == 0) and np.all(tensor[:, 2, :2] == 0)
    assert np.array_equal(tensor[:, 0, 1], tensor[:, 1, 0]) and np.all(tensor[:, 0, 1] != 0)
    lossy = photoelastic_permittivity(**dict(BASE, relative_permittivity=2.25 + 0.01j))
    assert lossy.dtype == np.complex128 and np.all(lossy[:, 0, 0].imag > 0)


@pytest.mark.parametrize("change, error", [
    (dict(strain=np.zeros((COUNT, 2))), ValueError),
    (dict(strain=np.full((COUNT, 3), np.nan)), ValueError),
    (dict(strain=np.zeros((COUNT, 3), dtype=complex)), ValueError),
    (dict(photoelastic_p11=np.ones(COUNT + 1)), ValueError),
    (dict(photoelastic_p12=0.2 + 0.1j), ValueError),
    (dict(strain_zz=True), ValueError),
    (dict(relative_permittivity=0.0), ValueError),
    (dict(photoelastic_p11="0.121"), TypeError),
])
def test_bad_inputs_are_refused(change, error):
    with pytest.raises(error):
        photoelastic_permittivity(**dict(BASE, **change))
    with pytest.raises(error):
        solve_stress_optic_modes(MESH, **dict(SOLVE, **change))


def test_strain_must_belong_to_the_mesh():
    with pytest.raises(ValueError, match="shape"):
        solve_stress_optic_modes(MESH, **dict(SOLVE, strain=STRAIN[:-1]))


def test_live_values_are_refused():
    torch = pytest.importorskip("torch")
    with pytest.raises(TypeError):
        solve_stress_optic_modes(MESH, **dict(SOLVE, relative_permittivity=torch.tensor(2.25, dtype=torch.float64)))
    with pytest.raises(TypeError):
        photoelastic_permittivity(**dict(BASE, strain=torch.tensor(STRAIN)))


@pytest.mark.parametrize("bad", ["xz", "asymmetric", "shape"])
def test_kernel_refuses_a_tensor_that_is_not_block_diagonal_and_symmetric(bad):
    tensor = np.broadcast_to(2.25 * np.eye(3), (COUNT, 3, 3)).copy()
    if bad == "xz":
        tensor[:, 0, 2] = 0.1
    elif bad == "asymmetric":
        tensor[:, 0, 1] = 0.1
    else:
        tensor = tensor[:-1]
    with pytest.raises(ValueError):
        _solve_modes_numpy(MESH, None, 4.0e6, 1.45, 2, permittivity_tensor=tensor)


def test_kernel_refuses_a_tensor_with_coordinate_factors():
    tensor = np.broadcast_to(2.25 * np.eye(3), (COUNT, 3, 3))
    with pytest.raises(ValueError, match="coordinate_factors"):
        _solve_modes_numpy(MESH, None, 4.0e6, 1.45, 2, permittivity_tensor=tensor,
                           coordinate_factors=np.ones((COUNT, 3)))


def test_confinement_factor_of_an_isotropic_tensor_equals_the_scalar_one():
    """The tensor branch of confinement_factor against its scalar branch (a code check)."""
    centroid = MESH.nodes[MESH.triangles].mean(axis=1)
    core = (np.abs(centroid[:, 0] - 1e-6) < 0.5e-6) & (np.abs(centroid[:, 1] - 0.5e-6) < 0.3e-6)
    eps = np.where(core, 3.0**2, 1.45**2)
    modes = solve_waveguide_modes(MESH, relative_permittivity=eps, vacuum_wavelength=1.55e-6,
                                  target_effective_index=2.5, search_mode_count=2)
    et, ez = modes.unnormalized_electric_field_line_integral[0], modes.unnormalized_electric_field_z[0]
    scalar = confinement_factor(modes.space, et, ez, eps, core)
    tensor = confinement_factor(modes.space, et, ez, eps[:, None, None] * np.eye(3), core)
    assert abs(tensor - scalar) <= 1e-14 and 0 < scalar < 1
    strained = solve_stress_optic_modes(MESH, **dict(SOLVE, relative_permittivity=eps, target_effective_index=2.5))
    assert 0 < mode_confinement_factor(strained, 0, core) < 1
