# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Modes, random vibration and response spectra name a part that hangs on the rest, not an eigenvalue or a residual."""
import numpy as np
import pytest

import galerkin._structural_eigen as eigen
from galerkin import Mesh3D, box_mesh
from galerkin.random_vibration3d import solve_random_vibration_3d
from galerkin.response_spectrum3d import DesignSpectrum, solve_response_spectrum_3d
from galerkin.structural_modes3d import solve_structural_modes_3d

SOLID = dict(youngs_modulus=70e9, poisson_ratio=0.3, mass_density=2700.0, mode_count=2)
Z = dict(excitation_direction=(0.0, 0.0, 1.0))


def cells(shape, keep, size):
    box = box_mesh(*(size * np.array(shape)), *shape)
    cell = np.floor(box.nodes[box.tets].mean(axis=1) / size).astype(int)
    used, local = np.unique(box.tets[[keep(*c) for c in cell]], return_inverse=True)
    nodes, tets = box.nodes[used], local.reshape(-1, 4)
    faces = np.concatenate([tets[:, [1, 2, 3]], tets[:, [0, 3, 2]], tets[:, [0, 1, 3]], tets[:, [0, 2, 1]]])
    _, first, count = np.unique(np.sort(faces, axis=1), axis=0, return_index=True, return_counts=True)
    outer = faces[first[count == 1]]
    held = np.isclose(nodes[outer][:, :, 0], 0).all(axis=1)
    tags = {"held": outer[held], "rest": outer[~held]}
    return Mesh3D(nodes, tets, {k: np.unique(v) for k, v in tags.items()}, tagged_faces=tags)


def modes(mesh, support):
    return solve_structural_modes_3d(mesh, **SOLID, prescribed_displacement=support).frequency


def random_vibration(mesh, support):
    return solve_random_vibration_3d(mesh, **SOLID, **Z, prescribed_displacement=support, frequency=[10.0, 1e12],
                                     base_acceleration_spectral_density=[1.0, 1.0], modal_damping_ratio=0.02).frequency


def spectrum(mesh, support):
    design = DesignSpectrum(modal_damping_ratio=0.02, frequency=[1e-3, 1e15], spectral_acceleration=[1.0, 1.0])
    return solve_response_spectrum_3d(mesh, **SOLID, **Z, prescribed_displacement=support, spectrum=design).natural_frequency


@pytest.mark.parametrize("size", [1e-6, 1e-3, 1e3])
@pytest.mark.parametrize("solve", [modes, random_vibration, spectrum])
def test_a_hanging_part_is_named_before_the_eigenvalue_solve(solve, size, monkeypatch):
    def support(mesh):
        return {(int(n), c): 0.0 for n in np.unique(mesh.tagged_faces["held"]) for c in range(3)}
    ring = cells((3, 5, 1), lambda i, j, k: i == 0 or (i, j) in {(1, 0), (1, 4), (2, 1), (2, 2), (2, 3)}, size)
    assert solve(ring, support(ring))[0] > 0                                                 # two hinges hold it

    def solved(*_args, **_kwargs):
        raise AssertionError("solved before the refusal")
    monkeypatch.setattr(eigen, "lowest_modes", solved)
    edge = cells((2, 2, 1), lambda i, j, k: i == j, size)
    corner = cells((2, 2, 2), lambda i, j, k: i == j == k, size)
    for mesh, free in ((edge, "1 free motion "), (corner, "3 free motions ")):
        with pytest.raises(ValueError, match=f"{free}of parts that meet the rest only along a line or at a point; join them"):
            solve(mesh, support(mesh))
