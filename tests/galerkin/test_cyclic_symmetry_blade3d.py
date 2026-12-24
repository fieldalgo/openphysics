# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Gate A14 of cyclic symmetry: seven sectors with an asymmetric blade, registered before its only first run, on commit a5e4686bc."""
import numpy as np
import pytest

import cyclic_cases as C
from galerkin import _cyclic3d, _pencil3d, buckling3d
from galerkin.cyclic_symmetry3d import WheelLoad3D, solve_cyclic_elasticity_3d, solve_cyclic_modes_3d
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.structural_modes3d import solve_structural_modes_3d

ELASTIC = dict(youngs_modulus=200e9, poisson_ratio=0.3)
TRACTION = (1e6, 2e6, -0.5e6)


@pytest.fixture(scope="module")
def blade():
    return C.blade_wheel()


def bore(mesh):
    held = np.flatnonzero(np.abs(np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1]) - 0.3) < 1e-9)
    if isinstance(mesh, QuadraticMesh3D):
        # Midpoints of straight edges lie inside the cylinder: hold those of its faces.
        linear = np.zeros(mesh.linear_mesh.num_nodes, dtype=bool)
        linear[held[held < len(linear)]] = True
        held = np.concatenate([np.flatnonzero(linear), len(linear) + np.flatnonzero(linear[mesh.edges].all(axis=1))])
    return {(int(n), c): 0.0 for n in held for c in range(3)}


def meshes(blade, quadratic):
    return (QuadraticMesh3D(blade.sector), QuadraticMesh3D(blade.whole)) if quadratic else (blade.sector, blade.whole)


def recovered(blade, sector, whole):
    """(result of index 2, its real wheel modes on the nodes of ``whole`` as columns, K, M)."""
    result = solve_cyclic_modes_3d(sector, **blade.geometry, **ELASTIC, mass_density=7850.0, prescribed_displacement=bore(sector),
                                   harmonic_indices=[2], mode_count=4)
    wheel = result.wheel()
    shapes = np.empty((whole.num_nodes, 3, len(wheel.frequency)))
    shapes[C.places(wheel.mesh.nodes, whole)] = np.moveaxis(wheel.mass_normalized_displacement, 0, -1)
    shapes = shapes.reshape(-1, len(wheel.frequency))
    return result, wheel.frequency, shapes, buckling3d.elastic_stiffness(whole, 200e9, 0.3), _pencil3d.vector_mass(
        _pencil3d.scalar_mass(whole, 7850.0))


def imbalance(whole, frequency, shapes, k, m):
    """(relative to |K||u|, relative to |K u|) of each mode on the components that are not held."""
    free = np.setdiff1d(np.arange(shapes.shape[0]), [3 * n + c for n, c in bore(whole)])
    force = (k @ shapes - (m @ shapes) * (2 * np.pi * frequency) ** 2)[free]
    size = np.linalg.norm(force, axis=0)
    return size / np.linalg.norm((abs(k) @ np.abs(shapes))[free], axis=0), size / np.linalg.norm((k @ shapes)[free], axis=0)


def reverse_the_tie(monkeypatch):
    phase = _cyclic3d.Sector.phase
    monkeypatch.setattr(_cyclic3d.Sector, "phase", lambda self, index: np.conj(phase(self, index)))


@pytest.mark.parametrize("quadratic", [False, True])
def test_a14_modes_of_index_two(blade, quadratic):
    sector, whole = meshes(blade, quadratic)
    result, frequency, shapes, k, m = recovered(blade, sector, whole)
    residual = imbalance(whole, frequency, shapes, k, m)[0]
    gram = np.abs(shapes.T @ (m @ shapes) - np.eye(shapes.shape[1])).max()
    print("Hz", result.frequency[0], "residual", residual.max(), "gram", gram)
    assert result.multiplicity[0] == 2 and len(frequency) == 8
    assert np.all(residual <= 1e-12)
    assert gram <= 1e-9
    if not quadratic:
        reference = solve_structural_modes_3d(whole, **ELASTIC, mass_density=7850.0, prescribed_displacement=bore(whole),
                                              mode_count=40).frequency
        near = [np.sum(np.abs(reference / f - 1) <= 1e-8) for f in result.frequency[0]]
        print("copies in the whole wheel", near, "highest", reference[-1])
        assert reference[-1] > result.frequency[0, -1] and near == [2, 2, 2, 2]


@pytest.mark.parametrize("quadratic", [False, True])
def test_a14_a_load_on_one_blade(blade, quadratic):
    sector, whole = meshes(blade, quadratic)
    error, result = one_blade(blade, sector, whole)
    print("indices", result.harmonic_index, "error", error)
    assert list(result.harmonic_index) == [0, 1, 2, 3]
    assert error <= 1e-9


def one_blade(blade, sector, whole):
    loads = np.zeros((7, 3))
    loads[3] = TRACTION
    result = solve_cyclic_elasticity_3d(sector, **blade.geometry, **ELASTIC, prescribed_displacement=bore(sector),
                                        wheel_load=WheelLoad3D(traction={"rim": loads}))
    reference = solve_elasticity_3d(whole, **ELASTIC, prescribed_displacement=bore(whole), traction={"rim3": TRACTION}).displacement
    wheel = result.wheel()
    got = np.empty_like(reference)
    got[C.places(wheel.mesh.nodes, whole)] = wheel.displacement
    return np.max(np.abs(got - reference)) / np.max(np.abs(reference)), result


def test_a14_sees_a_reversed_phase(blade, monkeypatch):
    reverse_the_tie(monkeypatch)
    sector, whole = meshes(blade, False)
    _, frequency, shapes, k, m = recovered(blade, sector, whole)
    residual = imbalance(whole, frequency, shapes, k, m)[1]
    try:
        error = one_blade(blade, sector, whole)[0]
    except ValueError as refused:
        error = np.inf
        print("static solve refused:", refused)
    print("residual with the fault", residual, "static error", error)
    assert np.all(residual >= 0.1)
    assert error > 1e-9
