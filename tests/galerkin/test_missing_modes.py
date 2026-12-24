# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""No mode is skipped when a frequency is shared by equal rooms or belongs to another symmetry than the start vector.

Registered before the change (2026-12-24): none missing in the cases that had one, the reference a dense solve of the same
matrices; a complete answer keeps its bits (compared outside this file with the solvers as they were).
"""
import numpy as np
import pytest
from galerkin import _missing_modes, acoustics3d, piezoelectric3d
from galerkin.mesh3d import Mesh3D, box_mesh
from scipy.linalg import eigh
from scipy.sparse import diags


def rooms(count, cells):
    """Equal 100 mm boxes side by side, not touching."""
    base = box_mesh(0.1, 0.1, 0.1, cells, cells, cells)
    n = len(base.nodes)
    return Mesh3D(np.concatenate([base.nodes + [0.3 * i, 0, 0] for i in range(count)]),
                  np.concatenate([base.tets + i * n for i in range(count)]), {})


@pytest.fixture
def pencil(monkeypatch):
    """The operator and mass of the solver's own search."""
    seen = []
    for module in (acoustics3d, piezoelectric3d):
        def search(a, module=module, original=module.eigsh, **options):
            seen.append((a, options["M"]))
            return original(a, **options)
        monkeypatch.setattr(module, "eigsh", search)
    return seen


@pytest.mark.parametrize("count, cells, modes", [(2, 3, 12), (2, 3, 14), (3, 3, 18), (3, 4, 22), (4, 4, 17)])
def test_equal_rooms_return_every_copy(pencil, count, cells, modes):
    found = acoustics3d.solve_acoustic_modes_3d(rooms(count, cells), mass_density=1.2, speed_of_sound=343.0, mode_count=modes)
    k, m = pencil[0]
    exact = eigh(k.toarray(), m.toarray(), eigvals_only=True)[:modes]
    np.testing.assert_allclose((2 * np.pi * found.frequency) ** 2, exact, rtol=1e-8, atol=1e-6 * exact[-1])


@pytest.mark.parametrize("size, cells, modes", [((0.01, 0.01, 0.01), (6, 6, 6), 8), ((0.01, 0.01, 0.03), (4, 4, 12), 15)])
def test_a_square_piezoelectric_body_returns_the_modes_of_every_symmetry(pencil, size, cells, modes):
    c = np.zeros((6, 6))
    c[:3, :3] = 7.5e10
    c[range(3), range(3)], c[range(3, 6), range(3, 6)] = 1.3e11, 2.5e10
    e = np.zeros((3, 6))
    e[2, 2], e[2, 0], e[2, 1], e[0, 4], e[1, 3] = 15.0, -5.0, -5.0, 12.0, 12.0
    found = piezoelectric3d.solve_piezoelectric_modes_3d(
        box_mesh(*size, *cells), elasticity_tensor=c, piezoelectric_stress_coefficient=e, relative_permittivity=1000.0,
        mass_density=7500.0, electrodes={"low": ("z0", 0.0), "high": ("z1", None)},
        prescribed_displacement={"z0": (0.0, 0.0, 0.0)}, mode_count=modes)
    k, m = pencil[0]
    k = k.matmat(np.eye(k.shape[0]))
    exact = np.sqrt(eigh((k + k.T) / 2, m.toarray(), eigvals_only=True)[:modes])
    np.testing.assert_allclose(found.frequency / found.frequency[0], exact / exact[0], rtol=1e-8)
    u = found.mass_normalized_displacement.reshape(modes, -1)
    assert np.linalg.matrix_rank(u / np.linalg.norm(u, axis=1)[:, None], tol=1e-6) == modes


def test_the_count_and_the_completion():
    values = np.repeat([1.0, 2.0, 2.0, 2.0, 3.0], [1, 1, 1, 1, 40])
    k, mass, shift = diags(values).tocsc(), diags(np.ones(44)).tocsc(), -1e-3
    assert _missing_modes.negative_eigenvalues(k - 2.5 * mass) == 4
    identity = np.eye(44)
    options = dict(mass=mass, shift=shift, inverse=lambda x: x / (values - shift),
                   count_below=lambda cut: _missing_modes.negative_eigenvalues(k - cut * mass))
    given = np.array([1.0, 2.0, 3.0])                                            # two copies of 2 skipped
    found, vectors = _missing_modes.complete(given, identity[:, [0, 1, 5]], **options)
    np.testing.assert_allclose(found, [1.0, 2.0, 2.0], rtol=1e-12)
    np.testing.assert_allclose(vectors.T @ vectors, np.eye(3), atol=1e-10)
    whole = np.array([1.0, 2.0, 2.0])
    same, kept = _missing_modes.complete(whole, identity[:, :3], **options)
    assert np.array_equal(same, whole) and np.array_equal(kept, identity[:, :3])
    with pytest.raises(ValueError, match="were not found"):
        _missing_modes.complete(given, identity[:, [0, 1, 5]], **{**options, "count_below": lambda cut: 44})
    with pytest.raises(ValueError, match="could not be counted"):
        _missing_modes.complete(given, identity[:, [0, 1, 5]], **{**options, "count_below": lambda cut: None})
