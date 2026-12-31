# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""No mode is skipped when a frequency is shared by equal rooms or belongs to another symmetry than the start vector.

Registered before the change (2026-12-24): none missing in the cases that had one, the reference a dense solve of the same
matrices; a complete answer keeps its bits (compared outside this file with the solvers as they were).
"""
import numpy as np
import pytest
from galerkin import _missing_modes, _structural_eigen, acoustics3d, piezoelectric3d
from galerkin.hexahedra import box_hex_mesh, solve_structural_modes_hex_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.structural_modes3d import solve_structural_modes_3d
from scipy.linalg import eigh
from scipy.sparse import diags
from scipy.sparse.linalg import ArpackNoConvergence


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


def test_thin_rooms_are_counted_too(pencil):
    """Review SM-1: in a flat cell the shift of the search lies above the lowest modes; they were not counted, and the 11th
    came out as 248.4 Hz for 172.9 Hz."""
    base = box_mesh(1.0, 1.0, 2e-4, 7, 7, 1)
    n = len(base.nodes)
    mesh = Mesh3D(np.concatenate([base.nodes + [3.0 * i, 0, 0] for i in range(4)]),
                  np.concatenate([base.tets + i * n for i in range(4)]), {})
    found = acoustics3d.solve_acoustic_modes_3d(mesh, mass_density=1.2, speed_of_sound=343.0, mode_count=11)
    k, m = pencil[0]
    exact = np.sqrt(np.maximum(eigh(k.toarray(), m.toarray(), eigvals_only=True)[:11], 0)) / (2 * np.pi)
    np.testing.assert_allclose(found.frequency, exact, rtol=1e-7, atol=0.02)


def test_a_cut_on_an_eigenvalue_of_a_leading_block_is_not_counted():
    """Review SM-3: a pivot that is only rounding has no sign to trust."""
    k = diags([np.full(9, -1.0), np.full(10, 2.0), np.full(9, -1.0)], [-1, 0, 1]).tocsc()
    for cut in (2.0, np.nextafter(2.0, 0), np.nextafter(2.0, 3)):
        assert _missing_modes.negative_eigenvalues(k - cut * diags(np.ones(10)).tocsc()) in (None, 5)


def mirrored_post(cells, height):
    """A 10 mm square post, held below, whose tetrahedra are mirrored in both middle planes."""
    base = box_mesh(0.005, 0.005, height, cells, cells, round(height / 0.01) * 2 * cells)
    n = len(base.nodes)
    nodes = np.concatenate([base.nodes * [x, y, 1] for x in (1, -1) for y in (1, -1)])
    tets = np.concatenate([(base.tets if i in (0, 3) else base.tets[:, [0, 2, 1, 3]]) + i * n for i in range(4)])
    nodes, index = np.unique(np.round(nodes, 12), axis=0, return_inverse=True)
    return Mesh3D(nodes, index.ravel()[tets], {})


def _structural(monkeypatch, solve, mesh, modes):
    seen, original = [], _structural_eigen.solve_block
    monkeypatch.setattr(_structural_eigen, "solve_block", lambda k, m, *rest: seen.append((k, m)) or original(k, m, *rest))
    held = {(int(n), c): 0.0 for n in np.flatnonzero(mesh.nodes[:, 2] < 1e-12) for c in range(3)}
    found = solve(mesh, youngs_modulus=2e11, poisson_ratio=0.3, mass_density=7850.0, prescribed_displacement=held,
                  mode_count=modes)
    k, m = seen[0]
    exact = eigh(k.toarray(), m.toarray(), eigvals_only=True, subset_by_index=(0, modes - 1))
    np.testing.assert_allclose((2 * np.pi * found.frequency) ** 2, exact, rtol=1e-8)


@pytest.mark.parametrize("cells, height, modes", [(2, 0.01, 12), (2, 0.01, 19), (2, 0.03, 12), (3, 0.01, 11)])
def test_a_square_post_of_mirrored_tetrahedra_has_every_copy(monkeypatch, cells, height, modes):
    _structural(monkeypatch, solve_structural_modes_3d, mirrored_post(cells, height), modes)


@pytest.mark.parametrize("cells, layers, modes", [(3, 3, 11), (3, 6, 13), (4, 8, 13), (6, 6, 12)])
def test_a_square_post_of_hexahedra_has_every_copy(monkeypatch, cells, layers, modes):
    side = np.linspace(0, 0.01, cells + 1)
    mesh = box_hex_mesh(side, side, np.linspace(0, 0.01 * layers / cells, layers + 1))
    _structural(monkeypatch, solve_structural_modes_hex_3d, mesh, modes)


def test_an_uncertain_count_hands_over_to_the_search_for_slender_bodies(monkeypatch):
    """Where no factor can count, or modes stay missing, ``resolved_modes`` decides, and the answer is complete all the same."""
    monkeypatch.setattr(_structural_eigen, "negative_eigenvalues", lambda *args: None)
    _structural(monkeypatch, solve_structural_modes_3d, mirrored_post(2, 0.01), 12)
    monkeypatch.setattr(_structural_eigen, "negative_eigenvalues", lambda *args: 40)
    _structural(monkeypatch, solve_structural_modes_3d, mirrored_post(2, 0.01), 12)
    side = np.linspace(0, 0.01, 4)
    with pytest.raises(ValueError, match="were not found"):              # hexahedra have no such search
        _structural(monkeypatch, solve_structural_modes_hex_3d, box_hex_mesh(side, side, side), 11)


@pytest.mark.parametrize("count, modes, stops", [(5, 8, True), (6, 17, False), (6, 18, False), (3, 60, True)])
def test_many_equal_thin_rooms(monkeypatch, count, modes, stops):
    """One start vector meets the tenfold frequencies of five rooms one by one, and the search stops with an ARPACK error on
    some of them: each room is then solved by itself (forced here, as it depends on the BLAS kernel). And 172.9076 Hz is not
    exchanged for 172.9083 Hz, 8e-6 apart where the shift is 13 times larger."""
    base = box_mesh(1.0, 1.0, 3e-4, 7, 7, 1)
    n = len(base.nodes)
    one = acoustics3d.solve_acoustic_modes_3d(base, mass_density=1.2, speed_of_sound=343.0, mode_count=20).frequency
    mesh = Mesh3D(np.concatenate([base.nodes + [3.0 * i, 0, 0] for i in range(count)]),
                  np.concatenate([base.tets + i * n for i in range(count)]), {})
    original = acoustics3d.eigsh

    def stopping(a, **options):
        if stops and a.shape[0] == count * n:
            raise ArpackNoConvergence("stopped", np.empty(0), np.empty((count * n, 0)))
        return original(a, **options)
    monkeypatch.setattr(acoustics3d, "eigsh", stopping)
    found = acoustics3d.solve_acoustic_modes_3d(mesh, mass_density=1.2, speed_of_sound=343.0, mode_count=modes)
    np.testing.assert_allclose(found.frequency, np.sort(np.repeat(one, count))[:modes], rtol=3e-7, atol=0.02)
    shapes = found.acoustic_pressure / np.linalg.norm(found.acoustic_pressure, axis=0)
    assert np.linalg.matrix_rank(shapes, tol=1e-6) == modes


def test_a_compact_solid_is_searched_with_the_fronts_factor(monkeypatch):
    """The search of a compact solid factors in the nested-dissection order by dense fronts (core.cholesky); where that
    factor is refused, SuperLU factors in the same order, and where that is refused too, in its own; a thin mesh never
    asks. The modes are the same on each route."""
    from galerkin.core import cholesky
    real_fronts, real_dissected = cholesky.Fronts.factor, _structural_eigen.dissected_factor
    fronts, dissected = [], []

    def watched_fronts(self, matrix):
        fronts.append(real_fronts(self, matrix))
        return fronts[-1]

    def watched_dissected(*args, **options):
        dissected.append(real_dissected(*args, **options))
        return dissected[-1]

    def refused(self, matrix):
        raise cholesky.NotPositive("refused for the test")

    def modes(cells, dims=(0.1, 0.1, 0.1)):
        mesh = box_mesh(*dims, *cells)
        held = {(int(i), k): 0.0 for i in np.flatnonzero(mesh.nodes[:, 2] == 0) for k in range(3)}
        return solve_structural_modes_3d(mesh, youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7850.0,
                                         prescribed_displacement=held, mode_count=6).frequency
    monkeypatch.setattr(_structural_eigen, "dissected_factor", watched_dissected)
    monkeypatch.setattr(cholesky.Fronts, "factor", watched_fronts)
    by_fronts = modes((10, 10, 10))
    assert fronts and fronts[0].nnz > 0 and not dissected
    monkeypatch.setattr(cholesky.Fronts, "factor", refused)
    np.testing.assert_allclose(modes((10, 10, 10)), by_fronts, rtol=1e-9)
    assert dissected and dissected[0] is not None and dissected[0].nnz > 0
    monkeypatch.setattr(_structural_eigen, "dissected_factor", lambda *args, **options: None)
    np.testing.assert_allclose(modes((10, 10, 10)), by_fronts, rtol=1e-9)
    fronts.clear()
    dissected.clear()
    monkeypatch.setattr(cholesky.Fronts, "factor", watched_fronts)
    monkeypatch.setattr(_structural_eigen, "dissected_factor", watched_dissected)
    modes((10, 10, 2), (0.1, 0.1, 0.01))
    assert not fronts and not dissected
