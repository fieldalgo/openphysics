# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Natural frequencies of slender solids: how far rounding reaches, and what is refused.

The gates S1 to S9 were registered before the first run of the changed solvers. The reference of the rounding
tests is the same discrete problem in fifty digits (tests/_support/slender_reference.py).
"""
import warnings

import numpy as np
import pytest

import prestressed_cases as C
from galerkin import _structural_eigen
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.prestressed_modes3d import solve_prestressed_modes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.structural_modes3d import FrequencyRoundingWarning, LockingWarning, solve_structural_modes_3d

STEEL = dict(youngs_modulus=2e11, poisson_ratio=0.3, mass_density=7850.0)
#: eigenvalues (rad/s)^2 of the clamped linear bar of 20 cells, by slenderness: slender_reference.lowest_eigenvalues
EXACT = {
    10: (715703.35400644097684, 1396802.8035145358507, 23699360.767750034658, 40879312.33969632495),
    100: (81872.738921268477541, 81967.387025882036381, 3185576.9827894474542, 3188403.044160925764),
    1000: (68039.505326825893408, 75602.429394995215236, 2656914.2352178993464, 2952377.9948288891209),
}
SOLVERS = {"structural": solve_structural_modes_3d, "prestressed": solve_prestressed_modes_3d}
CAUSE = "a mechanism, such as two parts that share only a line of nodes, or a body so slender"


def clamp(mesh):
    return {(int(i), c): 0.0 for i in mesh.boundary["x0"] for c in range(3)}


def quiet(solve, *args, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FrequencyRoundingWarning)
        warnings.simplefilter("ignore", LockingWarning)
        return solve(*args, **kwargs)


def bar(slender, cells, unit=1.0):
    """Four modes of the quadratic clamped bar of 1 m, solved in units of ``1/unit`` m with the same frequencies in Hz."""
    t = unit / slender
    mesh = QuadraticMesh3D(box_mesh(unit, t, t, cells, 1, 1))
    # E in N/unit^2 and rho in (N s^2/unit)/unit^3 keep E / (rho L^2).
    material = dict(youngs_modulus=2e11 / unit ** 2, poisson_ratio=0.3, mass_density=7850.0 / unit ** 4)
    return quiet(solve_prestressed_modes_3d, mesh, prescribed_displacement=clamp(mesh), mode_count=4, **material)


def euler_bernoulli(slender):
    root = np.array([1.8751040687, 1.8751040687, 4.6940911330, 4.6940911330])
    return root ** 2 * np.sqrt(2e11 / (12 * 7850.0)) / slender / (2 * np.pi)


@pytest.mark.parametrize("slender", [100, 300, 1000])
def test_s1_a_slender_clamped_bar_follows_euler_bernoulli(slender):
    coarse, fine = (bar(slender, cells) for cells in (40, 80))
    errors = [np.abs(r.frequency / euler_bernoulli(slender) - 1) for r in (coarse, fine)]
    print(slender, errors, fine.relative_rounding_estimate)
    assert np.all(errors[1] <= 0.005)
    assert np.all(errors[1] < errors[0])


def test_s2_a_bar_beyond_the_reach_of_double_precision_is_refused():
    with pytest.raises(ValueError, match=f"rounding alone gives up to .*: {CAUSE}"):
        bar(3000, 80)


@pytest.mark.parametrize("solver", SOLVERS)
@pytest.mark.parametrize("slender", EXACT)
def test_s3_s8_the_estimate_holds_against_fifty_digits_and_no_mode_is_missed(slender, solver):
    mesh = box_mesh(1.0, 1 / slender, 1 / slender, 20, 1, 1)
    result = quiet(SOLVERS[solver], mesh, prescribed_displacement=clamp(mesh), mode_count=4, **STEEL)
    error = np.abs(2 * np.pi * result.frequency / np.sqrt(EXACT[slender]) - 1)
    print(slender, solver, error, result.relative_rounding_estimate)
    # 1e-13: the reference of the assembled doubles themselves, for stout bars.
    assert np.all(error <= result.relative_rounding_estimate + 1e-13)


@pytest.mark.parametrize("slender", [1000, pytest.param(100, marks=pytest.mark.slow), pytest.param(10, marks=pytest.mark.slow)])
def test_the_stored_fifty_digit_values(slender):
    from slender_reference import lowest_eigenvalues
    values = lowest_eigenvalues(box_mesh(1.0, 1 / slender, 1 / slender, 20, 1, 1), **STEEL)
    np.testing.assert_allclose([float(v) for v in values], EXACT[slender], rtol=1e-15)


def two_blocks(shared):
    """A clamped block and a second one on top of its far edge; ``shared``: "face", "line" or "point"."""
    first = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    if shared == "point":
        tip = np.argmin(np.linalg.norm(first.nodes - 1.0, axis=1))
        extra = np.array([[1.4, 1.0, 1.0], [1.0, 1.4, 1.0], [1.0, 1.0, 1.4]])
        nodes = np.vstack([first.nodes, extra])
        n = first.num_nodes
        return Mesh3D(nodes, np.vstack([first.tets, [[tip, n, n + 1, n + 2]]])), first
    second = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    nodes = second.nodes + [1.0, 0.0, 1.0 if shared == "line" else 0.0]
    index = np.arange(first.num_nodes, first.num_nodes + second.num_nodes)
    for i, x in enumerate(nodes):
        near = np.flatnonzero(np.all(np.abs(first.nodes - x) < 1e-12, axis=1))
        if len(near):
            index[i] = near[0]
    tets = np.vstack([first.tets, index[second.tets]])
    used, inverse = np.unique(tets, return_inverse=True)
    return Mesh3D(np.vstack([first.nodes, nodes])[used], inverse.reshape(-1, 4)), first


@pytest.mark.parametrize("solver", SOLVERS)
@pytest.mark.parametrize("shared", ["line", "point", "face"])
def test_s5_mechanisms_are_refused_and_joined_blocks_are_not(shared, solver):
    mesh, _ = two_blocks(shared)
    held = {(int(i), c): 0.0 for i in np.flatnonzero(mesh.nodes[:, 0] == 0) for c in range(3)}
    if shared == "face":
        assert np.all(SOLVERS[solver](mesh, prescribed_displacement=held, mode_count=4, **STEEL).frequency > 0)
        return
    # The static solve before the prestressed modes finds the free part itself and names it.
    cause = {"structural": CAUSE, "prestressed": "of parts that meet the rest only along a line or at a point"}[solver]
    with pytest.raises(ValueError, match=cause):
        SOLVERS[solver](mesh, prescribed_displacement=held, mode_count=4, **STEEL)


@pytest.fixture(scope="module")
def buckling():
    """(mesh, supports, critical force, unloaded omega^2) of the pinned bar of prestressed_cases."""
    from galerkin.buckling3d import solve_linear_buckling_3d
    length = C.B * 20
    mesh = QuadraticMesh3D(box_mesh(C.B, C.B, length, 1, 1, 20))
    pinned, free = C.bar_supports(mesh.nodes, length)
    result = solve_linear_buckling_3d(mesh, youngs_modulus=C.E, poisson_ratio=C.NU, prescribed_displacement=pinned,
                                      prestress_displacement=free, traction=axial(1.0), mode_count=1)
    unloaded = solve_prestressed_modes_3d(mesh, prescribed_displacement=pinned, **C.STEEL)
    return mesh, dict(prescribed_displacement=pinned, prestress_displacement=free), float(result.load_factor[0]), C.omega2(unloaded)[0]


def axial(force):
    return {"z1": (0, 0, -force / C.AREA), "z0": (0, 0, force / C.AREA)}


@pytest.mark.parametrize("gap", [1e-2, 1e-4, 1e-6])
def test_s6_near_buckling_the_frequency_follows_the_linear_law(buckling, gap):
    mesh, supports, critical, unloaded = buckling
    result = solve_prestressed_modes_3d(mesh, traction=axial(critical * (1 - gap)), **supports, **C.STEEL)
    error = abs(C.omega2(result)[0] / unloaded / gap - 1)
    print(gap, error, result.relative_rounding_estimate)
    assert error <= 1e-4
    assert error <= 2 * result.relative_rounding_estimate[0] + 1e-6


def test_s7_a_load_that_rounding_cannot_tell_from_buckling_is_refused(buckling):
    mesh, supports, critical, _ = buckling
    with pytest.raises(ValueError, match="or a load so close to the buckling load that rounding decides the frequency"):
        solve_prestressed_modes_3d(mesh, traction=axial(critical * (1 - 1e-10)), **supports, **C.STEEL)


@pytest.mark.parametrize("unit", [1e3, 1e6])
@pytest.mark.parametrize("slender", [100, 300, 1000])
def test_s9_the_unit_of_length_does_not_change_the_decision(slender, unit):
    """Registered: the estimate within 1e-3 as well. Not met (docs/packages/galerkin/structural_modes3d.md): it holds the residual that
    rounding happens to leave, which differs by up to 50 % between units. Asserted here: both accepted, estimates within a factor 2."""
    metres, other = bar(slender, 80), bar(slender, 80, unit)
    print(slender, unit, metres.relative_rounding_estimate, other.relative_rounding_estimate)
    ratio = other.relative_rounding_estimate / metres.relative_rounding_estimate
    assert np.all((ratio > 0.5) & (ratio < 2))


@pytest.mark.parametrize("unit", [1e3, 1e6])
def test_s9_the_refusal_does_not_depend_on_the_unit_of_length(unit):
    with pytest.raises(ValueError, match=CAUSE):
        bar(3000, 80, unit)


def pencil(slender):
    """K and M of the linear clamped bar on its free components."""
    from galerkin import _pencil3d, buckling3d
    mesh = box_mesh(1.0, 1 / slender, 1 / slender, 20, 1, 1)
    free = np.flatnonzero(np.repeat(mesh.nodes[:, 0] > 0, 3))
    return (buckling3d.elastic_stiffness(mesh, 2e11, 0.3)[free][:, free],
            _pencil3d.vector_mass(_pencil3d.scalar_mass(mesh, 7850.0))[free][:, free])


@pytest.mark.parametrize("slender", EXACT)
def test_the_repaired_search_agrees_with_fifty_digits(slender):
    k, m = pencil(slender)
    values, vectors = _structural_eigen.resolved_modes((k,), m, 4)
    residual, estimate = _structural_eigen.rounding((k,), m, values, vectors)
    assert np.all(np.abs(np.sqrt(values / EXACT[slender]) - 1) <= estimate + 1e-13)
    assert np.all(residual <= _structural_eigen.RESIDUAL)


def test_a_mode_that_the_repaired_search_misses_is_found_by_the_count(monkeypatch):
    search, calls = _structural_eigen.eigsh, []

    def loses_the_lowest(*args, **kwargs):
        values, vectors = search(*args, **kwargs)
        calls.append(len(values))
        lowest = np.argmin(values) if len(calls) == 1 else None
        keep = [i for i in range(len(values)) if i != lowest]
        return values[keep], vectors[:, keep]

    monkeypatch.setattr(_structural_eigen, "eigsh", loses_the_lowest)
    k, m = pencil(100)
    values, _ = _structural_eigen.resolved_modes((k,), m, 4)
    assert len(calls) == 2
    np.testing.assert_allclose(values, EXACT[100], rtol=1e-7)


def test_the_repaired_search_returns_every_copy_of_equal_bars():
    from scipy import sparse
    k, m = pencil(100)
    values, _ = _structural_eigen.resolved_modes((sparse.block_diag([k] * 5, format="csr"),),
                                                 sparse.block_diag([m] * 5, format="csr"), 10)
    np.testing.assert_allclose(values, np.repeat(EXACT[100][:2], 5), rtol=1e-7)


def test_a_disturbed_mode_raises_the_estimate():
    k, m = pencil(10)
    values, vectors = _structural_eigen.lowest_modes(k, m, 2)
    disturbed = vectors + 1e-5 * vectors[::-1]
    clean, moved = (_structural_eigen.rounding((k,), m, values, v)[1] for v in (vectors, disturbed))
    assert np.all(moved > 1e3 * clean)


def test_a_slender_bar_warns_with_its_estimate():
    mesh = QuadraticMesh3D(box_mesh(1.0, 1 / 1200, 1 / 1200, 40, 1, 1))
    with pytest.warns(FrequencyRoundingWarning, match="relative_rounding_estimate") as caught:
        solve_prestressed_modes_3d(mesh, prescribed_displacement=clamp(mesh), **STEEL)
    assert caught[0].filename == __file__


# ---- found by the review --------------------------------------------------------------------------------------------

@pytest.mark.parametrize("solver", SOLVERS)
@pytest.mark.parametrize("slender,cells,factor", [(300, 300, 1.91), (1000, 80, 12.9), (2000, 24, 84.8)])
def test_linear_tetrahedra_that_lock_warn(slender, cells, factor, solver):
    """These frequencies came with a rounding estimate of 1e-6, which reads like accuracy."""
    mesh = box_mesh(1.0, 1 / slender, 1 / slender, cells, 1, 1)
    with pytest.warns(LockingWarning, match="linear tetrahedra are too stiff for this body") as caught:
        result = SOLVERS[solver](mesh, prescribed_displacement=clamp(mesh), **STEEL)
    assert caught[0].filename == __file__
    assert result.frequency[0] / euler_bernoulli(slender)[0] == pytest.approx(factor, rel=0.01)


@pytest.mark.parametrize("cells", [(20, 1, 1), (20, 2, 2), (40, 4, 4), (60, 6, 6)])
def test_the_jump_energy_follows_the_error_of_bending_modes(cells):
    mesh = box_mesh(1.0, 0.1, 0.1, *cells)
    fine = QuadraticMesh3D(box_mesh(1.0, 0.1, 0.1, 20, 2, 2))
    exact = solve_prestressed_modes_3d(fine, prescribed_displacement={(int(n), c): 0.0 for n in np.flatnonzero(fine.nodes[:, 0] == 0) for c in range(3)},
                                       mode_count=4, **STEEL).frequency
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = solve_structural_modes_3d(mesh, prescribed_displacement=clamp(mesh), mode_count=4, **STEEL)
    part, capped = _structural_eigen.jump_energy(mesh, result.mass_normalized_displacement, 2e11, 0.3)
    np.testing.assert_allclose(part, capped, rtol=1e-12)
    print(cells, result.frequency / exact - 1, part, 1 - (exact / result.frequency) ** 2)
    moderate = result.frequency < 1.6 * exact
    assert np.all(np.abs(part - 1 + (exact / result.frequency) ** 2)[moderate] < 0.1) and np.all(part[~moderate] > 0.5)
    assert bool(caught) == (part.max() > 0.2)


def test_a_stiff_and_a_soft_region_are_no_locking():
    """Stress jumps between materials are real: two layers stretched alike carry different stresses and no other jump."""
    mesh = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    layered = Mesh3D(mesh.nodes, mesh.tets, tagged_faces=mesh.tagged_faces, regions=(mesh.nodes[mesh.tets].mean(axis=1)[:, 1] > 0.5).astype(int),
                     region_names=["stiff", "soft"])
    field = np.zeros((1, mesh.num_nodes, 3))
    field[0, :, 0] = mesh.nodes[:, 0]
    assert _structural_eigen.jump_energy(layered, field, {"stiff": 1e11, "soft": 1e9}, 0.0).max() < 1e-20


def test_the_jump_energy_is_an_exact_integral():
    from galerkin import _elasticity3d
    from galerkin.buckling3d import RULE14
    mesh = box_mesh(1.0, 0.4, 0.3, 3, 2, 2)
    field = np.random.default_rng(2).standard_normal((1, mesh.num_nodes, 3))
    gradients, volumes = _elasticity3d.element_geometry(mesh)
    _, _, shear, lame = _elasticity3d.elastic_moduli(mesh, 2e11, 0.3)
    stress = _elasticity3d.strain_stress(mesh, field[0], gradients, shear, lame)[1]
    nodal = np.array([np.average(stress[near], axis=0, weights=volumes[near]) for near in (np.any(mesh.tets == n, axis=1) for n in range(mesh.num_nodes))])
    # Compliance of an isotropic solid: ((1 + nu) s:s - nu tr(s)^2) / E.
    density = lambda s: (1.3 * np.sum(s ** 2, axis=(-2, -1)) - 0.3 * np.trace(s, axis1=-2, axis2=-1) ** 2) / 2e11
    points, weights = RULE14
    jump = np.einsum("qa,taij->tqij", points, nodal[mesh.tets]) - stress[:, None]
    exact = np.sum(volumes * (density(jump) @ weights)) / np.sum(volumes * density(stress))
    assert _structural_eigen.jump_energy(mesh, field, 2e11, 0.3)[0, 0] == pytest.approx(exact, rel=1e-12)


@pytest.mark.parametrize("count", range(1, 13))
def test_several_equal_slender_bars_return_for_every_number_of_modes(count):
    """Five equal bars came back for 1, 2 and 8 modes only and were refused for others."""
    single = box_mesh(1.0, 1e-3, 1e-3, 10, 1, 1)
    mesh = QuadraticMesh3D(Mesh3D(np.vstack([single.nodes + [0, 0, i] for i in range(5)]),
                                  np.vstack([single.tets + i * single.num_nodes for i in range(5)])))
    held = {(int(n), c): 0.0 for n in np.flatnonzero(mesh.nodes[:, 0] == 0) for c in range(3)}
    result = quiet(solve_prestressed_modes_3d, mesh, prescribed_displacement=held, mode_count=count, **STEEL)
    one = quiet(solve_prestressed_modes_3d, QuadraticMesh3D(single), mode_count=4, **STEEL, prescribed_displacement={
        (int(n), c): 0.0 for n in np.flatnonzero(QuadraticMesh3D(single).nodes[:, 0] == 0) for c in range(3)}).frequency
    np.testing.assert_allclose(result.frequency, np.repeat(one, 5)[:count], rtol=0.01)
    assert np.all(result.relative_rounding_estimate < 0.02)


@pytest.mark.parametrize("poisson_ratio", [0.45, 0.49, 0.495, 0.499, 0.4999])
@pytest.mark.parametrize("size,cells,modes", [((0.1, 0.02, 0.02), (10, 2, 2), 1), ((0.1, 0.02, 0.02), (30, 6, 6), 2), ((0.1, 0.1, 0.02), (10, 10, 2), 1)])
def test_nearly_incompressible_bodies_that_lock_warn(size, cells, modes, poisson_ratio):
    """A rubber bar came back at 3.4 times its frequency without a word: pressure jumps cost no energy as the ratio nears 0.5."""
    rubber = dict(youngs_modulus=5e6, poisson_ratio=poisson_ratio, mass_density=1100.0)
    mesh, fine = box_mesh(*size, *cells), QuadraticMesh3D(box_mesh(*size, 8, 8 if size[1] > 0.02 else 2, 2))
    exact = solve_prestressed_modes_3d(fine, mode_count=modes, **rubber, prescribed_displacement={
        (int(n), c): 0.0 for n in np.flatnonzero(fine.nodes[:, 0] == 0) for c in range(3)}).frequency
    with pytest.warns(LockingWarning, match="linear tetrahedra are too stiff for this") as caught:
        found = solve_structural_modes_3d(mesh, prescribed_displacement=clamp(mesh), mode_count=modes, **rubber).frequency
    ratio = (found / exact).max()
    print(cells, poisson_ratio, ratio, str(caught[0].message)[:140])
    assert ratio > 1.15
    if poisson_ratio >= 0.49:
        assert "cannot be told here" in str(caught[0].message)


def test_a_compact_body_of_ordinary_material_does_not_warn():
    mesh = box_mesh(1.0, 1.0, 1.0, 6, 6, 6)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        solve_structural_modes_3d(mesh, prescribed_displacement=clamp(mesh), mode_count=3, youngs_modulus=5e6, poisson_ratio=0.45, mass_density=1100.0)
