# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Acceptance of galerkin.prestressed_modes3d. Criteria were fixed before the first 3D run.

One change was made after seeing results: the first runs held the bar axially at a corner of its end, where
the whole bar bounces axially on that point and one mode of each bending pair couples to the bounce (-2.5 %
in w^2 without a load). The bar is now held at the centre of its middle section; the criteria are unchanged.
"""
import numpy as np
import pytest

import buckling3d_cases as C
import prestressed_cases as P
from galerkin import _pencil3d, buckling3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.prestressed_modes3d import solve_prestressed_modes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.structural_modes3d import solve_structural_modes_3d

BUCKLING = C.engesser(20, "pinned-pinned")
RATIOS = (2.0, 0.0, -0.5, -0.9)
PAIRS = (1, 1, 2, 2)


def clamp(nodes):
    return {(int(i), c): 0.0 for i in nodes for c in range(3)}


def deviation(n, ratio):
    """(w^2 - w_beam^2) / w_beam^2(no force) of the two lowest bending pairs, L/b = 20."""
    force = ratio * BUCKLING
    reference = np.array([P.beam_omega2(20, k, force) for k in PAIRS])
    unloaded = np.array([P.beam_omega2(20, k, 0.0) for k in PAIRS])
    return (P.omega2(P.bar(20, n, force)[1]) - reference) / unloaded


def test_the_reference_beam_buckles_at_engesser_s_load():
    """Up to the factor 1 + sigma0/E on EI, which Engesser's column does not have."""
    strain = BUCKLING / (P.E * P.AREA)
    assert abs(P.beam_omega2(20, 1, -BUCKLING)) <= 1.1 * strain * P.beam_omega2(20, 1, 0.0)


@pytest.mark.parametrize("ratio", RATIOS)
def test_a_loaded_bar_follows_the_beam_at_the_middle_mesh(ratio):
    assert np.max(np.abs(deviation(2, ratio))) <= 1e-2


@pytest.mark.slow
@pytest.mark.parametrize("ratio", RATIOS)
def test_a_loaded_bar_converges_to_the_beam(ratio):
    values = [P.omega2(P.bar(20, n, ratio * BUCKLING)[1]) for n in (1, 2, 4)]
    reference = np.array([P.beam_omega2(20, k, ratio * BUCKLING) for k in PAIRS])
    unloaded = np.array([P.beam_omega2(20, k, 0.0) for k in PAIRS])
    assert np.max(np.abs(values[2] - reference) / unloaded) <= 1e-2
    for k in range(4):
        order, tail = C.order_and_tail([v[k] for v in values])
        assert order >= 3 and tail <= 1e-3, (k, order, tail)


def test_a_bar_near_the_string_limit():
    force = 0.01 * P.E * P.AREA
    result = P.bar(50, 2, force, count=6)[1]
    beam = np.sqrt([P.beam_omega2(50, k, force) for k in (1, 1, 2, 2, 3, 3)]) / (2 * np.pi)
    assert np.max(np.abs(result.frequency / beam - 1)) <= 5e-3


def test_the_frequency_vanishes_at_the_buckling_load():
    """Consistency with buckling3d (the same K and K_sigma), not an independent reference."""
    length = 20 * P.B
    mesh = QuadraticMesh3D.from_mesh(box_mesh(P.B, P.B, length, 1, 1, 20))
    pinned, free = P.bar_supports(mesh.nodes, length)
    critical = buckling3d.solve_linear_buckling_3d(
        mesh, youngs_modulus=P.E, poisson_ratio=P.NU, prescribed_displacement=pinned, prestress_displacement=free,
        traction={"z1": (0, 0, -1 / P.AREA), "z0": (0, 0, 1 / P.AREA)}).load_factor[0]
    unloaded = P.omega2(P.bar(20, 1, 0.0)[1])[0]
    ratio = P.omega2(P.bar(20, 1, -critical * (1 - 1e-6))[1])[0] / unloaded
    assert 0 < ratio <= 2e-6
    with pytest.raises(ValueError, match="at or above the buckling load"):
        P.bar(20, 1, -critical * (1 + 1e-6))


def test_a_held_warm_bar_equals_the_same_axial_force():
    length = 20 * P.B
    mesh = QuadraticMesh3D.from_mesh(box_mesh(P.B, P.B, length, 1, 1, 20))
    pinned, free = P.bar_supports(mesh.nodes, length)
    ends = np.r_[C.on_plane(mesh.nodes, 2, 0.0, length), C.on_plane(mesh.nodes, 2, length, length)]
    held = {**{k: v for k, v in free.items() if k[1] != 2}, **{(int(i), 2): 0.0 for i in ends}}
    rise = 0.5 * BUCKLING / (P.E * P.AREA * C.ALPHA)
    warm = solve_prestressed_modes_3d(
        mesh, prescribed_displacement=pinned, prestress_displacement=held, temperature=np.full(mesh.num_nodes, 300 + rise),
        stress_free_temperature=300.0, linear_expansion_coefficient=C.ALPHA, mode_count=4, **P.STEEL)
    np.testing.assert_allclose(P.omega2(warm), P.omega2(P.bar(20, 1, -0.5 * BUCKLING)[1]), rtol=1e-6)


def test_without_a_load_the_modes_are_those_of_structural_modes_3d():
    mesh = box_mesh(0.12, 0.018, 0.012, 16, 3, 3)
    given = dict(prescribed_displacement=clamp(mesh.boundary["x0"]), mode_count=6, **P.STEEL)
    np.testing.assert_allclose(solve_prestressed_modes_3d(mesh, **given).frequency,
                               solve_structural_modes_3d(mesh, **given).frequency, rtol=1e-9)


def cantilever(length, pressure, quadratic):
    """f L of a loaded cantilever whose moduli, loads and density are in units of ``pressure`` (E / rho fixed)."""
    mesh = box_mesh(6 * length, length, length, 8, 2, 2)
    mesh = QuadraticMesh3D.from_mesh(mesh) if quadratic else mesh
    result = solve_prestressed_modes_3d(
        mesh, youngs_modulus=2.1e11 * pressure, poisson_ratio=0.3, mass_density=7850 * pressure,
        prescribed_displacement=clamp(C.on_plane(mesh.nodes, 0, 0.0, 6 * length)),
        traction={"x1": (1e9 * pressure, 2e7 * pressure, 0)}, mode_count=6)
    assert np.max(result.relative_residual) <= 1e-9
    return result.frequency * length


@pytest.mark.parametrize("quadratic", [False, True], ids=["P1", "P2"])
def test_the_units_of_length_and_force_do_not_matter(quadratic):
    reference = cantilever(1.0, 1.0, quadratic)
    for length in (1e-9, 1e-6, 1e-3, 1e3):
        for force in (1e-9, 1.0, 1e3):
            np.testing.assert_allclose(cantilever(length, force / length ** 2, quadratic), reference, rtol=1e-8,
                                       err_msg=f"{length} m, {force} N")


@pytest.mark.parametrize("copies", [2, 5])
def test_every_copy_of_a_repeated_mode_is_returned(copies):
    block = box_mesh(6.0, 1.0, 1.0, 8, 2, 2)
    n = block.num_nodes
    several = Mesh3D(np.vstack([block.nodes + [0, 3.0 * i, 0] for i in range(copies)]),
                     np.vstack([block.tets + n * i for i in range(copies)]))
    given = dict(mode_count=2 * copies + 1, **P.STEEL)
    one = solve_prestressed_modes_3d(block, prescribed_displacement=clamp(block.boundary["x0"]), **given).frequency
    held = clamp(np.flatnonzero(several.nodes[:, 0] == 0))
    result = solve_prestressed_modes_3d(several, prescribed_displacement=held, **given)
    np.testing.assert_allclose(result.frequency, np.sort(np.repeat(one, copies))[:2 * copies + 1], rtol=1e-8)


def test_a_mode_lanczos_misses_is_found_by_the_count(monkeypatch):
    """The lowest pair is dropped from the first search; the count notices and the deflated search returns it."""
    original, calls = _pencil3d.eigsh, []

    def blind(matrix, k, **options):
        values, vectors = original(matrix, k=k + 1, **options)
        order = np.argsort(values)[1:] if not calls else np.argsort(values)[:k]
        calls.append(k)
        return values[order], vectors[:, order]

    reference = P.bar(20, 1, 0.0)[1].frequency
    monkeypatch.setattr(_pencil3d, "eigsh", blind)
    np.testing.assert_allclose(P.bar(20, 1, 0.0)[1].frequency, reference, rtol=1e-9)
    assert len(calls) == 2


@pytest.mark.parametrize("fault", ["stress", "sign", "mass"])
def test_injected_faults_break_the_beam_criterion(monkeypatch, fault):
    if fault == "mass":
        original = _pencil3d.scalar_mass
        monkeypatch.setattr(_pencil3d, "scalar_mass", lambda *a: 1.05 * original(*a))
    else:
        factor, original = (1.05 if fault == "stress" else -1.0), buckling3d.geometric_stiffness
        monkeypatch.setattr(buckling3d, "geometric_stiffness", lambda *a: factor * original(*a))
    assert np.max(np.abs(deviation(2, -0.5))) > 1e-2


def test_refusals():
    mesh = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    good = dict(youngs_modulus=1.0, poisson_ratio=0.2, mass_density=1.0,
                prescribed_displacement=clamp(mesh.boundary["x0"]))
    for change, message in (({"prescribed_displacement": {}}, "rigid-body"), ({"mode_count": 13}, "free displacement"),
                            ({"mass_density": 0.0}, "mass_density"), ({"stress_free_temperature": 300.0}, "temperature"),
                            ({"prescribed_displacement": {**good["prescribed_displacement"], (0, 0): 1.0}}, "zero")):
        with pytest.raises(ValueError, match=message):
            solve_prestressed_modes_3d(mesh, **{**good, **change})
    with pytest.raises(TypeError, match="Mesh3D"):
        solve_prestressed_modes_3d(None, **good)


# ---- the static state on its own supports (registered 2026-12-23 before the check was written: PS1, PS2, PS5)

def cantilever_then_clamped(quadratic, stress, static=True):
    """A bar pressed as a cantilever and then held at both ends; (result, dense count of the static negative eigenvalues)."""
    mesh = box_mesh(P.B, P.B, 12 * P.B, 1, 1, 12)
    mesh = QuadraticMesh3D.from_mesh(mesh) if quadratic else mesh
    foot = clamp(C.on_plane(mesh.nodes, 2, 0.0, 12 * P.B))
    both = {**foot, **clamp(C.on_plane(mesh.nodes, 2, 12 * P.B, 12 * P.B))}
    load = {"z1": (0.0, 0.0, stress)}
    result = solve_prestressed_modes_3d(mesh, prescribed_displacement=both, prestress_displacement=foot if static else None,
                                        traction=load, mode_count=2, **P.STEEL)
    material = dict(youngs_modulus=P.E, poisson_ratio=P.NU)
    sigma, _ = buckling3d.prestress_state(
        mesh, prestress_displacement=foot, traction=load, body_force_density=None, temperature=None,
        stress_free_temperature=None, linear_expansion_coefficient=None, **material)
    tangent = (buckling3d.elastic_stiffness(mesh, P.E, P.NU) + buckling3d.geometric_stiffness(mesh, sigma)).toarray()
    loose = np.setdiff1d(np.arange(len(tangent)), [3 * n + c for n, c in foot])
    return result, int(np.sum(np.linalg.eigvalsh(tangent[np.ix_(loose, loose)]) < 0))


@pytest.mark.parametrize("quadratic", [False, True], ids=["P1", "P2"])
def test_a_static_state_that_has_buckled_on_its_own_supports_is_counted(quadratic):
    mesh = box_mesh(P.B, P.B, 12 * P.B, 1, 1, 12)
    mesh = QuadraticMesh3D.from_mesh(mesh) if quadratic else mesh
    foot = clamp(C.on_plane(mesh.nodes, 2, 0.0, 12 * P.B))
    critical = buckling3d.solve_linear_buckling_3d(mesh, youngs_modulus=P.E, poisson_ratio=P.NU,
                                                   prescribed_displacement=foot, traction={"z1": (0, 0, -1.0)}).load_factor[0]
    counts = []
    for factor in (0.99, 1.01, 9.5):
        result, dense = cantilever_then_clamped(quadratic, -critical * factor)
        assert result.unstable_static_modes == dense, factor
        counts.append(dense)
    assert counts[0] == 0 < counts[1] < counts[2]


def test_static_supports_that_hold_all_the_vibration_s_need_no_factorization(monkeypatch):
    block = box_mesh(0.12, 0.018, 0.012, 10, 2, 2)
    foot = clamp(block.boundary["x0"])
    both = {**foot, **clamp(block.boundary["x1"])}
    given = dict(mode_count=2, body_force_density=(0.0, 0.0, 1e6), **P.STEEL)
    calls, original = [], _pencil3d.factorize
    monkeypatch.setattr(_pencil3d, "factorize", lambda m: calls.append(m.shape) or original(m))
    for static, extra in ((None, 0), (foot, 0), (both, 0)):
        calls.clear()
        assert solve_prestressed_modes_3d(block, prescribed_displacement=foot, prestress_displacement=static,
                                          **given).unstable_static_modes == 0
        assert len(calls) == 2 + extra                      # the solve's own: the stiffness and the count of modes
    calls.clear()
    solve_prestressed_modes_3d(block, prescribed_displacement=both, prestress_displacement=foot, **given)
    assert len(calls) == 3
