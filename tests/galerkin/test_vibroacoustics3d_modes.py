# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Coupled vibro-acoustic modes (stage 2): M1 against the exact frequencies of a clamped rod and a rigid-ended
water column, M2 against a dense eigensolve of a scikit-fem pencil, M3 the residual of every pair.

M1 uses the V1 box (0.1 m square, one cell across, lateral rollers on every solid node, u = 0 at x = 0): the
five lowest nonzero coupled frequencies 741.558286, 1480.100982, 2206.456604, 2852.147429 and 3226.041647 Hz
(uncoupled 750, 1500, 2250, 3000 Hz and the rod's 3098.9 Hz). The enclosed fluid also has a 0 Hz mode.
"""
import numpy as np
import pytest
from scipy.linalg import eig

from crosscheck import require_tool
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.vibroacoustics3d import solve_vibroacoustic_modes_3d
from test_crosscheck_skfem_vibroacoustics3d import DENSITY, POISSON, SOUND, YOUNG, build, reference
from vibroacoustics3d_cases import ROD_LENGTH, clamped_column_modes, two_region_box
from test_vibroacoustics3d_rod import LENGTH, MATERIAL, linear_of

EXACT = np.array([741.558286, 1480.100982, 2206.456604, 2852.147429, 3226.041647])


def test_m1_reference_roots_are_the_registered_numbers():
    assert np.allclose(clamped_column_modes(5), EXACT, rtol=0, atol=5e-7)


def column_modes(nx, order, size=1.0):
    linear = two_region_box(LENGTH * size, 0.1 * size, 0.1 * size, nx, 1, 1, ROD_LENGTH * size)
    mesh = linear if order == 1 else QuadraticMesh3D(linear)
    solid_nodes = np.unique(mesh.tets[np.asarray(linear_of(mesh).regions) == 0])
    support = {(int(n), a): 0.0 for n in solid_nodes for a in (1, 2)}
    support.update({(int(n), 0): 0.0 for n in solid_nodes if abs(mesh.nodes[n, 0]) <= 1e-12 * size})
    result = solve_vibroacoustic_modes_3d(mesh, **MATERIAL, prescribed_displacement=support, mode_count=6)
    assert result.frequency[0] < 1.0 / size, result.frequency                       # the enclosed fluid's 0 Hz mode
    return result


def m1_errors(nx, order):
    result = column_modes(nx, order)
    return np.abs(result.frequency[1:6] - EXACT) / EXACT, result


@pytest.mark.parametrize("order, levels, bound, min_order, order_pair", [
    (1, (48, 96), 5e-3, 1.8, (48, 96)), (2, (24, 48, 96), 1e-4, 3.5, (24, 48))])
def test_m1_coupled_column_frequencies(order, levels, bound, min_order, order_pair, record_property):
    errors = {nx: m1_errors(nx, order) for nx in levels}
    for nx, (error, result) in errors.items():
        print(f"M1 P{order} nx = {nx}: frequencies {result.frequency[1:6]}, relative errors {error}")
        assert np.all(result.relative_residual <= 1e-8), result.relative_residual       # M3
    observed = np.log2(np.max(errors[order_pair[0]][0]) / np.max(errors[order_pair[1]][0]))
    finest = np.max(errors[levels[-1]][0])
    print(f"M1 P{order}: finest max error {finest:.3e}, order {observed:.3f}")
    record_property("m1", {"finest": finest, "order": observed})
    assert finest <= bound, finest
    assert observed >= min_order, observed


@pytest.mark.parametrize("order", [1, 2])
def test_m2_modes_equal_a_dense_scikit_fem_pencil(order):
    sk = require_tool("scikit-fem")
    linear, mesh = build(order)
    # the pencil takes scikit-fem's volume and interface matrices only; its face terms are not used
    mats = reference(sk, linear, order, dict(specific_acoustic_impedance={"x1_fluid_b": 1.0}))[2]
    u, fluid_all = mats["u_free"], mats["p_free"]
    s = mats["coupling"][u][:, fluid_all].toarray()
    k = np.block([[mats["k_s"][u][:, u].toarray(), -s],
                  [np.zeros((fluid_all.size, u.size)), mats["k_f"][fluid_all][:, fluid_all].toarray()]])
    m = np.block([[mats["m_s"][u][:, u].toarray(), np.zeros((u.size, fluid_all.size))],
                  [s.T, mats["m_f"][fluid_all][:, fluid_all].toarray()]])
    d = 1.0 / np.sqrt(np.diag(m))
    values = eig(d[:, None] * k * d, d[:, None] * m * d, right=False)
    values = np.sort(values.real)
    reference_hz = np.sqrt(np.maximum(values[:6], 0.0)) / (2 * np.pi)
    support_nodes = np.unique(np.asarray(mesh.tagged_faces["x0_solid_a"]))
    result = solve_vibroacoustic_modes_3d(
        mesh, solid_region_names=["solid_a", "solid_b"], mass_density=DENSITY, youngs_modulus=YOUNG,
        poisson_ratio=POISSON, speed_of_sound=SOUND, mode_count=6,
        prescribed_displacement={(int(n), a): 0.0 for n in support_nodes for a in range(3)})
    print(f"M2 P{order}: ours {result.frequency}, scikit-fem {reference_hz}")
    assert np.all(result.relative_residual <= 1e-8), result.relative_residual           # M3
    scale = np.max(reference_hz)
    # The enclosed fluid's first mode is at 0 Hz: its frequency is the square root of a rounding-level
    # eigenvalue, so a relative frequency comparison is undefined there. The registration did not say how to
    # compare it; decided after the first run (post hoc interpretation): both must be below 1e-6 of the largest
    # of the six, and the five nonzero frequencies are compared as registered (relative <= 1e-8).
    zero = reference_hz <= 1e-6 * scale
    assert zero[0] and not zero[1:].any(), reference_hz
    assert result.frequency[0] <= 1e-6 * scale, result.frequency
    difference = np.abs(result.frequency[1:] - reference_hz[1:]) / reference_hz[1:]
    print(f"M2 P{order}: nonzero relative differences {difference}")
    assert np.all(difference <= 1e-8), difference


@pytest.mark.parametrize("exponent", [-30, -20, -10, 10])
def test_the_size_of_the_part_does_not_change_the_modes(exponent):
    """The coupled column 2^exponent times as large (registered 1e-9; the 0 Hz mode is left out, its frequency is round-off).

    The displacements used to drift without an error: by 4e-4 at 1 um and more than 1 at 1 nm."""
    size = 2.0**exponent
    a, b = column_modes(24, 1), column_modes(24, 1, size)
    assert np.max(np.abs(b.frequency[1:] * size / a.frequency[1:] - 1)) <= 1e-9
    for k in range(1, 6):
        p, q = a.acoustic_pressure[:, k], b.acoustic_pressure[:, k]          # both have a largest entry of 1
        sign = np.sign(p @ q)
        u, v = a.displacement[..., k], sign * b.displacement[..., k] / size
        assert np.max(np.abs(sign * q - p)) <= 1e-9
        assert np.max(np.abs(v - u)) <= 1e-9 * np.max(np.abs(u))
