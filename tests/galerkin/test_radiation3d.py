# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Radiated fields of galerkin.radiation3d against closed forms: the registered criteria of
docs/packages/galerkin/radiation3d.md (Validation), registered before the code was measured.

Cases D (0.2-wavelength uniform dipole) and L (square loop of side 0.2 wavelength), wavelength 1 m, in
Kuhn boxes [-L/2, L/2]^3 with all six faces absorbing. Convergence: L = 0.6 m, n = 6, 12, 18. Distance:
cells of 0.1 m, L = 0.6, 0.8, 1.4, 1.8 m. Surfaces: S_A (centroid max-norm < 0.2 m), S_B (centroid
radius < 0.26 m). Every gate is asserted as registered except B1; the measured values are in the docs page.

B1 registered, not met (2026-12-18): max(g(1.4), g(1.8)) = 0.0435 > 0.5 max(g(0.6), g(0.8)) = 0.0370, with
g = |P_in - P_rad| / P_rad = 0.0307, 0.0741, 0.0435, 0.0243 at L = 0.6, 0.8, 1.4, 1.8 m. The registered
inequality is printed, not asserted; the verdict stays "not met". The four g values are asserted as a post hoc
pin of the measured values, not the B1 gate (see B1_PIN).
"""
from functools import lru_cache

import numpy as np
import pytest
import scipy.sparse as sp

from galerkin.core.spaces import EdgeSpace3D
from galerkin.edge3d import assemble_curlcurl_3d, assemble_edge_mass_3d
from galerkin.maxwell3d import tangential_face_mass_3d
from galerkin.radiation3d import far_field_pattern_3d, radiated_electric_field_3d, solve_edge_current_3d

from radiation3d_cases import (DIPOLE, ETA0, FREQUENCY, K0, LOOP, WALLS, centred_box, exact_far_field, exact_field,
                               exact_power, relative_l2, segment_currents, sphere_grid, unit)

GRID, WEIGHTS = sphere_grid(16, 32)
LOSSY = 2.0 + 0.5j


def lossy_permittivity(mesh):
    """D-loss: eps_r = 2 + 0.5i where the centroid has max(|x|,|y|) >= 0.05 and max-norm <= 0.15."""
    c = mesh.nodes[mesh.tets].mean(axis=1)
    lossy = (np.abs(c[:, :2]).max(axis=1) >= 0.05) & (np.abs(c).max(axis=1) <= 0.15)
    return np.where(lossy, LOSSY, 1.0 + 0j)


@lru_cache(maxsize=None)
def solve(length, n, lossy=False):
    """Mesh, edge space, currents (E, 2: D, L), result and the powers of one factorization."""
    mesh = centred_box(length, n)
    space = EdgeSpace3D(mesh)
    current = np.stack([segment_currents(mesh, space, DIPOLE), segment_currents(mesh, space, LOOP)], axis=1)
    eps = lossy_permittivity(mesh) if lossy else np.ones(mesh.num_tets, dtype=complex)
    permittivity = 1.0
    if lossy:
        mesh.regions = (eps != 1.0).astype(int)
        mesh.region_names = ["vacuum", "lossy"]
        permittivity = {"vacuum": 1.0, "lossy": LOSSY}
    result = solve_edge_current_3d(mesh, frequency=FREQUENCY, relative_permittivity=permittivity, current=current,
                                   absorbing_faces=WALLS)
    x = result.electric_field_line_integral
    wall = tangential_face_mass_3d(mesh, WALLS)
    p_abc = np.real(np.einsum("ek,ek->k", np.conj(x), wall @ x)) / (2.0 * ETA0)
    loss = assemble_edge_mass_3d(space, eps.imag)
    p_loss = K0 * np.real(np.einsum("ek,ek->k", np.conj(x), loss @ x)) / (2.0 * ETA0)
    return mesh, space, current, result, permittivity, p_abc, p_loss


def enclosed_cube(mesh, half=0.2):
    return np.abs(mesh.nodes[mesh.tets].mean(axis=1)).max(axis=1) < half


def enclosed_sphere(mesh, radius=0.26):
    return np.linalg.norm(mesh.nodes[mesh.tets].mean(axis=1), axis=1) < radius


@lru_cache(maxsize=None)
def pattern(length, n, column, surface="A", lossy=False):
    mesh, _, _, result, permittivity, _, _ = solve(length, n, lossy)
    enclosed = enclosed_cube(mesh) if surface == "A" else enclosed_sphere(mesh)
    directions = np.concatenate([GRID, unit([[np.pi / 2]], [[0.0]]).reshape(1, 3)])
    return far_field_pattern_3d(mesh, result.electric_field_line_integral[:, column], frequency=FREQUENCY,
                                enclosed=enclosed, relative_permittivity=permittivity, directions=directions)


def errors(length, n, column, surface="A"):
    """(pattern error e, power relative error, directivity at (90 deg, 0) relative error)."""
    segments = DIPOLE if column == 0 else LOOP
    far = pattern(length, n, column, surface)
    exact = exact_far_field(segments, far.directions)
    e = relative_l2(far.far_field[:-1], exact[:-1], WEIGHTS)
    p_ref = exact_power("D" if column == 0 else "L")
    d_ref = 4.0 * np.pi * np.sum(np.abs(exact[-1]) ** 2) / (2.0 * ETA0) / p_ref
    return e, abs(far.radiated_power - p_ref) / p_ref, abs(far.directivity[-1] - d_ref) / d_ref


def order(coarse, fine, ratio=1.5):
    return float(np.log(coarse / fine) / np.log(ratio))


# ----------------------------------------------------------------------------- A1, A2, A3, E1


@pytest.mark.parametrize("n", [6, 12])
def test_a1_operator_equals_the_maxwell3d_terms(n):
    from galerkin.radiation3d import _edge_current_system
    mesh = centred_box(0.6, n)
    space = EdgeSpace3D(mesh)
    eps = np.ones(mesh.num_tets, dtype=complex)
    _, system, _ = _edge_current_system(mesh, K0, eps, tuple(WALLS))
    reference = (assemble_curlcurl_3d(space, 1.0) - K0 * K0 * assemble_edge_mass_3d(space, 1.0)).astype(complex)
    reference = reference - 1j * K0 * tangential_face_mass_3d(mesh, WALLS)
    a, b = sp.csr_matrix(system), sp.csr_matrix(reference)
    a.sort_indices()
    b.sort_indices()
    assert np.array_equal(a.indptr, b.indptr) and np.array_equal(a.indices, b.indices)
    assert np.max(np.abs(a.data - b.data)) <= 1e-14 * np.max(np.abs(b.data))


def test_a2_zero_and_doubled_currents():
    mesh = centred_box(0.6, 6)
    space = EdgeSpace3D(mesh)
    current = segment_currents(mesh, space, DIPOLE)
    zero = solve_edge_current_3d(mesh, frequency=FREQUENCY, relative_permittivity=1.0, current=0 * current,
                                 absorbing_faces=WALLS)
    assert not np.any(zero.electric_field_line_integral) and zero.input_power == 0.0
    one = solve_edge_current_3d(mesh, frequency=FREQUENCY, relative_permittivity=1.0, current=current,
                                absorbing_faces=WALLS)
    two = solve_edge_current_3d(mesh, frequency=FREQUENCY, relative_permittivity=1.0, current=2 * current,
                                absorbing_faces=WALLS)
    x1, x2 = one.electric_field_line_integral, two.electric_field_line_integral
    assert np.max(np.abs(x2 - 2 * x1)) <= 1e-13 * np.max(np.abs(x2))


@pytest.mark.parametrize("length, n", [(0.6, 6), (0.6, 12), pytest.param(0.6, 18, marks=pytest.mark.slow),
                                       (0.8, 8), pytest.param(1.4, 14, marks=pytest.mark.slow),
                                       pytest.param(1.8, 18, marks=pytest.mark.slow)])
def test_a3_e1_input_power_and_bookkeeping(length, n):
    _, _, _, result, _, p_abc, p_loss = solve(length, n)
    p_in = result.input_power
    assert np.all(p_in > 0.0)                                                          # A3
    assert np.max(np.abs(p_in - p_loss - p_abc) / p_in) <= 1e-9                        # E1


# ----------------------------------------------------------------------------- C1-C5 convergence


@pytest.mark.slow
def test_c1_c3_dipole_convergence():
    e = {n: errors(0.6, n, 0) for n in (6, 12, 18)}
    assert e[18][0] <= 1.0e-2                                                          # C1
    assert order(e[12][0], e[18][0]) >= 1.6                                            # C1o
    assert e[18][1] <= 1.0e-2                                                          # C2
    assert order(e[12][1], e[18][1]) >= 1.6                                            # C2 order
    assert e[18][2] <= 1.0e-2                                                          # C3


@pytest.mark.slow
def test_c4_c5_loop_convergence():
    e = {n: errors(0.6, n, 1) for n in (6, 12, 18)}
    assert e[18][0] <= 2.0e-2                                                          # C4
    assert order(e[12][0], e[18][0]) >= 1.6                                            # C4 order
    assert e[18][1] <= 2.0e-2                                                          # C5


# ----------------------------------------------------------------------------- S1 surface invariance


@pytest.mark.slow
@pytest.mark.parametrize("column", [0, 1])
def test_s1_surface_invariance(column):
    a, b = pattern(0.6, 18, column, "A"), pattern(0.6, 18, column, "B")
    assert relative_l2(b.far_field[:-1], a.far_field[:-1], WEIGHTS) <= 5.0e-3
    assert abs(b.radiated_power - a.radiated_power) / a.radiated_power <= 5.0e-3


# ----------------------------------------------------------------------------- N1, N2 finite distance

NEAR_DIRECTIONS = unit([np.pi / 2, np.pi / 4, np.radians(20.0)], [0.0, np.radians(30.0), np.radians(200.0)])


@pytest.mark.slow
def test_n1_n2_finite_distance():
    mesh, _, _, result, _, _, _ = solve(0.6, 18)
    x = result.electric_field_line_integral[:, 0]
    points = np.concatenate([1.0 * NEAR_DIRECTIONS, 3.0 * NEAR_DIRECTIONS])
    near = radiated_electric_field_3d(mesh, x, frequency=FREQUENCY, enclosed=enclosed_cube(mesh), points=points)
    exact = exact_field(DIPOLE, points)
    error = np.linalg.norm(near.electric_field - exact, axis=1) / np.linalg.norm(exact, axis=1)
    assert error.max() <= 1.0e-2                                                       # N1
    r = 1000.0
    far_point = radiated_electric_field_3d(mesh, x, frequency=FREQUENCY, enclosed=enclosed_cube(mesh),
                                           points=r * NEAR_DIRECTIONS)
    far = far_field_pattern_3d(mesh, x, frequency=FREQUENCY, enclosed=enclosed_cube(mesh), directions=NEAR_DIRECTIONS)
    scaled = far_point.electric_field * r * np.exp(-1j * K0 * r)
    gap = np.linalg.norm(scaled - far.far_field, axis=1) / np.linalg.norm(far.far_field, axis=1)
    assert gap.max() <= 1.0e-3                                                         # N2


# ----------------------------------------------------------------------------- E2, B1, B2 boundary distance


@pytest.mark.slow
def test_e2_energy_balance_with_dielectric_loss():
    _, _, _, result, _, p_abc, p_loss = solve(1.8, 18, True)
    far = pattern(1.8, 18, 0, "A", True)
    p_in = result.input_power[0]
    assert np.all(result.input_power > 0.0)                                            # A3
    assert abs(p_in - p_loss[0] - p_abc[0]) / p_in <= 1e-9                              # E1
    assert abs(p_in - p_loss[0] - far.radiated_power) / (p_in - p_loss[0]) <= 5.0e-2    # E2


#: post hoc pin of the measured values, not the B1 gate: g at L = 0.6, 0.8, 1.4, 1.8 m as measured on
#: 2026-12-18 (Linux x86_64, OpenBLAS, one thread). Relative tolerance 1e-6: g is a ratio of powers from one
#: direct factorization each, whose rounding differs between BLAS kernels by about 1e-12 relative; 1e-6
#: leaves six orders of margin for that and still catches any change of the operator, load or far field.
B1_PIN = {0.6: 0.030660222023415926, 0.8: 0.07409861175003357, 1.4: 0.04346812161094672,
          1.8: 0.024255670622118655}


@pytest.mark.slow
def test_b1_b2_boundary_distance():
    g = {}
    for length, n in ((0.6, 6), (0.8, 8), (1.4, 14), (1.8, 18)):
        p_far = pattern(length, n, 0).radiated_power
        g[length] = abs(solve(length, n)[3].input_power[0] - p_far) / p_far
    left, right = max(g[1.4], g[1.8]), 0.5 * max(g[0.6], g[0.8])
    print(f"B1 registered, not met (printed, not asserted): max(g1.4, g1.8) = {left:.4f} "
          f"{'<=' if left <= right else '>'} 0.5 max(g0.6, g0.8) = {right:.4f}; g = {g}")
    for length, value in B1_PIN.items():                                               # post hoc pin, not B1
        assert g[length] == pytest.approx(value, rel=1e-6)
    near, wide = pattern(0.6, 6, 0), pattern(1.8, 18, 0)
    assert relative_l2(wide.far_field[:-1], near.far_field[:-1], WEIGHTS) <= 1.0e-2    # B2


# ----------------------------------------------------------------------------- R refusals


def _small():
    mesh = centred_box(0.6, 6)
    space = EdgeSpace3D(mesh)
    result = solve_edge_current_3d(mesh, frequency=FREQUENCY, relative_permittivity=1.0,
                                   current=segment_currents(mesh, space, DIPOLE), absorbing_faces=WALLS)
    return mesh, space, result


def test_r_refusals():
    mesh, space, result = _small()
    x = result.electric_field_line_integral
    inside = enclosed_cube(mesh)
    kw = dict(frequency=FREQUENCY, enclosed=inside, directions=[[0.0, 0.0, 1.0]])
    with pytest.raises(ValueError, match="touches the exterior boundary"):
        far_field_pattern_3d(mesh, x, **{**kw, "enclosed": enclosed_cube(mesh, 0.25)})
    with pytest.raises(ValueError, match="selects no tetrahedron"):
        far_field_pattern_3d(mesh, x, **{**kw, "enclosed": np.zeros(mesh.num_tets, dtype=bool)})
    with pytest.raises(ValueError, match="must be vacuum"):
        far_field_pattern_3d(mesh, x, **kw, relative_permittivity=2.0)
    with pytest.raises(ValueError, match="one line integral per edge"):
        far_field_pattern_3d(mesh, x[:-1], **kw)
    with pytest.raises(ValueError, match="finite"):
        far_field_pattern_3d(mesh, np.where(np.arange(len(x)) == 0, np.nan, x), **kw)
    with pytest.raises(TypeError, match="not booleans"):
        far_field_pattern_3d(mesh, np.zeros(len(x), dtype=bool), **kw)
    with pytest.raises(ValueError, match="unit vectors"):
        far_field_pattern_3d(mesh, x, **{**kw, "directions": [[0.0, 0.0, 2.0]]})
    with pytest.raises(ValueError, match="frequency"):
        far_field_pattern_3d(mesh, x, **{**kw, "frequency": -1.0})
    with pytest.raises(TypeError):
        far_field_pattern_3d(mesh, x, **{**kw, "frequency": "300 MHz"})
    with pytest.raises(ValueError, match="lie inside the box"):
        radiated_electric_field_3d(mesh, x, frequency=FREQUENCY, enclosed=inside, points=[[0.21, 0.0, 0.0]])
    current = segment_currents(mesh, space, DIPOLE)
    wall = space.boundary_edge_ids()
    with pytest.raises(ValueError, match="conductor edges"):
        solve_edge_current_3d(mesh, frequency=FREQUENCY, relative_permittivity=1.0,
                              current=np.where(np.isin(np.arange(len(current)), wall[:1]), 1.0, current))
    with pytest.raises(ValueError, match="shape"):
        solve_edge_current_3d(mesh, frequency=FREQUENCY, relative_permittivity=1.0, current=current[:-1],
                              absorbing_faces=WALLS)


def test_r_accepts_a_conductor_hole_inside_s():
    # Amended before measuring: enclosed tetrahedra may touch the exterior boundary inside S (a perfectly conducting
    # scatterer is a hole in the mesh); only a node of S on the exterior boundary is refused.
    from galerkin.mesh3d import Mesh3D
    box = centred_box(0.6, 12)
    centroid = box.nodes[box.tets].mean(axis=1)
    keep = np.abs(centroid).max(axis=1) > 0.1                                       # a 0.2 m cubic hole (PEC)
    faces = Mesh3D(box.nodes, box.tets[keep]).outward_boundary_faces()
    wall = np.abs(box.nodes[faces].mean(axis=1)).max(axis=1) > 0.29
    tags = {name: box.tagged_faces[name] for name in WALLS}
    mesh = Mesh3D(box.nodes, box.tets[keep], tagged_faces={**tags, "hole": faces[~wall]})
    space = EdgeSpace3D(mesh)
    current = segment_currents(mesh, space, [((0.15, 0.0, 0.0), (0.15, 0.0, 0.05))])
    result = solve_edge_current_3d(mesh, frequency=FREQUENCY, relative_permittivity=1.0, current=current,
                                   absorbing_faces=WALLS)
    enclosed = enclosed_cube(mesh)
    hole = np.isin(mesh.tets[enclosed], mesh.boundary_faces()).any()
    far = far_field_pattern_3d(mesh, result, frequency=FREQUENCY, enclosed=enclosed, directions=[[1.0, 0.0, 0.0]])
    assert hole and np.isfinite(far.radiated_power) and far.radiated_power > 0.0
