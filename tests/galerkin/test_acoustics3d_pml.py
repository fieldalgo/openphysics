# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cartesian box PML for galerkin.acoustics3d against closed forms (registration v3, revisions 1-4).

The registered settings and mesh hashes, the closed forms of cases (a) and (c), and criterion (d) were
committed before the PML code. (d) is the bit-unchanged record of the code without a PML, taken from
the base commit with OMP_NUM_THREADS = OPENBLAS_NUM_THREADS = MKL_NUM_THREADS = 1 on
Linux x86_64, CPython 3.12. (d) compares, with ==, the SHA-256 of the tube pressure arrays (P1 N = 20,
P2 N = 10, Z = rho c) and of the stiffness and mass matrices the mode solver assembles on the box meshes
(P1 and P2, s = 2; CSR data, int64 indices and int64 indptr). The mode frequencies themselves are not
compared bitwise: the eigensolver starts from a random vector (revision 1 of the registration).
Revision 3 lets the velocity face of case (c) cross the side layers, its load weighted by the tangential
stretchings, and adds injection 5. The engine follows: refusals, the quadrature rules, the five
injections (asserted before the criteria) and criteria (a) and (c).
"""
import functools
import hashlib

import numpy as np
import pytest

from galerkin import acoustics3d as ac
from galerkin.mesh3d import box_mesh
from test_acoustics3d import (C, K_TUBE, LX, LY, LZ, RHO, RHO_C, V0, canonical_sha256, space,
                              tube_solve)

# ---------------------------------------------------------------- registered settings

TUBE_X, PML_D, SIDE_D = 1.0, 0.25, 0.05                  # physical tube x in [0, 1], end layer to 1.25
SIGMA_END = 3 * C * np.log(100.0) / (2 * PML_D)          # |R_c| = exp(-2 sigma_max d / (3 c)) = 1e-2
SIGMA_SIDE = 3 * C * np.log(100.0) / (2 * SIDE_D)
R_C = 1e-2
FREQUENCIES_A = (343.0, 686.0)
FREQUENCY_C = 343.0
LEVELS = {1: (2, 4, 8), 2: (1, 2, 4)}

HASHES = {"a": {1: "e7d031eb556b4e9f2c1aa28d53d1ab459f8939d68c6cabdc1cd430b20c6b2179",
                2: "87aa6482984f92c5199a52eb3da725b800bb19d548133bf5cf84ace270470901",
                4: "e671510126cfdb0bbf4b7df1023b3bd4e9ee0df1bbf27b1ac0ef1abe4f308201",
                8: "15a5bf6f27c9eff67d6ddbb7037e32a4600e1443639e94f6049267127f85163a"},
          "c": {1: "a403b22ae5d714ad7fc397d2cc2f0ebd717cc51d84734c0329d4bbdca158e277",
                2: "b2b88779cf2c0e8374fbd5c9f11ec27e698002c2c1bcd2fd98757c75e53bd9c6",
                4: "b69c4cda62bdcd54311f6c69c0f5472dca4dad77f8e0d9bcf4508a55c9134e00",
                8: "44b73deeae1d1bd86e0afdfe0a2cbd2be35c7a19fd68e77c84ce238617bb4bf8"}}


def pml_mesh(case, m):
    side, n = (0.1, 2) if case == "a" else (0.15, 3)
    return box_mesh(TUBE_X + PML_D, side, side, 25 * m, n * m, n * m)


# ---------------------------------------------------------------- closed forms

def stretched_x(x, omega):
    """X(x) = x + (i/omega) int_1^x sigma, sigma = sigma_max ((x - 1)/d)^2 beyond x = 1."""
    x = np.asarray(x, dtype=float)
    xi = np.clip(x - TUBE_X, 0.0, None)
    return x + 1j / omega * SIGMA_END * xi ** 3 / (3 * PML_D ** 2)


def tube_amplitudes(f):
    """A, B of p = A e^{ikX} + B e^{-ikX}: velocity v0 into the tube at x = 0, rigid wall at x = 1.25.

    At x = 0 (outward normal -x, v_n = -v0): dp/dx = i omega rho v0, so A - B = rho c v0. At the wall,
    dp/dX = 0 at X_L = X(1.25): B = A e^{2 i k X_L}.
    """
    omega = 2 * np.pi * f
    k = omega / C
    xl = stretched_x(TUBE_X + PML_D, omega)
    a = RHO_C * V0 / (1 - np.exp(2j * k * xl))
    return a, a * np.exp(2j * k * xl)


def tube_pressure(x, f):
    """The continuous PML solution, also inside the side and corner layers of case (c)."""
    omega = 2 * np.pi * f
    k = omega / C
    a, b = tube_amplitudes(f)
    xs = stretched_x(x, omega)
    return a * np.exp(1j * k * xs) + b * np.exp(-1j * k * xs)


@pytest.mark.parametrize("f", sorted({*FREQUENCIES_A, FREQUENCY_C}))
def test_closed_form_satisfies_its_conditions(f):
    omega = 2 * np.pi * f
    k = omega / C
    a, b = tube_amplitudes(f)
    assert a - b == pytest.approx(RHO_C * V0, rel=1e-13, abs=0)
    assert abs(b) / abs(a) == pytest.approx(R_C, rel=1e-12, abs=0)          # |R_c| = 1e-2
    xl = stretched_x(TUBE_X + PML_D, omega)
    assert abs(a * np.exp(1j * k * xl) - b * np.exp(-1j * k * xl)) <= 1e-12 * abs(a)   # dp/dX = 0
    x = np.linspace(0.0, TUBE_X, 11)
    p = tube_pressure(x, f)                                                  # no stretching in [0, 1]
    assert np.allclose(p, a * np.exp(1j * k * x) + b * np.exp(-1j * k * x), rtol=1e-14, atol=0)


# ---------------------------------------------------------------- mesh hashes

@pytest.mark.parametrize("case,m", [(c, m) for c in ("a", "c") for m in (1, 2, 4)])
def test_registered_mesh_hashes(case, m):
    assert canonical_sha256(pml_mesh(case, m)) == HASHES[case][m]


@pytest.mark.slow
@pytest.mark.parametrize("case", ["a", "c"])
def test_registered_mesh_hashes_finest(case):
    assert canonical_sha256(pml_mesh(case, 8)) == HASHES[case][8]


# ---------------------------------------------------------------- (d) bit-unchanged without a PML

TUBE_SHA = {1: "11cdbdab93a19bc91bb460e7ae68cb39f6fe5b8cf97aa185e15b6c96fa96a01d",
            2: "ff46f11b67bae69cc5b38ee7268535e57bf55976706d10f4046a7dbde2dd6896"}
MATRIX_SHA = {1: ("0eb6f254dee9b1a7e74fa7cbe18d1b1ad893f50c5289d901258b77f9a99d79b3",
                  "e646e0f603da786ae3276bbf66b9c348a82da051b3885fb9ea026d04976a0849"),
              2: ("9786b44ff7590a85eec51385ab83a7b365de5a89557e7c966641b0de80a1d9bc",
                  "496ca681f5c543eccbf02ef7c7cf269fb504419b85eb6e2de86b2f18ff237ec1")}


def csr_sha256(matrix):
    m = matrix.tocsr()
    return hashlib.sha256(m.data.tobytes() + m.indices.astype(np.int64).tobytes()
                          + m.indptr.astype(np.int64).tobytes()).hexdigest()


@pytest.mark.parametrize("order,n", [(1, 20), (2, 10)])
def test_d_tube_pressure_bit_unchanged(order, n):
    _, p = tube_solve(n, order, K_TUBE, RHO_C)
    assert hashlib.sha256(np.ascontiguousarray(p).tobytes()).hexdigest() == TUBE_SHA[order]


# Post-hoc (portability): the recorded digests above are a bit-for-bit record on Linux x86_64, CPython 3.12,
# one thread, and are kept as they are; on another platform or BLAS build they can fail without any change of
# the code. The checks below hold on any platform: without a PML the solver takes the code path of the base
# commit (the PML functions are never called), and an explicit pml=None gives the same bits as no pml argument.

@pytest.mark.parametrize("order,n", [(1, 20), (2, 10)])
def test_d_without_pml_never_calls_the_pml_code(monkeypatch, order, n):
    def refuse(*args, **kwargs):
        raise AssertionError("a PML function ran without a PML")
    for name in ("_pml_setup", "_pml_matrices", "_stretch", "_velocity_faces_in_layer", "_layer_face_load"):
        monkeypatch.setattr(ac, name, refuse)
    tube_solve(n, order, K_TUBE, RHO_C)


@pytest.mark.parametrize("order,n", [(1, 20), (2, 10)])
def test_d_explicit_none_equals_no_pml_argument(order, n):
    mesh = space(box_mesh(1.0, 0.1, 0.1, n, 1, 1), order)
    kwargs = dict(frequency=K_TUBE * C / (2 * np.pi), mass_density=RHO, speed_of_sound=C,
                  outward_normal_velocity={"x0": -V0}, specific_acoustic_impedance={"x1": RHO_C})
    default = ac.solve_acoustic_pressure_3d(mesh, **kwargs).acoustic_pressure
    explicit = ac.solve_acoustic_pressure_3d(mesh, pml=None, **kwargs).acoustic_pressure
    assert np.array_equal(default, explicit)
    assert np.array_equal(default, tube_solve(n, order, K_TUBE, RHO_C)[1])


@pytest.mark.parametrize("order,cells", [(1, (10, 8, 6)), (2, (5, 4, 3))])
def test_d_mode_matrices_bit_unchanged(order, cells):
    mesh = space(box_mesh(LX, LY, LZ, *(c * 2 for c in cells)), order)
    linear, quad, _ = ac._space(mesh)
    rho, c = ac._material(linear, RHO, C)
    stiffness, mass = ac._matrices(linear, quad, rho, c)
    assert (csr_sha256(stiffness), csr_sha256(mass)) == MATRIX_SHA[order]


# ---------------------------------------------------------------- the engine

def end_layer():
    return ac.PMLBox(lower_corner_position=(0.0, 0.0, 0.0), upper_corner_position=(TUBE_X, 0.1, 0.1),
                     pml_thickness={"x1": PML_D}, pml_absorption_rate={"x1": SIGMA_END})


def box_layer():
    return ac.PMLBox(lower_corner_position=(0.0, 0.0, 0.0), upper_corner_position=(TUBE_X, 0.1, 0.1),
                     pml_thickness={"x1": PML_D, "y1": SIDE_D, "z1": SIDE_D},
                     pml_absorption_rate={"x1": SIGMA_END, "y1": SIGMA_SIDE, "z1": SIGMA_SIDE})


def pml_solve(case, m, order, f):
    mesh = space(pml_mesh(case, m), order)
    p = ac.solve_acoustic_pressure_3d(mesh, frequency=f, mass_density=RHO, speed_of_sound=C,
                                      outward_normal_velocity={"x0": -V0},
                                      pml=end_layer() if case == "a" else box_layer()).acoustic_pressure
    return mesh.nodes, p


def fit_reflection(x, p, k):
    """The registered three-parameter fit over x in [0.2, 0.8]: (k_h, B/A at k_h, bracket flag)."""
    sel = (x >= 0.2 - 1e-12) & (x <= 0.8 + 1e-12)
    xs, ps = x[sel], p[sel]

    def least_squares(kappa):
        basis = np.column_stack([np.exp(1j * kappa * xs), np.exp(-1j * kappa * xs)])
        coef = np.linalg.lstsq(basis, ps, rcond=None)[0]
        return coef, np.linalg.norm(basis @ coef - ps)

    lo, hi = 0.95 * k, 1.05 * k
    g = (np.sqrt(5.0) - 1.0) / 2.0
    c1, c2 = hi - g * (hi - lo), lo + g * (hi - lo)
    f1, f2 = least_squares(c1)[1], least_squares(c2)[1]
    for _ in range(200):
        if f1 < f2:
            hi, c2, f2 = c2, c1, f1
            c1 = hi - g * (hi - lo)
            f1 = least_squares(c1)[1]
        else:
            lo, c1, f1 = c1, c2, f2
            c2 = lo + g * (hi - lo)
            f2 = least_squares(c2)[1]
    k_h = 0.5 * (lo + hi)
    coef = least_squares(k_h)[0]
    at_bracket = min(k_h - 0.95 * k, 1.05 * k - k_h) <= 1e-9 * k
    return k_h, coef[1] / coef[0], at_bracket


def reflection_error(case, m, order, f):
    """Signed relative error (|R_h| - |R_c|) / |R_c|, with k_h and the bracket flag."""
    nodes, p = pml_solve(case, m, order, f)
    k = 2 * np.pi * f / C
    k_h, ratio, at_bracket = fit_reflection(nodes[:, 0], p, k)
    return (abs(ratio) - R_C) / R_C, k_h, at_bracket


def field_error(m, order):
    nodes, p = pml_solve("c", m, order, FREQUENCY_C)
    exact = tube_pressure(nodes[:, 0], FREQUENCY_C)
    return float(np.linalg.norm(p - exact) / np.linalg.norm(exact))


def test_grundmann_moeller_rules_are_exact_to_their_degree():
    from itertools import product
    from math import factorial
    for s, count in ((2, 15), (4, 70)):
        bary, weights = ac._grundmann_moeller(s)
        assert bary.shape == (count, 4) and np.allclose(bary.sum(axis=1), 1.0, rtol=0, atol=1e-15)
        for e in product(range(2 * s + 2), repeat=4):
            if sum(e) <= 2 * s + 1:
                exact = 6.0 * np.prod([factorial(k) for k in e]) / factorial(sum(e) + 3)
                quad = np.sum(weights * np.prod(bary ** np.array(e), axis=1))
                assert quad == pytest.approx(exact, rel=1e-13, abs=0)


def test_pml_refusals():
    mesh = pml_mesh("a", 1)
    kwargs = dict(frequency=343.0, mass_density=RHO, speed_of_sound=C, outward_normal_velocity={"x0": -V0})

    def box(upper=(TUBE_X, 0.1, 0.1), thickness=None, rate=None):
        return ac.PMLBox(lower_corner_position=(0.0, 0.0, 0.0), upper_corner_position=upper,
                         pml_thickness={"x1": PML_D} if thickness is None else thickness,
                         pml_absorption_rate={"x1": SIGMA_END} if rate is None else rate)

    for thickness, rate in (({"x1": 0.0}, None), (None, {"x1": -1.0}), ({"x1": PML_D}, {"y1": SIGMA_END}),
                            ({"top": PML_D}, {"top": SIGMA_END}), ({}, {})):
        with pytest.raises(ValueError):                           # nonpositive, mismatched, unknown, empty
            box(thickness=thickness, rate=rate)
    with pytest.raises(ValueError):
        box(upper=(TUBE_X, 0.1, 0.0))                             # corners not ordered
    with pytest.raises(TypeError):
        box(upper=(TUBE_X, 0.1))
    with pytest.raises(TypeError):
        ac.PMLBox((0.0, 0.0, 0.0), (TUBE_X, 0.1, 0.1), {"x1": PML_D}, {"x1": SIGMA_END})   # keywords only
    for pml in (box(thickness={"x1": 0.2}),                                  # thickness is not the extent
                box(upper=(TUBE_X, 0.2, 0.1)),                               # inner box outside the mesh
                box(upper=(TUBE_X, 0.08, 0.1)),                              # mesh beyond y1 without a layer
                box(upper=(1.25, 0.1, 0.1))):                                # x1 layer of zero extent
        with pytest.raises(ValueError):
            ac.solve_acoustic_pressure_3d(mesh, pml=pml, **kwargs)
    with pytest.raises(TypeError):
        ac.solve_acoustic_pressure_3d(mesh, pml=(0, 1), **kwargs)
    with pytest.raises(ValueError, match="inside the PML layer"):                 # x1 lies in the layer
        ac.solve_acoustic_pressure_3d(mesh, pml=end_layer(), specific_acoustic_impedance={"x1": RHO_C},
                                      **kwargs)
    with pytest.raises(ValueError, match="tangential"):                          # x1: layer along its normal
        ac.solve_acoustic_pressure_3d(mesh, frequency=343.0, mass_density=RHO, speed_of_sound=C, pml=end_layer(),
                                      outward_normal_velocity={"x0": -V0, "x1": V0})


def test_radon_face_rule_is_exact_to_degree_5():
    from math import factorial
    points, weights = ac._TRI5_POINTS, ac._TRI5_WEIGHTS
    assert np.allclose(points.sum(axis=1), 1.0, rtol=0, atol=1e-15)
    for a in range(6):
        for b in range(6 - a):
            for c in range(6 - a - b):
                exact = 2.0 * factorial(a) * factorial(b) * factorial(c) / factorial(a + b + c + 2)
                quad = np.sum(weights * points[:, 0] ** a * points[:, 1] ** b * points[:, 2] ** c)
                assert quad == pytest.approx(exact, rel=1e-13, abs=0)


# ---------------------------------------------------------------- injections, asserted before the criteria
# Each must break (a-i) (e <= 0.1 at P1 m = 8, 343 Hz). They run at P1 m = 2: the registered
# expectations (e about 1e4, 99, > 1, > 1) are far above any discretization error there.

def _injected_error(monkeypatch, stretch=None, coefficients=None):
    if stretch is not None:
        original = ac._stretch
        monkeypatch.setattr(ac, "_stretch", lambda *a: stretch(original(*a)))
    if coefficients is not None:
        monkeypatch.setattr(ac, "_pml_coefficients", coefficients)
    e, _, _ = reflection_error("a", 2, 1, 343.0)
    return e


def test_injection_sigma_negated(monkeypatch):
    e = _injected_error(monkeypatch, stretch=lambda s: 2.0 - s)               # 1 - i sigma / omega
    assert not abs(e) <= 0.1 and e > 1e2, e


def test_injection_sigma_zero(monkeypatch):
    e = _injected_error(monkeypatch, stretch=np.ones_like)
    assert not abs(e) <= 0.1 and e > 10, e


def test_injection_mass_only(monkeypatch):
    e = _injected_error(monkeypatch, coefficients=lambda s: (np.ones_like(s), np.prod(s, axis=-1)))
    assert not abs(e) <= 0.1, e


@pytest.mark.slow
def test_injection_face_stretch_dropped(monkeypatch):
    """Injection 5 (revision 3): without s_t1 s_t2 on the velocity face crossing the side layers, the plane
    field is not the solution; the order of (c) on the last P1 pair must fall to about 0 and fail (c)."""
    monkeypatch.setattr(ac, "_face_stretch", lambda s: np.ones(s.shape[:-1], dtype=complex))
    errors = [field_error(m, 1) for m in LEVELS[1][-2:]]
    rate = np.log2(errors[0] / errors[1])
    print(f"injection 5: (c) P1 errors {errors}, order {rate}")
    assert not 1.7 <= rate <= 2.3, (rate, errors)


def test_injection_stiffness_only(monkeypatch):
    e = _injected_error(monkeypatch, coefficients=lambda s: (np.prod(s, axis=-1)[..., None] / s ** 2,
                                                             np.ones(s.shape[:-1], dtype=complex)))
    assert not abs(e) <= 0.1, e


# ---------------------------------------------------------------- criteria (a) and (c)
# Levels: P1 m = 2, 4, 8 and P2 m = 1, 2, 4; the last pair is judged, the first reported. The signed
# error |R_h| - |R_c| is reported per level; a sign change within the judged pair makes the order
# not judgeable, recorded as such (a failure). A fit at the bracket end fails (a-i).

@functools.lru_cache(maxsize=None)
def a_series(order, f):
    return tuple(reflection_error("a", m, order, f) for m in LEVELS[order])


def judged_order(errors):
    coarse, fine = errors[-2], errors[-1]
    assert np.sign(coarse) == np.sign(fine), f"not judgeable (sign changed): {errors}"
    return np.log2(abs(coarse) / abs(fine))


@pytest.mark.slow
@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("f", FREQUENCIES_A)
def test_a_end_layer_reflection(order, f):
    series = a_series(order, f)
    k = 2 * np.pi * f / C
    errors = [e for e, _, _ in series]
    print(f"(a) P{order} {f} Hz signed e {errors}, (k_h - k)/k {[(kh - k) / k for _, kh, _ in series]}")
    assert not any(b for _, _, b in series), "fit at the bracket"
    assert abs(errors[-1]) <= 0.1, errors                                    # (a-i)
    rate = judged_order(errors)                                              # (a-ii)
    if order == 1:
        assert 1.7 <= rate <= 2.3, (rate, errors)
    else:
        assert rate >= 3.0, (rate, errors)


@pytest.mark.slow
@pytest.mark.parametrize("order", [1, 2])
def test_c_box_layer_field(order):
    errors = [field_error(m, order) for m in LEVELS[order]]
    rates = np.log2(np.array(errors[:-1]) / np.array(errors[1:]))
    print(f"(c) P{order} relative nodal L2 {errors}, orders {rates}")
    if order == 1:
        assert 1.7 <= rates[-1] <= 2.3, (rates, errors)
    else:
        assert rates[-1] >= 2.7, (rates, errors)


@pytest.mark.slow
@pytest.mark.parametrize("f", FREQUENCIES_A)
def test_a_degree_9_rule_is_reported(monkeypatch, f):
    """Reported, not judged: P2 m = 2 with the degree-9 rule in the layer, beside the degree-5 result."""
    e5 = a_series(2, f)[1][0]
    monkeypatch.setattr(ac, "_GM5", ac._grundmann_moeller(4))
    e9, _, _ = reflection_error("a", 2, 2, f)
    print(f"(a) P2 m = 2 {f} Hz signed e: degree 5 {e5}, degree 9 {e9}")
    assert np.isfinite(e9)


# ---------------------------------------------------------------- independent check: our rounding floor
# Committed before any value is exchanged (revision 2). Case (a), P1, 343 Hz, m = 4. The floor of each
# quantity is its largest relative change over node and element renumberings (with an even cyclic
# reordering of each tetrahedron's and face's vertices, which keeps orientation) and over scalings of v0
# by 3 and 1/7 undone afterwards, measured at the engine commit on Linux x86_64, CPython 3.12, one thread.
# The comparison tolerances are 1e-10 for B/A at the exact k and for the nodal pressure (relative to the
# largest magnitude), and max(1e-10, 10 x (both sides' floors)) for k_h, B/A at k_h and |R_h|.

OUR_FLOOR = {"ratio_exact_k": 3.9e-12, "k_h": 4.5e-12, "ratio_k_h": 1.5e-10, "reflection_k_h": 1.5e-10,
             "nodal_pressure": 2.3e-13}


def renumbered(mesh, seed):
    from galerkin.mesh3d import Mesh3D
    rng = np.random.default_rng(seed)
    perm = rng.permutation(mesh.num_nodes)
    inverse = np.empty_like(perm)
    inverse[perm] = np.arange(mesh.num_nodes)
    tets = inverse[mesh.tets][rng.permutation(mesh.num_tets)][:, [1, 2, 0, 3]]
    faces = {tag: inverse[f][:, [1, 2, 0]] for tag, f in mesh.tagged_faces.items()}
    return Mesh3D(mesh.nodes[perm], tets, tagged_faces=faces)


def check_quantities(mesh, scale):
    f = 343.0
    k = 2 * np.pi * f / C
    p = ac.solve_acoustic_pressure_3d(mesh, frequency=f, mass_density=RHO, speed_of_sound=C,
                                      outward_normal_velocity={"x0": -V0 * scale},
                                      pml=end_layer()).acoustic_pressure / scale
    x = mesh.nodes[:, 0]
    sel = (x >= 0.2 - 1e-12) & (x <= 0.8 + 1e-12)
    a, b = np.linalg.lstsq(np.column_stack([np.exp(1j * k * x[sel]), np.exp(-1j * k * x[sel])]), p[sel],
                           rcond=None)[0]
    k_h, ratio, _ = fit_reflection(x, p, k)
    by_coordinates = np.lexsort(mesh.nodes.T[::-1])
    return {"ratio_exact_k": b / a, "k_h": k_h, "ratio_k_h": ratio, "reflection_k_h": abs(ratio)}, p[by_coordinates]


@pytest.mark.slow
def test_independent_check_floor_is_reported():
    base = pml_mesh("a", 4)
    reference, p_ref = check_quantities(base, 1.0)
    floor = dict.fromkeys(OUR_FLOOR, 0.0)
    for mesh, scale in ((renumbered(base, 1), 1.0), (renumbered(base, 2), 1.0), (base, 3.0), (base, 1 / 7),
                        (renumbered(base, 3), 3.0)):
        values, p = check_quantities(mesh, scale)
        for key, value in values.items():
            floor[key] = max(floor[key], abs(value - reference[key]) / abs(reference[key]))
        floor["nodal_pressure"] = max(floor["nodal_pressure"], np.max(np.abs(p - p_ref)) / np.max(np.abs(p_ref)))
    print(f"independent check floor: {floor} (recorded {OUR_FLOOR})")
    assert all(np.isfinite(v) for v in floor.values())
