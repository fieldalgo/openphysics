# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.plate_shell_buckling. The criteria and every verdict are in docs/packages/galerkin/plate_shell_buckling.md.

The registered meshes run with the registered bounds and OPENPHYSICS_PLATE_SHELL_FULL=1; the default tests use coarser meshes, whose
bounds are the registered ones times four per halving. Rows recorded as registered, not met are not asserted.
"""
import numpy as np
import pytest

import plate_shell_references as reference
from plate_shell_cases import (CLAMPED, EIGHTH, FULL, SIMPLE, WHOLE, cross_ply, cross_ply_section, eighth_cylinder, full,
                               negative_pivots, order, whole_cylinder)
from galerkin import _plate_shell_pencil as pencil
from galerkin.laminated_plate import IsotropicPly
from galerkin.mesh import Mesh, _structured, rectangle_mesh
from galerkin.plate_shell_buckling import (estimated_load_factor, solve_laminated_plate_buckling, solve_laminated_shell_buckling,
                                           solve_plate_buckling, solve_shell_buckling)
from galerkin.shell import planar_shell_mesh
from refsol.buckling import plate_simply_supported

ONE = dict(youngs_modulus=1.0, poisson_ratio=0.3)
AXIAL = np.diag([-1.0, 0.0, 0.0])


def simple(n, h, force, size=(1.0, 1.0), **kw):
    mesh = rectangle_mesh(*size, int(n * size[0]), int(n * size[1]))
    return solve_plate_buckling(mesh, thickness=h, supports=SIMPLE, membrane_force_per_width=force, **ONE, **kw)


@pytest.mark.parametrize("h, meshes, bound", [
    (0.1, (16, 32), 4e-3), (0.001, (16, 32), 4e-3),
    *full(*((h, (32, 64), 1e-3) for h in (0.2, 0.1, 0.01, 0.001)))])
def test_b1_simply_supported_plate(h, meshes, bound):
    exact = reference.plate_factor(reference.isotropic_plate, h=h, force=(-1.0, 0.0))[0]
    e = [simple(n, h, (-1.0, 0.0, 0.0)).load_factor / exact - 1 for n in meshes]
    assert abs(e[-1][0]) <= bound and order(*e) >= 1.8


@pytest.mark.parametrize("cells, bound", [(16, 3.2e-2), *full((64, 2e-3))])
@pytest.mark.parametrize("ratio", [0.0, 0.5])
def test_b2_long_plate_against_bryan(ratio, cells, bound):
    h, size = 0.02, (3.0, 1.0)
    bryan = plate_simply_supported(youngs_modulus=1.0, poisson_ratio=0.3, thickness=h, length=size, load_ratio=ratio)
    m, n = (int(v) for v in np.ravel(bryan.half_wave_count))
    c = (m * np.pi / size[0]) ** 2 + (n * np.pi / size[1]) ** 2
    exact = bryan.critical_force_per_length / (1 + h ** 3 / (12 * 0.91) * c / (5 / 6 / 2.6 * h))
    r = simple(cells, h, (-1.0, -ratio, 0.0), size)
    assert abs(r.load_factor[0] / exact - 1) <= bound
    x, y = rectangle_mesh(*size, 3 * cells, cells).nodes.T
    w = r.buckling_displacement[0, :len(x), 2]
    content = {(i, j): abs(np.sum(w * np.sin(i * np.pi * x / 3) * np.sin(j * np.pi * y)))
               for i in range(1, 6) for j in (1, 2)}
    assert max(content, key=content.get) == (m, n) and np.max(w) == 1.0


@pytest.mark.parametrize("clamped, meshes, bound", [
    (False, (16,), 1.28e-1), *full((False, (32, 64), 8e-3)), *full((True, (32, 64), 8e-3))])
def test_b3_shear_against_ritz(clamped, meshes, bound):
    exact = reference.ritz_square(h=0.01, clamped=clamped, load=(0, 0, 1.0), count=1)[0]
    e = [solve_plate_buckling(rectangle_mesh(1, 1, n, n), thickness=0.01, supports=CLAMPED if clamped else SIMPLE,
                              membrane_force_per_width=(0, 0, 1.0), **ONE).load_factor / exact - 1 for n in meshes]
    assert abs(e[-1][0]) <= bound and (len(e) == 1 or order(*e) >= 1.8)


def test_shear_of_either_sign_on_a_mirror_symmetric_mesh():
    """Post hoc: rectangle_mesh has one diagonal direction, so +N_xy and -N_xy are different discrete problems there
    (registered, not met); alternating diagonals give equal factors, and the result says so."""
    nodes, triangles, edges = _structured(16, 16)
    mesh = Mesh(nodes, triangles, {}, edges)
    r = [solve_plate_buckling(mesh, thickness=0.01, supports=SIMPLE, membrane_force_per_width=(0, 0, s), **ONE)
         for s in (1.0, -1.0)]
    assert r[0].load_factor == pytest.approx(r[1].load_factor, rel=1e-9)
    assert r[0].reversed_load_factor == pytest.approx(-r[0].load_factor[0], rel=1e-9)


def test_n3_a_reversed_load_that_buckles_earlier_is_reported():
    late, early = simple(8, 0.05, (-1.0, 4.0, 0.0)), simple(8, 0.05, (1.0, -4.0, 0.0))
    assert early.load_factor[0] < late.load_factor[0]
    assert late.reversed_load_factor == pytest.approx(-early.load_factor[0], rel=1e-9)
    assert np.isnan(early.reversed_load_factor) and np.isnan(simple(8, 0.05, (-1.0, 0.0, 0.0)).reversed_load_factor)


def axial_factor(h, length):
    """The smallest factor among the modes of the one-eighth model, and among all modes."""
    part = reference.cylinder_factors(range(1, 40, 2), range(0, 40, 2), h=h, length=length, axial=-1.0)[0]
    return part[0], reference.cylinder_factors(range(1, 20), range(0, 20), h=h, length=length, axial=-1.0)[0][0]


@pytest.mark.parametrize("h, n, bound", [(0.05, 16, 4e-2), *full((0.05, 32, 1e-2)),
                                         *full((0.01, 48, 1e-2))])
def test_b4_axially_compressed_cylinder(h, n, bound):
    exact, lowest = axial_factor(h, 2.0)
    r = solve_shell_buckling(eighth_cylinder(n, n, 2.0), thickness=h, held=EIGHTH, membrane_force_per_width=AXIAL,
                             **ONE)
    assert abs(r.load_factor[0] / exact - 1) <= bound
    assert lowest < 0.96 * exact                     # the symmetric model does not hold the cylinder's lowest mode


def test_n2_no_load_factor_is_missed_in_the_cluster():
    h, mesh = 0.05, eighth_cylinder(12, 12, 2.0)
    r = solve_shell_buckling(mesh, thickness=h, held=EIGHTH, membrane_force_per_width=AXIAL, mode_count=7, **ONE)
    model = pencil.shell_model(mesh, held=EIGHTH, held_vertices=None, isotropic=(1.0, 0.3, h, 5 / 6))
    f = model.geo.frame[:, None, :2, 0] * np.ones((1, 7, 1))
    unit = -np.stack([f[..., 0] ** 2, f[..., 1] ** 2, f[..., 0] * f[..., 1]], -1)
    between = np.mean(r.load_factor[5:7]) / model.length
    k, g = pencil.reduced(model, model.stiffness), pencil.reduced(model, pencil.geometric_matrix(model, unit))
    assert negative_pivots(k + between * g) == 6


@pytest.mark.parametrize("n, bound", [(16, 1.2e-1), *full((32, 3e-2))])
def test_b5_the_prestress_of_an_end_load(n, bound):
    r = solve_shell_buckling(eighth_cylinder(n, n, 1.0), thickness=0.02, held=EIGHTH,
                             prestress_held={**EIGHTH, "left": ()},
                             line_force_density={"left": (1.0, 0.0, 0.0)}, **ONE)
    f = r.frame[:, :2, 0]
    exact = -np.stack([f[:, 0] ** 2, f[:, 1] ** 2, f[:, 0] * f[:, 1]], 1)
    assert np.max(np.abs(r.membrane_force_per_width - exact)) <= 1e-10 and r.pressure_load is None
    assert abs(r.load_factor[0] / axial_factor(0.02, 1.0)[0] - 1) <= bound


@pytest.mark.parametrize("n, bound", [(16, 8e-3), (32, 2e-3)])
def test_b6_ring_under_a_pressure_of_fixed_direction(n, bound):
    """4 E I / R^3; a pressure that follows the ring would give 3 E I / R^3. The facets' normals point inwards here."""
    h, held = 0.02, {**EIGHTH, "left": ("ux", "ry", "rz")}
    r = solve_shell_buckling(eighth_cylinder(2, n, 0.2), youngs_modulus=1.0, poisson_ratio=0.0, thickness=h, held=held,
                             gauge_pressure=-1.0, pressure_load="fixed_direction")
    assert abs(r.load_factor[0] / (4 * h ** 3 / 12) - 1) <= bound and r.pressure_load == "fixed_direction"


def hoop(points):
    t = np.stack([np.zeros(len(points)), -points[:, 2], points[:, 1]], 1)
    t /= np.linalg.norm(t, axis=1)[:, None]
    return -np.einsum("qi,qj->qij", t, t)


@pytest.mark.parametrize("n, bound", [(12, 1.4e-1), *full((32, 2e-2))])
def test_b6_cylinder_under_hoop_compression(n, bound):
    exact = reference.cylinder_factors(range(1, 12, 2), range(2, 30, 2), h=0.02, length=2.0, hoop=-1.0)[0][0]
    r = solve_shell_buckling(eighth_cylinder(n, n, 2.0), thickness=0.02, held=EIGHTH, membrane_force_per_width=hoop,
                             **ONE)
    assert abs(r.load_factor[0] / exact - 1) <= bound


@pytest.mark.parametrize("n, bound", [(32, 1.2e-2), *full((64, 3e-3))])
def test_b7_cross_ply(n, bound):
    """h/a = 0.1; h/a = 0.01 is registered, not met at n = 64 (4e-3) and within the bound at n = 128 (post hoc)."""
    h, angles = 0.1, (0, 90, 90, 0)
    exact = reference.plate_factor(reference.plate, **cross_ply_section(angles, h), i0=h, i2=h ** 3 / 12,
                                   force=(-1.0, 0.0))[0]
    r = solve_laminated_plate_buckling(rectangle_mesh(1, 1, n, n), layers=cross_ply(angles, h), supports=SIMPLE,
                                       membrane_force_per_width=(-1.0, 0, 0), shear_correction_factor=5 / 6)
    assert abs(r.load_factor[0] / exact - 1) <= bound


if FULL:
    def test_b9_the_whole_cylinder_has_a_lower_mode_than_the_symmetric_model():
        exact, lowest = axial_factor(0.05, 2.0)
        r = solve_shell_buckling(whole_cylinder(24, 96), thickness=0.05, held=WHOLE, membrane_force_per_width=AXIAL, **ONE)
        assert abs(r.load_factor[0] / lowest - 1) <= 1e-2 and r.load_factor[0] < exact


def test_the_geometric_stiffness_counts_every_displacement_component():
    """x.K_sigma.x of a displacement linear in the plane is area N : (grad v)^T (grad v), summed over all components."""
    turn = np.linalg.qr(np.array([[1.0, 2, 3], [0, 1, 4], [5, 6, 0]]))[0]
    turn *= np.sign(np.linalg.det(turn))
    model = pencil.shell_model(planar_shell_mesh(rectangle_mesh(2, 1, 4, 2), orientation=turn), held={"left": "clamped"},
                               held_vertices=None, isotropic=(1.0, 0.3, 0.1, 5 / 6))
    n, slope = np.array([[-1.0, 0.3], [0.3, 0.4]]), np.array([[0.2, -0.5], [0.7, 0.1], [0.4, 0.9]])
    e = np.einsum("tak,kb->tab", model.geo.frame[:, :2], turn[:, :2])                  # facet axes on the sheet's
    f = np.einsum("tai,ij,tbj->tab", e, n, e)
    k = pencil.geometric_matrix(model, np.repeat(np.stack([f[:, 0, 0], f[:, 1, 1], f[:, 0, 1]], 1)[:, None], 7, axis=1))
    for part in ([0], [1], [2], [0, 1, 2]):                                            # in-plane, in-plane, normal, all
        x = np.zeros((model.geo.n_p2, 6))
        x[:, :3] = (model.geo.p2_points() @ turn[:, :2]) @ slope[part].T @ turn[:, part].T
        exact = np.sum(model.geo.area) * np.einsum("ia,ab,ib->", slope[part], n, slope[part])
        assert x.ravel() @ (k @ x.ravel()) == pytest.approx(exact, rel=1e-11)


def test_the_whole_cylinder_on_a_coarse_mesh_needs_the_in_plane_terms():
    """The mode (1, 3): without the in-plane displacements in K_sigma its factor is 12 % higher."""
    lowest = axial_factor(0.05, 2.0)[1]
    r = solve_shell_buckling(whole_cylinder(8, 32), thickness=0.05, held=WHOLE, membrane_force_per_width=AXIAL, **ONE)
    assert abs(r.load_factor[0] / lowest - 1) <= 5e-2


def test_the_prestress_of_an_unsymmetric_laminate_balances_its_load():
    """N = A e - B k: a free [0/90] strip pulled at its ends bends, and its membrane force is still the load."""
    mesh = planar_shell_mesh(rectangle_mesh(2, 1, 6, 3))
    r = solve_laminated_shell_buckling(
        mesh, layers=cross_ply((0, 90), 0.1), material_axis=(1.0, 0.0, 0.0),
        line_force_density={"left": (1.0, 0.0, 0.0), "right": (-1.0, 0.0, 0.0)},
        held={"left": "clamped", "right": ("uy", "uz")}, prestress_held={}, prestress_held_vertices={0: "clamped"})
    e = r.frame[:, :2, 0]
    exact = -np.stack([e[:, 0] ** 2, e[:, 1] ** 2, e[:, 0] * e[:, 1]], 1)
    assert np.max(np.abs(r.membrane_force_per_width - exact)) <= 1e-9


def test_functions_agree_and_the_factor_scales_with_the_load():
    h, flat = 0.05, rectangle_mesh(1, 1, 6, 6)
    held = {"left": ("ux", "uy", "uz", "rx"), "right": ("uy", "uz", "rx"), "bottom": ("uz", "ry"), "top": ("uz", "ry")}
    ply = [IsotropicPly(thickness=h, youngs_modulus=1.0, poisson_ratio=0.3)]
    plate = simple(6, h, (-1.0, 0.0, 0.0)).load_factor[0]
    assert simple(6, h, lambda p: np.tile([-1e6, 0, 0], (len(p), 1))).load_factor[0] == pytest.approx(
        plate / 1e6, rel=1e-9, abs=0)
    others = [solve_laminated_plate_buckling(flat, layers=ply, supports=SIMPLE, membrane_force_per_width=(-1.0, 0, 0)),
              solve_shell_buckling(planar_shell_mesh(flat), thickness=h, held=held, membrane_force_per_width=AXIAL, **ONE),
              solve_laminated_shell_buckling(planar_shell_mesh(flat), layers=ply, material_axis=(0.0, 1.0, 0.0), held=held,
                                             membrane_force_per_width=AXIAL)]
    for r in others:
        assert r.load_factor[0] == pytest.approx(plate, rel=1e-9)


@pytest.mark.parametrize("scale, modulus", [(1e-9, 200e9), (1e-6, 1.0), (1e-3, 200e9), (1e3, 200e9)])
def test_u1_the_answer_does_not_depend_on_the_units(scale, modulus):
    def solve(s, e):
        held = dict(held=EIGHTH, youngs_modulus=e, poisson_ratio=0.3, thickness=0.02 * s, mode_count=2)
        mesh = eighth_cylinder(6, 6, 2.0, s)
        given = solve_shell_buckling(mesh, membrane_force_per_width=AXIAL * e * s, **held)
        loads = solve_shell_buckling(mesh, prestress_held={**EIGHTH, "left": ("rx",)}, gauge_pressure=lambda p: -0.1 * e * np.ones(len(p)),
                                     pressure_load="fixed_direction", force={3: (0.01 * e * s * s, 0, 0)},
                                     traction=(0.01 * e, 0, 0), line_force_density={"left": (e * s, 0, 0)}, **held)
        plate = solve_plate_buckling(rectangle_mesh(s, s, 6, 6), youngs_modulus=e, poisson_ratio=0.3, thickness=0.02 * s,
                                     supports=SIMPLE, membrane_force_per_width=(-e * s, 0, 0), mode_count=2)
        return np.concatenate([r.load_factor for r in (given, loads, plate)])
    assert np.max(np.abs(solve(scale, modulus) / solve(1.0, 1.0) - 1)) <= 1e-9


def test_refusals():
    mesh = eighth_cylinder(2, 2, 2.0)
    good = dict(thickness=0.05, held=EIGHTH, **ONE)
    for text, extra in (
            ("prestress is zero", {}), ("prestress is zero", dict(membrane_force_per_width=np.zeros((3, 3)))),
            ("nowhere compressive", dict(membrane_force_per_width=-AXIAL)),
            ('pressure_load="fixed_direction"', dict(gauge_pressure=1.0)),
            ('pressure_load="fixed_direction"', dict(gauge_pressure=1.0, pressure_load="follower")),
            ("needs a gauge_pressure", dict(traction=(1, 0, 0), pressure_load="fixed_direction")),
            ("not both", dict(membrane_force_per_width=AXIAL, traction=(1, 0, 0))),
            ("not both", dict(membrane_force_per_width=AXIAL, prestress_held=EIGHTH)),
            ("symmetric", dict(membrane_force_per_width=np.triu(np.ones((3, 3))))),
            ("shape", dict(membrane_force_per_width=(-1.0, 0, 0))), ("finite", dict(membrane_force_per_width=np.nan * AXIAL)),
            ("unknown boundary_edges", dict(line_force_density={"side": (1, 0, 0)})),
            ("must not exceed", dict(membrane_force_per_width=AXIAL, mode_count=10_000))):
        with pytest.raises(ValueError, match=text):
            solve_shell_buckling(mesh, **good, **extra)
    with pytest.raises(ValueError, match="rigid motion"):
        solve_shell_buckling(mesh, **{**good, "held": {"left": "ux"}}, membrane_force_per_width=AXIAL)
    with pytest.raises(ValueError, match="nowhere compressive"):
        simple(2, 0.1, (1.0, 1.0, 0.5))
    with pytest.raises(ValueError, match="load factor"):
        simple(2, 0.1, (-1.0, 0.0, 0.0), mode_count=20)
    with pytest.raises(TypeError, match="membrane_force_per_width"):
        simple(2, 0.1, "1 N/m")


@pytest.mark.parametrize("layered", [False, True])
def test_the_estimated_load_factor_lies_just_above_the_solved_one(layered):
    """Axial compression, where the factors crowd: the largest Ritz value of a short run is inside the spectrum."""
    mesh = whole_cylinder(12, 48, 1.0)
    loads = dict(membrane_force_per_width=AXIAL, held={"left": ("ux", "uy", "uz"), "right": ("uy", "uz")})
    if layered:
        loads |= dict(layers=[IsotropicPly(thickness=0.005, youngs_modulus=1.0, poisson_ratio=0.3)] * 2, material_axis=(1.0, 0.0, 0.0))
        solved = solve_laminated_shell_buckling(mesh, **loads)
    else:
        loads |= dict(thickness=0.01, **ONE)
        solved = solve_shell_buckling(mesh, **loads)
    found = estimated_load_factor(mesh, {**loads, "mode_count": 1}) / solved.load_factor[0]
    assert 1.0 - 1e-9 <= found < 1.01


def test_no_factor_is_estimated_where_nothing_is_compressed():
    inputs = dict(thickness=0.01, held={"left": "clamped"}, membrane_force_per_width=-AXIAL, **ONE)
    assert estimated_load_factor(eighth_cylinder(6, 6, 1.0), inputs) is None
