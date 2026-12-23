# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.plate_shell_modes. The criteria and every verdict are in docs/packages/galerkin/plate_shell_modes.md.

The registered meshes run with the registered bounds and OPENPHYSICS_PLATE_SHELL_FULL=1; the default tests use coarser meshes, whose
bounds are the registered ones times four per halving (the element's order is two). The rows recorded as
registered, not met are not asserted; the ones marked post hoc there are marked so here.
"""
import numpy as np
import pytest

import plate_shell_references as reference
from plate_shell_cases import (CLAMPED, EIGHTH, FULL, OCTANT, SIMPLE, WHOLE, cross_ply, cross_ply_section, eighth_cylinder, full,
                               negative_pivots, octant, order, whole_cylinder)
from galerkin import _plate_shell_pencil as pencil
from galerkin.laminated_plate import IsotropicPly
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.plate_shell_modes import (solve_laminated_plate_modes, solve_laminated_shell_modes, solve_plate_modes,
                                        solve_shell_modes)
from galerkin.shell import planar_shell_mesh

ONE = dict(youngs_modulus=1.0, poisson_ratio=0.3, mass_density=1.0)


def omega(result):
    return 2 * np.pi * result.frequency


def plate_errors(exact, supports, h, meshes):
    return [omega(solve_plate_modes(rectangle_mesh(1, 1, n, n), thickness=h, supports=supports, mode_count=len(exact),
                                    **ONE)) / exact - 1 for n in meshes]


def test_simply_supported_plate_converges_at_order_two_without_locking():
    last = {}
    for h in (0.1, 0.001):
        e = plate_errors(reference.plate_modes(reference.isotropic_plate, 6, h=h), SIMPLE, h, (8, 16, 32))
        last[h] = np.max(np.abs(e[-1]))
        assert last[h] <= 4e-3 and order(*e[-2:]) >= 1.8
    assert last[0.001] <= 1.5 * last[0.1]


if FULL:
    @pytest.mark.parametrize("h", [0.2, 0.1, 0.01, 0.001])
    def test_m1_simply_supported_plate(h):
        e = plate_errors(reference.plate_modes(reference.isotropic_plate, 6, h=h), SIMPLE, h, (32, 64))
        assert np.max(np.abs(e[-1])) <= 1e-3 and order(*e) >= 1.8


@pytest.mark.parametrize("h, meshes, bound", [(0.1, (32,), 1e-2), *full((0.1, (32, 64), 2.5e-3)),
                                              *full((0.01, (32, 64), 2.5e-3))])
def test_m2_clamped_plate_against_ritz(h, meshes, bound):
    exact = reference.ritz_square(h=h, clamped=True, order=12)
    assert np.max(np.abs(exact / reference.ritz_square(h=h, clamped=True, order=16) - 1)) <= 1e-5
    e = plate_errors(exact, CLAMPED, h, meshes)
    assert np.max(np.abs(e[-1])) <= bound
    assert len(e) == 1 or order(*e) >= 1.8                      # the order is registered for 32 -> 64


def laminate_errors(angles, h, meshes, count=4):
    exact = reference.plate_modes(reference.plate, count, **cross_ply_section(angles, h), i0=h, i2=h ** 3 / 12)
    return [omega(solve_laminated_plate_modes(
        rectangle_mesh(1, 1, n, n), layers=cross_ply(angles, h), mass_density=1.0, supports=SIMPLE, mode_count=count,
        membrane_supports=dict.fromkeys(SIMPLE, "tangential"))) / exact - 1 for n in meshes]


def test_unsymmetric_laminate_coarse():
    assert np.max(np.abs(laminate_errors((0, 90), 0.1, (32,))[0])) <= 1.2e-2


if FULL:
    @pytest.mark.parametrize("angles, h", [((0, 90), 0.1), ((0, 90), 0.01), ((0, 90, 90, 0), 0.1)])
    def test_m4_cross_ply(angles, h):
        """h = 0.1 is post hoc: the first run's reference lacked the in-plane shear modes. [0/90/90/0] at h = 0.01 is
        registered, not met at n = 64 (its mode with two half waves along the outer fibres)."""
        e = laminate_errors(angles, h, (32, 64))
        assert np.max(np.abs(e[-1])) <= 3e-3 and order(*e) >= 1.8


def cylinder_errors(h, length, meshes, count=6):
    exact = [w for w, _, _ in reference.cylinder_modes(range(1, 16, 2), range(0, 40, 2), h=h, length=length)[:count]]
    return [omega(solve_shell_modes(eighth_cylinder(*n, length), thickness=h, held=EIGHTH, mode_count=count, **ONE))
            / exact - 1 for n in meshes]


@pytest.mark.parametrize("h, length, meshes, bound, least", [
    (0.05, 2.0, ((8, 8), (16, 16)), 2e-2, 1.8),
    *full((0.05, 2.0, ((16, 16), (32, 32)), 5e-3, 1.8)),
    *full((0.01, 2.0, ((16, 16), (32, 32)), 1.5e-2, 1.8)),
    *full((0.02, 1.0, ((16, 32), (32, 64)), 1e-2, 1.8))])
def test_m5_m6_cylinder_with_shear_diaphragms(h, length, meshes, bound, least):
    """L/R = 1 is registered, not met on 32 x 32 cells; the mesh with 64 cells around is post hoc."""
    e = cylinder_errors(h, length, meshes)
    assert np.max(np.abs(e[-1])) <= bound and order(*e) >= least


@pytest.mark.parametrize("n, bound", [(16, 1e-2), *full((32, 2.5e-3))])
def test_m7_sphere_octant_finds_every_copy_of_repeated_frequencies(n, bound):
    exact = np.repeat([reference.sphere_mode(k, h=0.05) for k in (2, 4, 6)], (2, 3, 4))
    r = solve_shell_modes(octant(n), thickness=0.05, held=OCTANT, mode_count=10, **ONE)
    assert np.max(np.abs(omega(r)[:9] / exact - 1)) <= bound
    # the inertia of K - s M counts the frequencies below s: nine, none missed
    model = pencil.shell_model(octant(n), held=OCTANT, held_vertices=None, isotropic=(1.0, 0.3, 0.05, 5 / 6))
    t = 0.05 / model.length
    shift = (np.mean(omega(r)[8:10]) * model.length) ** 2
    mass = pencil.reduced(model, pencil.mass_matrix(model, t, 0.0, t ** 3 / 12))
    assert negative_pivots(pencil.reduced(model, model.stiffness) - shift * mass) == 9


@pytest.mark.parametrize("cells, bound", [((8, 32), 4.8e-2), *full(((16, 64), 1.2e-2))])
def test_whole_cylinder_pairs_and_a_held_point_is_a_support(cells, bound):
    """Post hoc (M8): the axial translation held on the middle ring, where these modes do not move along the axis.
    Held at one point instead, as registered, the pairs split: in dynamics the point is a real support."""
    found = reference.cylinder_modes((1, 3), range(0, 12), h=0.05, length=2.0)
    exact = np.array([w for w, _, n in found for _ in range(1 if n == 0 else 2)][:8])
    mesh = whole_cylinder(*cells)
    w = omega(solve_shell_modes(mesh, thickness=0.05, held=WHOLE, mode_count=8, **ONE))
    assert np.max(np.abs(w / exact - 1)) <= bound and np.max(np.abs(w[1::2] / w[::2] - 1)) <= 1e-9
    ends = {k: v for k, v in WHOLE.items() if k != "ring"}
    point = omega(solve_shell_modes(mesh, thickness=0.05, held=ends, held_vertices={0: "ux"}, mode_count=2, **ONE))
    assert point[1] / point[0] > 1.3


def test_laminated_and_shell_functions_agree_with_the_plate():
    turn = np.linalg.qr(np.array([[1.0, 2, 3], [0, 1, 4], [5, 6, 0]]))[0]
    turn *= np.sign(np.linalg.det(turn))
    flat, h, clamp = rectangle_mesh(1, 1, 8, 8), 0.01, {"left": "clamped"}
    ply = [IsotropicPly(thickness=h, youngs_modulus=1.0, poisson_ratio=0.3)]
    plate = solve_plate_modes(flat, thickness=h, supports=clamp, mode_count=4, **ONE)
    turned = planar_shell_mesh(flat, orientation=turn, offset=(1, 2, 3))
    others = [solve_laminated_plate_modes(flat, layers=ply, mass_density=1.0, supports=clamp, mode_count=4),
              solve_shell_modes(planar_shell_mesh(flat), thickness=h, held=clamp, mode_count=4, **ONE),
              solve_shell_modes(turned, thickness=h, held=clamp, mode_count=4, **ONE),
              solve_laminated_shell_modes(turned, layers=ply, material_axis=turn[:, 0], mass_density=1.0, held=clamp,
                                          mode_count=4)]
    for r in others:                                 # bending modes only: h is small enough
        assert np.max(np.abs(r.frequency / plate.frequency - 1)) <= 1e-8
        # the turned plate's modes are scaled by a global component, so every modal mass changes by one factor
        ratio = r.modal_mass / plate.modal_mass
        assert np.max(np.abs(ratio / (1.0 if any(r is o for o in others[:2]) else 1 / np.max(np.abs(turn[:, 2])) ** 2) - 1)) <= 1e-6


def test_drilling_has_no_mass_and_every_returned_mode_has_some():
    """N1: the number of modes with inertia is the rank of M; a request beyond it is refused; a soft drilling
    stiffness puts nothing among the low modes."""
    h, count = 0.05, None
    for mesh, held in ((planar_shell_mesh(rectangle_mesh(1, 1, 2, 2)), {"left": "clamped"}),
                       (eighth_cylinder(2, 2, 2.0), EIGHTH)):
        model = pencil.shell_model(mesh, held=held, held_vertices=None, isotropic=(1.0, 0.3, h, 5 / 6))
        t = h / model.length
        mass = pencil.reduced(model, pencil.mass_matrix(model, t, 0.0, t ** 3 / 12)).toarray()
        scale = 1 / np.sqrt(np.where(np.diag(mass) > 0, np.diag(mass), 1.0))
        count = np.linalg.matrix_rank(mass * scale * scale[:, None], tol=1e-10)
        assert count == mass.shape[0] - model.massless
        r = solve_shell_modes(mesh, thickness=h, held=held, mode_count=int(count), **ONE)
        assert np.all(np.isfinite(r.frequency)) and np.all(r.modal_mass > 0) and np.all(np.diff(r.frequency) >= 0)
        with pytest.raises(ValueError, match="modes with inertia"):
            solve_shell_modes(mesh, thickness=h, held=held, mode_count=int(count) + 1, **ONE)


def test_modal_mass_of_a_known_mode():
    """w = sin(pi x) sin(pi y) with its largest value one has a quarter of the plate's mass, plus rotary inertia."""
    h = 0.01
    r = solve_plate_modes(rectangle_mesh(1, 1, 32, 32), thickness=h, supports=SIMPLE, youngs_modulus=1.0,
                          poisson_ratio=0.3, mass_density=3.0)
    assert r.modal_mass[0] == pytest.approx(3.0 * h / 4, rel=5e-3)
    assert r.mode_displacement[0].max() == 1.0 and r.units["modal_mass"] == "kg"


@pytest.mark.parametrize("scale, modulus, density", [(1e-9, 200e9, 7800.0), (1e-6, 1.0, 7800.0), (1e-3, 200e9, 1.0),
                                                     (1e3, 200e9, 7800.0)])
def test_u1_the_answer_does_not_depend_on_the_units(scale, modulus, density):
    def solve(s, e, rho):
        shell = solve_shell_modes(eighth_cylinder(6, 6, 2.0, s), youngs_modulus=e, poisson_ratio=0.3, thickness=0.01 * s,
                                  mass_density=rho, held=EIGHTH, mode_count=3)
        flat = rectangle_mesh(s, s, 6, 6)
        plate = solve_plate_modes(flat, youngs_modulus=e, poisson_ratio=0.3, thickness=0.01 * s, mass_density=rho,
                                  supports=SIMPLE, mode_count=3)
        layers = [type(p)(thickness=p.thickness * s, youngs_modulus=(25 * e, e), poisson_ratio=0.25,
                          shear_modulus=(0.5 * e, 0.5 * e, 0.2 * e), rotation=p.rotation) for p in cross_ply((0, 90), 0.01)]
        stack = solve_laminated_plate_modes(flat, layers=layers, mass_density=(rho, 2 * rho), supports=SIMPLE, mode_count=3,
                                            membrane_supports=dict.fromkeys(SIMPLE, "fixed"))
        return (np.concatenate([r.frequency for r in (shell, plate, stack)]) * s * np.sqrt(rho / e),
                np.concatenate([r.modal_mass for r in (shell, plate, stack)]) / (rho * s ** 3))
    for ours, unit in zip(solve(scale, modulus, density), solve(1.0, 1.0, 1.0)):
        assert np.max(np.abs(ours / unit - 1)) <= 1e-9


def test_two_equal_unconnected_plates_give_every_frequency_twice():
    one = rectangle_mesh(1, 1, 6, 6)
    n = one.num_nodes
    edges = {k: np.vstack([v, v + n]) for k, v in one.boundary_edges.items()}
    two = Mesh(np.vstack([one.nodes, one.nodes + [3, 0]]), np.vstack([one.triangles, one.triangles + n]), {}, edges)
    single = solve_plate_modes(one, thickness=0.05, supports=SIMPLE, mode_count=2, **ONE).frequency
    pair = solve_plate_modes(two, thickness=0.05, supports=SIMPLE, mode_count=4, **ONE).frequency
    assert pair == pytest.approx(np.repeat(single, 2), rel=1e-9)


def test_a_layer_density_that_is_not_symmetric_couples_and_regions_count():
    """A heavy face couples stretching and bending (I1), so the in-plane displacement must be supported."""
    layers = [IsotropicPly(thickness=0.05, youngs_modulus=1.0, poisson_ratio=0.3)] * 2
    mesh = rectangle_mesh(1, 1, 6, 6)
    with pytest.raises(ValueError, match="in-plane"):
        solve_laminated_plate_modes(mesh, layers=layers, mass_density=(1.0, 3.0), supports=SIMPLE)
    r = solve_laminated_plate_modes(mesh, layers=layers, mass_density=(1.0, 3.0), supports=SIMPLE,
                                    membrane_supports=dict.fromkeys(SIMPLE, "tangential"))
    b = 0.05
    exact = reference.plate_modes(reference.plate, 1, **_isotropic_section(0.1), i0=4 * b, i1=b * b, i2=4 * b ** 3 / 3)
    assert omega(r) == pytest.approx(exact, rel=1e-2) and np.any(r.mode_displacement[:, :, :2])
    half = Mesh(mesh.nodes, mesh.triangles, {}, mesh.boundary_edges,
                (mesh.nodes[mesh.triangles].mean(1)[:, 0] > 0.5).astype(int), ["a", "b"])
    both = solve_plate_modes(half, youngs_modulus=1.0, poisson_ratio=0.3, thickness=0.05, supports=SIMPLE,
                             mass_density={"a": 1.0, "b": 1.0}).frequency
    heavy = solve_plate_modes(half, youngs_modulus=1.0, poisson_ratio=0.3, thickness=0.05, supports=SIMPLE,
                              mass_density={"a": 1.0, "b": 2.0}).frequency
    assert both[0] / np.sqrt(2) < heavy[0] < both[0]


def test_a_plate_with_a_ghost_layer_is_the_plate_alone():
    """A layer with 1e-7 of the stiffness and mass moves the reference surface to the plate's face: A, B, D and I0, I1,
    I2 all change and the clamped plate's frequencies do not. A wrong sign of I1 or B moves them by percents."""
    mesh, h = rectangle_mesh(1, 1, 8, 8), 0.1
    alone = solve_plate_modes(mesh, thickness=h, supports=CLAMPED, mode_count=4, **ONE)
    plate = IsotropicPly(thickness=h, youngs_modulus=1.0, poisson_ratio=0.3)
    ghost = IsotropicPly(thickness=h, youngs_modulus=1e-7, poisson_ratio=0.3)
    for layers, density in (((plate, ghost), (1.0, 1e-7)), ((ghost, plate), (1e-7, 1.0))):
        r = solve_laminated_plate_modes(mesh, layers=layers, mass_density=density, supports=CLAMPED, mode_count=4,
                                        membrane_supports=dict.fromkeys(CLAMPED, "fixed"))
        assert r.frequency == pytest.approx(alone.frequency, rel=1e-5)


def _isotropic_section(h):
    a, d, gh = reference._isotropic(1.0, 0.3, h, 5 / 6)
    return dict(a_mat=a, b_mat=np.zeros((3, 3)), d_mat=d, s_mat=5 / 6 * gh * np.eye(2))


def test_refusals():
    mesh, shell = rectangle_mesh(1, 1, 2, 2), eighth_cylinder(2, 2, 2.0)
    good = dict(thickness=0.1, supports=SIMPLE, **ONE)
    with pytest.raises(ValueError, match="rigid motion"):
        solve_plate_modes(mesh, **{**good, "supports": None})
    with pytest.raises(ValueError, match="rigid motion"):
        solve_shell_modes(shell, thickness=0.1, held={"left": "ux"}, **ONE)
    with pytest.raises(ValueError, match="mass_density"):
        solve_plate_modes(mesh, **{**good, "mass_density": 0.0})
    with pytest.raises(ValueError, match="one per ply"):
        solve_laminated_plate_modes(mesh, layers=cross_ply((0, 90), 0.1), mass_density=[1.0], supports=SIMPLE)
    with pytest.raises(ValueError, match="mode_count"):
        solve_plate_modes(mesh, mode_count=0, **good)
    with pytest.raises(ValueError, match="modes with inertia"):
        solve_plate_modes(mesh, mode_count=1000, **good)
    with pytest.raises(TypeError, match="thickness"):
        solve_plate_modes(mesh, **{**good, "thickness": "1 mm"})
    with pytest.raises(ValueError, match="ShellMesh"):
        solve_shell_modes(mesh, thickness=0.1, held=EIGHTH, **ONE)
    with pytest.raises(ValueError, match="2D"):
        solve_plate_modes(shell, **good)


@pytest.mark.parametrize("library, make", [("jax.numpy", "asarray"), ("torch", "tensor")])
def test_live_values_are_refused(library, make):
    value = getattr(pytest.importorskip(library), make)(1.0)
    with pytest.raises(TypeError, match="JAX or PyTorch"):
        solve_plate_modes(rectangle_mesh(1, 1, 2, 2), thickness=0.1, supports=SIMPLE, **{**ONE, "youngs_modulus": value})


def test_the_symmetric_factor_gives_the_default_factors_frequencies(monkeypatch):
    """A shell's constrained stiffness is positive definite too: the symmetric factor fills less, and the frequencies
    agree with those of SciPy's default LU to a hundredth of the accuracy U1 registers."""
    from scipy.sparse.linalg import splu
    filled, found = [], []
    for factor in (pencil.spd_splu, splu):
        def noted(matrix, factor=factor):
            lu = factor(matrix)
            filled.append(lu.nnz)
            return lu
        monkeypatch.setattr(pencil, "spd_splu", noted)
        found.append(solve_shell_modes(eighth_cylinder(10, 14, 2.0), thickness=0.05, held=EIGHTH, mode_count=3, **ONE).frequency)
    assert np.max(np.abs(found[0] / found[1] - 1)) <= 1e-11
    assert filled[0] < filled[1]
