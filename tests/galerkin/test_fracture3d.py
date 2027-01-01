# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fracture3d on small meshes: identities, invariances and refusals.

Accuracy against closed forms is in test_fracture3d_accuracy.py.

Criteria registered before the results (docs/packages/galerkin/fracture3d.md, "Validation").
"""
import dataclasses
import warnings

import numpy as np
import pytest

from crack_cases import CRACK, circular_crack, factors as front_factors, solve_quarter, solve_straight
from crack_meshes import cylinder, joined, quarter_ellipse
from galerkin import QuadraticMesh3D, fracture3d
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.fracture3d import CrackClosureWarning, CrackEndWarning, LinearCrackElementsWarning, crack_front_integrals
from galerkin.mesh3d import Mesh3D

NU = 0.3
MATERIAL = dict(youngs_modulus=1.0, poisson_ratio=NU)
RINGS = [(0.3, 0.7)]

def factors(front):
    """The values of single vertices, for which the identities below hold exactly."""
    return front_factors(front, vertex=True)


WIDE = [(0.4, 0.8)]                 # outside the first layer of the circular fronts below


def _front(result, mesh, rings=RINGS, **options):
    return crack_front_integrals(result, mesh, crack_faces=CRACK, integration_annulus_radii=rings,
                                 **{**MATERIAL, **options})


@pytest.fixture(scope="module")
def straight():
    mesh = cylinder(0.2, 12, layers=3, growth=1.5)
    return mesh, solve_straight(mesh, (1.0, 0.5, 0.7), free_ends=True, **MATERIAL)


# ---- the auxiliary fields, against finite differences in fixed axes ------------------------------------------------

@pytest.mark.parametrize("mode", [1, 2, 3])
@pytest.mark.parametrize("kappa", [0.0, 0.8, -0.5])
def test_the_curvature_terms_are_the_divergence_and_the_incompatibility(mode, kappa):
    """div sigma^a = f, grad u^a and the derivative of D = sym(grad u^a) - eps^a, differentiated numerically."""
    shear, point = 0.7, np.array([0.13, 0.21, 0.09])

    def fields(x):
        """sigma, u, eps in the fixed axes of the front node at the points x."""
        x1, turn = fracture3d._local_frames(x, kappa)
        s, g, eps, *_ = fracture3d._auxiliary(x1, x[:, 1], mode, shear, NU, kappa)
        r, theta = np.hypot(x1, x[:, 1]), np.arctan2(x[:, 1], x1)
        c, si, k = np.cos(theta / 2), np.sin(theta / 2), 3 - 4 * NU
        f = np.sqrt(r / (2 * np.pi)) / (2 * shear)
        u = {1: (c * (k - 1 + 2 * si ** 2), si * (k + 1 - 2 * c ** 2), 0 * c),
             2: (si * (k + 1 + 2 * c ** 2), -c * (k - 1 - 2 * si ** 2), 0 * c), 3: (0 * c, 0 * c, 4 * si)}[mode]
        back = np.swapaxes(turn, 1, 2)
        return back @ s @ turn, np.einsum("pij,pj->pi", back, f[:, None] * np.column_stack(u)), back @ eps @ turn

    def derivative(which, step=1e-5):
        ahead, behind = (fields(point + sign * step * np.eye(3))[which] for sign in (1, -1))
        return np.moveaxis((ahead - behind) / (2 * step), 0, -1)               # the last axis is the direction

    x1, turn = fracture3d._local_frames(point[None], kappa)
    s, g, eps, d1, ds, force = fracture3d._auxiliary(x1, point[1:2], mode, shear, NU, kappa)
    t = turn[0]
    local = lambda a: t @ a @ t.T
    assert np.allclose(local(derivative(1)), g[0], atol=1e-8)
    assert np.allclose(t @ np.einsum("ijj->i", derivative(0)), force[0], atol=1e-8)

    def excess(x, step=1e-4):
        u = lambda at: fields(at)[1][0]
        grad = np.stack([(u(x + step * e) - u(x - step * e)) / (2 * step) for e in np.eye(3)], axis=1)
        return (grad + grad.T) / 2 - fields(x)[2][0]
    for axis, expected in ((t[0], d1[0]), (t[2], ds[0])):
        change = (excess(point[None] + 1e-3 * axis) - excess(point[None] - 1e-3 * axis)) / 2e-3
        assert np.allclose(local(change), expected, atol=2e-5)


# ---- E1: J is the derivative of the discrete energy ------------------------------------------------------------------

def _recorded(monkeypatch, result, mesh, vertices):
    """The front, and the raw integrals with their fields q, one per front vertex."""
    seen, original = [], fracture3d._domain_j

    def spy(field, tets, q, dq):
        value, whole = original(field, tets, q, dq), np.zeros((vertices, 3))
        whole[field.linear.tets[tets].ravel()] = q.reshape(-1, 3)
        seen.append((value, whole))
        return value
    monkeypatch.setattr(fracture3d, "_domain_j", spy)
    front = _front(result, mesh, rings=WIDE)
    monkeypatch.undo()
    return front, seen


@pytest.mark.parametrize("quadratic", [False, True])
@pytest.mark.parametrize("shape", ["straight", "circular"])
def test_j_is_the_derivative_of_the_potential_energy(monkeypatch, shape, quadratic):
    if shape == "straight":
        base = cylinder(0.25, 8, layers=2, growth=1.6)
        solve = lambda m: solve_straight(m, (1.0, 0.5, 0.7), free_ends=True, **MATERIAL)
        potential = lambda r: 0.5 * np.sum(r.reaction_force * r.displacement)       # held displacement: strain energy
    else:
        base = quarter_ellipse(0.25, 4, width=2.5, height=2.5, growth=2.0)
        solve = lambda m: _shear_and_tension(m)
        potential = lambda r: -0.5 * np.sum(r.applied_force * r.displacement)

    def lifted(nodes):
        mesh = Mesh3D(nodes, base.tets, tagged_faces=base.tagged_faces)
        return QuadraticMesh3D.from_mesh(mesh) if quadratic else mesh
    mesh = lifted(base.nodes)
    front, seen = _recorded(monkeypatch, solve(mesh), mesh, base.num_nodes)
    value, q = sum(v for v, _ in seen), sum(field for _, field in seen)
    middle_value, middle_q = seen[len(seen) // 2]
    # the whole front advanced together, and (P1 only, to save time) one vertex alone
    for v, field in ((value, q), (middle_value, middle_q))[:1 if quadratic else 2]:
        step = 1e-4
        ahead, behind = (potential(solve(lifted(base.nodes + s * field))) for s in (step, -step))
        assert v == pytest.approx((behind - ahead) / (2 * step), rel=1e-6)


def _held_outside(mesh):
    """A cylinder with every mode on its front: the outer surface follows a uniform strain, the ends are free."""
    strain = np.array([[0.1, 0.3, 0.0], [0.3, 1.0, 0.4], [0.0, 0.5, 0.0]])
    fixed = {(int(n), axis): mesh.nodes[n] @ strain[axis] for n in np.unique(mesh.tagged_faces["outer"])
             for axis in range(3)}
    return solve_elasticity_3d(mesh, prescribed_displacement=fixed, **MATERIAL)


def _shear_and_tension(mesh):
    """A quarter body held on z = -height only, under oblique traction on the top: every mode on the front."""
    fixed = {(int(n), axis): 0.0 for n in np.unique(mesh.tagged_faces["z0"]) for axis in range(3)}
    return solve_elasticity_3d(mesh, prescribed_displacement=fixed, traction={"z1": (0.3, 0.5, 1.0)}, **MATERIAL)


def test_the_field_stays_in_the_faces_at_the_ends(monkeypatch):
    """A front that meets its end faces obliquely: q must slide along them, or J counts a change of the body's shape."""
    base = cylinder(0.25, 8, layers=2, growth=1.6)
    nodes = base.nodes.copy()
    nodes[:, 0] += 0.5 * nodes[:, 2]
    mesh = Mesh3D(nodes, base.tets, tagged_faces=base.tagged_faces)
    front, seen = _recorded(monkeypatch, _held_outside(mesh), mesh, mesh.num_nodes)
    assert np.allclose(np.abs(front.extension_direction[1]), np.array([1.0, 0.0, 0.5]) / np.sqrt(1.25))
    for tag in ("z0", "z1"):
        on = np.unique(mesh.tagged_faces[tag])
        assert max(np.abs(q[on]).max() for _, q in seen) > 0.5
        assert max(np.abs(q[on, 2]).max() for _, q in seen) < 1e-14


# ---- E3, U1: invariances --------------------------------------------------------------------------------------------

def _same(a, b, tolerance=1e-9, scale=1.0):
    k = np.abs(factors(a)).max()
    assert np.allclose(factors(b) / scale, factors(a), rtol=0, atol=tolerance * k)
    j = a.vertex_j_integral
    assert np.allclose(b.vertex_j_integral / scale ** 2, j, rtol=0, atol=tolerance * j.max())


def test_loads_scale_and_add(straight):
    mesh, mixed = straight
    parts = [solve_straight(mesh, k, free_ends=True, **MATERIAL) for k in ((1.0, 0.5, 0.0), (0.0, 0.0, 0.7))]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", CrackClosureWarning)
        whole, one, two = (_front(r, mesh) for r in (mixed, *parts))
    assert np.allclose(factors(one) + factors(two), factors(whole), rtol=0, atol=1e-9)
    double = dataclasses.replace(mixed, displacement=2 * mixed.displacement, stress=2 * mixed.stress)
    _same(whole, _front(double, mesh), scale=2.0)


def test_linear_tetrahedra_are_told_once(straight):
    """K on linear elements is far lower at the same mesh: one warning, at the caller, and none on quadratic ones."""
    mesh, result = straight
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        crack_front_integrals(result, mesh, crack_faces=CRACK, integration_annulus_radii=RINGS, **MATERIAL)
    told = [w for w in caught if w.category is LinearCrackElementsWarning]
    assert len(told) == 1 and told[0].filename == __file__ and "QuadraticMesh3D" in str(told[0].message)
    solid = QuadraticMesh3D.from_mesh(cylinder(0.2, 8, layers=2, growth=1.6))
    with warnings.catch_warnings():
        warnings.simplefilter("error", LinearCrackElementsWarning)
        _front(solve_straight(solid, (1.0, 0.0, 0.0), **MATERIAL), solid)


def test_rigid_motion_and_numbering(straight):
    mesh, result = straight
    front = _front(result, mesh)
    a, b = 0.7, -1.1
    turn = (np.array([[1, 0, 0], [0, np.cos(a), -np.sin(a)], [0, np.sin(a), np.cos(a)]])
            @ np.array([[np.cos(b), -np.sin(b), 0], [np.sin(b), np.cos(b), 0], [0, 0, 1]]))
    order = np.random.default_rng(3).permutation(mesh.num_nodes)                # new number of each vertex
    nodes, u = np.empty_like(mesh.nodes), np.empty_like(mesh.nodes)
    nodes[order], u[order] = mesh.nodes @ turn.T + [3.0, -2.0, 5.0], result.displacement @ turn.T
    moved = Mesh3D(nodes, order[mesh.tets], tagged_faces={t: order[f] for t, f in mesh.tagged_faces.items()})
    stress = turn @ result.stress @ turn.T
    turned = {name: np.empty_like(u) for name in ("applied_force", "reaction_force")}
    for name, values in turned.items():
        values[order] = getattr(result, name) @ turn.T
    again = _front(dataclasses.replace(result, displacement=u, stress=stress, **turned), moved)
    assert np.allclose(again.position, front.position @ turn.T + [3.0, -2.0, 5.0], atol=1e-12)
    _same(front, again)


@pytest.mark.parametrize("length, modulus", [(1e-9, 1.0), (1e-6, 1e6), (1e-3, 1e12), (1e3, 1e-6), (1.0, 1e6)])
def test_units_do_not_matter(straight, length, modulus):
    """U1: the solve and the integrals with lengths of ``length`` m and stresses of ``modulus`` Pa."""
    mesh, result = straight
    scaled = Mesh3D(length * mesh.nodes, mesh.tets, tagged_faces=mesh.tagged_faces)
    factor = modulus * np.sqrt(length)
    material = dict(youngs_modulus=modulus, poisson_ratio=NU)
    again = solve_straight(scaled, tuple(factor * np.array([1.0, 0.5, 0.7])), free_ends=True, **material)
    a = _front(result, mesh)
    b = _front(again, scaled, rings=[(0.3 * length, 0.7 * length)], **material)
    assert np.allclose(factors(b) / factor, factors(a), rtol=0, atol=1e-9)
    assert np.allclose(b.vertex_j_integral / (modulus * length), a.vertex_j_integral, rtol=1e-9)
    assert np.allclose(front_factors(b)[:, 1:-1] / factor, front_factors(a)[:, 1:-1], rtol=0, atol=1e-9)
    assert np.isnan(front_factors(b)[:, [0, -1]]).all() and np.isnan(b.j_integral[:, [0, -1]]).all()
    assert b.loads_checked is False and b.units["tearing_stress_intensity_factor"] == "N/m^(3/2)"


# ---- the front ------------------------------------------------------------------------------------------------------

def test_the_front_and_its_frame():
    mesh = quarter_ellipse(0.25, 12, c=2.0, width=8.0, height=4.0, growth=2.0)
    _, _, normal, edges, behind = fracture3d._crack(mesh, CRACK)
    assert np.allclose(normal, [0, 0, 1])
    ahead = (mesh.nodes[edges[:, 0]] + mesh.nodes[edges[:, 1]]) / 2 - mesh.nodes[behind]
    (chain, closed), = fracture3d._chains(edges)
    front = fracture3d._front(chain, closed, mesh.nodes, normal, list(zip(map(tuple, edges.tolist()), ahead)))
    x, y = front.points[:, 0] / 2, front.points[:, 1]
    assert not closed and np.allclose(x ** 2 + y ** 2, 1)
    exact = np.column_stack([x / 2, y, 0 * x])
    exact /= np.linalg.norm(exact, axis=1)[:, None]
    assert np.all(np.einsum("ki,ki->k", front.ahead, exact) > 0.99)
    assert np.allclose(np.cross(front.ahead, normal), front.tangent)
    curvature = 2.0 / (4 * y ** 2 + x ** 2) ** 1.5
    assert np.allclose(front.curvature[1:-1], curvature[1:-1], rtol=0.06)


@pytest.mark.parametrize("load", ["stretch", "shear"])
def test_a_whole_crack_gives_the_quarters_values(load):
    """A closed front, and the ends of the quarter on symmetry planes (both ends in tension, one in shear) and on an
    antisymmetry plane (the other end in shear)."""
    quarter = quarter_ellipse(0.25, 4, width=2.5, height=2.5, growth=2.0)
    whole = joined(joined(quarter, 0), 1)
    part = _front(solve_quarter(quarter, load), quarter, rings=WIDE)
    x, y, z = whole.nodes.T
    strained = np.column_stack([-NU * x, -NU * y, z] if load == "stretch" else [0 * z, 2 * (1 + NU) * z, 0 * z])
    held = {(int(n), axis): strained[n, axis] for tag in ("x1", "y1", "z0", "z1")
            for n in np.unique(whole.tagged_faces[tag]) for axis in range(3)}
    result = solve_elasticity_3d(whole, prescribed_displacement=held, **MATERIAL)
    ring = _front(result, whole, rings=WIDE)
    assert len(ring.front_nodes) == 16 and not ring.front_end.any()
    assert np.array_equal(part.on_symmetry_plane, part.front_end) and part.front_end.sum() == 2
    for k, position in enumerate(part.position):
        at = np.argmin(np.linalg.norm(ring.position - position, axis=1))
        # at an end the quarter leaves out mirror images whose quadrature points differ: 1.1e-4 here, 1e-5 with 16^3
        # points in a tetrahedron
        tolerance = 3e-4 if part.front_end[k] else 1e-9
        difference = np.abs(factors(ring)[:, at] - factors(part)[:, k]).max()
        assert difference <= tolerance * np.abs(factors(part)).max()
        assert ring.vertex_j_integral[0, at] == pytest.approx(part.vertex_j_integral[0, k], rel=1e-9)
    match = [np.argmin(np.linalg.norm(ring.position - x, axis=1)) for x in part.position]
    means = front_factors(part)
    assert np.allclose(front_factors(ring)[:, match], means, rtol=0, atol=3e-4 * np.abs(means).max())
    with pytest.raises(ValueError, match="radius of curvature"):
        _front(solve_quarter(quarter, load), quarter, rings=WIDE, front_averaging_length=0.7)
    zeros = (factors(part)[:, part.front_end] == 0).sum(axis=0)
    assert sorted(zeros.tolist()) == ([1, 1] if load == "stretch" else [1, 2])


@pytest.mark.parametrize("degrees, square", [(0.0, True), (3.0, True), (6.0, False)])
def test_only_a_front_at_a_right_angle_ends_on_a_symmetry_plane(degrees, square):
    base = cylinder(0.25, 8, layers=2, growth=1.6)
    nodes = base.nodes.copy()
    nodes[:, 0] += np.tan(np.radians(degrees)) * nodes[:, 2]
    mesh = Mesh3D(nodes, base.tets, tagged_faces=base.tagged_faces)
    held = {(int(n), axis): 0.0 if axis != 1 else nodes[n, 1] for n in np.unique(mesh.tagged_faces["outer"])
            for axis in range(3)}
    held.update({(int(n), 2): 0.0 for tag in ("z0", "z1") for n in np.unique(mesh.tagged_faces[tag])})
    front = _front(solve_elasticity_3d(mesh, prescribed_displacement=held, **MATERIAL), mesh)
    assert front.front_end.tolist() == [True, False, True]
    assert front.on_symmetry_plane.tolist() == [square, False, square]
    assert np.all((front.vertex_tearing_stress_intensity_factor[0, [0, 2]] == 0) == square)


# ---- averages along the front ---------------------------------------------------------------------------------------

EVEN, ODD = np.array([1.0, 1.0, 1.0, -1.0]), np.array([1.0, -1.0, -1.0, 1.0])       # J, K_I, K_II, K_III at the ends


def _averaged(function, count, *, parity, width=None, spread=0.0):
    """``_averages`` of the vertex values function(angle) of a quarter circle, with uneven spacing for ``spread``."""
    x = np.linspace(0, 1, count + 1)
    arc = np.pi / 2 * (x + spread * np.sin(6 * x) * x * (1 - x))
    step = np.diff(arc)
    area = np.concatenate([step[:1], step[1:] + step[:-1], step[-1:]]) / 2
    spacing = np.concatenate([step[:1], (step[1:] + step[:-1]) / 2, step[-1:]])
    values = np.stack([function(arc)] * 4, axis=1)
    return values, fracture3d._averages(values, arc, area, spacing, None, width, parity)


def test_a_straight_line_is_kept_and_an_alternation_removed():
    """S6. The ends at free faces are nan and do not enter the other averages."""
    values, mean = _averaged(lambda s: 2 + 3 * s, 9, parity=[None, None], spread=0.4)
    assert np.isnan(mean[[0, -1]]).all() and np.allclose(mean[1:-1], values[1:-1], rtol=1e-12)
    values, same = _averaged(lambda s: np.cos(7 * s), 9, parity=[EVEN, None], width=0.0)
    assert np.array_equal(same[:-1], values[:-1]) and np.isnan(same[-1]).all()
    spoiled = lambda s: np.where((s == 0) | (s == s[-1]), 1e6, 1.0)
    assert np.allclose(_averaged(spoiled, 9, parity=[None, None])[1][1:-1], 1.0, rtol=1e-12)
    alternating = lambda s: 1 + 0.1 * (-1.0) ** np.arange(len(s))
    assert np.allclose(_averaged(alternating, 8, parity=[EVEN, EVEN])[1][:, :3], 1.0, rtol=1e-12)


def test_the_fit_is_weighted_by_distance_and_area():
    """Against numpy's own weighted fit, on an uneven front with rough values and a free face at each end."""
    rough = np.random.default_rng(5).normal(size=10)
    values, mean = _averaged(lambda s: rough, 9, parity=[None, None], width=0.6, spread=0.5)
    x = np.linspace(0, 1, 10)
    arc = np.pi / 2 * (x + 0.5 * np.sin(6 * x) * x * (1 - x))
    area = np.r_[0, arc[2:] - arc[:-2], 0] / 2
    for k in range(3, 7):
        weight = np.maximum(1 - np.abs(arc - arc[k]) / 0.6, 0) * area
        assert np.count_nonzero(weight) >= 3
        line = np.polyfit(arc - arc[k], rough, 1, w=np.sqrt(weight))
        assert mean[k, 0] == pytest.approx(line[1], rel=1e-10)


def test_the_window_follows_a_smooth_curve():
    """S5: K = cos(angle), even at one end and odd at the other, as in bending."""
    errors = []
    for count in (16, 32):
        values, mean = _averaged(np.cos, count, parity=[EVEN, ODD])
        errors.append(np.abs(mean - values)[:, 1].max())
    print(f"\nS5: {100 * np.array(errors)} %")
    assert errors[0] <= 0.01 and np.log2(errors[0] / errors[1]) >= 1.8
    uneven = _averaged(np.cos, 16, parity=[EVEN, ODD], spread=0.4)
    assert np.abs(uneven[1] - uneven[0])[:, 1].max() <= 0.02


def test_the_averages_of_a_result():
    """S1 at the coarser spacing: the diagonals of every second layer turned over, so that single vertices alternate."""
    mesh = QuadraticMesh3D.from_mesh(cylinder(0.1, 16, layers=3, growth=1.4, mirrored=True))
    result = solve_straight(mesh, (1.0, 0.0, 0.0), **MATERIAL)
    front = _front(result, mesh, rings=[(0.2, 0.6)])
    single, mean = np.abs(factors(front)[0] - 1).max(), np.abs(front.opening_stress_intensity_factor[0] - 1).max()
    print(f"\nS1 I, 3 layers: K vertex {100 * single:.2f} %, average {100 * mean:.2f} %, scatter {front.front_scatter}")
    assert mean <= 0.02 and np.abs(front.j_integral[0] / (1 - NU ** 2) - 1).max() <= 0.04
    assert front.front_scatter[0] == pytest.approx(np.abs(factors(front)[0] - front.opening_stress_intensity_factor[0])
                                                   .max() / front.opening_stress_intensity_factor.max())
    raw = _front(result, mesh, rings=[(0.2, 0.6)], front_averaging_length=0.0)
    assert np.array_equal(raw.j_integral, front.vertex_j_integral) and raw.front_scatter[0] == 0
    with pytest.raises(ValueError, match="front_averaging_length"):
        _front(result, mesh, front_averaging_length=-1.0)


def test_two_fronts(straight):
    """Two bodies give two fronts, one after the other."""
    mesh, one = straight
    shift, n = np.array([5.0, 0.0, 0.0]), mesh.num_nodes
    pair = Mesh3D(np.vstack([mesh.nodes, mesh.nodes + shift]), np.vstack([mesh.tets, mesh.tets + n]),
                  tagged_faces={t: np.vstack([f, f + n]) for t, f in mesh.tagged_faces.items()})
    both = _front(dataclasses.replace(one, **{name: np.concatenate([getattr(one, name)] * 2) for name in (
        "displacement", "stress", "applied_force", "reaction_force")}), pair)
    single = _front(one, mesh)
    assert both.front_index.tolist() == [0] * 4 + [1] * 4 and both.arc_length[4] == 0
    assert np.allclose(factors(both), np.tile(factors(single), 2), atol=1e-12)


@pytest.mark.parametrize("ratio, marked", [(-0.015, False), (-0.025, True)])
def test_a_negative_opening_within_the_mesh_error_is_not_an_overlap(straight, ratio, marked):
    """K_I of a crack in pure shear is 0 but for the mesh, -1.1 % of the largest |K| in two of eleven cracks measured."""
    mesh, _result = straight
    fields = ("displacement", "stress", "applied_force", "reaction_force")
    opening, shear = (solve_straight(mesh, k, free_ends=True, **MATERIAL) for k in ((1.0, 0, 0), (0, 1.0, 0)))

    def front(factor):
        both = dataclasses.replace(shear, **{n: getattr(shear, n) + factor * getattr(opening, n) for n in fields})
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            found = _front(both, mesh)
        k = [getattr(found, f"{m}_stress_intensity_factor") for m in ("opening", "sliding", "tearing")]
        return found, [w for w in caught if w.category is CrackClosureWarning], np.nanmin(k[0]) / np.nanmax(np.abs(k))
    low, high = -0.2, 0.1
    for _ in range(12):                                          # the factor that gives the ratio, whatever the mesh adds
        middle = (low + high) / 2
        low, high = (middle, high) if front(middle)[2] < ratio else (low, middle)
    found, told, reached = front((low + high) / 2)
    assert reached == pytest.approx(ratio, abs=2e-3)
    assert bool(told) == found.faces_overlap.any() == marked


def test_overlapping_faces_are_marked():
    """N1: pure bending closes half of a circular crack. The quarter body sees the open half; its mirror is closed."""
    mesh = quarter_ellipse(0.25, 6, width=4.0, height=4.0, growth=2.0)
    result = solve_quarter(mesh, "bending")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", CrackClosureWarning)       # on x = 0 K_I is 0 and its error may be < 0
        front = _front(result, mesh, rings=WIDE)
    angle = np.arctan2(front.position[:, 1], front.position[:, 0])
    exact = circular_crack("bending", angle, NU)[0]
    assert not front.faces_overlap[0, exact > 0.05 * exact.max()].any()
    closed = dataclasses.replace(result, displacement=-result.displacement, stress=-result.stress)
    with pytest.warns(CrackClosureWarning, match="overlap") as caught:
        mirrored = _front(closed, mesh, rings=WIDE)
    assert [w.category for w in caught].count(CrackClosureWarning) == 1          # and one for the linear elements
    assert mirrored.faces_overlap[0, exact > 0.05 * exact.max()].all()
    assert np.array_equal(mirrored.opening_stress_intensity_factor, -front.opening_stress_intensity_factor)


# ---- R1, L1: refusals -----------------------------------------------------------------------------------------------

@pytest.mark.parametrize("change, message", [
    (dict(crack_faces=("upper", "missing")), "not a nonempty exterior face tag"),
    (dict(crack_faces=("upper", "upper")), "two exterior face tags"),
    (dict(crack_faces=("z0", "z1")), "share no vertex"),
    (dict(crack_faces=("upper", "z0")), "crack_faces"),
    (dict(integration_annulus_radii=[(0.1, 0.7)]), "first layer of elements"),
    (dict(integration_annulus_radii=[(0.7, 0.3)]), "r_out must exceed r_in"),
    (dict(integration_annulus_radii=[(0.3, 1.2)]), "neither a crack face nor the face"),
    (dict(youngs_modulus=1.0 + 1e-6), "another material"),
    (dict(poisson_ratio=0.31), "another material"),
    (dict(poisson_ratio=0.5), "poisson_ratio"),
    (dict(traction={"upper": (0.0, 1.0, 0.0)}), "acts on a crack face"),
    (dict(body_force_density=(0.0, 0.0, 1.0)), "without body force")])
def test_refusals(straight, change, message):
    mesh, result = straight
    arguments = dict(crack_faces=CRACK, integration_annulus_radii=RINGS, **MATERIAL)
    with pytest.raises(ValueError, match=message):
        crack_front_integrals(result, mesh, **{**arguments, **change})


def test_a_load_away_from_the_crack_is_accepted(straight):
    mesh, result = straight
    front = _front(result, mesh, traction={"outer": (1.0, 0.0, 0.0), "upper": (0.0, 0.0, 0.0)})
    assert front.loads_checked is False                                    # no word about a body force
    front = _front(result, mesh, traction={}, body_force_density=(0.0, 0.0, 0.0))
    assert front.loads_checked is True and not front.on_symmetry_plane.any()


@pytest.mark.parametrize("quadratic", [False, True])
@pytest.mark.parametrize("load, message", [
    (dict(traction={"upper": (0.0, -0.1, 0.0), "lower": (0.0, 0.1, 0.0)}), "carries a load"),
    (dict(body_force_density=(0.0, 1.0, 0.0)), "carries a load"),
    (dict(wedge=True), "holds the body inside"),
    (dict(inside=True), "holds the body inside")])
def test_a_load_near_the_front_is_refused_without_being_told(load, message, quadratic):
    """J is wrong for each of these; the nodal forces of the result show them, whatever the caller says."""
    mesh = cylinder(0.25, 8, layers=2, growth=1.6)
    mesh = QuadraticMesh3D.from_mesh(mesh) if quadratic else mesh
    held = {(int(n), axis): 0.0 for n in np.unique(mesh.tagged_faces["outer"]) for axis in range(3)}
    load = dict(load)
    radius = np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1])
    if load.pop("wedge", False):                                       # the crack held open at 0.4 < r < 0.66
        for tag, opening in (("upper", 0.1), ("lower", -0.1)):
            on = np.unique(mesh.tagged_faces[tag])
            held.update({(int(n), 1): opening for n in on[(radius[on] > 0.4) & (radius[on] < 0.66)]})
    if load.pop("inside", False):
        z = mesh.nodes[:, 2]
        middle = (mesh.nodes[:, 0] > 0.2) & (radius < 0.65) & (z > z.min() + 1e-9) & (z < z.max() - 1e-9)
        held.update({(int(n), 1): 0.1 for n in np.flatnonzero(middle)})
    result = solve_elasticity_3d(mesh, prescribed_displacement=held, **load, **MATERIAL)
    assert np.abs(result.displacement).max() > 0                       # the case is not empty
    for told in ({}, dict(body_force_density=(0.0, 0.0, 0.0)), dict(traction={})):
        with pytest.raises(ValueError, match=message):
            _front(result, mesh, **told)


def test_an_r_in_equal_to_the_first_layer_to_rounding_is_accepted():
    """r_in = 0.2 on a tube whose first layer is 0.2 up to rounding: Windows's cos put the layer one ulp above it, and
    the run was refused as "r_in lies inside the first layer ..., which reaches 0.2 m". Built here with a layer of
    0.2 (1 + 1e-15), the tube is judged as at 0.2 and the test below's own refusal comes (before the change the layer
    refusal came)."""
    mesh = QuadraticMesh3D.from_mesh(cylinder(0.2 * (1 + 1e-15), 8, layers=2, growth=1.6))
    radius = np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1])
    held = {(int(n), axis): 0.0 for n in np.unique(mesh.tagged_faces["outer"]) for axis in range(3)}
    for tag, opening in (("upper", 0.1), ("lower", -0.1)):
        on = np.unique(mesh.tagged_faces[tag])
        held.update({(int(n), 1): opening for n in on[(radius[on] > 0.3) & (radius[on] < 0.75)]})
    result = solve_elasticity_3d(mesh, prescribed_displacement=held, **MATERIAL)
    with pytest.raises(ValueError, match="holds the body inside"):
        _front(result, mesh, rings=[(0.2, 0.4)])


def test_a_midpoint_reached_from_inside_the_tube_counts():
    """The crack held open at r = 0.3 to 0.75: in the tube (0.2, 0.4) only midpoints of edges that cross r_out are held,
    where q is not 0 yet, and J would be about half the right value."""
    mesh = QuadraticMesh3D.from_mesh(cylinder(0.2, 8, layers=2, growth=1.6))
    radius = np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1])
    held = {(int(n), axis): 0.0 for n in np.unique(mesh.tagged_faces["outer"]) for axis in range(3)}
    for tag, opening in (("upper", 0.1), ("lower", -0.1)):
        on = np.unique(mesh.tagged_faces[tag])
        held.update({(int(n), 1): opening for n in on[(radius[on] > 0.3) & (radius[on] < 0.75)]})
    result = solve_elasticity_3d(mesh, prescribed_displacement=held, **MATERIAL)
    vertices = mesh.linear_mesh.num_nodes
    assert not np.any((np.abs(result.reaction_force[:vertices]).max(axis=1) > 0) & (radius[:vertices] < 0.4))
    with pytest.raises(ValueError, match="holds the body inside"):
        _front(result, mesh, rings=[(0.2, 0.4)])


def _twisted(mesh):
    """One end held at a displacement that varies over it: a function of the place, so a moved vertex gets another."""
    x, r = mesh.nodes[:, 0], np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1])
    held = {(int(n), axis): 0.0 for n in np.unique(mesh.tagged_faces["outer"]) for axis in range(3)}
    held.update({(int(n), axis): 0.1 * (1 + axis) * x[n] * (1 - r[n])
                 for n in np.unique(mesh.tagged_faces["z1"]) for axis in range(3)})
    return solve_elasticity_3d(mesh, prescribed_displacement=held, **MATERIAL)


def test_an_end_held_at_a_varying_displacement_spoils_only_its_own_vertex(monkeypatch):
    """The other vertices have the derivative of the potential energy; the end's own J misses the work at the face."""
    base = cylinder(0.25, 8, layers=2, growth=1.6)
    mesh_at = lambda nodes: Mesh3D(nodes, base.tets, tagged_faces=base.tagged_faces)
    energy = lambda r: 0.5 * np.sum(r.reaction_force * r.displacement)
    with pytest.warns(CrackEndWarning, match="held at a displacement that varies") as caught:
        front, seen = _recorded(monkeypatch, _twisted(base), base, base.num_nodes)
    assert sum(w.category is CrackEndWarning for w in caught) == 1
    held = front.position[:, 2] == base.nodes[:, 2].max()
    assert held.sum() == 1 and np.array_equal(np.isnan(front.vertex_j_integral[0]), held)
    assert np.array_equal(front.end_held_unevenly[0], held) and np.isfinite(front.front_scatter).all()
    assert np.array_equal(np.isnan(front.j_integral[0]), front.front_end)
    errors = []
    for value, field in seen:
        ahead, behind = (energy(_twisted(mesh_at(base.nodes + s * field))) for s in (1e-4, -1e-4))
        errors.append(abs(value * 2e-4 / (behind - ahead) - 1))
    print(f"\nheld end: J against the energy {errors}")
    assert np.array_equal(np.array(errors) > 1e-6, held)
    nodes = base.nodes.copy()
    nodes[:, 0] += 0.5 * nodes[:, 2]                                   # an oblique end: every vertex's q reaches it
    with pytest.raises(ValueError, match="right angle"):
        _front(_twisted(mesh_at(nodes)), mesh_at(nodes))


def _loaded(mesh, traction):
    held = {(int(n), axis): 0.0 for n in np.unique(mesh.tagged_faces["outer"]) for axis in range(3)}
    return solve_elasticity_3d(mesh, prescribed_displacement=held, traction={"z1": traction}, **MATERIAL)


@pytest.mark.parametrize("quadratic", [False, True])
@pytest.mark.parametrize("traction", [(0.0, 0.0, 1.0), (0.5, 1.0, 0.0),
                                      lambda p, n: np.column_stack([p[:, 1], 1 + p[:, 0], p[:, 0] ** 2])])
def test_a_loaded_end_face_spoils_only_its_own_vertex(monkeypatch, traction, quadratic):
    base = cylinder(0.25, 8, layers=2, growth=1.6)

    def mesh_at(nodes):
        mesh = Mesh3D(nodes, base.tets, tagged_faces=base.tagged_faces)
        return QuadraticMesh3D.from_mesh(mesh) if quadratic else mesh
    energy = lambda r: -0.5 * np.sum(r.applied_force * r.displacement)
    mesh = mesh_at(base.nodes)
    with pytest.warns(CrackEndWarning, match="carries a load") as caught:
        front, seen = _recorded(monkeypatch, _loaded(mesh, traction), mesh, base.num_nodes)
    assert sum(w.category is CrackEndWarning for w in caught) == 1
    end = front.position[:, 2] == base.nodes[:, 2].max()
    assert np.array_equal(front.end_loaded[0], end) and not front.end_held_unevenly.any()
    assert np.array_equal(np.isnan(front.vertex_j_integral[0]), end) and np.isfinite(front.front_scatter).all()
    step, errors = 2.5e-5, []
    for value, field in seen:
        ahead, behind = (energy(_loaded(mesh_at(base.nodes + s * field), traction)) for s in (step, -step))
        errors.append(abs(value * 2 * step / (behind - ahead) - 1))
    assert np.array_equal(np.array(errors) > 1e-6, end)


def test_a_loaded_end_is_no_symmetry_plane_and_not_oblique():
    mesh = cylinder(0.25, 8, layers=3, growth=1.6)
    result = solve_straight(mesh, (1.0, 0.6, 0.0), **MATERIAL)
    assert _front(result, mesh).on_symmetry_plane.sum() == 2
    with pytest.warns(CrackEndWarning, match="carries a load"):         # told, though the result has no such load
        front = _front(result, mesh, traction={"z1": (0.0, 1.0, 0.0)})
    end = front.end_loaded[0]
    assert end.sum() == 1 and np.isnan(front.j_integral[0, end]).all()
    assert np.array_equal(front.on_symmetry_plane, front.front_end & ~end)
    # the averages of the other vertices use neither the end's own value nor a mirror image in its face
    values = np.zeros((len(end), 4))
    values[:, 0] = np.where(end, 1e6, front.vertex_j_integral[0])
    edge = np.diff(front.arc_length).mean()
    parity = [None if out else np.ones(4) for out in end[[0, -1]]]
    alone = fracture3d._averages(values, front.arc_length, np.where(front.front_end, edge / 2, edge),
                                 np.full(len(end), edge), None, None, parity)[:, 0]
    assert np.allclose(front.j_integral[0, ~end], alone[~end], rtol=1e-9)
    base = cylinder(0.25, 8, layers=2, growth=1.6)
    nodes = base.nodes.copy()
    nodes[:, 0] += 0.5 * nodes[:, 2]
    slanted = Mesh3D(nodes, base.tets, tagged_faces=base.tagged_faces)
    with pytest.raises(ValueError, match="right angle"):
        _front(_loaded(slanted, (0.0, 0.0, 1.0)), slanted)


def test_the_ends_at_free_faces_against_a_closed_form():
    """With nu = 0 the plane-strain field leaves the end faces free, so K_I, K_II and K_III = 0 are exact at the ends
    too. Without the integral over the end faces a false K_III of 64 % appears there."""
    mesh = QuadraticMesh3D.from_mesh(cylinder(0.1, 16, layers=3, growth=1.4))
    material = dict(youngs_modulus=1.0, poisson_ratio=0.0)
    front = _front(solve_straight(mesh, (1.0, 0.6, 0.0), free_ends=True, **material), mesh, rings=[(0.2, 0.6)],
                   **material)
    error = np.abs(factors(front) - np.array([[1.0], [0.6], [0.0]])).max(axis=1)
    print(f"\nfree ends, nu = 0: K errors {np.round(100 * error, 2)} %")
    assert not front.on_symmetry_plane.any() and front.front_end.tolist() == [True, False, False, True]
    assert error.max() <= 0.03


def test_a_crack_that_is_not_planar_is_refused(straight):
    mesh, result = straight
    nodes = mesh.nodes.copy()
    away = np.setdiff1d(np.unique(np.concatenate([mesh.tagged_faces[t] for t in CRACK])),
                        np.flatnonzero(np.hypot(nodes[:, 0], nodes[:, 1]) == 0))
    nodes[away, 1] += 1e-3
    with pytest.raises(ValueError, match="not planar"):
        _front(result, Mesh3D(nodes, mesh.tets, tagged_faces=mesh.tagged_faces))


def test_faces_tied_inside_the_crack_are_refused():
    """An edge across the crack whose two ends lie on the front: its P2 midpoint would join the two faces."""
    tets = np.array([[0, 1, 2, 4], [0, 3, 1, 4], [0, 2, 1, 5], [0, 1, 3, 5]])
    nodes = np.array([[0, 0, 0], [1, 0, 0], [0.5, 1, 0], [0.5, -1, 0], [0.5, 0, 1], [0.5, 0, -1.0]])
    upper = np.array([[0, 2, 1], [0, 1, 3]])
    lower = upper[:, ::-1]
    assert Mesh3D(nodes, tets).num_tets == 4
    with pytest.raises(ValueError, match="joins two front vertices"):
        fracture3d._front_edges(upper, lower)
