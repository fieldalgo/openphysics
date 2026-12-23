# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fsi: the plane-strain St. Venant–Kirchhoff solid and the steady coupling, code verification (checks
registered 2026-12-22).

- V1: manufactured displacement u = 0.1 (sin(pi x) sin(pi y), x^2 y (1 - y)) on the unit square, E = 1, nu = 0.3,
  the body force from the St. Venant–Kirchhoff model typed here (sympy); P2 meshes n = 8, 16, 32, the load in 8
  increments: the L2 error falls and its observed order over the last pair is >= 2.7.
- V2: a rigid rotation by 90 degrees prescribed on the boundary: the second Piola-Kirchhoff stress is <= 1e-12 E.
- V3: the CSM1 bar under 1e-4 of its gravity load: u_y(A) of St. Venant–Kirchhoff against linear plane-strain
  elasticity (galerkin.elasticity, P2, same mesh) within 1e-3.
- I: input refusals naming the argument. N2: two FSI1 runs on the coarsest benchmark mesh are bit-identical.
"""
import hashlib

import numpy as np
import pytest
import sympy as s

import fsi_cases as fc
from galerkin import _p2_geometry as p2
from galerkin.core.quadrature import triangle_symmetric_rule
from galerkin.elasticity import solve_elasticity
from galerkin.fsi import region_submesh, solve_fsi_steady_2d, solve_st_venant_kirchhoff_2d
from galerkin.mesh import Mesh, rectangle_mesh

X, Y = s.symbols("X Y", real=True)
SIDES = ("left", "right", "bottom", "top")


def _svk_body_force(ux, uy, E, nu):
    """b = -Div P for u = (ux, uy): P = F S, S = lam tr(E) I + 2 mu E, E = (F^T F - I)/2 (plane strain)."""
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    F = s.Matrix([[1 + s.diff(ux, X), s.diff(ux, Y)], [s.diff(uy, X), 1 + s.diff(uy, Y)]])
    Eg = (F.T * F - s.eye(2)) / 2
    S = lam * Eg.trace() * s.eye(2) + 2 * mu * Eg
    P = F * S
    b = [-(s.diff(P[c, 0], X) + s.diff(P[c, 1], Y)) for c in range(2)]
    fb = s.lambdify((X, Y), b, "numpy")
    fu = s.lambdify((X, Y), [ux, uy], "numpy")
    vec = lambda f: (lambda x, y: np.stack(np.broadcast_arrays(*f(x, y)), axis=-1).astype(float))   # noqa: E731
    return vec(fu), vec(fb)


def _l2_error(result, exact, mesh):
    space = p2.space(mesh)
    _g, area, _b, _w, _p = p2.affine_geometry(mesh)
    bary, weights = triangle_symmetric_rule(6)
    pts = np.einsum("qa,tad->tqd", bary, np.asarray(mesh.nodes)[np.asarray(mesh.triangles)])
    uh = np.einsum("qi,tic->tqc", p2.basis(bary), np.asarray(result.displacement)[space.cells])
    e = uh - exact(pts[..., 0], pts[..., 1])
    return float(np.sqrt(np.sum(area[:, None] * weights[None, :] * np.sum(e ** 2, axis=-1))))


def _v1_errors(sizes):
    E, nu = 1.0, 0.3
    exact, body = _svk_body_force(s.Rational(1, 10) * s.sin(s.pi * X) * s.sin(s.pi * Y),
                                  s.Rational(1, 10) * X ** 2 * Y * (1 - Y), E, nu)
    errors = []
    for n in sizes:
        mesh = rectangle_mesh(1.0, 1.0, n, n)
        r = solve_st_venant_kirchhoff_2d(mesh, youngs_modulus=E, poisson_ratio=nu,
                                         prescribed_displacement={k: exact for k in SIDES}, body_force_density=body,
                                         load_steps=8)   # one full step reaches another equilibrium at n = 16
        errors.append(_l2_error(r, exact, mesh))
    return errors


def test_v1_manufactured_order_on_the_two_coarsest_meshes(record_property):
    """V1 on n = 8 and 16 only, in the default run; the registered three-mesh check is the slow test below."""
    errors = _v1_errors((8, 16))
    order = float(np.log2(errors[0] / errors[1]))
    record_property("errors", errors)
    record_property("order", order)
    assert errors[0] > errors[1], errors
    assert order >= 2.7, order


@pytest.mark.slow
def test_v1_manufactured_orders(record_property):
    E, nu = 1.0, 0.3
    exact, body = _svk_body_force(s.Rational(1, 10) * s.sin(s.pi * X) * s.sin(s.pi * Y),
                                  s.Rational(1, 10) * X ** 2 * Y * (1 - Y), E, nu)
    errors = []
    for n in (8, 16, 32):
        mesh = rectangle_mesh(1.0, 1.0, n, n)
        r = solve_st_venant_kirchhoff_2d(mesh, youngs_modulus=E, poisson_ratio=nu,
                                         prescribed_displacement={k: exact for k in SIDES}, body_force_density=body,
                                         load_steps=8)   # one full step reaches another equilibrium at n = 16
        errors.append(_l2_error(r, exact, mesh))
    order = float(np.log2(errors[1] / errors[2]))
    record_property("errors", errors)
    record_property("order", order)
    assert errors[0] > errors[1] > errors[2], errors
    assert order >= 2.7, order


def test_v2_rigid_rotation_is_stress_free(record_property):
    E = 1e6
    R = np.array([[0.0, -1.0], [1.0, 0.0]])
    rotation = lambda x, y: np.stack([R[0, 0] * x + R[0, 1] * y - x, R[1, 0] * x + R[1, 1] * y - y], -1)  # noqa: E731
    mesh = rectangle_mesh(1.0, 1.0, 6, 6)
    r = solve_st_venant_kirchhoff_2d(mesh, youngs_modulus=E, poisson_ratio=0.3,
                                     prescribed_displacement={k: rotation for k in SIDES})
    grad, _area, _b, _w, _p = p2.affine_geometry(mesh)
    bary, _weights = triangle_symmetric_rule(6)
    G = p2.basis_gradients(grad, bary)
    U = np.asarray(r.displacement)[p2.space(mesh).cells]
    F = np.eye(2) + np.einsum("tqid,tic->tqcd", G, U)
    Eg = 0.5 * (np.einsum("tqki,tqkj->tqij", F, F) - np.eye(2))
    nu = 0.3
    lam, mu = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
    S = lam * (Eg[..., 0, 0] + Eg[..., 1, 1])[..., None, None] * np.eye(2) + 2 * mu * Eg
    record_property("max_S_over_E", float(np.max(np.abs(S))) / E)
    assert np.max(np.abs(S)) <= 1e-12 * E


def test_v3_small_load_limit_is_linear_elasticity(record_property):
    mesh, _map = region_submesh(fc.benchmark_meshes(1)[0], "solid")
    E, nu, g = fc.lame_to_youngs(0.5e6, 0.4), 0.4, 2.0 * 1e-4
    body = (0.0, -1000.0 * g)
    svk = solve_st_venant_kirchhoff_2d(mesh, youngs_modulus=E, poisson_ratio=nu,
                                       prescribed_displacement={"cylinder": (0.0, 0.0)}, body_force_density=body)
    lin = solve_elasticity(mesh, youngs_modulus=E, poisson_ratio=nu, plane="strain", element_order=2,
                           prescribed_displacement={("cylinder", 0): 0.0, ("cylinder", 1): 0.0},
                           body_force_density=body)
    uy_svk = svk.evaluate([fc.POINT_A])[0, 1]
    a = int(np.flatnonzero(np.all(np.isclose(np.asarray(mesh.nodes), fc.POINT_A), axis=1))[0])
    uy_lin = float(np.asarray(lin.displacement)[a, 1])
    record_property("uy_svk_lin", (float(uy_svk), uy_lin))
    assert abs(uy_svk / uy_lin - 1) <= 1e-3, (uy_svk, uy_lin)


def _benchmark_fsi(**kw):
    m = fc.benchmark_meshes(1)[0]
    base = dict(mass_density=1000.0, dynamic_viscosity=1.0, prescribed_velocity=fc.flow_conditions(0.2),
                youngs_modulus=fc.lame_to_youngs(0.5e6, 0.4), poisson_ratio=0.4,
                prescribed_displacement={"cylinder": (0.0, 0.0)})
    base.update(kw)
    return lambda: solve_fsi_steady_2d(m, **base)


@pytest.mark.parametrize("kw,error,words", [
    (dict(poisson_ratio=0.5), ValueError, "poisson_ratio"),
    (dict(youngs_modulus=0.0), ValueError, "youngs_modulus"),
    (dict(mass_density=-1.0), ValueError, "mass_density"),
    (dict(dynamic_viscosity="1 Pa s"), TypeError, "dynamic_viscosity"),
    (dict(fluid_region="water"), ValueError, "water"),
    (dict(mesh_stiffness="stiff"), ValueError, "mesh_stiffness"),
], ids=["poisson", "modulus", "density", "text", "region", "stiffness"])
def test_inputs_are_refused(kw, error, words):
    with pytest.raises(error) as err:
        _benchmark_fsi(**kw)()
    assert words in str(err.value)


@pytest.mark.parametrize("load", [1e-7, 1e-5, 1e-3])
def test_the_size_of_the_solid_does_not_change_the_answer(load, record_property):
    """A cantilever under its own weight with b L / E = load, from 1 nm to 100 km: the same u / L (registered 1e-10).

    The Newton floor used to be a force (1e-13 E times the area), not a force per depth: with it the parts of 1 mm
    and below did not converge at the two smaller loads, and those of 1 km and above stopped 2e-6 early."""
    E, reference, worst = 1e9, None, 0.0
    for size in (1.0, 1e-9, 1e-6, 1e-3, 1e3, 1e5):
        r = solve_st_venant_kirchhoff_2d(rectangle_mesh(size, 0.2 * size, 10, 2), youngs_modulus=E, poisson_ratio=0.3,
                                         prescribed_displacement={"left": (0.0, 0.0)},
                                         body_force_density=(0.0, -load * E / size))
        u = np.asarray(r.displacement) / size
        reference = u if reference is None else reference
        worst = max(worst, float(np.max(np.abs(u - reference)) / np.max(np.abs(reference))))
    record_property("worst", worst)
    assert worst <= 1e-10, worst


@pytest.mark.parametrize("load_steps", [1, 3])
@pytest.mark.parametrize("scale", [1e-6, 1e-12, 1e-18, 1e-24])
def test_a_small_load_or_displacement_moves_the_solid(scale, load_steps):
    """The steel cantilever of the independent review (7850 kg/m^3, 9.81 m/s^2) at 1e-3 of its weight, then smaller.

    The answer is proportional to a load this small. Newton used to stop before its first step when the load was
    below the rounding floor and returned zero; strains below eps were lost in F^T F - I."""
    mesh = rectangle_mesh(1.0, 0.1, 20, 2)

    def solve(s, weight, lift):
        r = solve_st_venant_kirchhoff_2d(
            mesh, youngs_modulus=200e9, poisson_ratio=0.3, load_steps=load_steps,
            prescribed_displacement={"left": (0.0, 0.0), **({"right": (0.0, s * lift)} if lift else {})},
            body_force_density=(0.0, -s * weight))
        return np.asarray(r.displacement) / s

    for weight, lift in ((7850 * 9.81, 0.0), (0.0, 1e-3)):
        reference = solve(1e-3, weight, lift)
        assert np.max(np.abs(reference)) > 0
        assert np.max(np.abs(solve(scale, weight, lift) - reference)) <= 1e-6 * np.max(np.abs(reference))


def test_nothing_applied_stays_exactly_at_rest():
    r = solve_st_venant_kirchhoff_2d(rectangle_mesh(1.0, 0.1, 4, 2), youngs_modulus=200e9, poisson_ratio=0.3,
                                     prescribed_displacement={"left": (0.0, 0.0)})
    assert not np.any(r.displacement) and len(r.residual_history) == 1


@pytest.mark.parametrize("load", [1e-7, 1e-5, 1e-3])
def test_the_size_of_the_solid_does_not_change_the_answer(load, record_property):
    """A cantilever under its own weight with b L / E = load, from 1 nm to 100 km: the same u / L (registered 1e-10).

    The Newton floor used to be a force (1e-13 E times the area), not a force per depth: with it the parts of 1 mm
    and below did not converge at the two smaller loads, and those of 1 km and above stopped 2e-6 early."""
    E, reference, worst = 1e9, None, 0.0
    for size in (1.0, 1e-9, 1e-6, 1e-3, 1e3, 1e5):
        r = solve_st_venant_kirchhoff_2d(rectangle_mesh(size, 0.2 * size, 10, 2), youngs_modulus=E, poisson_ratio=0.3,
                                         prescribed_displacement={"left": (0.0, 0.0)},
                                         body_force_density=(0.0, -load * E / size))
        u = np.asarray(r.displacement) / size
        reference = u if reference is None else reference
        worst = max(worst, float(np.max(np.abs(u - reference)) / np.max(np.abs(reference))))
    record_property("worst", worst)
    assert worst <= 1e-10, worst


@pytest.mark.parametrize("load_steps", [1, 3])
@pytest.mark.parametrize("scale", [1e-6, 1e-12, 1e-18, 1e-24])
def test_a_small_load_or_displacement_moves_the_solid(scale, load_steps):
    """The steel cantilever of the independent review (7850 kg/m^3, 9.81 m/s^2) at 1e-3 of its weight, then smaller.

    The answer is proportional to a load this small. Newton used to stop before its first step when the load was
    below the rounding floor and returned zero; strains below eps were lost in F^T F - I."""
    mesh = rectangle_mesh(1.0, 0.1, 20, 2)

    def solve(s, weight, lift):
        r = solve_st_venant_kirchhoff_2d(
            mesh, youngs_modulus=200e9, poisson_ratio=0.3, load_steps=load_steps,
            prescribed_displacement={"left": (0.0, 0.0), **({"right": (0.0, s * lift)} if lift else {})},
            body_force_density=(0.0, -s * weight))
        return np.asarray(r.displacement) / s

    for weight, lift in ((7850 * 9.81, 0.0), (0.0, 1e-3)):
        reference = solve(1e-3, weight, lift)
        assert np.max(np.abs(reference)) > 0
        assert np.max(np.abs(solve(scale, weight, lift) - reference)) <= 1e-6 * np.max(np.abs(reference))


def test_nothing_applied_stays_exactly_at_rest():
    r = solve_st_venant_kirchhoff_2d(rectangle_mesh(1.0, 0.1, 4, 2), youngs_modulus=200e9, poisson_ratio=0.3,
                                     prescribed_displacement={"left": (0.0, 0.0)})
    assert not np.any(r.displacement) and len(r.residual_history) == 1


def test_a_mesh_without_regions_or_interface_is_refused():
    plain = rectangle_mesh(1.0, 1.0, 2, 2)
    with pytest.raises(ValueError, match="regions"):
        solve_fsi_steady_2d(plain, mass_density=1.0, dynamic_viscosity=1.0, prescribed_velocity={},
                            youngs_modulus=1.0, poisson_ratio=0.3, prescribed_displacement={"left": (0.0, 0.0)})
    nodes = np.array([[0, 0], [1, 0], [0, 1], [5, 5], [6, 5], [5, 6]], dtype=float)
    apart = Mesh(nodes, np.array([[0, 1, 2], [3, 4, 5]]), {}, {}, regions=np.array([0, 1]),
                 region_names=["fluid", "solid"])
    with pytest.raises(ValueError, match="interface"):
        solve_fsi_steady_2d(apart, mass_density=1.0, dynamic_viscosity=1.0, prescribed_velocity={},
                            youngs_modulus=1.0, poisson_ratio=0.3, prescribed_displacement={"left": (0.0, 0.0)})


def test_n2_two_fsi1_runs_are_bit_identical():
    def digest(r):
        h = hashlib.sha256()
        for a in (r.flow.velocity, r.flow.pressure, r.solid.displacement):
            h.update(np.ascontiguousarray(a).tobytes())
        return h.hexdigest()
    assert digest(_benchmark_fsi()()) == digest(_benchmark_fsi()())


def test_a_small_load_is_solved_in_any_length_unit():
    """The same steel cantilever (1 m x 0.1 m, self weight 78.5 N/m^3) in metres and in millimetres (E in N/mm^2,
    the body force in N/mm^3) gives the same tip deflection: an earlier round-off floor in E times the area was
    1000 times larger relative to the residual in millimetres and returned exactly zero there."""
    tips = []
    for k in (1.0, 1e3):
        mesh = rectangle_mesh(1.0 * k, 0.1 * k, 20, 2)
        r = solve_st_venant_kirchhoff_2d(mesh, youngs_modulus=2e11 / k ** 2, poisson_ratio=0.3,
                                         prescribed_displacement={"left": (0.0, 0.0)},
                                         body_force_density=(0.0, -78.5 / k ** 3))
        tips.append(float(r.evaluate([(1.0 * k, 0.05 * k)])[0, 1]) / k)
    assert tips[0] < 0.0
    assert abs(tips[1] / tips[0] - 1) <= 1e-8, tips


def test_a_user_interface_tag_is_refused():
    """region_submesh tags the edges between regions "interface" itself; a mesh tag of that name was silently
    overwritten, so it is refused."""
    m = fc.benchmark_meshes(1)[0]
    edges = dict(m.boundary_edges)
    edges["interface"] = edges.pop("outflow")
    tagged = Mesh(m.nodes, m.triangles, {k: np.unique(v) for k, v in edges.items()}, edges, regions=m.regions,
                  region_names=m.region_names)
    with pytest.raises(ValueError, match='"interface" is reserved'):
        region_submesh(tagged, "fluid")
    with pytest.raises(ValueError, match='"interface" is reserved'):
        solve_fsi_steady_2d(tagged, mass_density=1000.0, dynamic_viscosity=1.0, prescribed_velocity=fc.flow_conditions(0.2),
                            youngs_modulus=1e6, poisson_ratio=0.4, prescribed_displacement={"cylinder": (0.0, 0.0)})


def test_a_third_region_is_refused_by_name():
    """Triangles of a third region made the interface lookup fail with a bare KeyError; both solvers now refuse them
    by name."""
    m = fc.benchmark_meshes(1)[0]
    regions = np.asarray(m.regions).copy()
    centroids = np.asarray(m.nodes)[np.asarray(m.triangles)].mean(axis=1)
    regions[(regions == 0) & (centroids[:, 0] > 2.0)] = 2
    three = Mesh(m.nodes, m.triangles, m.boundary, m.boundary_edges, regions=regions,
                 region_names=["fluid", "solid", "baffle"])
    with pytest.raises(ValueError, match="baffle"):
        solve_fsi_steady_2d(three, mass_density=1000.0, dynamic_viscosity=1.0, prescribed_velocity=fc.flow_conditions(0.2),
                            youngs_modulus=1e6, poisson_ratio=0.4, prescribed_displacement={"cylinder": (0.0, 0.0)})
    from galerkin.fsi import solve_transient_fsi_2d
    with pytest.raises(ValueError, match="baffle"):
        solve_transient_fsi_2d(three, mass_density=1000.0, dynamic_viscosity=1.0,
                               prescribed_velocity=fc.flow_conditions(0.2), youngs_modulus=1e6, poisson_ratio=0.4,
                               solid_mass_density=1000.0, prescribed_displacement={"cylinder": (0.0, 0.0)},
                               time=np.array([0.0, 0.01]))


def test_an_enclosed_fluid_is_refused():
    """With every fluid boundary prescribed the pressure level is set by a gauge only, so the steady solid's load is
    arbitrary; the steady solver accepted that, and now refuses it as the transient one does."""
    m = fc.benchmark_meshes(1)[0]
    bc = dict(fc.flow_conditions(0.2), outflow=fc.inflow(0.2))
    with pytest.raises(ValueError, match="is enclosed"):
        solve_fsi_steady_2d(m, mass_density=1000.0, dynamic_viscosity=1.0, prescribed_velocity=bc,
                            youngs_modulus=1e6, poisson_ratio=0.4, prescribed_displacement={"cylinder": (0.0, 0.0)})


def test_a_prescribed_interface_velocity_is_refused():
    """The coupling sets the fluid's velocity on the interface from the solid; a prescribed_velocity entry named
    "interface" was silently overwritten, so both solvers refuse it."""
    m = fc.benchmark_meshes(1)[0]
    bc = dict(fc.flow_conditions(0.2), interface=(9.0, 9.0))
    with pytest.raises(ValueError, match='must not name "interface"'):
        solve_fsi_steady_2d(m, mass_density=1000.0, dynamic_viscosity=1.0, prescribed_velocity=bc,
                            youngs_modulus=1e6, poisson_ratio=0.4, prescribed_displacement={"cylinder": (0.0, 0.0)})
    from galerkin.fsi import solve_transient_fsi_2d
    with pytest.raises(ValueError, match='must not name "interface"'):
        solve_transient_fsi_2d(m, mass_density=1000.0, dynamic_viscosity=1.0, prescribed_velocity=bc,
                               youngs_modulus=1e6, poisson_ratio=0.4, solid_mass_density=1000.0,
                               prescribed_displacement={"cylinder": (0.0, 0.0)}, time=np.array([0.0, 0.01]))
