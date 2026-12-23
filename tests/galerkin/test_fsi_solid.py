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


def test_straight_edges_keep_the_midpoints_on_their_chords():
    """straight_edges ties each tagged edge's P2 midpoint to its chord by reducing the degrees of freedom: the tagged
    midpoints are the means of their ends, the reduced tangent is symmetric, and a cantilever (L = 1, t = 0.1, two
    elements through the thickness) with its top, bottom and tip edges straight is a little stiffer than the free P2
    one (measured 3.5 %, within the 5 % allowed here; the convergence of that difference is a study record)."""
    import galerkin.fsi as fsi
    mesh = rectangle_mesh(1.0, 0.1, 20, 2)
    space = p2.space(mesh)
    nodes = np.asarray(mesh.nodes)
    f = np.zeros((space.size, 2))
    for a, b in np.sort(np.asarray(mesh.boundary_edges["right"]), axis=1).tolist():
        h = abs(nodes[b, 1] - nodes[a, 1])
        f[a, 1] += h / 6
        f[b, 1] += h / 6
        f[space.edge_dof[(a, b)], 1] += 2 * h / 3
    f *= 1e-3
    kw = dict(youngs_modulus=1e6, poisson_ratio=0.3, prescribed_displacement={"left": (0.0, 0.0)}, force_per_depth=f)
    free_ = solve_st_venant_kirchhoff_2d(mesh, **kw)
    tied = solve_st_venant_kirchhoff_2d(mesh, **kw, straight_edges=("top", "bottom", "right"))
    u = np.asarray(tied.displacement)
    for tag in ("top", "bottom", "right"):
        for a, b in np.sort(np.asarray(mesh.boundary_edges[tag]), axis=1).tolist():
            assert np.allclose(u[space.edge_dof[(a, b)]], 0.5 * (u[a] + u[b]), rtol=0, atol=1e-14 * np.abs(u).max())
    ratio = float(tied.evaluate([(1.0, 0.05)])[0, 1] / free_.evaluate([(1.0, 0.05)])[0, 1])
    assert 0.95 < ratio < 1.0, ratio
    solid = fsi._Solid(mesh, *fsi._lame(1e6, 0.3))
    rows = fsi._straight_rows(mesh, solid, ("top", "bottom", "right"))
    free = np.ones(2 * solid.n2, dtype=bool)
    left = np.unique(np.asarray(mesh.boundary_edges["left"]))
    free[np.concatenate([left, left + solid.n2])] = False
    tie = fsi._Tie(solid.n2, rows, free)
    import scipy.sparse as sps
    Je = solid.jacobian(np.zeros((len(solid.dofs), 12)))
    K = sps.csr_matrix((Je.ravel(), (np.repeat(solid.dofs, 12, axis=1).ravel(), np.tile(solid.dofs, (1, 12)).ravel())),
                       (2 * solid.n2, 2 * solid.n2))
    Kr = tie.matrix(K)
    assert abs(Kr - Kr.T).max() <= 1e-13 * abs(Kr).max()
    with pytest.raises(ValueError, match="straight_edges"):
        solve_st_venant_kirchhoff_2d(mesh, **kw, straight_edges=("lid",))


@pytest.mark.parametrize("straight", [False, True])
def test_a_uniform_pressure_through_the_interface_compresses_the_block_exactly(straight):
    """The fluid's consistent P2 forces of a uniform pressure on the interface (1/6, 2/3, 1/6 of p L per edge), handed
    to a quadratic solid block by the coupling's transfer, give the plane-strain uniaxial compression exactly: with the
    default transfer each force goes to the same quadratic node; with straight_interface the midpoint forces go to the
    vertices and the solid's interface midpoints are tied, which a linear displacement field satisfies. The exact field
    is prescribed on the other sides; strain 1e-8."""
    import galerkin.fsi as fsi
    E, nu, p = 1e6, 0.3, 1e-2
    base = rectangle_mesh(1.0, 2.0, 4, 8)
    cent = np.asarray(base.nodes)[np.asarray(base.triangles)].mean(axis=1)
    mesh = Mesh(base.nodes, base.triangles, base.boundary, base.boundary_edges,
                regions=np.where(cent[:, 1] < 1.0, 1, 0), region_names=["fluid", "solid"])
    fluid, fmap = region_submesh(mesh, "fluid")
    solid, smap = region_submesh(mesh, "solid")
    iface_f, iface_s, pairs = fsi._interface_maps(fluid, fmap, solid, smap)
    fspace, sspace = p2.space(fluid), p2.space(solid)
    fn = np.asarray(fluid.nodes)
    F = np.zeros((fspace.size, 2))
    for a, b in np.sort(np.asarray(fluid.boundary_edges["interface"]), axis=1).tolist():
        L = abs(fn[b, 0] - fn[a, 0])
        F[a, 1] -= p * L / 6
        F[b, 1] -= p * L / 6
        F[fspace.edge_dof[(a, b)], 1] -= 2 * p * L / 3
    load = fsi._to_solid(F, sspace.size, iface_f, iface_s, pairs, straight)
    ex, ey = nu * (1 + nu) * p / E, -(1 - nu ** 2) * p / E

    def exact(x, y):
        return np.stack(np.broadcast_arrays(ex * x, ey * y), axis=-1)
    r = solve_st_venant_kirchhoff_2d(solid, youngs_modulus=E, poisson_ratio=nu, force_per_depth=load,
                                     prescribed_displacement={k: exact for k in ("bottom", "left", "right")},
                                     straight_edges=("interface",) if straight else None)
    nodes = np.asarray(solid.nodes)
    allpts = np.concatenate([nodes, 0.5 * (nodes[sspace.edges[:, 0]] + nodes[sspace.edges[:, 1]])])
    want = exact(allpts[:, 0], allpts[:, 1])
    assert np.max(np.abs(np.asarray(r.displacement) - want)) <= 1e-6 * abs(ey)
    if not straight:
        # the contrast: the midpoint forces moved to the vertices of an untied quadratic solid load it at points;
        # the interface dents and the field is wrong by far more than the tolerance
        lumped = fsi._to_solid(F, sspace.size, iface_f, iface_s, pairs, True)
        bad = solve_st_venant_kirchhoff_2d(solid, youngs_modulus=E, poisson_ratio=nu, force_per_depth=lumped,
                                           prescribed_displacement={k: exact for k in ("bottom", "left", "right")})
        assert np.max(np.abs(np.asarray(bad.displacement) - want)) > 1e-2 * abs(ey)
