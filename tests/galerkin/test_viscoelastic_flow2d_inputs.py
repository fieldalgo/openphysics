# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The input checks of galerkin.viscoelastic_flow2d (registration section 5, galerkin._viscoelastic_flow2d_inputs): scalars,
options, the model record, and the inflow conformation, required on every prescribed-velocity tag with inflow and
refused elsewhere, finite, symmetric and positive definite."""
import numpy as np
import pytest

import stokes_cases
from galerkin import _viscoelastic_flow2d_inputs as vi
from galerkin.viscoelastic_flow2d import Giesekus, OldroydB

CLASSES = (OldroydB, Giesekus)
MODEL = OldroydB(polymer_viscosity=0.41, relaxation_time=0.5)


def _channel():
    mesh = stokes_cases.box_mesh(2.0, 1.0, 4, 4)
    inflow = lambda x, y: np.stack([6 * y * (1 - y), 0 * y], axis=-1)            # noqa: E731
    prescribed = {"left": inflow, "bottom": (0.0, 0.0), "top": (0.0, 0.0)}
    return mesh, prescribed


def _prepare(**overrides):
    mesh, prescribed = _channel()
    kwargs = dict(model_record=MODEL, model_classes=CLASSES, solvent_viscosity=0.59, mass_density=0.0,
                  prescribed_velocity=prescribed, traction=None, body_force_density=None,
                  inflow_conformation={"left": np.eye(2)}, element_order=2, coordinate_system="cartesian")
    kwargs.update(overrides)
    return vi.prepare(mesh, **kwargs)


def test_inflow_tag_found_and_conformation_held():
    problem, record, eta_s, rho, inflow = _prepare()
    assert record is MODEL and eta_s == 0.59 and rho == 0.0
    assert list(inflow) == ["left"]
    vertices, values = inflow["left"]
    assert len(vertices) == 5 and values.shape == (5, 2, 2) and np.array_equal(values[0], np.eye(2))


def test_outflow_and_walls_have_no_inflow():
    mesh, prescribed = _channel()
    prescribed = dict(prescribed, right=lambda x, y: np.stack([6 * y * (1 - y), 0 * y], axis=-1))
    problem, *_ = _prepare(prescribed_velocity=prescribed)
    assert vi.inflow_tags(problem, prescribed) == ["left"]


def test_callback_conformation():
    exact = lambda x, y: np.stack([np.stack([1 + y, 0 * y], -1), np.stack([0 * y, 1 + 0 * y], -1)], -2)  # noqa: E731
    problem, *_, inflow = _prepare(inflow_conformation={"left": exact})
    vertices, values = inflow["left"]
    y = problem.coords[vertices, 1]
    assert np.array_equal(values[:, 0, 0], 1 + y) and np.all(values[:, 1, 1] == 1.0)


def test_missing_inflow_conformation_is_refused_by_name():
    with pytest.raises(ValueError, match="'left'.*channel_inflow_conformation"):
        _prepare(inflow_conformation=None)


def test_conformation_on_a_tag_without_inflow_is_refused():
    with pytest.raises(ValueError, match="'bottom' is not a prescribed-velocity tag with inflow"):
        _prepare(inflow_conformation={"left": np.eye(2), "bottom": np.eye(2)})


@pytest.mark.parametrize("bad, message", [
    (np.array([[1.0, 0.5], [0.0, 1.0]]), "symmetric"),
    (np.array([[1.0, 2.0], [2.0, 1.0]]), "positive definite"),
    (np.array([[-1.0, 0.0], [0.0, -1.0]]), "positive definite"),
    (np.array([[np.inf, 0.0], [0.0, 1.0]]), "finite"),
    (np.ones(3), "2x2"),
    (lambda x, y: np.ones((len(x), 3)), "shape"),
    ("I", "SI numbers only"),
], ids=["skew", "indefinite", "negative", "inf", "shape", "callback_shape", "text"])
def test_bad_conformations(bad, message):
    with pytest.raises((ValueError, TypeError), match=message):
        _prepare(inflow_conformation={"left": bad})


@pytest.mark.parametrize("name, value", [("solvent_viscosity", 0.0), ("solvent_viscosity", -1.0),
                                         ("solvent_viscosity", np.nan), ("mass_density", -1.0),
                                         ("mass_density", np.inf)])
def test_scalars(name, value):
    with pytest.raises(ValueError, match=name):
        _prepare(**{name: value})


def test_ucm_is_not_offered():
    with pytest.raises(ValueError, match="solvent_viscosity must be a finite real scalar > 0"):
        _prepare(solvent_viscosity=0.0)


@pytest.mark.parametrize("overrides, message", [
    (dict(element_order=1), "element_order"), (dict(element_order=True), "element_order"),
    (dict(coordinate_system="axisymmetric"), "axisymmetric"), (dict(coordinate_system="polar"), "cartesian"),
    (dict(model_record="OldroydB"), "model"), (dict(model_record=None), "model"),
])
def test_options_and_model(overrides, message):
    with pytest.raises(ValueError, match=message):
        _prepare(**overrides)


def test_boundary_checks_are_the_stokes_ones():
    mesh, prescribed = _channel()
    with pytest.raises(ValueError, match="not a tag"):
        _prepare(prescribed_velocity=dict(prescribed, nowhere=(0.0, 0.0)))


# -- walls that slide along themselves are not inflow ----------------------------------------------------------------

def _taylor_couette_case():
    """Oldroyd-B flow between a rotating inner cylinder (r 1, speed 1 m/s) and a fixed outer one (r 2): no inflow
    anywhere. Exact: u_theta = A r + B / r, gamma = -2 B / r^2, c (polar) = [[1, W], [W, 1 + 2 W^2]] in (r, theta),
    W = lambda gamma."""
    import galerkin.viscoelastic_flow2d as ve
    from galerkin.mesh import annulus_mesh
    mesh = annulus_mesh(1.0, 2.0, 8, 48)
    r1, r2, omega, lam = 1.0, 2.0, 1.0, 0.5
    A = -omega * r1 ** 2 / (r2 ** 2 - r1 ** 2)
    B = omega * r1 ** 2 * r2 ** 2 / (r2 ** 2 - r1 ** 2)
    def velocity(x, y):
        r = np.hypot(x, y)
        ut = A * r + B / r
        return np.stack([-ut * y / r, ut * x / r], -1)
    def conformation(x, y):
        r, t = np.hypot(x, y), np.arctan2(y, x)
        W = lam * (-2 * B / r ** 2)
        local = np.zeros(np.shape(x) + (2, 2))
        local[..., 0, 0], local[..., 1, 1] = 1.0, 1 + 2 * W * W
        local[..., 0, 1] = local[..., 1, 0] = W
        Q = np.stack([np.stack([np.cos(t), -np.sin(t)], -1), np.stack([np.sin(t), np.cos(t)], -1)], -2)
        return Q @ local @ np.swapaxes(Q, -1, -2)
    model = ve.OldroydB(polymer_viscosity=0.41, relaxation_time=lam)
    kwargs = dict(prescribed_velocity={"inner": velocity, "outer": (0.0, 0.0)}, inflow_conformation=None)
    return mesh, model, kwargs, velocity, conformation


def _tilted_couette_case(angle):
    """Plane Couette flow (gap H = 1, top wall at 1 m/s along itself, bottom fixed) in a strip 2 m long rotated by
    ``angle``: the ends carry the exact linear profile (the left one with its exact conformation); the moving wall
    slides along itself and is no inflow."""
    import galerkin.viscoelastic_flow2d as ve
    from galerkin.mesh import Mesh
    base = stokes_cases.box_mesh(2.0, 1.0, 8, 4)
    R = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    mesh = Mesh(base.nodes @ R.T, base.triangles, base.boundary, base.boundary_edges, base.regions, base.region_names)
    lam, U = 0.5, 1.0
    def local(x, y):
        p = np.stack([x, y], -1) @ R                                # strip coordinates (s, eta)
        return p[..., 1]
    def velocity(x, y):
        eta = local(x, y)
        return (U * eta)[..., None] * R[:, 0]
    def conformation(x, y):
        W = lam * U * np.ones(np.shape(x))
        c = np.zeros(np.shape(x) + (2, 2))
        c[..., 0, 0], c[..., 1, 1] = 1 + 2 * W * W, 1.0
        c[..., 0, 1] = c[..., 1, 0] = W
        return R @ c @ R.T
    model = ve.OldroydB(polymer_viscosity=0.41, relaxation_time=lam)
    kwargs = dict(prescribed_velocity={"left": velocity, "right": velocity, "bottom": velocity, "top": velocity},
                  inflow_conformation={"left": conformation})
    return mesh, model, kwargs, velocity, conformation


@pytest.mark.parametrize("case", [pytest.param("taylor_couette", marks=pytest.mark.slow), "tilted_couette_0.3",
                                  "tilted_couette_1.1", "tilted_couette_2.0"])
def test_walls_sliding_along_themselves_are_not_inflow(case, record_property):
    """A wall moving along itself carries no flux: it is no inflow tag, needs no inflow conformation, and the solve
    reproduces the exact state (the conformation is not held there). Measured on the first passing run: the tilted
    strips are exact to 3e-15 (velocity and conformation, linear fields); the Taylor–Couette annulus (8 x 48, a
    polygonal boundary, slow: about 15 s) is within 2.8e-3 (velocity) and 3.9e-2 (conformation). The bounds 1e-2
    and 5e-2 were set after that run; the check is that the solve runs without an inflow state and lands near the
    exact one (with the identity given, as the old refusal suggested, the conformation was 80 % off)."""
    import galerkin.viscoelastic_flow2d as ve
    if case == "taylor_couette":
        mesh, model, kwargs, velocity, conformation = _taylor_couette_case()
    else:
        mesh, model, kwargs, velocity, conformation = _tilted_couette_case(float(case.split("_")[-1]))
    result = ve.solve_viscoelastic_flow(mesh, model=model, solvent_viscosity=0.59, mass_density=0.0, **kwargs)
    pts = stokes_cases.p2_points(mesh, result.edges)
    u_exact = velocity(pts[:, 0], pts[:, 1])
    c_exact = conformation(mesh.nodes[:, 0], mesh.nodes[:, 1])
    e_u = float(np.max(np.abs(result.velocity - u_exact)) / np.max(np.abs(u_exact)))
    e_c = float(np.max(np.abs(result.conformation - c_exact)) / np.max(np.abs(c_exact)))
    record_property("errors", (e_u, e_c))
    print(case, "velocity", e_u, "conformation", e_c)
    assert e_u <= 1e-2 and e_c <= 5e-2, (e_u, e_c)


# -- inflow and backflow judged at the edge quadrature points --------------------------------------------------------

def _split_left_mesh():
    """box_mesh(1, 1, 4, 4) with the left side split: 'feed' is its second edge (0.25 <= y <= 0.5), 'left_wall' the
    other three."""
    from galerkin.mesh import Mesh
    base = stokes_cases.box_mesh(1.0, 1.0, 4, 4)
    left = np.asarray(base.boundary_edges["left"])
    mid = base.nodes[left].mean(axis=1)[:, 1]
    feed = (mid > 0.25) & (mid < 0.5)
    edges = {k: v for k, v in base.boundary_edges.items() if k != "left"}
    edges["feed"], edges["left_wall"] = left[feed], left[~feed]
    return Mesh(base.nodes, base.triangles, {k: np.unique(v) for k, v in edges.items()}, edges, base.regions,
                base.region_names)


def test_a_one_edge_inflow_with_zero_ends_is_an_inflow():
    """A parabolic inflow on one edge, zero at both of its vertices (flux 1/96 m^2/s through it): the vertices see
    no inflow, the edge's quadrature points do."""
    import galerkin.viscoelastic_flow2d as ve
    mesh = _split_left_mesh()
    feed = lambda x, y: np.stack([64.0 * (y - 0.25) * (0.5 - y), 0 * y], -1)         # noqa: E731
    walls = {"feed": feed, "left_wall": (0.0, 0.0), "bottom": (0.0, 0.0), "top": (0.0, 0.0)}
    model = OldroydB(polymer_viscosity=0.41, relaxation_time=0.1)
    with pytest.raises(ValueError, match="missing: 'feed'"):
        ve.solve_viscoelastic_flow(mesh, model=model, solvent_viscosity=0.59, mass_density=0.0,
                                   prescribed_velocity=walls)
    result = ve.solve_viscoelastic_flow(mesh, model=model, solvent_viscosity=0.59, mass_density=0.0,
                                        prescribed_velocity=walls, inflow_conformation={"feed": np.eye(2)})
    assert result.volumetric_flow_rate_per_depth["feed"] < 0


def test_inflow_through_a_one_edge_traction_boundary_is_refused():
    """Fluid pushed in through a traction boundary of one edge whose two vertices are held by the walls (u = 0
    there): only the edge's quadrature points see the inflow, and it is refused by name."""
    import galerkin.viscoelastic_flow2d as ve
    mesh = _split_left_mesh()
    walls = {"left_wall": (0.0, 0.0), "bottom": (0.0, 0.0), "top": (0.0, 0.0)}
    model = OldroydB(polymer_viscosity=0.41, relaxation_time=0.1)
    with pytest.raises(ValueError, match="traction tag 'feed' has backflow"):
        ve.solve_viscoelastic_flow(mesh, model=model, solvent_viscosity=0.59, mass_density=0.0,
                                   prescribed_velocity=walls, traction={"feed": (10.0, 0.0), "right": (0.0, 0.0)})


def _one_tag_channel():
    """box_mesh(2, 1, 16, 8) with its whole boundary in one tag 'boundary', held at plane Poiseuille flow
    u = (6 y (1 - y), 0): the inflow (left), the walls and the outflow (right) share the tag."""
    from galerkin.mesh import Mesh
    base = stokes_cases.box_mesh(2.0, 1.0, 16, 8)
    edges = np.concatenate([np.asarray(v) for v in base.boundary_edges.values()])
    return Mesh(base.nodes, base.triangles, {"boundary": np.unique(edges)}, {"boundary": edges}, base.regions,
                base.region_names)


def test_inflow_conformation_is_held_on_the_inflow_edges_of_a_shared_tag_only(record_property):
    """Inflow, walls and outflow in one tag, inflow state c = I: only the 9 vertices of the left side are held,
    and the polymer stress develops along the wall. At the mid-wall vertex (1, 0) N1 is within 25 % of the fully
    developed 2 lambda eta_p (6 m/s / m)^2 = 14.76 Pa (measured 16.78 Pa; the bound is post hoc). Holding the tag's
    every vertex at c = I gave N1 = 0 there."""
    import galerkin.viscoelastic_flow2d as ve
    mesh = _one_tag_channel()
    poiseuille = lambda x, y: np.stack([6 * y * (1 - y), 0 * y], -1)              # noqa: E731
    kwargs = dict(model_record=MODEL, model_classes=CLASSES, solvent_viscosity=0.59, mass_density=0.0,
                  prescribed_velocity={"boundary": poiseuille}, traction=None, body_force_density=None,
                  inflow_conformation={"boundary": np.eye(2)}, element_order=2, coordinate_system="cartesian")
    vertices, _ = vi.prepare(mesh, **kwargs)[4]["boundary"]
    assert len(vertices) == 9 and np.all(mesh.nodes[vertices, 0] == 0.0)
    result = ve.solve_viscoelastic_flow(mesh, model=MODEL, solvent_viscosity=0.59, mass_density=0.0,
                                        prescribed_velocity={"boundary": poiseuille},
                                        inflow_conformation={"boundary": np.eye(2)})
    k = int(np.argmin(np.hypot(mesh.nodes[:, 0] - 1.0, mesh.nodes[:, 1])))
    exact = 2 * MODEL.relaxation_time * MODEL.polymer_viscosity * 6.0 ** 2
    n1 = float(result.first_normal_stress_difference[k])
    record_property("mid_wall_n1_pa", n1)
    assert abs(n1 - exact) <= 0.25 * exact


def _two_feed_mesh():
    """box_mesh(1, 1, 4, 4) with the left side split at y = 0.5 into 'feed_low' and 'feed_high'."""
    from galerkin.mesh import Mesh
    base = stokes_cases.box_mesh(1.0, 1.0, 4, 4)
    left = np.asarray(base.boundary_edges["left"])
    low = base.nodes[left].mean(axis=1)[:, 1] < 0.5
    edges = {k: v for k, v in base.boundary_edges.items() if k != "left"}
    edges["feed_low"], edges["feed_high"] = left[low], left[~low]
    return Mesh(base.nodes, base.triangles, {k: np.unique(v) for k, v in edges.items()}, edges, base.regions,
                base.region_names)


def test_two_inflow_tags_with_different_states_at_a_shared_vertex_are_refused():
    """Two inflow tags meeting at (0, 0.5), held at c = I and c = 2 I: refused, naming both tags and the vertex;
    the same state on both is accepted."""
    mesh = _two_feed_mesh()
    inflow = lambda x, y: np.stack([6 * y * (1 - y), 0 * y], axis=-1)            # noqa: E731
    prescribed = {"feed_low": inflow, "feed_high": inflow, "bottom": (0.0, 0.0), "top": (0.0, 0.0)}
    kwargs = dict(model_record=MODEL, model_classes=CLASSES, solvent_viscosity=0.59, mass_density=0.0,
                  prescribed_velocity=prescribed, traction=None, body_force_density=None, element_order=2,
                  coordinate_system="cartesian")
    with pytest.raises(ValueError, match=r"tags 'feed_low' and 'feed_high' share the vertex \d+ at \[0\.0, 0\.5\]"):
        vi.prepare(mesh, inflow_conformation={"feed_low": np.eye(2), "feed_high": 2 * np.eye(2)}, **kwargs)
    inflow_held = vi.prepare(mesh, inflow_conformation={"feed_low": np.eye(2), "feed_high": np.eye(2)}, **kwargs)[4]
    assert sorted(inflow_held) == ["feed_high", "feed_low"]
