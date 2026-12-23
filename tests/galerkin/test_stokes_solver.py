# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.stokes against the pre-registered cases and criteria S1-S4.

Criteria fixed before results (pre-registration of 2026-12-07 in the project's private research
notes; summarized in docs/packages/galerkin/stokes.md):

1. exact reproduction (S1a, S1b, S2, S4): nodal velocity and pressure within 1e-12 of their
   largest value, flow rates and wall shear within 1e-12;
2. S3 convergence on n = 8, 16, 32, 64: last observed orders velocity L2 >= 2.8, H1 >= 1.8,
   pressure L2 >= 1.8; finest errors within the thresholds derived before results from the
   interpolation errors and the discrete inf-sup constants of the mesh family (stokes_cases);
3. |int div u_h| <= 1e-12 int |u . n| and the net boundary flux likewise; with the mean-pressure
   multiplier lambda, int div u_h + lambda |Omega| = 0, so lambda = 0 when the net flux is 0;
4. dissipation int 2 mu eps:eps = body-force work + boundary work, within 1e-10;
5. refusals.
"""
import numpy as np
import pytest

import stokes_cases as cases
from galerkin import _electrostatics_p2 as p2
from galerkin.stokes import _solve, solve_stokes

WALLS = ("left", "right", "bottom", "top")


def _relative(a, b):
    return np.max(np.abs(a - b)) / np.max(np.abs(b))


# -- criterion 1: exact reproduction -----------------------------------------------------------

def _check_exact(result, velocity, pressure=None, mean_zero=False):
    points = cases.p2_points(result.mesh, result.edges)
    exact = velocity(points[:, 0], points[:, 1])
    assert _relative(result.velocity, exact) <= 1e-12
    if pressure is not None:
        p = pressure(result.mesh.nodes[:, 0], result.mesh.nodes[:, 1])
        if mean_zero:                       # the solve's zero mean is int p = 0: compare up to the constant
            p = p + np.mean(result.pressure - p)
        scale = max(np.max(np.abs(p)), np.max(np.abs(result.pressure)))
        assert np.max(np.abs(result.pressure - p)) <= 1e-12 * scale


@pytest.mark.parametrize("variant", ["a", "b"])
def test_s1_poiseuille_is_exact(variant):
    mu, G, h = 1e-3, 5.0, 1.0
    velocity, pressure = cases.poiseuille(G, mu, h)
    mesh = cases.box_mesh(2.0, h, 8, 4)
    if variant == "a":
        result = solve_stokes(mesh, dynamic_viscosity=mu, prescribed_velocity={t: velocity for t in WALLS})
        _check_exact(result, velocity, pressure, mean_zero=True)
    else:
        # outlet x = 2, n = (1, 0): sigma n = (-p, mu du/dy) with p = -G x
        outlet = lambda x, y: np.stack([G * x, G / 2 * (h - 2 * y)], axis=-1)          # noqa: E731
        result = solve_stokes(mesh, dynamic_viscosity=mu,
                              prescribed_velocity={t: velocity for t in ("left", "bottom", "top")},
                              traction={"right": outlet})
        _check_exact(result, velocity, pressure)
    flow = G * h ** 3 / (12 * mu)
    assert abs(result.volumetric_flow_rate_per_depth["right"] - flow) <= 1e-12 * flow
    assert abs(result.volumetric_flow_rate_per_depth["left"] + flow) <= 1e-12 * flow
    # the shear the fluid exerts on the wall, (-sigma n) . t along the listed edges (+x for both walls of box_mesh):
    # +mu du/dy = +G h/2 on the lower wall and -mu du/dy = +G h/2 on the upper wall (the flow drags both along +x)
    shear = G * h / 2
    np.testing.assert_allclose(result.wall_shear_stress["bottom"], shear, rtol=1e-12, atol=0)
    np.testing.assert_allclose(result.wall_shear_stress["top"], shear, rtol=1e-12, atol=0)


def test_wall_shear_follows_the_listed_edge_direction():
    """Listing a tag's edges the other way round flips the sign: the value is (-sigma n) . t along each edge as
    listed (found after results by the refsol channel comparison, which showed the upper wall's sign)."""
    mu, U = 2e-3, 3.0
    velocity = lambda x, y: np.stack([U * y, 0 * x], axis=-1)                              # noqa: E731
    mesh = cases.box_mesh(2.0, 1.0, 8, 4)
    mesh.boundary_edges["top_reversed"] = mesh.boundary_edges["top"][::-1, ::-1].copy()
    result = solve_stokes(mesh, dynamic_viscosity=mu, prescribed_velocity={t: velocity for t in WALLS})
    np.testing.assert_allclose(result.wall_shear_stress["top_reversed"], mu * U, rtol=1e-12, atol=0)


def test_s2_couette_is_exact():
    mu, U = 2e-3, 3.0
    velocity = lambda x, y: np.stack([U * y, 0 * x], axis=-1)                              # noqa: E731
    mesh = cases.box_mesh(2.0, 1.0, 8, 4)
    result = solve_stokes(mesh, dynamic_viscosity=mu, prescribed_velocity={t: velocity for t in WALLS})
    _check_exact(result, velocity)
    assert np.max(np.abs(result.pressure)) <= 1e-12 * mu * U
    np.testing.assert_allclose(result.wall_shear_stress["bottom"], mu * U, rtol=1e-12, atol=0)
    np.testing.assert_allclose(result.wall_shear_stress["top"], -mu * U, rtol=1e-12, atol=0)   # holds the moving wall back
    assert abs(result.viscous_dissipation_per_depth - mu * U ** 2 * 2.0) <= 1e-12 * mu * U ** 2 * 2.0


def test_s4_two_layer_couette_is_exact():
    mu1, mu2, U, y0 = 1e-3, 5e-3, 2.0, 0.5
    tau = U / (y0 / mu1 + (1 - y0) / mu2)
    velocity = lambda x, y: np.stack([np.where(y <= y0, tau * y / mu1, tau * y0 / mu1 + tau * (y - y0) / mu2),  # noqa: E731
                                      0 * x], axis=-1)
    mesh = cases.box_mesh(2.0, 1.0, 8, 4, layers=y0)
    result = solve_stokes(mesh, dynamic_viscosity={"lower": mu1, "upper": mu2},
                          prescribed_velocity={t: velocity for t in WALLS})
    _check_exact(result, velocity)
    np.testing.assert_allclose(result.wall_shear_stress["bottom"], tau, rtol=1e-12, atol=0)
    np.testing.assert_allclose(result.wall_shear_stress["top"], -tau, rtol=1e-12, atol=0)


# -- criterion 2: S3 convergence ---------------------------------------------------------------

def _s3_errors(n):
    mesh = cases.box_mesh(1.0, 1.0, n, n)
    problem, u, pressure, multiplier, reaction = _solve(
        mesh, dynamic_viscosity=1.0, prescribed_velocity={t: (0.0, 0.0) for t in WALLS},
        body_force_density=cases.s3_force())
    weights, points, gradients, basis = problem.weights, problem.points, problem.gradients, problem.p2_values
    cells, n2 = problem.space.cells, problem.n2
    uq = np.stack([np.einsum("qk,tk->tq", basis, u[cells + c * n2]) for c in range(2)], -1)
    gq = np.stack([np.einsum("tqkd,tk->tqd", gradients, u[cells + c * n2]) for c in range(2)], -2)
    pq = np.einsum("qa,ta->tq", problem.p1_values, pressure[problem.t])
    x, y = points[..., 0], points[..., 1]
    l2u = np.sqrt(np.sum(weights * np.sum((uq - cases.s3_velocity(x, y)) ** 2, -1)))
    h1u = np.sqrt(np.sum(weights * np.sum((gq - cases.s3_velocity_gradient(x, y)) ** 2, (-1, -2))))
    l2p = np.sqrt(np.sum(weights * (pq - cases.s3_pressure(x, y)) ** 2))
    return l2u, h1u, l2p, multiplier, problem, u


@pytest.mark.slow
def test_s3_manufactured_convergence():
    errors = np.array([_s3_errors(n)[:3] for n in (8, 16, 32, 64)])
    orders = np.log2(errors[:-1] / errors[1:])
    assert orders[-1, 0] >= 2.8 and orders[-1, 1] >= 1.8 and orders[-1, 2] >= 1.8, orders
    assert errors[-1, 0] <= cases.S3_THRESHOLD["velocity_l2"]
    assert errors[-1, 1] <= cases.S3_THRESHOLD["velocity_h1"]
    assert errors[-1, 2] <= cases.S3_THRESHOLD["pressure_l2"]


# -- criteria 3 and 4: divergence, mass, multiplier, energy ------------------------------------

def _setups():
    v, _p = cases.poiseuille(5.0, 1e-3, 1.0)
    outlet = lambda x, y: np.stack([5.0 * x, 2.5 * (1.0 - 2 * y)], axis=-1)              # noqa: E731
    return [("s1a", cases.box_mesh(2.0, 1.0, 8, 4), dict(dynamic_viscosity=1e-3, prescribed_velocity={t: v for t in WALLS})),
            ("s1b", cases.box_mesh(2.0, 1.0, 8, 4), dict(dynamic_viscosity=1e-3, traction={"right": outlet},
                                                          prescribed_velocity={t: v for t in ("left", "bottom", "top")})),
            ("s3", cases.box_mesh(1.0, 1.0, 16, 16), dict(dynamic_viscosity=1.0, body_force_density=cases.s3_force(),
                                                          prescribed_velocity={t: (0.0, 0.0) for t in WALLS})),
            ("stress-free", cases.box_mesh(2.0, 1.0, 8, 4), dict(dynamic_viscosity=1e-3, body_force_density=(1.0, -0.5),
                                                                  prescribed_velocity={"bottom": (0.0, 0.0)}))]


@pytest.mark.parametrize("name, mesh, arguments", _setups(), ids=[s[0] for s in _setups()])
def test_divergence_mass_multiplier_and_energy(name, mesh, arguments):
    problem, u, pressure, multiplier, reaction = _solve(mesh, **arguments)
    # registered scale: int |u . n| over the boundary. Where the boundary velocity vanishes (S3) it is 0 and the
    # registered criterion cannot judge (0 <= 0): recorded as not judgeable; the scale int |div u_h| below is a
    # post-result check, not the registered criterion.
    scale = problem.boundary_flux(u, absolute=True)
    if scale == 0:
        g = np.einsum("tqkd,tk->tqd", problem.gradients[..., 0:1], u[problem.space.cells])[..., 0] + \
            np.einsum("tqkd,tk->tqd", problem.gradients[..., 1:2], u[problem.space.cells + problem.n2])[..., 0]
        scale = float(np.sum(problem.weights * np.abs(g)))
    div = -float(np.sum(problem.B @ u))                          # int div u_h (the P1 test functions sum to 1)
    flux = problem.boundary_flux(u)
    assert abs(div) <= 1e-12 * scale
    assert abs(flux) <= 1e-12 * scale
    if problem.enclosed():                                       # int div u_h + lambda |Omega| = 0
        area = float(np.sum(problem.weights))
        assert abs(div + multiplier * area) <= 1e-12 * scale
        assert abs(multiplier) <= 1e-12 * scale / area           # recorded: lambda = 0 for zero net flux
    else:
        assert multiplier == 0.0
    dissipation = problem.dissipation(u)
    work = float(u @ problem.load + u @ reaction)                 # body force + traction + held-boundary work
    assert abs(dissipation - work) <= 1e-10 * dissipation


# -- post-result: round-off spread across SuperLU orderings --------------------------------------

def test_pressure_does_not_depend_on_the_column_ordering(monkeypatch):
    """Post-result check (not registered). The round-off spread measured after the results: without
    iterative refinement the S3 pressure (n = 16) moved by up to 3.9e-10 relative between SuperLU column
    orderings (MMD_AT_PLUS_A against COLAMD); two refinement steps bring it to 1.3e-13. The 1e-12 threshold
    was set after that measurement; the stored-value and registered thresholds are unchanged."""
    import galerkin._stokes_common as stokes
    mesh = cases.box_mesh(1.0, 1.0, 16, 16)
    arguments = dict(dynamic_viscosity=1.0, body_force_density=cases.s3_force(),
                     prescribed_velocity={t: (0.0, 0.0) for t in WALLS})
    solved = {}
    for ordering in ("COLAMD", "NATURAL", "MMD_ATA", "MMD_AT_PLUS_A"):
        monkeypatch.setattr(stokes, "_ORDERING", ordering)
        result = solve_stokes(mesh, **arguments)
        solved[ordering] = result.velocity, result.pressure
    velocity, pressure = solved["COLAMD"]
    for ordering, (u, p) in solved.items():
        assert _relative(p, pressure) <= 1e-12, (ordering, _relative(p, pressure))
        assert _relative(u, velocity) <= 1e-12, (ordering, _relative(u, velocity))


# -- criterion 5: refusals ---------------------------------------------------------------------

def test_refusals():
    mesh = cases.box_mesh(2.0, 1.0, 8, 4)
    walls = {t: (0.0, 0.0) for t in WALLS}
    with pytest.raises(ValueError, match="inf-sup"):
        solve_stokes(mesh, dynamic_viscosity=1.0, prescribed_velocity=walls, element_order=1)
    from galerkin.mesh import rectangle_mesh
    plain = rectangle_mesh(1.0, 1.0, 4, 4)
    plain.regions, plain.region_names = np.zeros(plain.num_triangles, dtype=int), ["fluid"]
    with pytest.raises(ValueError, match="all three vertices"):
        solve_stokes(plain, dynamic_viscosity=1.0, prescribed_velocity={t: (0.0, 0.0) for t in plain.boundary_edges})
    for bad in (0.0, -1.0, 1.0 + 1e-3j):
        with pytest.raises(ValueError, match="dynamic_viscosity"):
            solve_stokes(mesh, dynamic_viscosity=bad, prescribed_velocity=walls)
    with pytest.raises(TypeError, match="SI numbers only"):
        solve_stokes(mesh, dynamic_viscosity="1 mPa s", prescribed_velocity=walls)
    with pytest.raises(ValueError, match="two different values"):
        solve_stokes(mesh, dynamic_viscosity=1.0, prescribed_velocity={"left": (0.0, 0.0), "bottom": (1.0, 0.0)})
    # a corner value that differs only by rounding (U y/h at y = h against U) is one value; 1e-9 apart is two
    U, h = 0.05, 1.0
    rounding = {"bottom": (0.0, 0.0), "top": (U, 0.0), "left": lambda x, y: np.stack([U * y / h, 0 * x], -1),
                "right": lambda x, y: np.stack([U * y / h, 0 * x], -1)}
    solve_stokes(mesh, dynamic_viscosity=1.0, prescribed_velocity=rounding)
    with pytest.raises(ValueError, match="two different values"):
        solve_stokes(mesh, dynamic_viscosity=1.0, prescribed_velocity=dict(rounding, top=(U * (1 + 1e-9), 0.0)))
    inflow = lambda x, y: np.stack([np.where((y > 0) & (y < 1), 1.0, 0.0), 0 * x], axis=-1)    # noqa: E731
    with pytest.raises(ValueError, match="zero net flux"):
        solve_stokes(mesh, dynamic_viscosity=1.0, prescribed_velocity={"left": inflow, "right": (0.0, 0.0),
                                                                         "bottom": (0.0, 0.0), "top": (0.0, 0.0)})
    with pytest.raises(ValueError, match="finite"):
        solve_stokes(mesh, dynamic_viscosity=1.0, prescribed_velocity=walls, body_force_density=(np.nan, 0.0))
    with pytest.raises(ValueError, match="not a tag"):
        solve_stokes(mesh, dynamic_viscosity=1.0, prescribed_velocity={"nowhere": (0.0, 0.0)})


def test_a_corner_of_a_zero_wall_and_a_rounded_profile_on_a_turned_mesh_is_one_value():
    """Plane Poiseuille flow in a strip 2 m by 1 m turned by 0.3 rad: the inlet and outlet profiles, computed in the
    turned frame, end at rounding (about 1e-15 m/s) at corners, and the walls, given last, are exactly 0. The corner rule
    scales its 1e-12 by the largest prescribed speed, so these are one value and the flow is the exact one; 1e-9 of
    the peak speed apart is still two values."""
    from galerkin.mesh import Mesh
    base = cases.box_mesh(2.0, 1.0, 8, 4)
    angle = 0.3
    R = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    mesh = Mesh(base.nodes @ R.T, base.triangles, base.boundary, base.boundary_edges, base.regions,
                base.region_names)

    def profile(x, y):
        eta = (np.stack([x, y], -1) @ R)[..., 1]
        return (6.0 * eta * (1.0 - eta))[..., None] * R[:, 0]

    ends = set(np.asarray(mesh.boundary["left"]).tolist()) | set(np.asarray(mesh.boundary["right"]).tolist())
    walls = set(np.asarray(mesh.boundary["bottom"]).tolist()) | set(np.asarray(mesh.boundary["top"]).tolist())
    corners = sorted(ends & walls)
    rounding = float(np.max(np.abs(profile(*mesh.nodes[corners].T))))
    assert 0 < rounding < 1e-13, rounding                   # the profile ends at rounding, not at exactly 0
    prescribed = {"left": profile, "right": profile, "bottom": (0.0, 0.0), "top": (0.0, 0.0)}
    result = solve_stokes(mesh, dynamic_viscosity=1.0, prescribed_velocity=prescribed)
    assert _relative(np.asarray(result.velocity), profile(*cases.p2_points(mesh, result.edges).T)) <= 1e-10
    with pytest.raises(ValueError, match="two different values"):
        solve_stokes(mesh, dynamic_viscosity=1.0, prescribed_velocity=dict(prescribed, top=(1.5e-9, 0.0)))
