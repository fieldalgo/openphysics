# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.turbulent_heat: code checks registered 2026-12-23, before the module was written.

- H1: laminar limit. With mu_t = 0 everywhere the temperatures equal galerkin.conjugate_heat with the same inputs
  within 1e-12 relative (here bit for bit), P1 and P2, with and without a solid region.
- H2: heat balance. sum(generated) + sum(reaction) - sum(G) - sum(C) = sum(advective) = exterior enthalpy outflow +
  the velocity-divergence term + the interior jump term, each identity to 1e-9 of the heat input; the divergence term
  is reported (record_property).
- H4: units. L, T, M and the temperature unit scaled one at a time: at 2^-10 and 2^10 the temperature mapped back is
  bit-identical; at 1e-3 and 1e3 within 1e-8 relative.
- H5: manufactured solution with a varying mu_t (exact in P2) and a smooth divergence-free u: L2 order of T on the
  last pair of n = 8, 16, 32 at least 2.8 (P2) and 1.8 (P1). The SUPG residual must contain grad k . grad T.
- H7 (part): fault injection, each caught by H5: the grad k . grad T term dropped (P2 order), c_p dropped from the
  turbulent conductivity, and Pr_t inverted (the error stops falling). H6 and the rest of H7 are in
  test_turbulent_heat_channel.py; H3 there too.
"""
import warnings
from types import SimpleNamespace

import numpy as np
import pytest
import sympy as sy

import galerkin._electrostatics_p2 as p2
import galerkin._conjugate_heat_solve as chs
import galerkin.conjugate_heat as ch
import galerkin.turbulent_heat as th
from galerkin.conjugate_heat import solve_conjugate_heat
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.turbulent_heat import TurbulentHeatExperimentalWarning, solve_turbulent_heat_2d

pytestmark = pytest.mark.filterwarnings("ignore::galerkin.turbulent_heat.TurbulentHeatExperimentalWarning",
                                        "ignore::galerkin.turbulent_heat.TurbulentHeatPrandtlWarning")


def _coords(mesh):
    sp_ = p2.space(mesh)
    nodes = np.asarray(mesh.nodes, dtype=float)
    return sp_, np.concatenate([nodes, 0.5 * (nodes[sp_.edges[:, 0]] + nodes[sp_.edges[:, 1]])])


def _channel_flow(mesh, mu_scale, fluid=None):
    """A synthetic flow on mesh: u = (4 y (1 - y), 0) and mu_t = mu_scale y (1 - y) where 0 <= y <= 1 (zero elsewhere,
    as on solid slabs); fluid: the fluid sub-mesh if the mesh has solid regions."""
    target = fluid if fluid is not None else mesh
    sp_, c = _coords(target)
    y = c[:, 1]
    inside = (y >= 0) & (y <= 1)
    u = np.stack([np.where(inside, 4 * y * (1 - y), 0.0), 0 * y], axis=1)
    return SimpleNamespace(mesh=target, edges=sp_.edges, velocity=u,
                           eddy_viscosity=np.where(inside, mu_scale * y * (1 - y), 0.0)), u


def _slab_mesh(nx=12, n_fluid=8, n_solid=2, length=2.0, t=0.1):
    """Structured triangles on [0, length] x [-t, 1 + t]: fluid 0 <= y <= 1, solid slabs below and above."""
    ys = np.concatenate([np.linspace(-t, 0, n_solid + 1)[:-1], np.linspace(0, 1, n_fluid + 1),
                         np.linspace(1, 1 + t, n_solid + 1)[1:]])
    xs = np.linspace(0, length, nx + 1)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    nodes = np.stack([X.ravel(), Y.ravel()], axis=1)
    ny = len(ys) - 1
    tris, regions = [], []
    for i in range(nx):
        for j in range(ny):
            a, b, c, d = i * (ny + 1) + j, (i + 1) * (ny + 1) + j, (i + 1) * (ny + 1) + j + 1, i * (ny + 1) + j + 1
            ym = 0.5 * (ys[j] + ys[j + 1])
            reg = 1 if 0 <= ym <= 1 else 0
            tris += [[a, b, c], [a, c, d]]
            regions += [reg, reg]
    node = lambda i, j: i * (ny + 1) + j                                              # noqa: E731
    edges = {"left": np.array([[node(0, j), node(0, j + 1)] for j in range(ny)]),
             "right": np.array([[node(nx, j), node(nx, j + 1)] for j in range(ny)]),
             "bottom": np.array([[node(i, 0), node(i + 1, 0)] for i in range(nx)]),
             "top": np.array([[node(i, ny), node(i + 1, ny)] for i in range(nx)])}
    boundary = {k: np.unique(v) for k, v in edges.items()}
    return Mesh(nodes, np.array(tris), boundary, edges, regions=np.array(regions), region_names=["solid", "fluid"])


@pytest.mark.parametrize("order", [1, 2])
def test_h1_laminar_limit_equals_conjugate_heat(order):
    mesh = rectangle_mesh(2.0, 1.0, 16, 8)
    flow, u = _channel_flow(mesh, 0.0)
    kw = dict(thermal_conductivity=0.025, volumetric_heat_capacity=1.2 * 1005.0,
              prescribed_temperature={"left": 300.0, "right": 350.0}, element_order=order)
    r = solve_turbulent_heat_2d(mesh, flow=flow, specific_heat_capacity=1005.0, dynamic_viscosity=1.8e-5, **kw)
    ref = solve_conjugate_heat(mesh, prescribed_velocity=u, **kw)
    assert np.max(np.abs(r.temperature - ref.temperature)) <= 1e-12 * np.max(np.abs(ref.temperature))


@pytest.mark.parametrize("order", [1, 2])
def test_h1_laminar_limit_with_solid_slabs(order):
    mesh = _slab_mesh()
    fluid = ch.region_submesh(mesh, ["fluid"])
    flow, _u = _channel_flow(mesh, 0.0, fluid=fluid)
    kw = dict(thermal_conductivity={"fluid": 0.025, "solid": 0.5},
              volumetric_heat_capacity={"fluid": 1.2 * 1005.0, "solid": 0.0},
              prescribed_temperature={"left": 300.0}, inward_heat_flux={"bottom": 50.0, "top": 50.0},
              element_order=order)
    r = solve_turbulent_heat_2d(mesh, flow=flow, specific_heat_capacity=1005.0, dynamic_viscosity=1.8e-5, **kw)
    _sp, c = _coords(mesh)                                     # the same velocity as a P2 array on the whole mesh
    y = c[:, 1]
    u_full = np.stack([np.where((y >= 0) & (y <= 1), 4 * y * (1 - y), 0.0), 0 * y], axis=1)
    ref = solve_conjugate_heat(mesh, prescribed_velocity=u_full, **kw)
    assert np.max(np.abs(r.temperature - ref.temperature)) <= 1e-12 * np.max(np.abs(ref.temperature))


@pytest.mark.parametrize("order", [1, 2])
def test_h2_heat_balance(order, record_property):
    mesh = _slab_mesh()
    fluid = ch.region_submesh(mesh, ["fluid"])
    flow, _u = _channel_flow(mesh, 2e-3, fluid=fluid)
    r = solve_turbulent_heat_2d(mesh, flow=flow, thermal_conductivity={"fluid": 0.025, "solid": 0.5},
                                volumetric_heat_capacity={"fluid": 1.2 * 1005.0, "solid": 0.0},
                                specific_heat_capacity=1005.0, dynamic_viscosity=1.8e-5,
                                prescribed_temperature={"left": 300.0}, inward_heat_flux={"bottom": 50.0, "top": 80.0},
                                heat_source_density={"solid": 1e3, "fluid": 0.0}, element_order=order)
    heat_in = float(np.sum(r.generated_heat_rate_per_depth)) - float(np.sum(r.outward_prescribed_heat_rate_per_depth))
    lhs = heat_in + float(np.sum(r.reaction_heat_rate_per_depth))
    advective = float(np.sum(r.advective_heat_rate_per_depth))
    parts = (r.exterior_enthalpy_outflow_per_depth + r.velocity_divergence_heat_rate_per_depth
             + r.interior_jump_heat_rate_per_depth)
    record_property("divergence_term_over_input", r.velocity_divergence_heat_rate_per_depth / heat_in)
    assert abs(lhs - advective) <= 1e-9 * abs(heat_in)
    assert abs(advective - parts) <= 1e-9 * abs(heat_in)


# ----------------------------------------------------------------------------- H4: units

def _unit_case(L=1.0, T=1.0, M=1.0, theta=1.0, order=2):
    base = rectangle_mesh(2.0, 1.0, 12, 6)
    mesh = Mesh(np.asarray(base.nodes) * L, base.triangles, base.boundary, base.boundary_edges)
    sp_, c = _coords(mesh)
    y = c[:, 1] / L
    u = np.stack([4 * y * (1 - y) * L / T, 0 * y], axis=1)
    # mu_t in Pa s = M / (L T); k in W/(m K) = M L / (T^3 Theta); rho c_p in J/(m^3 K) = M / (L T^2 Theta);
    # c_p in J/(kg K) = L^2 / (T^2 Theta); heat flux in W/m^2 = M / T^3
    flow = SimpleNamespace(mesh=mesh, edges=sp_.edges, velocity=u, eddy_viscosity=2e-3 * y * (1 - y) * M / (L * T))
    r = solve_turbulent_heat_2d(
        mesh, flow=flow, thermal_conductivity=0.025 * M * L / (T ** 3 * theta),
        volumetric_heat_capacity=1206.0 * M / (L * T ** 2 * theta), specific_heat_capacity=1005.0 * L ** 2 / (T ** 2 * theta),
        dynamic_viscosity=1.8e-5 * M / (L * T), prescribed_temperature={"left": 300.0 * theta},
        inward_heat_flux={"bottom": 50.0 * M / T ** 3}, element_order=order)
    return r.temperature / theta


UNIT_CASES = [(u, f) for u in ("L", "T", "M", "theta") for f in (2.0 ** -10, 2.0 ** 10, 1e-3, 1e3)]


@pytest.mark.parametrize("unit,factor", UNIT_CASES, ids=[f"{u}={f:g}" for u, f in UNIT_CASES])
def test_h4_units(unit, factor):
    base = _unit_case()
    scaled = _unit_case(**{unit: factor})
    if np.log2(factor) == int(np.log2(factor)):
        assert np.array_equal(scaled, base)
    else:
        assert np.max(np.abs(scaled - base)) <= 1e-8 * np.max(np.abs(base))


# ----------------------------------------------------------------------------- H5: manufactured solution

_X, _Y = sy.symbols("x y")
RHO_C, K, C_P, PR_T, M0 = 1.0, 1e-3, 2.0, 0.5, 2.5e-3          # c_p and Pr_t not 1, so H7 can see them
_T = sy.exp(_X) * sy.sin(sy.pi * _Y) + _Y ** 2
_UX, _UY = 1 + 0.5 * sy.sin(sy.pi * _Y), 0.3 * sy.cos(sy.pi * _X)
_MU_T = M0 * (1 + _X ** 2 + _X * _Y)                             # quadratic: exact in P2
_KEFF = K + C_P * _MU_T / PR_T
_Q = (RHO_C * (_UX * sy.diff(_T, _X) + _UY * sy.diff(_T, _Y)) - sy.diff(_KEFF * sy.diff(_T, _X), _X)
      - sy.diff(_KEFF * sy.diff(_T, _Y), _Y))
_fT, _fux, _fuy, _fmu, _fQ = (sy.lambdify((_X, _Y), e, "numpy") for e in (_T, _UX, _UY, _MU_T, _Q))


def _mms_error(n, order):
    mesh = rectangle_mesh(1.0, 1.0, n, n)
    sp_, c = _coords(mesh)
    zero = 0 * c[:, 0]
    u = np.stack([_fux(c[:, 0], c[:, 1]) + zero, _fuy(c[:, 0], c[:, 1]) + zero], axis=1)
    flow = SimpleNamespace(mesh=mesh, edges=sp_.edges, velocity=u, eddy_viscosity=_fmu(c[:, 0], c[:, 1]) + zero)
    nodes = np.asarray(mesh.nodes, dtype=float)
    on_edge = lambda q: np.isclose(q[..., 0], 0) | np.isclose(q[..., 0], 1) | np.isclose(q[..., 1], 0) | np.isclose(q[..., 1], 1)  # noqa: E731
    fixed = {int(i): float(_fT(*nodes[i])) for i in np.flatnonzero(on_edge(nodes))}
    if order == 2:
        mids = c[len(nodes):]
        a, b = sp_.edges[:, 0], sp_.edges[:, 1]
        boundary_edge = on_edge(mids) & on_edge(nodes[a]) & on_edge(nodes[b]) & (
            np.isclose(nodes[a, 0], nodes[b, 0]) | np.isclose(nodes[a, 1], nodes[b, 1]))
        for e in np.flatnonzero(boundary_edge):
            fixed[len(nodes) + int(e)] = float(_fT(*mids[e]))
    r = solve_turbulent_heat_2d(mesh, flow=flow, thermal_conductivity=K, volumetric_heat_capacity=RHO_C,
                                specific_heat_capacity=C_P, dynamic_viscosity=0.71 * K / C_P,
                                turbulent_prandtl_number=PR_T, prescribed_temperature=fixed,
                                heat_source_density=lambda pts: _fQ(pts[:, 0], pts[:, 1]), element_order=order)
    grad, area, bary, weights, points = p2.affine_geometry(mesh)
    w = area[:, None] * weights[None, :]
    t = np.asarray(mesh.triangles)
    if order == 1:
        th_q = np.einsum("qa,ta->tq", bary, r.temperature[t])
    else:
        th_q = np.einsum("qi,ti->tq", p2.basis(bary), r.temperature[sp_.cells])
    return float(np.sqrt(np.sum(w * (th_q - _fT(points[..., 0], points[..., 1])) ** 2)))


def _orders(order):
    e = [_mms_error(n, order) for n in (8, 16, 32)]
    return e, [float(np.log2(e[i] / e[i + 1])) for i in range(2)]


@pytest.mark.parametrize("order,bound", [(1, 1.8), (2, 2.8)])
def test_h5_manufactured_orders(order, bound, record_property):
    errors, orders = _orders(order)
    record_property("errors", errors)
    record_property("orders", orders)
    assert errors[0] > errors[1] > errors[2]
    assert orders[-1] >= bound, orders


def test_h7_dropped_grad_k_term_is_caught(monkeypatch, record_property):
    monkeypatch.setattr(chs, "GRAD_K_TERM", False)
    _errors, orders = _orders(2)
    record_property("orders", orders)
    assert orders[-1] < 2.8                     # H5 would fail


@pytest.mark.parametrize("fault", ["c_p dropped", "Pr_t inverted"])
def test_h7_wrong_turbulent_conductivity_is_caught(fault, monkeypatch, record_property):
    original = chs.solve

    def faulty(*args, added_conductivity, **kwargs):
        wrong = added_conductivity / C_P if fault == "c_p dropped" else added_conductivity * PR_T ** 2
        return original(*args, added_conductivity=wrong, **kwargs)
    monkeypatch.setattr(chs, "solve", faulty)
    errors, orders = _orders(2)
    record_property("orders", orders)
    assert orders[-1] < 2.8                     # H5 would fail


def test_every_solve_warns_that_it_is_experimental():
    mesh = rectangle_mesh(1.0, 1.0, 4, 4)
    flow, _u = _channel_flow(mesh, 1e-3)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        solve_turbulent_heat_2d(mesh, flow=flow, thermal_conductivity=0.025, volumetric_heat_capacity=1206.0,
                                specific_heat_capacity=1005.0, dynamic_viscosity=1.8e-5,
                                prescribed_temperature={"left": 300.0})
    ours = [w for w in caught if w.category is TurbulentHeatExperimentalWarning]
    assert len(ours) == 1 and "13 to 17 %" in str(ours[0].message)


def test_a_prandtl_number_outside_the_validated_range_warns():
    mesh = rectangle_mesh(1.0, 1.0, 4, 4)
    flow, _u = _channel_flow(mesh, 1e-3)
    with pytest.warns(th.TurbulentHeatPrandtlWarning, match="liquid metals"):
        solve_turbulent_heat_2d(mesh, flow=flow, thermal_conductivity=50.0, volumetric_heat_capacity=1206.0,
                                specific_heat_capacity=1005.0, dynamic_viscosity=1.8e-5,
                                prescribed_temperature={"left": 300.0})
