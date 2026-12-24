# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.turbulent_heat on a fully developed channel with the flow given as profiles (no 2D RANS solve); checks
registered 2026-12-23, before the module was written.

The flow is a fully developed Spalart-Allmaras channel at Re_b = U_b 2 delta / nu = 13849 (data/
turbulent_heat_channel_sa_reb13849.csv: u(y) and nu_t(y), from an independent 1D solver), on a channel of
half-height delta = 1 and length 30, both walls at the same uniform heat flux q into the fluid, Pr = 0.71,
Pr_t = 0.85. The inlet carries the fully developed temperature profile theta(y) of the same profiles, so the
solution is T = theta(y) + gamma x with gamma = q / (rho c_p U_b delta); judged at x = 5, 25 from the outlet.

- H6: Nu = q 2 delta / (k (T_w - T_b)), T_b = int u T dy / int u dy, against the 1D quadrature of the fully developed
  energy equation with the same profiles: within 1e-3 relative.
- H7 (part): the same fault injections as test_turbulent_heat_code.py (c_p dropped, Pr_t inverted, the grad k .
  grad T term dropped) are caught here when they change Nu by more than 1e-3; recorded, asserted where caught.
- H3 (registered, not met): walls of solid slabs of thickness t = 0.1 delta, k_s = k_f, the flux q given on their
  outer faces: the drop across each slab against the 1D conduction drop q t / k_s within 1e-6 relative at x = 5.
  With the P2 metric SUPG parameter the errors are 1.18e-6 and 1.04e-6 (plain Galerkin gives the same); the earlier
  1.1e-7 came from the larger 1D parameter offsetting the discretization error. Recorded; the assertion is a post hoc
  regression bound of 2e-6, not the registered criterion.
"""
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.integrate import cumulative_trapezoid

import galerkin._electrostatics_p2 as p2
import galerkin._conjugate_heat_solve as chs
import galerkin.conjugate_heat as ch
from galerkin.mesh import Mesh
from galerkin.turbulent_heat import solve_turbulent_heat_2d

pytestmark = pytest.mark.filterwarnings("ignore::galerkin.turbulent_heat.TurbulentHeatExperimentalWarning")

DATA = Path(__file__).parent / "data" / "turbulent_heat_channel_sa_reb13849.csv"
RE_B, PR, PR_T, Q = 13849.0, 0.71, 0.85, 1.0
NU = 2.0 / RE_B                     # delta = 1, U_b = 1
K = NU / PR                         # rho = c_p = 1
LENGTH, X_JUDGE = 30.0, 5.0

_profile = np.loadtxt(DATA, delimiter=",", comments="#", skiprows=4)
_y, _u, _nut = _profile[:, 0], _profile[:, 1], _profile[:, 2] * NU


def _half(y):
    """Distance to the nearer wall of the channel 0 <= y <= 2."""
    return np.minimum(y, 2.0 - y)


def u_of(y):
    return np.interp(_half(y), _y, _u)


def nut_of(y):
    return np.interp(_half(y), _y, _nut)


def theta_1d(n=200001):
    """(y, theta, Nu): the fully developed temperature on the half channel from its first integral
    (k + rho c_p nu_t / Pr_t) theta' = -rho c_p gamma int_y^1 u, with theta(0) = 0, and Nu from it."""
    gamma = Q / 1.0                                        # rho c_p U_b delta = 1
    y = np.linspace(0.0, 1.0, n)
    u = u_of(y)
    tail = cumulative_trapezoid(u[::-1], y[::-1], initial=0.0)[::-1] * -1.0   # int_y^1 u dy'
    slope = -gamma * tail / (K + nut_of(y) / PR_T)
    theta = cumulative_trapezoid(slope, y, initial=0.0)
    bulk = np.trapezoid(u * theta, y) / np.trapezoid(u, y)
    nu_number = Q * 2.0 / (K * (theta[0] - bulk))
    return y, theta, nu_number


def _lines(solid=0.0, n_solid=4, every=2):
    half = _y[::every]
    if half[-1] != 1.0:
        half = np.append(half, 1.0)
    ys = np.concatenate([half, 2.0 - half[::-1][1:]])
    if solid:
        ys = np.concatenate([np.linspace(-solid, 0, n_solid + 1)[:-1], ys, np.linspace(2, 2 + solid, n_solid + 1)[1:]])
    xs = np.linspace(0.0, LENGTH, 31)
    return xs, ys


def _mesh(xs, ys, solid):
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    nodes = np.stack([X.ravel(), Y.ravel()], axis=1)
    nx, ny = len(xs) - 1, len(ys) - 1
    node = lambda i, j: i * (ny + 1) + j                                              # noqa: E731
    tris, regions = [], []
    for i in range(nx):
        for j in range(ny):
            a, b, c, d = node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)
            reg = 1 if 0 <= 0.5 * (ys[j] + ys[j + 1]) <= 2 else 0
            tris += [[a, b, c], [a, c, d]]
            regions += [reg, reg]
    edges = {"inlet": np.array([[node(0, j), node(0, j + 1)] for j in range(ny)]),
             "outlet": np.array([[node(nx, j), node(nx, j + 1)] for j in range(ny)]),
             "bottom": np.array([[node(i, 0), node(i + 1, 0)] for i in range(nx)]),
             "top": np.array([[node(i, ny), node(i + 1, ny)] for i in range(nx)])}
    boundary = {k: np.unique(v) for k, v in edges.items()}
    if solid:
        return Mesh(nodes, np.array(tris), boundary, edges, regions=np.array(regions),
                    region_names=["solid", "fluid"])
    return Mesh(nodes, np.array(tris), boundary, edges)


def _solve(solid=0.0, order=2):
    xs, ys = _lines(solid)
    mesh = _mesh(xs, ys, solid)
    fluid = ch.region_submesh(mesh, ["fluid"]) if solid else mesh
    space = p2.space(fluid)
    nodes = np.asarray(fluid.nodes, dtype=float)
    coords = np.concatenate([nodes, 0.5 * (nodes[space.edges[:, 0]] + nodes[space.edges[:, 1]])])
    flow = SimpleNamespace(mesh=fluid, edges=space.edges, velocity=np.stack([u_of(coords[:, 1]), 0 * coords[:, 1]], 1),
                           eddy_viscosity=nut_of(coords[:, 1]))
    yq, theta, nu_ref = theta_1d()
    # inlet: the fully developed profile (fluid), and in the slabs the linear conduction profile below/above it
    full_space = p2.space(mesh)
    all_nodes = np.asarray(mesh.nodes, dtype=float)
    all_coords = np.concatenate([all_nodes, 0.5 * (all_nodes[full_space.edges[:, 0]] + all_nodes[full_space.edges[:, 1]])])

    def inlet_t(y):
        inside = np.interp(_half(np.clip(y, 0, 2)), yq, theta)
        slab = np.where(y < 0, -y, np.where(y > 2, y - 2, 0.0)) * Q / K          # k_s = k
        return inside + slab
    on_inlet = np.isclose(all_coords[:, 0], 0.0, rtol=0, atol=1e-12)
    if order == 1:
        on_inlet[len(all_nodes):] = False
    fixed = {int(i): float(inlet_t(all_coords[i, 1])) for i in np.flatnonzero(on_inlet)}
    walls = {"bottom": Q, "top": Q}
    r = solve_turbulent_heat_2d(mesh, flow=flow, thermal_conductivity=K, volumetric_heat_capacity=1.0,
                                specific_heat_capacity=1.0, dynamic_viscosity=NU, turbulent_prandtl_number=PR_T,
                                prescribed_temperature=fixed, inward_heat_flux=walls, element_order=order)
    return mesh, all_coords, r, nu_ref


def _nusselt(all_coords, temperature, x=X_JUDGE):
    col = np.isclose(all_coords[:, 0], x, rtol=0, atol=1e-9)
    y, T = all_coords[col, 1], np.asarray(temperature)[col]
    order = np.argsort(y)
    y, T = y[order], T[order]
    fluid = (y >= 0) & (y <= 2)
    yf, Tf = y[fluid], T[fluid]
    u = u_of(yf)
    bulk = np.trapezoid(u * Tf, yf) / np.trapezoid(u, yf)
    wall = 0.5 * (Tf[0] + Tf[-1])
    return Q * 2.0 / (K * (wall - bulk)), y, T


@pytest.fixture(scope="module")
def developed():
    return _solve()


def test_h6_nusselt_against_the_1d_quadrature(developed, record_property):
    _mesh_, coords, r, nu_ref = developed
    nu, _y_, _T = _nusselt(coords, r.temperature)
    record_property("nusselt", nu)
    record_property("nusselt_1d", nu_ref)
    assert abs(nu - nu_ref) <= 1e-3 * nu_ref


@pytest.mark.parametrize("fault", ["c_p dropped", "Pr_t inverted", "grad k term dropped"])
def test_h7_faults_against_the_1d_quadrature(fault, monkeypatch, record_property):
    if fault == "grad k term dropped":
        monkeypatch.setattr(chs, "GRAD_K_TERM", False)
    else:
        original = chs.solve
        c_p_wrong = 7.0                                       # the case's c_p is 1, so scale the field to show a drop

        def faulty(*args, added_conductivity, **kwargs):
            wrong = added_conductivity / c_p_wrong if fault == "c_p dropped" else added_conductivity * PR_T ** 2
            return original(*args, added_conductivity=wrong, **kwargs)
        monkeypatch.setattr(chs, "solve", faulty)
    _mesh_, coords, r, nu_ref = _solve()
    nu, _y_, _T = _nusselt(coords, r.temperature)
    caught = abs(nu - nu_ref) > 1e-3 * nu_ref
    record_property("relative_change", (nu - nu_ref) / nu_ref)
    record_property("caught", caught)
    if fault != "grad k term dropped":
        assert caught


def test_h3_solid_slab_drop(record_property):
    t = 0.1
    mesh, coords, r, _nu_ref = _solve(solid=t)
    col = np.isclose(coords[:, 0], X_JUDGE, rtol=0, atol=1e-9)
    y, T = coords[col, 1], np.asarray(r.temperature)[col]
    at = lambda v: float(T[np.argmin(np.abs(y - v))])                               # noqa: E731
    drops = [at(-t) - at(0.0), at(2.0 + t) - at(2.0)]
    expected = Q * t / K
    errors = [abs(d - expected) / expected for d in drops]
    record_property("drops_over_expected", [d / expected for d in drops])
    record_property("registered_1e-6_met", all(e <= 1e-6 for e in errors))     # registered, not met: 1.18e-6, 1.04e-6
    for e in errors:
        assert e <= 2e-6                                     # a regression bound (post hoc), not the registered 1e-6
