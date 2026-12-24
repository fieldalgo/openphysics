# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady Navier-Stokes on Taylor-Hood tetrahedra: solve_navier_stokes_3d against closed forms.

The cases (M manufactured, B steady Beltrami, P extruded plane Poiseuille, D square duct), gates and measurement
definitions were registered before any code or result; see docs/packages/galerkin/navier_stokes3d.md. The V1 order
rows are in test_navier_stokes3d_orders_manufactured.py and test_navier_stokes3d_orders_beltrami.py. The duct row at
n = 8, the rows at n = 16 and the size table are defined only when OPENPHYSICS_NS3D_HEAVY=1 (CI does not run them).
"""
import os

import numpy as np
import pytest

import test_stokes3d as cases
from galerkin import _stokes3d_adapter as adapter
from galerkin import _navier_stokes3d_common as ns3d_common
from galerkin import navier_stokes3d as ns3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.navier_stokes import NavierStokesConvergenceError
from galerkin.navier_stokes3d import MAX_UNKNOWNS, NavierStokes3DResult, solve_navier_stokes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.stokes3d import _duffy, solve_stokes_3d

HEAVY = os.environ.get("OPENPHYSICS_NS3D_HEAVY") == "1"
PI = np.pi


# -- M: manufactured flow (the 3D Stokes D2 fields, mu = 1) ---------------------------------------------------

def manufactured_ns(rho):
    velocity, gradient, pressure, force, traction_z1, *_ = cases.manufactured(lambda x: np.ones(len(x)))

    def force_ns(x):
        return force(x) + rho*np.einsum("nij,nj->ni", gradient(x), velocity(x))

    return velocity, gradient, pressure, force_ns, traction_z1


def solve_m(n, rho, **kwargs):
    mesh = cases.cube(n)
    velocity, gradient, pressure, force, traction_z1 = manufactured_ns(rho)
    result = solve_navier_stokes_3d(mesh, mass_density=rho, dynamic_viscosity=1.0,
                                    prescribed_velocity={tag: velocity for tag in cases.MANUFACTURED_WALLS},
                                    traction={"z1": traction_z1}, body_force_density=force, **kwargs)
    return result, (velocity, gradient, pressure)


# -- B: steady Beltrami flow (the Ethier-Steinman field at t = 0, forced) ------------------------------------

A_ES, D_ES = PI/4, PI/2
B_WALLS = ("x0", "x1", "y0", "y1", "z0")


def beltrami_velocity(x):
    a, d, e = A_ES, D_ES, np.exp
    X, Y, Z = x[:, 0], x[:, 1], x[:, 2]
    return np.column_stack([-a*(e(a*X)*np.sin(a*Y + d*Z) + e(a*Z)*np.cos(a*X + d*Y)),
                            -a*(e(a*Y)*np.sin(a*Z + d*X) + e(a*X)*np.cos(a*Y + d*Z)),
                            -a*(e(a*Z)*np.sin(a*X + d*Y) + e(a*Y)*np.cos(a*Z + d*X))])


def beltrami_gradient(x):
    """[n, i, j] = d u_i / d x_j."""
    a, d, e = A_ES, D_ES, np.exp
    X, Y, Z = x[:, 0], x[:, 1], x[:, 2]
    ex, ey, ez = e(a*X), e(a*Y), e(a*Z)
    s1, c1 = np.sin(a*Y + d*Z), np.cos(a*Y + d*Z)            # ay + dz
    s2, c2 = np.sin(a*X + d*Y), np.cos(a*X + d*Y)            # ax + dy
    s3, c3 = np.sin(a*Z + d*X), np.cos(a*Z + d*X)            # az + dx
    g = np.empty((len(x), 3, 3))
    g[:, 0, 0] = -a*(a*ex*s1 - a*ez*s2)
    g[:, 0, 1] = -a*(a*ex*c1 - d*ez*s2)
    g[:, 0, 2] = -a*(d*ex*c1 + a*ez*c2)
    g[:, 1, 0] = -a*(d*ey*c3 + a*ex*c1)
    g[:, 1, 1] = -a*(a*ey*s3 - a*ex*s1)
    g[:, 1, 2] = -a*(a*ey*c3 - d*ex*s1)
    g[:, 2, 0] = -a*(a*ez*c2 - d*ey*s3)
    g[:, 2, 1] = -a*(d*ez*c2 + a*ey*c3)
    g[:, 2, 2] = -a*(a*ez*s2 - a*ey*s3)
    return g


def beltrami(rho, mu=1.0):
    def pressure(x):
        return -rho*np.sum(beltrami_velocity(x)**2, axis=1)/2

    def force(x):
        return mu*D_ES**2*beltrami_velocity(x)

    def traction_z1(x):
        g = beltrami_gradient(x)
        stress = -pressure(x)[:, None, None]*np.eye(3) + mu*(g + g.swapaxes(1, 2))
        return stress[:, :, 2]

    return beltrami_velocity, beltrami_gradient, pressure, force, traction_z1


def beltrami_mesh(n):
    box = box_mesh(2.0, 2.0, 2.0, n, n, n)
    shifted = Mesh3D(box.nodes - 1.0, box.tets, tagged_faces=box.tagged_faces)
    return cases.split_locked(shifted, B_WALLS)


def solve_b(n, rho, **kwargs):
    velocity, gradient, pressure, force, traction_z1 = beltrami(rho)
    result = solve_navier_stokes_3d(beltrami_mesh(n), mass_density=rho, dynamic_viscosity=1.0,
                                    prescribed_velocity={tag: velocity for tag in B_WALLS},
                                    traction={"z1": traction_z1}, body_force_density=force, **kwargs)
    return result, (velocity, gradient, pressure)


def test_reference_formulas_by_finite_differences():
    # The hand-written gradients and forcings checked against central differences (the references themselves,
    # before any solve): M's convective forcing and B's Beltrami identities.
    rng = np.random.default_rng(5)
    h = 1e-5
    x = rng.random((20, 3))*2 - 1
    u = beltrami_velocity(x)
    fd = np.stack([(beltrami_velocity(x + h*e) - beltrami_velocity(x - h*e))/(2*h) for e in np.eye(3)], axis=2)
    assert np.max(np.abs(fd - beltrami_gradient(x))) <= 1e-8
    assert np.max(np.abs(np.trace(beltrami_gradient(x), axis1=1, axis2=2))) <= 1e-12
    hh = 1e-4
    lap = sum((beltrami_velocity(x + hh*e) - 2*u + beltrami_velocity(x - hh*e))/hh**2 for e in np.eye(3))
    assert np.max(np.abs(lap + D_ES**2*u)) <= 1e-5
    rho = 3.0
    velocity, gradient, pressure, force, _ = beltrami(rho)
    grad_p = np.stack([(pressure(x + h*e) - pressure(x - h*e))/(2*h) for e in np.eye(3)], axis=1)
    convection = rho*np.einsum("nij,nj->ni", gradient(x), velocity(x))
    assert np.max(np.abs(convection + grad_p - lap - force(x) + (lap + D_ES**2*u))) <= 1e-5
    assert np.max(np.abs(convection + grad_p)) <= 1e-7          # Beltrami: (u . grad) u = grad |u|^2 / 2
    y = rng.random((20, 3))
    velocity, gradient, _, force_ns, _ = manufactured_ns(rho)
    _, _, _, force_s, *_ = cases.manufactured(lambda z: np.ones(len(z)))
    fd = np.stack([(velocity(y + h*e) - velocity(y - h*e))/(2*h) for e in np.eye(3)], axis=2)
    assert np.max(np.abs(force_ns(y) - force_s(y) - rho*np.einsum("nij,nj->ni", fd, velocity(y)))) <= 1e-8


# -- V1: convergence orders ----------------------------------------------------------------------------------

def orders_case(solver, rho, levels, record_property, label):
    """The registered V1 check: relative errors at each level and the finest-pair orders against 2.8 / 1.8 / 1.8.
    The V1 rows are in test_navier_stokes3d_orders_manufactured.py and test_navier_stokes3d_orders_beltrami.py."""
    rows = []
    for n in levels:
        result, exact = solver(n, rho)
        (eu, eg, ep), (nu, ng, np_) = cases.errors(result, *exact)
        rows.append((n, eu/nu, eg/ng, ep/np_, result.iteration_count))
    record_property(label, rows)
    errs = np.array([r[1:4] for r in rows])
    ou, og, op = (cases.orders(errs[:, k]) for k in range(3))
    record_property(label + "_orders", (ou.tolist(), og.tolist(), op.tolist()))
    assert ou[-1] >= 2.8 and og[-1] >= 1.8 and op[-1] >= 1.8, (ou, og, op)


# -- V2: Re -> 0 ----------------------------------------------------------------------------------------------

def _max_rel(a, b):
    return float(np.max(np.abs(a - b))/np.max(np.abs(b)))


def _stokes_pairs(rho):
    velocity, _, _, force_ns, traction_z1 = manufactured_ns(rho)
    m_kwargs = dict(dynamic_viscosity=1.0, prescribed_velocity={t: velocity for t in cases.MANUFACTURED_WALLS},
                    traction={"z1": traction_z1}, body_force_density=force_ns)
    p_walls = {"y0": (0.0, 0.0, 0.0), "y1": (0.0, 0.0, 0.0), "z0": (None, None, 0.0), "z1": (None, None, 0.0)}
    p_kwargs = dict(dynamic_viscosity=1.0, prescribed_velocity=p_walls,
                    traction={"x0": cases._plane_traction(-1), "x1": cases._plane_traction(+1)})
    d_kwargs = dict(dynamic_viscosity=cases.MU, prescribed_velocity=cases.DUCT_WALLS, traction=cases.duct_traction(1.0))
    return {"M": (cases.cube(4), m_kwargs), "P": (box_mesh(2.0, 1.0, 0.5, 4, 2, 1), p_kwargs),
            "D": (cases.duct_mesh(4, 1.0), d_kwargs)}


def test_v2a_zero_density_is_stokes(record_property):
    out = {}
    for label, (mesh, kwargs) in _stokes_pairs(0.0).items():
        ns = solve_navier_stokes_3d(mesh, mass_density=0.0, **kwargs)
        st = solve_stokes_3d(mesh, **kwargs)
        out[label] = (_max_rel(ns.velocity, st.velocity), _max_rel(ns.pressure, st.pressure), ns.iteration_count)
    record_property("v2a", out)
    assert all(v <= 1e-12 and p <= 1e-12 for v, p, _ in out.values()), out


def test_v2b_small_density_reported(record_property):
    # Reported only: the first-order perturbation max |u_NS - u_S| / rho as rho -> 0 (manufactured, n = 2).
    mesh = cases.cube(2)
    velocity, _, _, _, traction_z1 = manufactured_ns(0.0)
    _, _, _, force_s, *_ = cases.manufactured(lambda x: np.ones(len(x)))
    kwargs = dict(dynamic_viscosity=1.0, prescribed_velocity={t: velocity for t in cases.MANUFACTURED_WALLS},
                  traction={"z1": traction_z1}, body_force_density=force_s)
    st = solve_stokes_3d(mesh, **kwargs)
    out = {}
    for rho in (1e-2, 1e-4, 1e-6):
        ns = solve_navier_stokes_3d(mesh, mass_density=rho, **kwargs)
        out[rho] = float(np.max(np.abs(ns.velocity - st.velocity))/rho)
    record_property("v2b", out)


# -- V3: Newton -----------------------------------------------------------------------------------------------

def _system(n, rho):
    from galerkin import _stokes3d_common as common
    mesh = QuadraticMesh3D(cases.cube(n))
    velocity, _, _, force_ns, traction_z1 = manufactured_ns(rho)
    setup = common.Setup(mesh, 1.0, {t: velocity for t in cases.MANUFACTURED_WALLS}, {"z1": traction_z1}, force_ns)
    return ns3d_common.System(setup, np.full(mesh.linear_mesh.num_tets, rho))


def _residual(system, u, p):
    s, pr = system.setup, system.problem
    momentum = pr.A @ u + system.oseen(u) @ u + pr.B.T @ p - s.load
    return np.concatenate([momentum[s.free], pr.B @ u])


def test_v3a_jacobian_matches_central_differences(record_property):
    system = _system(2, 20.0)
    s, pr = system.setup, system.problem
    u0, p0, _ = system.solve(pr.A, s.load)
    rng = np.random.default_rng(11)
    states = [(u0, p0)]
    for _ in range(2):
        du = np.zeros_like(u0)
        du[s.free] = rng.standard_normal(len(s.free))*np.max(np.abs(u0))
        states.append((u0 + du, p0 + rng.standard_normal(len(p0))*np.max(np.abs(p0))))
    worst = 0.0
    for u, p in states:
        J = pr.A + system.oseen(u) + system.newton_part(u)
        for seed in (12, 13, 14):
            r = np.random.default_rng(seed)
            du = np.zeros_like(u)
            du[s.free] = r.standard_normal(len(s.free))
            dp = r.standard_normal(len(p))
            eps = max(np.max(np.abs(u)), np.max(np.abs(p)))/max(np.max(np.abs(du)), np.max(np.abs(dp)))
            plus, minus = _residual(system, u + eps*du, p + eps*dp), _residual(system, u - eps*du, p - eps*dp)
            fd = (plus - minus)/(2*eps)
            jd = np.concatenate([(J @ du + pr.B.T @ dp)[s.free], pr.B @ du])
            scale = np.concatenate([(abs(J) @ np.abs(du) + abs(pr.B.T) @ np.abs(dp))[s.free], abs(pr.B) @ np.abs(du)])
            bound = np.max(scale) + max(np.max(np.abs(plus)), np.max(np.abs(minus)))/eps
            worst = max(worst, float(np.max(np.abs(fd - jd))/bound))
    record_property("v3a", worst)
    assert worst <= 1e-10, worst


def _pairs(history, picard_steps):
    """Consecutive (r_k, r_k+1) from the last Picard value through the Newton steps, with r_k <= 1e-2 and
    r_k+1 >= 1e-14."""
    chain = list(history[max(picard_steps - 1, 0):])
    return [(a, b) for a, b in zip(chain[:-1], chain[1:]) if a <= 1e-2 and b >= 1e-14]


@pytest.mark.parametrize("case", ["m", "b"])
def test_v3b_newton_converges_quadratically(case, record_property):
    result, _ = solve_m(4, 20.0) if case == "m" else solve_b(4, 10.0)
    picard = ns3d.LAST["picard_steps"]
    history = result.newton_residuals
    pairs = _pairs(history, picard)
    newton = len(history) - picard
    record_property(f"v3b_{case}", {"history": history, "picard": picard, "ratios": [b/a**2 for a, b in pairs]})
    assert pairs and all(b <= 100*a**2 for a, b in pairs), (history, picard)
    assert newton <= 8, (history, picard)


def test_v3c_without_newton_part_the_rule_breaks(record_property, monkeypatch):
    # Discrimination: the same iteration with N(u) dropped (Oseen steps) must break the pair rule of V3(b).
    monkeypatch.setitem(ns3d.INJECT, "newton_part", False)
    try:
        result, _ = solve_m(4, 20.0)
    except NavierStokesConvergenceError as exc:
        record_property("v3c", {"raised": str(exc), "history": exc.history})
        return
    pairs = _pairs(result.newton_residuals, ns3d.LAST["picard_steps"])
    record_property("v3c", {"history": result.newton_residuals, "ratios": [b/a**2 for a, b in pairs]})
    assert any(b > 100*a**2 for a, b in pairs), result.newton_residuals


# -- V5: known solutions ------------------------------------------------------------------------------------

@pytest.mark.parametrize("rho", [1.0, 100.0])
def test_v5a_extruded_plane_poiseuille_is_exact(rho, record_property):
    mesh, kwargs = _stokes_pairs(rho)["P"]
    result = solve_navier_stokes_3d(mesh, mass_density=rho, **kwargs)
    nodes = result.mesh.nodes
    exact = nodes[:, 1]*(1 - nodes[:, 1])/2
    velocity = np.max(np.abs(result.velocity - np.column_stack([exact, 0*exact, 0*exact])))/0.125
    pressure = np.max(np.abs(result.pressure - (2.0 - result.mesh.linear_mesh.nodes[:, 0])))/2.0
    record_property(f"v5a_rho{rho:g}", (velocity, pressure, result.newton_residuals))
    assert velocity <= 1e-10 and pressure <= 1e-10


def _duct_report(n, record_property):
    # Reported only: the duct flow rate against the series and against 3D Stokes on the same mesh.
    exact = cases.duct_flow_rate(1.0)
    out = {}
    mesh, kwargs = cases.duct_mesh(n, 1.0), _stokes_pairs(0.0)["D"][1]
    st = solve_stokes_3d(mesh, **kwargs)
    for rho in (1.0, 100.0):
        ns = solve_navier_stokes_3d(mesh, mass_density=rho, **kwargs)
        q = ns.volumetric_flow_rate["x1"]
        out[f"n{n}_rho{rho:g}"] = {"flow_vs_series": (q - exact)/exact,
                                    "flow_vs_stokes": (q - st.volumetric_flow_rate["x1"])/exact,
                                    "iterations": ns.iteration_count}
    record_property(f"v5b_n{n}", out)


def test_v5b_duct_reported(record_property):
    _duct_report(4, record_property)


if HEAVY:
    def test_v5b_duct_reported_n8(record_property):
        # The registered n = 8 row of the report-only duct check (defined with OPENPHYSICS_NS3D_HEAVY=1).
        _duct_report(8, record_property)


# -- X1, X2: the cases of the stored scikit-fem comparison (test_crosscheck_skfem_navier_stokes3d.py) ---------

ALL_FACES = ("x0", "x1", "y0", "y1", "z0", "z1")


def _inflow(x):
    return np.column_stack([16*x[:, 1]*(1 - x[:, 1])*x[:, 2]*(1 - x[:, 2]), 0*x[:, 0], 0*x[:, 0]])


def _lid(x):
    return np.column_stack([16*x[:, 0]*(1 - x[:, 0])*x[:, 2]*(1 - x[:, 2]), 0*x[:, 0], 0*x[:, 0]])


def case_mesh(case):
    if case == "developing_duct":
        return cases.split_locked(box_mesh(2.0, 1.0, 1.0, 8, 4, 4), ("x0", "y0", "y1", "z0", "z1"))
    return cases.split_locked(box_mesh(1.0, 1.0, 1.0, 6, 6, 6), ALL_FACES)


def solve_case(case, mesh=None):
    mesh = case_mesh(case) if mesh is None else mesh
    if case == "developing_duct":
        walls = {"x0": _inflow, **{t: (0.0, 0.0, 0.0) for t in ("y0", "y1", "z0", "z1")}}
        return solve_navier_stokes_3d(mesh, mass_density=1.0, dynamic_viscosity=0.02, prescribed_velocity=walls)
    walls = {t: _lid if t == "y1" else (0.0, 0.0, 0.0) for t in ALL_FACES}
    return solve_navier_stokes_3d(mesh, mass_density=1.0, dynamic_viscosity=0.01, prescribed_velocity=walls)


# -- V6: identities, refusals and the result surface -------------------------------------------------------

def test_v6_weak_divergence(record_property):
    result, _ = solve_m(4, 20.0)
    from galerkin.stokes3d import _Problem
    problem = _Problem(result.mesh, np.ones(result.mesh.num_tets))
    u = result.velocity.ravel()
    value = float(np.max(np.abs(problem.B @ u))/np.max(abs(problem.B) @ np.abs(u)))
    record_property("v6_divergence", value)
    assert value <= 1e-12


def test_v6_convection_skew_identity(record_property):
    # v^T C(w) v = -1/2 int rho (div w) |v|^2 for v zero on the boundary; the right side by Duffy 5 here.
    from galerkin import _stokes3d_common as common
    result = solve_case("lid_cavity")
    mesh = result.mesh
    rho = 1.0
    setup = common.Setup(mesh, 0.01, None, None, None)
    system = ns3d_common.System(setup, np.full(mesh.linear_mesh.num_tets, rho))
    w = result.velocity.ravel()
    boundary = np.unique(mesh.lift_faces(mesh.linear_mesh.outward_boundary_faces()))
    v = np.random.default_rng(21).standard_normal((mesh.num_nodes, 3))
    v[boundary] = 0.0
    v = v.ravel()
    left = float(v @ (system.oseen(w) @ v))
    points, weights = _duffy(5)
    values, deriv = adapter.tet10_basis(points)
    grads, volumes = adapter.geometry(mesh.linear_mesh)
    grad = np.einsum("qnk,tki->tqni", deriv, grads)
    W, V = w.reshape(-1, 3)[mesh.tets], v.reshape(-1, 3)[mesh.tets]
    div_w = np.einsum("tqni,tni->tq", grad, W)
    v_q = np.einsum("qn,tnd->tqd", values, V)
    gv = np.einsum("tqnj,tni->tqij", grad, V)
    w_q = np.einsum("qn,tnd->tqd", values, W)
    jw = weights[None, :]*6*volumes[:, None]
    right = float(-0.5*rho*np.sum(jw*div_w*np.sum(v_q**2, axis=2)))
    scale = float(rho*np.sum(jw*np.linalg.norm(w_q, axis=2)*np.linalg.norm(gv, axis=(2, 3))
                             *np.linalg.norm(v_q, axis=2)))
    record_property("v6_skew", {"left": left, "right": right, "relative": abs(left - right)/scale})
    assert abs(left - right) <= 1e-12*scale


def test_the_convection_blocks_are_the_sums_over_the_points():
    """Both operators against a quadrature of their integrands (Duffy 5) on a distorted mesh with a density per element,
    0 in one of them: every entry to 1e-13 of the largest."""
    from galerkin import _stokes3d_common as common
    rng = np.random.default_rng(20261224)
    linear = box_mesh(1.0, 1.0, 0.01, 2, 2, 1)
    linear.nodes[:] += 0.08*rng.normal(size=linear.nodes.shape)*[1.0, 1.0, 0.01]
    mesh = QuadraticMesh3D.from_mesh(linear)
    density = rng.uniform(0.5, 1000.0, linear.num_tets)
    density[3] = 0.0
    system = ns3d_common.System(common.Setup(mesh, 0.01, None, None, None), density)
    u = rng.normal(size=(mesh.num_nodes, 3))
    points, weights = _duffy(5)
    values, deriv = adapter.tet10_basis(points)
    grads, volumes = adapter.geometry(linear)
    convection, newton = np.zeros((2, 3*mesh.num_nodes, 3*mesh.num_nodes))
    for tet, grad, volume, rho in zip(mesh.tets, grads, volumes, density):
        for q, weight in enumerate(weights):
            slope, value = deriv[q] @ grad, values[q]                 # (10, 3), (10,)
            size = rho*6*volume*weight
            along = np.outer(value, slope @ (value @ u[tet]))         # N_a (u . grad N_b)
            jump = u[tet].T @ slope                                   # du_i / dx_j
            for i in range(3):
                convection[np.ix_(3*tet + i, 3*tet + i)] += size*along
                for j in range(3):
                    newton[np.ix_(3*tet + i, 3*tet + j)] += size*np.outer(value, value)*jump[i, j]
    for found, expected in ((system.oseen(u.ravel()), convection), (system.newton_part(u.ravel()), newton)):
        assert np.max(np.abs(found.toarray() - expected)) <= 1e-13*np.max(np.abs(expected))


def test_v6_refusals_and_surface():
    mesh = cases.cube(2)
    velocity, _, _, force, traction_z1 = manufactured_ns(1.0)
    kwargs = dict(mass_density=1.0, dynamic_viscosity=1.0,
                  prescribed_velocity={t: velocity for t in cases.MANUFACTURED_WALLS},
                  traction={"z1": traction_z1}, body_force_density=force)
    result = solve_navier_stokes_3d(mesh, **kwargs)
    assert isinstance(result, NavierStokes3DResult)
    assert result.iteration_count == len(result.newton_residuals)
    assert result.units["velocity"] == "m/s" and result.units["iteration_count"] == "1"
    for array in (result.velocity, result.pressure, *result.wall_shear_stress.values()):
        assert not array.flags.writeable
    with pytest.raises(AttributeError, match="3D solve"):
        result.viscous_dissipation_per_depth
    again = solve_navier_stokes_3d(mesh, **kwargs, initial_velocity=np.array(result.velocity))
    assert again.iteration_count <= 2
    with pytest.raises(ValueError, match="element_order"):
        solve_navier_stokes_3d(mesh, **kwargs, element_order=1)
    with pytest.raises(ValueError, match="element_order"):
        solve_navier_stokes_3d(mesh, **kwargs, element_order=True)
    with pytest.raises(ValueError, match="mass_density"):
        solve_navier_stokes_3d(mesh, **{**kwargs, "mass_density": -1.0})
    with pytest.raises(TypeError, match="SI numbers"):
        solve_navier_stokes_3d(mesh, **{**kwargs, "mass_density": "1 kg/m^3"})
    with pytest.raises(ValueError, match="initial_velocity"):
        solve_navier_stokes_3d(mesh, **kwargs, initial_velocity=np.zeros((3, 3)))
    with pytest.raises(TypeError, match="Mesh3D"):
        solve_navier_stokes_3d("mesh", **kwargs)
    closed = cases.split_locked(box_mesh(1.0, 1.0, 1.0, 2, 2, 2), ("x0", "x1", "y0", "y1", "z0", "z1"))
    with pytest.raises(ValueError, match="net flux"):
        solve_navier_stokes_3d(closed, mass_density=1.0, dynamic_viscosity=1.0,
                               prescribed_velocity={t: _inflow if t == "x0" else (0.0, 0.0, 0.0)
                                                    for t in ("x0", "x1", "y0", "y1", "z0", "z1")})
    with pytest.raises(ValueError, match="inf-sup"):
        solve_navier_stokes_3d(box_mesh(1.0, 1.0, 1.0, 1, 1, 1), mass_density=1.0, dynamic_viscosity=1.0,
                               prescribed_velocity={t: (0.0, 0.0, 0.0) for t in ("x0", "x1", "y0", "y1", "z0", "z1")})
    assert MAX_UNKNOWNS == 300_000


def test_v6_unknown_limit(monkeypatch):
    monkeypatch.setattr(ns3d, "MAX_UNKNOWNS", 10)
    with pytest.raises(ValueError, match="direct-solve limit"):
        solve_navier_stokes_3d(cases.cube(2), mass_density=1.0, dynamic_viscosity=1.0)


def test_v6_no_convergence_raises_with_history(monkeypatch):
    monkeypatch.setattr(ns3d, "_PICARD_STEPS", 1)
    monkeypatch.setattr(ns3d, "_NEWTON_STEPS", 1)
    with pytest.raises(NavierStokesConvergenceError) as info:
        solve_m(4, 20.0)
    assert len(info.value.history) == 2


# -- size table (heavy) ---------------------------------------------------------------------------------------

if HEAVY:
    @pytest.mark.parametrize("n", [4, 8, 12, 16])
    def test_size_and_time_reported(n, record_property):
        import resource
        import time
        t0 = time.perf_counter()
        result, _ = solve_m(n, 20.0)
        record_property(f"size_n{n}", {"unknowns": 3*result.mesh.num_nodes + result.mesh.linear_mesh.num_nodes,
                                       "steps": result.iteration_count, "seconds": time.perf_counter() - t0,
                                       "peak_rss_mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024})
