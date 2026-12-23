# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady Navier-Stokes on stabilised equal-order P1/P1 tetrahedra: solve_navier_stokes_3d(element_order=1).

The formulation (SUPG, PSPG and grad-div with element parameters from the centroid velocity), the criteria S1-S17
and their gates were registered before any code. This file holds the light rows of the default run: S1 at
n <= 8 (orders reported, a sane decrease asserted; the gates are on the finest pairs of the n = 32 ladder, not
here), S10, S12 (element_order=2 unchanged against its own building blocks), S14(a), S15, S16, S17 and the unit
tests of section_flow_rate. The cases are those of test_navier_stokes3d.py (M) and test_stokes3d.py.
"""
from types import SimpleNamespace

import numpy as np
import pytest

import test_navier_stokes3d as ns_cases
import test_stokes3d as cases
from galerkin import _navier_stokes3d_common as ns_common
from galerkin import _navier_stokes3d_p1 as p1
from galerkin import _stokes3d_adapter as adapter
from galerkin import _stokes3d_common as common
from galerkin import navier_stokes3d as ns3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.navier_stokes3d import NavierStokes3DResult, section_flow_rate, solve_navier_stokes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.stokes3d import _duffy, solve_stokes_3d
from galerkin.transient_navier_stokes3d import solve_transient_navier_stokes_3d

_POINTS, _WEIGHTS = _duffy(5)                     # the registered collapsed 5 x 5 x 5 rule for the errors


def p1_errors(result, velocity, gradient, pressure):
    """Relative velocity L2, velocity H1-seminorm and pressure L2 errors of a P1/P1 result."""
    mesh = result.mesh
    grads, volumes = adapter.geometry(mesh)
    points = np.einsum("qk,tkd->tqd", _POINTS, mesh.nodes[mesh.tets]).reshape(-1, 3)
    w = (_WEIGHTS[None, :]*6*volumes[:, None]).ravel()
    u_h = np.einsum("qk,tkd->tqd", _POINTS, result.velocity[mesh.tets]).reshape(-1, 3)
    g_h = np.repeat(np.einsum("tki,tkd->tdi", grads, result.velocity[mesh.tets]), len(_WEIGHTS), axis=0)
    p_h = np.einsum("qk,tk->tq", _POINTS, result.pressure[mesh.tets]).ravel()
    u, g, p = velocity(points), gradient(points), pressure(points)

    def norm(a):
        return np.sqrt(np.sum(w*np.sum(a.reshape(len(w), -1)**2, axis=1)))

    return norm(u_h - u)/norm(u), norm(g_h - g)/norm(g), norm(p_h - p)/norm(p)


def m_kwargs(rho):
    velocity, gradient, pressure, force, traction_z1 = ns_cases.manufactured_ns(rho)
    kwargs = dict(mass_density=rho, dynamic_viscosity=1.0,
                  prescribed_velocity={tag: velocity for tag in cases.MANUFACTURED_WALLS},
                  traction={"z1": traction_z1}, body_force_density=force)
    return kwargs, (velocity, gradient, pressure)


def solve_m1(n, rho, mesh=None):
    kwargs, exact = m_kwargs(rho)
    mesh = cases.cube(n) if mesh is None else mesh
    return solve_navier_stokes_3d(mesh, element_order=1, **kwargs), exact


# -- S1 (light): manufactured flow M, n = 2, 4, 8 ----------------------------------------------------------------

@pytest.mark.parametrize("rho", [1.0, 20.0])
def test_s1_light_orders_reported(rho, record_property):
    rows = []
    for n in (2, 4, 8):
        result, exact = solve_m1(n, rho)
        rows.append((n, *p1_errors(result, *exact), result.iteration_count))
    errors = np.array([r[1:4] for r in rows])
    orders = np.log2(errors[:-1]/errors[1:])
    record_property(f"s1_rho{rho:g}", rows)
    record_property(f"s1_rho{rho:g}_orders", orders.tolist())
    # the registered gates are on the last pair of n = 16, 32 (a slow row); here only a sane decrease
    assert np.all(orders >= 0.5), orders


def test_jacobian_with_frozen_parameters_matches_central_differences(record_property):
    # Newton's matrix is the Jacobian of every term except the element parameters: with tau held fixed it must
    # match central differences of the residual. The residual is then a cubic polynomial (SUPG), so the Richardson
    # combination of two central differences is exact up to rounding.
    kwargs, _ = m_kwargs(20.0)
    mesh = cases.cube(2)
    setup = p1.Setup(mesh, 1.0, kwargs["prescribed_velocity"], kwargs["traction"], kwargs["body_force_density"])
    system = p1.System(setup, np.full(mesh.num_tets, 20.0))
    rng = np.random.default_rng(3)
    x = rng.standard_normal(4*mesh.num_nodes)
    frozen = system.tau(x)
    system.tau = lambda _: frozen
    state = system.state(x)
    jacobian = state.picard + state.newton
    worst = 0.0
    for seed in (4, 5, 6):
        dx = np.random.default_rng(seed).standard_normal(len(x))

        def residual(y):
            s = system.state(y, newton=False)
            return s.picard @ y - s.load

        def central(eps):
            return (residual(x + eps*dx) - residual(x - eps*dx))/(2*eps)

        fd = (4*central(5e-3) - central(1e-2))/3
        jd = jacobian @ dx
        worst = max(worst, float(np.max(np.abs(fd - jd))/np.max(abs(jacobian) @ np.abs(dx))))
    record_property("jacobian", worst)
    assert worst <= 1e-10, worst


# -- S10: locked tetrahedra are not refused ------------------------------------------------------------------

def test_s10_locked_tetrahedra_converge(record_property):
    out = {}
    for n in (4, 8):
        plain = box_mesh(1.0, 1.0, 1.0, n, n, n)
        assert cases.locked_tetrahedra(plain, cases.MANUFACTURED_WALLS) > 0
        locked, exact = solve_m1(n, 20.0, mesh=plain)
        split, _ = solve_m1(n, 20.0)
        ratio = p1_errors(locked, *exact)[0]/p1_errors(split, *exact)[0]
        out[n] = (ratio, locked.newton_residuals[-1])
        assert locked.newton_residuals[-1] <= 1e-10 and ratio <= 2.0, (n, ratio)
    record_property("s10", out)


# -- S14(a): PSPG removed ------------------------------------------------------------------------------------

def test_s14a_without_pspg_the_direct_solve_refuses(monkeypatch, record_property):
    monkeypatch.setitem(p1.INJECT, "pspg", False)
    with pytest.raises(ValueError, match="singular") as info:
        solve_m1(4, 1.0)
    record_property("s14a", str(info.value))


# -- S15: refusals -------------------------------------------------------------------------------------------

def test_s15_refusals(monkeypatch):
    kwargs, _ = m_kwargs(1.0)
    mesh = cases.cube(2)
    with pytest.raises(ValueError, match="'gmres' variant .* not available yet"):
        solve_navier_stokes_3d(mesh, element_order=1, solver="gmres", **kwargs)
    with pytest.raises(ValueError, match="Mesh3D .*element_order=2"):
        solve_navier_stokes_3d(QuadraticMesh3D(mesh), element_order=1, **kwargs)
    with pytest.raises(TypeError, match="Mesh3D"):
        solve_navier_stokes_3d("mesh", element_order=1, **kwargs)
    for order in (0, 3, True, "1"):
        with pytest.raises(ValueError, match="element_order must be 2 .* or 1"):
            solve_navier_stokes_3d(mesh, element_order=order, **kwargs)
    stokes = {k: v for k, v in kwargs.items() if k != "mass_density"}
    with pytest.raises(ValueError, match="element_order must be 2"):
        solve_stokes_3d(mesh, element_order=1, **stokes)
    with pytest.raises(ValueError, match="element_order must be 2"):
        solve_transient_navier_stokes_3d(mesh, time=np.array([0.0, 0.1]), initial_velocity=lambda x: 0*x,
                                         element_order=1, **kwargs)
    with pytest.raises(ValueError, match="initial_velocity"):
        solve_navier_stokes_3d(mesh, element_order=1, initial_velocity=np.zeros((3, 3)), **kwargs)
    monkeypatch.setattr(ns3d, "MAX_UNKNOWNS", 4*mesh.num_nodes - 1)
    with pytest.raises(ValueError, match="direct-solve limit"):
        solve_navier_stokes_3d(mesh, element_order=1, **kwargs)


def test_result_surface():
    result, _ = solve_m1(2, 1.0)
    mesh = result.mesh
    assert isinstance(result, NavierStokes3DResult) and isinstance(mesh, Mesh3D)
    assert result.velocity.shape == (mesh.num_nodes, 3) and result.pressure.shape == (mesh.num_nodes,)
    assert result.edges.shape == (0, 2) and result.edges.dtype.kind == "i"
    assert result.iteration_count == len(result.newton_residuals)
    for array in (result.velocity, result.pressure, result.edges, *result.wall_shear_stress.values()):
        assert not array.flags.writeable
    assert set(result.volumetric_flow_rate) == set(mesh.tagged_faces)
    assert all(result.wall_shear_stress[t].shape == (len(f), 3) for t, f in mesh.tagged_faces.items())
    assert result.viscous_dissipation > 0
    kwargs, _ = m_kwargs(1.0)
    again = solve_navier_stokes_3d(mesh, element_order=1, initial_velocity=np.array(result.velocity), **kwargs)
    assert again.iteration_count <= 2
    assert np.max(np.abs(again.velocity - result.velocity)) <= 1e-9*np.max(np.abs(result.velocity))
    stokes = solve_navier_stokes_3d(mesh, element_order=1, **{**kwargs, "mass_density": 0.0})
    assert stokes.iteration_count == 0                        # rho = 0: the stabilised Stokes start is the solution


# -- S16: the same Reynolds number in other units -------------------------------------------------------------

def _scaled_m(rho, length, density, speed):
    """M in units where lengths are times ``length``, density times ``density`` and speed times ``speed``, the
    viscosity chosen to keep Re (so pressure, traction and body force scale as density speed^2 and
    density speed^2 / length)."""
    velocity, _, _, force, traction_z1 = ns_cases.manufactured_ns(rho)
    stress = density*speed**2
    kwargs = dict(mass_density=rho*density, dynamic_viscosity=1.0*density*speed*length,
                  prescribed_velocity={t: (lambda x: speed*velocity(x/length)) for t in cases.MANUFACTURED_WALLS},
                  traction={"z1": lambda x: stress*traction_z1(x/length)},
                  body_force_density=lambda x: stress/length*force(x/length))
    base = cases.cube(4)
    mesh = Mesh3D(base.nodes*length, base.tets, regions=base.regions, region_names=base.region_names,
                  tagged_faces=base.tagged_faces)
    return mesh, kwargs


def test_s16_units(record_property):
    rho = 20.0
    out = {}
    reference = None
    for length, density, speed in ((1.0, 1.0, 1.0), (10.0, 1000.0, 0.5)):
        mesh, kwargs = _scaled_m(rho, length, density, speed)
        result = solve_navier_stokes_3d(mesh, element_order=1, **kwargs)
        forces = p1.residual_forces(mesh, result.velocity, result.pressure, **kwargs)["forces"]
        stress = density*speed**2
        nondimensional = (result.velocity/speed, result.pressure/stress,
                          np.array([forces[t] for t in cases.MANUFACTURED_WALLS])/(stress*length**2))
        if reference is None:
            reference = nondimensional
            continue
        out = [float(np.max(np.abs(a - b))/np.max(np.abs(b))) for a, b in zip(nondimensional, reference)]
    record_property("s16", out)
    assert max(out) <= 1e-10, out


# -- S17: the residual forces balance the momentum ------------------------------------------------------------

def _inflow(x):
    return np.column_stack([16*x[:, 1]*(1 - x[:, 1])*x[:, 2]*(1 - x[:, 2]), 0*x[:, 0], 0*x[:, 0]])


def test_s17_residual_forces_balance(record_property):
    mesh = box_mesh(2.0, 1.0, 1.0, 8, 4, 4)
    walls = {"x0": _inflow, **{t: (0.0, 0.0, 0.0) for t in ("y0", "y1", "z0", "z1")}}
    kwargs = dict(mass_density=1.0, dynamic_viscosity=0.05, prescribed_velocity=walls,
                  traction={"x1": (-0.2, 0.0, 0.05)}, body_force_density=lambda x: np.column_stack(
                      [0.3 + 0*x[:, 0], 0.1*x[:, 0], -0.2*x[:, 1]]))
    result = solve_navier_stokes_3d(mesh, element_order=1, **kwargs)
    parts = p1.residual_forces(mesh, result.velocity, result.pressure, **kwargs)
    balance = parts["prescribed"] + parts["convection"] - parts["body"] - parts["traction"]
    largest = max(np.max(np.abs(v)) for v in (*parts["forces"].values(), parts["traction"], parts["body"],
                                               parts["convection"]))
    relative = float(np.max(np.abs(balance))/largest)
    # reported: the gap to the boundary momentum flux, which is int rho u div u and falls with h
    faces = mesh.outward_boundary_faces()
    problem = p1.Problem(mesh, np.full(mesh.num_tets, 0.05))
    _, values, weights, normals = problem.face_rule(faces)
    u = np.einsum("qn,fnd->fqd", values, result.velocity[faces])
    flux = np.einsum("fq,fqd,fq->d", weights, u, np.einsum("fqd,fd->fq", u, normals))
    record_property("s17", {"relative_balance": relative, "forces": {t: f.tolist() for t, f in
                                                                     parts["forces"].items()},
                            "momentum_flux_gap": float(np.max(np.abs(flux - parts["convection"]))/largest)})
    assert relative <= 1e-9, relative


# -- section_flow_rate ---------------------------------------------------------------------------------------

def test_section_flow_rate_of_a_uniform_flow_is_exact(record_property):
    mesh = box_mesh(2.0, 1.0, 0.5, 4, 2, 2)
    slip = {"x0": (1.0, 0.0, 0.0), "y0": (None, 0.0, None), "y1": (None, 0.0, None),
            "z0": (None, None, 0.0), "z1": (None, None, 0.0)}
    result = solve_navier_stokes_3d(mesh, mass_density=1.0, dynamic_viscosity=0.1, prescribed_velocity=slip,
                                    element_order=1)
    assert np.max(np.abs(result.velocity - [1.0, 0.0, 0.0])) <= 1e-12
    values = {x: section_flow_rate(result, 0, offset=x) for x in (0.13, 0.5, 1.0, 1.77)}   # 0.5, 1.0: vertex layers
    record_property("uniform", values)
    assert all(abs(q - 0.5) <= 1e-13 for q in values.values()), values
    assert abs(section_flow_rate(result, 1, offset=0.4)) <= 1e-13


def test_section_flow_rate_of_a_linear_field_matches_its_closed_form(record_property):
    box = box_mesh(1.0, 1.0, 1.0, 3, 3, 3)
    rng = np.random.default_rng(7)
    nodes = box.nodes.copy()
    inner = np.all((nodes > 1e-9) & (nodes < 1 - 1e-9), axis=1)
    nodes[inner] += rng.uniform(-0.08, 0.08, (int(inner.sum()), 3))          # generic cuts
    mesh = Mesh3D(nodes, box.tets, tagged_faces=box.tagged_faces)
    a = np.array([[0.7, -0.3, 0.5, 0.2], [0.1, 0.4, -0.6, 0.9], [-0.2, 0.3, 0.8, -0.5]])   # u_i = a_i0 + a_i . x

    def flux(axis, s):
        # int over the unit square of a_axis0 + a_axis . x with x_axis = s and the other two in (0, 1)
        coefficients = a[axis, 1:]
        return a[axis, 0] + coefficients[axis]*s + sum(coefficients[k]/2 for k in range(3) if k != axis)

    velocity = a[:, 0][None, :] + nodes @ a[:, 1:].T
    result = SimpleNamespace(mesh=mesh, velocity=velocity)
    worst = 0.0
    for axis in (0, 1, 2):
        for s in (0.21, 0.5, 0.86):
            worst = max(worst, abs(section_flow_rate(result, axis, offset=s) - flux(axis, s)))
    record_property("linear", worst)
    assert worst <= 1e-13, worst


def test_section_flow_rate_of_taylor_hood_plane_poiseuille_equals_the_boundary_flux(record_property):
    mesh, kwargs = ns_cases._stokes_pairs(1.0)["P"]
    result = solve_navier_stokes_3d(mesh, mass_density=1.0, **kwargs)
    outlet = result.volumetric_flow_rate["x1"]
    values = [section_flow_rate(result, 0, offset=x) for x in (0.3, 1.0, 1.61)]
    record_property("poiseuille", {"sections": values, "outlet": outlet, "inlet": result.volumetric_flow_rate["x0"]})
    assert abs(outlet - 1/24) <= 1e-12
    assert all(abs(q - outlet) <= 1e-12*abs(outlet) for q in values), values


def test_section_flow_rate_refusals():
    result = SimpleNamespace(mesh=box_mesh(1.0, 1.0, 1.0, 1, 1, 1), velocity=np.zeros((8, 3)))
    for axis in (3, -1, "x", True, 1.0):
        with pytest.raises(ValueError, match="axis"):
            section_flow_rate(result, axis, offset=0.5)
    for offset in (0.0, 1.0, -0.1, 1.5, np.nan):
        with pytest.raises(ValueError, match="strictly inside"):
            section_flow_rate(result, 0, offset=offset)
    with pytest.raises(TypeError, match="SI numbers"):
        section_flow_rate(result, 0, offset="0.5 m")
    with pytest.raises(TypeError, match="Mesh3D"):
        section_flow_rate(SimpleNamespace(mesh=None, velocity=None), 0, offset=0.5)
    with pytest.raises(ValueError, match="velocity"):
        section_flow_rate(SimpleNamespace(mesh=result.mesh, velocity=np.zeros((7, 3))), 0, offset=0.5)


# -- S12: element_order=2 unchanged -------------------------------------------------------------------------

@pytest.mark.parametrize("case", ["M", "P"])
def test_s12_taylor_hood_path_is_unchanged(case):
    # The public call with element_order=2 against the Taylor-Hood building blocks it is made of, bit for bit.
    rho = 20.0
    if case == "M":
        kwargs, _ = m_kwargs(rho)
        mesh = cases.cube(2)
    else:
        mesh, kwargs = ns_cases._stokes_pairs(rho)["P"]
        kwargs = dict(kwargs, mass_density=rho)
    result = solve_navier_stokes_3d(mesh, element_order=2, **kwargs)
    default = solve_navier_stokes_3d(mesh, **kwargs)
    quadratic = QuadraticMesh3D(mesh)
    setup = common.Setup(quadratic, kwargs["dynamic_viscosity"], kwargs["prescribed_velocity"],
                         kwargs.get("traction"), kwargs.get("body_force_density"))
    system = ns_common.System(setup, ns_common.density(quadratic, rho))
    u, pressure, history = ns3d._iterate(system, None)
    for other in (result, default):
        assert np.array_equal(other.velocity, u.reshape(-1, 3)) and np.array_equal(other.pressure, pressure)
        assert other.newton_residuals == tuple(float(r) for r in history)


def test_section_flow_rate_quadratic_values_are_the_tet10_basis():
    bary = np.random.default_rng(8).dirichlet(np.ones(4), 12)
    values, _ = adapter.tet10_basis(bary)
    assert np.max(np.abs(ns3d._tet10_values(bary) - values)) <= 1e-15
