# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Axisymmetric electrostatics with an open (unbounded) exterior: open_boundary.

The exterior of a sphere (or hemisphere) is closed by the exact Dirichlet-to-Neumann
map. References are closed forms written here, independent of the engine: the
isolated sphere 4 pi eps a (centred and off centre), the sphere above a grounded
plane (the image series 4 pi eps a sinh(alpha) sum 1/sinh(n alpha), cosh(alpha) = h/a)
and the isolated thin disk 8 eps a. See
docs/packages/galerkin/electrostatics_open_boundary.md for the measurements.
"""
import numpy as np
import pytest
from scipy.constants import epsilon_0
from scipy.spatial import Delaunay

from galerkin import Mesh, capacitance_matrix, rectangle_mesh, solve_electrostatics

AXI = "axisymmetric"


def _shell_mesh(a, R, n, theta_end=np.pi):
    """a <= rho <= R, 0 <= theta <= theta_end in (r, z), structured; 'left' the sphere, 'right' the arc."""
    base = rectangle_mesh(1.0, 1.0, n, int(round(4*n*theta_end/np.pi)))
    u, v = base.nodes.T
    rho, theta = a + (R - a)*u, theta_end*v
    r, z = rho*np.sin(theta), rho*np.cos(theta)
    r[v == 0] = 0.0
    if theta_end == np.pi:
        r[v == 1] = 0.0
    else:
        z[v == 1] = 0.0
    return Mesh(np.column_stack([r, z]), base.triangles, base.boundary, base.boundary_edges)


def _delaunay_mesh(R, h, *, half=False, spheres=(), disk=None):
    """A Delaunay mesh of rho <= R (z >= 0 with half) in (r, z), with spherical holes (centre z, radius)
    and an optional disk node line of radius ``disk`` on z = 0. Tags: boundary 'sphere0', ... and
    'plane', 'disk'; boundary_edges 'outer' (the arc)."""
    points = []
    top = np.pi/2 if half else np.pi
    for theta in np.linspace(0, top, int(np.ceil(top*R/h)) + 1):
        points.append((R*np.sin(theta), R*np.cos(theta)))
    for zc, radius in spheres:
        for theta in np.linspace(0, np.pi, int(np.ceil(np.pi*radius/(h/3))) + 1):
            points.append((radius*np.sin(theta), zc + radius*np.cos(theta)))
    if disk is not None:                                   # rings graded towards the disk edge
        step, q = h/16, 0.0
        while q < disk:
            q += step
            step = min(1.3*step, h)
            for theta in np.linspace(0, np.pi, 17):
                points.append((disk + q*np.cos(theta), q*np.sin(theta)))
    for x in np.arange(h/2, R, h):
        for y in np.arange(-R, R, h):
            points.append((x, y + (x/h % 2)*h/2))
    for y in np.arange(-R, R, h/2):
        points.append((0.0, y))
    if half:
        for x in np.arange(0, R, h/2 if disk is None else h/8):
            points.append((x, 0.0))
    P = np.unique(np.round(np.array(points), 13), axis=0)
    rho = np.hypot(P[:, 0], P[:, 1])
    keep = (P[:, 0] >= 0) & (rho <= R*(1 + 1e-12)) & ((P[:, 1] >= 0) if half else True)
    keep &= (rho > R - h/3) | (rho < R - h/3) & (rho <= R*(1 + 1e-12))
    keep &= ~(np.abs(rho - R) < h/3) | (np.abs(rho - R) < 1e-12*R)
    for zc, radius in spheres:
        d = np.hypot(P[:, 0], P[:, 1] - zc)
        keep &= (np.abs(d - radius) < 1e-12) | (d > radius + h/4)
    P = P[keep]
    tri = Delaunay(P).simplices
    centroid = P[tri].mean(axis=1)
    inside = np.ones(len(tri), dtype=bool)
    for zc, radius in spheres:
        inside &= np.hypot(centroid[:, 0], centroid[:, 1] - zc) > radius
    u1, u2 = P[tri[:, 1]] - P[tri[:, 0]], P[tri[:, 2]] - P[tri[:, 0]]
    inside &= 0.5*np.abs(u1[:, 0]*u2[:, 1] - u1[:, 1]*u2[:, 0]) > 1e-12*h*h
    tri = tri[inside]
    used = np.unique(tri)
    remap = np.full(len(P), -1)
    remap[used] = np.arange(len(used))
    P, tri = P[used], remap[tri]
    sides = np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
    sides, counts = np.unique(sides, axis=0, return_counts=True)
    exterior = sides[counts == 1]
    outer = exterior[np.all(np.abs(np.hypot(P[exterior, 0], P[exterior, 1]) - R) < 1e-9*R, axis=1)]
    boundary = {f"sphere{k}": np.flatnonzero(np.abs(np.hypot(P[:, 0], P[:, 1] - zc) - radius) < 1e-9)
                for k, (zc, radius) in enumerate(spheres)}
    boundary["plane"] = np.flatnonzero(P[:, 1] == 0) if half else np.array([], dtype=int)
    if disk is not None:
        boundary["disk"] = np.flatnonzero((P[:, 1] == 0) & (P[:, 0] <= disk*(1 + 1e-12)))
    return Mesh(P, tri, boundary, {"outer": outer})


def _orders(errors):
    return [np.log2(e0/e1) for e0, e1 in zip(errors, errors[1:])]


def _sphere_charge(mesh, eps_r=1.0, **kwargs):
    return solve_electrostatics(mesh, relative_permittivity=eps_r, coordinate_system=AXI, open_boundary="right",
                                conductors={"sphere": (mesh.boundary["left"], 1.0)}, **kwargs)


# -- closed forms -------------------------------------------------------------------------------------

def test_isolated_sphere_converges_at_second_order_for_any_boundary_radius():
    a, eps_r = 1.0, 2.0
    exact = 4*np.pi*epsilon_0*eps_r*a
    for R in (1.5, 2.0, 4.0):
        errors = []
        for n in (4, 8, 16):
            result = _sphere_charge(_shell_mesh(a, R, int(n*(R - a)/0.5)), eps_r)
            errors.append(abs(result.charge["sphere"]/exact - 1))
            assert abs(2*result.stored_energy/exact - 1 - (result.charge["sphere"]/exact - 1)) < 1e-12
            assert abs(result.charge["sphere"] + result.charge["infinity"]) < 1e-10*exact
        assert min(_orders(errors)) > 1.9 and errors[-1] < 5e-4, (R, errors)


def test_off_centre_sphere_is_independent_of_the_boundary_radius():
    """A sphere off the boundary's centre has every multipole outside: a local (Robin) condition
    errs by 2e-2 at R = 2.5 a here, the DtN map leaves only the discretisation error."""
    a, d, h = 1.0, 0.8, 0.1
    exact = 4*np.pi*epsilon_0*a
    errors = []
    for R in (2.5, 3.5, 6.0):
        mesh = _delaunay_mesh(R, h, spheres=[(d, a)])
        result = solve_electrostatics(mesh, relative_permittivity=1.0, conductors={"s": (mesh.boundary["sphere0"], 1.0)},
                                      coordinate_system=AXI, open_boundary="outer")
        errors.append(result.charge["s"]/exact - 1)
    assert max(abs(e) for e in errors) < 2e-3 and max(errors) - min(errors) < 1e-3, errors


def test_hemisphere_with_an_insulated_plane_gives_the_even_half():
    a = 1.0
    exact = 4*np.pi*epsilon_0*a
    errors = []
    for n in (4, 8, 16):
        mesh = _shell_mesh(a, 2.0, 2*n, theta_end=np.pi/2)
        errors.append(abs(2*_sphere_charge(mesh).charge["sphere"]/exact - 1))   # the mirror half
    assert min(_orders(errors)) > 1.9 and errors[-1] < 1e-4, errors


def test_sphere_above_a_grounded_plane_matches_the_image_series():
    a, height = 1.0, 1.5
    alpha = np.arccosh(height/a)
    exact = 4*np.pi*epsilon_0*a*np.sinh(alpha)*sum(1/np.sinh(n*alpha) for n in range(1, 400))
    results = []
    for R, h in ((3.0, 0.1), (5.0, 0.1), (3.0, 0.05)):
        mesh = _delaunay_mesh(R, h, half=True, spheres=[(height, a)])
        result = solve_electrostatics(mesh, relative_permittivity=1.0, coordinate_system=AXI, open_boundary="outer",
                                      conductors={"s": (mesh.boundary["sphere0"], 1.0)}, ground=mesh.boundary["plane"])
        results.append(result.charge["s"]/exact - 1)
        total = result.charge["s"] + result.charge["ground"] + result.charge["infinity"]
        assert abs(total) < 1e-10*exact
    assert abs(results[0] - results[1]) < 1e-3 and abs(results[2]) < 2e-3 and abs(results[2]) < abs(results[0]), \
        results


def test_isolated_disk_converges_to_eight_eps_a():
    a = 1.0
    exact = 8*epsilon_0*a
    errors = []
    for h in (0.2, 0.1, 0.05):
        mesh = _delaunay_mesh(2.0, h, half=True, disk=a)
        result = solve_electrostatics(mesh, relative_permittivity=1.0, coordinate_system=AXI, open_boundary="outer",
                                      conductors={"disk": (mesh.boundary["disk"], 1.0)})
        errors.append(abs(2*result.charge["disk"]/exact - 1))                 # both faces: the mirror half
    assert errors[0] > errors[1] > errors[2] and errors[-1] < 6e-3, errors


def test_capacitance_matrix_of_two_spheres_in_open_space():
    a, R, h = 0.5, 3.0, 0.1
    mesh = _delaunay_mesh(R, h, spheres=[(-1.0, a), (1.0, a)])
    conductors = {"lower": mesh.boundary["sphere0"], "upper": mesh.boundary["sphere1"]}
    C = capacitance_matrix(mesh, relative_permittivity=3.0, conductors=conductors, coordinate_system=AXI,
                           open_boundary="outer")
    assert np.array_equal(C, C.T) and np.all(np.linalg.eigvalsh(C) > 0)
    assert abs(C[0, 0]/C[1, 1] - 1) < 2e-3 and C[0, 1] < 0                        # mirror pair, mutual < 0
    single = 4*np.pi*epsilon_0*3.0*a
    assert single < C[0, 0] < 1.2*single                                          # a neighbour raises self C
    assert C.sum() > 0                                                            # the pair holds charge to infinity


def test_jax_permittivity_carries_the_derivative():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    mesh = _shell_mesh(1.0, 2.0, 4)

    def c(eps):
        return capacitance_matrix(mesh, relative_permittivity=eps, conductors={"s": mesh.boundary["left"]},
                                  coordinate_system=AXI, open_boundary="right")[0, 0]

    value, slope = jax.value_and_grad(c)(jax.numpy.asarray(3.0))
    assert abs(float(slope)*3.0/float(value) - 1) < 1e-12


# -- unchanged paths and refusals ---------------------------------------------------------------------

def test_without_open_boundary_nothing_changes():
    mesh = _shell_mesh(1.0, 2.0, 4)
    kwargs = dict(relative_permittivity=2.0, conductors={"s": (mesh.boundary["left"], 1.0)},
                  ground=mesh.boundary["right"])
    for system in ("cartesian", AXI):
        plain = solve_electrostatics(mesh, coordinate_system=system, **kwargs)
        none = solve_electrostatics(mesh, coordinate_system=system, open_boundary=None, **kwargs)
        assert np.array_equal(plain.electric_potential, none.electric_potential)
        assert "infinity" not in (plain.charge if system == AXI else plain.charge_per_depth)


def test_refusals():
    mesh = _shell_mesh(1.0, 2.0, 3)
    sphere = mesh.boundary["left"]
    call = dict(relative_permittivity=1.0, conductors={"s": (sphere, 1.0)})
    with pytest.raises(ValueError, match="needs coordinate_system='axisymmetric'"):
        solve_electrostatics(mesh, open_boundary="right", **call)
    with pytest.raises(ValueError, match="is not a tag of mesh.boundary_edges"):
        solve_electrostatics(mesh, coordinate_system=AXI, open_boundary="nowhere", **call)
    with pytest.raises(ValueError, match="must lie on one circle centred on the axis"):
        solve_electrostatics(mesh, coordinate_system=AXI, open_boundary="top", **call)
    with pytest.raises(ValueError, match="must not be held at a potential"):
        solve_electrostatics(mesh, coordinate_system=AXI, open_boundary="right", ground=mesh.boundary["right"], **call)
    with pytest.raises(ValueError, match="rename that conductor"):
        solve_electrostatics(mesh, coordinate_system=AXI, open_boundary="right", relative_permittivity=1.0,
                             conductors={"infinity": (sphere, 1.0)})
    with pytest.raises(ValueError, match="must be homogeneous"):
        values = np.where(mesh.nodes[mesh.triangles, 1].mean(axis=1) > 0, 1.0, 2.0)
        from galerkin import ElementPermittivity
        solve_electrostatics(mesh, coordinate_system=AXI, open_boundary="right",
                             relative_permittivity=ElementPermittivity(mesh, values), conductors={"s": (sphere, 1.0)})
    quarter = _shell_mesh(1.0, 2.0, 3, theta_end=np.pi/2)
    rim = [int(np.flatnonzero((quarter.nodes[:, 1] == 0) & (quarter.nodes[:, 0] == 2.0))[0])]
    with pytest.raises(ValueError, match="must be free .* or at 0 V"):
        solve_electrostatics(quarter, coordinate_system=AXI, open_boundary="right", relative_permittivity=1.0,
                             conductors={"s": (quarter.boundary["left"], 1.0), "rim": (rim, 1.0)})
    with pytest.raises(ValueError, match="needs ground node ids"):
        capacitance_matrix(mesh, relative_permittivity=1.0, conductors={"s": sphere}, coordinate_system=AXI)
