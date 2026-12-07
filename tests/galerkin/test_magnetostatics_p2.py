# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quadratic (P2) magnetostatics against its pre-registration (openphysics-lab, the P2 notes): Q1 the uniform-field patch, Q2 the layered slab (exact in P2), Q3/Q4 the
planar and axisymmetric manufactured solutions and Q5 the long solenoid (orders 4 in energy, 3 in L2,
2 in H1), Q6 the coax with circular interfaces (reported only: the polygonal interface limits it), the
two inductance routes and the refusals.
"""
import json
import warnings

import numpy as np
import pytest
from numpy.polynomial.legendre import leggauss
from scipy.constants import mu_0
from scipy.integrate import dblquad, quad

from galerkin import _electrostatics_p2 as p2
from galerkin import _magnetostatics_p2 as mp2
from galerkin import magnetostatics as ms
from galerkin.mesh import Mesh, disk_mesh, rectangle_mesh
from galerkin.magnetostatics import FrohlichBH, inductance_matrix, solve_magnetostatics
from refsol import magnetostatics as ref

from test_magnetostatics_solver import grid, orders

NU = 1/mu_0
MM = 1e-3
SIDES = ("left", "right", "bottom", "top")


def _rule(n=8):
    x, w = leggauss(n)
    s, ws = (x + 1)/2, w/2
    points = np.array([(1 - si, si*(1 - ti), si*ti) for si in s for ti in s])
    weights = np.array([wi*wt*si for si, wi in zip(s, ws) for ti, wt in zip(s, ws)])
    return points, weights


_BARY, _WEIGHTS = _rule()


def _point(mesh, axisymmetric=False, **kwargs):
    defaults = dict(relative_permeability=1.0, conductors=None, current_density=None,
                    prescribed_magnetic_vector_potential=None, reference_magnetic_vector_potential=None)
    defaults.update(kwargs)
    return ms._operating_point(mesh, defaults["relative_permeability"], defaults["conductors"],
                               defaults["current_density"], defaults["prescribed_magnetic_vector_potential"],
                               defaults["reference_magnetic_vector_potential"],
                               "axisymmetric" if axisymmetric else "cartesian", None, 50, element_order=2)


def p2_norms(mesh, space, A, exact, gradient, axisymmetric=False):
    """L2 error of the P2 field and its H1 seminorm error (dV = 2 pi r dA axisymmetric), 64-point rule."""
    p = mesh.nodes[mesh.triangles]
    d1, d2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    det = np.abs(d1[:, 0]*d2[:, 1] - d1[:, 1]*d2[:, 0])
    phi = p2._basis(_BARY)
    G = p2._basis_gradients(p2._geometry(mesh)[0], _BARY)
    local = A[space.cells]
    l2 = h1 = 0.0
    for q, w in enumerate(_WEIGHTS):
        x = np.einsum("a,tad->td", _BARY[q], p)
        weight = w*det*(2*np.pi*x[:, 0] if axisymmetric else 1.0)
        l2 += np.sum(weight*(local@phi[q] - exact(x[:, 0], x[:, 1]))**2)
        g = np.einsum("ti,tid->td", local, G[:, q])
        gx, gy = gradient(x[:, 0], x[:, 1])
        h1 += np.sum(weight*((g[:, 0] - gx)**2 + (g[:, 1] - gy)**2))
    return np.sqrt(l2), np.sqrt(h1)


def check_p2_criterion(energies, reference, l2, h1, finest):
    """The P2 convergence criterion: finest relative energy error <= ``finest``, last two orders >= 3.6
    (energy), >= 2.7 (L2), >= 1.8 (H1); the order-4 Richardson value within 1e-7 (Q3, Q4)."""
    error = np.abs(np.asarray(energies) - reference)/abs(reference)
    assert error[-1] <= finest, error
    assert np.all(orders(error)[-2:] >= 3.6), orders(error)
    assert np.all(orders(l2)[-2:] >= 2.7), orders(l2)
    assert np.all(orders(h1)[-2:] >= 1.8), orders(h1)
    return energies[-1] + (energies[-1] - energies[-2])/15


# -- Q1, Q2: exact cases ---------------------------------------------------------------------------

def test_q1_uniform_field_patch_is_exact():
    mesh = grid(np.linspace(0, 1, 9), np.linspace(0, 1, 9))
    nodes = mesh.nodes.copy()
    inner = (nodes[:, 0] > 0) & (nodes[:, 0] < 1) & (nodes[:, 1] > 0) & (nodes[:, 1] < 1)
    nodes[inner] += np.random.default_rng(0).uniform(-0.03, 0.03, (inner.sum(), 2))
    mesh = Mesh(nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges)
    result = solve_magnetostatics(mesh, relative_permeability=1.0, coordinate_system="axisymmetric", element_order=2,
                                  prescribed_magnetic_vector_potential={t: (lambda r, z: r/2)
                                                                        for t in ("right", "bottom", "top")})
    assert np.max(np.abs(result.magnetic_vector_potential - nodes[:, 0]/2))/0.5 <= 1e-10
    assert np.max(np.abs(result.magnetic_flux_density - [0.0, 1.0])) <= 1e-10


def test_q2_layered_slab_is_exact():
    J = 1e6
    layers = dict(position=(0.0, MM, 2*MM), relative_permeability=(1.0, 100.0), current_density=J)
    mesh = grid(np.linspace(0, 2*MM, 9), np.linspace(0, MM, 5), lambda x, y: (x > MM).astype(int), ["air", "iron"])
    point = _point(mesh, relative_permeability={"air": 1.0, "iron": 100.0}, current_density=J,
                   prescribed_magnetic_vector_potential={"left": 0.0})
    dofs = np.concatenate([mesh.nodes, mesh.nodes[point.system.space.edges].mean(axis=1)])
    exact = ref.layered_slab_fields(dofs, **layers).magnetic_vector_potential
    assert np.max(np.abs(point.A - exact)) <= 1e-10*np.max(np.abs(exact))
    reference = ref.layered_slab_energy_per_depth(**layers, length=MM)
    assert point.result.magnetic_energy_per_depth == pytest.approx(reference, rel=1e-10, abs=0)


# -- Q3, Q4: manufactured --------------------------------------------------------------------------

def test_q3_planar_manufactured_converges_at_order_4():
    s, c, p = np.sin, np.cos, np.pi
    energies, l2, h1 = [], [], []
    for n in (4, 8, 16, 32):
        mesh = grid(np.linspace(0, 1, n + 1), np.linspace(0, 1, n + 1))
        point = _point(mesh, current_density=lambda x, y: 2*p*p*NU*s(p*x)*s(p*y),
                       prescribed_magnetic_vector_potential={t: 0.0 for t in SIDES})
        energies.append(point.result.magnetic_energy_per_depth)
        e = p2_norms(mesh, point.system.space, point.A, lambda x, y: s(p*x)*s(p*y),
                     lambda x, y: (p*c(p*x)*s(p*y), p*s(p*x)*c(p*y)))
        l2.append(e[0])
        h1.append(e[1])
    reference = NU*p*p/4
    richardson = check_p2_criterion(energies, reference, l2, h1, 1e-6)
    assert abs(richardson - reference)/reference <= 1e-7


def test_q4_axisymmetric_manufactured_converges_at_order_4():
    s, c, p = np.sin, np.cos, np.pi
    reference = ref.axisymmetric_sine_energy()
    energies, l2, h1 = [], [], []
    for n in (4, 8, 16, 32):
        mesh = grid(np.linspace(0, 1, n + 1), np.linspace(0, 1, n + 1))
        point = _point(mesh, axisymmetric=True, current_density=lambda r, z: NU*(3 + p*p*r*(1 - r))*s(p*z),
                       prescribed_magnetic_vector_potential={t: 0.0 for t in ("right", "bottom", "top")})
        energies.append(point.result.magnetic_energy)
        e = p2_norms(mesh, point.system.space, point.A, lambda r, z: r*(1 - r)*s(p*z),
                     lambda r, z: ((1 - 2*r)*s(p*z), p*r*(1 - r)*c(p*z)), axisymmetric=True)
        l2.append(e[0])
        h1.append(e[1])
    richardson = check_p2_criterion(energies, reference, l2, h1, 1e-6)
    assert abs(richardson - reference)/reference <= 1e-7


# -- Q5: the long solenoid -------------------------------------------------------------------------

@pytest.mark.parametrize("core", [1.0, 1000.0])
def test_q5_solenoid_converges_at_order_4(core):
    a, b, height, J = 2*MM, 3*MM, 2*MM, 1e6
    reference = ref.solenoid_energy(position=(a, b), current_density=J, length=height, relative_permeability=core)

    def fields(r, z):
        return ref.solenoid_fields(np.column_stack([r, z]), position=(a, b), current_density=J,
                                   relative_permeability=core)

    def exact(r, z):
        return fields(r, z).magnetic_vector_potential

    def gradient(r, z):
        f = fields(r, z)
        return f.magnetic_flux_density[:, 1] - f.magnetic_vector_potential/r, -f.magnetic_flux_density[:, 0]
    energies, l2, h1 = [], [], []
    for k in (1, 2, 4, 8):
        mesh = grid(np.linspace(0, 6*MM, 12*k + 1), np.linspace(0, height, 2*k + 1),
                    lambda r, z: np.where(r < a, 0, np.where(r < b, 1, 2)), ["core", "coil", "air"])
        point = _point(mesh, axisymmetric=True, relative_permeability={"core": core, "coil": 1.0, "air": 1.0},
                       conductors={"coil": ("coil", J*(b - a)*height)})
        energies.append(point.result.magnetic_energy)
        e = p2_norms(mesh, point.system.space, point.A, exact, gradient, axisymmetric=True)
        l2.append(e[0])
        h1.append(e[1])
    check_p2_criterion(energies, reference, l2, h1, 1e-5)


# -- Q6: coax, reported ----------------------------------------------------------------------------

@pytest.mark.parametrize("core", [1.0, 50.0])
def test_q6_coax_is_reported(core, record_property):
    a, b = MM, 3*MM
    reference = ref.coax_inductance_per_depth(position=(a, b), relative_permeability=(core, 1.0))
    errors = {1: [], 2: []}
    for k in (1, 2, 4, 8):
        mesh = disk_mesh([a, b], [2*k, 4*k], 32*k, ["core", "gap"])
        for order in (1, 2):
            L = inductance_matrix(mesh, relative_permeability={"core": core, "gap": 1.0}, conductors={"c": "core"},
                                  prescribed_magnetic_vector_potential={"outer": 0.0}, element_order=order,
                                  curved_edges={"outer": ((0.0, 0.0), b)} if order == 2 else None)
            errors[order].append(abs(L[0, 0] - reference)/reference)
    # the polygonal interface r = a limits both orders to about 2; P2 is still the more accurate
    assert all(e2 < e1 for e1, e2 in zip(errors[1], errors[2]))
    record_property(f"p2_coax_core_{core:g}", json.dumps(dict(
        P1=errors[1], P2=errors[2], P1_orders=orders(errors[1]).tolist(), P2_orders=orders(errors[2]).tolist())))


# -- the 1/r block, the routes, refusals -----------------------------------------------------------

def test_p2_inverse_radius_block_matches_nested_quadrature():
    triangles = [[[0.2, 0.1], [0.9, 0.3], [0.4, 0.8]], [[0.001, 0.0], [1.0, 0.0], [0.5, 0.3]],
                 [[0.0, 0.0], [0.5, 0.1], [0.3, 0.7]], [[0.0, 0.0], [0.01, 0.0], [1.0, 0.3]],
                 [[0.0, 0.0], [0.4, 0.5], [0.0, 1.0]], [[0.5, 0.2], [0.0, 0.4], [0.9, 1.0]]]
    for p in triangles:
        p = np.array(p, float)
        if (p[1, 0] - p[0, 0])*(p[2, 1] - p[0, 1]) - (p[2, 0] - p[0, 0])*(p[1, 1] - p[0, 1]) < 0:
            p = p[[0, 2, 1]]
        block = mp2.inverse_radius_mass(p, np.array([[0, 1, 2]]))[0]
        det = abs((p[1, 0] - p[0, 0])*(p[2, 1] - p[0, 1]) - (p[2, 0] - p[0, 0])*(p[1, 1] - p[0, 1]))
        on = p[:, 0] == 0
        axis = np.concatenate([on, [on[i] & on[j] for i, j in p2._LOCAL_EDGES]])
        v = int(np.argmin(p[:, 0]))
        for i in range(6):
            for j in range(i, 6):
                if axis[i] or axis[j]:
                    assert block[i, j] == 0
                    continue

                def inner(t):
                    def f(s):
                        lam = np.zeros(3)
                        lam[v], lam[(v + 1) % 3], lam[(v + 2) % 3] = 1 - s, s*(1 - t), s*t
                        phi = mp2._basis_at(lam)
                        return phi[i]*phi[j]*s/(lam@p[:, 0])*det
                    return quad(f, 0, 1, epsabs=0, epsrel=2e-14, limit=200)[0]
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    expected = quad(inner, 0, 1, epsabs=0, epsrel=2e-14, limit=200)[0]
                assert abs(block[i, j] - expected) <= 1e-13*np.max(np.abs(block)), (p, i, j)


@pytest.mark.parametrize("axisymmetric", [False, True])
def test_p2_inductance_routes_agree_symmetric_psd(axisymmetric):
    def region(x, y):
        one = (np.abs(x - 3*MM) < 0.5*MM) & (np.abs(y) < 0.5*MM)
        two = (np.abs(x - 6*MM) < 1*MM) & (np.abs(y - 2*MM) < 1*MM)
        return np.where(one, 1, np.where(two, 2, 0))
    mesh = grid(np.linspace(0, 10*MM, 21), np.linspace(-5*MM, 5*MM, 21), region, ["air", "one", "two"])
    walls = ("right", "bottom", "top") if axisymmetric else SIDES
    kwargs = ("axisymmetric" if axisymmetric else "cartesian", 2, None)
    flux, energy = ms._routes(mesh, 1.0, {"one": "one", "two": "two"}, {t: 0.0 for t in walls}, *kwargs)
    scale = np.max(np.abs(flux))
    assert np.max(np.abs(energy - flux)) <= 1e-10*scale
    assert np.max(np.abs(flux - flux.T)) <= 1e-12*scale
    L = inductance_matrix(mesh, relative_permeability=1.0, conductors={"one": "one", "two": "two"},
                          prescribed_magnetic_vector_potential={t: 0.0 for t in walls},
                          coordinate_system=kwargs[0], element_order=2)
    assert np.all(np.linalg.eigvalsh(L) >= 0)


def test_p2_refusals():
    mesh = rectangle_mesh(1.0, 1.0, 4, 4)
    common = dict(relative_permeability=1.0, current_density=1.0, prescribed_magnetic_vector_potential={"right": 0.0})
    for order in (0, 3, True, 1.5):
        with pytest.raises(ValueError, match="element_order"):
            solve_magnetostatics(mesh, element_order=order, **common)
    with pytest.raises(ValueError, match="curved_edges needs element_order=2"):
        solve_magnetostatics(mesh, curved_edges={"right": ((0.0, 0.0), 1.0)}, **common)
    regions = grid(np.linspace(0, 1, 5), np.linspace(0, 1, 5), lambda x, y: (x > 0.5).astype(int), ["air", "iron"])
    # P2 takes magnetic_material since the nonlinear P2 slice (test_magnetostatics_p2_nonlinear.py): it solves
    result = solve_magnetostatics(regions, relative_permeability={"air": 1.0}, element_order=2,
                                  magnetic_material={"iron": FrohlichBH(initial_relative_permeability=100.0,
                                                                        saturation_flux_density=1.6)},
                                  current_density=1.0, prescribed_magnetic_vector_potential={"right": 0.0})
    assert len(result.history) >= 1
    with pytest.raises(ValueError, match="only on the symmetry axis"):
        solve_magnetostatics(mesh, relative_permeability=1.0, current_density=1.0, coordinate_system="axisymmetric",
                             element_order=2, prescribed_magnetic_vector_potential={"left": 0.0})


def test_a_conductor_on_curved_triangles_carries_its_current():
    """A conductor whose triangles have curved edges carries exactly its current: its uniform density is the
    current over the curved area (the polygonal area made it larger by the area ratio)."""
    a, b = 1e-3, 3e-3
    for k in (1, 2, 4):
        mesh = disk_mesh([a, b], [2*k, 4*k], 32*k, ["core", "gap"])
        tri = np.asarray(mesh.triangles)
        edges = np.unique(np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1), axis=0)
        on = np.abs(np.hypot(*np.asarray(mesh.nodes).T) - a) <= 1e-12*a
        mesh = Mesh(mesh.nodes, mesh.triangles, mesh.boundary,
                    {**mesh.boundary_edges, "interface": edges[on[edges[:, 0]] & on[edges[:, 1]]]},
                    mesh.regions, mesh.region_names)
        point = ms._operating_point(mesh, {"core": 1.0, "gap": 1.0}, {"core": ("core", 2.0)}, None,
                                    {"outer": 0.0}, None, "cartesian", None, 50, element_order=2,
                                    curved_edges={"outer": ((0.0, 0.0), b), "interface": ((0.0, 0.0), a)})
        assert point.unit_loads["core"].sum() == pytest.approx(1.0, rel=1e-12, abs=0)      # 1 A of unit load
