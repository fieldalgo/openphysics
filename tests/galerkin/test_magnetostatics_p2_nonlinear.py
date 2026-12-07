# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quadratic (P2) magnetostatics with nonlinear B-H materials against its pre-registration.

Registered before the results (openphysics-lab notes/magnetostatics-p2-nonlinear-2026-12-07/registration.md
with its addenda): the correction ``sum W_q [w(|B_q|) - nu0 |B_q|^2/2]`` at Dunavant's degree-4 points with
the exact tangent. Material FrohlichBH(mu_i = 1000, B_s = 1.6 T) at the P1 levels (deep 2 B_s, light 0.5
B_s). Gates here:
- Q1 linear limit: a linear BHCurve equals linear P2 (A, energy, flux linkage) to 1e-12, at most one iterate;
- Q2 manufactured (P1 N4 planar n = 16..128, N5 axisymmetric n = 8..64): last two orders A L2 >= 2.8, H1
  seminorm >= 1.8, energy >= 3.5; the finest H1 error at most 1/10 of P1's at the same n (source by the P2
  callback rule, norms by p2_norms' 64-point rule over every P2 dof);
- Q3 closed forms on the P1 meshes and levels (N1 slab k = 0..3; N2 coax k = 1, 2, 4, 8 with the outer circle
  and the interface r = a curved; N3 solenoid deep k = 1..8, light 2..16): last two orders of energy (and
  flux linkage) >= 3.5 and the finest error at most the published P1 finest error / 100; a series whose
  adjacent errors change sign is judged by its finest value only;
- Q4 identities (C2(ii) plate, planar; N3 deep): W + W' = int B.H <= 1e-10; |int B.H - sum I Lambda| <=
  |A^T r| + 1e-12 |sum I Lambda| with |A^T r| / |A^T f| recorded; dW'/dI = Lambda (central, h = 1e-4 I) <=
  1e-6; incremental inductance symmetric <= 1e-12, eigenvalues >= 0, against dLambda/dI <= 1e-7;
- Q5 Newton: the assembled tangent against central differences of the residual <= 1e-7; at most 30 iterates,
  the last two residuals' ratio <= 1e-2.
Q6 (an independent same-discretization record) and Q7 (P1 nonlinear and P2 linear bit for bit) are judged
elsewhere: the consumer file and the commit that adds this file.

Recorded misses (asserted as registered in ``test_magnetostatics_p2_nonlinear_misses.py``, out of the gate
batch; here the rest of each gate is asserted): the axisymmetric Q2 energy order (2.77 and 3.92 over the last
two steps); Newton at the light level (N1 and N3: the residual reaches about 2e-16 one iterate before the
correction criterion, so the last two residuals are both at that floor and their ratio is about 1; N2: the
line search finds no decrease at iteration 10, near that floor), so check_newton and N2 light's values are
not asserted here; the planar Q5 tangent check at the registered step h = 1e-6 (1.1e-7 against 1e-7; after
the results the difference was seen to fall as h^2, 9.4e-10 at h = 1e-7, a diagnostic).
"""
import json

import numpy as np
import pytest
from scipy.constants import mu_0
from scipy.integrate import quad

from galerkin import magnetostatics as ms
from galerkin.mesh import Mesh, disk_mesh
from galerkin.magnetostatics import BHCurve, incremental_inductance_matrix, solve_magnetostatics

from test_magnetostatics_nonlinear_solver import (DEEP, IRON, LIGHT, _curl_of_h, _graded_slab, _solenoid,
                                                   _square_energy, _two_wires_over_a_plate, check_newton,
                                                   coenergy_density, energy_density, field_at, flux_density)
from test_magnetostatics_p2 import p2_norms
from test_magnetostatics_solver import grid, norms, orders

MM = 1e-3
#: the registered gate parts that miss (see the docstring); asserted in the misses file
NEWTON_FLOOR_MISSES = {("n1", LIGHT), ("n3", LIGHT)}
SIDES = ("left", "right", "bottom", "top")
#: the published P1 finest relative errors of the same meshes (docs, Nonlinear validation)
P1_FINEST = {("n1", DEEP, "energy"): 2.2e-5, ("n1", LIGHT, "energy"): 1.5e-5,
             ("n2", DEEP, "energy"): 2.7e-4, ("n2", DEEP, "linkage"): 1.6e-4,
             ("n2", LIGHT, "energy"): 8.1e-5, ("n2", LIGHT, "linkage"): 1.0e-4,
             ("n3", DEEP, "energy"): 1.4e-4, ("n3", DEEP, "linkage"): 7.1e-5,
             ("n3", LIGHT, "energy"): 1.1e-6, ("n3", LIGHT, "linkage"): 1.8e-3}


def point(mesh, kwargs, conductors=None, current_density=None, order=2, curved=None, **over):
    args = dict(kwargs, **over)
    return ms._operating_point(mesh, args.get("relative_permeability"), conductors, current_density,
                               args.get("prescribed_magnetic_vector_potential"), None,
                               args.get("coordinate_system", "cartesian"), args.get("magnetic_material"), 50,
                               element_order=order, curved_edges=curved)


def check_q3(values, reference, key, record_property):
    """Q3: last two orders >= 3.5 and finest <= P1 finest / 100; adjacent sign changes: finest only."""
    signed = (np.asarray(values) - reference)/abs(reference)
    errors = np.abs(signed)
    record_property("_".join(map(str, key)), json.dumps(dict(errors=errors.tolist(), orders=orders(errors).tolist())))
    assert errors[-1] <= P1_FINEST[key]/100, (key, errors)
    if np.all(np.sign(signed[1:]) == np.sign(signed[:-1])):
        assert np.all(orders(errors)[-2:] >= 3.5), (key, orders(errors))


# -- Q1: the linear limit -------------------------------------------------------------------------

LINE = BHCurve(magnetic_flux_density=[0.0, 50.0, 100.0], magnetic_field=[0.0, 50.0/(mu_0*1000.0), 100.0/(mu_0*1000.0)])


def test_q1_a_linear_curve_equals_linear_p2_planar():
    mesh, kwargs = _two_wires_over_a_plate(1)
    conductors = {"left": ("left", 5500.0), "right": ("right", 5500.0)}
    nonlinear = solve_magnetostatics(mesh, conductors=conductors, element_order=2,
                                     **dict(kwargs, magnetic_material={"plate": LINE}))
    linear = solve_magnetostatics(mesh, conductors=conductors, element_order=2,
                                  **dict(kwargs, magnetic_material=None,
                                         relative_permeability={**kwargs["relative_permeability"], "plate": 1000.0}))
    assert len(nonlinear.history) <= 1
    A, B = np.asarray(nonlinear.magnetic_vector_potential), np.asarray(linear.magnetic_vector_potential)
    assert np.max(np.abs(A - B)) <= 1e-12*np.max(np.abs(B))
    assert nonlinear.magnetic_energy_per_depth == pytest.approx(linear.magnetic_energy_per_depth, rel=1e-12, abs=0)
    for name in conductors:
        assert nonlinear.flux_linkage_per_depth[name] == pytest.approx(linear.flux_linkage_per_depth[name],
                                                                       rel=1e-12, abs=0)


def test_q1_a_linear_curve_equals_linear_p2_axisymmetric():
    mesh, kwargs = _solenoid(2, LINE)
    conductors = {"coil": ("coil", 10.0)}
    nonlinear = solve_magnetostatics(mesh, conductors=conductors, element_order=2, **kwargs)
    linear = solve_magnetostatics(mesh, conductors=conductors, element_order=2,
                                  **dict(kwargs, magnetic_material=None,
                                         relative_permeability={**kwargs["relative_permeability"], "core": 1000.0}))
    assert len(nonlinear.history) <= 1
    A, B = np.asarray(nonlinear.magnetic_vector_potential), np.asarray(linear.magnetic_vector_potential)
    assert np.max(np.abs(A - B)) <= 1e-12*np.max(np.abs(B))
    assert nonlinear.magnetic_energy == pytest.approx(linear.magnetic_energy, rel=1e-12, abs=0)
    assert nonlinear.flux_linkage["coil"] == pytest.approx(linear.flux_linkage["coil"], rel=1e-12, abs=0)


# -- Q2: manufactured -----------------------------------------------------------------------------

def _q2(axisymmetric):
    s, c, p = np.sin, np.cos, np.pi
    if axisymmetric:
        A0 = 1.5*1.6/2
        B1 = lambda r, z: -A0*p*r*(1 - r)*c(p*z)                                       # noqa: E731
        B2 = lambda r, z: A0*(2 - 3*r)*s(p*z)                                          # noqa: E731

        def J(r, z):
            return -_curl_of_h(B1(r, z), B2(r, z), (-A0*p*(1 - 2*r)*c(p*z), A0*p*p*r*(1 - r)*s(p*z)),
                               (-3*A0*s(p*z), A0*p*(2 - 3*r)*c(p*z)))
        exact = lambda r, z: A0*r*(1 - r)*s(p*z)                                       # noqa: E731
        gradient = lambda r, z: (A0*(1 - 2*r)*s(p*z), A0*p*r*(1 - r)*c(p*z))          # noqa: E731
        return J, exact, gradient, _square_energy(B1, B2, axisymmetric=True), (8, 16, 32, 64), ("right", "bottom", "top")
    A0 = 1.5*1.6/np.pi
    B1 = lambda x, y: A0*p*s(p*x)*c(p*y)                                               # noqa: E731
    B2 = lambda x, y: -A0*p*c(p*x)*s(p*y)                                              # noqa: E731

    def J(x, y):
        return _curl_of_h(B1(x, y), B2(x, y), (A0*p*p*c(p*x)*c(p*y), -A0*p*p*s(p*x)*s(p*y)),
                          (A0*p*p*s(p*x)*s(p*y), -A0*p*p*c(p*x)*c(p*y)))
    exact = lambda x, y: A0*s(p*x)*s(p*y)                                              # noqa: E731
    gradient = lambda x, y: (A0*p*c(p*x)*s(p*y), A0*p*s(p*x)*c(p*y))                  # noqa: E731
    return J, exact, gradient, _square_energy(B1, B2), (16, 32, 64, 128), SIDES


@pytest.mark.slow
@pytest.mark.parametrize("axisymmetric", [False, True])
def test_q2_manufactured(axisymmetric, record_property):
    J, exact, gradient, reference, levels, held = _q2(axisymmetric)
    kwargs = dict(relative_permeability=1.0, magnetic_material={"iron": IRON},
                  prescribed_magnetic_vector_potential={t: 0.0 for t in held},
                  coordinate_system="axisymmetric" if axisymmetric else "cartesian")
    energies, l2, h1 = [], [], []
    for n in levels:
        mesh = grid(np.linspace(0, 1, n + 1), np.linspace(0, 1, n + 1), lambda x, y: np.zeros_like(x, dtype=int),
                    ["iron"])
        pt = point(mesh, kwargs, current_density=J)
        check_newton(pt.result.history)
        energies.append(pt.result.magnetic_energy if axisymmetric else pt.result.magnetic_energy_per_depth)
        e = p2_norms(mesh, pt.system.space, pt.A, exact, gradient, axisymmetric)
        l2.append(e[0])
        h1.append(e[1])
    p1 = point(mesh, kwargs, current_density=J, order=1)
    p1_h1 = norms(mesh, p1.A, exact, gradient, axisymmetric)[1]
    energy_errors = np.abs(np.asarray(energies) - reference)/reference
    record_property("q2", json.dumps(dict(energy=energy_errors.tolist(), l2=l2, h1=h1, p1_h1=p1_h1,
                                          orders=[orders(energy_errors).tolist(), orders(l2).tolist(),
                                                  orders(h1).tolist()],
                                          iterates=len(pt.result.history))))
    assert np.all(orders(l2)[-2:] >= 2.8) and np.all(orders(h1)[-2:] >= 1.8), (orders(l2), orders(h1))
    if not axisymmetric:                       # the axisymmetric energy order is a recorded miss
        assert np.all(orders(energy_errors)[-2:] >= 3.5), orders(energy_errors)
    assert h1[-1] <= p1_h1/10, (h1[-1], p1_h1)


# -- Q3: closed forms ------------------------------------------------------------------------------

@pytest.mark.parametrize("level", [DEEP, LIGHT])
def test_q3_n1_slab(level, record_property):
    J = field_at(level)/(1*MM)
    reference = 1*MM*(quad(lambda x: 0.5*mu_0*(J*(2*MM - x))**2, 0, MM, epsabs=0, epsrel=1e-13)[0]
                      + quad(lambda x: energy_density(flux_density(J*(2*MM - x))), MM, 2*MM,
                             epsabs=0, epsrel=1e-12, limit=200)[0])
    energies = []
    for k in range(4):
        result = solve_magnetostatics(_graded_slab(k), relative_permeability={"air": 1.0},
                                      magnetic_material={"iron": IRON}, current_density=J,
                                      prescribed_magnetic_vector_potential={"left": 0.0}, element_order=2)
        if ("n1", level) not in NEWTON_FLOOR_MISSES:
            check_newton(result.history)
        energies.append(result.magnetic_energy_per_depth)
    check_q3(energies, reference, ("n1", level, "energy"), record_property)


def _coax(k, a=1*MM, b=3*MM):
    """disk_mesh([a, b], [2k, 4k], 32k) with the interior edges on r = a tagged "interface"."""
    mesh = disk_mesh([a, b], [2*k, 4*k], 32*k, ["core", "iron"])
    tri = np.asarray(mesh.triangles)
    edges = np.unique(np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1), axis=0)
    radius = np.hypot(*np.asarray(mesh.nodes).T)
    on = np.abs(radius - a) <= 1e-12*a
    interface = edges[on[edges[:, 0]] & on[edges[:, 1]]]
    assert len(interface) == 32*k
    return Mesh(mesh.nodes, mesh.triangles, mesh.boundary, {**mesh.boundary_edges, "interface": interface},
                mesh.regions, mesh.region_names)


@pytest.mark.parametrize("level", [DEEP])          # LIGHT: the Newton line search fails (a recorded miss)
def test_q3_n2_coax_curved(level, record_property):
    a, b = 1*MM, 3*MM
    current = 2*np.pi*a*field_at(level)
    B = lambda r: flux_density(current/(2*np.pi*r))                                    # noqa: E731
    linkage = quad(B, a, b, epsabs=0, epsrel=1e-12)[0] + mu_0*current/(8*np.pi)
    energy = (mu_0*current**2/(16*np.pi)
              + quad(lambda r: energy_density(B(r))*2*np.pi*r, a, b, epsabs=0, epsrel=1e-11, limit=200)[0])
    curved = {"outer": ((0.0, 0.0), b), "interface": ((0.0, 0.0), a)}
    energies, linkages, straight = [], [], []
    for k in (1, 2, 4, 8):
        mesh = _coax(k)
        common = dict(relative_permeability={"core": 1.0}, magnetic_material={"iron": IRON},
                      conductors={"core": ("core", current)}, prescribed_magnetic_vector_potential={"outer": 0.0},
                      element_order=2)
        result = solve_magnetostatics(mesh, curved_edges=curved, **common)
        check_newton(result.history)
        energies.append(result.magnetic_energy_per_depth)
        linkages.append(result.flux_linkage_per_depth["core"])
        straight.append(solve_magnetostatics(mesh, **common).flux_linkage_per_depth["core"])
    record_property("n2_straight_linkage_errors", json.dumps((np.abs(np.asarray(straight) - linkage)/linkage).tolist()))
    check_q3(energies, energy, ("n2", level, "energy"), record_property)
    check_q3(linkages, linkage, ("n2", level, "linkage"), record_property)


@pytest.mark.parametrize("level, levels", [(DEEP, (1, 2, 4, 8)), (LIGHT, (2, 4, 8, 16))])
def test_q3_n3_solenoid(level, levels, record_property):
    a, b, height = 2*MM, 3*MM, 2*MM
    J = field_at(level)/(b - a)
    current = J*(b - a)*height
    core = flux_density(J*(b - a))
    energy = height*(np.pi*a*a*energy_density(core)
                     + quad(lambda r: 0.5*mu_0*(J*(b - r))**2*2*np.pi*r, a, b, epsabs=0, epsrel=1e-13)[0])
    flux = lambda r: np.pi*a*a*core + 2*np.pi*mu_0*J*(b*(r*r - a*a)/2 - (r**3 - a**3)/3)   # noqa: E731
    linkage = quad(flux, a, b, epsabs=0, epsrel=1e-12)[0]/(b - a)
    energies, linkages = [], []
    for k in levels:
        mesh, kwargs = _solenoid(k, IRON)
        result = solve_magnetostatics(mesh, conductors={"coil": ("coil", current)}, element_order=2, **kwargs)
        if ("n3", level) not in NEWTON_FLOOR_MISSES:
            check_newton(result.history)
        energies.append(result.magnetic_energy)
        linkages.append(result.flux_linkage["coil"])
    check_q3(energies, energy, ("n3", level, "energy"), record_property)
    check_q3(linkages, linkage, ("n3", level, "linkage"), record_property)


# -- Q4: identities, Q5: the tangent ---------------------------------------------------------------

def _plate():
    mesh, kwargs = _two_wires_over_a_plate(1)
    return mesh, kwargs, {"left": 5500.0, "right": 5500.0}, "_per_depth"


def _n3():
    mesh, kwargs = _solenoid(2, IRON)
    J = field_at(DEEP)/(1*MM)
    return mesh, kwargs, {"coil": J*MM*2*MM}, ""


CASES = {"planar": _plate, "axisymmetric": _n3}


@pytest.mark.parametrize("case", sorted(CASES))
def test_q4_identities(case, record_property):
    mesh, kwargs, currents, suffix = CASES[case]()

    def solve(which=None, step=0.0):
        return point(mesh, kwargs, conductors={n: (n, I + (step if n == which else 0.0)) for n, I in currents.items()})
    pt = solve()
    result, A = pt.result, pt.A
    W, Wc = getattr(result, "magnetic_energy" + suffix), getattr(result, "magnetic_coenergy" + suffix)
    work = float(A@(pt.system.K@A)) + pt.nonlinear.work(A, pt.state)                  # int B.H dV
    assert abs(W + Wc - work) <= 1e-10*abs(work)
    load = sum(currents[n]*pt.unit_loads[n] for n in currents)
    residual = pt.system.K@A + pt.nonlinear.force(A, pt.state) - load
    ilambda = float(A@load)
    stop = abs(float(A@residual))
    record_property(f"q4_{case}_ATr_over_ATf", stop/abs(ilambda))
    assert abs(work - ilambda) <= stop + 1e-12*abs(ilambda)
    linkage = getattr(result, "flux_linkage" + suffix)
    for name, current in currents.items():
        h = 1e-4*current
        up = getattr(solve(which=name, step=h).result, "magnetic_coenergy" + suffix)
        down = getattr(solve(which=name, step=-h).result, "magnetic_coenergy" + suffix)
        assert (up - down)/(2*h) == pytest.approx(linkage[name], rel=1e-6, abs=0)
    names = list(currents)
    L = incremental_inductance_matrix(mesh, conductors={n: (n, currents[n]) for n in names}, element_order=2,
                                      **kwargs)
    assert np.max(np.abs(L - L.T)) <= 1e-12*np.max(np.abs(L))
    assert np.min(np.linalg.eigvalsh(L)) >= 0
    for j, name in enumerate(names):
        h = 1e-4*currents[name]
        up = getattr(solve(which=name, step=h).result, "flux_linkage" + suffix)
        down = getattr(solve(which=name, step=-h).result, "flux_linkage" + suffix)
        for i, other in enumerate(names):
            assert L[i, j] == pytest.approx((up[other] - down[other])/(2*h), rel=1e-7, abs=0)


@pytest.mark.parametrize("case", ["axisymmetric"])  # planar: a recorded miss at the registered step
def test_q5_tangent_against_central_differences(case):
    mesh, kwargs, currents, _ = CASES[case]()
    pt = point(mesh, kwargs, conductors={n: (n, I) for n, I in currents.items()})
    check_newton(pt.result.history)
    A, nl = pt.A, pt.nonlinear
    free = np.setdiff1d(np.arange(len(A)), pt.system.fixed)
    tangent = (pt.system.K + nl.tangent(A, pt.state))
    rng = np.random.default_rng(5)
    for _ in range(3):
        d = np.zeros(len(A))
        d[free] = rng.standard_normal(len(free))*np.max(np.abs(A))
        h = 1e-6
        central = (nl.force(A + h*d) - nl.force(A - h*d))/(2*h) + pt.system.K@d
        assert np.max(np.abs((tangent@d - central)[free])) <= 1e-7*np.max(np.abs(central[free]))
