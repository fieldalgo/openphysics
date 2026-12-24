# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Nonlinear B-H magnetostatics against its pre-registered cases and criteria.

The material is FrohlichBH(mu_i = 1000, B_s = 1.6 T): ``B = mu0 H + H/(a + b H)``. N1-N3 have closed
solutions because Ampere's law fixes H whatever the material; N4 and N5 are manufactured
(``J = curl(nu(|B|) B)`` computed here); N6 is the linear limit. Criteria: 1 linear limit, 2
convergence (as the linear criterion 2), 3 Newton, 4 energy identities and inductances, 5 table
interpolation, 6 refusals. Criterion 7 (scikit-fem, C2(ii) with a FrohlichBH plate) is judged in the lab.
"""
import numpy as np
import pytest
from numpy.polynomial.legendre import leggauss
from scipy.constants import mu_0
from scipy.integrate import quad
from scipy.optimize import brentq

from galerkin.mesh import disk_mesh, rectangle_mesh
from galerkin import magnetostatics as ms
from galerkin.magnetostatics import (BHCurve, FrohlichBH, MagnetostaticsConvergenceError,
                                     incremental_inductance_matrix, solve_magnetostatics)

from test_magnetostatics_solver import check_criterion_2, grid, norms

MM = 1e-3
IRON = FrohlichBH(initial_relative_permeability=1000.0, saturation_flux_density=1.6)
DEEP, LIGHT = 2.0*1.6, 0.5*1.6            # the two saturation levels: max |B| >= 2 B_s and about 0.5 B_s


def flux_density(H):
    """B(H) of IRON, written out from its definition (not from the solver's H(B))."""
    a, b = 1/(mu_0*(1000.0 - 1)), 1/1.6
    return mu_0*H + H/(a + b*H)


def coenergy_density(H):
    """int_0^H B dH' of flux_density, integrated by hand: mu0 H^2/2 + H/b - (a/b^2) ln(1 + b H/a)."""
    a, b = 1/(mu_0*(1000.0 - 1)), 1/1.6
    return 0.5*mu_0*H*H + H/b - a/(b*b)*np.log1p(b*H/a)


def field_at(B):
    return brentq(lambda h: flux_density(h) - B, 0.0, 1e10, xtol=1e-14, rtol=1e-15)


def energy_density(B):
    """int_0^B H dB' by adaptive quadrature of H(B') = field_at(B')."""
    return quad(field_at, 0.0, B, epsabs=0, epsrel=1e-12, limit=200)[0] if B > 0 else 0.0


#: a residual at or below this is not the first of the judged pair: these cases stop between 9e-17 and 3.1e-14, the rounding of
#: their residuals, so a hundredth of anything up to about 1e-13 may lie below what double precision reaches
ROUNDING = 1e-13


def check_newton(history):
    """Pre-registered criterion 3: at most 30 iterates; quadratic once the residual is <= 1e-3 (C recorded);
    the last two residuals' ratio <= 1e-2. Post hoc (2026-12-24): the pair is the last one whose first residual is above
    ``ROUNDING``; a run that goes on from there must also end at 1e-14 or below. One pair is always judged."""
    residuals = [h.relative_residual for h in history]
    assert len(residuals) <= 30
    if len(residuals) > 1:
        k = max((i for i, r in enumerate(residuals[:-1]) if r > ROUNDING), default=len(residuals) - 2)
        assert residuals[k + 1] <= 1e-2*residuals[k], residuals
        assert k == len(residuals) - 2 or residuals[-1] <= 1e-14, residuals
    small = [r for r in residuals if r <= 1e-3]
    return max((b/a**2 for a, b in zip(small, small[1:]) if a > 0), default=0.0)


# -- N1: planar slab ------------------------------------------------------------------------------

def _graded_slab(k):
    """The N1 slab: 8 cells in the air, cells in the iron shrinking by 0.7 towards x = 2 mm down to 0.05 um, 4
    across; every cell bisected k times. Near x = 2 mm the iron H tends to 0, so at the deep level B rises from
    0 to about B_s within about 1 um of that boundary, a layer a uniform mesh does not resolve."""
    d = MM*0.7**np.arange(40)
    xs = np.concatenate([np.linspace(0, MM, 9)[:-1], 2*MM - d[d > 0.05e-6], [2*MM]])
    ys = np.linspace(0, MM, 5)
    for _ in range(k):
        xs = np.sort(np.concatenate([xs, (xs[:-1] + xs[1:])/2]))
        ys = np.sort(np.concatenate([ys, (ys[:-1] + ys[1:])/2]))
    return grid(xs, ys, lambda x, y: (x > MM).astype(int), ["air", "iron"])


@pytest.mark.parametrize("level", [DEEP, LIGHT])
def test_n1_slab_converges(level):
    J = field_at(level)/(1*MM)                       # |H| = J (2 mm - x) reaches field_at(level) at x = 1 mm
    reference = 1*MM*(quad(lambda x: 0.5*mu_0*(J*(2*MM - x))**2, 0, MM, epsabs=0, epsrel=1e-13)[0]
                      + quad(lambda x: energy_density(flux_density(J*(2*MM - x))), MM, 2*MM,
                             epsabs=0, epsrel=1e-12, limit=200)[0])
    edge = mu_0*J*1.5*MM*MM                          # A(1 mm) = mu0 J (2 mm x - x^2/2) at x = 1 mm

    def exact(x, y):                                 # A' = B(J (2 mm - x)): in the iron int B dx = (1/J) int B dH
        x = np.asarray(x)
        iron = edge + (coenergy_density(J*MM) - coenergy_density(J*(2*MM - np.maximum(x, MM))))/J
        return np.where(x < MM, mu_0*J*(2*MM*x - 0.5*x*x), iron)

    def gradient(x, y):
        x = np.asarray(x)
        b = np.where(x < MM, mu_0*J*(2*MM - x), flux_density(J*(2*MM - x)))
        return b, np.zeros_like(x)                   # dA/dx = -B_y = |B| (A grows with x), dA/dy = 0

    energies, l2, h1 = [], [], []
    for k in range(4):
        mesh = _graded_slab(k)
        result = solve_magnetostatics(mesh, relative_permeability={"air": 1.0}, magnetic_material={"iron": IRON},
                                      current_density=J, prescribed_magnetic_vector_potential={"left": 0.0})
        check_newton(result.history)
        energies.append(result.magnetic_energy_per_depth)
        e = norms(mesh, result.magnetic_vector_potential, exact, gradient)
        l2.append(e[0])
        h1.append(e[1])
        iron = mesh.regions == 1
        assert np.max(np.linalg.norm(result.magnetic_flux_density[iron], axis=1)) == pytest.approx(level, rel=0.1, abs=0)
    check_criterion_2(energies, reference, l2, h1)


# -- N2: planar coax with a nonlinear annulus -----------------------------------------------------

@pytest.mark.parametrize("level", [DEEP, LIGHT])
def test_n2_coax_flux_linkage_and_energy_converge(level):
    a, b = 1*MM, 3*MM
    current = 2*np.pi*a*field_at(level)              # |B| at r = a in the iron is `level`
    B = lambda r: flux_density(current/(2*np.pi*r))
    edge = quad(B, a, b, epsabs=0, epsrel=1e-12)[0]                  # A(a), with A(b) = 0
    linkage = edge + mu_0*current/(8*np.pi)
    energy = (mu_0*current**2/(16*np.pi)
              + quad(lambda r: energy_density(B(r))*2*np.pi*r, a, b, epsabs=0, epsrel=1e-11, limit=200)[0])

    fa, fb = 1/(mu_0*(1000.0 - 1)), 1/1.6           # the FrohlichBH a and b

    def exact(x, y):                                 # int_r^b B ds, by hand for B = mu0 H + H/(a + b H), H = I/(2 pi s)
        r = np.hypot(x, y)
        rr = np.maximum(r, a)
        iron = (mu_0*current/(2*np.pi)*np.log(b/rr)
                + current/(2*np.pi*fa)*np.log((2*np.pi*fa*b + fb*current)/(2*np.pi*fa*rr + fb*current)))
        return np.where(r < a, edge + mu_0*current*(a*a - r*r)/(4*np.pi*a*a), iron)

    def gradient(x, y):
        r = np.hypot(x, y)
        size = np.where(r < a, mu_0*current*r/(2*np.pi*a*a), flux_density(current/(2*np.pi*np.maximum(r, a))))
        return -size*x/r, -size*y/r                  # A decreases outwards: grad A = -|B| r_hat

    energies, linkages, l2, h1 = [], [], [], []
    for k in (1, 2, 4, 8):
        mesh = disk_mesh([a, b], [2*k, 4*k], 32*k, ["core", "iron"])
        result = solve_magnetostatics(mesh, relative_permeability={"core": 1.0}, magnetic_material={"iron": IRON},
                                      conductors={"core": ("core", current)},
                                      prescribed_magnetic_vector_potential={"outer": 0.0})
        check_newton(result.history)
        energies.append(result.magnetic_energy_per_depth)
        linkages.append(result.flux_linkage_per_depth["core"])
        assert result.secant_inductance_per_depth["core"] == pytest.approx(linkages[-1]/current, rel=1e-14, abs=0)
        e = norms(mesh, result.magnetic_vector_potential, exact, gradient)
        l2.append(e[0])
        h1.append(e[1])
    check_criterion_2(energies, energy, l2, h1)
    check_criterion_2(linkages, linkage, l2, h1)


# -- N3: axisymmetric long solenoid with a nonlinear core -----------------------------------------

def _solenoid(k, material):
    a, b, height = 2*MM, 3*MM, 2*MM
    mesh = grid(np.linspace(0, 6*MM, 12*k + 1), np.linspace(0, height, 2*k + 1),
                lambda r, z: np.where(r < a, 0, np.where(r < b, 1, 2)), ["core", "coil", "air"])
    return mesh, dict(relative_permeability={"coil": 1.0, "air": 1.0}, magnetic_material={"core": material},
                      coordinate_system="axisymmetric")


@pytest.mark.parametrize("level, levels", [(DEEP, (1, 2, 4, 8)), (LIGHT, (2, 4, 8, 16))])
def test_n3_solenoid_converges(level, levels):
    a, b, height = 2*MM, 3*MM, 2*MM
    J = field_at(level)/(b - a)                      # the core H is J (b - a)
    current = J*(b - a)*height
    core = flux_density(J*(b - a))
    energy = height*(np.pi*a*a*energy_density(core)
                     + quad(lambda r: 0.5*mu_0*(J*(b - r))**2*2*np.pi*r, a, b, epsabs=0, epsrel=1e-13)[0])
    flux = lambda r: np.pi*a*a*core + 2*np.pi*mu_0*J*(b*(r*r - a*a)/2 - (r**3 - a**3)/3)
    linkage = quad(flux, a, b, epsabs=0, epsrel=1e-12)[0]/(b - a)

    def exact(r, z):
        r = np.asarray(r, dtype=float)
        phi = np.where(r < a, np.pi*r*r*core, flux(np.minimum(np.maximum(r, a), b)))
        return phi/(2*np.pi*r)

    def gradient(r, z):
        bz = np.where(r < a, core, np.where(r < b, mu_0*J*(b - r), 0.0))
        return bz - exact(r, z)/r, np.zeros_like(r)  # B_z = dA/dr + A/r, B_r = -dA/dz = 0

    energies, linkages, l2, h1 = [], [], [], []
    for k in levels:
        mesh, kwargs = _solenoid(k, IRON)
        result = solve_magnetostatics(mesh, conductors={"coil": ("coil", current)}, **kwargs)
        check_newton(result.history)
        energies.append(result.magnetic_energy)
        linkages.append(result.flux_linkage["coil"])
        e = norms(mesh, result.magnetic_vector_potential, exact, gradient, axisymmetric=True)
        l2.append(e[0])
        h1.append(e[1])
    check_criterion_2(energies, energy, l2, h1)
    check_criterion_2(linkages, linkage, l2, h1)


# -- N4, N5: manufactured -------------------------------------------------------------------------

def _curl_of_h(B1, B2, dB1, dB2):
    """``d1 H2 - d2 H1`` for H = nu(|B|) B, given B = (B1, B2) and dBi = (d1 Bi, d2 Bi)."""
    size = np.hypot(B1, B2)
    H = IRON._h(size)
    nu = np.where(size > 0, H/np.where(size > 0, size, 1), IRON._nu0())
    dnu = np.where(size > 0, (IRON._dh(size) - nu)/np.where(size > 0, size, 1), 0.0)    # d nu / d|B|
    unit1 = np.where(size > 0, B1/np.where(size > 0, size, 1), 0.0)
    unit2 = np.where(size > 0, B2/np.where(size > 0, size, 1), 0.0)
    d1size = unit1*dB1[0] + unit2*dB2[0]
    d2size = unit1*dB1[1] + unit2*dB2[1]
    return (nu*dB2[0] + dnu*d1size*B2) - (nu*dB1[1] + dnu*d2size*B1)


def _square_energy(B1, B2, axisymmetric=False, n=160):
    x, w = leggauss(n)
    s, ws = (x + 1)/2, w/2
    X, Y = np.meshgrid(s, s, indexing="ij")
    W = np.outer(ws, ws)
    b1, b2 = B1(X, Y), B2(X, Y)
    density = IRON._w(np.hypot(b1, b2))
    return float(np.sum(W*density*(2*np.pi*X if axisymmetric else 1.0)))


@pytest.mark.slow
def test_n4_planar_manufactured_converges():
    A0 = 1.5*1.6/np.pi                                 # max |grad A| = pi A0 = 1.5 B_s
    s, c, p = np.sin, np.cos, np.pi
    B1 = lambda x, y: A0*p*s(p*x)*c(p*y)               # B = (dA/dy, -dA/dx)
    B2 = lambda x, y: -A0*p*c(p*x)*s(p*y)

    def J(x, y):                                     # J_z = dH_y/dx - dH_x/dy
        return _curl_of_h(B1(x, y), B2(x, y),
                          (A0*p*p*c(p*x)*c(p*y), -A0*p*p*s(p*x)*s(p*y)),
                          (A0*p*p*s(p*x)*s(p*y), -A0*p*p*c(p*x)*c(p*y)))
    reference = _square_energy(B1, B2)
    energies, l2, h1 = [], [], []
    # J peaks where |B| crosses the knee of the curve; from 8 to 64 cells the energy orders are 1.2, 4.3, 1.2
    # (not yet asymptotic), so the sequence is 32 to 256.
    for n in (32, 64, 128, 256):
        mesh = grid(np.linspace(0, 1, n + 1), np.linspace(0, 1, n + 1), lambda x, y: np.zeros_like(x, dtype=int),
                    ["iron"])
        result = solve_magnetostatics(mesh, relative_permeability=1.0, magnetic_material={"iron": IRON},
                                      current_density=J,
                                      prescribed_magnetic_vector_potential={t: 0.0 for t in ("left", "right",
                                                                                             "bottom", "top")})
        check_newton(result.history)
        energies.append(result.magnetic_energy_per_depth)
        e = norms(mesh, result.magnetic_vector_potential, lambda x, y: A0*s(p*x)*s(p*y),
                  lambda x, y: (A0*p*c(p*x)*s(p*y), A0*p*s(p*x)*c(p*y)))
        l2.append(e[0])
        h1.append(e[1])
    check_criterion_2(energies, reference, l2, h1)


def test_n5_axisymmetric_manufactured_converges():
    A0 = 1.5*1.6/2                                     # max |B| = 2 A0 at r = 0, z = 1/2
    s, c, p = np.sin, np.cos, np.pi
    Br = lambda r, z: -A0*p*r*(1 - r)*c(p*z)
    Bz = lambda r, z: A0*(2 - 3*r)*s(p*z)

    def J(r, z):                                     # J_phi = dH_r/dz - dH_z/dr = -(d_r H_z - d_z H_r)
        return -_curl_of_h(Br(r, z), Bz(r, z),
                           (-A0*p*(1 - 2*r)*c(p*z), A0*p*p*r*(1 - r)*s(p*z)),
                           (-3*A0*s(p*z), A0*p*(2 - 3*r)*c(p*z)))
    reference = _square_energy(Br, Bz, axisymmetric=True)
    energies, l2, h1 = [], [], []
    for n in (8, 16, 32, 64):
        mesh = grid(np.linspace(0, 1, n + 1), np.linspace(0, 1, n + 1), lambda x, y: np.zeros_like(x, dtype=int),
                    ["iron"])
        result = solve_magnetostatics(mesh, relative_permeability=1.0, magnetic_material={"iron": IRON},
                                      current_density=J, coordinate_system="axisymmetric",
                                      prescribed_magnetic_vector_potential={t: 0.0 for t in ("right", "bottom",
                                                                                             "top")})
        check_newton(result.history)
        energies.append(result.magnetic_energy)
        e = norms(mesh, result.magnetic_vector_potential, lambda r, z: A0*r*(1 - r)*s(p*z),
                  lambda r, z: (A0*(1 - 2*r)*s(p*z), A0*p*r*(1 - r)*c(p*z)), axisymmetric=True)
        l2.append(e[0])
        h1.append(e[1])
    check_criterion_2(energies, reference, l2, h1)


# -- N6: the linear limit --------------------------------------------------------------------------

@pytest.mark.parametrize("coordinate_system", ["cartesian", "axisymmetric"])
def test_n6_linear_table_reproduces_the_linear_solve(coordinate_system):
    mu_r = 250.0
    line = BHCurve(magnetic_flux_density=[0.0, 50.0, 100.0],
                   magnetic_field=[0.0, 50.0/(mu_0*mu_r), 100.0/(mu_0*mu_r)])
    mesh = grid(np.linspace(0, 1, 9), np.linspace(0, 1, 9), lambda x, y: (x > 0.5).astype(int), ["air", "iron"])
    common = dict(current_density={"air": 1e3}, coordinate_system=coordinate_system,
                  prescribed_magnetic_vector_potential={"right": 0.0, "top": 0.0})
    linear = solve_magnetostatics(mesh, relative_permeability={"air": 1.0, "iron": mu_r}, **common)
    table = solve_magnetostatics(mesh, relative_permeability={"air": 1.0}, magnetic_material={"iron": line},
                                 **common)
    assert len(table.history) == 1
    A, A_ref = table.magnetic_vector_potential, linear.magnetic_vector_potential
    assert np.max(np.abs(A - A_ref)) <= 1e-12*np.max(np.abs(A_ref))
    name = "magnetic_energy" if coordinate_system == "axisymmetric" else "magnetic_energy_per_depth"
    assert getattr(table, name) == pytest.approx(getattr(linear, name), rel=1e-12, abs=0)


# -- criterion 4: energy identities and inductances ------------------------------------------------

def _two_wires_over_a_plate(k=1):
    def region(x, y):
        left = (np.abs(x + 0.75*MM) < 0.5*MM) & (np.abs(y) < 0.1*MM)
        right = (np.abs(x - 0.75*MM) < 0.5*MM) & (np.abs(y) < 0.1*MM)
        plate = (np.abs(x) < 4*MM) & (np.abs(y + 2*MM) < 0.5*MM)
        return np.where(left, 1, np.where(right, 2, np.where(plate, 3, 0)))
    xs = np.concatenate([np.linspace(-5, -4, 3)[:-1], np.linspace(-4, 4, 33)[:-1], np.linspace(4, 5, 3)])*MM
    ys = np.concatenate([np.linspace(-5, -2.5, 6)[:-1], np.linspace(-2.5, -1.5, 5)[:-1],
                         np.linspace(-1.5, -0.1, 8)[:-1], np.linspace(-0.1, 0.1, 3)[:-1], np.linspace(0.1, 5, 11)])*MM
    for _ in range(k - 1):
        xs = np.sort(np.concatenate([xs, (xs[:-1] + xs[1:])/2]))
        ys = np.sort(np.concatenate([ys, (ys[:-1] + ys[1:])/2]))
    mesh = grid(xs, ys, region, ["air", "left", "right", "plate"])
    return mesh, dict(relative_permeability={"air": 1.0, "left": 1.0, "right": 1.0},
                      magnetic_material={"plate": IRON},
                      prescribed_magnetic_vector_potential={t: 0.0 for t in ("left", "right", "bottom", "top")})


CASES = {"planar": (_two_wires_over_a_plate, {"left": 3000.0, "right": 2000.0}),
         "axisymmetric": (lambda: _solenoid(2, IRON), {"coil": 2*MM*1*MM*field_at(DEEP)/(1*MM)})}


@pytest.mark.parametrize("case", ["planar", "axisymmetric"])
def test_energy_identities_and_the_coenergy_derivative(case):
    make, currents = CASES[case]
    mesh, kwargs = make()
    selection = {name: (name if name != "coil" else "coil") for name in currents}

    def solve(scale=None, which=None, step=0.0):
        conductors = {name: (selection[name], current + (step if name == which else 0.0))
                      for name, current in currents.items()}
        return ms._operating_point(mesh, kwargs["relative_permeability"], conductors, None,
                                   kwargs.get("prescribed_magnetic_vector_potential"), None,
                                   kwargs.get("coordinate_system", "cartesian"), kwargs["magnetic_material"], 50)
    point = solve()
    result = point.result
    suffix = "" if case == "axisymmetric" else "_per_depth"
    W, Wc = getattr(result, "magnetic_energy" + suffix), getattr(result, "magnetic_coenergy" + suffix)
    A = point.A
    work = float(A@(point.system.K@A)) + point.nonlinear.work(A, point.state)       # int B.H dV
    assert abs(W + Wc - work) <= 1e-10*abs(work)
    linkage = getattr(result, "flux_linkage" + suffix)
    for name, current in currents.items():
        h = 1e-4*current
        up = getattr(solve(which=name, step=h).result, "magnetic_coenergy" + suffix)
        down = getattr(solve(which=name, step=-h).result, "magnetic_coenergy" + suffix)
        assert (up - down)/(2*h) == pytest.approx(linkage[name], rel=1e-6, abs=0)


@pytest.mark.parametrize("case", ["planar", "axisymmetric"])
def test_incremental_inductance_matches_the_flux_linkage_derivative(case):
    make, currents = CASES[case]
    mesh, kwargs = make()
    conductors = {name: (name, current) for name, current in currents.items()}
    L = incremental_inductance_matrix(mesh, conductors=conductors, **kwargs)
    names = list(currents)
    suffix = "" if case == "axisymmetric" else "_per_depth"
    for j, name in enumerate(names):
        h = 1e-4*currents[name]
        shifted = [solve_magnetostatics(mesh, conductors={**conductors, name: (name, currents[name] + d)}, **kwargs)
                   for d in (h, -h)]
        for i, other in enumerate(names):
            up, down = (getattr(r, "flux_linkage" + suffix)[other] for r in shifted)
            assert (up - down)/(2*h) == pytest.approx(L[i, j], rel=1e-6, abs=0)
    point = ms._operating_point(mesh, kwargs["relative_permeability"], conductors, None,
                                kwargs.get("prescribed_magnetic_vector_potential"), None,
                                kwargs.get("coordinate_system", "cartesian"), kwargs["magnetic_material"], 50)
    tangent = point.system.K + point.nonlinear.tangent(point.A, point.state)
    free = np.setdiff1d(np.arange(len(point.A)), point.system.fixed)
    F = np.stack(list(point.unit_loads.values()), axis=1)
    raw = F.T@np.stack([ms._free_solve(tangent, F[:, j], free) for j in range(F.shape[1])], axis=1)
    assert np.max(np.abs(raw - raw.T)) <= 1e-12*np.max(np.abs(raw))
    assert np.all(np.linalg.eigvalsh(L) >= 0)


def test_incremental_inductance_of_linear_materials_is_the_inductance_matrix():
    mesh, kwargs = _two_wires_over_a_plate()
    line = BHCurve(magnetic_flux_density=[0.0, 50.0, 100.0],
                   magnetic_field=[0.0, 50.0/(mu_0*300.0), 100.0/(mu_0*300.0)])
    L = incremental_inductance_matrix(mesh, **{**kwargs, "magnetic_material": {"plate": line}},
                                      conductors={"left": ("left", 7.0), "right": ("right", -3.0)})
    reference = ms.inductance_matrix(mesh, relative_permeability={"air": 1.0, "left": 1.0, "right": 1.0,
                                                                  "plate": 300.0},
                                     conductors={"left": "left", "right": "right"},
                                     prescribed_magnetic_vector_potential=kwargs["prescribed_magnetic_vector_potential"])
    assert np.allclose(L, reference, rtol=1e-11, atol=0)


# -- criterion 5: a 200-point table ----------------------------------------------------------------

def test_a_200_point_table_reproduces_the_frohlich_core():
    a, b = 2*MM, 3*MM
    J = field_at(DEEP)/(b - a)
    B = np.linspace(0.0, 4.0, 200)
    table = BHCurve(magnetic_flux_density=B, magnetic_field=IRON._h(B))
    cores = []
    for material in (IRON, table):
        mesh, kwargs = _solenoid(2, material)
        result = solve_magnetostatics(mesh, conductors={"coil": ("coil", J*(b - a)*2*MM)}, **kwargs)
        core = mesh.nodes[mesh.triangles].mean(axis=1)[:, 0] < a
        cores.append(np.mean(result.magnetic_flux_density[core, 1]))
    assert abs(cores[1] - cores[0]) <= 1e-4*abs(cores[0])


# -- criterion 6: refusals ---------------------------------------------------------------------------

@pytest.mark.parametrize("B, H, match", [
    ([0.0, 1.0, 1.0, 2.0], [0.0, 1.0, 2.0, 1e6], "strictly increasing"),
    ([0.0, 1.0, 2.0], [0.0, 2.0, 1.0], "strictly increasing"),
    ([0.1, 1.0, 2.0], [0.0, 1.0, 1e6], "start at"),
    ([0.0, 2.0], [0.0, 1e6], "at least 3"),
    ([0.0, -1.0, 2.0], [0.0, 1.0, 1e6], "nonnegative"),
    ([0.0, 1.0, 2.0], [0.0, 100.0, 1e7], "below mu0")])
def test_refuses_bad_tables(B, H, match):
    with pytest.raises(ValueError, match=match):
        BHCurve(magnetic_flux_density=B, magnetic_field=H)


def test_refuses_complex_text_and_bad_model_parameters():
    with pytest.raises(ValueError, match="must be real"):
        BHCurve(magnetic_flux_density=[0, 1j, 2], magnetic_field=[0.0, 1.0, 1e6])
    with pytest.raises(TypeError, match="SI numbers only"):
        BHCurve(magnetic_flux_density=["0 T", "1 T", "2 T"], magnetic_field=[0.0, 1.0, 1e6])
    with pytest.raises(TypeError, match="SI numbers only"):
        FrohlichBH(initial_relative_permeability=1000.0, saturation_flux_density="1.6 T")
    with pytest.raises(ValueError, match="must exceed 1"):
        FrohlichBH(initial_relative_permeability=1.0, saturation_flux_density=1.6)
    with pytest.raises(ValueError, match="strictly positive"):
        FrohlichBH(initial_relative_permeability=100.0, saturation_flux_density=-1.0)
    with pytest.raises(ValueError, match="must be real"):
        FrohlichBH(initial_relative_permeability=100.0 + 1j, saturation_flux_density=1.6)


def test_refuses_a_region_with_both_materials_and_bad_iteration_limits():
    mesh = grid(np.linspace(0, 1, 5), np.linspace(0, 1, 5), lambda x, y: (x > 0.5).astype(int), ["air", "iron"])
    common = dict(current_density=1.0, prescribed_magnetic_vector_potential={"left": 0.0})
    with pytest.raises(ValueError, match="both a relative_permeability and a magnetic_material"):
        solve_magnetostatics(mesh, relative_permeability={"air": 1.0, "iron": 5.0},
                             magnetic_material={"iron": IRON}, **common)
    with pytest.raises(ValueError, match="not in mesh.region_names"):
        solve_magnetostatics(mesh, relative_permeability={"air": 1.0, "iron": 5.0},
                             magnetic_material={"steel": IRON}, **common)
    with pytest.raises(ValueError, match="FrohlichBH or a BHCurve"):
        solve_magnetostatics(mesh, relative_permeability={"air": 1.0}, magnetic_material={"iron": 1000.0}, **common)
    for limit in (0, -3, 2.5, True):
        with pytest.raises(ValueError, match="iteration_limit"):
            solve_magnetostatics(mesh, relative_permeability={"air": 1.0}, magnetic_material={"iron": IRON},
                                 iteration_limit=limit, **common)


def test_an_exhausted_iteration_limit_raises_with_history_and_last_iterate():
    mesh = grid(np.linspace(0, 2*MM, 9), np.linspace(0, MM, 5), lambda x, y: (x > MM).astype(int), ["air", "iron"])
    with pytest.raises(MagnetostaticsConvergenceError) as caught:
        solve_magnetostatics(mesh, relative_permeability={"air": 1.0}, magnetic_material={"iron": IRON},
                             current_density=field_at(DEEP)/MM, prescribed_magnetic_vector_potential={"left": 0.0},
                             iteration_limit=3)
    error = caught.value
    assert "iteration_limit = 3" in error.reason and str(error) == error.reason
    assert [h.iteration_count for h in error.history] == [1, 2, 3]
    assert error.history[-1].relative_residual > 1e-10
    assert error.last_magnetic_vector_potential.shape == (len(mesh.nodes),)
    assert not error.last_magnetic_vector_potential.flags.writeable
    with pytest.raises(ValueError, match="flux wall|no return path"):
        incremental_inductance_matrix(rectangle_mesh(1.0, 1.0, 2, 2), relative_permeability=1.0,
                                      magnetic_material=None, conductors={"w": (np.arange(4), 1.0)})
