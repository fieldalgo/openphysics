# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Radiation in participating media against its registered gates (registration r0 with amendment 1).

The gates were registered before the solver existed; the names (A1, B2, ...) are the registration's. The coupled
solve took the deviation from local equilibrium as its unknown afterwards (amendment 2): E1 at beta L = 1e4 is
met since then, post hoc. Registered, not met: B2 at kappa L = 10 and D4 in three of six cases. Those tests
assert the measured value and that it misses, so a change in either direction shows.
"""
import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA

import participating_cases as cases
from galerkin import _participating_transfer as transfer
from galerkin import participating_radiation as module
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.participating_radiation import (AngularQuadrature, HeatNewtonError, ParticipatingRadiationWarning,
                                              solve_conduction_radiation, solve_radiative_transfer)
from galerkin.thermal import enclosure_view_factors, solve_steady_heat
from refsol import participating_radiation as exact

ORDINATES = (8, 32)
FINE = (8, 64)
BALANCE = 1e-10
CELLS = (16, 32, 64, 128)


def _orders(errors):
    return np.log2(np.array(errors[:-1])/np.array(errors[1:]))


# --- slabs ---------------------------------------------------------------------------------------

@pytest.mark.parametrize("tau, gate", [(0.1, 1.5e-2), (1.0, 4e-3), (10.0, 4e-3)])
def test_a1_a2_isothermal_slab(tau, gate):
    q = AngularQuadrature(polar=8, azimuthal=32)
    mu = q.directions[:, 0]
    k = mu > 0
    same_directions = np.sum(q.weights[k]*mu[k]*(1-np.exp(-tau/mu[k])))/np.pi
    flux, balance = np.array([cases.isothermal_slab(n, tau, ORDINATES) for n in CELLS]).T
    assert abs(flux[-1]/exact.isothermal_slab_flux(optical_thickness=tau)-1) <= gate
    errors = abs(flux/same_directions-1)
    assert errors[-1] <= 1e-3
    if tau == 1:
        assert _orders(errors)[-1] >= 1.8
    assert balance.max() <= BALANCE


@pytest.mark.parametrize("tau", [0.1, 1.0, 10.0])
def test_a3_a4_radiative_equilibrium_slab(tau):
    reference = exact.equilibrium_slab(optical_thickness=tau)
    flux, x, power, _, balance = cases.equilibrium_slab(120, tau, ORDINATES)
    assert abs(flux/reference.flux-1) <= 3e-3
    error = abs(power-np.interp(x*tau, reference.depth, reference.emissive_power))
    assert max(error[[12, 24, 36, 48, 60]]) <= 2e-3      # the depths of the published table
    assert max(error[[0, -1]]) <= 5e-3
    assert balance <= BALANCE


def _p1_isothermal(tau, emissivity):
    """P1 closed form G/E = 4 + a cosh(m x) + b sinh(m x) with Marshak walls: flux into the first wall."""
    m, d = np.sqrt(3)*tau, 1/(3*tau)
    c = [e/(2*(2-e)) for e in emissivity]
    a, _ = np.linalg.solve([[c[0], -d*m], [c[1]*np.cosh(m)+d*m*np.sinh(m), c[1]*np.sinh(m)+d*m*np.cosh(m)]],
                           [-4*c[0], -4*c[1]])
    return c[0]*(4+a)


@pytest.mark.parametrize("emissivity", [(1.0, 1.0), (0.8, 0.3)])
@pytest.mark.parametrize("tau", [0.1, 1.0, 10.0])
def test_a5_p1_against_its_closed_forms(tau, emissivity):
    closed = _p1_isothermal(tau, emissivity)
    errors = [abs(cases.isothermal_slab(n, tau, None, emissivity)[0]/closed-1) for n in CELLS]
    assert errors[-1] <= 1e-3 and 1.8 <= _orders(errors)[-1] <= 2.2
    # in equilibrium the P1 solution is linear, so the elements hold it exactly and there is no order
    closed = 1/(3*tau/4+1/emissivity[0]+1/emissivity[1]-1)
    assert abs(cases.equilibrium_slab(128, tau, None, emissivity)[0]/closed-1) <= 1e-3


# --- squares -------------------------------------------------------------------------------------

MEAN_FLUX = {0.1: 0.0932394, 1.0: 0.5707076, 10.0: 0.9575535}


def _profile_error(cells, side, quadrature):
    mean, x, flux, balance, _ = cases.isothermal_square(cells, side, quadrature)
    assert balance <= BALANCE
    known = {v: exact.isothermal_square_flux(optical_side=side, position=v) for v in np.unique(x)}
    worst = np.max(abs(flux-np.vectorize(known.get)(x)))/MEAN_FLUX[side]
    return np.max(abs(mean/MEAN_FLUX[side]-1)), worst


@pytest.mark.parametrize("side", [0.1, 1.0])
def test_b1_b2_isothermal_square(side):
    results = [_profile_error(32, side, q) for q in ((8, 16), (8, 32), FINE)]
    assert results[-1][0] <= 5e-3
    profile = [r[1] for r in results]
    assert profile[0] > profile[1] > profile[2] and profile[2] <= 2e-2


def test_b1_and_b2_not_met_in_a_thick_square():
    """B2 at kappa L = 10, registered at 2e-2, NOT MET: 7.5e-2, at a corner whose layer the mesh does not resolve."""
    mean, profile = _profile_error(32, 10.0, FINE)
    assert mean <= 5e-3
    assert profile == pytest.approx(7.53e-2, rel=0.02)


@pytest.mark.parametrize("quadrature", [None, ORDINATES])
def test_b3_the_centre_of_a_square_has_the_mean_emissive_power(quadrature):
    centre, _, balance, _ = cases.equilibrium_square(16, quadrature)
    assert abs(centre-1) <= 1e-10 and balance <= BALANCE


def test_b4_hot_wall_against_monte_carlo():
    _, flux, balance, _ = cases.equilibrium_square(16, FINE)
    assert abs(flux/0.796332-1) <= 5e-3          # 1.2e8 photons, standard error 3.7e-5
    assert balance <= BALANCE


def _slanted(cells=6):
    """An irregular mesh of a quadrilateral without a horizontal or vertical side."""
    rng = np.random.default_rng(7)

    def move(p):
        q = p.copy()
        inside = np.all((p > 0) & (p < 1), axis=1)
        q[inside] += rng.uniform(-0.2, 0.2, (inside.sum(), 2))/cells
        x, y = q.T
        return np.column_stack([x+0.3*y+0.2*x*y, y+0.25*x])
    return cases.rectangle(cells, cells, move=move)


def _equilibrium_error(quadrature, emissivity, absorption, scattering):
    T = 800.0
    r = cases.quiet(solve_radiative_transfer, _slanted(), absorption_coefficient=absorption,
                    scattering_coefficient=scattering, temperature=T,
                    wall_radiation={k: (e, T) for k, e in zip(cases.SIDES, emissivity)}, **cases.options(quadrature))
    E = SIGMA*T**4
    return max(np.max(abs(r.element_incident_radiation/(4*E)-1)), np.max(abs(r.radiative_heat_flux))/E)


@pytest.mark.parametrize("quadrature", [None, (4, 16)])
@pytest.mark.parametrize("emissivity, albedo", [((1.0,)*4, 0.0), ((0.2, 0.5, 0.9, 1.0), 0.5), ((0.2,)*4, 0.9)])
def test_b5_an_isothermal_enclosure_is_exact(quadrature, emissivity, albedo):
    assert _equilibrium_error(quadrature, emissivity, 2*(1-albedo), 2*albedo) <= 1e-10


# --- limits --------------------------------------------------------------------------------------

@pytest.mark.parametrize("quadrature", [None, ORDINATES])
def test_c1_optically_thin_square(quadrature):
    missing = []
    for side in (1e-3, 1e-4):
        *_, balance, emitted = cases.isothermal_square(8, side, quadrature)
        missing.append(1-emitted/(4*side))
        assert balance <= BALANCE
    assert 9 <= missing[0]/missing[1] <= 11


def _half_radiative(beta):
    """The conductivity with which radiation carries half the Rosseland flux between 1000 K and 500 K."""
    return 4*SIGMA*(1000.0**4-500.0**4)/(3*beta*500.0)


@pytest.mark.parametrize("quadrature", [None, ORDINATES])
@pytest.mark.parametrize("albedo", [0.0, 0.99])
@pytest.mark.parametrize("beta, gate", [(1e2, 5e-2), (1e3, 1e-2), (1e4, 5e-3)])
def test_c2_rosseland_limit(beta, gate, albedo, quadrature):
    k = _half_radiative(beta)
    flux, _, _, reactions, radiation, _ = cases.coupled_slab(16, beta, quadrature, k, albedo=albedo)
    assert abs(flux/(2*k*500.0)-1) <= gate
    # E1; the solve in G instead of G - 4 E missed it at beta L = 1e4 (up to 7.8e-9)
    assert max(reactions, radiation) <= BALANCE


@pytest.mark.parametrize("quadrature", [None, ORDINATES])
@pytest.mark.parametrize("albedo", [0.0, 0.99])
@pytest.mark.parametrize("tau, gate", [(1e2, 2e-3), (1e3, 1e-3)])
def test_c5_diffusion_limit_on_sixteen_cells(tau, gate, albedo, quadrature):
    flux, _, _, iterations, balance = cases.equilibrium_slab(16, tau, quadrature, albedo=albedo)
    assert abs(flux*0.75*(tau+1.42089)-1) <= gate and balance <= BALANCE
    assert iterations <= 150


def _cavity(cells):
    """A solid ring around the unit square; its inner edges carry the tags of ``cases.rectangle``."""
    full = cases.rectangle(cells+2, cells+2, 1+2/cells, 1+2/cells)
    p = full.nodes-1/cells
    middle = p[full.triangles].mean(axis=1)
    t = full.triangles[np.any((middle < 0) | (middle > 1), axis=1)]
    used, t = np.unique(t, return_inverse=True)
    p, t = p[used], t.reshape(-1, 3)
    sides = np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1)
    edges, count = np.unique(sides, axis=0, return_counts=True)
    x = p[edges[count == 1]].mean(axis=1)
    outer = edges[count == 1]
    near = {"left": abs(x[:, 0]) < 1e-9, "right": abs(x[:, 0]-1) < 1e-9, "bottom": abs(x[:, 1]) < 1e-9,
            "top": abs(x[:, 1]-1) < 1e-9}
    tags = {k: outer[v] for k, v in near.items()}
    return Mesh(p, t, {k: np.unique(v) for k, v in tags.items()}, boundary_edges=tags)


def _transparent_error(quadrature=FINE):
    cells, T, eps = 16, np.array([900.0, 600.0, 1000.0, 400.0]), np.array([0.8, 0.5, 0.9, 0.6])
    r = cases.quiet(solve_radiative_transfer, cases.rectangle(cells, cells), absorption_coefficient=0.0,
                    temperature=300.0, wall_radiation={k: (e, t) for k, e, t in zip(cases.SIDES, eps, T)},
                    **cases.options(quadrature))
    factors = enclosure_view_factors(_cavity(cells), boundary_tags=cases.SIDES)
    index = np.array([cases.SIDES.index(k) for k in factors.surfaces])
    e, power = eps[index], SIGMA*T[index]**4
    radiosity = np.linalg.solve(np.eye(len(e))-(1-e)[:, None]*factors.view_factor, e*power)
    gain = (factors.view_factor@radiosity-radiosity)*factors.perimeter
    reference = np.bincount(index, gain)
    rates = np.array([r.wall_rate(k) for k in cases.SIDES])
    return np.max(abs(rates-reference))/np.max(abs(reference)), abs(rates.sum())/abs(rates).sum()


def test_c3_transparent_limit_against_the_view_factors():
    error, balance = _transparent_error()
    assert error <= 1e-2 and balance <= BALANCE


# --- conduction ----------------------------------------------------------------------------------

COUPLED = [(1.0, 0.0, 1.0), (1.0, 0.0, 0.1), (1.0, 0.0, 0.01), (0.5, 0.5, 1.0), (0.5, 0.5, 0.1), (0.5, 0.5, 0.01)]


def _coupled(emissivity, albedo, number):
    conductivity = number*4*SIGMA*1000.0**3
    reference, uncertainty = cases.coupled_reference(1.0, conductivity, emissivity, albedo)
    assert uncertainty <= 1e-4
    flux, middle, history, reactions, radiation, _ = cases.coupled_slab(64, 1.0, ORDINATES, conductivity,
                                                                        emissivity, albedo)
    return max(abs(np.array([flux, middle])/reference-1)), history, max(reactions, radiation)


def _newton_order(history):
    """Order of the last three residuals above the rounding floor, or None when they do not fall in turn."""
    r = [v for v in history if v > 1e-14][-3:]
    return np.log(r[2]/r[1])/np.log(r[1]/r[0]) if len(r) == 3 and r[0] > r[1] > r[2] else None


@pytest.mark.parametrize("emissivity, albedo, number", COUPLED)
def test_d1_d2_d4_conduction_and_radiation_in_a_slab(emissivity, albedo, number):
    error, history, balance = _coupled(emissivity, albedo, number)
    assert error <= 5e-3 and balance <= BALANCE
    assert len(history)-1 <= 15
    order = _newton_order(history)
    if number == 1.0:
        # D4 registered an observed order >= 1.8; NOT MET here: the start is within 1e-5 and the solve
        # reaches rounding before three residuals above the floor could show an order
        assert order is None and len(history) <= 5
    elif (emissivity, number) == (0.5, 0.1):
        assert order == pytest.approx(1.757, abs=0.02)      # D4 NOT MET: 7e-5, 8e-7, 3e-10, then rounding
    else:
        assert order >= 1.8


def test_d3_without_radiation_the_heat_solve_is_that_of_thermal():
    mesh = cases.rectangle(8, 8)
    heat = dict(thermal_conductivity=2.0, prescribed_temperature={"left": 500.0, "right": 300.0},
                heat_source_density=1e3, inward_heat_flux={"top": 200.0})
    r = solve_conduction_radiation(mesh, absorption_coefficient=0.0, wall_radiation={k: 0.0 for k in cases.SIDES},
                                   **heat, **cases.options((2, 8)))
    reference = solve_steady_heat(mesh, **heat)
    assert np.max(abs(r.temperature/reference.temperature-1)) <= 1e-12
    assert not np.any(r.incident_radiation) and not np.any(r.wall_radiative_heat_flux)


def test_every_boundary_condition_enters_the_heat_balance():
    mesh = cases.rectangle(8, 8)
    for quadrature in (None, (2, 8)):
        r = cases.quiet(solve_conduction_radiation, mesh, thermal_conductivity=5.0, absorption_coefficient=1.0,
                        scattering_coefficient=0.5, prescribed_temperature={"left": 900.0},
                        wall_radiation={"left": 0.9, "right": 0.4, "bottom": 0.7}, symmetry=("top",),
                        heat_source_density=2e3, inward_heat_flux={"bottom": 500.0},
                        convection={"right": (20.0, 300.0)}, **cases.options(quadrature))
        parts = (r.generated_heat_rate_per_depth, r.reaction_heat_rate_per_depth,
                 -r.outward_prescribed_heat_rate_per_depth, -r.outward_convective_heat_rate_per_depth)
        assert abs(sum(a.sum() for a in parts))/sum(abs(a).sum() for a in parts) <= BALANCE
        assert cases.imbalance(mesh, r) <= BALANCE
        assert r.generated_heat_rate_per_depth.sum() == pytest.approx(2e3)
        assert r.outward_prescribed_heat_rate_per_depth.sum() == pytest.approx(-500.0)


# --- injected faults: each must exceed its gate ten times -------------------------------------------

@pytest.fixture
def fresh():
    """Cached cases must not carry a fault out of, or a sound result into, an injection."""
    stored = [f for f in vars(cases).values() if hasattr(f, "cache_clear")]
    for f in stored:
        f.cache_clear()
    yield
    for f in stored:
        f.cache_clear()


GREY = ((0.5,)*4, 1.4, 0.6)


def test_x1_scattering_over_two_pi(monkeypatch, fresh):
    monkeypatch.setattr(module, "ISOTROPIC", 1/(2*np.pi))
    assert _equilibrium_error((4, 16), *GREY) > 1e-9


def test_x2_no_reflection(monkeypatch, fresh):
    monkeypatch.setattr(transfer.Transport, "reflected", lambda self, irradiation: 0*irradiation)
    assert _equilibrium_error((4, 16), *GREY) > 1e-9
    assert _transparent_error((4, 16))[0] > 1e-1


def test_x3_reflection_over_pi(monkeypatch, fresh):
    monkeypatch.setattr(transfer.Transport, "reflected",
                        lambda self, irradiation: ((1-self.mesh.emissivity)/np.pi)[:, None]*irradiation)
    assert _equilibrium_error((4, 16), *GREY) > 1e-9


def test_x4_downwind_traces(monkeypatch, fresh):
    monkeypatch.setattr(transfer.Transport, "_entering", staticmethod(lambda through: through > 0))
    monkeypatch.setattr(module, "gmres", lambda apply, b, precondition, tolerance: (b, 0))
    flux, _ = cases.isothermal_slab(16, 1.0, ORDINATES)
    assert not abs(flux/exact.isothermal_slab_flux(optical_thickness=1.0)-1) <= 1e-2


def test_x5_diffusion_coefficient_without_the_third(monkeypatch, fresh):
    monkeypatch.setattr(transfer, "DIFFUSION", 1.0)
    assert abs(cases.isothermal_slab(128, 1.0, None)[0]/_p1_isothermal(1.0, (1.0, 1.0))-1) > 1e-2
    k = _half_radiative(1e2)
    assert abs(cases.coupled_slab(16, 1e2, None, k)[0]/(2*k*500.0)-1) > 5e-1


def test_x6_wall_gain_left_out_of_the_conduction(monkeypatch, fresh):
    def heat(self, x):
        volume, _ = self._parts(x)
        return -self.grid.corner_load(self.kappa, volume)
    monkeypatch.setattr(module._OrdinatesCoupling, "heat", heat)
    k = 0.1*4*SIGMA*1000.0**3
    flux, _, _, reactions, _, _ = cases.coupled_slab(16, 1.0, (4, 8), k)
    assert reactions > 1e-9 and abs(flux/cases.coupled_reference(1.0, k)[0][0]-1) > 5e-2


def test_x7_a_quarter_of_the_emission(monkeypatch, fresh):
    monkeypatch.setattr(module, "BLACK", 1/(4*np.pi))
    assert _equilibrium_error((4, 16), *GREY) > 1e-9


def test_x8_wrong_tangent(monkeypatch, fresh):
    sound = module._slope
    monkeypatch.setattr(module, "_slope", lambda temperature: sound(temperature)/4)
    try:
        history = cases.coupled_slab(16, 1.0, (4, 8), 0.01*4*SIGMA*1000.0**3)[2]
    except module.HeatNewtonError as exc:
        history = exc.history
    order = _newton_order(history)
    assert order is None or order < 1.8


# --- contract ------------------------------------------------------------------------------------

def _square_arguments(**changes):
    out = dict(absorption_coefficient=2.0, temperature=500.0, wall_radiation={k: (1.0, 500.0) for k in cases.SIDES},
               method="p1")
    out.update(changes)
    return out


def test_refusals():
    mesh = cases.rectangle(2, 2)
    three = {k: (1.0, 500.0) for k in cases.SIDES[:3]}
    for changes, text in (
            ({"temperature": None}, "exactly one"), ({"radiative_heat_source_density": 0.0}, "exactly one"),
            ({"temperature": 0.0}, "> 0 K"), ({"temperature": [1.0, 2.0]}, "per node"),
            ({"wall_radiation": three}, "tags 'top'"), ({"absorption_coefficient": 0.0}, "transparent"),
            ({"method": "discrete-ordinates"}, "needs"),
            ({"temperature": None, "radiative_heat_source_density": 0.0, "absorption_coefficient": 0.0,
              "scattering_coefficient": 1.0}, "unknown medium temperature"),
            ({"temperature": None, "radiative_heat_source_density": 0.0,
              "wall_radiation": {k: (0.0, 500.0) for k in cases.SIDES}}, "emissivity > 0")):
        with pytest.raises(ValueError, match=text):
            cases.quiet(solve_radiative_transfer, mesh, **_square_arguments(**changes))
    with pytest.raises(TypeError, match="temperature"):
        solve_radiative_transfer(mesh, **_square_arguments(temperature="500"))
    heat = dict(thermal_conductivity=1.0, absorption_coefficient=2.0, wall_radiation={k: 1.0 for k in cases.SIDES},
                method="p1")
    for changes, text in (({"prescribed_temperature": {}}, "connected part"),
                          ({"prescribed_temperature": {0: 0.0}}, "> 0 K"),
                          ({"prescribed_temperature": {99: 1.0}}, "not a node"),
                          ({"prescribed_temperature": {0: 1.0}, "thermal_conductivity": 0.0}, "> 0"),
                          ({"prescribed_temperature": {}, "convection": {"left": (5.0, -10.0)}}, "ambient")):
        with pytest.raises(ValueError, match=text):
            cases.quiet(solve_conduction_radiation, mesh, **{**heat, **changes})
    with pytest.raises(HeatNewtonError):                   # more heat taken out than radiation can bring
        cases.quiet(solve_conduction_radiation, mesh, **heat, prescribed_temperature={0: 300.0}, heat_source_density=-1e6)


# The right wall of a 1 m slab, kappa 1 /m, walls of emissivity 0.8, 1200 K on the left and 2e4 W/m^2 taken out on
# the right: 1061.2 K (k = 0.05) and 1076.8 K (k = 5) from the independent review's own slab solver. Conduction alone
# needs a negative temperature there, and with heat put in, one of 4e5 K and more.
@pytest.mark.parametrize("k, flux, method, reference", [
    (0.05, -2e4, "discrete-ordinates", 1061.2), (5.0, -2e4, "discrete-ordinates", 1076.8), (0.05, -2e4, "p1", None),
    (5.0, -2e4, "p1", None), (0.05, 2e5, "p1", None), (1e-6, 2e5, "p1", None)])
def test_radiation_carries_the_heat_that_conduction_alone_cannot(k, flux, method, reference):
    quadrature = None if method == "p1" else AngularQuadrature(polar=4, azimuthal=16)
    mesh = rectangle_mesh(1.0, 0.1, 40, 2)
    r = cases.quiet(solve_conduction_radiation, mesh, thermal_conductivity=k, absorption_coefficient=1.0,
                    wall_radiation={"left": 0.8, "right": 0.8}, prescribed_temperature={"left": 1200.0},
                    inward_heat_flux={"right": flux}, symmetry=("top", "bottom"), method=method, quadrature=quadrature)
    right = r.temperature[mesh.boundary["right"]]
    if reference is not None:
        assert abs(right.mean()-reference) < 1.5             # 0.2 K with 160 cells and 8 x 32 directions
    # the heat taken out or put in leaves or enters through the left wall
    assert r.reaction_heat_rate_per_depth.sum() == pytest.approx(-flux*0.1, rel=1e-9)
    assert len(r.newton_residuals) <= 15


@pytest.mark.parametrize("tag, text", [("top", "is a symmetry line"), ("lid", "shares an edge with the symmetry line 'top'")])
@pytest.mark.parametrize("name, value", [("convection", (100.0, 300.0)), ("inward_heat_flux", 500.0),
                                         ("prescribed_temperature", 300.0)])
def test_a_symmetry_line_takes_no_thermal_condition(tag, text, name, value):
    mesh = rectangle_mesh(1.0, 0.5, 8, 4)
    mesh.boundary_edges["lid"] = mesh.boundary_edges["top"][3:5, ::-1]
    arguments = dict(thermal_conductivity=1.0, absorption_coefficient=1.0, symmetry=("top",), method="p1",
                     wall_radiation={k: 0.8 for k in ("left", "right", "bottom")}, prescribed_temperature={"left": 900.0})
    cases.quiet(solve_conduction_radiation, mesh, **arguments)         # "left" ends on the line, which is no conflict
    arguments[name] = {**arguments.get(name, {}), tag: value}
    with pytest.raises(ValueError, match=f"{name}: '{tag}' {text}"):
        cases.quiet(solve_conduction_radiation, mesh, **arguments)


@pytest.mark.parametrize("method, degrees", [("p1", 30), ("p1", 90), ("discrete-ordinates", 90)])
def test_a_turned_slab_keeps_its_symmetry_lines(method, degrees):
    """A quarter turn leaves 6e-17 of an edge's other component; P1 has no directions and takes any straight line."""
    mesh, a = rectangle_mesh(1.0, 0.25, 8, 2), np.radians(degrees)
    turned = Mesh(mesh.nodes@np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]]), mesh.triangles, mesh.boundary,
                  mesh.boundary_edges)
    arguments = dict(thermal_conductivity=1.0, absorption_coefficient=1.0, symmetry=("top", "bottom"), method=method,
                     wall_radiation={"left": 0.8, "right": 0.6}, prescribed_temperature={"left": 900.0, "right": 400.0},
                     quadrature=None if method == "p1" else AngularQuadrature(polar=2, azimuthal=8))
    one, two = (cases.quiet(solve_conduction_radiation, m, **arguments).temperature for m in (mesh, turned))
    np.testing.assert_allclose(two, one, rtol=1e-9)
    if method != "p1":
        a = np.radians(30)
        tilted = Mesh(mesh.nodes@np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]]), mesh.triangles,
                      mesh.boundary, mesh.boundary_edges)
        with pytest.raises(ValueError, match="neither horizontal nor vertical"):
            cases.quiet(solve_conduction_radiation, tilted, **arguments)


def test_warnings_name_the_thin_medium_the_coarse_mesh_and_negative_values():
    mesh = cases.rectangle(4, 4)
    with pytest.warns(ParticipatingRadiationWarning, match="thin medium") as caught:
        solve_radiative_transfer(mesh, **_square_arguments(absorption_coefficient=0.1))
    assert [w.message.topic for w in caught] == ["thin"]
    with pytest.warns(ParticipatingRadiationWarning, match="boundary layers") as caught:
        solve_radiative_transfer(mesh, **_square_arguments(absorption_coefficient=50.0))
    assert [w.message.topic for w in caught] == ["layer"]
    # a hot wall under a thick cold medium: the discontinuous solution undershoots behind the front
    with pytest.warns(ParticipatingRadiationWarning, match="negative radiation at"):
        r = solve_radiative_transfer(
            mesh, absorption_coefficient=60.0, temperature=1.0,
            wall_radiation={k: (1.0, 1000.0 if k == "bottom" else 1.0) for k in cases.SIDES}, **cases.options((2, 8)))
    assert r.minimum_incident_radiation < 0 and r.negative_node_count > 0
    assert r.minimum_incident_radiation == r.element_incident_radiation.min()


def test_results_carry_units_and_two_parts_of_a_medium():
    mesh = cases.rectangle(4, 4)
    r = solve_radiative_transfer(mesh, **_square_arguments())
    assert r.units["incident_radiation"] == "W/m^2" and r.units["wall_radiative_heat_rate_per_depth"] == "W/m"
    with pytest.raises(ValueError, match="not a wall"):
        r.wall_rate("lid")
    # a silent part (nothing emits) beside a radiating one
    p = np.concatenate([mesh.nodes, mesh.nodes+[2.0, 0.0]])
    t = np.concatenate([mesh.triangles, mesh.triangles+len(mesh.nodes)])
    edges = {f"{side}-{k}": e+s*len(mesh.nodes) for s, side in enumerate("ab") for k, e in mesh.boundary_edges.items()}
    two = Mesh(p, t, {k: np.unique(v) for k, v in edges.items()}, boundary_edges=edges,
               regions=np.repeat([0, 1], len(mesh.triangles)), region_names=["a", "b"])
    for quadrature in (None, (2, 8)):
        r = cases.quiet(solve_radiative_transfer, two, absorption_coefficient={"a": 2.0, "b": 0.0},
                        scattering_coefficient=1.0, temperature=500.0,
                        wall_radiation={k: (1.0 if k[0] == "a" else 0.0, 500.0) for k in edges},
                        **cases.options(quadrature))
        half = len(mesh.nodes)
        assert np.allclose(r.incident_radiation[:half], 4*SIGMA*500.0**4, rtol=1e-10)
        assert np.max(abs(r.incident_radiation[half:])) <= 1e-10*SIGMA*500.0**4
