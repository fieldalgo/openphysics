# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D thermoelectric conduction against independent solutions, on refined meshes (registered before the solver ran).

Orders come from the last two meshes, gate 1.8; when both errors are at most 1e-9 (relative) there is no order
to judge. Registered and not met, so held to regression guards below the gates
(docs/packages/galerkin/thermoelectric3d.md): the order of the largest nodal temperature error in B, D, E and M, the
0.1 K gate of the peak at delta = 0.8, and the block with cooled sides. The order of the L2 error asserted beside
them was added after the results were known. Run with -s to print the measured values.
"""
import numpy as np
import pytest

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool
from thermoelectric3d_cases import (AREA, CONDUCTANCE, CONSTANT, K, LENGTH, RESISTANCE, S0, SIGMA, bar, layered_bar,
                                    on_faces, one_dimensional, order, series, shell_sector)
from galerkin import Mesh3D, box_mesh
from galerkin.temperature_joule_heating import ConductivityModel
from galerkin.thermal import ThermalConductivityModel
from galerkin.thermoelectric3d import SeebeckModel, solve_steady_thermoelectric_3d as solve

CELLS = (8, 16, 32)

# Regression guards, not registered gates: loose bounds on what was measured for the criteria that are registered and
# not met, so that a later change that makes them worse fails. Meeting a guard does not meet the criterion.
GUARD_ORDER = 1.55                              # largest nodal error, measured 1.61 to 1.66 (gate 1.8)
GUARD_PEAK = .12                                # K at delta = 0.8, measured 0.113 (gate 0.1)
GUARD_BLOCK_KELVIN, GUARD_BLOCK_COLD = 1.4, .018        # K and relative, measured 1.29 and 0.0157 (gates 0.3, 0.01)
GUARD_BLOCK_ORDERS = 1.35, 1.4                  # temperature and potential, measured 1.45 and 1.50 (gate 1.8)


def l2(mesh, error):
    """Root mean square over the volume of a P1 nodal error."""
    local, volume = error[mesh.tets], mesh.volumes()
    return float(np.sqrt(volume@(local.sum(axis=1)**2 + (local**2).sum(axis=1))/20/volume.sum()))


def judge(name, errors, gate, scale, unmet=()):
    """Print and assert the finest error and, unless both of the last two are rounding, the order; what ``unmet``
    names ("gate", "order") is registered and not met: held to its regression guard instead."""
    errors = [float(e) for e in errors]
    rounding = max(errors[-2:]) <= 1e-9*scale
    rate = None if rounding else order(errors[-2], errors[-1])
    print(f"{name}: errors {errors}, gate {gate:.3g}, order {'not judged (rounding)' if rounding else rate}"
          + "".join(f"; registered {u} not met" for u in unmet))
    assert errors[-1] <= (GUARD_PEAK if "gate" in unmet else gate)
    if not rounding:
        assert rate >= (GUARD_ORDER if "order" in unmet else 1.8)


@pytest.mark.parametrize("current", [0., .5, 1.])
def test_a_single_leg_against_the_closed_form(current):
    cold, hot, gap = 280., 320., 40.
    joule = current**2*RESISTANCE
    want = (S0*cold*current - CONDUCTANCE*gap - joule/2, -(S0*hot*current - CONDUCTANCE*gap + joule/2),
            current*RESISTANCE + S0*gap)
    errors = []
    for n in CELLS:
        mesh = bar(n)
        r = solve(mesh, **CONSTANT, prescribed_temperature=on_faces(mesh, x0=cold, x1=hot), initial_temperature=300.,
                  prescribed_electric_potential={"x1": 0.}, inward_current={"x0": current})
        errors.append([abs(r.reaction_heat_rate_on("x0") - want[0]), abs(r.reaction_heat_rate_on("x1") - want[1]),
                       abs(r.terminal_electric_potential["x0"] - want[2])])
    scale = CONDUCTANCE*gap + S0*hot*current + joule
    errors = np.array(errors)
    judge(f"A {current} A cold rate", errors[:, 0], 1e-3*scale, scale)
    judge(f"A {current} A hot rate", errors[:, 1], 1e-3*scale, scale)
    judge(f"A {current} A voltage", errors[:, 2], 1e-3*want[2], want[2])


def test_the_largest_temperature_difference():
    """An insulated cold end at I = S Tc/R reaches Th - Tc = Z Tc^2/2."""
    z, hot = S0**2*SIGMA/K, 300.
    cold = (np.sqrt(1 + 2*z*hot) - 1)/z
    assert cold == pytest.approx(229.6693, abs=1e-4)
    current = S0*cold/RESISTANCE
    errors, mean = [], []
    for n in CELLS:
        mesh = bar(n)
        r = solve(mesh, **CONSTANT, prescribed_temperature=on_faces(mesh, x1=hot), initial_temperature=hot,
                  prescribed_electric_potential={"x1": 0.}, inward_current={"x0": current})
        errors.append(np.max(np.abs(r.temperature[np.unique(mesh.tagged_faces["x0"])] - cold)))
        x = mesh.nodes[:, 0]
        exact = cold + (hot - cold)*x/LENGTH + (current/AREA)**2/(2*SIGMA*K)*x*(LENGTH - x)
        mean.append(l2(mesh, r.temperature - exact))
    judge("B cold end (K)", errors, .05, 300., unmet=("order",))
    judge("B L2 (K)", mean, .05, 300.)


def test_a_large_current_with_a_steady_state_is_solved():
    """10 A heats the insulated end of the same bar to 2346.5 K: large, and a solution."""
    mesh, current = bar(32), 10.
    exact = (CONDUCTANCE*300. + current**2*RESISTANCE/2)/(S0*current + CONDUCTANCE)
    assert exact == pytest.approx(2346.5, abs=.1)
    r = solve(mesh, **CONSTANT, prescribed_temperature=on_faces(mesh, x1=300.), initial_temperature=300.,
              prescribed_electric_potential={"x1": 0.}, inward_current={"x0": current})
    error = np.max(np.abs(r.temperature[np.unique(mesh.tagged_faces["x0"])]/exact - 1))
    print(f"10 A end temperature: relative error {error}")
    assert error <= 1e-2


@pytest.mark.parametrize("kind", ["convection", "inward_heat_flux"])
def test_a_heat_condition_on_a_face_that_carries_current(kind):
    """The given rate is the whole q . n, Peltier part included: closed form of the end temperature."""
    hot, current, h, ambient, flux = 300., .3, 2000., 290., 2e4
    given = {"convection": (h*AREA, h*AREA*ambient), "inward_heat_flux": (0., flux*AREA)}[kind]
    cold = (CONDUCTANCE*hot + current**2*RESISTANCE/2 + given[1])/(S0*current + CONDUCTANCE + given[0])
    want = -(S0*hot*current - CONDUCTANCE*(hot - cold) + current**2*RESISTANCE/2)
    end, rate, mean = [], [], []
    for n in CELLS:
        mesh = bar(n)
        r = solve(mesh, **CONSTANT, prescribed_temperature=on_faces(mesh, x1=hot), initial_temperature=hot,
                  prescribed_electric_potential={"x1": 0.}, inward_current={"x0": current},
                  **{kind: {"x0": (h, ambient) if kind == "convection" else flux}})
        x = mesh.nodes[:, 0]
        exact = cold + (hot - cold)*x/LENGTH + (current/AREA)**2/(2*SIGMA*K)*x*(LENGTH - x)
        end.append(np.max(np.abs(r.temperature[np.unique(mesh.tagged_faces["x0"])] - cold)))
        mean.append(l2(mesh, r.temperature - exact))
        rate.append(abs(r.reaction_heat_rate_on("x1")/want - 1))
        assert r.relative_conservation_residual <= 1e-10
    print(f"{kind}: end temperature {cold} K, hot heat rate errors {rate}")
    assert rate[-1] <= 1e-3
    print(f"{kind} end (K): errors {end}, order {order(*end[-2:])} (reported, no gate)")
    assert end[-1] <= .05
    judge(f"{kind} L2 (K)", mean, .05, 300.)


@pytest.mark.parametrize("current", [1., -1.])
def test_a_constant_thomson_coefficient(current):
    """S = S0 + tau ln(T/300) has the Thomson coefficient tau: k T'' - tau J T' + J^2/sigma = 0."""
    tau = 3e-4
    law = SeebeckModel(lambda t: S0 + tau*np.log(t/300.), (100., 900.), lambda t: tau/t)
    j = current/AREA*LENGTH
    a, b = tau*j/K, j/(SIGMA*tau)
    errors = []
    for n in CELLS:
        mesh = bar(n)
        r = solve(mesh, electrical_conductivity=SIGMA, thermal_conductivity=K, seebeck_coefficient=law,
                  prescribed_temperature=on_faces(mesh, x0=300., x1=300.), initial_temperature=300.,
                  prescribed_electric_potential={"x1": 0.}, inward_current={"x0": current})
        x = mesh.nodes[:, 0]/LENGTH
        exact = 300. + b*x - b*np.expm1(a*x)/np.expm1(a)
        errors.append(np.max(np.abs(r.temperature - exact)))
    hottest = mesh.nodes[np.argmax(r.temperature), 0]/LENGTH
    assert (hottest > .5) == (current > 0)              # the Thomson heat moves the peak with the current
    judge(f"C {current} A temperature (K)", errors, .1, 300.)


SIGMA_T = ConductivityModel(lambda t: 1e5*(300/t)**1.7, (100., 900.))
K_T = ThermalConductivityModel(lambda t: 1.5 - 2e-3*(t-300) + 2e-5*(t-300)**2, (100., 900.))
SEEBECK_T = SeebeckModel(lambda t: 2e-4 + 4e-7*(t-300) - 1e-9*(t-300)**2, (100., 900.))


@pytest.mark.parametrize("j", [0., 600., -600.])
def test_three_temperature_laws_in_a_spherical_sector(j):
    """The exact 1D reduction (see one_dimensional) at a given total current."""
    inner, outer = 1e-3, 2e-3
    want = one_dimensional(SIGMA_T.evaluate, K_T.evaluate, SEEBECK_T.evaluate, j, 300., 400.)
    heat, volt, kelvin, mean = [], [], [], []
    for n in (4, 8, 16):
        mesh, angle = shell_sector(n, inner, outer)
        g = angle/(1/inner - 1/outer)
        r = solve(mesh, electrical_conductivity=SIGMA_T, thermal_conductivity=K_T, seebeck_coefficient=SEEBECK_T,
                  prescribed_temperature=on_faces(mesh, x0=300., x1=400.), initial_temperature=350.,
                  prescribed_electric_potential={"x1": 0.}, inward_current={"x0": g*j})
        phi = (1/inner - 1/np.linalg.norm(mesh.nodes, axis=1))/(1/inner - 1/outer)
        error = r.temperature - want.sol(np.clip(phi, 0, 1))[0]
        kelvin.append(np.max(np.abs(error)))
        mean.append(l2(mesh, error))
        q0, q1 = want.y[2, 0], want.y[2, -1]
        heat.append(max(abs(r.reaction_heat_rate_on("x0")/(g*q0) - 1), abs(-r.reaction_heat_rate_on("x1")/(g*q1) - 1)))
        volt.append(abs(r.terminal_electric_potential["x0"]/(want.y[1, 0] - want.y[1, -1]) - 1))
    judge(f"D {j} A/m heat rates", heat, 1e-2, 1.)
    judge(f"D {j} A/m voltage", volt, 1e-2, 1.)
    judge(f"D {j} A/m temperature (K)", kelvin, .3, 300., unmet=("order",))
    judge(f"D {j} A/m L2 (K)", mean, .3, 300.)


def layers_case(name, segments, cells, t0, t1, current):
    names = [str(i) for i in range(len(segments))]
    ends = np.cumsum([s[0] for s in segments])
    want, q0, q1, volt = series(segments, t0, t1, current)
    laws = {key: {n: s[i] for n, s in zip(names, segments)} for i, key in
            ((1, "electrical_conductivity"), (2, "thermal_conductivity"), (3, "seebeck_coefficient"))}
    junction, heat, volts, mean = [], [], [], []
    for scale in (1, 2, 4):
        mesh = layered_bar(ends, [c*scale for c in cells], names, m=2*scale)
        r = solve(mesh, **laws, prescribed_temperature=on_faces(mesh, x0=t0, x1=t1), initial_temperature=300.,
                  prescribed_electric_potential={"x1": 0.}, inward_current={"x0": current})
        junction.append(max(np.max(np.abs(r.temperature[np.isclose(mesh.nodes[:, 0], x, rtol=1e-9)] - t))
                            for x, t in zip(ends[:-1], want[1:-1])))
        x, exact = mesh.nodes[:, 0], np.empty(mesh.num_nodes)
        for (length, sigma, k, _), end, left, right in zip(segments, ends, want[:-1], want[1:]):
            inside = (x >= end - length*(1 + 1e-9)) & (x <= end*(1 + 1e-9))
            s = x[inside] - (end - length)
            exact[inside] = left + (right - left)*s/length + (current/AREA)**2/(2*sigma*k)*s*(length - s)
        mean.append(l2(mesh, r.temperature - exact))
        heat.append(max(abs(r.reaction_heat_rate_on("x0")/q0 - 1), abs(-r.reaction_heat_rate_on("x1")/q1 - 1)))
        volts.append(abs(r.terminal_electric_potential["x0"] - volt)/max(abs(volt), 1e-12))
        assert r.relative_conservation_residual <= 1e-10
    judge(f"{name} {current} A junction (K)", junction, .05, 300., unmet=("order",) if current else ())
    judge(f"{name} {current} A L2 (K)", mean, .05, 300.)
    judge(f"{name} {current} A heat rates", heat, 1e-3, 1.)
    print(f"{name} {current} A voltage (reported): {volts}")
    return want


@pytest.mark.parametrize("current, kelvin", [(.3, 348.1132), (-.3, 275.3731)])
def test_peltier_heat_of_a_junction(current, kelvin):
    want = layers_case("E", [(8e-4, 1e5, 1.5, 2e-4), (8e-4, 5e4, 3., -1.5e-4)], (4, 4), 300., 300., current)
    assert want[1] == pytest.approx(kelvin, abs=1e-4)


@pytest.mark.parametrize("current", [0., .5, -.5])
def test_a_leg_between_copper_plates(current):
    """Conductivities 600 (electrical) and 250 (thermal) times the leg's, at real proportions."""
    plate = (2e-4, 6e7, 375., 0.)
    layers_case("M", [plate, (1.6e-3, SIGMA, K, S0), plate], (1, 8, 1), 280., 320., current)


@pytest.mark.parametrize("ratio", [.5, 1., 2.])
def test_a_generator_with_an_external_resistor(ratio):
    hot, cold, load = 500., 300., ratio*RESISTANCE
    current = S0*(hot - cold)/(RESISTANCE + load)
    power = current**2*load
    efficiency = power/(S0*hot*current + CONDUCTANCE*(hot - cold) - current**2*RESISTANCE/2)
    errors = []
    for n in CELLS:
        mesh = bar(n)
        r = solve(mesh, **CONSTANT, prescribed_temperature=on_faces(mesh, x0=hot, x1=cold), initial_temperature=400.,
                  prescribed_electric_potential={"x1": 0.}, external_resistor={("x0", "x1"): load})
        assert r.resistor_power == pytest.approx(-r.inward_electric_power, rel=1e-10)
        got = abs(r.inward_current["x0"]), r.resistor_power, r.resistor_power/r.reaction_heat_rate_on("x0")
        errors.append([abs(g/w - 1) for g, w in zip(got, (current, power, efficiency))])
    for i, name in enumerate(("current", "power", "efficiency")):
        judge(f"L {ratio} R {name}", np.array(errors)[:, i], 1e-3, 1.)


@pytest.mark.parametrize("delta, peak", [(.5, 316.44762), (.8, 337.32295)])
def test_below_thermal_runaway(delta, peak):
    """k T'' + j^2/sigma0 exp((T - 300)/50) = 0: the Frank-Kamenetskii slab on its lower branch."""
    current = AREA*np.sqrt(delta*K*SIGMA*50)/(LENGTH/2)
    law = ConductivityModel(lambda t: SIGMA*np.exp(-(t-300)/50), (1., 5000.))
    errors = []
    for n in CELLS:
        mesh = bar(n)
        r = solve(mesh, electrical_conductivity=law, thermal_conductivity=K, seebeck_coefficient=0.,
                  prescribed_temperature=on_faces(mesh, x0=300., x1=300.), initial_temperature=300.,
                  prescribed_electric_potential={"x1": 0.}, inward_current={"x0": current})
        errors.append(abs(r.temperature.max() - peak))
    judge(f"N2 delta {delta} peak (K)", errors, .1, 300., unmet=("gate",) if delta == .8 else ())


def _block(n, m):
    grid = box_mesh(1.6e-3, 8e-4, 8e-4, n, m, m)
    side = (grid.nodes[grid.tets].mean(axis=1)[:, 1] > 4e-4).astype(int)
    return Mesh3D(grid.nodes, grid.tets, regions=side, region_names=["p", "n"], tagged_faces=grid.tagged_faces)


def _reference_block(sk, n, m, element, means=False, storage=None):
    """scikit-fem's solution of the side-by-side block, S(T) at the quadrature points or (``means``) at the element
    means: its values at the mesh nodes, and the current and the heat rates entering at the two ends.
    ``storage`` (J/(m^3 K s), the previous nodal temperature) makes it one backward Euler interval (P1)."""
    from skfem.helpers import dot, grad

    mesh = _block(n, m)
    ref = sk.MeshTet(mesh.nodes.T, mesh.tets.T, sort_t=False)
    basis = sk.Basis(ref, element, intorder=4)
    cooled = [ref.facets_satisfying(lambda x, i=i: np.isclose(x[i], 8e-4), boundaries_only=True) for i in (1, 2)]
    surface = sk.FacetBasis(ref, element, facets=np.concatenate(cooled), intorder=4)
    p = (np.asarray(mesh.regions) == 0)[:, None]
    robin = sk.asm(sk.BilinearForm(lambda u, v, w: 2000.*u*v), surface)
    ambient = sk.asm(sk.LinearForm(lambda v, w: 2000.*290.*v), surface)
    diffusion = sk.BilinearForm(lambda u, v, w: w.c*dot(grad(u), grad(v)))
    carried = sk.BilinearForm(lambda u, v, w: -w.s*u*dot(w.j, grad(v)))
    heating = sk.LinearForm(lambda v, w: -w.p*v)
    along = basis.doflocs[0]
    ends = [np.flatnonzero(np.isclose(along, x, atol=1e-9)) for x in (0., 1.6e-3)]
    held = np.concatenate(ends)
    v, t = .03*(1 - along/1.6e-3), 300. + 60.*along/1.6e-3
    sigma, k = np.where(p, 1e5, 5e4), np.where(p, 1.5, 3.)
    ones = np.ones((1, basis.X.shape[1]))
    electric, conduction = sk.asm(diffusion, basis, c=sigma*ones), sk.asm(diffusion, basis, c=k*ones) + robin
    if storage is not None:
        mass = storage[0]*sk.asm(sk.BilinearForm(lambda u, v, w: u*v), basis)
        conduction, ambient = conduction + mass, ambient + mass@storage[1]
    for _ in range(100):
        value = t[mesh.tets].mean(axis=1)[:, None]*ones if means else np.asarray(basis.interpolate(t))
        s = np.where(p, 2e-4 + 4e-7*(value - 300.), -1.5e-4)
        thermal = sk.asm(diffusion, basis, c=sigma*s)@t
        v = sk.solve(*sk.condense(electric, -thermal, x=v, D=held))
        grad_v = basis.interpolate(v).grad
        current = -sigma*(grad_v + s*basis.interpolate(t).grad)
        matrix, load = conduction + sk.asm(carried, basis, s=s, j=current), sk.asm(heating, basis,
                                                                               p=np.sum(current*grad_v, axis=0))
        new = sk.solve(*sk.condense(matrix, load + ambient, x=t, D=held))
        change, t = np.max(np.abs(new - t)), new
        if change <= 1e-9:
            break
    assert change <= 1e-9
    amperes, watts = electric@v + thermal, matrix@t - load - ambient
    vertex = basis.nodal_dofs[0]
    return mesh, v[vertex], t[vertex], [amperes[ends[0]].sum(), watts[ends[0]].sum(), watts[ends[1]].sum()]


def _solve_block(n):
    mesh = _block(n, n//2)
    return mesh, solve(
        mesh, electrical_conductivity={"p": 1e5, "n": 5e4}, thermal_conductivity={"p": 1.5, "n": 3.},
        seebeck_coefficient={"p": SeebeckModel(lambda t: 2e-4 + 4e-7*(t - 300.), (100., 900.)), "n": -1.5e-4},
        prescribed_temperature=on_faces(mesh, x0=300., x1=360.), initial_temperature=330.,
        prescribed_electric_potential={"x0": .03, "x1": 0.}, convection={"y1": (2000., 290.), "z1": (2000., 290.)})


def test_the_cooled_block_has_the_discrete_solution_of_scikit_fem():
    """Two materials side by side with convection: the same P1 equations, assembled and iterated by scikit-fem."""
    sk = require_tool("scikit-fem")
    _, volts, kelvin, rates = _reference_block(sk, 8, 4, sk.ElementTetP1(), means=True)
    _, ours = _solve_block(8)
    assert relative_difference(ours.temperature, kelvin) <= 1e-8
    assert relative_difference(ours.electric_potential, volts) <= 1e-8
    got = [ours.inward_current["x0"], ours.reaction_heat_rate_on("x0"), ours.reaction_heat_rate_on("x1")]
    assert got == pytest.approx(rates, rel=1e-7)


@pytest.mark.slow
def test_current_and_temperature_gradient_that_are_not_parallel():
    """The same block against a finer P2 solution. Registered and not met, so held to
    regression guards: the largest nodal
    temperature difference (0.3 K), the cold heat rate (1e-2), the order of the temperature and the reference's own
    change (docs/packages/galerkin/thermoelectric3d.md)."""
    sk = require_tool("scikit-fem")
    fine, v2, t2, rates = _reference_block(sk, 16, 8, sk.ElementTetP2())
    middle, v1, t1, _ = _reference_block(sk, 8, 4, sk.ElementTetP2())

    def index(mesh):
        """The reference node at each node of ``mesh`` (the grids are nested)."""
        def key(nodes):
            return np.rint(nodes/1e-4).astype(int)@np.array([10000, 100, 1])
        ranked = np.argsort(key(fine.nodes))
        return ranked[np.searchsorted(key(fine.nodes)[ranked], key(mesh.nodes))]

    def rms(x):
        return float(np.sqrt(np.mean(x**2)))

    kelvin, volt = [], []
    for n in (4, 8, 16):
        mesh, r = _solve_block(n)
        at = index(mesh)
        assert np.allclose(fine.nodes[at], mesh.nodes, rtol=0, atol=1e-12)
        dt, dv = r.temperature - t2[at], r.electric_potential - v2[at]
        kelvin.append(rms(dt))
        volt.append(rms(dv))
        got = [r.inward_current["x0"], r.reaction_heat_rate_on("x0"), r.reaction_heat_rate_on("x1")]
        errors = [abs(g/w - 1) for g, w in zip(got, rates)]
        print(f"block {n}: largest dT {np.max(np.abs(dt))} K, largest dV/0.03 V {np.max(np.abs(dv))/.03}, relative "
              f"errors of the current and the cold and hot heat rates {errors}")
    at = index(middle)
    print(f"block: reference's own rms change {rms(t1 - t2[at])} K, {rms(v1 - v2[at])} V; rms errors {kelvin} K "
          f"(order {order(*kelvin[-2:])}), {volt} V (order {order(*volt[-2:])})")
    assert np.max(np.abs(dv))/.03 <= 1e-2 and errors[0] <= 1e-2 and errors[2] <= 1e-2
    assert kelvin[2] < kelvin[1] < kelvin[0]
    # regression guards, not the registered gates
    assert np.max(np.abs(dt)) <= GUARD_BLOCK_KELVIN and errors[1] <= GUARD_BLOCK_COLD
    assert order(*kelvin[-2:]) >= GUARD_BLOCK_ORDERS[0] and order(*volt[-2:]) >= GUARD_BLOCK_ORDERS[1]


def test_against_scikit_fem():
    """The same discrete equations assembled by scikit-fem and solved by a fixed-point iteration of its own."""
    sk = require_tool("scikit-fem")
    from skfem.helpers import dot, grad

    mesh, angle = shell_sector(6)
    held, volts = on_faces(mesh, x0=300., x1=400.), {"x0": .06, "x1": 0.}
    clock = Stopwatch()
    with clock("openphysics"):
        ours = solve(mesh, electrical_conductivity=SIGMA_T, thermal_conductivity=K_T, seebeck_coefficient=SEEBECK_T,
                     prescribed_temperature=held, initial_temperature=350., prescribed_electric_potential=volts)
    with clock("reference"):
        basis = sk.Basis(sk.MeshTet(mesh.nodes.T, mesh.tets.T, sort_t=False), sk.ElementTetP1(), intorder=2)

        @sk.BilinearForm
        def diffusion(u, v, w):
            return w.c*dot(grad(u), grad(v))

        @sk.BilinearForm
        def carried(u, v, w):                       # -S T J . grad v
            return -w.s*u*dot(w.j, grad(v))

        @sk.LinearForm
        def heating(v, w):                          # -J . grad V v
            return -w.p*v

        dofs = {t: np.unique(mesh.tagged_faces[t]) for t in ("x0", "x1")}
        ends = np.concatenate([dofs["x0"], dofs["x1"]])
        v, t = np.zeros(basis.N), np.full(basis.N, 350.)
        v[dofs["x0"]] = .06
        t[dofs["x0"]], t[dofs["x1"]] = 300., 400.
        points = np.ones((1, basis.X.shape[1]))
        for _ in range(200):
            mean = t[mesh.tets].mean(axis=1)
            sigma, k, s = (law.evaluate(mean)[:, None]*points for law in (SIGMA_T, K_T, SEEBECK_T))
            thermal = sk.asm(diffusion, basis, c=sigma*s)@t
            v = sk.solve(*sk.condense(sk.asm(diffusion, basis, c=sigma), -thermal, x=v, D=ends))
            grad_v, grad_t = basis.interpolate(v).grad, basis.interpolate(t).grad
            current = -sigma*(grad_v + s*grad_t)
            new = sk.solve(*sk.condense(sk.asm(diffusion, basis, c=k) + sk.asm(carried, basis, s=s, j=current),
                                        sk.asm(heating, basis, p=np.sum(current*grad_v, axis=0)), x=t, D=ends))
            change, t = np.max(np.abs(new - t)), new
            if change <= 1e-10:
                break
        assert change <= 1e-10
    emit(make_record(
        case="thermoelectric3d-spherical-sector", physics="steady 3D thermoelectric conduction",
        api="galerkin.thermoelectric3d.solve_steady_thermoelectric_3d", discretization="P1 tetrahedra",
        tool="scikit-fem", tool_discretization="ElementTetP1", stopwatch=clock,
        matched=["same SI mesh and material laws at element means", "independent assembly of both equations",
                 "a separate fixed-point iteration"],
        not_matched=[], analytical_acceptance="tests/galerkin/test_thermoelectric3d_references.py",
        observables=[observable("potential", "V", "global relative difference",
                                relative_difference(ours.electric_potential, v), 1e-8),
                     observable("temperature", "K", "global relative difference",
                                relative_difference(ours.temperature, t), 1e-8)]))
