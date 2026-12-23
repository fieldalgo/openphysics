# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Electrical and thermal contact resistance in the 3D thermoelectric solve (gates registered before it ran).

A contact is a layer of zero thickness with S = 0; series() of the cases holds its closed form. Run with -s to print
the measured values.
"""
import numpy as np
import pytest

from crosscheck import relative_difference, require_tool
from thermoelectric3d_cases import AREA, K, LENGTH, S0, SIGMA, on_faces, order, parted_bar, series
from galerkin import Mesh3D, box_mesh
from galerkin import thermoelectric3d as module
from galerkin.thermal3d import solve_steady_heat_3d
from galerkin.thermoelectric3d import ThermoelectricConvergenceError, solve_steady_thermoelectric_3d as solve

HALF, PAIR = LENGTH/2, ("a_x1", "b_x0")
A_LAW, B_LAW = (HALF, 1e5, 1.5, 2e-4), (HALF, 5e4, 3., -1.5e-4)
LAWS = dict(electrical_conductivity={"a": 1e5, "b": 5e4}, thermal_conductivity={"a": 1.5, "b": 3.},
            seebeck_coefficient={"a": 2e-4, "b": -1.5e-4})


def pair_bar(n):
    return parted_bar([HALF, HALF], [n//2, n//2], ["a", "b"], m=max(2, n//4))


def solve_pair(n, current, g=None, h=None, ends=(300., 300.), mesh=None, **options):
    mesh = mesh or pair_bar(n)
    given = {**({"electrical_contact_conductance": {PAIR: g}} if g is not None else {}),
             **({"thermal_contact_conductance": {PAIR[::-1]: h}} if h is not None else {})}
    return mesh, solve(mesh, **LAWS, prescribed_temperature=on_faces(mesh, a_x0=ends[0], b_x1=ends[1]),
                       initial_temperature=300., prescribed_electric_potential={"b_x1": 0.},
                       inward_current={"a_x0": current}, **given, **options)


def layers(segments, ends, temperatures, current, x, inside):
    """The closed-form temperature at ``x`` of the nodes of each solid (``inside`` a mask per solid)."""
    out = np.empty(len(x))
    for (length, sigma, k, _), end, (left, right), mask in zip(segments, ends, temperatures, inside):
        s = x[mask] - (end - length)
        out[mask] = left + (right - left)*s/length + (current/AREA)**2/(2*sigma*k)*s*(length - s)
    return out


def l2(mesh, error):
    local, volume = error[mesh.tets], mesh.volumes()
    return float(np.sqrt(volume@(local.sum(axis=1)**2 + (local**2).sum(axis=1))/20/volume.sum()))


def compare(mesh, r, want, current):
    """(largest nodal error on the two contact faces, heat rate and voltage errors, L2 error)."""
    t, q0, q1, volt = want
    sides = [np.unique(mesh.tagged_faces[tag]) for tag in PAIR]
    contact = max(np.max(np.abs(r.temperature[nodes] - value)) for nodes, value in zip(sides, t[1:3]))
    rates = max(abs(r.reaction_heat_rate_on("a_x0")/q0 - 1), abs(-r.reaction_heat_rate_on("b_x1")/q1 - 1),
                abs(r.terminal_electric_potential["a_x0"]/volt - 1))
    inside = [np.isin(np.arange(mesh.num_nodes), mesh.tets[mesh.regions == i]) for i in (0, 1)]
    exact = layers([A_LAW, B_LAW], [HALF, LENGTH], [t[:2], t[2:]], current, mesh.nodes[:, 0], inside)
    return contact, rates, l2(mesh, r.temperature - exact)


@pytest.mark.parametrize("current, ends, sides", [
    (.3, (300., 300.), (362.2721, 352.1256)), (-.3, (300., 300.), (277.1813, 283.0848)),
    (0., (300., 340.), (321.3333, 329.3333))])
def test_a_contact_between_two_materials(current, ends, sides):
    want = series([A_LAW, (1e8, 5e3), B_LAW], *ends, current)
    assert want[0][1:3] == pytest.approx(sides, abs=1e-4)
    errors = []
    for n in (8, 16, 32):
        mesh, r = solve_pair(n, current, 1e8, 5e3, ends)
        errors.append(compare(mesh, r, want, current))
        assert r.relative_conservation_residual <= 1e-10
        assert r.contact_current[PAIR] == pytest.approx(current, rel=1e-9, abs=1e-12)
        assert r.contact_joule_power == pytest.approx(current**2/(1e8*AREA), rel=1e-6, abs=1e-15)
        # what leaves a is the bodies' total heat: with the contact's Joule heat it is what enters b
        left, right = (float(r.contact_heat_rate[np.unique(mesh.tagged_faces[tag])].sum()) for tag in PAIR)
        assert -right - left == pytest.approx(r.contact_joule_power, rel=1e-9, abs=1e-14)
    contact, rates, mean = np.array(errors).T
    print(f"C1 {current} A: contact faces {contact} K (order {order(*contact[-2:]) if current else None}, reported), "
          f"rates {rates}, L2 {mean} K")
    assert contact[-1] <= .1 and rates[-1] <= 1e-3
    if current:
        assert order(*mean[-2:]) >= 1.8


@pytest.mark.parametrize("current", [.3, -.3])
def test_an_electrical_contact_that_conducts_no_heat(current):
    """Half of the contact's Joule heat enters each body although no heat is conducted across."""
    want = series([A_LAW, (1e8, 0.), B_LAW], 300., 300., current)
    mesh, r = solve_pair(32, current, 1e8)
    contact, rates, _ = compare(mesh, r, want, current)
    print(f"C10 {current} A: exact {want[0][1:3]} K, contact faces {contact} K, rates {rates}")
    assert contact <= .1 and rates <= 1e-3 and r.relative_conservation_residual <= 1e-10
    half = -r.contact_joule_power/2
    for tag in PAIR:
        assert r.contact_heat_rate[np.unique(mesh.tagged_faces[tag])].sum() == pytest.approx(half, rel=1e-9)


def test_a_thermal_contact_carries_no_current():
    mesh = pair_bar(8)
    r = solve(mesh, **LAWS, prescribed_temperature=on_faces(mesh, a_x0=300., b_x1=340.), initial_temperature=300.,
              prescribed_electric_potential={"a_x0": 0., "b_x1": 0.}, thermal_contact_conductance={PAIR: 5e3})
    assert not r.contact_current and max(map(abs, r.inward_current.values())) <= 1e-15
    joule = solve_steady_heat_3d(mesh, thermal_conductivity=LAWS["thermal_conductivity"],
                                 prescribed_temperature=on_faces(mesh, a_x0=300., b_x1=340.),
                                 thermal_contact_conductance={PAIR: 5e3})
    # the same discrete problem as the heat solve: a reproduction, not evidence of accuracy
    assert np.max(np.abs(r.temperature/joule.temperature - 1)) <= 1e-9
    assert np.allclose(r.contact_heat_rate, joule.contact_heat_rate, rtol=0, atol=1e-9*np.abs(joule.contact_heat_rate).max())


def test_the_largest_cooling_with_a_contact():
    """An insulated copper plate on the leg: its contact lifts the reachable temperature from 229.67 to 260.16 K."""
    g, h, current, plate = 1e8, 5e4, .22951, 2e-4
    r_c, k_c, resistance, conductance = 1/(g*AREA), h*AREA, LENGTH/(SIGMA*AREA), K*AREA/LENGTH
    end = (conductance*300. + current**2*(resistance/2 + r_c))/(S0*current + conductance)
    lumped = end + r_c*current**2/(2*k_c)
    assert (lumped, end) == pytest.approx((260.1619, 259.9561), abs=1e-4)
    # with the plate's own conduction and Joule heat: its cold face, its contact face and the leg's end
    r_p, k_p = plate/(6e7*AREA), 375.*AREA/plate
    t2 = (conductance*300. + current**2*(resistance/2 + r_c + r_p))/(S0*current + conductance)
    t1 = t2 + current**2*(r_p + r_c/2)/k_c
    t0 = t1 + current**2*r_p/2/k_p
    mesh = parted_bar([plate, LENGTH], [4, 32], ["plate", "leg"], m=8)
    r = solve(mesh, electrical_conductivity={"plate": 6e7, "leg": SIGMA}, thermal_conductivity={"plate": 375., "leg": K},
              seebeck_coefficient={"plate": 0., "leg": S0}, prescribed_temperature=on_faces(mesh, leg_x1=300.),
              initial_temperature=300., prescribed_electric_potential={"leg_x1": 0.}, inward_current={"plate_x0": current},
              electrical_contact_conductance={("plate_x1", "leg_x0"): g},
              thermal_contact_conductance={("plate_x1", "leg_x0"): h})
    got = [r.temperature[np.unique(mesh.tagged_faces[tag])] for tag in ("plate_x0", "plate_x1", "leg_x0")]
    errors = [float(np.max(np.abs(g_ - w))) for g_, w in zip(got, (t0, t1, t2))]
    print(f"C2: exact with the plate {t0, t1, t2} K against {lumped, end} lumped; errors {errors} K")
    assert max(errors) <= .1 and max(np.max(np.abs(got[1] - lumped)), np.max(np.abs(got[2] - end))) <= .1


@pytest.mark.parametrize("current", [.3, -.3])
def test_a_strong_contact_is_a_bond(current):
    want = series([A_LAW, (1e12, 1e9), B_LAW], 300., 300., current)
    mesh, r = solve_pair(16, current, 1e12, 1e9)
    contact, rates, _ = compare(mesh, r, want, current)
    grid = box_mesh(LENGTH, LENGTH/4, LENGTH/4, 16, 4, 4)
    side = (grid.nodes[grid.tets].mean(axis=1)[:, 0] > HALF).astype(int)
    bonded = Mesh3D(grid.nodes, grid.tets, regions=side, region_names=["a", "b"], tagged_faces=grid.tagged_faces)
    one = solve(bonded, **LAWS, prescribed_temperature=on_faces(bonded, x0=300., x1=300.), initial_temperature=300.,
                prescribed_electric_potential={"x1": 0.}, inward_current={"x0": current})
    key = {tuple(k): t for k, t in zip(np.rint(grid.nodes/1e-6).astype(int), one.temperature)}
    difference = max(abs(t - key[tuple(k)]) for k, t in zip(np.rint(mesh.nodes/1e-6).astype(int), r.temperature))
    print(f"C3 {current} A: contact faces {contact} K, rates {rates}, largest difference from the bond {difference} K")
    assert contact <= .1 and rates <= 1e-3 and difference <= 1e-3


@pytest.mark.parametrize("part", [40, 80])
def test_a_contact_is_the_limit_of_a_thin_layer(part):
    """A layer of thickness d with S = 0, sigma = g d and k = h d in the solver without contacts. Eight cells through
    the layer were chosen after two gave 0.110 and 0.113 K: that layered solve is itself 0.16 K off the closed form."""
    from thermoelectric3d_cases import layered_bar
    g, h, d, n = 1e8, 5e3, LENGTH/part, 32
    mesh, r = solve_pair(n, .3, g, h)
    ends = [HALF, HALF + d, LENGTH + d]
    thin = layered_bar(ends, [n//2, 8, n//2], ["a", "layer", "b"], m=n//4)
    laws = {key: {**value, "layer": layer} for (key, value), layer in zip(LAWS.items(), (g*d, h*d, 0.))}
    other = solve(thin, **laws, prescribed_temperature=on_faces(thin, x0=300., x1=300.), initial_temperature=300.,
                  prescribed_electric_potential={"x1": 0.}, inward_current={"x0": .3})
    x = thin.nodes[:, 0]
    differences = [float(np.max(np.abs(np.sort(r.temperature[np.unique(mesh.tagged_faces[tag])])
                                       - np.sort(other.temperature[np.isclose(x, at, atol=1e-12)]))))
                   for tag, at in zip(PAIR, ends)]
    print(f"C4 d = L/{part}: largest differences on the two sides {differences} K")
    assert max(differences) <= .1


def _mutant(name):
    """A copy of the contact with one fault in its heat rates."""
    seebeck = (2e-4, -1.5e-4)

    class Wrong(module._Contacts):
        def rates(self, potential, temperature):
            v, t, sv, st, currents, power = super().rates(potential, temperature)
            for electrical, _, a, b, w in self.pairs:
                if not electrical:
                    continue
                jump = potential[a] - potential[b]
                heat = w[:, None]*np.einsum("ijk,fj,fk->fi", module._TRIPLE, jump, jump)
                flow = w[:, None]*(jump@module._MASS)
                if name in ("one side", "no Joule heat"):
                    np.add.at(t, b, heat/2)
                    np.add.at(t, a, -heat/2 if name == "one side" else heat/2)
                else:
                    ta, tb = temperature[a], temperature[b]
                    used = (ta + tb)/2 if name == "mean Peltier" else ta
                    np.add.at(t, a, seebeck[0]*(used - ta)*flow)
                    np.add.at(t, b, -seebeck[1]*(used - tb)*flow)
            return v, t, sv, st, currents, power
    return Wrong


@pytest.mark.parametrize("fault", ["one side", "no Joule heat", "mean Peltier", "Peltier at a"])
@pytest.mark.parametrize("current", [.3, -.3])
def test_wrong_contact_heat_is_detected(monkeypatch, fault, current):
    want = series([A_LAW, (1e8, 5e3), B_LAW], 300., 300., current)
    assert compare(*solve_pair(16, current, 1e8, 5e3), want, current)[0] <= .1
    monkeypatch.setattr(module, "_Contacts", _mutant(fault))
    try:
        contact = compare(*solve_pair(16, current, 1e8, 5e3, iteration_limit=30), want, current)[0]
    except ThermoelectricConvergenceError as exc:
        print(f"C11 {fault} {current} A: refused ({exc})")
        assert "energy imbalance" in str(exc)
    else:
        print(f"C11 {fault} {current} A: contact faces wrong by {contact} K")
        assert contact > .1


def test_the_jacobian_with_contacts_matches_central_differences(monkeypatch):
    kept = []

    class Kept(module._System):
        def __init__(self, *args):
            super().__init__(*args)
            kept.append(self)

    monkeypatch.setattr(module, "_System", Kept)
    mesh, r = solve_pair(8, .3, 1e8, 5e3)
    system, n, rng = kept[0], mesh.num_nodes, np.random.default_rng(5)
    state = np.concatenate([r.electric_potential + 1e-3*rng.standard_normal(n), r.temperature + 5*rng.standard_normal(n)])

    def rates(x):
        return np.concatenate(system.residual(system.fields(x[:n], x[n:]), x[:n], x[n:])[:2])

    jacobian = system.jacobian(system.fields(state[:n], state[n:]), state[:n]).tocsr()
    for block, size in ((slice(0, n), 1e-6), (slice(n, 2*n), 1e-2)):
        direction = np.zeros(2*n)
        direction[block] = size*rng.standard_normal(n)
        exact, difference = jacobian@direction, (rates(state + direction) - rates(state - direction))/2
        assert np.linalg.norm(exact[n:] - difference[n:]) <= 1e-7*np.linalg.norm(exact[n:])
        assert np.linalg.norm(exact[:n] - difference[:n]) <= 1e-7*np.linalg.norm(exact[:n])


def test_contacts_carry_or_do_not_carry_the_references():
    mesh = pair_bar(4)
    warm, both = on_faces(mesh, a_x0=300.), on_faces(mesh, a_x0=300., b_x1=300.)
    base = dict(mesh=mesh, **LAWS, initial_temperature=300., prescribed_electric_potential={"a_x0": 0.})
    contact = lambda g, h: dict(electrical_contact_conductance={PAIR: g}, thermal_contact_conductance={PAIR: h})
    solve(**base, prescribed_temperature=warm, **contact(1e8, 5e3))
    with pytest.raises(ValueError, match="region 'b' floats.*electric potential"):
        solve(**base, prescribed_temperature=both, **contact(0., 5e3))
    with pytest.raises(ValueError, match="region 'b' floats: it has no reference for its temperature"):
        solve(**base, prescribed_temperature=warm, **contact(1e8, 0.))
    with pytest.raises(ValueError, match="region 'b' floats.*electric potential.*reference for its temperature"):
        solve(**base, prescribed_temperature=warm)


@pytest.mark.parametrize("change, words", [
    (dict(electrical_contact_conductance={PAIR: -1.}), "must be >= 0"),
    (dict(electrical_contact_conductance={PAIR: np.inf}), "electrical_contact_conductance"),
    (dict(electrical_contact_conductance={("a_x1", "b_y0"): 1.}), "matching coincident"),
    (dict(electrical_contact_conductance={PAIR: 1., PAIR[::-1]: 1.}), "overlaps"),
    (dict(thermal_contact_conductance={PAIR: 1.}, convection={"a_x1": (1., 300.)}), "overlaps"),
    (dict(electrical_contact_conductance={PAIR: 1.}, inward_heat_flux={"b_x0": 1.}), "overlaps"),
    (dict(electrical_contact_conductance={PAIR: 1.}, inward_current={"a_x1": 1.}), "overlaps"),
    (dict(thermal_contact_conductance=[5e3]), "must map pairs"),
])
def test_refused_contacts(change, words):
    mesh = pair_bar(4)
    with pytest.raises(ValueError, match=words):
        solve(mesh, **{**LAWS, "prescribed_temperature": on_faces(mesh, a_x0=300., b_x1=300.),
                       "initial_temperature": 300., "prescribed_electric_potential": {"a_x0": 0., "b_x1": 0.}, **change})


@pytest.mark.parametrize("length, volt", [(1e-9, 1.), (1e-6, 1.), (1., 1.), (1e3, 1.), (1e-3, 1e-6), (1e-3, 1e6)])
def test_units_of_length_and_voltage(length, volt):
    def run(size, a):
        mesh = parted_bar([size/2, size/2], [3, 3], ["a", "b"], side=size/4)
        scale = LENGTH/size
        return solve(mesh, electrical_conductivity={k: v/a**2 for k, v in LAWS["electrical_conductivity"].items()},
                     thermal_conductivity=LAWS["thermal_conductivity"],
                     seebeck_coefficient={k: v*a for k, v in LAWS["seebeck_coefficient"].items()},
                     prescribed_temperature=on_faces(mesh, a_x0=300., b_x1=320.), initial_temperature=300.,
                     prescribed_electric_potential={"a_x0": .05*a, "b_x1": 0.},
                     electrical_contact_conductance={PAIR: 1e8*scale/a**2},
                     thermal_contact_conductance={PAIR: 5e3*scale})
    one, other = run(1e-3, 1.), run(length, volt)
    assert np.max(np.abs(other.temperature/one.temperature - 1)) <= 1e-9
    assert other.inward_current["a_x0"]*volt/(length/1e-3) == pytest.approx(one.inward_current["a_x0"], rel=1e-9)


def test_a_partial_contact_against_scikit_fem():
    """A patch contact, so that current and heat spread in 3D: the same P1 equations assembled by scikit-fem."""
    sk = require_tool("scikit-fem")
    from skfem.helpers import dot, grad

    whole = parted_bar([HALF, HALF], [4, 4], ["a", "b"], m=4)
    tags = dict(whole.tagged_faces)
    for tag in PAIR:
        faces = tags.pop(tag)
        near = whole.nodes[faces].mean(axis=1)[:, 1] < 2e-4
        tags.update({f"{tag}_patch": faces[near], f"{tag}_open": faces[~near]})
    mesh = Mesh3D(whole.nodes, whole.tets, regions=whole.regions, region_names=whole.region_names, tagged_faces=tags)
    g, h, pair = 1e8, 5e3, ("a_x1_patch", "b_x0_patch")
    ours = solve(mesh, **LAWS, prescribed_temperature=on_faces(mesh, a_x0=300., b_x1=340.), initial_temperature=300.,
                 prescribed_electric_potential={"a_x0": .06, "b_x1": 0.},
                 electrical_contact_conductance={pair: g}, thermal_contact_conductance={pair: h})
    ref = sk.MeshTet(mesh.nodes.T, mesh.tets.T, sort_t=False)
    basis = sk.Basis(ref, sk.ElementTetP1(), intorder=2)
    wanted = {tuple(f) for f in np.sort(mesh.tagged_faces[pair[0]], axis=1).tolist()}
    facets = np.array([i for i, f in enumerate(np.sort(ref.facets.T, axis=1).tolist()) if tuple(f) in wanted])
    patch = sk.FacetBasis(ref, sk.ElementTetP1(), facets=facets, intorder=3)
    # the node of b at each node of a, by position; the open part of the interface is left out
    a_nodes, b_nodes = (np.unique(mesh.tagged_faces[t]) for t in pair)
    place = {tuple(p): i for i, p in zip(b_nodes, mesh.nodes[b_nodes])}
    twin = np.arange(mesh.num_nodes)
    twin[a_nodes] = [place[tuple(p)] for p in mesh.nodes[a_nodes]]
    mass = sk.asm(sk.BilinearForm(lambda u, v, w: u*v), patch).tocsr()
    n = mesh.num_nodes
    import scipy.sparse as sp
    move = sp.csr_matrix((np.ones(len(a_nodes)), (twin[a_nodes], a_nodes)), shape=(n, n))     # a's rows to b's
    jump = sp.csr_matrix((np.r_[np.ones(len(a_nodes)), -np.ones(len(a_nodes))],
                          (np.r_[a_nodes, a_nodes], np.r_[a_nodes, twin[a_nodes]])), shape=(n, n))
    across = mass@jump - move@mass@jump
    diffusion = sk.BilinearForm(lambda u, v, w: w.c*dot(grad(u), grad(v)))
    carried = sk.BilinearForm(lambda u, v, w: -w.s*u*dot(w.j, grad(v)))
    heating = sk.LinearForm(lambda v, w: -w.p*v)
    square = sk.LinearForm(lambda v, w: w.d**2*v)
    ones, p = np.ones((1, basis.X.shape[1])), (np.asarray(mesh.regions) == 0)[:, None]
    sigma, k, s = np.where(p, 1e5, 5e4)*ones, np.where(p, 1.5, 3.)*ones, np.where(p, 2e-4, -1.5e-4)*ones
    ends = [np.unique(mesh.tagged_faces[t]) for t in ("a_x0", "b_x1")]
    held = np.concatenate(ends)
    v, t = np.zeros(n), np.full(n, 300.)
    v[ends[0]], t[ends[1]] = .06, 340.
    electric = sk.asm(diffusion, basis, c=sigma) + g*across
    thermo, conduction = sk.asm(diffusion, basis, c=sigma*s), sk.asm(diffusion, basis, c=k) + h*across
    for _ in range(200):
        v = sk.solve(*sk.condense(electric, -thermo@t, x=v, D=held))
        grad_v = basis.interpolate(v).grad
        current = -sigma*(grad_v + s*basis.interpolate(t).grad)
        half = g/2*sk.asm(square, patch, d=patch.interpolate(jump@v))
        load = sk.asm(heating, basis, p=np.sum(current*grad_v, axis=0)) + half + move@half
        new = sk.solve(*sk.condense(conduction + sk.asm(carried, basis, s=s, j=current), load, x=t, D=held))
        change, t = np.max(np.abs(new - t)), new
        if change <= 1e-10:
            break
    assert change <= 1e-10
    values = relative_difference(ours.temperature, t), relative_difference(ours.electric_potential, v)
    print(f"C9: relative differences of T and V {values}")
    assert max(values) <= 1e-8
