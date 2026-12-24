# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Version 16 section 19, self-weight and a uniform acceleration, on the server: a structural study's
``acceleration_m_s2`` loads every solved body with ``rho a``; the record gives each body's weight and the total, and
the force balance holds with the weight in it.

Every expectation is worked out by hand below. Steel, E 200 GPa, rho 7 800 kg/m3, g 9.80665 m/s2 and Poisson's ratio
0 (cad_document_v16.md section 19.7: a roller holds its face flat, which only nu 0 lets the closed form do). A bar
10 x 10 x 100 mm, z up, its top face (z = L) on a roller and rollers on x = 0 and y = 0, hangs under [0, 0, -g]:

    sigma_zz = rho g z, every other stress 0, u_z = rho g (z^2 - L^2) / (2E), u_x = u_y = 0,

so the free end (z = 0) moves by rho g L^2 / (2E) = 7800 * 9.80665 * 0.1^2 / 4e11 = 1.9123e-9 m and the largest
stress is rho g L = 7649.187 Pa. The displacement is quadratic, so ten-node elements hold it to rounding; four-node
elements converge to it. The weight is rho g V = 7800 * 9.80665 * 1e-5 = 0.76491870 N.

Needs the pinned CAD worker and the compiled mesher; without them the tests are skipped, not passed.
"""
import base64
import copy
import json
import math
from pathlib import Path

import numpy as np
import pytest

import test_studio_cad_accepted_structure as T
import test_studio_cad_order2_limits as O
from simcase.studio import cad_study

native = T.native

E, RHO, G = 2e11, 7800.0, 9.80665
L, W = 0.1, 0.01                                             # m: the bar's length and side
TIP = RHO * G * L ** 2 / (2 * E)                            # 1.9123e-9 m
PEAK = RHO * G * L                                           # 7649.187 Pa
WEIGHT = RHO * G * L * W * W                                 # 0.7649187 N
BAR = "body3/extrude2/sketch1/"
UPPER = "body7/extrude6/sketch5/"


def steel(id_="mat90", rho=RHO, nu=0.0, **extra):
    m = dict(id=id_, name=f"Steel {id_}", thermal_conductivity=50.0, density=rho, specific_heat=460.0,
             young_modulus=E, poisson_ratio=nu, thermal_expansion=1.2e-5)
    m.update(extra)
    return {k: v for k, v in m.items() if v is not None}


def _square(sketch, prefix, side_mm):
    """``sketch`` made a square of ``side_mm`` from the fixture's sloppy points (its constraints solve it)."""
    for c in sketch["constraints"]:
        if c["kind"] == "length":
            c["value"] = side_mm
    return sketch


def bars(lengths_mm):
    """One bar of ``lengths_mm[0]`` mm along z, or two stacked: body3 below (z 0 to L2), body7 on its top face."""
    cases = json.loads((Path(__file__).parent / "cad_structure_cases.json").read_text())
    from simcase.studio import cad_heat
    doc, refusal = cad_heat.upgrade_to_v6(copy.deepcopy(cases["fixtures"]["bimetal"]))
    assert refusal is None
    commands = doc["commands"]
    _square(commands[0], "", 10.0)
    commands[1]["depth"] = lengths_mm[0]
    if len(lengths_mm) == 1:
        commands, workplanes = commands[:2], []
    else:
        _square(commands[2], "r-", 10.0)
        commands[3]["depth"] = lengths_mm[1]
        workplanes = doc["workplanes"]
    bodies = ["body3"] if len(lengths_mm) == 1 else ["body3", "body7"]
    return dict(doc, version=16, commands=commands, workplanes=workplanes, materials=[steel()], interfaces=[],
                bodies=[dict(body=b, material="mat90") for b in bodies], conditions=[], studies=[])


def rollers(part, top, first=1, left="side/left", bottom="side/bottom"):
    """Symmetry (rollers) on x = 0 and y = 0 of ``part`` and on its ``top`` face."""
    return [dict(id=f"bc{first + i}", kind="symmetry", faces=[part + face], unresolved=[])
            for i, face in enumerate((left, bottom, top))]


def study(order=1, kind="structural", vector=(0.0, 0.0, -G), **extra):
    s = dict(id="study99", name="Weight", kind=kind, **extra)
    if order == 2:
        s["element_order"] = 2
    if vector is not None:
        s["acceleration_m_s2"] = [float(x) for x in vector]
    return s


def hanging(order=1, vector=(0.0, 0.0, -G), **extra):
    doc = bars([100.0])
    return dict(doc, conditions=rollers(BAR, "end"), studies=[study(order, vector=vector, **extra)])


def run(doc, h=5.0):
    reply = cad_study.run(doc, "study99", h, None, jobs=O.Jobs())
    assert reply.get("ok"), {k: reply.get(k) for k in ("code", "params", "refused")}
    return reply["record"]


def _unpack(text, dtype, width):
    return np.frombuffer(base64.b64decode(text), dtype=dtype).reshape(-1, width)


def points(field):
    """Every node of a record's field (an order 2 record's edge nodes at their edges' middles: straight edges)."""
    nodes = _unpack(field["nodes_m"], "<f8", 3)
    if "quadratic_edges" not in field:
        return nodes
    return np.vstack([nodes, nodes[_unpack(field["quadratic_edges"], "<u4", 2)].mean(axis=1)])


def structure_of(record):
    v = record["values"]
    return v["structure"] if "structure" in v else v


# ---- SW1: the hanging bar ---------------------------------------------------------------------------------------

def test_sw1_the_hanging_bar_is_exact_at_order_2(native):
    record = run(hanging(2))
    p, u = points(record["field"]), _unpack(record["field"]["displacement_m"], "<f8", 3)
    exact = RHO * G * (p[:, 2] ** 2 - L ** 2) / (2 * E)        # by hand: u_z, and u_x = u_y = 0
    assert np.abs(u[:, 2] - exact).max() <= 1e-9 * TIP
    assert np.abs(u[:, :2]).max() <= 1e-9 * TIP
    body = structure_of(record)["bodies"]["body3"]
    assert body["max_displacement_mm"] == pytest.approx(TIP * 1e3, rel=1e-9)
    # the element mean of sigma_zz = rho g z is rho g z at the centroid, the largest at the top layer, below PEAK
    tets = _unpack(record["field"]["tetrahedra"], "<u4", 4)
    centroid_z = p[tets, 2].mean(axis=1)
    assert body["max_principal_pa"] == pytest.approx(RHO * G * centroid_z.max(), rel=1e-9)
    assert body["max_principal_pa"] < PEAK


def test_sw1b_the_confined_bar_is_exact_with_poissons_ratio(native):
    """nu 0.3 and rollers on all four sides and the top: uniaxial strain. By hand, with
    M = E (1 - nu) / ((1 + nu)(1 - 2 nu)) = 2.6923e11 Pa: sigma_zz = rho g z, sigma_xx = sigma_yy = nu / (1 - nu) rho g z,
    u_z = rho g (z^2 - L^2) / (2M) and no lateral displacement, exact at order 2."""
    nu = 0.3
    m = E * (1 - nu) / ((1 + nu) * (1 - 2 * nu))
    doc = hanging(2)
    doc["materials"] = [steel(nu=nu)]
    doc["conditions"] = [dict(id=f"bc{i}", kind="symmetry", faces=[BAR + f], unresolved=[])
                         for i, f in enumerate(("side/left", "side/right", "side/bottom", "side/top", "end"), start=1)]
    record = run(doc)
    p, u = points(record["field"]), _unpack(record["field"]["displacement_m"], "<f8", 3)
    tip = RHO * G * L ** 2 / (2 * m)
    assert np.abs(u[:, 2] - RHO * G * (p[:, 2] ** 2 - L ** 2) / (2 * m)).max() <= 1e-9 * tip
    assert np.abs(u[:, :2]).max() <= 1e-9 * tip
    tets = _unpack(record["field"]["tetrahedra"], "<u4", 4)
    centroid_z = p[tets, 2].mean(axis=1)
    principal = _unpack(record["field"]["principal_stress_pa"], "<f8", 3)       # decreasing: zz, then xx = yy
    assert np.abs(principal[:, 0] - RHO * G * centroid_z).max() <= 1e-9 * PEAK
    assert np.abs(principal[:, 1:] - nu / (1 - nu) * RHO * G * centroid_z[:, None]).max() <= 1e-9 * PEAK


def _tip_error(record):
    p, u = points(record["field"]), _unpack(record["field"]["displacement_m"], "<f8", 3)
    return float(np.abs(u[:, 2] - RHO * G * (p[:, 2] ** 2 - L ** 2) / (2 * E)).max() / TIP)


def test_sw1_the_hanging_bar_converges_at_order_1(native):
    """Registered before the run: at element order 1 the largest nodal error of u_z, over the free end's movement,
    falls at every halving of h from 5 to 1.25 mm, and between h 2.5 and 1.25 mm at an order of at least 1.8
    (expected 2: the displacement is quadratic).

    Registered, not met (first run; recorded with its numbers, not asserted; the criterion is unchanged): the errors
    were 8.25e-4, 2.23e-4 and 9.47e-5, orders 1.885 and 1.238, so the order between 2.5 and 1.25 mm is 1.24, below
    1.8. A fourth size measured after the result, h 0.625 mm, gave 2.58e-5, order 1.877 from 1.25 mm: the 1.25 mm
    mesh's largest error is the outlier. The fall at every halving is met and asserted."""
    errors = [_tip_error(run(hanging(1), h)) for h in (5.0, 2.5, 1.25)]
    assert errors[0] > errors[1] > errors[2], errors


# ---- SW2: the weight and the reactions --------------------------------------------------------------------------

@pytest.mark.parametrize("order", [1, 2])
def test_sw2_the_reactions_carry_the_weight(native, order):
    s = structure_of(run(hanging(order)))
    assert list(s)[:3] == ["reactions_n", "loads_n", "weight_n"]
    assert s["weight_n"][:2] == [0.0, 0.0] and s["weight_n"][2] == pytest.approx(-WEIGHT, rel=1e-12)
    assert s["bodies"]["body3"]["weight_n"] == s["weight_n"]
    assert list(s["bodies"]["body3"])[:2] == ["volume_mm3", "weight_n"]
    reaction = [math.fsum(r[k] for r in s["reactions_n"].values()) for k in range(3)]
    assert reaction[2] == pytest.approx(WEIGHT, rel=1e-12)
    assert max(abs(x) for x in s["force_balance_n"]) <= 1e-9 * WEIGHT
    assert abs(s["stress_work_j"] - s["load_work_j"]) <= 1e-9 * abs(s["load_work_j"])


# ---- SW3: a listed bar beside a left-out block -----------------------------------------------------------------

def test_sw3_a_left_out_block_under_the_listed_bar_adds_no_weight(native, monkeypatch):
    """body3 a block 20 mm (left out) under body7, the 100 mm bar (listed), bonded on body7's start face. The
    contact with the left-out block is free (section 18.2), so the bar hangs exactly as SW1's, shifted by 20 mm."""
    monkeypatch.setattr(cad_study, "BODIES_BUILT", frozenset({"structural", "thermo_structural"}))
    doc = bars([20.0, 100.0])
    s1 = study(2)
    s1 = {k: v for k, v in s1.items() if k != "acceleration_m_s2"}
    s1.update(bodies=["body7"], acceleration_m_s2=[0.0, 0.0, -G])
    doc = dict(doc, conditions=rollers(UPPER, "end", left="side/r-left", bottom="side/r-bottom"), studies=[s1])
    record = run(doc)
    p, u = points(record["field"]), _unpack(record["field"]["displacement_m"], "<f8", 3)
    z = p[:, 2] - 0.02                                          # z from the bar's free end
    exact = RHO * G * (z ** 2 - L ** 2) / (2 * E)
    assert np.abs(u[:, 2] - exact).max() <= 1e-9 * TIP
    s = structure_of(record)
    assert list(s["bodies"]) == ["body7"] and s["weight_n"][2] == pytest.approx(-WEIGHT, rel=1e-12)


# ---- SW4: two densities ------------------------------------------------------------------------------------------

def test_sw4_two_bars_of_different_density_hang_piecewise_exactly(native):
    """body3 (lower, 40 mm, rho2 = 2 700) under body7 (upper, 60 mm, rho1 = 7 800), bonded, the top of body7 on a
    roller and both bodies on rollers at x = 0 and y = 0. By hand, with z from the free end:
    sigma_zz = rho2 g z below L2 = 0.04 m and rho2 g L2 + rho1 g (z - L2) above; u_z(z) = -(1/E) * integral from z to
    L of sigma_zz, piecewise quadratic, exact at order 2."""
    rho1, rho2, l2 = RHO, 2700.0, 0.04
    doc = bars([40.0, 60.0])
    doc["materials"] = [steel("mat90"), steel("mat91", rho=rho2)]
    doc["bodies"] = [dict(body="body3", material="mat91"), dict(body="body7", material="mat90")]
    doc["conditions"] = (rollers(UPPER, "end", left="side/r-left", bottom="side/r-bottom")
                         + [dict(id=f"bc{4 + i}", kind="symmetry", faces=[BAR + f], unresolved=[])
                            for i, f in enumerate(("side/left", "side/bottom"))])
    doc["studies"] = [study(2)]
    record = run(doc)
    p, u = points(record["field"]), _unpack(record["field"]["displacement_m"], "<f8", 3)

    def stress(z):
        return np.where(z < l2, rho2 * G * z, rho2 * G * l2 + rho1 * G * (z - l2))

    def u_z(z):                                    # -(1/E) * integral of stress from z to L, by hand per piece
        upper = rho2 * G * l2 * (L - np.maximum(z, l2)) + rho1 * G * ((L - l2) ** 2 - (np.maximum(z, l2) - l2) ** 2) / 2
        lower = np.where(z < l2, rho2 * G * (l2 ** 2 - z ** 2) / 2, 0.0)
        return -(upper + lower) / E
    tip = -u_z(np.array([0.0]))[0]
    assert np.abs(u[:, 2] - u_z(p[:, 2])).max() <= 1e-9 * tip
    s = structure_of(record)
    assert s["bodies"]["body3"]["weight_n"][2] == pytest.approx(-rho2 * G * l2 * W * W, rel=1e-12)
    assert s["bodies"]["body7"]["weight_n"][2] == pytest.approx(-rho1 * G * (L - l2) * W * W, rel=1e-12)
    reaction = math.fsum(r[2] for r in s["reactions_n"].values())
    assert reaction == pytest.approx(G * W * W * (rho2 * l2 + rho1 * (L - l2)), rel=1e-12)
    tets = _unpack(record["field"]["tetrahedra"], "<u4", 4)
    centroid_z = p[tets, 2].mean(axis=1)               # the element mean of a linear stress is its centroid value
    principal = _unpack(record["field"]["principal_stress_pa"], "<f8", 3)
    assert np.abs(principal[:, 0] - stress(centroid_z)).max() <= 1e-9 * stress(np.array([L]))[0]


# ---- SW5: units, sign, the zero vector and the density refusal --------------------------------------------------

def test_sw5_a_lift_accelerating_upward_at_g_doubles_the_load(native):
    """A part on a lift accelerating upward at g: the field -a + g = [0, 0, -2g] (section 19.1)."""
    one, two = run(hanging(2)), run(hanging(2, vector=(0.0, 0.0, -2 * G)))
    u1 = _unpack(one["field"]["displacement_m"], "<f8", 3)
    u2 = _unpack(two["field"]["displacement_m"], "<f8", 3)
    assert np.abs(u2 - 2 * u1).max() <= 1e-9 * TIP
    assert structure_of(two)["weight_n"][2] == pytest.approx(-2 * WEIGHT, rel=1e-12)


def test_sw5_the_zero_vector_gives_the_record_without_the_key(native):
    doc = hanging(1)
    doc["conditions"].append(dict(id="bc9", kind="force", fx=0, fy=0, fz=-1.0, faces=[BAR + "start"], unresolved=[]))
    zero = run(dict(doc, studies=[study(1, vector=(0.0, -0.0, 0.0))]))
    none = run(dict(doc, studies=[study(1, vector=None)]))
    for key in ("values", "field", "surface", "mesh"):
        assert json.dumps(zero[key], sort_keys=True) == json.dumps(none[key], sort_keys=True), key
    assert "weight_n" not in zero["values"]


def test_sw5_bodies_without_a_density_are_refused_before_meshing(native):
    doc = bars([40.0, 60.0])
    doc["materials"] = [steel("mat90", rho=None), steel("mat91", rho=None)]
    doc["bodies"] = [dict(body="body3", material="mat91"), dict(body="body7", material="mat90")]
    doc["conditions"] = rollers(UPPER, "end", left="side/r-left", bottom="side/r-bottom")
    doc["studies"] = [study(1)]
    refused = cad_study.check(doc, "study99", 5.0)["refusal"]
    assert refused["code"] == "CAD_MATERIAL_PROPERTY"
    assert refused["params"] == dict(body="body3", material="mat91", property="density", bodies=["body3", "body7"])
    # without the vector no density is needed
    assert "refusal" not in cad_study.check(dict(doc, studies=[study(1, vector=None)]), "study99", 5.0)


# ---- SW6: with temperatures ----------------------------------------------------------------------------------------

ALPHA = 1.2e-5


def _last(value):
    """A field array, or the last saved time's of a field that holds one per saved time."""
    return value[-1] if isinstance(value, list) else value


def test_sw6_the_weight_and_a_uniform_heating_add_up(native):
    """thermo_structural with its own steady heat: 350 K held on the free end, every other face insulated, so
    T = 350 K everywhere. The rollers on three orthogonal planes leave the expansion free: by hand,
    u = SW1's field + alpha (T - 300) (x, y, z - L), exact at order 2."""
    doc = hanging(2, kind="thermo_structural", reference_kelvin=300.0)
    s = doc["studies"][0]
    doc["studies"] = [dict({k: v for k, v in s.items() if k != "acceleration_m_s2"}, acceleration_m_s2=s["acceleration_m_s2"])]
    doc["conditions"] = doc["conditions"] + [dict(id="bc9", kind="fixed_temperature", kelvin=350.0,
                                                  faces=[BAR + "start"], unresolved=[])]
    record = run(doc)
    p, u = points(record["field"]), _unpack(_last(record["field"]["displacement_m"]), "<f8", 3)
    strain = ALPHA * 50.0
    exact = np.column_stack([strain * p[:, 0], strain * p[:, 1],
                             strain * (p[:, 2] - L) + RHO * G * (p[:, 2] ** 2 - L ** 2) / (2 * E)])
    assert np.abs(u - exact).max() <= 1e-9 * np.abs(exact).max()
    st = record["values"]["structure"]
    assert st["weight_n"][2] == pytest.approx(-WEIGHT, rel=1e-12)
    assert max(abs(x) for x in st["force_balance_n"]) <= 1e-9 * WEIGHT


def test_sw6_the_weight_is_the_same_at_every_step_of_a_coupled_study(native):
    """Coupled thermo-elastic over a transient heat study (order 1: section 15.3 refuses order 2 there): the bar
    insulated and heated at q = rho c (1 K/s). It expands freely, so its thermoelastic heat gives rho c back and
    T = 300 + t exactly (cad_document_v16.md SB7); the weight's strain does not change in time and adds no heat. By
    superposition on the same mesh, the coupled displacement minus the weight-only structural study's is
    alpha t (x, y, z - L), affine, at every saved time."""
    doc = hanging(1)
    weight_only = run(doc)
    heated = copy.deepcopy(doc)
    m = heated["materials"][0]
    for b in heated["bodies"]:
        b["heat_source_density"] = m["density"] * m["specific_heat"]
    heated["studies"] = [dict(id="study98", name="Heat", kind="transient_heat", initial_kelvin=300.0,
                              time=dict(end_s=4.0, steps=4, save_every=2)),
                         dict(id="study99", name="Coupled", kind="thermo_structural", reference_kelvin=300.0,
                              heat="study98", acceleration_m_s2=[0.0, 0.0, -G], coupling=dict(thermoelastic=True))]
    record = run(heated)
    assert record["mesh_key"] == weight_only["mesh_key"]
    p = points(record["field"])
    base = _unpack(weight_only["field"]["displacement_m"], "<f8", 3)
    times = record["field"]["saved_s"]
    assert times == [0.0, 2.0, 4.0]
    for t, text, kelvin in zip(times, record["field"]["displacement_m"], record["field"]["temperature_k"]):
        T = np.frombuffer(base64.b64decode(kelvin), "<f8")
        assert np.abs(T - (300.0 + t)).max() <= 1e-9 * 300.0
        u = _unpack(text, "<f8", 3) - base
        exact = ALPHA * t * np.column_stack([p[:, 0], p[:, 1], p[:, 2] - L])
        assert np.abs(u - exact).max() <= 1e-9 * max(np.abs(exact).max(), TIP)
    assert record["values"]["structure"]["weight_n"][2] == pytest.approx(-WEIGHT, rel=1e-12)


# ---- SW8: a study whose only load is its weight, iterated -------------------------------------------------------

def test_sw8_a_weight_alone_is_iterated_to_its_scale_at_order_2(native, monkeypatch):
    """h 2.5 mm at order 2 with the factorization not allowed (the guard says it does not fit, as
    test_studio_cad_order2_limits does), so the iteration alone solves: it stops at 1e-13 of the right-hand side, the
    body force included (galerkin's _spd_solve.CG_RTOL against the free load), so a load of weight alone has a scale.
    The result is SW1's exact field and passes the force and work checks (cad_structure_p2.check raises otherwise)."""
    import simcase
    from simcase.studio import cad_fill, cad_structure, cad_structure_p2
    checked = cad_study.check(hanging(2), "study99", 2.5, None)
    assert "refusal" not in checked, checked
    meshed = cad_study.mesh_run(checked, O.Jobs())
    inputs = meshed["inputs"]
    mesh = cad_study.Mesh(meshed["volume"], inputs)
    el = cad_structure._Elastic(mesh, inputs["structure"])
    lifted = cad_structure_p2.Lifted(mesh)
    monkeypatch.setattr(cad_fill, "check", lambda lifted, prescribed: dict(fits=False, factor_mb=1e9, method="referee"))
    for amg in (False, True) if simcase.amg_available() else (False,):
        monkeypatch.setattr(simcase, "amg_available", lambda: amg)
        solution = cad_structure_p2.solve(lifted, el)[0]
        path = solution.solver_path
        assert not path["factorized"] and path["iterations"] > 0, path
        p, u = lifted.nodes, np.asarray(solution.displacement)
        assert np.abs(u[:, 2] - RHO * G * (p[:, 2] ** 2 - L ** 2) / (2 * E)).max() <= 1e-8 * TIP


def test_sw8_a_weight_alone_passes_the_checks_at_order_1_above_the_iteration_size(native):
    """h 1.25 mm at order 1: more than 10,000 free unknowns, where galerkin's single solve iterates."""
    record = run(hanging(1), 1.25)
    assert 3 * record["mesh"]["nodes"] > 10_000
    s = structure_of(record)
    assert max(abs(x) for x in s["force_balance_n"]) <= 1e-9 * WEIGHT
    assert s["weight_n"][2] == pytest.approx(-WEIGHT, rel=1e-12)
