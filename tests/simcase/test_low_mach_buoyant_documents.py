# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.low_mach_buoyant2d``: natural convection of an ideal gas with large temperature differences, as a document.

The criteria were registered before the kind was written. D1: the document solves what the engine solves, bit for bit. D2 (slow):
the published cavity of Le Quere et al. at Ra 1e6 and epsilon 0.6 with Sutherland's viscosity, Nu within 0.2 % of 8.6866 and
P/P_0 within 0.1 % of 0.924487. D3: at epsilon 0.005 the kind agrees with ``thermal.buoyant2d``, Nu within 1e-4 and the velocity
within 1 %. D5: without gravity the pressure is P_fill (T_h - T_c) / (T_fill ln(T_h / T_c)) within 1e-6, and the wall temperatures of
two gaps and a pane are those of the resistances in series. D6: the vented document at a sealed run's pressure gives its fields. D7:
each refusal names its code and place. D8: every warning of the engine has a code."""

import copy
import inspect
import json
import math
import re

import numpy as np
import pytest
from galerkin import _buoyant_flow_common, low_mach_buoyant_flow
from galerkin.property_laws import SutherlandLaw

import simcase
from simcase import Document, buoyant2d
from simcase import low_mach_buoyant2d as kind
from simcase.diagnostics import DocumentError
from simcase.low_mach_buoyant_examples import LOW_MACH_HOT_WALL_GAP

R, CP, PR, G = 287.0, 1004.5, 0.71, 9.81
ENTRY = "physics.convection"
STILL = ["0 m/s", "0 m/s"]
SUTHERLAND = {"model": "sutherland", "reference_value": "1.68e-5 Pa s", "reference_temperature": "273 K",
              "sutherland_temperature": "110.5 K", "temperature_range": ["200 K", "1000 K"]}


def box(width, height, hot, cold, *, viscosity="1.85e-5 Pa s", features=(), size="2 mm", gravity=G, fill=("101325 Pa", "293.15 K"),
        controls=None, walls=("left", "right", "bottom", "top"), **entry):
    """A sealed box of air, ``width`` by ``height`` mm, ``hot`` K on the left and ``cold`` K on the right."""
    return {"openphysics": "0.3", "name": "box",
            "geometry": {"version": 1, "components": {"box": {
                "dimension": "2d", "length_unit": "mm", "depth": "1 m",
                "domain": {"xmin": 0, "xmax": width, "ymin": 0, "ymax": height}, "background": {"material": "air"},
                **({"features": list(features)} if features else {})}}},
            "materials": {"air": {"dynamic_viscosity": viscosity, "specific_gas_constant": f"{R} J/(kg K)",
                                  "specific_heat_capacity": f"{CP} J/(kg K)", "prandtl_number": PR, "source": "test"},
                          **({"glass": {"thermal_conductivity": "1.4 W/(m K)", "source": "test"}} if features else {})},
            "physics": {"convection": {"type": kind.TYPE, "fill_absolute_pressure": fill[0], "fill_temperature": fill[1],
                                       "gravitational_acceleration": ["0 m/s^2", f"{-gravity} m/s^2"],
                                       "flow": {"prescribed_velocity": {t: STILL for t in walls}},
                                       "prescribed_temperature": {"left": f"{hot!r} K", "right": f"{cold!r} K"}, **entry}},
            "mesh": {"element_size": size, **({"controls": controls} if controls else {})},
            "study": {"type": "single"}, "results": {"save_fields": True, "plots": False}}


def pane(x, w, h):
    return {"name": "pane", "type": "rect", "x": x, "y": 0, "w": w, "h": h, "material": "glass"}


#: two 10 mm gaps of air either side of a 2 mm pane
TWO_GAPS = box(22, 20, 400.0, 300.0, features=[pane(10, 2, 20)], size="2.5 mm")


def run(tree):
    return simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


def with_(tree, path, value):
    """A copy of ``tree`` with the dotted ``path`` set to ``value`` (None deletes it)."""
    out = copy.deepcopy(tree)
    *keys, last = path.split(".")
    node = out
    for k in keys:
        node = node[k]
    if value is None:
        del node[last]
    else:
        node[last] = value
    return out


def codes(result):
    return [d.code for d in result.warnings]


# ------------------------------------------------------------------------------------------------- D1 the engine

@pytest.mark.parametrize("tree, regions", [
    (box(23, 20, 500.0, 300.0, features=[pane(20, 3, 20)], viscosity=SUTHERLAND, size="2.5 mm",
         walls=("left", "bottom", "top")), ("background",)),
    (TWO_GAPS, ("background",))], ids=["gas and solid", "two gas parts"])
def test_d1_the_document_solves_what_the_engine_solves(tree, regions):
    result = run(tree)
    law = (1.85e-5 if isinstance(tree["materials"]["air"]["dynamic_viscosity"], str) else
           SutherlandLaw(reference_value=1.68e-5, reference_temperature=273.0, sutherland_temperature=110.5,
                         temperature_range=(200.0, 1000.0)))
    held = {t: float(v.split()[0]) for t, v in tree["physics"]["convection"]["prescribed_temperature"].items()}
    walls = [t for t in ("left", "right", "bottom", "top") if t in result.engine.fluid_mesh.boundary_edges]
    engine = low_mach_buoyant_flow.solve_low_mach_buoyant_flow(
        result.mesh, fluid_regions=regions, dynamic_viscosity=law, specific_heat_capacity=CP, specific_gas_constant=R,
        reference_temperature=293.15, gravitational_acceleration=(0.0, -G), thermal_conductivity={"pane": 1.4}, prandtl_number=PR,
        fill_absolute_pressure=101325.0, fill_temperature=293.15, prescribed_velocity={t: (0.0, 0.0) for t in walls},
        prescribed_temperature=held)
    for name in ("velocity", "velocity_edges", "pressure", "temperature", "density"):
        assert np.array_equal(getattr(result.engine, name), getattr(engine, name)), name
    assert result.engine.thermodynamic_pressure == engine.thermodynamic_pressure and result.engine.mass == engine.mass
    arrays, rates = result.arrays(), result.heat_by_tag()
    assert np.array_equal(arrays["mass_density"], engine.density)
    assert len(engine.fluid_parts) == (2 if tree is TWO_GAPS else 1)
    assert dict(result.engine.heat_rate_per_depth) == dict(engine.heat_rate_per_depth)
    for tag in held:                                    # the summary's, summed over the boundary's points in another order
        assert rates[tag] == pytest.approx(engine.heat_rate_per_depth[tag], rel=1e-12)


def test_two_gases_that_give_their_conductivity_in_two_forms():
    """The engine takes one form for all of the gas; a Prandtl number beside another gas's constant k becomes k(T) = mu(T) c_p / Pr."""
    tree = copy.deepcopy(TWO_GAPS)
    tree["geometry"]["components"]["box"]["features"].append(
        {"name": "argon_gap", "type": "rect", "x": 12, "y": 0, "w": 10, "h": 20, "material": "argon"})
    tree["materials"]["air"]["dynamic_viscosity"] = SUTHERLAND
    argon = {"dynamic_viscosity": "2.23e-5 Pa s", "specific_gas_constant": "208.1 J/(kg K)", "specific_heat_capacity": "520 J/(kg K)",
             "source": "test"}
    tree["materials"]["argon"] = {**argon, "prandtl_number": 0.66}
    one = run(tree)
    tree["materials"]["argon"] = {**argon, "thermal_conductivity": f"{2.23e-5 * 520 / 0.66!r} W/(m K)"}
    two = run(tree)
    assert two.prepared.kwargs["prandtl_number"] is None and one.prepared.kwargs["prandtl_number"] is not None
    assert np.abs(np.asarray(one.engine.temperature) - np.asarray(two.engine.temperature)).max() <= 1e-7
    assert two.engine.thermodynamic_pressure == pytest.approx(one.engine.thermodynamic_pressure, rel=1e-9)
    # each part keeps its own gas: the mass at the fill state
    masses = dict(zip([p["regions"][0] for p in two.engine.fluid_parts], two.engine.mass))
    assert masses["argon_gap"] / masses["background"] == pytest.approx(R / 208.1, rel=1e-12)


# ------------------------------------------------------------------------------------- D2 the published cavity (slow)

def le_quere(ra, epsilon, viscosity=SUTHERLAND, near=200, far=40, reach=0.1):
    """The square cavity of Le Quere et al. (2005): T_0 600 K, P_0 101325 Pa, Pr 0.71, its side from the Rayleigh number."""
    t0, p0 = 600.0, 101325.0
    mu0 = 1.68e-5 * (t0 / 273.0) ** 1.5 * (273.0 + 110.5) / (t0 + 110.5)
    rho0, hot, cold = p0 / (R * t0), t0 * (1 + epsilon), t0 * (1 - epsilon)
    side = (ra * t0 * mu0**2 / (PR * G * rho0**2 * (hot - cold))) ** (1 / 3)
    mm = round(side * 1e3, 6)
    grade = [{"select": s, "near": f"{mm / near:.6f} mm", "far": f"{mm / far:.6f} mm", "refinement_distance": f"{reach * mm:.6f} mm"}
             for s in ("left", "right")]
    tree = box(mm, mm, hot, cold, viscosity=viscosity, size=f"{mm / far:.6f} mm", fill=("101325 Pa", "600 K"),
               controls=grade)
    return tree, mu0 * CP / PR * (hot - cold), p0


@pytest.mark.slow
def test_d2_the_published_cavity_at_ra_1e6_and_epsilon_0_6():
    tree, scale, p0 = le_quere(1e6, 0.6)
    result = run(tree)
    rates, ratio = result.heat_by_tag(), result.engine.thermodynamic_pressure[0] / p0
    hot, cold = rates["left"] / scale, -rates["right"] / scale
    print(f"D2: {len(result.mesh.triangles)} triangles, Nu {hot:.5f} ({hot / 8.6866 - 1:+.2e}) and {cold:.5f} ({cold / 8.6866 - 1:+.2e}), "
          f"P/P0 {ratio:.6f} ({ratio / 0.924487 - 1:+.2e}), warnings {codes(result)}")
    assert len(result.mesh.triangles) <= 25000
    assert abs(hot / 8.6866 - 1) <= 2e-3 and abs(cold / 8.6866 - 1) <= 2e-3
    assert abs(ratio / 0.924487 - 1) <= 1e-3
    assert not [c for c in codes(result) if c.startswith("W-")]


# --------------------------------------------------------------------------------------- D3 small temperature differences

def pair(epsilon, ra=1e4, size=14):
    """The same square cavity as a document of this kind and of thermal.buoyant2d, constant mu and k."""
    t0, p0, mu = 300.0, 101325.0, 1.85e-5
    rho0, hot, cold = p0 / (R * t0), t0 * (1 + epsilon), t0 * (1 - epsilon)
    mm = round(1e3 * (ra * t0 * mu**2 / (PR * G * rho0**2 * (hot - cold))) ** (1 / 3), 6)
    gas = box(mm, mm, hot, cold, size=f"{mm / size:.6f} mm", fill=("101325 Pa", "300 K"))
    k = f"{mu * CP / PR!r} W/(m K)"
    del gas["materials"]["air"]["prandtl_number"]
    gas["materials"]["air"]["thermal_conductivity"] = k
    boussinesq = copy.deepcopy(gas)
    boussinesq["materials"]["air"] = {"dynamic_viscosity": f"{mu} Pa s", "mass_density": f"{rho0!r} kg/m^3", "thermal_conductivity": k,
                                      "specific_heat_capacity": f"{CP} J/(kg K)", "source": "test",
                                      "isobaric_expansion_coefficient": f"{1 / t0!r} 1/K"}
    entry = boussinesq["physics"]["convection"]
    entry.update(type="thermal.buoyant2d", reference_temperature="300 K")
    del entry["fill_absolute_pressure"], entry["fill_temperature"]
    return run(gas), run(boussinesq)


def difference(gas, boussinesq):
    """The relative differences of the heat rate and, over the largest speed, of the velocity."""
    heat = abs(gas.heat_by_tag()["left"] / boussinesq.heat_by_tag()["left"] - 1)
    u, v = np.asarray(gas.engine.velocity), np.asarray(boussinesq.engine.velocity)
    return heat, float(np.max(np.linalg.norm(u - v, axis=1)) / np.max(np.linalg.norm(v, axis=1)))


def test_d3_at_small_differences_the_kind_agrees_with_the_boussinesq_kind():
    gas, boussinesq = pair(0.005)
    heat, velocity = difference(gas, boussinesq)
    print(f"D3: heat rate {heat:.2e}, velocity {velocity:.2e}")
    assert np.array_equal(gas.mesh.nodes, boussinesq.mesh.nodes)
    assert heat <= 1e-4 and velocity <= 1e-2
    # their limits, not their common mistakes: at rest neither would differ
    assert boussinesq.heat_by_tag()["left"] > 1.5 * 3.0 * 1.85e-5 * CP / PR


# ------------------------------------------------------------------------------------------------- D5 no gravity

def test_d5_the_pressure_of_a_conducting_gap():
    result = run(box(10, 20, 400.0, 300.0, gravity=0.0, size="2.5 mm"))
    expected = 101325.0 * 100.0 / (293.15 * math.log(4 / 3))
    assert result.engine.thermodynamic_pressure[0] == pytest.approx(expected, rel=1e-6)
    part = result.summary()["gas_parts"][0]
    assert result.engine.mass[0] == pytest.approx(result.engine.fill_mass[0], rel=1e-12)
    assert float(part["pressure_change_from_fill"]["value"]) == pytest.approx(expected - 101325.0, rel=1e-5)
    assert float(part["mass_per_depth"]["value"]) == pytest.approx(101325.0 * 2e-4 / (R * 293.15), rel=1e-12)
    # sigma (400^4 - 300^4) = 992 W/m^2, over the hot wall alone 20 mm of it and part of the two insulated sides
    left_out = part["radiation_left_out"]
    assert float(left_out["black_wall_heat_flux"]["value"]) == pytest.approx(992.3, abs=0.1)
    k = 1.85e-5 * CP / PR
    assert float(left_out["heat_rate_taken_from_walls_per_depth"]["value"]) == pytest.approx(k * 100 / 0.01 * 0.02, rel=1e-9)
    wall = 5.670374419e-8 * ((400**5 - 300**5) / 5 / 100 - 300**4)                        # mean over a side, linear temperature
    assert float(left_out["largest_heat_rate_per_depth"]["value"]) == pytest.approx(992.3 * 0.02 + 2 * 0.01 * wall, rel=1e-4)
    assert codes(result) == ["I-RADIATION-LEFT-OUT"]


def test_d5_two_gaps_and_a_pane_are_resistances_in_series():
    still = with_(TWO_GAPS, f"{ENTRY}.gravitational_acceleration", ["0 m/s^2", "0 m/s^2"])
    k = 1.85e-5 * CP / PR
    gap, glass = 0.01 / k, 0.002 / 1.4
    flux = 100.0 / (2 * gap + glass)
    warm, cool = 400.0 - flux * gap, 300.0 + flux * gap
    expected = [101325.0 * (a - b) / (293.15 * math.log(a / b)) for a, b in ((400.0, warm), (cool, 300.0))]
    result = run(still)
    x, T = np.asarray(result.mesh.nodes)[:, 0], np.asarray(result.engine.temperature)
    for at, value in ((0.010, warm), (0.012, cool)):
        assert np.abs(T[:len(x)][np.abs(x - at) < 1e-9] - value).max() <= 1e-6 * 100
    order = np.argsort([x[np.asarray(result.engine.fluid_nodes)[p["nodes"]]].mean() for p in result.engine.fluid_parts])
    assert np.asarray(result.engine.thermodynamic_pressure)[order] == pytest.approx(expected, rel=1e-6)
    # filled at the cold wall's temperature instead: the same temperatures, another pressure and mass
    other = run(with_(still, f"{ENTRY}.fill_temperature", "300 K"))
    assert np.abs(np.asarray(other.engine.temperature) - T).max() <= 1e-9 * 100
    scale = 293.15 / 300.0
    assert other.engine.thermodynamic_pressure == pytest.approx([p * scale for p in result.engine.thermodynamic_pressure], rel=1e-9)
    assert other.engine.mass == pytest.approx([m * scale for m in result.engine.mass], rel=1e-9)


def test_the_units_of_the_fill_state_convert():
    entry = Document.from_dict(box(10, 20, 400.0, 300.0, fill=("1.01325 bar", "20 degC"))).si["physics"]["convection"]
    assert (entry["fill_absolute_pressure"], entry["fill_temperature"]) == (101325.0, 293.15)
    # a vessel far from atmospheric pressure, as the page writes it
    vessel = Document.from_dict(box(10, 20, 400.0, 300.0, fill=({"value": "70 bar", "accept": {"W-MAGNITUDE": "helium vessel"}}, "20 degC")))
    assert vessel.si["physics"]["convection"]["fill_absolute_pressure"] == 7e6
    assert [d.acknowledged for d in vessel.diagnostics if d.code == "W-MAGNITUDE"] == ["helium vessel"]


# ------------------------------------------------------------------------------------------------- D6 vented

def test_d6_a_vented_enclosure_at_the_sealed_pressure():
    sealed_tree = box(20, 20, 500.0, 300.0, viscosity=SUTHERLAND, size="2.5 mm")
    sealed = run(sealed_tree)
    tree = with_(with_(sealed_tree, f"{ENTRY}.fill_absolute_pressure", None), f"{ENTRY}.fill_temperature", None)
    tree["physics"]["convection"].update(thermodynamic_pressure=f"{sealed.engine.thermodynamic_pressure[0]!r} Pa",
                                         reference_temperature="293.15 K")
    vented = run(tree)
    for name in ("velocity", "pressure", "temperature", "density"):
        a, b = np.asarray(getattr(sealed.engine, name)), np.asarray(getattr(vented.engine, name))
        assert np.abs(a - b).max() <= 1e-9 * np.ptp(a), name
    part = vented.summary()["gas_parts"][0]
    assert part["sealed"] is False and part["pressure_change_from_fill"] is None and part["fill_mass_per_depth"] is None
    assert "thermodynamic_pressure" in kind.summary_text(vented.doc)


# ------------------------------------------------------------------------------------------------- D7 refusals

SMALL = box(10, 10, 400.0, 300.0)
AIR = "materials.air"


@pytest.mark.parametrize("changes, code, path", [
    ({f"{AIR}.mass_density": "1.2 kg/m^3"}, "E-CONTRACT", f"{AIR}.mass_density"),
    ({f"{AIR}.isobaric_expansion_coefficient": "0.0034 1/K"}, "E-CONTRACT", f"{AIR}.isobaric_expansion_coefficient"),
    ({f"{AIR}.specific_gas_constant": None}, "E-PROPERTY-MISSING", f"{AIR}.specific_gas_constant"),
    ({f"{AIR}.specific_heat_capacity": None}, "E-PROPERTY-MISSING", f"{AIR}.specific_heat_capacity"),
    ({f"{AIR}.specific_heat_capacity": "physmat:dry_air_vs_temperature"}, "E-CONTRACT", f"{AIR}.specific_heat_capacity"),
    ({f"{AIR}.prandtl_number": None}, "E-PROPERTY-MISSING", f"{AIR}.prandtl_number"),
    ({f"{AIR}.thermal_conductivity": "0.026 W/(m K)"}, "E-CONTRACT", f"{AIR}.thermal_conductivity"),
    ({f"{AIR}.dynamic_viscosity": None}, "E-PROPERTY-MISSING", "materials"),
    # a molar gas constant, and one in kJ
    ({f"{AIR}.specific_gas_constant": "8.314 kJ/(kg K)"}, "E-DOMAIN", f"{AIR}.specific_heat_capacity"),
    ({f"{AIR}.specific_heat_capacity": "700 J/(kg K)"}, "E-DOMAIN", f"{AIR}.specific_heat_capacity"),
    ({f"{ENTRY}.fill_temperature": None}, "E-KEY-MISSING", f"{ENTRY}.fill_temperature"),
    ({f"{ENTRY}.fill_absolute_pressure": None}, "E-KEY-MISSING", f"{ENTRY}.fill_absolute_pressure"),
    ({f"{ENTRY}.thermodynamic_pressure": "1 atm"}, "E-OVERDETERMINED", f"{ENTRY}.thermodynamic_pressure"),
    ({f"{ENTRY}.thermodynamic_pressure": "1 atm", f"{ENTRY}.fill_absolute_pressure": None, f"{ENTRY}.fill_temperature": None},
     "E-KEY-MISSING", f"{ENTRY}.reference_temperature"),
    ({f"{ENTRY}.fill_absolute_pressure": "0 Pa"}, "E-DOMAIN", f"{ENTRY}.fill_absolute_pressure"),
    ({f"{ENTRY}.flow.traction": {"top": ["0 Pa", "0 Pa"]}}, "E-CONTRACT", f"{ENTRY}.flow.traction"),
    ({f"{ENTRY}.flow.prescribed_velocity.top": None}, "E-KEY-MISSING", f"{ENTRY}.flow.prescribed_velocity"),
    ({f"{ENTRY}.flow.prescribed_velocity.top": ["0 m/s", "-0.1 m/s"]}, "E-CONTRACT", f"{ENTRY}.flow.prescribed_velocity.top"),
    ({f"{ENTRY}.prescribed_temperature.right": "0 K"}, "E-DOMAIN", f"{ENTRY}.prescribed_temperature.right"),
    ({f"{ENTRY}.model": "boussinesq"}, "E-CONTRACT", f"{ENTRY}.model"),
    ({f"{AIR}.dynamic_viscosity": SUTHERLAND, f"{ENTRY}.prescribed_temperature.left": "1100 K"}, "E-OUTSIDE-VALID",
     f"{ENTRY}.prescribed_temperature.left"),
    ({f"{AIR}.dynamic_viscosity": {**SUTHERLAND, "temperature_range": ["900 K", "200 K"]}}, "E-DOMAIN",
     f"{AIR}.dynamic_viscosity.temperature_range"),
    ({f"{AIR}.dynamic_viscosity": {k: v for k, v in SUTHERLAND.items() if k != "sutherland_temperature"}}, "E-KEY-MISSING",
     f"{AIR}.dynamic_viscosity.sutherland_temperature"),
], ids=lambda v: None if not isinstance(v, dict) else " ".join(k.split(".")[-1] for k in v))
def test_d7_refusals_name_their_code_and_place(changes, code, path):
    tree = SMALL
    for at, value in changes.items():
        tree = with_(tree, at, value)
    with pytest.raises(DocumentError) as error:
        run(tree)
    found = [(d.code, d.path) for d in error.value.diagnostics] or [(error.value.code, error.value.path)]
    assert (code, path) in found, found
    assert "do-nothing" not in str(error.value)                 # the traction advice of the open kinds


def test_d7_helium_and_a_lid_are_taken():
    helium = with_(with_(SMALL, f"{AIR}.specific_heat_capacity", "5193 J/(kg K)"), f"{AIR}.specific_gas_constant", "2077 J/(kg K)")
    Document.from_dict(helium).validate()
    lid = with_(SMALL, f"{ENTRY}.flow.prescribed_velocity.top", ["0.01 m/s", "0 m/s"])
    result = run(lid)
    assert result.engine.mass[0] == pytest.approx(result.engine.fill_mass[0], rel=1e-12)


@pytest.mark.parametrize("kind_name", ["thermal.buoyant2d", "thermal.transient_buoyant2d"])
def test_sutherland_is_refused_where_nothing_reads_it(kind_name):
    tree = with_(with_(SMALL, f"{AIR}.dynamic_viscosity", SUTHERLAND), f"{ENTRY}.type", kind_name)
    with pytest.raises(DocumentError) as error:
        Document.from_dict(tree)
    found = {d.path: d.message for d in error.value.diagnostics}
    assert kind.TYPE in found[f"{AIR}.dynamic_viscosity"]


# ------------------------------------------------------------------------------------------------- D8 warnings

def first_words():
    """The first words, up to the colon, of every warning the engine and its shared part write."""
    text = (inspect.getsource(low_mach_buoyant_flow._assemble_result) if hasattr(low_mach_buoyant_flow, "_assemble_result")
            else inspect.getsource(low_mach_buoyant_flow)) + inspect.getsource(_buoyant_flow_common)
    return {m.group(1) for m in re.finditer(r'(?:warnings|out)\.append\(f?"([^":{]+):', text)}


def test_d8_every_warning_of_the_engine_has_a_code():
    from physmat.units import DIAGNOSTIC_CODES
    words = first_words() - {"non-Boussinesq"}                               # the low-Mach engine drops it
    assert {"low-Mach assumption", "gas density", "heat balance", "turbulence likely"} <= words
    for text in words:
        code, _place = kind.warning_code(text + ": x")
        assert code != buoyant2d.ENGINE_WARNING and "simcase.low_mach_buoyant2d" in DIAGNOSTIC_CODES[code]["raised_by"], text
    assert kind.warning_code("something new: x") == (buoyant2d.ENGINE_WARNING, "")


def test_d8_the_engine_s_warnings_reach_the_document():
    tree = with_(SMALL, f"{ENTRY}.fill_absolute_pressure", "101.325 Pa")                # kPa written as Pa
    result = run(tree)
    found = {d.code: d.path for d in result.warnings}
    assert found["W-LOW-MACH-GAS-DENSITY"] == f"{ENTRY}.fill_absolute_pressure"
    accepted = with_(tree, f"{ENTRY}.accept", {"W-LOW-MACH-GAS-DENSITY": "a rough vacuum"})
    assert [d.acknowledged for d in run(accepted).doc.diagnostics if d.code == "W-LOW-MACH-GAS-DENSITY"] == ["a rough vacuum"]
    wide = run(box(10, 10, 1000.0, 200.0, gravity=0.0))
    assert "W-LOW-MACH-RANGE" in codes(wide)


def upright(width, height, bottom, top, **more):
    """A box heated and cooled at the bottom and the top, its sides insulated."""
    tree = box(width, height, 0.0, 0.0, **more)
    tree["physics"]["convection"]["prescribed_temperature"] = {"bottom": f"{bottom!r} K", "top": f"{top!r} K"}
    return tree


def fast_lid():
    # a lid at 50 m/s over 10 mm of a very viscous gas: Mach 0.14
    return with_(box(10, 10, 300.0, 301.0, viscosity="1 Pa s", size="2.5 mm"), f"{ENTRY}.flow.prescribed_velocity.top", ["50 m/s", "0 m/s"])


@pytest.mark.parametrize("tree, code, path", [
    (fast_lid, "W-LOW-MACH-SPEED", f"{ENTRY}.gravitational_acceleration"),
    (lambda: upright(10000, 100000, 300.0, 301.0, viscosity="1000 Pa s", size="5000 mm"), "W-LOW-MACH-HYDROSTATIC",
     f"{ENTRY}.gravitational_acceleration"),
    (lambda: box(20, 20, 500.0, 300.0, size="6 mm"), "W-LOW-MACH-HEAT-BALANCE", "mesh.element_size"),
    # 287 K beside a 300 K wall, with a heat balance that closes
    (lambda: with_(box(40, 40, 500.0, 300.0, size="12 mm"), f"{ENTRY}.stabilization", "none"), "W-TEMPERATURE-OUTSIDE-DATA",
     "mesh.element_size"),
    (lambda: upright(2500, 2500, 300.0, 300.1, size="250 mm"), "W-TURBULENCE-LIKELY", f"{ENTRY}.gravitational_acceleration"),
    (lambda: upright(20, 20, 320.0, 300.0), "W-REST-ABOVE-ONSET", f"{ENTRY}.flow"),
    (lambda: box(20, 20, 300.00000001, 300.0), "W-ROUNDING-RESOLUTION", f"{ENTRY}.prescribed_temperature"),
], ids=["speed", "hydrostatic", "heat balance", "outside its data", "turbulence", "rest", "rounding"])
def test_d8_each_warning_is_raised_by_a_document(tree, code, path):
    result = run(tree())
    assert (code, path) in [(d.code, d.path) for d in result.warnings], codes(result)
    assert not any("buoyant_flow.solve_buoyant_flow" in d.message for d in result.warnings)


@pytest.mark.parametrize("material, hot, noted", [("physmat:fused_silica", 400.0, True), ("glass", 400.0, False), (None, None, False)],
                         ids=["library", "document value", "library at its own temperature"])
def test_a_library_solid_away_from_its_constant_s_temperature_is_noted(material, hot, noted):
    import physmat
    at = float(physmat.material("fused_silica").properties["thermal_conductivity"].reference_temperature)
    tree = box(12, 4, hot or at + 0.5, 300.0 if hot else at - 0.5, features=[pane(10, 2, 4)], size="4 mm", gravity=0.0,
               walls=("left", "bottom", "top"))
    tree["geometry"]["components"]["box"]["features"][0]["material"] = material or "physmat:fused_silica"
    said = [d for d in run(tree).warnings if d.code == "I-LIBRARY-TEMPERATURE"]
    assert len(said) == noted
    if noted:
        assert said[0].path == "materials.physmat:fused_silica" and f"constant at {at:g} K" in said[0].message
        assert "this solid is at 300 to 30" in said[0].message


@pytest.mark.parametrize("beta, named", [("0.003411 1/K", True), ("2.1e-4 1/K", False)], ids=["a gas", "a liquid"])
def test_the_boussinesq_warning_names_the_kind_for_a_gas_only(beta, named):
    from simcase.examples import EXAMPLES
    tree = copy.deepcopy(EXAMPLES["buoyant_cavity"])
    tree["materials"]["air"]["isobaric_expansion_coefficient"] = beta
    tree["mesh"]["element_size"] = "12.5 mm"
    entry = tree["physics"]["convection"]
    entry["gravitational_acceleration"] = ["0 m/s^2", "-0.01 m/s^2"]
    entry["prescribed_temperature"] = {"left": "353.15 K", "right": "293.15 K"} if named else {"left": "893.15 K", "right": "293.15 K"}
    result = run(tree)
    message, = [d.message for d in result.warnings if d.code == "W-NON-BOUSSINESQ"]
    assert "galerkin." not in message
    assert ("solves this enclosure" in message) is named and kind.TYPE in message
    assert ("ideal gases in closed parts only" in message) is not named
    later = buoyant2d.ideal_gas_advice(result.engine.warnings[0], result.prepared, transient=True)
    assert "steady" in later


# ------------------------------------------------------------------------------------------------- D9, D10 and the outputs

def test_d9_a_double_pane_at_twenty_kelvin_draws_no_warning():
    result = run(box(16, 60, 293.15, 273.15, viscosity="physmat:dry_air_vs_temperature", size="2 mm",
                     fill=("101325 Pa", "283.15 K")))
    assert codes(result) == ["I-RADIATION-LEFT-OUT"]


def test_the_shipped_example_and_its_files(tmp_path):
    # on a coarser mesh, which the heat balance reports; test_units_closure.py runs the example as shipped
    result = run(with_(LOW_MACH_HOT_WALL_GAP, "mesh.element_size", "5 mm"))
    assert set(codes(result)) == {"I-CONTINUATION", "I-RADIATION-LEFT-OUT", "W-LOW-MACH-HEAT-BALANCE"} - (
        set() if len(result.engine.continuation) > 1 else {"I-CONTINUATION"})
    summary = result.summary()
    part = summary["gas_parts"][0]
    assert part["sealed"] and float(part["thermodynamic_pressure"]["value"]) == result.engine.thermodynamic_pressure[0]
    assert float(part["minimum_mass_density"]["value"]) < 0.62 * float(part["maximum_mass_density"]["value"])
    result.save(tmp_path / "out")
    saved = np.load(tmp_path / "out" / "fields.npz")
    assert np.array_equal(saved["mass_density"], result.engine.density)
    assert json.loads((tmp_path / "out" / "summary.json").read_text())["physics_type"] == kind.TYPE
    # the gas's extremes are at the walls, and P / (R T) there is the density
    T = np.asarray(result.engine.temperature)
    rho = result.engine.thermodynamic_pressure[0] / (R * T.max())
    assert float(part["minimum_mass_density"]["value"]) == pytest.approx(rho, rel=1e-12)
