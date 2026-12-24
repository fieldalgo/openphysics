# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-MATERIAL-PAIR``: properties that no ordinary uniform material has together (docs/packages/simcase/document_format.md)."""

import copy
import json
from pathlib import Path

import physmat
import pytest

from simcase import Document
from simcase import material_pairs as mp
from simcase.diagnostics import exit_code

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
CODE = "W-MATERIAL-PAIR"
NAMES = {"E": mp.E, "G": mp.G, "nu": mp.NU, "c": mp.C, "cv": mp.CV, "k": mp.K, "a": mp.ALPHA, "s": mp.SIGMA, "S": mp.SEEBECK,
         "Y": mp.YIELD, "v": mp.SPEED}


def record(**values):
    return {NAMES[k]: (v, v) for k, v in values.items()}


STEEL = {"youngs_modulus": "200 GPa", "poisson_ratio": 0.0, "mass_density": "7800 kg/m^3"}


def bar(**changes):
    d = json.loads((EXAMPLES / "explicit_bar_impact.json").read_text(encoding="utf-8"))
    d["materials"]["steel"] = {**STEEL, **changes}
    return d


def found(d):
    return [x for x in Document.from_dict(d).diagnostics if x.code == CODE]


@pytest.mark.parametrize("key, slip, right", [("mass_density", "7.8 kg/m^3", "7800 kg/m^3"),
                                              ("youngs_modulus", "200 MPa", "200000000000 Pa")])
def test_a_steel_with_a_wrong_unit_is_told_with_the_value_that_mends_it(key, slip, right):
    d, = found(bar(**{key: slip}))
    assert d.path == f"materials.steel.{key}" and d.severity == "warning" and d.acknowledged is None
    assert "speed of sound in this solid" in d.message and [s.value for s in d.suggestions] == [right]
    assert exit_code([d], strict=True) == 3
    assert not found(bar(**{key: right}))


def test_the_message_gives_the_speed_and_both_ways_to_mend_it():
    d, = found(bar(mass_density="7.8 kg/m^3"))
    assert "is 160100 m/s; ordinary uniform materials have 5 to 25000 m/s." in d.message
    assert "Is mass_density 7800 kg/m^3 or youngs_modulus 2e+08 Pa meant?" in d.message


@pytest.mark.parametrize("key, other", [("mass_density", "youngs_modulus"), ("youngs_modulus", "mass_density")])
def test_it_is_accepted_on_either_value_of_the_combination(key, other):
    values = {"mass_density": "7.8 kg/m^3", "youngs_modulus": "200 GPa"}
    values[key] = {"value": values[key], "accept": {CODE: "a model material"}}
    d = Document.from_dict(bar(**values))
    told, = [x for x in d.diagnostics if x.code == CODE]
    assert told.acknowledged == "a model material"
    assert not [x for x in d.diagnostics if x.code == "I-ACCEPT-UNUSED"]
    assert exit_code([told], strict=True) == 0


def test_a_value_that_is_told_on_its_own_is_not_told_again():
    for density in ("7.8e-3 kg/m^3", {"value": "7.8e-3 kg/m^3", "accept": {"W-MAGNITUDE": "a model material"}}):
        codes = [x.code for x in Document.from_dict(bar(mass_density=density)).diagnostics]
        assert "W-MAGNITUDE" in codes and CODE not in codes


# name, a real material's values, one slip that brings the combination out of its band
SLIPS = [
    ("rubber and its density", dict(E=2e6, G=1100), dict(E=2e9 * 1e3)),
    ("a dense solid is not as soft as rubber", dict(E=16e9, G=11340), dict(E=16e6)),
    ("copper, stiffness and heat", dict(E=120e9, k=398), dict(E=120e6)),
    ("stiffness and expansion", dict(E=200e9, a=1.7e-5), dict(a=1.7e-4)),
    ("invar", dict(a=1.2e-6, k=10), dict(a=1.2e-9)),
    ("yield, too high", dict(E=200e9, Y=250e6), dict(E=200e6)),
    ("yield, too low", dict(E=200e9, Y=250e6), dict(Y=250e3)),
    ("copper, density", dict(G=8960, c=385, k=398), dict(G=8.96)),
    ("a polymer's conductivity", dict(cv=1.8e6, k=0.2), dict(k=0.2e-3)),
    ("a metal's heat capacity", dict(cv=3.45e6, k=20), dict(cv=3.45e3)),
    ("a dense material's heat capacity", dict(G=7850, c=480), dict(c=48)),
    ("density of a conductor", dict(G=2700, k=237), dict(G=2.7)),
    ("air's viscosity", dict(nu=1.81e-5, G=1.2), dict(nu=1.81e-2)),
    ("water's viscosity", dict(nu=1e-3, G=998), dict(nu=1e-6)),
    ("supercritical fluid", dict(nu=5e-5, G=400), dict(nu=5e-8)),
    ("Prandtl number of water", dict(nu=1e-3, c=4182, k=0.6), dict(nu=1e-7)),
    ("Prandtl number of air", dict(nu=1.8e-5, G=1.2, c=1005, k=0.026), dict(k=0.0026 / 10)),
    ("speed of sound in air", dict(v=343, G=1.2), dict(v=343e3)),
    ("speed of sound in water, density", dict(v=1482, G=998), dict(v=343)),
    ("air as heavy as water", dict(v=343, G=1.2), dict(G=1200)),
    ("Wiedemann and Franz", dict(s=5.8e7, k=398), dict(k=0.398)),
    ("a good conductor's heat", dict(s=6e6, k=50), dict(k=5e4)),
    ("figure of merit", dict(S=2e-4, s=1e5, k=1.5), dict(S=2e-3)),
    ("a metal's density", dict(s=5.8e7, G=8960), dict(G=8.96)),
    ("a metal's stiffness", dict(s=5.8e7, E=120e9), dict(E=120e6)),
]


@pytest.mark.parametrize("name, real, slip", SLIPS, ids=[s[0] for s in SLIPS])
def test_each_combination_passes_the_real_material_and_tells_the_slip(name, real, slip):
    assert not mp.broken(record(**real))
    assert mp.broken(record(**{**real, **slip}))


# (values, inside) on both sides of every limit
EDGES = [
    (dict(E=5.001**2 * 1000, G=1000), True), (dict(E=4.999**2 * 1000, G=1000), False),
    (dict(E=2.499e4**2 * 1000, G=1000), True), (dict(E=2.501e4**2 * 1000, G=1000), False),
    (dict(E=701.0**2 * 5000, G=5000), True), (dict(E=699.0**2 * 5000, G=5000), False), (dict(E=699.0**2 * 4500, G=4500), True),
    (dict(E=5.01e8, k=50), True), (dict(E=4.99e8, k=50), False), (dict(E=4.99e8, k=49), True),
    (dict(E=1e11, a=0.99e-4), True), (dict(E=1e11, a=1.01e-4), False),
    (dict(a=2.01e-7, k=8), True), (dict(a=1.99e-7, k=8), False), (dict(a=1.99e-7, k=7.9), True),
    (dict(E=1e9, Y=2.99e8), True), (dict(E=1e9, Y=3.01e8), False), (dict(E=0.99e8, Y=3.01e8), True), (dict(E=1e9, Y=3.01e3), True), (dict(E=1e9, Y=2.99e3), False),
    (dict(cv=1e6, k=0.0101), True), (dict(cv=1e6, k=0.0099), False), (dict(cv=1e6, k=2990), True), (dict(cv=1e6, k=3010), False),
    (dict(cv=3.01e4, k=2), True), (dict(cv=2.99e4, k=2), False), (dict(cv=2.99e4, k=1.99), True),
    (dict(G=500, c=801), True), (dict(G=500, c=799), False), (dict(G=499, c=799), True),
    (dict(G=30.1, k=2), True), (dict(G=29.9, k=2), False), (dict(G=29.9, k=1.99), True),
    (dict(G=2, nu=2.99e-4), True), (dict(G=2, nu=3.01e-4), False), (dict(G=2, nu=3.01e-6), True), (dict(G=2, nu=2.99e-6), False),
    (dict(G=1.0, nu=0.05), True), (dict(G=100, nu=2.01e-6), True), (dict(G=100, nu=1.99e-6), False),
    (dict(G=600, nu=3.01e-5), True), (dict(G=600, nu=2.99e-5), False), (dict(G=599, nu=2.99e-5), True),
    (dict(nu=1e-3, c=1000, k=499), True), (dict(nu=1e-3, c=1000, k=501), False),
    (dict(nu=1e-5, c=1000, k=0.099, G=2), True), (dict(nu=1e-5, c=1000, k=0.101, G=2), False),
    (dict(nu=1e-5, c=1000, k=0.00201, G=2), True), (dict(nu=1e-5, c=1000, k=0.00199, G=2), False),
    (dict(v=50.1), True), (dict(v=49.9), False), (dict(v=1.19e4), True), (dict(v=1.21e4), False),
    (dict(v=401, G=900), True), (dict(v=399, G=900), False), (dict(v=399, G=899), True),
    (dict(v=1000, G=49), True), (dict(v=1500, G=49), False), (dict(v=70, G=0.0205), True), (dict(v=70, G=0.0203), False),
    (dict(s=1e5, k=0.0501), True), (dict(s=1e5, k=0.0499), False), (dict(s=0.99e5, k=0.0499), True),
    (dict(s=1e6, k=1990), True), (dict(s=1e6, k=2010), False), (dict(s=0.99e6, k=2010), True),
    (dict(S=1e-4, s=1e6, k=1.01), True), (dict(S=1e-4, s=1e6, k=0.99), False),
    (dict(s=2e6, G=201), True), (dict(s=2e6, G=199), False), (dict(s=1.99e6, G=199), True),
    (dict(s=2e6, E=5.01e8), True), (dict(s=2e6, E=4.99e8), False), (dict(s=1.99e6, E=4.99e8), True),
]


@pytest.mark.parametrize("values, inside", EDGES, ids=[f"{i}" for i in range(len(EDGES))])
def test_the_bands_are_where_the_page_says(values, inside):
    assert bool(mp.broken(record(**values))) is not inside


def test_a_temperature_table_is_told_only_when_all_of_it_is_outside():
    d = bar(mass_density="7.8 kg/m^3")
    assert found(d)
    r = record(G=8960, c=385)
    assert mp.broken({**r, mp.K: (1e-3, 2e-2)}) and not mp.broken({**r, mp.K: (1e-3, 1.0)})


def test_the_thermal_combinations_are_left_out_of_a_cryogenic_document():
    r = record(G=8960, c=7.0, k=4000)
    assert mp.broken(r) and not mp.broken(r, thermal=False)
    steel_at_4_kelvin = record(s=2e6, k=0.28)
    assert mp.broken(steel_at_4_kelvin) and not mp.broken(steel_at_4_kelvin, thermal=False)


def test_cold_vapour_is_no_slip():
    helium_at_5_kelvin = record(G=11.7, nu=1.4e-6)
    assert mp.broken(helium_at_5_kelvin) and not mp.broken(helium_at_5_kelvin, thermal=False)
    assert mp.broken(record(G=998, nu=1e-6), thermal=False)                      # a liquid is judged in the cold too


def test_the_message_allows_for_a_material_that_stands_for_several():
    """A winding taken as one material conducts current along the wires and little heat across them: right, and outside the band."""
    winding = record(s=3e7, k=0.8)
    text = mp._message(winding, mp.broken(winding), [])
    assert "ordinary uniform materials have 5e-07 to 0.002 V^2/K" in text
    assert "can be right for a homogenized winding, a filled polymer, a foam, a plasma" in text and '"accept"' in text


def test_a_cold_temperature_in_the_document_switches_them_off():
    d = json.loads((EXAMPLES / "thermoelectric_pulse_cooling.json").read_text(encoding="utf-8"))
    leg = d["materials"]["leg"]
    leg["thermal_conductivity"] = "15 W/(m K)"
    leg["volumetric_heat_capacity"] = "1.2e4 J/(m^3 K)"
    assert [x.path for x in found(d)] == ["materials.leg.thermal_conductivity"]
    text = json.dumps(d).replace('"300 K"', '"60 K"')
    assert '"60 K"' in text and not found(json.loads(text))


def test_a_library_material_is_not_a_slip_of_the_author():
    from types import SimpleNamespace
    values = {"youngs_modulus": 2e11, "mass_density": 7.85}
    resolved = SimpleNamespace(si={"materials": {"physmat:x": values}}, diagnostics=[], accepts={}, conversions={})
    assert not mp.check(resolved)
    resolved.conversions = {'materials["physmat:x"].mass_density': None}
    assert len(mp.check(resolved)) == 1


@pytest.mark.parametrize("name", mp.COMMON)
@pytest.mark.parametrize("size", [5e-324, 1e-300, 1e-160, 1.01e-40, 0.99e40, 1e160, 1e300, 1.7e308])
def test_no_size_of_a_value_stops_the_reading(name, size):
    from types import SimpleNamespace
    values = {**mp.COMMON, name: size}
    resolved = SimpleNamespace(si={"materials": {"x": values}}, diagnostics=[], accepts={},
                               conversions={f"materials.x.{n}": None for n in values})
    told = mp.check(resolved)
    assert len(told) <= (1 if mp.SMALLEST <= size <= mp.LARGEST else 0)


def test_an_anisotropic_solid_is_judged_by_its_stiffest_direction():
    tensor = [0.0] * 36
    tensor[0], tensor[35] = 139e9, 1.0
    assert mp._record({"elasticity_tensor": tensor, "mass_density": 7500.0})[mp.E] == (139e9, 139e9)


def test_properties_in_the_physics_entry_are_judged_too():
    d = json.loads((EXAMPLES / "thermoelastic_bar.json").read_text(encoding="utf-8"))
    entry = d["physics"]["bar"]
    assert not found(d)
    entry["youngs_modulus"] = "70 MPa"
    told, = found(d)
    assert told.path == "physics.bar.youngs_modulus"


def test_no_example_document_is_told():
    files, told = 0, []
    for path in sorted(EXAMPLES.glob("*.json")):
        d = json.loads(path.read_text(encoding="utf-8"))
        if "openphysics" in d:
            files += 1
            told += [(path.name, x.message) for x in found(copy.deepcopy(d))]
    assert files > 150 and not told


def test_no_material_of_the_library_is_told():
    keys = {"density": mp.G, "thermal_conductivity": mp.K, "specific_heat": mp.C, "youngs_modulus": mp.E,
            "thermal_expansion": mp.ALPHA, "electrical_conductivity": mp.SIGMA, "dynamic_viscosity": mp.NU}
    judged = 0
    for name in (*physmat.thermomechanical_names(), *physmat.electrical_names()):
        properties = physmat.material(name).properties
        r = {keys[k]: (abs(p.value),) * 2 for k, p in properties.items() if k in keys and isinstance(p.value, float) and p.value}
        judged += len(mp.pairs(r))
        assert not mp.broken(r), name
    assert judged > 60
