# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CELSIUS-AS-KELVIN`` on lists of temperatures, for every document kind.

The shared rule of ``simcase.checks`` warns on an absolute temperature written in K or mK below 150 K while another
temperature of the document is at least 250 K. It now reads the lists the reader converts (a tagged array, a short
list of quantity strings, a ``valid`` range ``[lo, hi]``) as well as the scalars:

- every element of a list counts for the 250 K;
- a list of prescribed temperatures (``prescribed_temperature.*``) warns when any element is below 150 K;
- a table's temperature axis (``temperature`` of a k(T), sigma(T) or Seebeck table, and the ``valid.temperature``
  ranges) warns only when every point is below 150 K, so that a cryogenic table that reaches room temperature
  stays silent beside a 300 K wall;
- one warning per list path, naming its elements below 150 K, with the list in degC as the suggestion;
- acknowledged by an ``accept`` on the list's value object, not by the physics entry's;
- a phase-change document, where the kind's own rule already warned at a list path, gets no second one there.

The criteria were registered before the code: C1 (a)-(h) for each slot, C2 the repository's own documents, C3 the
existing tests unchanged, C4 one warning per path in a phase-change document, C5 the acknowledgement
(docs/packages/simcase/document_format.md#celsius-written-as-kelvin-in-lists).
"""
from __future__ import annotations

import copy
import json
from pathlib import Path

import pytest

from simcase.cli import main
from simcase.resolve import resolve_tree

CODE = "W-CELSIUS-AS-KELVIN"
ROOT = Path(__file__).resolve().parents[2]
TE_LEG = json.loads((ROOT / "examples/simcase/thermoelectric_generator_leg.json").read_text(encoding="utf-8"))
TE_KEYS = ("electrical_conductivity", "thermal_conductivity", "seebeck_coefficient")
TE_UNITS = {"electrical_conductivity": ("S/cm", 1000), "thermal_conductivity": ("W/(m K)", 1.5),
            "seebeck_coefficient": ("uV/K", 200)}
HOT_AXIS = [250, 300, 350, 400, 450, 500]
COLD_AXIS = [50, 100, 200]


# ----------------------------------------------------------------------------- the documents, one per slot

def times(n):
    return {"unit": "s", "values": list(range(n))}


def count(value):
    """The number of elements of a list value (a tagged array, a short list or a range; annotated or not)."""
    if isinstance(value, dict) and "accept" in value:
        value = value["value"]
    if isinstance(value, dict):
        return len(value["values"])
    return len(value)


def table(axis, key="thermal_conductivity"):
    unit, number = TE_UNITS[key]
    return {"model": "temperature_table", "temperature": axis,
            "values": {"unit": unit, "values": [number] * count(axis)}}


def k_steady3d(value, a, b, cold):
    """thermal.steady3d, a 10 mm slab of material ``m`` whose k(T) axis is ``value``; ``a`` held at x = 0, ``b`` at
    x = L. The property values are made up: the rule reads the axis only."""
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 2, "zmin": 0, "zmax": 2},
            "background": {"material": None},
            "features": [{"name": "slab", "type": "layers", "z0": 0,
                          "layers": [{"name": "slab", "thickness": 2, "material": "m"}]}]}
    tree = {"openphysics": "0.3", "name": "k(T) slab", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {"m": {"thermal_conductivity": table(value)}},
            "physics": {"h": {"type": "thermal.steady3d", "prescribed_temperature": {"left": a, "right": b}}},
            "mesh": {"element_size": "1 mm"}, "study": {"type": "single"},
            "results": {"save_fields": False, "plots": False}}
    return tree, "materials.m.thermal_conductivity.temperature", "physics.h.prescribed_temperature.left"


def k_transient3d(value, a, b, cold):
    """thermal.transient3d, the same slab starting at ``b``, with a made-up constant heat capacity."""
    tree, path, scalar = k_steady3d(value, a, b, cold)
    tree["materials"]["m"]["volumetric_heat_capacity"] = "2.4e6 J/(m^3 K)"
    tree["physics"]["h"].update(type="thermal.transient3d", initial_temperature=b)
    tree["physics"]["h"]["prescribed_temperature"] = {"left": b, "right": b}
    tree["physics"]["h"]["convection"] = {"top": {"heat_transfer_coefficient": "10 W/(m^2 K)",
                                                  "ambient_temperature": a}}
    tree["study"] = {"type": "transient", "time": times(3)}
    return tree, path, "physics.h.convection.top.ambient_temperature"


def te(key):
    """thermoelectric.steady3d, the shipped generator leg with the ``key`` table's axis ``value``; the other two
    tables on ``HOT_AXIS`` (``COLD_AXIS`` when ``cold``); ``a`` held at z0, ``b`` at z1 and the start. The property
    values are made up."""
    def build(value, a, b, cold):
        tree = copy.deepcopy(TE_LEG)
        leg = tree["materials"]["leg"]
        for k in TE_KEYS:
            leg[k] = table(value if k == key else {"unit": "K", "values": COLD_AXIS if cold else HOT_AXIS}, k)
        p = tree["physics"]["generator"]
        p["prescribed_temperature"] = {"z0": a, "z1": b}
        p["initial_temperature"] = b
        return tree, f"materials.leg.{key}.temperature", "physics.generator.prescribed_temperature.z0"
    return build


JOULE = json.loads((ROOT / "examples/simcase/joule_temperature.json").read_text(encoding="utf-8"))
JOULE_REGIONS = json.loads((ROOT / "examples/simcase/joule_temperature_regions.json").read_text(encoding="utf-8"))


def joule_physics(value, a, b, cold):
    """joule.temperature2d, the shipped rectangle with its sigma(T) ``valid.temperature`` range ``value``; ``a``
    held on the left, ``b`` on the right, at the start and as the reference temperature."""
    tree = copy.deepcopy(JOULE)
    p = tree["physics"]["electric"]
    p["prescribed_temperature"] = {"left": a, "right": b}
    p["initial_temperature"] = b
    p["electrical_conductivity"]["reference_temperature"] = b
    p["electrical_conductivity"]["resistivity_temperature_coefficient"] = "0.001 1/K"
    p["electrical_conductivity"]["valid"]["temperature"] = value
    return tree, "physics.electric.electrical_conductivity.valid.temperature", \
        "physics.electric.prescribed_temperature.left"


def joule_material(value, a, b, cold):
    """joule.temperature2d in regions, the shipped strip with the metal's ``valid.temperature`` range ``value``."""
    tree = copy.deepcopy(JOULE_REGIONS)
    p = tree["physics"]["joule"]
    p["prescribed_temperature"] = {"left": a, "right": b}
    p["initial_temperature"] = b
    sigma = tree["materials"]["metal"]["electrical_conductivity"]
    sigma["reference_temperature"] = b
    sigma["resistivity_temperature_coefficient"] = "0.001 1/K"
    sigma["valid"]["temperature"] = value
    return tree, "materials.metal.electrical_conductivity.valid.temperature", "physics.joule.prescribed_temperature.left"


EHL = json.loads((ROOT / "examples/simcase/ehl_ball_on_race.json").read_text(encoding="utf-8"))


def ehl(value, a, b, cold):
    """mechanics.elastohydrodynamic_contact, the shipped ball on a race with the oil's data-sheet ``temperature`` list
    ``value`` (the temperatures of its two viscosities); ``a`` is the data sheet's density temperature and ``b`` the
    contact's temperature."""
    tree = copy.deepcopy(EHL)
    sheet = tree["materials"]["oil"]["data_sheet"]
    sheet["temperature"] = value
    sheet["density_temperature"] = a
    tree["physics"]["contact"]["temperature"] = b
    return tree, "materials.oil.data_sheet.temperature", "materials.oil.data_sheet.density_temperature"


LOW_MACH = json.loads((ROOT / "examples/simcase/low_mach_hot_wall_gap.json").read_text(encoding="utf-8"))


def low_mach(value, a, b, cold):
    """thermal.low_mach_buoyant2d, the shipped air gap with Sutherland's law of the validity range ``value``; ``a`` held on the
    left, ``b`` on the right and at the filling."""
    tree = copy.deepcopy(LOW_MACH)
    tree["materials"]["air"]["dynamic_viscosity"] = {
        "model": "sutherland", "reference_value": "1.68e-5 Pa s", "reference_temperature": "210 K" if cold else "273 K",
        "sutherland_temperature": "110.5 K", "temperature_range": value}
    p = tree["physics"]["convection"]
    p["prescribed_temperature"] = {"left": a, "right": b}
    p["fill_temperature"] = b
    return tree, "materials.air.dynamic_viscosity.temperature_range", "physics.convection.prescribed_temperature.left"


def plate(entry, n):
    return {"openphysics": "0.3", "name": "plate", "materials": {}, "mesh": {"subdivision_count": [10, 2]},
            "geometry": {"length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 2}},
            "physics": {"heat": entry}, "study": {"type": "transient", "time": times(n)},
            "results": {"save_fields": False, "plots": False}}


def start(value):
    """The first element of a tagged array, written in degC: a start that equals the held value at t = 0 (as the
    transient kinds require) without being one more value in K for the rule."""
    from fractions import Fraction

    from physmat import units
    inner = value["value"] if "accept" in value else value
    kelvin = units.convert_array(inner, "temperature").entries[0].exact
    celsius = kelvin - Fraction(27315, 100)
    assert (celsius * 10 ** 6).denominator == 1
    return f"{format(float(celsius), '.6f').rstrip('0').rstrip('.')} degC"


def transient2d(value, a, b, cold):
    """thermal.transient2d on a rectangle: ``value`` held on the left (one value per study time), ``a`` the ambient
    of a convection on the right; the start is the list's first value (``start``). ``b`` is not used."""
    entry = {"type": "thermal.transient2d", "thermal_conductivity": "1 W/(m K)",
             "volumetric_heat_capacity": "1e6 J/(m^3 K)", "initial_temperature": start(value),
             "prescribed_temperature": {"left": value},
             "convection": {"right": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": a}}}
    return plate(entry, count(value)), "physics.heat.prescribed_temperature.left", \
        "physics.heat.convection.right.ambient_temperature"


def buoyant(value, a, b, cold):
    """thermal.transient_buoyant2d, a 20 mm cavity of local constant air: ``value`` on the left, ``a`` on the right,
    ``b`` at the start and as the reference."""
    still = ["0 m/s", "0 m/s"]
    air = {"mass_density": "1.2 kg/m^3", "dynamic_viscosity": "1.8e-5 Pa s", "specific_heat_capacity": "1006 J/(kg K)",
           "thermal_conductivity": "0.0257 W/(m K)", "isobaric_expansion_coefficient": "0.0034 1/K",
           "source": "values of the test"}
    tree = {"openphysics": "0.3", "name": "cavity",
            "geometry": {"version": 1, "components": {"cavity": {
                "dimension": "2d", "length_unit": "mm", "depth": "1 m",
                "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 20}, "background": {"material": "air"}}}},
            "materials": {"air": air},
            "physics": {"convection": {
                "type": "thermal.transient_buoyant2d", "reference_temperature": b,
                "gravitational_acceleration": ["0 m/s^2", "-9.80665 m/s^2"], "initial_temperature": b,
                "flow": {"prescribed_velocity": {s: still for s in ("left", "right", "bottom", "top")}},
                "prescribed_temperature": {"left": value, "right": a}}},
            "mesh": {"element_size": "5 mm"}, "study": {"type": "transient", "time": times(count(value))},
            "results": {"save_fields": False, "plots": False}}
    return tree, "physics.convection.prescribed_temperature.left", "physics.convection.prescribed_temperature.right"


def phase_change(kind):
    """A phase-change document of ``kind`` (``test_phase_change_ranges.document``): ``value`` on one side, ``a`` as
    a convection ambient on another; the start is the list's first value (``start``); melting at 280 K (210 K when
    ``cold``), a value no list of these tests holds. ``b`` is not used."""
    def build(value, a, b, cold):
        sides = ("left", "right") if kind == "thermal.phase_change2d" else ("x0", "x1")
        rec = {"source": "values of the test", "phase_change": {
            "solid": {"thermal_conductivity": "0.3 W/(m K)", "volumetric_heat_capacity": "1.8e6 J/(m^3 K)"},
            "liquid": {"thermal_conductivity": "0.2 W/(m K)", "volumetric_heat_capacity": "2.0e6 J/(m^3 K)"},
            "volumetric_latent_heat": "2e8 J/m^3", "melting_temperature": "210 K" if cold else "280 K"}}
        entry = {"type": kind, "initial_temperature": start(value), "prescribed_temperature": {sides[0]: value},
                 "convection": {sides[1]: {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": a}}}
        study = {"type": "transient", "time": times(count(value))}
        if kind == "thermal.phase_change2d":
            entry["material"] = "pcm"
            tree = {"openphysics": "0.3", "name": "pc", "geometry": {"length_unit": "mm", "depth": None,
                    "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 2}}, "materials": {"pcm": rec},
                    "physics": {"pc": entry}, "mesh": {"subdivision_count": [10, 2]}, "study": study}
        else:
            comp = {"dimension": "3d", "length_unit": "mm",
                    "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10},
                    "background": {"material": "pcm"}}
            tree = {"openphysics": "0.3", "name": "pc", "geometry": {"version": 1, "components": {"c": comp}},
                    "materials": {"pcm": rec}, "physics": {"pc": entry}, "mesh": {"element_size": "5 mm"},
                    "study": study}
        return tree, f"physics.pc.prescribed_temperature.{sides[0]}", \
            f"physics.pc.convection.{sides[1]}.ambient_temperature"
    return build


#: (slot of the table, the kind of its document, the document's builder, axis or prescribed)
SLOTS = [
    ("materials.*.thermal_conductivity.temperature", "thermal.steady3d", k_steady3d, "axis"),
    ("materials.*.thermal_conductivity.temperature", "thermal.transient3d", k_transient3d, "axis"),
    ("materials.*.thermal_conductivity.temperature", "thermoelectric.steady3d", te("thermal_conductivity"), "axis"),
    ("materials.*.electrical_conductivity.temperature", "thermoelectric.steady3d", te("electrical_conductivity"),
     "axis"),
    ("materials.*.electrical_conductivity.valid.temperature", "joule.temperature2d", joule_material, "range"),
    ("materials.*.seebeck_coefficient.temperature", "thermoelectric.steady3d", te("seebeck_coefficient"), "axis"),
    ("physics.*{joule.temperature2d}.electrical_conductivity.valid.temperature", "joule.temperature2d",
     joule_physics, "range"),
    ("materials.*.data_sheet.temperature", "mechanics.elastohydrodynamic_contact", ehl, "range"),
    ("materials.*.dynamic_viscosity.temperature_range", "thermal.low_mach_buoyant2d", low_mach, "range"),
    ("physics.*{thermal.transient2d}.prescribed_temperature.*", "thermal.transient2d", transient2d, "prescribed"),
    ("physics.*{thermal.transient_buoyant2d}.prescribed_temperature.*", "thermal.transient_buoyant2d", buoyant,
     "prescribed"),
    ("physics.*{thermal.phase_change2d}.prescribed_temperature.*", "thermal.phase_change2d",
     phase_change("thermal.phase_change2d"), "prescribed"),
    ("physics.*{thermal.phase_change3d}.prescribed_temperature.*", "thermal.phase_change3d",
     phase_change("thermal.phase_change3d"), "prescribed"),
]
IDS = [f"{kind}:{slot.split('.')[-2] if slot.endswith('*') else slot.split('.', 2)[-1]}"
       for slot, kind, _b, _f in SLOTS]
PHASE_CHANGE = ("thermal.phase_change2d", "thermal.phase_change3d")


def written(form, numbers, unit="K"):
    """The list in the slot's form: a tagged array, or a range of two quantity strings."""
    if form == "range":
        return [f"{numbers[0]} {unit}", f"{numbers[-1]} {unit}"]
    return {"unit": unit, "values": list(numbers)}


def warnings(tree):
    """``[(path, message)]`` of the ``W-CELSIUS-AS-KELVIN`` of a resolved document."""
    r = resolve_tree(copy.deepcopy(tree))
    return [(d.path, d.message) for d in r.diagnostics if d.code == CODE]


def refusals(tree):
    return [(d.code, d.path) for d in resolve_tree(copy.deepcopy(tree)).diagnostics.errors]


#: the list in Celsius written as K: an axis wholly below 150 K; a prescribed list as such, and one from 295 K
CELSIUS = {"axis": [20, 40, 60, 80, 100, 120], "range": [20, 120], "prescribed": [20, 70, 120]}
STARTS_WARM = [295, 70, 70]


#: the kinds that refuse a document temperature outside a table's axis or valid range: an axis in Celsius written as K
#: beside a 300 K temperature is refused there (E-OUTSIDE-VALID), and the warning comes beside the refusal
REFUSE_OUTSIDE = ("thermoelectric.steady3d", "joule.temperature2d", "thermal.low_mach_buoyant2d")


#: an elastohydrodynamic document may also be refused (E-DOMAIN at the contact temperature) when its data sheet's two
#: viscosities, read at temperatures in Celsius written as K, extrapolate below the viscosity law's range; whether it
#: is depends on the numbers, so that refusal is allowed there and no other
MAY_REFUSE_DOMAIN = ("mechanics.elastohydrodynamic_contact",)


def expected_refusals(kind, form):
    return {"E-OUTSIDE-VALID"} if kind in REFUSE_OUTSIDE and form != "prescribed" else set()


def refusals_as_expected(kind, form, tree):
    got = {c for c, _p in refusals(tree)}
    if kind in MAY_REFUSE_DOMAIN:
        return got <= {"E-DOMAIN"}
    return got == expected_refusals(kind, form)


def named(form, numbers):
    """The elements below 150 K as the message names them."""
    if form == "range":
        return [f"[0] = {numbers[0]}", f"[1] = {numbers[-1]}"]
    return [f"values[{i}] = {n}" for i, n in enumerate(numbers) if n < 150]


# ----------------------------------------------------------------------------- the slots of the table

def test_the_table_gives_the_eleven_slots_and_their_quantities():
    """Every slot of the slot table whose quantity is an absolute temperature and that takes a list (forms TA or SL):
    the nine the registration names and the data sheet's temperatures of mechanics.elastohydrodynamic_contact, which
    came with that kind (named in the registration's amendment), the range of Sutherland's law of
    thermal.low_mach_buoyant2d, which came with that one, the prescribed ones of quantity
    prescribed_temperature (the rule's per-element lists), the axes and ranges of quantity temperature."""
    from physmat import units
    from importlib import resources
    table_ = json.loads(resources.files("simcase").joinpath("slot_table.json").read_text(encoding="utf-8"))
    found_ = {}
    for s in table_["slots"]:
        q = s.get("quantity")
        if q and set(s.get("forms", ())) & {"TA", "SL"}:
            qo = units.quantity(q)
            if qo.unit == "K" and qo.kind == "absolute":
                found_[s["pattern"]] = q
    expected = {slot for slot, _k, _b, _f in SLOTS}
    assert set(found_) == expected and len(found_) == 11          # k(T) is tested in three kinds
    for slot, q in found_.items():
        assert (q == "prescribed_temperature") == slot.endswith("prescribed_temperature.*"), slot


# ----------------------------------------------------------------------------- C1

@pytest.mark.parametrize("slot, kind, build, form", SLOTS, ids=IDS)
def test_c1a_celsius_as_kelvin_beside_300_k_warns_once_naming_each_low_element(slot, kind, build, form):
    lists = [CELSIUS[form]] + ([STARTS_WARM] if form == "prescribed" else [])
    for numbers in lists:
        tree, path, _scalar = build(written(form, numbers), "300 K", "300 K", False)
        assert refusals_as_expected(kind, form, tree)
        got = warnings(tree)
        assert [p for p, _m in got] == [path], got
        message = got[0][1]
        for name in named(form, numbers):
            assert f"{name} K" in message, (name, message)
        if kind not in PHASE_CHANGE:
            assert "at least 250 K" in message


@pytest.mark.parametrize("slot, kind, build, form", SLOTS, ids=IDS)
def test_c1b_the_same_list_in_mk_warns_the_same(slot, kind, build, form):
    numbers = CELSIUS[form]
    tree, path, _scalar = build(written(form, numbers, "mK"), "300 K", "300 K", False)
    assert refusals_as_expected(kind, form, tree)
    got = warnings(tree)
    assert [p for p, _m in got] == [path], got
    for name in named(form, numbers):
        assert f"{name} mK" in got[0][1]


@pytest.mark.parametrize("slot, kind, build, form", SLOTS, ids=IDS)
def test_c1c_the_list_in_degc_gives_no_warning(slot, kind, build, form):
    tree, _path, _scalar = build(written(form, CELSIUS[form], "degC"), "300 K", "300 K", False)
    assert refusals(tree) == [] and warnings(tree) == []


@pytest.mark.parametrize("slot, kind, build, form", SLOTS, ids=IDS)
def test_c1d_every_element_at_or_above_150_k_and_an_axis_that_reaches_150_k_give_none(slot, kind, build, form):
    high = {"axis": [160, 200, 300, 400], "range": [160, 400], "prescribed": [160, 200, 400]}[form]
    tree, _path, _scalar = build(written(form, high), "300 K", "300 K", False)
    assert warnings(tree) == []
    edge = {"axis": [150, 200], "range": [150, 400], "prescribed": [150, 150]}[form]
    tree, _path, _scalar = build(written(form, edge), "300 K", "300 K", False)
    assert warnings(tree) == []
    if form != "prescribed":
        for reaching in ([20, 60, 120, 150], [20, 60, 120, 200]):
            tree, _path, _scalar = build(written(form, reaching), "300 K", "300 K", False)
            assert warnings(tree) == []


@pytest.mark.parametrize("slot, kind, build, form", SLOTS, ids=IDS)
def test_c1e_no_other_temperature_at_250_k_gives_no_warning_from_the_shared_rule(slot, kind, build, form):
    numbers = CELSIUS[form]
    other = "200 K" if form == "prescribed" else "100 K"          # inside the axis: no refusal
    tree, path, _scalar = build(written(form, numbers), other, other, True)
    assert refusals(tree) == []
    got = warnings(tree)
    if kind in PHASE_CHANGE:                    # the kind's own rule (below 150 K, whatever the others are)
        assert [p for p, _m in got] == [path]
        assert "cryogenic" in got[0][1] and "250 K" not in got[0][1]
    else:
        assert got == []


@pytest.mark.parametrize("slot, kind, build, form", SLOTS, ids=IDS)
def test_c1f_a_scalar_at_70_k_beside_a_list_element_at_300_k_warns_at_the_scalar(slot, kind, build, form):
    numbers = {"axis": [200, 300], "range": [200, 300], "prescribed": [200, 300]}[form]   # an axis wholly >= 150 K
    tree, _path, scalar = build(written(form, numbers), "70 K", "200 K", True)
    refused = {c for c, _p in refusals(tree)}
    # a kind that refuses a temperature outside its valid range may refuse the 70 K scalar beside [200, 300] K
    assert refused <= ({"E-OUTSIDE-VALID"} if kind in REFUSE_OUTSIDE and form != "prescribed" else set())
    got = warnings(tree)
    assert [p for p, _m in got] == [scalar], got


def test_c1i_a_cryogenic_document_beside_a_table_that_reaches_room_temperature_gives_none():
    """An axis or valid range counts for the 250 K only when all its points are at or above 150 K: a copper-like
    k(T) axis from 4 K to 300 K beside walls at 77 K and 20 K, and a joule.temperature2d document at 77 K throughout
    with a valid range of 20 to 300 K, give no warning; a table of 250 to 500 K beside a 25 K wall still warns there."""
    tree, _path, _scalar = k_steady3d(written("axis", [4, 20, 77, 150, 300]), "77 K", "20 K", True)
    assert warnings(tree) == []
    tree, _path, _scalar = joule_physics(written("range", [20, 300]), "77 K", "77 K", True)
    assert warnings(tree) == []
    tree, _path, scalar = k_steady3d(written("axis", [250, 300, 400, 500]), "25 K", "300 K", False)
    got = warnings(tree)
    assert [p for p, _m in got] == [scalar], got


def test_c1_a_list_in_mk_gives_no_degc_suggestion():
    tree, path, _scalar = k_steady3d(written("axis", CELSIUS["axis"], "mK"), "300 K", "300 K", False)
    r = resolve_tree(copy.deepcopy(tree))
    found = [d for d in r.diagnostics if d.code == CODE and d.path == path]
    assert len(found) == 1 and not found[0].suggestions


#: three tables that start below 150 K and reach room temperature, over the temperature range of the material named
#: (a copper k(T) from 4 K, a silicon k(T) from 77 K, a bismuth-telluride Seebeck coefficient from 100 K). The
#: property values are made up and play no part: the rule reads the temperature axis only.
REAL_RANGES = {
    "copper-like k(T), 4 to 300 K": ("thermal_conductivity", [4, 10, 20, 40, 77, 100, 150, 200, 250, 300]),
    "silicon-like k(T), 77 to 400 K": ("thermal_conductivity", [77, 100, 150, 200, 250, 300, 350, 400]),
    "bismuth-telluride-like Seebeck, 100 to 400 K": ("seebeck_coefficient", [100, 150, 200, 250, 300, 350, 400]),
}


@pytest.mark.parametrize("name", REAL_RANGES)
def test_c1g_cryogenic_tables_that_reach_room_temperature_give_none_beside_300_k(name):
    key, axis = REAL_RANGES[name]
    tree, path, _scalar = te(key)({"unit": "K", "values": axis}, "300 K", "300 K", False)
    for k in TE_KEYS:
        if k != key:
            tree["materials"]["leg"][k] = table({"unit": "K", "values": axis}, k)
    assert refusals(tree) == []
    assert warnings(tree) == []
    if key == "thermal_conductivity":
        tree, _path, _scalar = k_steady3d({"unit": "K", "values": axis}, "300 K", "300 K", False)
        assert refusals(tree) == [] and warnings(tree) == []


def test_c1h_an_axis_in_degc_written_as_k_beside_a_300_k_wall_warns_at_the_axis():
    tree, path, _scalar = k_steady3d({"unit": "K", "values": [20, 40, 60, 80, 100, 120]}, "300 K", "300 K", False)
    got = warnings(tree)
    assert [p for p, _m in got] == [path]
    assert "every point of this temperature axis is below 150 K" in got[0][1]
    d = next(d for d in resolve_tree(tree).diagnostics if d.code == CODE)
    assert [s.value for s in d.suggestions] == [{"unit": "degC", "values": [20, 40, 60, 80, 100, 120]}]


def test_c1_a_short_list_and_a_range_suggest_their_elements_in_degc():
    tree, path, _scalar = joule_material(["20 K", "120 K"], "300 K", "300 K", False)
    d = next(d for d in resolve_tree(tree).diagnostics if d.code == CODE)
    assert d.path == path and [s.value for s in d.suggestions] == [["20 degC", "120 degC"]]
    tree, path, _scalar = transient2d({"unit": "K", "values": [295, 70, 70]}, "300 K", "300 K", False)
    d = next(d for d in resolve_tree(tree).diagnostics if d.code == CODE)
    assert "2 of the 3 values are below 150 K" in d.message
    assert [s.value for s in d.suggestions] == [{"unit": "degC", "values": [295, 70, 70]}]


# ----------------------------------------------------------------------------- C4: one per path

@pytest.mark.parametrize("kind", PHASE_CHANGE)
def test_c4_a_phase_change_wall_list_in_celsius_as_k_gives_one_warning(kind):
    tree, path, _scalar = phase_change(kind)({"unit": "K", "values": STARTS_WARM}, "300 K", "300 K", False)
    got = warnings(tree)
    assert [p for p, _m in got] == [path]
    assert "values[1] = 70 K" in got[0][1] and "values[2] = 70 K" in got[0][1]


# ----------------------------------------------------------------------------- C5: acknowledgement

def strict(tree, tmp_path, name):
    path = tmp_path / f"{name}.json"
    path.write_text(json.dumps(tree), encoding="utf-8")
    return main(["validate", "--strict", str(path)])


@pytest.mark.parametrize("build, form", [(transient2d, "prescribed"), (k_steady3d, "axis")])
def test_c5_an_accept_on_the_list_value_acknowledges_it_and_one_in_the_entry_does_not(build, form, tmp_path):
    value = written(form, CELSIUS[form])
    tree, path, _scalar = build(value, "300 K", "300 K", False)
    assert strict(tree, tmp_path, "open") == 3
    accepted, _p, _s = build({"value": value, "accept": {CODE: "a cryogenic run, checked"}}, "300 K", "300 K", False)
    r = resolve_tree(copy.deepcopy(accepted))
    got = [d for d in r.diagnostics if d.code == CODE]
    assert [d.path for d in got] == [f"{path}.value"] and got[0].acknowledged == "a cryogenic run, checked"
    assert strict(accepted, tmp_path, "accepted") == 0
    entry_accept = copy.deepcopy(tree)
    entry = next(iter(entry_accept["physics"].values()))
    entry["accept"] = {CODE: "an accept in the physics entry"}
    got = [d for d in resolve_tree(copy.deepcopy(entry_accept)).diagnostics if d.code == CODE]
    assert [d.path for d in got] == [path] and got[0].acknowledged is None
    assert strict(entry_accept, tmp_path, "entry") == 3


# ----------------------------------------------------------------------------- C2: the repository's documents

def is_document(node):
    return isinstance(node, dict) and "openphysics" in node


def nested(node, where, out):
    """Every document inside a JSON value: an object with "openphysics", or a string that holds one."""
    if is_document(node):
        out[where] = node
    elif isinstance(node, str) and node.lstrip().startswith("{") and "openphysics" in node:
        try:
            nested(json.loads(node), f"{where}(text)", out)
        except ValueError:
            pass
    elif isinstance(node, dict):
        for k, v in node.items():
            nested(v, f"{where}.{k}", out)
    elif isinstance(node, list):
        for i, v in enumerate(node):
            nested(v, f"{where}[{i}]", out)


def slab(material, materials):
    """thermal.steady3d, a slab of ``material`` held at 300 K on both sides."""
    tree, _path, _scalar = k_steady3d({"unit": "K", "values": [1, 2]}, "300 K", "300 K", False)
    tree["materials"] = materials
    tree["geometry"]["components"]["c"]["features"][0]["layers"][0]["material"] = material
    return tree


#: thermomechanical records that no kind reading a temperature can name: steady heat reads only thermal_conductivity
#: from the library, and these give none (none of them has a temperature axis either)
NO_TEMPERATURE_KIND = {"tin", "silicon_carbide", "fr4_in_plane", "underfill_generic"}


def physmat_documents():
    """For each physmat thermomechanical record and temperature table, a document of a kind that reads it beside a
    300 K boundary temperature; and each table's temperature points written inline as a k(T) axis."""
    import physmat

    from simcase.transient_buoyant_examples import TRANSIENT_BUOYANT_CAVITY
    out = {}
    for name in physmat.thermomechanical_names():
        if name not in NO_TEMPERATURE_KIND:
            out[f"physmat:{name} (whole record, thermal.steady3d)"] = slab(f"physmat:{name}", {})
    for name in physmat.temperature_table_names():
        props = physmat.material(name).properties
        if hasattr(getattr(props.get("thermal_conductivity"), "value", None), "temperature"):
            out[f"physmat:{name} (thermal_conductivity, thermal.steady3d)"] = slab(
                "m", {"m": {"thermal_conductivity": f"physmat:{name}"}})
        if name in ("dry_air_vs_temperature", "liquid_water_vs_temperature"):
            tree = copy.deepcopy(TRANSIENT_BUOYANT_CAVITY)
            for key in ("mass_density", "dynamic_viscosity", "specific_heat_capacity"):
                tree["materials"]["air"][key] = f"physmat:{name}"
            entry = tree["physics"]["convection"]
            entry.update(reference_temperature="300 K", initial_temperature="300 K",
                         prescribed_temperature={"left": "300 K", "right": "300 K"})
            out[f"physmat:{name} (fluid properties, thermal.transient_buoyant2d)"] = tree
        for key, prop in props.items():
            axis = getattr(prop.value, "temperature", None)
            if axis is not None:
                k = {"model": "temperature_table", "temperature": {"unit": "K", "values": [float(t) for t in axis]},
                     "values": {"unit": "W/(m K)", "values": [1.0] * len(axis)}}
                out[f"physmat:{name} {key} points as a k(T) axis (thermal.steady3d)"] = slab(
                    "m", {"m": {"thermal_conductivity": k}})
    return out


def repository_documents():
    """Every document shipped or tested: the JSON under examples/ and tests/ (documents nested in fixtures
    included), the examples registry and every ``*_examples.py`` module, the Studio examples, and the physmat
    documents (``physmat_documents``)."""
    import importlib

    import simcase
    from simcase import examples
    out = {}
    for base in ("examples", "tests"):
        for p in sorted((ROOT / base).rglob("*.json")):
            try:
                nested(json.loads(p.read_text(encoding="utf-8")), p.relative_to(ROOT).as_posix(), out)
            except ValueError:
                continue
    for name, tree in examples.EXAMPLES.items():
        out[f"simcase.examples.EXAMPLES[{name}]"] = tree
    src = Path(simcase.__file__).resolve().parent
    for p in sorted(src.glob("*_examples.py")):
        for k, v in vars(importlib.import_module(f"simcase.{p.stem}")).items():
            if is_document(v):
                out[f"simcase.{p.stem}.{k}"] = v
    for p in sorted((src / "studio" / "static").glob("*.json")):
        nested(json.loads(p.read_text(encoding="utf-8")), f"studio/static/{p.name}", out)
    out.update(physmat_documents())
    return out


def test_c2_the_repositorys_documents_give_no_celsius_warning():
    """0 before the change (the rule could not see lists) and 0 after. Only documents that mention a temperature are
    resolved: every slot that takes a list of temperatures has "temperature" in its key, so a document without the
    word holds no such list and its warnings cannot change (654 documents in all at the change, 245 resolved)."""
    docs = repository_documents()
    assert len(docs) >= 650
    assert {"examples/simcase/thermoelectric_generator_leg.json", "simcase.examples.EXAMPLES[joule_temperature]",
            "simcase.transient_buoyant_examples.TRANSIENT_BUOYANT_GLAZING_WARMUP",
            "physmat:copper_vs_temperature (thermal_conductivity, thermal.steady3d)"} <= set(docs)
    found_, refused = {}, []
    for name, tree in docs.items():
        if "temperature" not in json.dumps(tree):
            continue
        r = resolve_tree(copy.deepcopy(tree))
        if name.startswith("physmat:") and r.diagnostics.errors:
            refused.append(name)
        got = [(d.path, d.acknowledged) for d in r.diagnostics if d.code == CODE]
        if got:
            found_[name] = got
    assert refused == []
    assert found_ == {}
