# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.elastohydrodynamic_contact``: a lubricated ball, roller or gear contact as a document (format 0.3).

``geometry.contact`` names two bodies by their radii of curvature (along and across the motion; negative where the surface
is hollow, ``"flat"`` where it is flat), their materials and, at will, their RMS roughness. ``shape`` ``"point"`` is solved by
``galerkin.elastohydrodynamic.solve_point_contact``, ``"line"`` (one radius each and the ``length`` of the roller) by
``solve_line_contact``. Nothing is meshed.

The lubricant is a material with either a ``data_sheet`` (kinematic viscosity at two temperatures, density at one, expansion),
taken to the entry's ``temperature`` by the Walther equation, or the ``dynamic_viscosity`` at that temperature; and with the
pressure-viscosity coefficient, which is never guessed. ``force`` is the total load in both shapes. Headless (Python and the
CLI). See docs/packages/simcase/elastohydrodynamic_contact.md.
"""
from __future__ import annotations

import math
import time
import warnings
from dataclasses import dataclass, field

import numpy as np

from . import em_axisymmetric as common
from . import results_common
from .diagnostics import DocumentError
from .registry import PhysicsKind, register
from .slots import CONTACT_TYPES

(PHYSICS,) = CONTACT_TYPES
KIND_NAME = "elastohydrodynamic_contact"
RESULT_FORMAT = "mechanics.elastohydrodynamic_contact-result-v1"
FIELD_LAYOUT = "elastohydrodynamic-contact-grid-v1"
BLOCK = "geometry.contact"
ENGINES = {"point": "solve_point_contact", "line": "solve_line_contact"}
HEAT_ENGINE = "solve_thermal_line_contact"
#: what ``heat`` needs of each body's material, and of the oil in both of its forms; the last three only without a data sheet
BODY_HEAT_KEYS = ("thermal_conductivity", "mass_density", "specific_heat_capacity")
OIL_HEAT_KEYS = ("thermal_conductivity", "specific_heat_capacity")
SLOPE_KEYS = ("mass_density", "temperature_viscosity_coefficient", "isobaric_expansion_coefficient")
#: the keys of a lubricant's data sheet, all required
SHEET_KEYS = ("temperature", "kinematic_viscosity", "mass_density", "density_temperature", "isobaric_expansion_coefficient")
#: m^2/s; the Walther equation with the constant 0.7 holds above it (ASTM D341 has further terms below)
THINNEST_OIL = 2e-6
#: Pa; the engine takes no softer body, the softest gels have about that
SOFTEST = 1e3
#: the speeds of the walls differ by more than this share of their mean: the friction is not to be used
SLIDING = 0.01
#: a film that carries more shear than this share of the load is no real oil: "traction in EHD contacts seldom exceeds one tenth of the
#: average pressure" (S. Bair, W. O. Winer, final report of NASA grant NSG-3106, 1978)
MOST_SHEAR = 0.1
#: smallest film over the combined roughness: below 3 the surfaces may touch, below 1 the smooth film says nothing
SEPARATED, TOUCHING = 3.0, 1.0
#: what counts as equal to a limit
ROUNDING = 1e-9
#: the topic of an engine warning -> the diagnostic code (another topic is W-ENGINE)
CODES = {"grid_error": "W-EHL-FILM-GRID", "spike_step": "W-EHL-FILM-GRID", "outlet_nodes": "W-EHL-FILM-GRID",
         "edge_pressure_step": "W-EHL-GRID-EDGE", "inlet_length_ratio": "W-EHL-STARVED",
         "film_lost_beyond_grid": "W-EHL-STARVED", "gap_slope": "W-EHL-RANGE", "contact_width_ratio": "W-EHL-RANGE",
         "pressure_viscosity_exponent": "W-EHL-RANGE", "roelands_exponent": "W-EHL-RANGE", "smallest_gap": "W-EHL-RANGE",
         "smallest_peclet_number": "W-EHL-HEAT", "maximum_temperature_rise": "W-EHL-HEAT"}


def _refuse(message, path=None, code="E-CONTRACT"):
    common.refuse(message, path, code)


def _note(doc, code, path, message):
    from physmat.units import Diagnostic
    doc.diagnostics.append(Diagnostic(code, path, message))


# ----------------------------------------------------------------------------- slots

def contact_slots():
    """The slots of the physics entry and of a lubricant's record (``simcase.slots``), data only."""
    p, m = "physics.*{" + PHYSICS + "}", "materials.*"

    def q(pattern, quantity, forms=("QS",), **extra):
        return {"pattern": pattern, "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    def oil(key, what, **extra):
        return {"pattern": f"{m}.{key}", "read_types": [PHYSICS],
                "unread_message": f"{key} ({what}) is read by {PHYSICS} only; give the property the physics reads", **extra}

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [PHYSICS], "required": True},
           {"pattern": f"{p}.lubricant", "kind": "ref", "required": True},
           q(f"{p}.temperature", "temperature", required=True), q(f"{p}.force", "contact_load", required=True),
           {"pattern": f"{p}.wall_velocity", "kind": "structural", "forms": ["OBJECT"], "required": True},
           q(f"{p}.wall_velocity.*", "wall_velocity"),
           {"pattern": f"{p}.viscosity_law", "kind": "enum", "values": ["roelands", "barus"], "default": "roelands",
            "default_reason": "structural default: the Roelands law, which holds to higher pressures"},
           {"pattern": f"{p}.compressibility", "kind": "enum", "values": ["dowson-higginson", "none"],
            "default": "dowson-higginson", "default_reason": "structural default: the Dowson-Higginson density of mineral oils"},
           {"pattern": f"{p}.heat", "kind": "bool"},
           q(f"{p}.inlet_length", "inlet_length"), q(f"{p}.node_count", "grid_node_count", ("BC",)),
           oil("pressure_viscosity_coefficient", "of a lubricant", kind="quantity", quantity="pressure_viscosity_coefficient",
               forms=["QS"]),
           oil("temperature_viscosity_coefficient", "of a lubricant", kind="quantity", quantity="temperature_viscosity_coefficient",
               forms=["QS"]),
           oil("data_sheet", "of a lubricant", kind="structural", forms=["OBJECT"]),
           q(f"{m}.data_sheet.temperature", "temperature", ("SL",), required=True),
           q(f"{m}.data_sheet.kinematic_viscosity", "kinematic_viscosity", ("SL",), required=True),
           q(f"{m}.data_sheet.mass_density", "mass_density", required=True),
           q(f"{m}.data_sheet.density_temperature", "temperature", required=True),
           q(f"{m}.data_sheet.isobaric_expansion_coefficient", "isobaric_expansion_coefficient", required=True),
           {"pattern": m, "kind": "override", "library": "none",
            "reads": {PHYSICS: ["youngs_modulus", "poisson_ratio", "dynamic_viscosity", "mass_density",
                                "pressure_viscosity_coefficient", "temperature_viscosity_coefficient", "thermal_conductivity",
                                "specific_heat_capacity", "isobaric_expansion_coefficient"]}}]
    return tuple(out + common.common_slots(PHYSICS, True))


# ----------------------------------------------------------------------------- the oil at its temperature

def walther_viscosity(temperature, temperatures, viscosities):
    """Kinematic viscosity (m^2/s) at ``temperature`` (K) by log10 log10(v + 0.7) = A - B log10 T, v in mm^2/s, through
    the two points given."""
    def lift(v):
        return math.log10(math.log10(1e6 * v + 0.7))
    (t1, t2), (v1, v2) = (math.log10(t) for t in temperatures), (lift(v) for v in viscosities)
    slope = (v2 - v1) / (t2 - t1)
    return 1e-6 * (10 ** 10 ** (v1 + slope * (math.log10(temperature) - t1)) - 0.7)


def walther_slope(temperature, temperatures, viscosities):
    """-d ln(v)/dT (1/K) of ``walther_viscosity`` at ``temperature``."""
    v = 1e6 * walther_viscosity(temperature, temperatures, viscosities) + 0.7
    y = [math.log10(math.log10(1e6 * n + 0.7)) for n in viscosities]
    fall = (y[1] - y[0]) / (math.log10(temperatures[1]) - math.log10(temperatures[0]))
    return -fall * v * math.log(v) / (temperature * (v - 0.7))


def density_at(temperature, density, density_temperature, expansion):
    """Mass density (kg/m^3) at ``temperature`` from its value at another and a constant expansion coefficient."""
    return density / (1 + expansion * (temperature - density_temperature))


@dataclass(frozen=True)
class Oil:
    """A lubricant at the contact's temperature, SI. The kinematic viscosity and the density are None if not known."""
    dynamic_viscosity: float
    pressure_viscosity_coefficient: float
    kinematic_viscosity: float | None = None
    mass_density: float | None = None


def oil_at_temperature(doc) -> Oil:
    _name, p, _path = common.entry(doc)
    m = doc.si["materials"][p["lubricant"]]
    alpha = float(m["pressure_viscosity_coefficient"])
    if "data_sheet" not in m:
        rho = m.get("mass_density")
        mu = float(m["dynamic_viscosity"])
        return Oil(mu, alpha, None if rho is None else mu / float(rho), None if rho is None else float(rho))
    s, t = m["data_sheet"], float(p["temperature"])
    v = walther_viscosity(t, s["temperature"], s["kinematic_viscosity"])
    rho = density_at(t, s["mass_density"], s["density_temperature"], s["isobaric_expansion_coefficient"])
    return Oil(rho * v, alpha, v, rho)


def heat_of_oil(doc) -> dict:
    """The arguments of galerkin's OilHeat for a document with ``heat``: the oil at the temperature at which it enters, SI. From a data sheet the
    slope of the viscosity is that of density times kinematic viscosity, and the expansion that of the density there."""
    _name, p, _path = common.entry(doc)
    m, t, oil = doc.si["materials"][p["lubricant"]], float(p["temperature"]), oil_at_temperature(doc)
    out = {"temperature": t, "mass_density": oil.mass_density, **{k: float(m[k]) for k in OIL_HEAT_KEYS}}
    if "data_sheet" not in m:
        return {**out, **{k: float(m[k]) for k in SLOPE_KEYS}}
    s = m["data_sheet"]
    expansion = float(s["isobaric_expansion_coefficient"])
    expansion /= 1 + expansion * (t - float(s["density_temperature"]))
    return {**out, "isobaric_expansion_coefficient": expansion,
            "temperature_viscosity_coefficient": walther_slope(t, s["temperature"], s["kinematic_viscosity"]) + expansion}


# ----------------------------------------------------------------------------- validation

def validate(doc) -> None:
    if doc.si is None:
        _refuse(f'{PHYSICS} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    _name, p, path = common.entry(doc)
    if doc.data.get("mesh"):
        _refuse(f"mesh: a contact is not meshed; its grid has node_count nodes ({path}.node_count)", "mesh")
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {PHYSICS} takes {{"type": "single"}} (one steady operating point)', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {PHYSICS} is headless; set results.plots to false", "results.plots")
    block = doc.si["geometry"]["contact"]
    _check_bodies(doc, block)
    _check_oil(doc, p, path)
    speeds = p["wall_velocity"]
    for name in speeds:
        if name not in block["bodies"]:
            _refuse(f"{name!r} is not a body of this contact (they are {', '.join(block['bodies'])})",
                    f"{path}.wall_velocity.{name}", "E-SELECTION-UNKNOWN")
    for name in block["bodies"]:
        if name not in speeds:
            _refuse(f"give the speed of {name}'s surface at the contact, 0 m/s if it stands still", f"{path}.wall_velocity.{name}",
                    "E-KEY-MISSING")
    if sum(speeds.values()) == 0:
        _refuse("the two surface speeds must not add up to zero: nothing then carries oil into the contact. Both are counted "
                "positive in the same direction", f"{path}.wall_velocity", "E-DOMAIN")
    _check_heat(doc, block, p, path)
    if block["shape"] == "line" and p.get("node_count", 100) < 100:
        _refuse("a line contact needs at least 100 nodes", f"{path}.node_count", "E-DOMAIN")
    if block["shape"] == "point" and p.get("node_count", 129) % 2 == 0:
        _refuse("a point contact needs an odd number of nodes", f"{path}.node_count", "E-DOMAIN")


def _check_bodies(doc, block):
    bodies, shape = block["bodies"], block["shape"]
    if len(bodies) != 2:
        _refuse(f"{BLOCK}.bodies: a contact has two bodies, not {len(bodies)}", f"{BLOCK}.bodies")
    wanted = 2 if shape == "point" else 1
    for name, body in bodies.items():
        where = f"{BLOCK}.bodies.{name}"
        if len(body["radius"]) != wanted:
            _refuse("a body of a point contact has two radii, along and across the motion; write \"flat\" for a flat side" if wanted == 2
                    else "a body of a line contact has one radius, or \"flat\"", f"{where}.radius", "E-VALUE-FORM")
        for k, r in enumerate(body["radius"]):
            if r == 0:
                _refuse("a radius of curvature is not 0; write \"flat\" for a flat side", f"{where}.radius[{k}]", "E-DOMAIN")
        _constants(doc, body["material"], ("youngs_modulus", "poisson_ratio"), f"{where}.material", f"the body {name}")
        modulus = doc.si["materials"][body["material"]]["youngs_modulus"]
        if modulus < SOFTEST:
            _refuse(f"a Young's modulus of {modulus:g} Pa is softer than a gel; steel has about 210 GPa", f"materials.{body['material']}.youngs_modulus",
                    "E-DOMAIN")
    if shape == "line" and "length" not in block:
        _refuse("a line contact needs the length of the roller, which carries the force", f"{BLOCK}.length", "E-KEY-MISSING")
    if shape == "line" and not block["length"] > 0:
        _refuse("the length of the roller must be positive", f"{BLOCK}.length", "E-DOMAIN")
    if shape == "point" and "length" in block:
        _refuse(f'{BLOCK}.length: a point contact has no length; it belongs to shape "line"', f"{BLOCK}.length")
    one, two = bodies
    for k, side in enumerate(("along", "across")[:wanted]):
        if sum(_curvatures(block, k)) <= 0:
            radii = [bodies[n]["radius"][k] for n in (one, two)]
            hollow = next((n for n, r in zip((one, two), radii) if r != "flat" and r < 0), None)
            why = (f"the hollow of {hollow} is as tight as the other body or tighter {side} the motion, so they do not touch at one place; the "
                   "hollow radius must be the larger one" if hollow else f"both bodies are flat {side} the motion" + (
                       ': use shape "line"' if shape == "point" else ""))
            _refuse(why, f"{BLOCK}.bodies.{hollow or one}.radius[{k}]", "E-DOMAIN")


def _curvatures(block, k):
    return [0.0 if body["radius"][k] == "flat" else 1 / float(body["radius"][k]) for body in block["bodies"].values()]


def reduced_radii(block):
    """The reduced radii along and (for a point contact) across the motion, 1/R = 1/R1 + 1/R2, in m."""
    return tuple(1 / sum(_curvatures(block, k)) for k in range(2 if block["shape"] == "point" else 1))


def _constants(doc, material, keys, where, what):
    record = (doc.si.get("materials") or {}).get(material) or {}
    for key in keys:
        if key not in record:
            _refuse(f"material {material} gives no {key}, which {what} needs", where, "E-PROPERTY-MISSING")
        if isinstance(record[key], bool) or not isinstance(record[key], (int, float)):
            _refuse(f"materials.{material}.{key}: {PHYSICS} takes one constant value", f"materials.{material}.{key}")


def _heat_data(doc, block, p):
    """(path, key, material, what) of every datum ``heat`` needs; the oil's slope comes from a data sheet if there is one."""
    oil, materials = p["lubricant"], doc.si["materials"]
    keys = OIL_HEAT_KEYS if "data_sheet" in materials[oil] else OIL_HEAT_KEYS + SLOPE_KEYS
    out = [(f"materials.{oil}.{k}", k, oil, "the oil") for k in keys]
    return out + [(f"materials.{b['material']}.{k}", k, b["material"], f"the body {n}") for n, b in block["bodies"].items() for k in BODY_HEAT_KEYS]


def _check_heat(doc, block, p, path):
    materials = doc.si["materials"]
    if "data_sheet" in materials[p["lubricant"]]:
        for key in ("temperature_viscosity_coefficient", "isobaric_expansion_coefficient"):
            if key in materials[p["lubricant"]]:
                _refuse(f"materials.{p['lubricant']}.{key}: the data_sheet gives it already", f"materials.{p['lubricant']}.{key}")
    needed = _heat_data(doc, block, p)
    if not p.get("heat"):
        if block["shape"] == "line" and "heat" not in p and all(k in materials[m] for _w, k, m, _what in needed) and not any(
                d.code == "I-EHL-HEAT-UNUSED" for d in doc.diagnostics):
            _note(doc, "I-EHL-HEAT-UNUSED", f"{path}.heat", "the materials have all the data to include the heat of the film, and heat is not set: the "
                  "result is that of an oil at one temperature. Set heat to true, or to false to keep it so")
        return
    if block["shape"] != "line":
        _refuse("heat is solved for a line contact only", f"{path}.heat", "E-CONTRACT")
    for where, key, material, what in needed:
        if key not in materials[material]:
            _refuse(f"heat needs the {key} of {what}, material {material}", where, "E-KEY-MISSING")
        _constants(doc, material, (key,), where, what)
    for name, speed in p["wall_velocity"].items():
        if speed == 0:
            _refuse(f"the surface of {name} stands still relative to the contact: with heat it would never cool, and has no steady temperature",
                    f"{path}.wall_velocity.{name}", "E-DOMAIN")


def _check_oil(doc, p, path):
    name = p["lubricant"]
    m = (doc.si.get("materials") or {}).get(name) or {}
    where = f"materials.{name}"
    if "pressure_viscosity_coefficient" not in m:
        _refuse(f"{name} needs its pressure_viscosity_coefficient at the temperature of the contact: the film grows about as its "
                "square root. Data sheets seldom give it; ask the supplier. The lubricants measured in NASA TN D-7736 have 1.4e-8 to "
                "4.5e-8 1/Pa at 38 degC, most of them less when hot. No value is assumed", f"{where}.pressure_viscosity_coefficient", "E-KEY-MISSING")
    direct = [k for k in ("dynamic_viscosity", "mass_density") if k in m]
    if "data_sheet" in m and direct:
        _refuse(f"{where}.{direct[0]}: give the oil once, by its data_sheet or by {' and '.join(direct)} at the temperature of the "
                "contact", f"{where}.{direct[0]}")
    if "data_sheet" not in m:
        if "dynamic_viscosity" not in m:
            _refuse(f"{name} needs a data_sheet (kinematic viscosity at two temperatures, density) or its dynamic_viscosity at the "
                    "temperature of the contact", f"{where}.data_sheet", "E-KEY-MISSING")
        _constants(doc, name, direct, f"{path}.lubricant", "the lubricant")
        return
    s, sheet = m["data_sheet"], f"{where}.data_sheet"
    for key in ("temperature", "kinematic_viscosity"):
        if len(s[key]) != 2:
            _refuse(f"give two values of {key}, such as those at 40 and 100 degC", f"{sheet}.{key}", "E-VALUE-FORM")
    (t1, t2), (v1, v2) = s["temperature"], s["kinematic_viscosity"]
    if t1 == t2:
        _refuse("the two temperatures are the same", f"{sheet}.temperature", "E-DOMAIN")
    if (v1 - v2) * (t2 - t1) <= 0:
        _refuse("the viscosity of a liquid falls as it gets warmer; the two values are in the order of the two temperatures",
                f"{sheet}.kinematic_viscosity", "E-DOMAIN")
    limit = f"below {1e6 * THINNEST_OIL:g} mm^2/s, where the Walther equation with the constant 0.7 does not hold"
    if min(v1, v2) < THINNEST_OIL:
        _refuse(f"a kinematic viscosity {limit}; give the oil by its dynamic_viscosity at the temperature of the contact",
                f"{sheet}.kinematic_viscosity", "E-DOMAIN")
    t = float(p["temperature"])
    if not 1 + s["isobaric_expansion_coefficient"] * (t - s["density_temperature"]) > 0:
        _refuse("the expansion leaves no density at the temperature of the contact", f"{sheet}.isobaric_expansion_coefficient", "E-DOMAIN")
    if walther_viscosity(t, (t1, t2), (v1, v2)) < THINNEST_OIL:
        _refuse(f"at this temperature the kinematic viscosity of {name} is {limit}; give the oil by its dynamic_viscosity",
                f"{path}.temperature", "E-DOMAIN")
    if not min(t1, t2) <= t <= max(t1, t2):
        text = (f"{t - 273.15:.4g} degC lies outside the {min(t1, t2) - 273.15:.4g} to {max(t1, t2) - 273.15:.4g} degC at which the viscosity of "
                f"{name} is given: it is extrapolated by the Walther equation")
        if not any(d.code == "W-OIL-EXTRAPOLATED" for d in doc.diagnostics):
            _note(doc, "W-OIL-EXTRAPOLATED", f"{path}.temperature", text)


# ----------------------------------------------------------------------------- the solve

def solver_arguments(doc) -> dict:
    """The keyword arguments of the engine for a validated document, SI."""
    from galerkin import elastohydrodynamic as engine
    _name, p, _path = common.entry(doc)
    block, oil = doc.si["geometry"]["contact"], oil_at_temperature(doc)
    materials = [doc.si["materials"][b["material"]] for b in block["bodies"].values()]
    law = engine.RoelandsViscosity if p["viscosity_law"] == "roelands" else engine.BarusViscosity
    viscosity = oil.dynamic_viscosity if oil.pressure_viscosity_coefficient == 0 else law(
        dynamic_viscosity=oil.dynamic_viscosity, pressure_viscosity_coefficient=oil.pressure_viscosity_coefficient)
    radii, force = reduced_radii(block), float(p["force"])
    out = {"reduced_radius": radii, "force": force} if block["shape"] == "point" else {
        "reduced_radius": radii[0], "force_per_depth": force / float(block["length"])}
    out.update(wall_velocity=tuple(float(p["wall_velocity"][n]) for n in block["bodies"]), dynamic_viscosity=viscosity,
               youngs_modulus=tuple(float(m["youngs_modulus"]) for m in materials),
               poisson_ratio=tuple(float(m["poisson_ratio"]) for m in materials), compressibility=p["compressibility"])
    out.update({k: p[k] for k in ("inlet_length", "node_count") if k in p})
    if p.get("heat"):
        out.update(heat_arguments(doc))
    return out


def heat_arguments(doc) -> dict:
    """``oil_heat`` and ``body_heat`` of the engine; a value the engine does not take is refused at its path."""
    from galerkin import elastohydrodynamic as engine
    _name, p, _path = common.entry(doc)
    materials = doc.si["materials"]

    def build(record, values, material):
        try:
            return record(**values)
        except ValueError as exc:
            key = max((k for k in values if str(exc).startswith(k)), key=len, default=None)
            where = f"materials.{material}" + (f".{key}" if key in materials[material] else ".data_sheet" if "data_sheet" in materials[material] else "")
            _refuse(f"{where}: {exc}", where, "E-DOMAIN")
    return {"oil_heat": build(engine.OilHeat, heat_of_oil(doc), p["lubricant"]), "body_heat": tuple(
        build(engine.BodyHeat, {k: float(materials[b["material"]][k]) for k in BODY_HEAT_KEYS}, b["material"])
        for b in doc.si["geometry"]["contact"]["bodies"].values())}


def run(doc, verbose=True):
    from galerkin import elastohydrodynamic as engine
    doc.validate()
    doc = doc.copy()
    doc.validate()
    _name, p, path = common.entry(doc)
    shape = doc.si["geometry"]["contact"]["shape"]
    try:
        kwargs = solver_arguments(doc)
    except DocumentError:
        raise
    except ValueError as exc:                                                            # the range of a law's constants
        _refuse(f"materials.{p['lubricant']}.pressure_viscosity_coefficient: {exc}",
                f"materials.{p['lubricant']}.pressure_viscosity_coefficient", "E-DOMAIN")
    start = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            solved = getattr(engine, HEAT_ENGINE if p.get("heat") else ENGINES[shape])(**kwargs)
        except ValueError as exc:
            common.solver_refusal(exc, path)
    places = {"grid_error": f"{path}.node_count", "spike_step": f"{path}.node_count", "outlet_nodes": f"{path}.node_count",
              "inlet_length_ratio": f"{path}.inlet_length"}
    for w in caught:
        topic = getattr(w.message, "topic", None)
        if topic == "slide_to_roll_ratio":                                              # the kind says that itself, in W-EHL-FRICTION
            continue
        if topic in CODES:
            _note(doc, CODES[topic], places.get(topic, path), str(w.message))
        else:
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)          # the run records it as W-ENGINE
    seconds = time.perf_counter() - start
    warm, solved = (solved, solved.contact) if p.get("heat") else (None, solved)
    result = ContactRunResult(doc, solved, kwargs, oil_at_temperature(doc), seconds, warm=warm)
    result.look()
    lines = [doc.summary(), *result.result_lines()]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, lines)
    if verbose:
        print("\n".join(lines))
    return result


# ----------------------------------------------------------------------------- the result

@dataclass
class ContactRunResult:
    """The result of a contact document: ``solved`` is galerkin's PointContactResult or LineContactResult, ``inputs`` what it was
    called with, ``oil`` the lubricant at the contact's temperature. ``warm`` is the ThermalLineContactResult of a document with ``heat``, whose
    contact ``solved`` then is, and None otherwise."""
    doc: object
    solved: object
    inputs: dict
    oil: Oil
    seconds: float
    log: list = field(default_factory=list)
    warm: object = None

    physics_type = PHYSICS
    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    @property
    def shape(self):
        return self.doc.si["geometry"]["contact"]["shape"]

    @property
    def smallest_film_parameter(self):
        """The smallest film over the combined RMS roughness; None unless both roughnesses are given."""
        rough = [b.get("rms_roughness") for b in self.doc.si["geometry"]["contact"]["bodies"].values()]
        return None if None in rough else self.solved.smallest_gap / math.hypot(*rough)

    @property
    def film_friction_force(self):
        """``{body: N}``, along the motion."""
        s, (one, two) = self.solved, self.doc.si["geometry"]["contact"]["bodies"]
        if self.shape == "point":
            force = s.film_friction_force
        else:
            length = float(self.doc.si["geometry"]["contact"]["length"])
            force = {k: v * length for k, v in s.film_friction_force_per_depth.items()}
        return {one: float(force["lower"]), two: float(force["upper"])}

    @property
    def film_friction_coefficient(self):
        """``{body: force of the film on it over the load}``, positive along a positive wall_velocity. The two are not opposite: the pressure
        gradient pushes on both bodies."""
        load = float(common.entry(self.doc)[1]["force"])
        return {name: force / load for name, force in self.film_friction_force.items()}

    @property
    def largest_friction_coefficient(self):
        return max(abs(v) for v in self.film_friction_coefficient.values())

    @property
    def slide_to_roll_ratio(self):
        """The difference of the surfaces' speeds over their mean."""
        one, two = (float(v) for v in common.entry(self.doc)[1]["wall_velocity"].values())
        return abs(one - two) / abs(0.5 * (one + two))

    @property
    def heat_note(self):
        if self.warm is not None:
            return "The oil heats up here, but does not thin or yield under shear."
        t = float(common.entry(self.doc)[1]["temperature"]) - 273.15
        return (f"The film is that of oil at {t:.4g} degC everywhere. Heat made at the inlet, by sliding or by fast rolling, makes the real film thinner; "
                "this document cannot see it.")

    def look(self):
        """The findings of the kind itself: roughness, sliding and the height of the pressure spike."""
        from galerkin import elastohydrodynamic as engine
        _name, p, path = common.entry(self.doc)
        ratio = self.smallest_film_parameter
        if ratio is not None and ratio < SEPARATED * (1 - ROUNDING):
            _note(self.doc, "W-EHL-ROUGHNESS", f"{BLOCK}.bodies", f"the smallest film is {ratio:.2g} times the combined RMS roughness, "
                  + (f"below {TOUCHING:g}: the surfaces touch, and a film between smooth surfaces does not describe this contact" if ratio < TOUCHING
                     else f"below {SEPARATED:g}: the highest asperities may touch"))
        self._look_at_the_friction(path, ratio)
        self._look_at_the_hottest_oil(p, path)
        step = self.solved.validity["spike_step"]
        if self.shape == "point" and step > engine.POINT_STEP_LIMIT:
            _note(self.doc, "I-EHL-SPIKE", f"{path}.node_count", f"neighbouring nodes differ by {step:.2g} of the Hertz pressure: the grid sets "
                  "the height of the pressure spike. The film is hardly affected")

    @property
    def hottest(self):
        """(rise in K, position along the motion in m) of the hottest oil; None without heat."""
        if self.warm is None:
            return None
        t = self.warm.temperature_rise
        return float(t.max()), float(self.warm.position[int(np.unravel_index(np.argmax(t), t.shape)[0])])

    @property
    def surface_rise(self):
        """``{body: largest rise of its surface, K}``."""
        return dict(zip(self.doc.si["geometry"]["contact"]["bodies"], (float(v.max()) for v in self.warm.wall_temperature_rise)))

    @property
    def heat_rate(self):
        """W: made by ``shear`` and ``compression``, taken by each body under ``bodies`` and carried off by the ``oil``."""
        length, rate = float(self.doc.si["geometry"]["contact"]["length"]), self.warm.heat_rate_per_depth
        one, two = self.doc.si["geometry"]["contact"]["bodies"]
        return {"shear": length * rate["shear"], "compression": length * rate["compression"],
                "bodies": {one: length * rate["lower"], two: length * rate["upper"]}, "oil": length * rate["carried"]}

    def _look_at_the_hottest_oil(self, p, path):
        sheet = self.doc.si["materials"][p["lubricant"]].get("data_sheet")
        if self.warm is None or sheet is None or any(d.code == "W-OIL-EXTRAPOLATED" for d in self.doc.diagnostics):
            return
        hot, most = float(p["temperature"]) + self.hottest[0], max(sheet["temperature"])
        if hot > most:
            _note(self.doc, "W-OIL-EXTRAPOLATED", f"{path}.temperature", f"the hottest oil has {hot - 273.15:.4g} degC, above the {most - 273.15:.4g} degC up "
                  f"to which the viscosity of {p['lubricant']} is given")

    def _look_at_the_friction(self, path, ratio):
        slide, share, parts = self.slide_to_roll_ratio, self.largest_friction_coefficient, []
        left_out = "the oil heats up, thins under shear and yields" if self.warm is None else "the oil thins under shear and yields"
        if slide > SLIDING * (1 + ROUNDING):
            parts.append(f"the surfaces slide at {slide:.2g} of their mean speed. The solver leaves out that {left_out}.")
            if ratio is not None and ratio < SEPARATED * (1 - ROUNDING):
                parts.append(f"film_friction_force, {share:.2g} of the load, is the oil's part only: where the surfaces touch, their friction comes on top.")
            else:
                parts.append(f"film_friction_force, {share:.2g} of the load, " + (
                    "is usually too high; under strong sliding it can be many times too large." if self.warm is None else
                    "can be too high or too low: beside measured steel disks it was 0.8 to 2 times the measured one."))
                parts.append("Give rms_roughness to see whether the surfaces are apart." if ratio is None else "By this film, which is estimated too thick, "
                             f"the surfaces are apart ({ratio:.2g} times their roughness).")
        if share > MOST_SHEAR:
            parts.append(f"the film would carry {share:.2g} of the load as shear, more than oils are known to: the friction number is not physical.")
        if parts and self.warm is None and self.shape == "line":
            parts.append("Set heat to true to include the heat.")
        if parts:
            _note(self.doc, "W-EHL-FRICTION", f"{path}.wall_velocity", " ".join(parts))

    def arrays(self) -> dict:
        """The fields on the grid; a point contact's nodes are ``node_coordinates`` (along, across, 2), a line's ``position``."""
        s = self.solved
        where = {"position": np.asarray(s.position, dtype=float)} if self.shape == "line" else {
            "node_coordinates": np.stack(np.meshgrid(s.position_x, s.position_y, indexing="ij"), axis=-1)}
        out = {**where, **{k: np.asarray(getattr(s, k), dtype=float) for k in ("pressure", "gap", "film_fraction")}}
        if self.warm is not None:
            w = self.warm
            out.update(column_position=np.asarray(w.position), layer_position=np.asarray(w.layer_position), temperature_rise=np.asarray(w.temperature_rise),
                       surface_temperature_rise=np.asarray(w.wall_temperature_rise), velocity=np.asarray(w.velocity),
                       dynamic_viscosity=np.asarray(w.dynamic_viscosity))
        return out

    def result_lines(self):
        s, ratio = self.solved, self.smallest_film_parameter
        out = [f"oil at {float(common.entry(self.doc)[1]['temperature']) - 273.15:.4g} degC: dynamic viscosity {self.oil.dynamic_viscosity:.4g} Pa s"
               + ("" if self.oil.mass_density is None else f", density {self.oil.mass_density:.4g} kg/m^3"),
               f"smallest film {1e6 * s.smallest_gap:.4g} um, central film {1e6 * s.central_gap:.4g} um, Hertz pressure "
               f"{1e-6 * s.hertz_pressure:.4g} MPa"]
        if ratio is not None:
            out.append(f"smallest film over the combined RMS roughness {ratio:.3g}")
        if self.warm is not None:
            heat, (rise, _at) = self.heat_rate, self.hottest
            out.append(f"hottest oil {rise:.4g} K above the oil that enters; surfaces " + ", ".join(f"{n} {v:.4g} K" for n, v in self.surface_rise.items())
                       + f"; heat made {heat['shear'] + heat['compression']:.4g} W")
        out.append(self.heat_note)
        return out

    def summary(self) -> dict:
        vo, ta = results_common.value_object, results_common.tagged_array
        doc, s = self.doc, self.solved
        name, p, _path = common.entry(doc)
        block = doc.si["geometry"]["contact"]
        grid = ["along"] if self.shape == "line" else ["along", "across"]
        maps = results_common.field_maps({k: {"quantity": k, "location": "grid", "shape": list(a.shape)}
                                          for k, a in self.arrays().items()})
        del maps["field_time_axes"], maps["field_components"]
        used = [p["lubricant"], *(b["material"] for b in block["bodies"].values())]
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": PHYSICS,
               **results_common.envelope(doc, result_format=RESULT_FORMAT, field_layout=FIELD_LAYOUT,
                                         timing_=results_common.timing(0.0, self.seconds)), **maps,
               "engine": f"galerkin.elastohydrodynamic.{HEAT_ENGINE if self.warm is not None else ENGINES[self.shape]}", "study": {"type": "single"},
               "materials": results_common.material_summary({m: {k: v for k, v in doc.si["materials"][m].items() if k != "data_sheet"}
                                                             for m in dict.fromkeys(used)}),
               "shape": self.shape, "bodies": list(block["bodies"]),
               "temperature": vo(p["temperature"], "temperature"), "force": vo(p["force"], "contact_load"),
               "dynamic_viscosity": vo(self.oil.dynamic_viscosity, "dynamic_viscosity"),
               "reduced_radius": ta(reduced_radii(block), "reduced_radius"), "axes": grid,
               "smallest_gap": vo(s.smallest_gap, "gap"), "central_gap": vo(s.central_gap, "gap"),
               "maximum_pressure": vo(float(np.max(s.pressure)), "pressure"), "hertz_pressure": vo(s.hertz_pressure, "hertz_pressure"),
               "hertz_half_width": ta(s.hertz_half_widths if self.shape == "point" else (s.hertz_half_width,), "length"),
               "load_parameter": s.load_parameter, "material_parameter": s.material_parameter,
               "film_friction_force": {k: vo(v, "film_friction_force") for k, v in self.film_friction_force.items()},
               "film_friction_coefficient": {k: vo(v, "film_friction_coefficient") for k, v in self.film_friction_coefficient.items()},
               "slide_to_roll_ratio": vo(self.slide_to_roll_ratio, "slide_to_roll_ratio"), "heat_note": self.heat_note,
               "iterations": int(s.iterations), "residual": float(s.residual),
               "validity": {k: None if v is None else float(v) for k, v in s.validity.items()}, "statement": s.statement}
        if self.oil.mass_density is not None:
            out["mass_density"] = vo(self.oil.mass_density, "mass_density")
            out["kinematic_viscosity"] = vo(self.oil.kinematic_viscosity, "kinematic_viscosity")
        if self.warm is not None:
            rise, at = self.hottest
            heat = self.heat_rate
            out.update(
                maximum_temperature_rise=vo(rise, "temperature_rise"), hottest_position=vo(at, "column_position"),
                maximum_surface_temperature_rise={k: vo(v, "surface_temperature_rise") for k, v in self.surface_rise.items()},
                heat_rate={k: {n: vo(w, "heat_rate") for n, w in v.items()} if k == "bodies" else vo(v, "heat_rate") for k, v in heat.items()},
                temperature_viscosity_coefficient=vo(self.inputs["oil_heat"].temperature_viscosity_coefficient, "temperature_viscosity_coefficient"),
                heat_validity={k: float(v) for k, v in self.warm.validity.items()}, turns=int(self.warm.turns))
        if self.smallest_film_parameter is not None:
            out["smallest_film_parameter"] = vo(self.smallest_film_parameter, "film_parameter")
        return out

    def save(self, outdir):
        """``summary.json``, ``log.txt``, ``model.json`` and, with ``results.save_fields``, ``fields.npz``."""
        from .joule3d import _write_npz
        from .thermal import _OwnedOutput, model_bytes_03
        owned = _OwnedOutput(outdir)
        try:
            owned.write(".incomplete", lambda f: f.write(b"incomplete contact result\n"))
            summary, model = self.summary(), model_bytes_03(self.doc)
            owned.write("model.json", lambda f: f.write(model))
            owned.write("log.txt", lambda f: f.write(("\n".join(self.log) + "\n").encode("utf-8")))
            if self.doc.si["results"]["save_fields"]:
                extra = {"result_format": RESULT_FORMAT, "field_layout": FIELD_LAYOUT, "metadata_json": results_common.metadata_json(summary)}
                owned.write("fields.npz", lambda f: _write_npz(f, self.arrays().items(), extra))
            owned.write("summary.json", lambda f: f.write(results_common.dumps_summary(summary).encode("utf-8")))
            owned.finish()
        except Exception:
            owned.cleanup()
            raise
        finally:
            owned.close()
        return owned.path


def summary_text(doc) -> str:
    doc.validate()
    name, p, path = common.entry(doc)
    block, shown = doc.si["geometry"]["contact"], common.shown
    radii = " and ".join(f"{1e3 * r:.5g} mm" for r in reduced_radii(block))
    speeds = ", ".join(f"{n} {shown(doc, f'{path}.wall_velocity.{n}')}" for n in block["bodies"])
    return (f"{doc.si['name']} (openphysics 0.3)\n"
            f"  physics {name}: {PHYSICS}, {block['shape']} contact of {' and '.join(block['bodies'])}, reduced "
            f"{'radii' if block['shape'] == 'point' else 'radius'} {radii}\n"
            f"  force {shown(doc, f'{path}.force')}; surface speeds {speeds}; {p['lubricant']} at {shown(doc, f'{path}.temperature')}\n"
            f"  steady, {'with the heat of the film' if p.get('heat') else 'isothermal'}, smooth surfaces; result: {RESULT_FORMAT}")


KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset({PHYSICS}), precedence=103, validate=validate, run=run, summary=summary_text,
    result_types=(ContactRunResult,), fresh_output=True,
    stage_refusal=f"{{stage}} is an EM 2D stage; use run(document) for {PHYSICS}",
    slots=contact_slots(), forms_03=frozenset({"contact"})))
