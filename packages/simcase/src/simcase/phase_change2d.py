# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.phase_change2d``: melting and freezing by the enthalpy method on a rectangle (format 0.3).

One material on one homogeneous rectangle (a flat block, or a version 1 ``2d`` component with no material and no
features), meshed as ``galerkin.rectangle_mesh`` with ``mesh.subdivision_count``. The physics entry names the
material (``physics.<n>.material``): a local record whose ``phase_change`` object gives the solid and liquid
``thermal_conductivity`` and ``volumetric_heat_capacity``, the ``volumetric_latent_heat`` and either a
``melting_temperature`` (isothermal) or a ``solidus_temperature`` and ``liquidus_temperature`` (a mushy range), with
the record's ``source``. The entry takes a uniform ``initial_temperature``, ``prescribed_temperature`` per side (a
constant, or one value per study time), constant ``inward_heat_flux`` and ``convection`` per side, a constant
``heat_source_density`` and ``mass`` (``"lumped"``, the default, or ``"consistent"``); every other side is insulated.
The study is ``{"type": "transient", "time": ...}``.

The solve is ``galerkin.phase_change.solve_phase_change_heat``, which takes one material, planar 2D, and constant
flux, convection and source: a second material, an axisymmetric component, radiation and time-dependent natural
conditions are refused by name. The result (``thermal.phase_change2d-result-v1``) adds to the engine's histories the
latent and sensible parts of the stored heat, the melted area and its length along x, and each step's heat
imbalance. ``W-PHASE-STEP`` warns when more than ``PHASE_STEP_SHARE`` of the nodes go from fully solid to fully
liquid, or back, within one step. Headless (Python and CLI). See docs/packages/simcase/thermal_phase_change2d.md.
"""
from __future__ import annotations

import json
import math
import time
from fractions import Fraction

import numpy as np

from . import views
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

PHYSICS = "thermal.phase_change2d"
KIND_NAME = "thermal_phase_change2d"
RESULT_FORMAT = "thermal.phase_change2d-result-v1"
FIELD_LAYOUT = "thermal-phase-change2d-p1-nodes-v1"
SIDES = ("left", "right", "bottom", "top")
#: the share of the nodes that, going from fully solid to fully liquid (or back) within one step, gives W-PHASE-STEP
PHASE_STEP_SHARE = 0.05
#: the share of the melting material that, melting or freezing within one step, gives it too (many nodes each melting a part)
MELTED_STEP_SHARE = 0.10
#: the one region of the rectangle, the key of the summary's material block
REGION = "domain"
MAX_TRIANGLES = 2_000_000
ENTRY_KEYS = frozenset({"type", "material", "initial_temperature", "prescribed_temperature", "inward_heat_flux",
                        "convection", "heat_source_density", "mass", "time_step_check"})
PHASE_KEYS = ("thermal_conductivity", "volumetric_heat_capacity")
#: the changed quantity of the time-step check in 2D: an area per metre of depth
AREA_UNIT = ("area", "m^2 per metre of depth")
ONE_MATERIAL = (f"{PHYSICS} takes one material on a homogeneous rectangle, named by physics.<n>.material; region "
                "documents with several materials need an engine with region tables")

#: array name -> (registry quantity or None (structural), location, time axis or None, components)
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", None, ["x", "y"]),
    "triangles": (None, "triangle_connectivity", None, None),
    "time": ("time", "requested_times", "time", None),
    "temperature": ("temperature", "nodes", "time", None),
    "liquid_fraction": ("liquid_fraction", "nodes", "time", None),
    "volumetric_enthalpy": ("volumetric_enthalpy", "nodes", "time", None),
    "heat_flux": ("heat_flux", "triangle_centroids", "time", ["x", "y"]),
    "stored_heat_per_depth": ("stored_heat_per_depth", "domain", "time", None),
    "latent_heat_per_depth": ("latent_heat_per_depth", "domain", "time", None),
    "sensible_heat_per_depth": ("sensible_heat_per_depth", "domain", "time", None),
    "melted_area": ("melted_area", "domain", "time", None),
    "melted_length": ("melted_length", "domain", "time", None),
    "generated_heat_rate_per_depth": ("generated_heat_rate_per_depth", "nodes", "time", None),
    "reaction_heat_rate_per_depth": ("reaction_heat_rate_per_depth", "nodes", "time[1:]", None),
    "residual_heat_rate_per_depth": ("residual_heat_rate_per_depth", "nodes", "time[1:]", None),
    "heat_storage_rate_per_depth": ("heat_storage_rate_per_depth", "nodes", "time[1:]", None),
    "outward_prescribed_heat_rate_per_depth": ("outward_prescribed_heat_rate_per_depth", "nodes", "time[1:]", None),
    "outward_convective_heat_rate_per_depth": ("outward_convective_heat_rate_per_depth", "nodes", "time[1:]", None),
    "heat_rate_imbalance_per_depth": ("heat_rate_imbalance_per_depth", "domain", "time[1:]", None),
    "iteration_count": ("iteration_count", "domain", "time[1:]", None),
}
#: the region form's arrays: the nodal fields as above; per region (one column per region in mesh order, the
#: summary's ``mesh.regions``) the latent and sensible heat (their sum is the region's stored heat) and the melted area
REGION_FIELDS = {**{k: v for k, v in FIELDS.items() if k not in ("melted_length", "latent_heat_per_depth",
                                                                   "sensible_heat_per_depth", "melted_area")},
                 "triangle_regions": (None, "triangles", None, None),
                 "latent_heat_per_depth": ("latent_heat_per_depth", "regions", "time", None),
                 "sensible_heat_per_depth": ("sensible_heat_per_depth", "regions", "time", None),
                 "melted_area": ("melted_area", "regions", "time", None)}
BALANCE_EQUATION = ("heat_rate_imbalance_per_depth = sum(heat_storage_rate_per_depth) - sum(generated_heat_rate_per_depth "
                    "at the step end) - sum(reaction_heat_rate_per_depth) + sum(outward_prescribed_heat_rate_per_depth) "
                    "+ sum(outward_convective_heat_rate_per_depth)")
LATENT_DEFINITION = ("latent_heat_per_depth = sum_i w_i f_i L (w the lumped nodal weights, f the liquid fraction); "
                     "sensible_heat_per_depth = stored_heat_per_depth - latent_heat_per_depth")
MELTED_DEFINITION = ("melted_area = sum_i w_i f_i (m^2); melted_length = melted_area / height, the "
                     "front's position along x only for a straight front parallel to the y sides")


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- reading

def _slots():
    p = "physics.*{" + PHYSICS + "}"

    def q(key, quantity, forms=("QS", "AV"), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [PHYSICS], "required": True},
           {"pattern": f"{p}.material", "kind": "ref"},
           q("initial_temperature", "initial_temperature", ("QS", "AV", "OBJECT"), required=True),
           q("initial_temperature.*", "initial_temperature"),
           obj("prescribed_temperature"), q("prescribed_temperature.*", "prescribed_temperature", ("QS", "AV", "TA")),
           obj("inward_heat_flux"), q("inward_heat_flux.*", "inward_heat_flux"),
           obj("convection"), obj("convection.*"),
           q("convection.*.heat_transfer_coefficient", "heat_transfer_coefficient", required=True),
           q("convection.*.ambient_temperature", "ambient_temperature", required=True),
           q("heat_source_density", "heat_source_density"),
           {"pattern": f"{p}.mass", "kind": "enum", "values": ["lumped", "consistent"], "default": "lumped",
            "default_reason": "the engine's default: a lumped mass keeps a sharp front monotone"},
           {"pattern": f"{p}.time_step_check", "kind": "bool"},
           refused("thermal_conductivity", f"{PHYSICS} reads k per phase from materials.<m>.phase_change.solid and "
                   ".liquid; remove it here"),
           refused("volumetric_heat_capacity", f"{PHYSICS} reads c per phase from materials.<m>.phase_change.solid "
                   "and .liquid; remove it here"),
]
    out += [{"pattern": "materials.*", "kind": "override", "library": "none",
             "reads": {PHYSICS: ["thermal_conductivity", "volumetric_heat_capacity"]}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": {"save_fields": True, "plots": False},
             "default_reason": "structural default of heat documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of heat documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of heat documents (headless)"}]
    return tuple(out)


#: physics keys of the other heat kinds this solve does not take, refused by name (before the slots, so the slot
#: table keeps them for the kinds that read them)
NOT_TAKEN = {"radiation": "galerkin's phase-change solve takes no radiation",
             "enclosure_radiation": "galerkin's phase-change solve takes no radiation",
             "natural_convection": "galerkin's phase-change solve takes constant convection only"}


def refuse_03(tree):
    """Before the slots: radiation or natural convection on the entry, and an axisymmetric component, refused by name.
    A version 1 component with a background material or features is the region form (phase_change2d_regions)."""
    physics = tree.get("physics") if isinstance(tree, dict) else None
    for name, entry in (physics.items() if isinstance(physics, dict) else ()):
        if isinstance(entry, dict) and entry.get("type") == PHYSICS:
            for key, why in NOT_TAKEN.items():
                if key in entry:
                    return (f"physics.{name}.{key}", f"{PHYSICS}: {why}")
            initial = entry.get("initial_temperature")
            if isinstance(initial, dict) and "type" in initial:
                return (f"physics.{name}.initial_temperature",
                        f"{PHYSICS} takes a uniform initial temperature, or one per region in a region document; an "
                        f"{initial['type']!r} initial temperature is not taken")
    geometry = tree.get("geometry") if isinstance(tree, dict) else None
    components = geometry.get("components") if isinstance(geometry, dict) else None
    if not isinstance(components, dict):
        return None
    for cname, comp in components.items():
        if not isinstance(comp, dict):
            continue
        at = f"geometry.components.{cname}"
        if comp.get("dimension") == "axisymmetric":
            return (f"{at}.dimension", f"{PHYSICS} is planar: galerkin's phase-change solve has no axisymmetric form")
        if comp.get("dimension") == "3d":
            return (f"{at}.dimension", f"{PHYSICS} is planar: give one 2d component")
    return None


def _entry(doc):
    name, p = next(iter(doc.si["physics"].items()))
    return name, p, f"physics.{name}"


def phase_record(doc):
    """``(material name, SI phase_change record)`` of a validated document."""
    name, p, path = _entry(doc)
    mname = p["material"]
    return mname, doc.si["materials"][mname]["phase_change"]


def melting_range(record) -> tuple[float, float]:
    """``(solidus, liquidus)`` K of an SI phase_change record."""
    if "melting_temperature" in record:
        t = float(record["melting_temperature"])
        return t, t
    return float(record["solidus_temperature"]), float(record["liquidus_temperature"])


def _validate_record(doc, mname):
    where = f"materials.{mname}"
    materials = doc.si.get("materials") or {}
    if mname.startswith("physmat:"):
        _refuse(f'"{mname}": physmat has no phase-change record; write a local record with a phase_change object and '
                "its source", where)
    record = materials.get(mname)
    if not isinstance(record, dict) or "phase_change" not in record:
        _refuse(f"{where}: {PHYSICS} needs a phase_change object (solid, liquid, volumetric_latent_heat and the "
                "melting temperature or range)", f"{where}.phase_change", "E-KEY-MISSING")
    extra = sorted(set(record) - {"phase_change", "source"})
    if extra:
        _refuse(f"{where}.{extra[0]}: {PHYSICS} reads the material from its phase_change object only",
                f"{where}.{extra[0]}", "E-KEY-UNKNOWN")
    if not isinstance(doc.data["materials"][mname].get("source"), str) or not doc.data["materials"][mname]["source"]:
        _refuse(f"{where}.source: give the source of the phase-change values (none of them comes from physmat)",
                f"{where}.source", "E-KEY-MISSING")
    pc = record["phase_change"]
    at = f"{where}.phase_change"
    for phase in ("solid", "liquid"):
        if phase not in pc:
            _refuse(f"{at}.{phase}: give its thermal_conductivity and volumetric_heat_capacity", f"{at}.{phase}",
                    "E-KEY-MISSING")
        for key in PHASE_KEYS:
            if key not in pc[phase]:
                _refuse(f"{at}.{phase}.{key}: required", f"{at}.{phase}.{key}", "E-KEY-MISSING")
            if not float(pc[phase][key]) > 0:
                _refuse(f"{at}.{phase}.{key}: must be positive", f"{at}.{phase}.{key}", "E-DOMAIN")
    if "volumetric_latent_heat" not in pc:
        _refuse(f"{at}.volumetric_latent_heat: required (0 J/m^3 for none)", f"{at}.volumetric_latent_heat",
                "E-KEY-MISSING")
    if not float(pc["volumetric_latent_heat"]) >= 0:
        _refuse(f"{at}.volumetric_latent_heat: must not be negative", f"{at}.volumetric_latent_heat", "E-DOMAIN")
    has_melt = "melting_temperature" in pc
    has_range = "solidus_temperature" in pc or "liquidus_temperature" in pc
    if has_melt == has_range:
        _refuse(f"{at}: give melting_temperature (isothermal) or solidus_temperature and liquidus_temperature (a "
                "mushy range), not both and not neither", f"{at}.melting_temperature" if has_melt else at,
                "E-KEY-MISSING" if not has_melt else "E-CONTRACT")
    if has_range:
        for key in ("solidus_temperature", "liquidus_temperature"):
            if key not in pc:
                _refuse(f"{at}.{key}: a mushy range needs both ends", f"{at}.{key}", "E-KEY-MISSING")
        if not float(pc["solidus_temperature"]) < float(pc["liquidus_temperature"]):
            _refuse(f"{at}.liquidus_temperature: must be above solidus_temperature (equal values: give "
                    "melting_temperature)", f"{at}.liquidus_temperature", "E-DOMAIN")
    range_warnings(doc, mname)


# ----------------------------------------------------------------------------- range warnings

#: a phase's heat capacity per volume, J/(m^3 K), outside which the record check gives W-MAGNITUDE. Solids and
#: liquids lie between about 4.4e5 (caesium) and 4.2e6 (water); a heat capacity per mass written here is below 2e4.
#: The shared band of volumetric_heat_capacity starts at 1e3 to admit gases, so it does not catch that slip
PHASE_HEAT_CAPACITY_RANGE = (Fraction(10) ** 5, Fraction(10) ** 7)
#: the latent heat of melting per volume, J/m^3, outside which the record check gives W-MAGNITUDE (0, no latent
#: heat, passes). Metals, salts, waxes and ice lie between about 3e7 (caesium) and 1e10 (boron); moist ground with a
#: few per cent ice and solid hydrogen lie between 2e6 and 1e7. A latent heat per mass written here is below 2e6,
#: except boron's (about 4.6e6 J/kg), which passes
LATENT_HEAT_RANGE = (2 * Fraction(10) ** 6, 2 * Fraction(10) ** 10)
#: an absolute temperature of a phase-change document written in K or mK below this (K) gives W-CELSIUS-AS-KELVIN,
#: whatever the document's other temperatures are
CRYOGENIC_BELOW = Fraction(150)
#: the phase-change kinds, whose documents the temperature check covers
PHASE_CHANGE_KINDS = ("thermal.phase_change2d", "thermal.phase_change3d")


def _accept_hint(code):
    return (" If the value is right, acknowledge it on the value with a reason: "
            f'{{"value": ..., "accept": {{"{code}": "<reason>"}}}}.')


def _authored(doc, segments):
    """``(value as written, display path, reasons of its accept)`` at ``segments`` of the authored tree, or None. An
    annotated value ``{"value": ..., "accept": {...}}`` gives its inner value at ``<path>.value``, as the reader's
    warnings do."""
    from .reader import display_path
    node = doc.data
    for key in segments:
        if not isinstance(node, dict) or key not in node:
            return None
        node = node[key]
    reasons = {}
    if isinstance(node, dict) and "value" in node and "accept" in node:
        accepts = getattr(getattr(doc, "_resolution", None), "accepts", None) or {}
        reasons = accepts.get(display_path(segments)) or {}
        node, segments = node["value"], [*segments, "value"]
    return node, display_path(segments), reasons


def _shown(raw) -> str:
    return json.dumps(raw, ensure_ascii=False) if isinstance(raw, str) else str(raw)


def _g(value) -> str:
    return format(float(value), ".6g")


def _warn(doc, code, path, message, reasons, suggestions=()):
    """Add ``code`` at ``path``, once: a path that already has a warning of the code (an earlier validation) gets no
    second one. It is acknowledged by an ``accept`` beside the value, not by the physics entry's
    ``accept``, as the reader's value warnings are."""
    from physmat.units import Diagnostic
    from .diagnostics import acknowledge
    if any(d.code == code and d.path == path for d in doc.diagnostics):
        return
    found = Diagnostic(code, path, message, suggestions=tuple(suggestions))
    if reasons.get(code) is not None:
        found = acknowledge(found, reasons[code])
    saved = getattr(doc.diagnostics, "accepts", None)
    if saved is not None:
        doc.diagnostics.accepts = {}
    try:
        doc.diagnostics.append(found)
    finally:
        if saved is not None:
            doc.diagnostics.accepts = saved


def _magnitude(doc, segments, quantity, bounds, words):
    from physmat import units
    got = _authored(doc, segments)
    if got is None or isinstance(got[0], (bool, dict, list)) or got[0] is None:
        return
    raw, path, reasons = got
    c = units.convert(raw, quantity)
    if not c.ok or c.exact is None or any(d.code == "W-MAGNITUDE" for d in c.diagnostics):
        return                                      # the reader's own band warns at this path
    lo, hi = bounds
    unit = units.quantity(quantity).unit
    if (c.exact == 0 and quantity == "volumetric_latent_heat") or lo <= c.exact <= hi:
        return
    what, per_mass, product = words
    _warn(doc, "W-MAGNITUDE", path, (
        f"{_shown(raw)} is {_g(c.value)} {unit}, outside the range of {what} of a solid or liquid ({_g(lo)} to "
        f"{_g(hi)} {unit}{'; 0 for none' if quantity == 'volumetric_latent_heat' else ''}). A value per mass, "
        f"{per_mass}, written here? Multiply it by the density ({product})." + _accept_hint("W-MAGNITUDE")), reasons)


def _cryogenic(doc, segments, quantity):
    """W-CELSIUS-AS-KELVIN on a temperature written in K or mK below ``CRYOGENIC_BELOW``: one value, or a list per
    study time checked value by value (one warning at the list's path)."""
    from decimal import Decimal
    from physmat import units
    from physmat.units import Suggestion
    got = _authored(doc, segments)
    if got is None:
        return
    raw, path, reasons = got
    if isinstance(raw, dict) and "values" in raw:
        c = units.convert_array(raw, quantity)
        if not c.ok:
            return
        low = [(i, e) for i, e in enumerate(c.entries)
               if e.unit_text in ("K", "mK") and e.exact is not None and e.exact < CRYOGENIC_BELOW]
        if not low:
            return
        named = ", ".join(f"values[{i}] = {e.number_text} {e.unit_text}" for i, e in low[:3])
        more = f" and {len(low) - 3} more" if len(low) > 3 else ""
        _warn(doc, "W-CELSIUS-AS-KELVIN", path, (
            f"{len(low)} of the {len(c.entries)} values are below {CRYOGENIC_BELOW} K ({named}{more}): cryogenic "
            'temperatures. Check that the list was not meant in degC ("unit": "degC").'
            + _accept_hint("W-CELSIUS-AS-KELVIN")), reasons)
        return
    if isinstance(raw, bool) or not isinstance(raw, (str, int, float, Decimal)):
        return
    c = units.convert(raw, quantity)
    if not c.ok or c.exact is None or c.unit_text not in ("K", "mK") or not c.exact < CRYOGENIC_BELOW:
        return
    hint = f"{c.number_text} degC"
    meant = units.convert(hint, quantity)
    _warn(doc, "W-CELSIUS-AS-KELVIN", path, (
        f"{_shown(raw)} is {_g(c.value)} K, below {CRYOGENIC_BELOW} K: a cryogenic temperature. Check that it was not "
        f"meant in degC ({hint} is {_g(meant.value)} K)." + _accept_hint("W-CELSIUS-AS-KELVIN")), reasons,
        (Suggestion(hint, c.value, meant.value, "K"),) if meant.ok else ())


def range_warnings(doc, mname):
    """Warnings, never refusals, on a phase-change record that the record check has accepted:

    - ``W-MAGNITUDE`` on each phase's ``volumetric_heat_capacity`` outside ``PHASE_HEAT_CAPACITY_RANGE`` and on
      ``volumetric_latent_heat`` outside ``LATENT_HEAT_RANGE`` (0 passes): the slip of a value per mass written per
      volume. Inert regions are not checked here; one can be a gas.
    - ``W-CELSIUS-AS-KELVIN`` on the record's melting, solidus and liquidus temperatures and on the physics entry's
      temperatures (``entry_temperature_warnings``) below ``CRYOGENIC_BELOW``.

    Each is acknowledged on its value: ``{"value": ..., "accept": {"<code>": "<reason>"}}``."""
    base = ["materials", mname, "phase_change"]
    for phase in ("solid", "liquid"):
        _magnitude(doc, [*base, phase, "volumetric_heat_capacity"], "volumetric_heat_capacity",
                   PHASE_HEAT_CAPACITY_RANGE, ("a heat capacity per volume", "J/(kg K)", "rho c_p"))
    _magnitude(doc, [*base, "volumetric_latent_heat"], "volumetric_latent_heat", LATENT_HEAT_RANGE,
               ("a latent heat of melting per volume", "J/kg", "rho L"))
    for key, quantity in (("melting_temperature", "temperature"), ("solidus_temperature", "solidus_temperature"),
                          ("liquidus_temperature", "liquidus_temperature")):
        _cryogenic(doc, [*base, key], quantity)
    entry_temperature_warnings(doc)


def entry_temperature_warnings(doc):
    """``W-CELSIUS-AS-KELVIN`` on every absolute temperature of a phase-change entry written in K or mK below
    ``CRYOGENIC_BELOW``: the initial temperature (uniform or per region), the prescribed values (constant or per study
    time, each value) and the ambient temperatures of convection and radiation. The document-wide rule of
    ``simcase.checks`` adds none at a path that has this warning."""
    physics = doc.data.get("physics") if isinstance(doc.data, dict) else None
    for name, entry in (physics.items() if isinstance(physics, dict) else ()):
        if not isinstance(entry, dict) or entry.get("type") not in PHASE_CHANGE_KINDS:
            continue
        base = ["physics", name]
        initial = entry.get("initial_temperature")
        if isinstance(initial, dict) and not ("value" in initial and "accept" in initial):
            for region in initial:
                _cryogenic(doc, [*base, "initial_temperature", region], "initial_temperature")
        else:
            _cryogenic(doc, [*base, "initial_temperature"], "initial_temperature")
        prescribed = entry.get("prescribed_temperature")
        for key in (prescribed if isinstance(prescribed, dict) else ()):
            _cryogenic(doc, [*base, "prescribed_temperature", key], "prescribed_temperature")
        for group in ("convection", "radiation"):
            conditions = entry.get(group)
            for key in (conditions if isinstance(conditions, dict) else ()):
                _cryogenic(doc, [*base, group, key, "ambient_temperature"], "ambient_temperature")


def _agree(a, b):
    return abs(a - b) <= 32 * np.finfo(float).eps * max(1.0, abs(a), abs(b))


def _plain(value):
    """A number as the shortest text that reads back to it."""
    return f"{value:.15g}" if float(f"{value:.15g}") == value else repr(value)


def boundary_samples(doc):
    """``{side: [K per study time]}`` of the prescribed temperatures of a validated document."""
    name, p, path = _entry(doc)
    times = doc.si["study"]["time"]
    out = {}
    for side, value in (p.get("prescribed_temperature") or {}).items():
        if isinstance(value, list):
            if len(value) != len(times):
                _refuse(f"{path}.prescribed_temperature.{side}: give one value per study time ({len(times)})",
                        f"{path}.prescribed_temperature.{side}", "E-VALUE-FORM")
            out[side] = [float(v) for v in value]
        else:
            out[side] = [float(value)] * len(times)
    return out


def validate_phase_change(doc) -> None:
    from .phase_change2d_regions import is_region_form, validate_regions
    if is_region_form(doc.data):
        return validate_regions(doc)
    if doc.si is None:
        _refuse(f'{PHYSICS} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p, path = _entry(doc)
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", path)
    extra = sorted(set(p) - ENTRY_KEYS)
    if extra:
        _refuse(f"{PHYSICS} does not take {extra[0]}", f"{path}.{extra[0]}", "E-KEY-UNKNOWN")
    if "material" not in p:
        _refuse(f"{path}.material: the rectangle form names its one material here (a region document gives "
                "background.material and feature materials instead)", f"{path}.material", "E-KEY-MISSING")
    if isinstance(p["initial_temperature"], dict):
        _refuse(f"{path}.initial_temperature: an initial temperature per region needs region geometry; the rectangle "
                "form takes one value", f"{path}.initial_temperature")
    from .mechanics_shell import check_rectangle
    check_rectangle(doc, PHYSICS)
    _validate_record(doc, p["material"])
    from .transient_thermal_contract import study_times_03
    times = study_times_03(doc)
    solidus, liquidus = melting_range(phase_record(doc)[1])
    initial = float(p["initial_temperature"])
    isothermal = solidus == liquidus
    if isothermal and initial == solidus:
        _refuse(f"{path}.initial_temperature: {_plain(initial)} K is the melting temperature; galerkin would start "
                "every node solid without saying so. Give a temperature just below (solid) or above (liquid)",
                f"{path}.initial_temperature", "E-DOMAIN")
    samples = boundary_samples(doc)
    for side in samples:
        if side not in SIDES:
            _refuse(f"a rectangle has the sides {list(SIDES)}", f"{path}.prescribed_temperature.{side}",
                    "E-SELECTION-UNKNOWN")
    for a in ("left", "right"):
        for b in ("bottom", "top"):
            if a in samples and b in samples and samples[a] != samples[b]:
                _refuse(f"{path}.prescribed_temperature: conflicting corner temperatures on {a}/{b}",
                        f"{path}.prescribed_temperature.{b}")
    for side, values in samples.items():
        where = f"{path}.prescribed_temperature.{side}"
        if isothermal and any(v == solidus for v in values):
            _refuse(f"{where}: {_plain(solidus)} K is the melting temperature; a fixed node there has no single "
                    "enthalpy (galerkin refuses it). Hold it slightly above or below", where, "E-DOMAIN")
        if not _agree(initial, values[0]):
            # the side's own values after t = 0: the constant, or the samples the document gave
            later = values[1:] if isinstance(p["prescribed_temperature"][side], list) else [values[0]] * (len(times) - 1)
            array = [_plain(initial)] + [_plain(v) for v in later]
            _refuse(f"{where}: initial t0 mismatch (32 eps bound); no projection. The initial temperature is "
                    f"{_plain(initial)} K and the {side} side {_plain(values[0])} K: at t = 0 they must agree. To step "
                    f'the {side} side at t = 0, write "{side}": {{"unit": "K", "values": [{", ".join(array)}]}} (one '
                    "value per study time)", where)
    for group in ("inward_heat_flux", "convection"):
        for side in (p.get(group) or {}):
            if side not in SIDES:
                _refuse(f"a rectangle has the sides {list(SIDES)}", f"{path}.{group}.{side}", "E-SELECTION-UNKNOWN")
            if side in samples:
                _refuse(f"{path}.{group}.{side}: the side holds a prescribed temperature", f"{path}.{group}.{side}")
    for side, c in (p.get("convection") or {}).items():
        if not float(c["heat_transfer_coefficient"]) >= 0:
            _refuse("must not be negative", f"{path}.convection.{side}.heat_transfer_coefficient", "E-DOMAIN")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {PHYSICS} is headless; plots=true is not supported", "results.plots")
    del times


# ----------------------------------------------------------------------------- the solve

def build_mesh(doc):
    from .mechanics import build_rectangle
    return build_rectangle(doc)


def solver_inputs(doc, mesh) -> dict:
    """The keyword arguments of ``galerkin.phase_change.solve_phase_change_heat`` for a validated document."""
    name, p, path = _entry(doc)
    mname, pc = phase_record(doc)
    solidus, liquidus = melting_range(pc)
    times = np.asarray(doc.si["study"]["time"], dtype=float)
    samples = boundary_samples(doc)
    prescribed = {}
    for side, values in samples.items():
        if all(v == values[0] for v in values):
            value = values[0]
        else:
            table = dict(zip(map(float, times), values))

            def value(t, table=table):
                return table[float(t)]
        for node in np.asarray(mesh.boundary[side], dtype=int):
            prescribed[int(node)] = value
    kw = {"thermal_conductivity": {phase: float(pc[phase]["thermal_conductivity"]) for phase in ("solid", "liquid")},
          "volumetric_heat_capacity": {phase: float(pc[phase]["volumetric_heat_capacity"])
                                       for phase in ("solid", "liquid")},
          "volumetric_latent_heat": float(pc["volumetric_latent_heat"]),
          "solidus_temperature": solidus, "liquidus_temperature": liquidus,
          "time": times, "initial_temperature": np.full(len(mesh.nodes), float(p["initial_temperature"])),
          "prescribed_temperature": prescribed,
          "heat_source_density": float(p["heat_source_density"]) if "heat_source_density" in p else None,
          "inward_heat_flux": ({side: float(v) for side, v in p["inward_heat_flux"].items()}
                               if p.get("inward_heat_flux") else None),
          "convection": {side: (float(c["heat_transfer_coefficient"]), float(c["ambient_temperature"]))
                         for side, c in p["convection"].items()} if p.get("convection") else None,
          "lumped_mass": p.get("mass", "lumped") == "lumped"}
    return kw


def run_phase_change(doc, verbose=True):
    from galerkin.phase_change import PhaseChangeConvergenceError, solve_phase_change_heat
    from .phase_change2d_regions import is_region_form, run_regions
    if is_region_form(doc.data):
        return run_regions(doc, verbose)
    doc.validate()
    given, doc = doc, doc.copy()
    doc.validate()
    name, p, path = _entry(doc)
    t0 = time.perf_counter()
    mesh = build_mesh(doc)
    kw = solver_inputs(doc, mesh)
    t_mesh = time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        solved = solve_phase_change_heat(mesh, **kw)
    except PhaseChangeConvergenceError as exc:
        _refuse(f"{path}: the phase-change step ending at {getattr(exc, 'time', float('nan')):.6g} s (time index "
                f"{getattr(exc, 'time_index', '?')}) did not converge: {getattr(exc, 'reason', exc)}", path, "E-DOMAIN")
    except ValueError as exc:
        _refuse(f"{path}: the phase-change solve refused the document: {exc}", path)
    result = PhaseChangeRunResult(doc, mesh, solved, kw, {"mesh": t_mesh, "solve": time.perf_counter() - t0})
    from functools import partial

    from . import phase_time_check
    said = []

    def say(line):
        said.append(line)
        if verbose:
            print(line)
    result.time_step_check, notes = phase_time_check.check(
        solved=solved, inputs=kw, p=p, path=path, solve=partial(solve_phase_change_heat, mesh),
        failures=(PhaseChangeConvergenceError, ValueError), cells=mesh.triangles, weights=result.weights,
        melting=np.ones(len(mesh.nodes), dtype=bool), unit=AREA_UNIT, say=say, solve_seconds=result.timings["solve"])
    warning = result.step_warning()
    found = [*([warning] if warning is not None else []), *notes]
    for w in found:
        for target in (given, doc):
            target.diagnostics.append(w)
    printed = [doc.summary(), f"phase change: {len(mesh.nodes)} nodes, {len(mesh.triangles)} triangles, "
               f"{len(kw['time']) - 1} steps; melted area {float(result.melted_area()[-1]):.6g} m^2",
               *said, *(w.message for w in found)]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


# ----------------------------------------------------------------------------- the result

def lumped_weights(mesh) -> np.ndarray:
    """Each node's share of the area (m^2 per m of depth): a third of every triangle it belongs to."""
    nodes, tri = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.triangles)
    a, b, c = nodes[tri[:, 0]], nodes[tri[:, 1]], nodes[tri[:, 2]]
    area = 0.5 * np.abs((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (c[:, 0] - a[:, 0]) * (b[:, 1] - a[:, 1]))
    w = np.zeros(len(nodes))
    for k in range(3):
        np.add.at(w, tri[:, k], area / 3.0)
    return w


def step_warning(time, jumped, melted, nodes):
    """``W-PHASE-STEP`` at ``study.time``, or None: a step in which more than ``PHASE_STEP_SHARE`` of ``nodes`` crossed from fully
    solid to fully liquid or back, or more than ``MELTED_STEP_SHARE`` of the material did; it names the worst step."""
    from physmat.units import Diagnostic
    for share, limit, what in ((jumped, PHASE_STEP_SHARE, f"of {nodes} went from solid to liquid (or back)"),
                               (melted, MELTED_STEP_SHARE, "of the melting material melted (or froze)")):
        over = np.flatnonzero(share > limit)
        if over.size:
            worst = int(over[np.argmax(share[over])])
            return Diagnostic("W-PHASE-STEP", "study.time",
                              f"in the step ending at {np.asarray(time)[worst + 1]:.6g} s, {100 * share[worst]:.3g} % {what} within "
                              f"the step ({over.size} such step{'s' if over.size != 1 else ''} over {100 * limit:g} %); the front "
                              "position is resolved by the steps, not inside them; take smaller steps")
    return None


def step_record(jumped, melted):
    """The summary's ``phase_step``."""
    return {"share_limit": PHASE_STEP_SHARE, "largest_share": float(jumped.max()) if jumped.size else 0.0,
            "steps_over_limit": int(np.sum(jumped > PHASE_STEP_SHARE)), "melted_share_limit": MELTED_STEP_SHARE,
            "largest_melted_share": float(melted.max()) if melted.size else 0.0,
            "steps_over_melted_limit": int(np.sum(melted > MELTED_STEP_SHARE))}


class PhaseChangeRunResult:
    """The result of a ``thermal.phase_change2d`` run: the mesh (metres), galerkin's ``PhaseChangeHeatResult``
    (``solved``) and the keyword arguments it was called with."""

    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    def __init__(self, doc, mesh, solved, inputs, timings):
        self.doc, self.mesh, self.solved, self.inputs, self.timings = doc, mesh, solved, inputs, timings
        self.log = []
        self.weights = lumped_weights(mesh)
        self.time_step_check = None

    def latent_heat(self) -> np.ndarray:
        return (np.asarray(self.solved.liquid_fraction) @ self.weights) * self.inputs["volumetric_latent_heat"]

    def melted_area(self) -> np.ndarray:
        return np.asarray(self.solved.liquid_fraction) @ self.weights

    def height(self) -> float:
        y = np.asarray(self.mesh.nodes, dtype=float)[:, 1]
        return float(y.max() - y.min())

    def imbalance(self) -> np.ndarray:
        s = self.solved
        out = (np.sum(s.heat_storage_rate_per_depth, axis=1) - np.sum(np.asarray(s.generated_heat_rate_per_depth)[1:],
                                                                       axis=1)
               - np.sum(s.reaction_heat_rate_per_depth, axis=1))
        for key in ("outward_prescribed_heat_rate_per_depth", "outward_convective_heat_rate_per_depth"):
            value = getattr(s, key)
            if value is not None:
                out = out + np.sum(value, axis=1)
        return out

    def step_rate_scale(self) -> np.ndarray:
        """Per step, the largest of the summed rates (storage, generated, reaction, outward prescribed and convective):
        the scale the step's heat imbalance is relative to."""
        s = self.solved
        terms = [np.sum(s.heat_storage_rate_per_depth, axis=1), np.sum(np.asarray(s.generated_heat_rate_per_depth)[1:],
                                                                       axis=1),
                 np.sum(s.reaction_heat_rate_per_depth, axis=1)]
        for key in ("outward_prescribed_heat_rate_per_depth", "outward_convective_heat_rate_per_depth"):
            if getattr(s, key) is not None:
                terms.append(np.sum(getattr(s, key), axis=1))
        scale = np.max(np.abs(np.vstack(terms)), axis=0)
        return np.where(scale > 0, scale, 1.0)

    def phase_jumps(self) -> np.ndarray:
        """Per step, the share of the nodes that went from fully solid to fully liquid, or back, within it."""
        f = np.asarray(self.solved.liquid_fraction)
        jumped = ((f[:-1] == 0.0) & (f[1:] == 1.0)) | ((f[:-1] == 1.0) & (f[1:] == 0.0))
        return jumped.sum(axis=1) / f.shape[1]

    def melted_changes(self) -> np.ndarray:
        """Per step, the share of the melting material that melted or froze within it."""
        return np.abs(np.diff(np.asarray(self.solved.liquid_fraction), axis=0)) @ self.weights / self.weights.sum()

    def step_warning(self):
        """``W-PHASE-STEP`` at ``study.time`` (``step_warning``)."""
        return step_warning(self.solved.time, self.phase_jumps(), self.melted_changes(), "the nodes")

    def arrays(self) -> dict:
        s = self.solved
        stored = np.asarray(s.stored_heat_per_depth, dtype=float)
        latent = self.latent_heat()
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
               "time": np.asarray(s.time, dtype=float),
               "temperature": np.asarray(s.temperature, dtype=float),
               "liquid_fraction": np.asarray(s.liquid_fraction, dtype=float),
               "volumetric_enthalpy": np.asarray(s.volumetric_enthalpy, dtype=float),
               "heat_flux": np.asarray(s.heat_flux, dtype=float),
               "stored_heat_per_depth": stored, "latent_heat_per_depth": latent,
               "sensible_heat_per_depth": stored - latent,
               "melted_area": self.melted_area(), "melted_length": self.melted_area() / self.height(),
               "generated_heat_rate_per_depth": np.asarray(s.generated_heat_rate_per_depth, dtype=float),
               "reaction_heat_rate_per_depth": np.asarray(s.reaction_heat_rate_per_depth, dtype=float),
               "residual_heat_rate_per_depth": np.asarray(s.residual_heat_rate_per_depth, dtype=float),
               "heat_storage_rate_per_depth": np.asarray(s.heat_storage_rate_per_depth, dtype=float)}
        for key in ("outward_prescribed_heat_rate_per_depth", "outward_convective_heat_rate_per_depth"):
            if getattr(s, key) is not None:
                out[key] = np.asarray(getattr(s, key), dtype=float)
        out["heat_rate_imbalance_per_depth"] = self.imbalance()
        out["iteration_count"] = np.asarray(s.iteration_count, dtype=np.int64)
        return out

    def summary(self) -> dict:
        from . import results_common
        vo = results_common.value_object
        doc = self.doc
        name, p, path = _entry(doc)
        mname, pc = phase_record(doc)
        arrays = self.arrays()
        fields = {k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1], "shape": list(a.shape),
                      "time_axis": FIELDS[k][2], "components": FIELDS[k][3]} for k, a in arrays.items()}
        solidus, liquidus = melting_range(pc)
        record = {"solid": {k: vo(float(pc["solid"][k]), k) for k in PHASE_KEYS},
                  "liquid": {k: vo(float(pc["liquid"][k]), k) for k in PHASE_KEYS},
                  "volumetric_latent_heat": vo(float(pc["volumetric_latent_heat"]), "volumetric_latent_heat"),
                  "solidus_temperature": vo(solidus, "solidus_temperature"),
                  "liquidus_temperature": vo(liquidus, "liquidus_temperature"),
                  "isothermal": solidus == liquidus}
        stored, latent = arrays["stored_heat_per_depth"], arrays["latent_heat_per_depth"]
        imbalance = arrays["heat_rate_imbalance_per_depth"]
        rates = self.step_rate_scale()
        share = self.phase_jumps()
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": PHYSICS,
                  **results_common.envelope(doc, result_format=RESULT_FORMAT, field_layout=FIELD_LAYOUT,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **results_common.field_maps(fields),
                  "engine": "galerkin.phase_change.solve_phase_change_heat",
                  "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles))},
                  "mass": "lumped" if self.inputs["lumped_mass"] else "consistent",
                  "regions": {REGION: {"material": mname, "phase_change": record}},
                  "study": {"type": "transient", "steps": int(len(self.solved.time) - 1)},
                  "final": {"stored_heat_per_depth": vo(float(stored[-1]), "stored_heat_per_depth"),
                            "latent_heat_per_depth": vo(float(latent[-1]), "latent_heat_per_depth"),
                            "sensible_heat_per_depth": vo(float(stored[-1] - latent[-1]), "sensible_heat_per_depth"),
                            "melted_area": vo(float(arrays["melted_area"][-1]), "melted_area"),
                            "melted_length": vo(float(arrays["melted_length"][-1]), "melted_length"),
                            "minimum_temperature": vo(float(np.min(self.solved.temperature[-1])), "temperature"),
                            "maximum_temperature": vo(float(np.max(self.solved.temperature[-1])), "temperature")},
                  "energy": {"balance_equation": BALANCE_EQUATION,
                             "largest_relative_step_imbalance": float(np.max(np.abs(imbalance) / rates))
                             if imbalance.size else 0.0,
                             "latent_definition": LATENT_DEFINITION},
                  "melted_definition": MELTED_DEFINITION,
                  "phase_step": step_record(share, self.melted_changes()),
                  "iterations": [int(v) for v in np.asarray(self.solved.iteration_count)],
                  **({"time_step_check": self.time_step_check} if self.time_step_check is not None else {})}
        depth = doc.si["geometry"].get("depth") if doc.geometry_flat is None else None
        if doc.geometry_flat is not None:
            (cname,) = doc.data["geometry"]["components"]
            depth = doc.si["geometry"]["components"][cname].get("depth")
        if depth is not None:
            result["depth"] = vo(float(depth), "depth")
            result["final"]["stored_heat"] = vo(float(stored[-1]) * float(depth), "stored_heat")
        results_common.dumps_summary(result)
        return result

    def _array_items(self):
        yield from self.arrays().items()

    def save(self, outdir):
        """``summary.json``, ``fields.npz`` (with ``result_format``, ``field_layout`` and ``metadata_json``),
        ``model.json`` and ``log.txt``, written as the plate and shell kinds write them."""
        from . import results_common
        from .joule3d import _write_npz
        from .thermal import _OwnedOutput, model_bytes_03
        owned = _OwnedOutput(outdir)
        try:
            owned.write(".incomplete", lambda f: f.write(b"incomplete phase-change result\n"))
            summary = self.summary()
            encoded = results_common.dumps_summary(summary).encode("utf-8")
            model = model_bytes_03(self.doc)
            owned.write("model.json", lambda f: f.write(model))
            owned.write("log.txt", lambda f: f.write(("\n".join(self.log) + "\n").encode("utf-8")))
            if self.doc.si["results"]["save_fields"]:
                extra = {"result_format": RESULT_FORMAT, "field_layout": FIELD_LAYOUT,
                         "metadata_json": results_common.metadata_json(summary)}
                owned.write("fields.npz", lambda f: _write_npz(f, self._array_items(), extra))
            owned.write("summary.json", lambda f: f.write(encoded))
            owned.finish()
        except Exception:
            owned.cleanup()
            raise
        finally:
            owned.close()
        return owned.path


def summary_phase_change(doc) -> str:
    from .phase_change2d_regions import is_region_form, summary_regions
    if is_region_form(doc.data):
        return summary_regions(doc)
    doc.validate()
    from .thermal import _authored
    name, p, path = _entry(doc)
    mname, pc = phase_record(doc)
    solidus, liquidus = melting_range(pc)
    nx, ny = (int(v) for v in doc.si["mesh"]["subdivision_count"])
    times = doc.si["study"]["time"]
    melt = (f"melting at {_authored(doc, f'materials.{mname}.phase_change.melting_temperature')}"
            if solidus == liquidus else
            f"mushy from {_authored(doc, f'materials.{mname}.phase_change.solidus_temperature')} to "
            f"{_authored(doc, f'materials.{mname}.phase_change.liquidus_temperature')}")
    out = [f'{doc.si["name"]} (openphysics 0.3)',
           f"  physics {name}: {PHYSICS}, melting and freezing by the enthalpy method on a rectangle; {nx} x {ny} "
           f"cells ({2 * nx * ny} triangles); {p.get('mass', 'lumped')} mass",
           f"  material {mname} ({doc.data['materials'][mname]['source']}): {melt}; latent heat "
           f"{_authored(doc, f'materials.{mname}.phase_change.volumetric_latent_heat')}; solid k "
           f"{_authored(doc, f'materials.{mname}.phase_change.solid.thermal_conductivity')}, c "
           f"{_authored(doc, f'materials.{mname}.phase_change.solid.volumetric_heat_capacity')}; liquid k "
           f"{_authored(doc, f'materials.{mname}.phase_change.liquid.thermal_conductivity')}, c "
           f"{_authored(doc, f'materials.{mname}.phase_change.liquid.volumetric_heat_capacity')}",
           f"  initial_temperature {_authored(doc, f'{path}.initial_temperature')}; {len(times)} study times from "
           f"{times[0]:g} s to {times[-1]:g} s"]
    for group in ("prescribed_temperature", "inward_heat_flux", "convection"):
        if p.get(group):
            out.append(f"  {group} on " + ", ".join(p[group]))
    out.append("  other sides insulated")
    out.append(f"  result: {RESULT_FORMAT}; layout: {FIELD_LAYOUT}")
    return "\n".join(out)


from .phase_change2d_regions import PhaseChangeRegionsRunResult  # noqa: E402  (the region form's result)

KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset({PHYSICS}), precedence=71,
    validate=validate_phase_change, run=run_phase_change, summary=summary_phase_change,
    result_types=(PhaseChangeRunResult, PhaseChangeRegionsRunResult), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for thermal.phase_change2d",
    slots=_slots(), forms_03=frozenset({"rect", "v1"}), refuse_03=refuse_03))
