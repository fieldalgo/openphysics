# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``species.transport2d``: transport of diluted species with mass-action reactions, as a document (format 0.3).

A format 0.3 document with one version 1 component of dimension ``2d`` (planar, per metre of depth), meshed by
``mesh.element_size`` on the region route of ``flow.stokes2d`` (``thermal_regions.build_region_mesh_03``), is solved
by ``galerkin.species_transport.solve_species_transport`` on linear (P1) triangles, steady (study ``single``) or by
TR-BDF2 at the study's times (``{"type": "transient", "time": ...}``).

The physics entry gives ``species`` (each with ``diffusion_coefficient``, or ``diffusion_coefficient_per_region``,
and optional ``elements``), ``reactions`` and ``surface_reactions`` (mass action with integer orders 0 to 3, each
rate constant a quantity string or an Arrhenius record), a constant ``advection_velocity``, ``temperature`` (for
Arrhenius rates), the boundary maps ``prescribed_concentration``, ``inward_species_flux`` and ``mass_transfer``,
``stabilization`` and, in a transient study, ``initial_concentration``, ``time_stepping``, ``relative_tolerance``
and ``concentration_tolerance``. A boundary that no map names has zero diffusive flux (``I-DEFAULT-BOUNDARY``).

A node that two names of ``prescribed_concentration`` hold with different values takes that of the name through which
the more fluid enters beside the node, whatever their order, so an inlet beside a wall carries the concentration it
prescribes; without inflow there it takes the value of the name written last. The summary counts those nodes
(``corner_nodes_taken_from``) and gives the requested and the actual advective inflow (``prescribed_inflow``); a
difference above ``flow2d.FLOW_RATE_LIMIT`` adds ``W-PRESCRIBED-INFLOW``.

Instead of ``advection_velocity`` the entry may hold a ``flow`` block (amendment 1), read as ``thermal.conjugate2d``
reads its own: ``model`` (``flow.navier_stokes2d`` or ``flow.stokes2d``), ``prescribed_velocity``, ``traction`` and
``body_force_density`` with ``flow2d``'s meanings. The flow is solved once, steady, before the species (one way: the
concentration changes neither density nor viscosity), on the region mesh after ``flow2d.split_corner_triangles``;
the species are solved on that mesh with the flow result as the engine's velocity (its P2 field, also on the
outlet). The flow's refusals are at ``physics.<name>.flow``; the result saves its velocity and pressure and reports
the net volume flow and the largest |div u_h| h / U (``divergence_ratio``), not as gates.

**A rate constant's unit is tied to its reaction's order.** For each direction of a reaction, n is the sum of
its orders (as given, or the default |nu| of its reactants or products). The constant is read as the registry
quantity of that n and place (``RATE_QUANTITIES``), so a unit of any other dimension is refused before meshing,
naming the reaction, the direction, n and where n came from. Non-integer orders and orders above 3 in total, an
Arrhenius temperature exponent other than 0, position or time callbacks, volume sources, axisymmetric and 3D
components are refused by name; the Python API (``galerkin.species_transport``) keeps them. Headless (Python and
the CLI). See docs/packages/simcase/species_transport2d.md.
"""

from __future__ import annotations

import functools
import math
import time
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from physmat.kernels import told_apart

from . import em_axisymmetric as common
from . import results_common, velocity_profile
from ._unheld_boundaries import open_boundaries
from .registry import PhysicsKind, register

PHYSICS = "species.transport2d"
KIND_NAME = "species_transport2d"
RESULT_FORMAT = "species.transport2d-result-v1"
FIELD_LAYOUT = "species-transport2d-p1-v1"
#: the layout of a result whose velocity is the entry's ``flow`` block: P1 species, Taylor–Hood P2/P1 flow
FIELD_LAYOUT_FLOW = "species-transport2d-p1-taylor-hood-flow-v1"
#: the flow types a ``flow`` block solves (amendment 1), as ``thermal.conjugate2d`` takes them
FLOW_MODELS = ("flow.navier_stokes2d", "flow.stokes2d")
FLOW_KEYS = frozenset({"model", "prescribed_velocity", "traction", "body_force_density"})
FLOW_MATERIAL_KEYS = {"flow.navier_stokes2d": ("dynamic_viscosity", "mass_density"),
                      "flow.stokes2d": ("dynamic_viscosity",)}
#: (total order, place) -> the registry quantity a rate constant of that order is read as
RATE_QUANTITIES = {(0, "volume"): "zeroth_order_rate_constant", (1, "volume"): "first_order_rate_constant",
                   (2, "volume"): "second_order_rate_constant", (3, "volume"): "third_order_rate_constant",
                   (0, "surface"): "surface_zeroth_order_rate_constant",
                   (1, "surface"): "surface_first_order_rate_constant",
                   (2, "surface"): "surface_second_order_rate_constant",
                   (3, "surface"): "surface_third_order_rate_constant"}
MAX_ORDER = 3
BOUNDARY_MAPS = ("prescribed_concentration", "inward_species_flux", "mass_transfer")
REACTION_KEYS = frozenset({"stoichiometry", "forward_rate_constant", "forward_arrhenius", "reverse_rate_constant",
                           "reverse_arrhenius", "forward_orders", "reverse_orders", "reaction_enthalpy"})
TRANSIENT_KEYS = ("initial_concentration", "time_stepping", "relative_tolerance", "concentration_tolerance")
ENTRY_KEYS = frozenset({"type", "species", "reactions", "surface_reactions", "advection_velocity", "flow", "temperature",
                        "stabilization", "accept", *BOUNDARY_MAPS, *TRANSIENT_KEYS})
#: keys the engine has that documents do not take in this version, refused by name
_REFUSED = {
    "species_source_density": "volume sources are not taken in documents (galerkin.species_transport takes them as "
                              "callbacks, for manufactured solutions)",
    "element_order": f"{PHYSICS} solves on linear (P1) triangles only",
    "velocity": f"{PHYSICS} takes a constant advection_velocity [x, y]",
}
#: the Arrhenius record's keys a document takes; temperature_exponent is refused unless it is 0
ARRHENIUS_KEYS = frozenset({"pre_exponential_factor", "activation_energy", "temperature_exponent"})


def _refuse(message, path=None, code="E-CONTRACT"):
    common.refuse(message, path, code)


# ----------------------------------------------------------------------------- slots

def _reaction_slots(r):
    obj = lambda key, **extra: {"pattern": f"{r}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}
    # a rate constant's quantity depends on the reaction's order, which the slot table cannot know: the kind reads
    # the text with the quantity of that order (rate_constant)
    rate = lambda key: {"pattern": f"{r}.{key}", "kind": "string"}
    return [obj("stoichiometry", required=True),
            {"pattern": f"{r}.stoichiometry.*", "kind": "quantity", "quantity": "stoichiometric_number",
             "forms": ["BD"]},
            rate("forward_rate_constant"), rate("reverse_rate_constant"),
            obj("forward_arrhenius"), obj("reverse_arrhenius"),
            rate("forward_arrhenius.pre_exponential_factor"), rate("reverse_arrhenius.pre_exponential_factor"),
            {"pattern": f"{r}.forward_arrhenius.activation_energy", "kind": "quantity",
             "quantity": "activation_energy", "forms": ["QS", "AV"], "required": True},
            {"pattern": f"{r}.reverse_arrhenius.activation_energy", "kind": "quantity",
             "quantity": "activation_energy", "forms": ["QS", "AV"], "required": True},
            {"pattern": f"{r}.forward_arrhenius.temperature_exponent", "kind": "quantity",
             "quantity": "reaction_order", "forms": ["BD"]},
            {"pattern": f"{r}.reverse_arrhenius.temperature_exponent", "kind": "quantity",
             "quantity": "reaction_order", "forms": ["BD"]},
            obj("forward_orders"), obj("reverse_orders"),
            {"pattern": f"{r}.forward_orders.*", "kind": "quantity", "quantity": "reaction_order", "forms": ["BD"]},
            {"pattern": f"{r}.reverse_orders.*", "kind": "quantity", "quantity": "reaction_order", "forms": ["BD"]},
            {"pattern": f"{r}.reaction_enthalpy", "kind": "quantity", "quantity": "reaction_enthalpy",
             "forms": ["QS", "AV"]}]


def species_slots():
    """The physics slots of ``species.transport2d`` (``simcase.slots``), data only."""
    p = "physics.*{" + PHYSICS + "}"
    obj = lambda pattern, **extra: {"pattern": pattern, "kind": "structural", "forms": ["OBJECT"], **extra}
    q = lambda pattern, quantity, forms=("QS", "AV"), **extra: {"pattern": pattern, "kind": "quantity",
                                                                "quantity": quantity, "forms": list(forms), **extra}
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [PHYSICS], "required": True},
           obj(f"{p}.species", required=True), obj(f"{p}.species.*"),
           q(f"{p}.species.*.diffusion_coefficient", "diffusion_coefficient"),
           obj(f"{p}.species.*.diffusion_coefficient_per_region"),
           q(f"{p}.species.*.diffusion_coefficient_per_region.*", "diffusion_coefficient"),
           obj(f"{p}.species.*.elements"),
           {"pattern": f"{p}.species.*.elements.*", "kind": "quantity", "quantity": "stoichiometric_number",
            "forms": ["BD"]},
           {"pattern": f"{p}.reactions", "kind": "structural", "forms": ["LIST"]},
           obj(f"{p}.reactions[]"), *_reaction_slots(f"{p}.reactions[]"),
           obj(f"{p}.surface_reactions"),
           {"pattern": f"{p}.surface_reactions.*", "kind": "structural", "forms": ["LIST"]},
           obj(f"{p}.surface_reactions.*[]"), *_reaction_slots(f"{p}.surface_reactions.*[]"),
           q(f"{p}.advection_velocity", "advection_velocity", ("SL", "TA")),
           q(f"{p}.temperature", "temperature"),
           obj(f"{p}.prescribed_concentration"), obj(f"{p}.prescribed_concentration.*"),
           q(f"{p}.prescribed_concentration.*.*", "prescribed_concentration"),
           obj(f"{p}.inward_species_flux"), obj(f"{p}.inward_species_flux.*"),
           q(f"{p}.inward_species_flux.*.*", "inward_species_flux"),
           obj(f"{p}.mass_transfer"), obj(f"{p}.mass_transfer.*"), obj(f"{p}.mass_transfer.*.*"),
           q(f"{p}.mass_transfer.*.*.mass_transfer_coefficient", "mass_transfer_coefficient", required=True),
           q(f"{p}.mass_transfer.*.*.bulk_concentration", "bulk_concentration", required=True),
           {"pattern": f"{p}.stabilization", "kind": "enum", "values": ["none", "supg"], "default": "none",
            "default_reason": "the engine's default: Galerkin, accurate where the cell Peclet number is at most 1"},
           obj(f"{p}.initial_concentration"), q(f"{p}.initial_concentration.*", "initial_concentration"),
           {"pattern": f"{p}.time_stepping", "kind": "enum", "values": ["adaptive", "fixed"], "default": "adaptive",
            "default_reason": "the engine's default: error-controlled TR-BDF2 steps that land on every study time"},
           q(f"{p}.relative_tolerance", "relative_tolerance", ("BD", "AV"), default=1e-6,
             default_reason="the engine's default relative tolerance of an error-controlled step"),
           q(f"{p}.concentration_tolerance", "concentration_tolerance", default="1e-12 mol/m^3",
             default_reason="the engine's default absolute tolerance of an error-controlled step")]
    out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": message}
            for key, message in _REFUSED.items()]
    out += [obj(f"{p}.flow"),
            {"pattern": f"{p}.flow.model", "kind": "enum", "values": list(FLOW_MODELS), "default": FLOW_MODELS[0],
             "default_reason": "the flow has inertia unless the document asks for creeping flow (as in "
                               "thermal.conjugate2d)"},
            obj(f"{p}.flow.prescribed_velocity", required=True),
            *velocity_profile.slots(f"{p}.flow.prescribed_velocity.*"),
            obj(f"{p}.flow.traction"), q(f"{p}.flow.traction.*", "traction", ("SL", "TA")),
            q(f"{p}.flow.body_force_density", "body_force_density", ("SL", "TA"), default=None,
              default_reason="absent: no body force (no value is assumed)")]
    # the flow block reads the viscosity (and, for Navier–Stokes, the density) of every region's material
    out += [{"pattern": "materials.*", "kind": "override", "library": "none",
             "reads": {PHYSICS: ["dynamic_viscosity", "mass_density"]}}]
    return tuple(out + common.common_slots("species transport documents", False))


def _refuse_03(tree):
    """A species document has a version 1 block with one ``2d`` component."""
    message = (f"{PHYSICS} takes a version 1 geometry block with exactly one component, of dimension 2d (planar; "
               "the engine has no axisymmetric form)")
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", message)
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "2d":
        return (f"geometry.components.{cname}.dimension", message)
    return None


# ----------------------------------------------------------------------------- reading

def species_names(p) -> list:
    return list(p.get("species") or {})


def _integer(value, at, what):
    v = float(value)
    if not math.isfinite(v) or v != round(v) or v < 0:
        _refuse(f"{at}: {what} is a whole number >= 0 in documents (got {value}); non-integer orders are taken by "
                "galerkin.species_transport in Python", at, "E-DOMAIN")
    return int(round(v))


def orders(rx, at, species, direction):
    """``({species: order}, total n, "given" or "default")`` of one direction of a reaction record."""
    key = f"{direction}_orders"
    nu = {nm: float(v) for nm, v in (rx.get("stoichiometry") or {}).items()}
    if rx.get(key):
        out = {nm: _integer(v, f"{at}.{key}.{nm}", "a reaction order") for nm, v in rx[key].items()}
        how = "given"
    else:
        sign = -1 if direction == "forward" else 1
        out = {}
        for nm, v in nu.items():
            if v * sign > 0:
                out[nm] = _integer(abs(v), f"{at}.stoichiometry.{nm}", "a default order (|nu|)")
        how = "default"
    for nm in out:
        if nm not in species:
            _refuse(f"{at}.{key}.{nm}: {nm!r} is not a name of species (its names: {species})", f"{at}.{key}.{nm}",
                    "E-SELECTION-UNKNOWN")
    return out, sum(out.values()), how


def rate_constant(text, at, n, how, place, direction, label):
    """The SI value of the rate-constant string ``text`` (at ``at``), read as the quantity of total order ``n``."""
    from physmat import units
    from .diagnostics import DocumentError
    if n > MAX_ORDER:
        _refuse(f"{at}: the {direction} rate of {label} has total order n = {n}; documents take n <= {MAX_ORDER} "
                "(galerkin.species_transport takes higher orders in Python)", at, "E-DOMAIN")
    quantity = RATE_QUANTITIES[(n, place)]
    expected = units.quantity(quantity).unit
    if not isinstance(text, str):
        _refuse(f'{at}: a rate constant is a quantity string such as "1 {expected}"', at, "E-VALUE-FORM")
    try:
        value = units.q(text, quantity)
    except units.UnitError as exc:
        code = getattr(exc, "code", "E-UNIT-DIMENSION")
        raise DocumentError(
            f"{at}: the {direction} rate of {label} has total order n = {n} ({'its orders' if how == 'given' else 'the default orders |nu|'}"
            f"{' as given' if how == 'given' else ''}), so its constant is a {quantity} in {expected} "
            f"({place} reaction); {text!r} does not read as one ({code}). With n = {n} the constant's SI unit is "
            f"{expected}", path=at, code=code) from None
    if not value > 0:
        _refuse(f"{at}: a rate constant must be > 0 (got {text!r}); leave the direction out to switch it off", at,
                "E-DOMAIN")
    return float(value)


def _reaction(doc, rx, at, species, place, label, temperature):
    """The SI pieces of one reaction record, every rule checked: a ``galerkin.species_transport``
    ``MassActionReaction`` is made from them by ``reaction_record``."""
    extra = sorted(set(rx) - REACTION_KEYS)
    if extra:
        _refuse(f"{at}.{extra[0]}: a reaction takes {sorted(REACTION_KEYS)}", f"{at}.{extra[0]}", "E-KEY-UNKNOWN")
    for nm in rx["stoichiometry"]:
        if nm not in species:
            _refuse(f"{at}.stoichiometry.{nm}: {nm!r} is not a name of species (its names: {species})",
                    f"{at}.stoichiometry.{nm}", "E-SELECTION-UNKNOWN")
    out = {"stoichiometry": {nm: float(v) for nm, v in rx["stoichiometry"].items()}}
    for direction in ("forward", "reverse"):
        plain, arr = f"{direction}_rate_constant", f"{direction}_arrhenius"
        if plain in rx and arr in rx:
            _refuse(f"{at}: give {plain} or {arr}, not both", f"{at}.{arr}")
        if direction == "forward" and plain not in rx and arr not in rx:
            _refuse(f"{at}: give forward_rate_constant (or forward_arrhenius)", f"{at}.forward_rate_constant",
                    "E-KEY-MISSING")
        if plain not in rx and arr not in rx:
            if rx.get("reverse_orders"):
                _refuse(f"{at}.reverse_orders: a reverse order needs a reverse rate constant", f"{at}.reverse_orders")
            continue
        given, n, how = orders(rx, at, species, direction)
        if plain in rx:
            out[direction] = rate_constant(rx[plain], f"{at}.{plain}", n, how, place, direction, label)
        else:
            a = rx[arr]
            exponent = float(a.get("temperature_exponent", 0))
            if exponent != 0:
                _refuse(f"{at}.{arr}.temperature_exponent: documents take Arrhenius constants with exponent 0 (A "
                        "would then carry a K^-beta unit); galerkin.species_transport takes beta in Python",
                        f"{at}.{arr}.temperature_exponent", "E-DOMAIN")
            if temperature is None:
                _refuse(f"{at}.{arr}: an Arrhenius rate needs the entry's temperature", f"{at}.{arr}", "E-KEY-MISSING")
            out[direction] = ("arrhenius", rate_constant(a.get("pre_exponential_factor"), f"{at}.{arr}.pre_exponential_factor",
                                                         n, how, place, direction, label),
                              float(a["activation_energy"]))
        out[f"{direction}_orders"] = given if how == "given" else None
    if "reaction_enthalpy" in rx:
        if place == "surface":
            _refuse(f"{at}.reaction_enthalpy: reaction_enthalpy is taken on volume reactions only (the result's "
                    "heat_source_density); a surface reaction's heat would be a boundary heat flux, which this kind "
                    "does not report", f"{at}.reaction_enthalpy")
        out["reaction_enthalpy"] = float(rx["reaction_enthalpy"])
    return out


def reaction_record(pieces):
    """A ``galerkin.species_transport.MassActionReaction`` from ``_reaction``'s SI pieces."""
    from galerkin import species_transport as st

    def constant(v):
        if isinstance(v, tuple):
            return st.ArrheniusRateConstant(pre_exponential_factor=v[1], activation_energy=v[2])
        return v
    return st.MassActionReaction(
        stoichiometry=dict(pieces["stoichiometry"]), forward_rate_constant=constant(pieces["forward"]),
        reverse_rate_constant=constant(pieces["reverse"]) if "reverse" in pieces else None,
        forward_orders=pieces.get("forward_orders"), reverse_orders=pieces.get("reverse_orders"),
        reaction_enthalpy=pieces.get("reaction_enthalpy"))


def read_reactions(doc):
    """``(volume pieces [list], {boundary: [surface pieces]})`` of a validated document."""
    name, p, path = common.entry(doc)
    species = species_names(p)
    temperature = float(p["temperature"]) if p.get("temperature") is not None else None
    volume = [_reaction(doc, rx, f"{path}.reactions[{k}]", species, "volume", f"reactions[{k}]", temperature)
              for k, rx in enumerate(p.get("reactions") or [])]
    surface = {tag: [_reaction(doc, rx, f"{path}.surface_reactions.{tag}[{k}]", species, "surface",
                               f"surface_reactions.{tag}[{k}]", temperature) for k, rx in enumerate(rxs)]
               for tag, rxs in (p.get("surface_reactions") or {}).items()}
    return volume, surface


# ----------------------------------------------------------------------------- validation

def validate(doc) -> None:
    from .geometry import dropped_features
    from .thermal_regions import handoff_03, mesh_controls_03, region_mesh_settings_03
    if doc.si is None:
        _refuse(f'{PHYSICS} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    name, p, path = common.entry(doc)
    if not doc.is_version_1:
        _refuse(f"{PHYSICS} takes a version 1 geometry block with exactly one 2d component", "geometry")
    comp = doc.component
    where = f"geometry.components.{comp.name}"
    region_mesh_settings_03(doc, f"a {PHYSICS} document")
    h = handoff_03(doc)
    if h.background.get("material") is None:
        _refuse(f"{where}.background.material: {PHYSICS} needs a background material (the medium the species move "
                "in); a hole is a void feature", f"{where}.background.material", "E-KEY-MISSING")
    dropped = dropped_features(h)
    if dropped:
        _refuse(" ".join(dropped) + f" A {PHYSICS} document refuses a feature that contributes nothing.",
                f"{where}.features")
    mesh_controls_03(doc, h)
    regions = sorted({"background"} | {r["name"] for r in h.regions() if r["material"] is not None})
    _check_materials(doc, h, where)
    species = species_names(p)
    if not species:
        _refuse(f"{path}.species: give at least one species", f"{path}.species", "E-KEY-MISSING")
    for nm, sp in p["species"].items():
        at = f"{path}.species.{nm}"
        has_d, has_r = "diffusion_coefficient" in sp, "diffusion_coefficient_per_region" in sp
        if has_d == has_r:
            _refuse(f"{at}: give diffusion_coefficient (one value) or diffusion_coefficient_per_region (one value per "
                    f"material region {regions}), one of them", f"{at}.diffusion_coefficient", "E-KEY-MISSING")
        values = [sp["diffusion_coefficient"]] if has_d else list(sp["diffusion_coefficient_per_region"].values())
        if has_r and sorted(sp["diffusion_coefficient_per_region"]) != regions:
            _refuse(f"{at}.diffusion_coefficient_per_region: give one value for each material region {regions} (got "
                    f"{sorted(sp['diffusion_coefficient_per_region'])})", f"{at}.diffusion_coefficient_per_region",
                    "E-SELECTION-UNKNOWN")
        if not all(float(v) > 0 for v in values):
            _refuse(f"{at}: a diffusion coefficient must be > 0", at, "E-DOMAIN")
    _check_study(doc, p, path, species)
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {PHYSICS} is headless; set results.plots to false", "results.plots")
    velocity = p.get("advection_velocity")
    if velocity is not None and len(velocity) != 2:
        _refuse(f"{path}.advection_velocity: a constant vector of two entries [x, y]", f"{path}.advection_velocity",
                "E-VALUE-FORM")
    volume, surface = read_reactions(doc)
    _check_elements(p, path, species, volume, surface)
    if p.get("temperature") is not None and not any(
            isinstance(r.get(d), tuple) for r in volume + [s for v in surface.values() for s in v]
            for d in ("forward", "reverse")):
        _note(doc, "I-UNUSED-PROPERTY", f"{path}.temperature",
              "no rate is Arrhenius; temperature is checked and not used")
    owner = _check_boundaries(doc, h, p, path, name, species)
    if "flow" in p:
        _check_flow(doc, h, p, path, name, species, owner)
    if doc.si["study"].get("type") != "transient":
        _check_steady_levels(doc, h, p, path, species, volume, surface)


def _check_steady_levels(doc, h, p, path, species, volume, surface):
    """A steady document whose species level nothing fixes is refused by name before meshing (the engine's
    ``undetermined_levels``): a species with no prescribed concentration, no mass transfer with k_m > 0 and no
    reaction that consumes it, or a combination that every reaction conserves and no boundary holds. An outflow
    does not set a level (the entering fluid brings the unknown level with it)."""
    from galerkin.species_transport import level_text, undetermined_levels
    anchored = {nm for per in (p.get("prescribed_concentration") or {}).values() for nm in per}
    anchored |= {nm for per in (p.get("mass_transfer") or {}).values() for nm, m in per.items()
                 if float(m["mass_transfer_coefficient"]) > 0}
    reactions = [(dict(r["stoichiometry"]), "reverse" in r, r.get("forward_orders"), r.get("reverse_orders"))
                 for r in volume + [x for v in surface.values() for x in v]]
    found = undetermined_levels(species, reactions, anchored)
    if found:
        first = next(iter(found[0][1]))
        at = f"{path}.species.{first}"
        _refuse(f"{at}: in a steady study, {level_text(found)}; give a prescribed_concentration or a mass_transfer "
                "(a Danckwerts inlet), or use a transient study", at)


def _note(doc, code, where, message):
    from physmat.units import Diagnostic
    found = Diagnostic(code, where, message)
    if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
        doc.diagnostics.append(found)


def _check_materials(doc, h, where):
    materials = doc.si.get("materials") or {}
    used = [h.background.get("material")] + [r["material"] for r in h.regions()]
    for mname in dict.fromkeys(m for m in used if m is not None):
        if mname not in materials:
            _refuse(f"{where}: material {mname!r} is not a name of materials (a species document's materials are "
                    "local records that only name the regions)", "materials", "E-MATERIAL-UNKNOWN")


def _check_study(doc, p, path, species):
    from .transient_thermal_contract import study_times_03
    study = doc.si["study"]
    transient = study.get("type") == "transient"
    if transient:
        study_times_03(doc)
        given = p.get("initial_concentration") or {}
        for nm in given:
            if nm not in species:
                _refuse(f"{path}.initial_concentration.{nm}: {nm!r} is not a name of species",
                        f"{path}.initial_concentration.{nm}", "E-SELECTION-UNKNOWN")
        missing = [nm for nm in species if nm not in given]
        if missing:
            _refuse(f"{path}.initial_concentration: give every species' initial value (missing {missing})",
                    f"{path}.initial_concentration", "E-KEY-MISSING")
    elif study != {"type": "single"}:
        _refuse(f'study: {PHYSICS} takes {{"type": "single"}} (steady) or {{"type": "transient", "time": ...}}',
                "study.type")
    else:
        for key in TRANSIENT_KEYS:
            if key in doc.data["physics"][common.entry(doc)[0]]:
                _refuse(f"{path}.{key}: {key} belongs to a transient study", f"{path}.{key}")


def _check_elements(p, path, species, volume, surface=None):
    comps = {nm: sp.get("elements") for nm, sp in p["species"].items()}
    if all(c is None for c in comps.values()):
        return
    if any(c is None for c in comps.values()):
        _refuse(f"{path}.species: give elements for every species or for none", f"{path}.species", "E-KEY-MISSING")
    names = sorted({e for c in comps.values() for e in c})
    # surface reactions are checked as volume ones are (independent review, 2026-12-23)
    checked = [(f"reactions[{k}]", rx) for k, rx in enumerate(volume)]
    checked += [(f"surface_reactions.{tag}[{k}]", rx) for tag, rxs in (surface or {}).items()
                for k, rx in enumerate(rxs)]
    for label, rx in checked:
        imbalance = {e: sum(rx["stoichiometry"].get(nm, 0.0) * float(comps[nm].get(e, 0)) for nm in species)
                     for e in names}
        bad = {e: v for e, v in imbalance.items() if abs(v) > 1e-12}
        if bad:
            _refuse(f"{path}.{label}.stoichiometry: the reaction does not conserve the elements ("
                    + ", ".join(f"{e} {v:+g}" for e, v in bad.items()) + ")",
                    f"{path}.{label}.stoichiometry")


#: outward normals of the domain sides, for the inflow check before meshing
_SIDE_NORMALS = {"left": (-1.0, 0.0), "right": (1.0, 0.0), "bottom": (0.0, -1.0), "top": (0.0, 1.0)}


def _check_boundaries(doc, h, p, path, name, species):
    from .thermal_regions import boundary_names, exterior_sides
    allowed, _axis = common.boundary_choices(h)
    interior = common.interior_selections(h)
    owner = {}
    for key in BOUNDARY_MAPS:
        for tag, per in (p.get(key) or {}).items():
            at = f"{path}.{key}.{tag}"
            common.check_boundary_name(tag, at, allowed, None, what=key, interior=interior)
            for nm in per:
                if nm not in species:
                    _refuse(f"{at}.{nm}: {nm!r} is not a name of species (its names: {species})", f"{at}.{nm}",
                            "E-SELECTION-UNKNOWN")
                if (tag, nm) in owner:
                    _refuse(f"{at}.{nm}: species {nm!r} on {tag!r} is also in {owner[(tag, nm)]}; a species takes "
                            "one condition per boundary", f"{at}.{nm}")
                owner[(tag, nm)] = key
    for tag in (p.get("surface_reactions") or {}):
        common.check_boundary_name(tag, f"{path}.surface_reactions.{tag}", allowed, None, what="surface_reactions",
                                   interior=interior)
    voids = any(r["material"] is None for r in h.regions())
    tags = sorted(t for t in boundary_names(h)[0] if t != "outer" or voids)
    named = {t for t, _ in owner} | set(p.get("surface_reactions") or {})
    for side, what in open_boundaries(h, [*exterior_sides(h)[1], *tags], named):
        _note(doc, "I-DEFAULT-BOUNDARY", f"physics.{name}.inward_species_flux.{side}",
              f"{what} has no condition: its diffusive species flux is zero (outflow or symmetry); name "
              "it in a boundary map to give it one")
    velocity = p.get("advection_velocity")
    if velocity is not None:
        u = (float(velocity[0]), float(velocity[1]))
        scale = max(abs(u[0]), abs(u[1]))
        for side in exterior_sides(h)[1]:
            normal = _SIDE_NORMALS.get(side)
            if normal is None or scale == 0 or u[0] * normal[0] + u[1] * normal[1] >= -1e-12 * scale:
                continue
            missing = [nm for nm in species if owner.get((side, nm)) not in ("prescribed_concentration",
                                                                               "mass_transfer")]
            if missing:
                inflow_warning(doc, path, side, missing)
    return owner


def _check_flow(doc, h, p, path, name, species, owner):
    """Amendment 1: the entry's ``flow`` block, read as ``flow.stokes2d`` / ``flow.navier_stokes2d`` read their
    entry (``flow2d``), with its diagnostics at paths inside the block."""
    from . import flow2d
    from .thermal_regions import boundary_names, exterior_sides, region_materials_table_03
    flow = p["flow"]
    fpath = f"{path}.flow"
    if p.get("advection_velocity") is not None:
        _refuse(f"{fpath}: give the velocity once, as advection_velocity (a constant) or as a flow block (a solved "
                "flow), not both", fpath)
    model = flow.get("model", FLOW_MODELS[0])
    region_materials_table_03(doc, h, FLOW_MATERIAL_KEYS[model], f"the flow block ({model}) of {PHYSICS}",
                              "flow properties")
    materials = doc.si.get("materials") or {}
    used = [h.background.get("material")] + [r["material"] for r in h.regions() if r["material"] is not None]
    for m in dict.fromkeys(used):
        for key in FLOW_MATERIAL_KEYS[model]:
            if not isinstance(materials[m][key], (int, float)):
                _refuse(f"materials.{m}.{key}: the flow block takes one constant value", f"materials.{m}.{key}")
    if flow.get("body_force_density") is not None:
        flow2d._vector(flow["body_force_density"], f"{fpath}.body_force_density", "body_force_density")
    allowed, _axis = common.boundary_choices(h)
    interior = common.interior_selections(h)
    held = {}
    for key in flow2d.BOUNDARY_KEYS:
        for bname, value in (flow.get(key) or {}).items():
            at = f"{fpath}.{key}.{bname}"
            common.check_boundary_name(bname, at, allowed, None, what=key, interior=interior)
            if bname in held:
                common.refuse(f"{at}: {bname!r} is also in {held[bname]}; give each boundary one condition", at)
            held[bname] = key
            (flow2d.check_velocity if key == "prescribed_velocity" else flow2d._vector)(value, at, key)
    if not flow.get("prescribed_velocity"):
        _refuse(f"{fpath}.prescribed_velocity: name at least one boundary with a prescribed velocity (a wall is "
                "[0, 0] m/s); without one the flow's rigid motion is not fixed", f"{fpath}.prescribed_velocity",
                "E-KEY-MISSING")
    voids = any(r["material"] is None for r in h.regions())
    tags = sorted(t for t in boundary_names(h)[0] if t != "outer" or voids)
    sides = exterior_sides(h)[1]
    for side, what in open_boundaries(h, [*sides, *tags], held):
        _note(doc, "I-DEFAULT-BOUNDARY", f"{fpath}.traction.{side}",
              f"{what} has no flow condition: it is stress-free (traction 0 Pa), so fluid may cross "
              "it; give a wall prescribed_velocity [0, 0] m/s")
    for side, value in (flow.get("prescribed_velocity") or {}).items():
        normal = _SIDE_NORMALS.get(side)
        if normal is None or side not in sides:
            continue
        if all(u[0] * normal[0] + u[1] * normal[1] >= -1e-12 * max(abs(u[0]), abs(u[1]))
               for u in velocity_profile.vectors(value)):
            continue
        missing = [nm for nm in species if owner.get((side, nm)) not in ("prescribed_concentration", "mass_transfer")]
        if missing:
            inflow_warning(doc, path, side, missing)


def inflow_warning(doc, path, tag, missing):
    """``W-INFLOW-NO-INLET`` at the boundary: the velocity enters where species have no inlet value."""
    _note(doc, "W-INFLOW-NO-INLET", f"{path}.prescribed_concentration.{tag}",
          f"the velocity enters through {tag!r}, where {', '.join(missing)} {'has' if len(missing) == 1 else 'have'} "
          "neither a prescribed concentration nor a mass transfer: the advective form needs an inlet value there "
          "(give prescribed_concentration, or mass_transfer with k_m = u.n for a Danckwerts inlet), or Newton can "
          "stall")


# ----------------------------------------------------------------------------- solving

def solver_arguments(doc, mesh):
    """The keyword arguments of ``solve_species_transport`` for a validated document on its mesh."""
    from galerkin import species_transport as st
    name, p, path = common.entry(doc)
    region_names = list(mesh.region_names or [])
    species = []
    for nm, sp in p["species"].items():
        if "diffusion_coefficient" in sp:
            d = float(sp["diffusion_coefficient"])
        else:
            d = {r: float(v) for r, v in sp["diffusion_coefficient_per_region"].items() if r in region_names}
        elements = ({e: float(v) for e, v in sp["elements"].items()} if sp.get("elements") else None)
        species.append(st.DilutedSpecies(name=nm, diffusion_coefficient=d, elements=elements))
    volume, surface = read_reactions(doc)
    kwargs = {"species": species, "reactions": [reaction_record(r) for r in volume],
              "surface_reactions": ({tag: [reaction_record(r) for r in rs] for tag, rs in surface.items()}
                                    if surface else None),
              "advection_velocity": (None if p.get("advection_velocity") is None
                                     else tuple(float(v) for v in p["advection_velocity"])),
              "temperature": float(p["temperature"]) if p.get("temperature") is not None else None,
              "prescribed_concentration": ({tag: {nm: float(v) for nm, v in per.items()}
                                            for tag, per in p["prescribed_concentration"].items()}
                                           if p.get("prescribed_concentration") else None),
              "inward_species_flux": ({tag: {nm: float(v) for nm, v in per.items()}
                                       for tag, per in p["inward_species_flux"].items()}
                                      if p.get("inward_species_flux") else None),
              "mass_transfer": ({tag: {nm: st.MassTransfer(mass_transfer_coefficient=float(m["mass_transfer_coefficient"]),
                                                           bulk_concentration=float(m["bulk_concentration"]))
                                       for nm, m in per.items()} for tag, per in p["mass_transfer"].items()}
                                if p.get("mass_transfer") else None),
              "stabilization": p.get("stabilization", "none")}
    if doc.si["study"].get("type") == "transient":
        kwargs.update(time=np.asarray(doc.si["study"]["time"], dtype=float),
                      initial_concentration={nm: float(v) for nm, v in p["initial_concentration"].items()},
                      time_stepping=p.get("time_stepping", "adaptive"),
                      relative_tolerance=float(p.get("relative_tolerance", 1e-6)),
                      concentration_tolerance=float(p.get("concentration_tolerance", 1e-12)))
    return kwargs


def _refuse_missing_edges(doc, mesh):
    _name, p, path = common.entry(doc)
    for key in (*BOUNDARY_MAPS, "surface_reactions"):
        for tag in p.get(key) or {}:
            if tag not in (mesh.boundary_edges or {}):
                at = f"{path}.{key}.{tag}"
                _refuse(f"{at}: no mesh edge lies on {tag!r} (a side that borders a void only, or a selection without "
                        "mesh edges)", at, "E-SELECTION-UNKNOWN")
    _refuse_doubled_edges(mesh, p, path)


def _edge_keys(mesh, tag):
    return {tuple(sorted(map(int, e))) for e in np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)}


def _refuse_doubled_edges(mesh, p, path):
    """Two names on the same mesh edges (a side and a selection that lies on it) may not both carry a condition for
    one species, nor both surface reactions: the condition would act twice there (as thermal_regions refuses a
    doubled flux). Names alone are compared before meshing; edges here (independent review, 2026-12-23)."""
    for nm in species_names(p):
        held = [(key, tag) for key in BOUNDARY_MAPS for tag, per in (p.get(key) or {}).items() if nm in per]
        for i, (ka, ta) in enumerate(held):
            for kb, tb in held[i + 1:]:
                if ta != tb and _edge_keys(mesh, ta) & _edge_keys(mesh, tb):
                    at = f"{path}.{kb}.{tb}.{nm}"
                    _refuse(f"{at}: {ta!r} ({ka}) and {tb!r} ({kb}) share mesh edges and both give species {nm!r} a "
                            "condition; give that boundary one condition", at)
    tags = list(p.get("surface_reactions") or {})
    for i, ta in enumerate(tags):
        for tb in tags[i + 1:]:
            if _edge_keys(mesh, ta) & _edge_keys(mesh, tb):
                at = f"{path}.surface_reactions.{tb}"
                _refuse(f"{at}: {ta!r} and {tb!r} share mesh edges and both carry surface reactions; give those edges "
                        "their reactions once", at)


def species_transport2d_least_steps(doc) -> int:
    """The fewest time steps galerkin's solve takes for the document's study in time: one per output interval with
    ``time_stepping: "fixed"``; with ``"adaptive"`` (the default) 1 / ``galerkin.species_transport.MAX_STEP_SHARE``
    per interval, as the solve bounds every adaptive step by that share of its output interval. Rejected steps,
    breakpoints and the error control only add steps. A steady study takes none: 0."""
    from galerkin.species_transport import MAX_STEP_SHARE
    study = doc.si["study"]
    if study.get("type") != "transient":
        return 0
    times = study["time"]["values"] if isinstance(study["time"], dict) else study["time"]
    intervals = max(len(times) - 1, 0)
    entry = next(iter(doc.si["physics"].values()))
    if entry.get("time_stepping", "adaptive") == "fixed":
        return intervals
    return intervals * math.ceil(round(1.0 / MAX_STEP_SHARE, 9))


def species_transport2d_mesh(doc):
    """``(mesh, {region: material})`` of a ``species.transport2d`` document: the region mesh ``run`` meshes (before
    a ``flow`` block's corner split, which the solve makes) and the region materials; a name without mesh edges is
    refused, as by ``run``."""
    doc = _document_of(doc, "species_transport2d_mesh")
    mesh, region_materials, _seconds = _region_mesh(doc)
    return mesh, region_materials


def solve_species_transport2d(doc, meshed, verbose=False, progress=None):
    """Solve a ``species.transport2d`` document on ``meshed`` = ``species_transport2d_mesh(doc)``: the ``flow``
    block's corner split and flow solve when there is one, galerkin's species solve and the result, as ``run`` does on
    the same mesh (equal arrays). ``progress`` (a study in time, optional) is galerkin's: ``progress(t, accepted,
    rejected)`` after each accepted step, reading only (the arrays are the same with or without it); a steady study
    never calls it."""
    doc = _document_of(doc, "solve_species_transport2d")
    region_mesh, region_materials = meshed
    _refuse_missing_edges(doc, region_mesh)
    return _finish(doc, region_mesh, region_materials, 0.0, verbose, progress)


def _document_of(doc, function):
    """The validated ``Document`` of ``doc``; another kind is refused at its type."""
    from .schema import Document
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    _name, p, path = common.entry(doc)
    if p.get("type") != PHYSICS:
        _refuse(f"{path}.type: {function} takes {PHYSICS}, not {p.get('type')}", f"{path}.type")
    return doc


def _region_mesh(doc):
    """``(region mesh, region materials, mesh seconds)`` of a validated document, its names checked on the mesh."""
    mesh, region_materials, mesh_seconds = common.mesh(doc)
    _refuse_missing_edges(doc, mesh)
    return mesh, region_materials, mesh_seconds


@dataclass
class FlowSolve:
    """The entry's ``flow`` block solved once, steady, before the species (amendment 1): ``mesh`` is the region mesh
    split by ``flow2d.split_corner_triangles`` (the species are solved on it too), ``solved`` galerkin's Stokes or
    Navier–Stokes result."""
    model: str
    mesh: object
    solved: object
    solver_arguments: dict
    corner_points_taken_from: dict
    split_corner_triangles: int
    seconds: float
    #: ``flow2d.boundary_values``'s flow of each name whose prescribed velocity has a net flow
    requested_flow: dict = field(default_factory=dict)
    #: ``flow_duct`` and ``flow_inertia`` of the finished flow (``flag_flow_limits``)
    duct: object = None
    inertia: object = None

    def prescribed_flow(self) -> dict:
        """``flow2d``'s ``prescribed_flow``: the outward flow rates in m^2/s, requested and solved."""
        actual = self.solved.volumetric_flow_rate_per_depth
        return {tag: {**entry, "actual": float(actual[tag])} for tag, entry in self.requested_flow.items()}


#: what the creeping-flow number of a ``flow`` block judges here: the flow's pressure drop (or flow rate), not the species
_INERTIA_SCOPE = ("; this number judges the flow's pressure drop or flow rate only. What leaves through an outlet can change "
                  "far more than what the walls take up")


def _one_fluid(doc, region_materials):
    """``(mass density, dynamic viscosity)`` of the one fluid of the flow block, or why it cannot be judged, as a str."""
    materials = doc.si.get("materials") or {}
    records = {m: materials.get(m) or {} for m in set(region_materials.values())}
    if any(r.get("mass_density") is None for r in records.values()):
        return "the material gives no mass_density"
    fluids = {(float(r["mass_density"]), float(r["dynamic_viscosity"])) for r in records.values()}
    return next(iter(fluids)) if len(fluids) == 1 else "there is more than one fluid"


def flow_duct(doc, flow, region_materials):
    """``{"shape", "hydraulic_diameter", "mean_speed", "reynolds_number"}`` in SI of the ``flow`` block's solved flow
    in a straight channel (``flow2d.duct_of``, planar), ``{"reason": ...}`` when its fluid gives no density or is not
    one, or None when the mesh is not such a channel. The mean speed is the solved flow rate through an end over the
    area (Simpson's rule, exact for the P2 velocity)."""
    from . import flow2d
    _name, p, path = common.entry(doc)
    velocities = flow2d.velocities_on(flow.mesh, p["flow"]["prescribed_velocity"], f"{path}.flow.prescribed_velocity")
    duct = flow2d.duct_of(flow.mesh, velocities, False)
    if duct is None:
        return None
    fluid = _one_fluid(doc, region_materials)
    if isinstance(fluid, str):
        return {"reason": fluid}
    shape, diameter, area, inflow = duct
    nodes = np.asarray(flow.mesh.nodes, dtype=float)
    velocity = np.asarray(flow.solved.velocity, dtype=float)
    a, b = nodes[inflow[:, 0]], nodes[inflow[:, 1]]
    along = int(np.argmax(np.abs(a - b).max(axis=0)))
    edges = np.sort(np.asarray(flow.solved.edges, dtype=np.int64), axis=1)
    keys = edges[:, 0] * len(nodes) + edges[:, 1]                  # each edge once: its midpoint's P2 index
    order = np.argsort(keys)
    wanted = np.sort(np.asarray(inflow, dtype=np.int64), axis=1)
    at = order[np.searchsorted(keys[order], wanted[:, 0] * len(nodes) + wanted[:, 1])]
    points = np.stack([inflow[:, 0], len(nodes) + at, inflow[:, 1]])
    u = velocity[points, 1 - along]
    speed = abs(float(np.sum(np.abs(a - b)[:, along] * (u[0] + 4.0 * u[1] + u[2]) / 6.0))) / area
    density, viscosity = fluid
    return {"shape": shape, "hydraulic_diameter": diameter, "mean_speed": speed,
            "reynolds_number": density * speed * diameter / viscosity}


def flow_inertia(doc, flow, region_materials):
    """``creeping_inertia.judge`` of a ``flow.stokes2d`` block (``{"reason": ...}`` when not judged), None with inertia:
    flow2d's check of a creeping flow, on the block's mesh, velocities and solved field."""
    from . import creeping_inertia, flow2d
    if flow.model != "flow.stokes2d":
        return None

    @creeping_inertia.kept
    def judged(_self):
        _name, p, path = common.entry(doc)
        density = creeping_inertia.conditions(p["flow"], set(region_materials.values()), doc.si.get("materials") or {})
        mesh = flow.mesh
        faces, opposite = creeping_inertia.outer_faces(mesh.triangles)
        row = {tuple(e): k for k, e in enumerate(np.sort(faces, axis=1).tolist())}
        still, given = np.zeros(len(faces), dtype=bool), np.zeros(len(faces), dtype=bool)
        velocities = flow2d.velocities_on(mesh, p["flow"]["prescribed_velocity"], f"{path}.flow.prescribed_velocity")
        for tag, value in velocities.items():
            for edge in np.sort(np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2), axis=1).tolist():
                k = row.get(tuple(edge))
                if k is None:
                    raise creeping_inertia.NotJudged("a velocity is prescribed inside the fluid")
                if not given[k]:                                             # the name written first holds the edge
                    given[k], still[k] = True, all(value[c] == 0.0 for c in (0, 1))
        s = flow.solved
        return creeping_inertia.judge(np.asarray(mesh.nodes, dtype=float), mesh.triangles, s.edges, s.velocity, faces,
                                      opposite, still, given, density, float(s.viscous_dissipation_per_depth), mesh, False)
    return judged(None)


def flag_flow_limits(doc, flow, region_materials):
    """``W-LAMINAR-LIMIT`` and ``W-CREEPING-INERTIA`` of the ``flow`` block at ``physics.<name>.flow``, each once;
    nothing is refused. Kept on ``flow`` for the summary. The inertia check costs 4 % of the shipped channel's run, above
    the 1 % registered for it: it is made all the same, since without it a Stokes block between Reynolds 86 and 2300
    returns outflows up to 32 % off with no word."""
    from . import creeping_inertia, flow2d
    _name, p, path = common.entry(doc)
    try:
        flow.duct = flow_duct(doc, flow, region_materials)
    except Exception as exc:                          # noqa: BLE001 - the flow is solved; only this check is lost, and it says so
        flow2d.laminar_check_failed(doc, f"{path}.flow", exc)
        flow.duct = {"reason": f"the check failed, {type(exc).__name__}: {exc}"}
    flow.inertia = flow_inertia(doc, flow, region_materials)             # never raises: its failure is its reason
    duct = flow.duct
    if duct is not None and "reason" not in duct and duct["reynolds_number"] > flow2d.LAMINAR_LIMIT:
        _note(doc, "W-LAMINAR-LIMIT", f"{path}.flow", (
            f"the Reynolds number of this {duct['shape']} is {duct['reynolds_number']:.4g} (mean speed "
            f"{duct['mean_speed']:.4g} m/s, hydraulic diameter {duct['hydraulic_diameter']:.4g} m), above "
            f"{flow2d.LAMINAR_LIMIT:g}, where the real flow is usually turbulent, and there is no turbulence model "
            "here: the laminar flow solved here, and the species it carries, may not be the real ones (a turbulent "
            "flow mixes faster across the channel)"))
    if flow.inertia is not None:
        creeping_inertia.flag(doc, flow.inertia, '"model": "flow.navier_stokes2d" in the flow block', f"{path}.flow",
                              _INERTIA_SCOPE)



def flow_arguments(doc, mesh, region_materials):
    """``(keyword arguments of the flow solve, corner points taken, requested flows)`` of a validated document's
    ``flow`` block on its (split) mesh: ``flow2d``'s rule, the first name written wins at a shared point."""
    from . import flow2d
    _name, p, path = common.entry(doc)
    flow = p["flow"]
    materials = doc.si.get("materials") or {}
    prescribed, taken, requested = flow2d.boundary_values(mesh, flow2d.velocities_on(
        mesh, flow["prescribed_velocity"], f"{path}.flow.prescribed_velocity"))
    traction = {tag: tuple(float(c) for c in v) for tag, v in (flow.get("traction") or {}).items()}
    body = flow.get("body_force_density")
    kwargs = {"dynamic_viscosity": {r: float(materials[m]["dynamic_viscosity"]) for r, m in region_materials.items()},
              "prescribed_velocity": prescribed, "traction": traction or None,
              "body_force_density": None if body is None else tuple(float(c) for c in body)}
    if flow.get("model", FLOW_MODELS[0]) == "flow.navier_stokes2d":
        kwargs["mass_density"] = {r: float(materials[m]["mass_density"]) for r, m in region_materials.items()}
    return kwargs, taken, requested


def solve_flow(doc, region_mesh, region_materials):
    """The ``FlowSolve`` of a validated document with a ``flow`` block; its refusals are at ``physics.<name>.flow``
    a pressure that rounding leaves uncertain is a diagnostic there, and the flow's other Python warnings pass through."""
    from . import flow2d
    from galerkin.navier_stokes import NavierStokesConvergenceError
    _name, p, path = common.entry(doc)
    flow = p["flow"]
    fpath = f"{path}.flow"
    for key in flow2d.BOUNDARY_KEYS:
        for tag in flow.get(key) or {}:
            if tag not in (region_mesh.boundary_edges or {}):
                at = f"{fpath}.{key}.{tag}"
                _refuse(f"{at}: no mesh edge lies on {tag!r} (a side that borders a void only, or a selection without "
                        "mesh edges)", at, "E-SELECTION-UNKNOWN")
    named = [(key, tag) for key in flow2d.BOUNDARY_KEYS for tag in (flow.get(key) or {})]
    for i, (ka, ta) in enumerate(named):
        for kb, tb in named[i + 1:]:
            if _edge_keys(region_mesh, ta) & _edge_keys(region_mesh, tb):
                at = f"{fpath}.{kb}.{tb}"
                _refuse(f"{at}: {ta!r} ({ka}) and {tb!r} ({kb}) share mesh edges; give that boundary one flow "
                        "condition (otherwise the first name written wins on the shared points, or a traction is "
                        "dropped there)", at)
    model = flow.get("model", FLOW_MODELS[0])
    mesh, split = flow2d.split_corner_triangles(region_mesh, list(flow["prescribed_velocity"]))
    kwargs, taken, requested = flow_arguments(doc, mesh, region_materials)
    start = time.perf_counter()
    try:
        if model == "flow.navier_stokes2d":
            from galerkin.navier_stokes import solve_navier_stokes
            solved = flow2d.solve_noting_pressure(doc, fpath, functools.partial(solve_navier_stokes, mesh, **kwargs))
        else:
            from galerkin.stokes import solve_stokes
            solved = flow2d.solve_noting_pressure(doc, fpath, functools.partial(solve_stokes, mesh, **kwargs))
    except NavierStokesConvergenceError as exc:
        flow2d.convergence_refusal(exc, fpath)
    except ValueError as exc:
        common.solver_refusal(exc, fpath)
    return FlowSolve(model, mesh, solved, kwargs, taken, split, time.perf_counter() - start, requested)


def run(doc, verbose=True):
    doc.validate()
    common.entry(doc)
    mesh, region_materials, mesh_seconds = _region_mesh(doc)
    return _finish(doc, mesh, region_materials, mesh_seconds, verbose)


def _finish(doc, mesh, region_materials, mesh_seconds, verbose, progress=None):
    """The species solve of a validated document on its region mesh: ``run``'s and ``solve_species_transport2d``'s
    one path (the ``flow`` block, when given, is solved here on its own corner split of that mesh)."""
    from galerkin import species_transport as st
    name, p, path = common.entry(doc)
    flow = None
    if "flow" in p:
        # one way: the flow is solved once, steady, and the species are solved on its (split) mesh
        flow = solve_flow(doc, mesh, region_materials)
        mesh = flow.mesh
        from . import flow2d
        doc.diagnostics.extend(note for note in flow2d.flow_rate_notes(flow.prescribed_flow(), f"{path}.flow")
                               if note not in doc.diagnostics)
        at = f"{path}.flow.prescribed_velocity"
        note = flow2d.velocity_jump_note(flow.corner_points_taken_from,
                                         flow2d.velocities_on(mesh, p["flow"]["prescribed_velocity"], at), at, mesh)
        if note is not None and note not in list(doc.diagnostics):
            doc.diagnostics.append(note)
        flag_flow_limits(doc, flow, region_materials)
    kwargs = solver_arguments(doc, mesh)
    transient = doc.si["study"].get("type") == "transient"
    if flow is not None:
        kwargs["advection_velocity"] = flow.solved
    start = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", st.InflowWithoutInletValueWarning)
        warnings.simplefilter("always", st.NegativeConcentrationWarning)
        warnings.simplefilter("always", st.CellPecletWarning)
        try:
            solved = st.solve_species_transport(mesh, **kwargs, **({} if progress is None or not transient
                                                                   else {"progress": progress}))
        except st.SpeciesTransportConvergenceError as exc:
            entering = _entering_text(caught)
            if entering:
                _refuse(f"{path}: the species solve did not converge ({exc}); {entering}", path, "E-DOMAIN")
            _refuse(f"{path}: the species solve did not converge ({exc}); refine the mesh, use stabilization "
                    '"supg" where the cell Peclet number is above 1, or take smaller steps', path, "E-DOMAIN")
        except ValueError as exc:
            entering = _entering_text(caught)
            common.solver_refusal(ValueError(f"{exc}; {entering}") if entering else exc, path)
    seconds = time.perf_counter() - start
    timings = {"mesh": mesh_seconds, "solve": seconds + (0.0 if flow is None else flow.seconds)}
    if flow is not None:
        timings["flow"] = flow.seconds
    result = SpeciesRunResult(doc, mesh, region_materials, kwargs, solved, timings, [], flow)
    from . import species_resolution
    ranges = species_resolution.range_notes(result, path)
    above = {n.path.removeprefix(f"{path}.species.") for n in ranges if " above the highest " in n.message}
    for w in caught:
        if issubclass(w.category, st.InflowWithoutInletValueWarning):
            problem_tags = _warned_tags(str(w.message))
            for tag, missing in problem_tags.items():
                inflow_warning(doc, path, tag, missing)
        elif issubclass(w.category, st.NegativeConcentrationWarning):
            # a warning without a code is lost for ``run --strict``: it is W-NEGATIVE-CONCENTRATION at each species
            for nm in _negative_species(str(w.message)):
                _note(doc, "W-NEGATIVE-CONCENTRATION", f"{path}.species.{nm}",
                      _without_rise(str(w.message), above))
        elif issubclass(w.category, st.CellPecletWarning):
            _note(doc, "W-CELL-PECLET-UNSTABILIZED", f"{path}.stabilization", str(w.message))
        else:
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
    result.flag_prescribed_inflow()
    _flag_concentration_jump(doc, mesh)
    for note in (species_resolution.layer_note(result, path), *ranges):
        if note is not None:
            _note(doc, note.code, note.path, note.message)
    _check_fixed_steps(doc, kwargs, solved)
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


def _without_rise(message, above):
    """The engine's negative-concentration ``message`` without the clause "it also rises to ..., above the largest
    value given for it, ..." in the part of each species of ``above``: one finding, one warning, and
    ``W-CONCENTRATION-RANGE`` tells that rise."""
    import re
    for nm in above:
        message = re.sub(rf"('{re.escape(nm)}' to -(?:(?!; and ').)*?); it also rises to [^;]*?, above the largest "
                         r"value given for it, [-+0-9.e]+", r"\1", message)
    return message


#: the summed step error estimates of a "fixed" run, over a species' largest concentration, above which it warns
FIXED_STEP_LIMIT = 0.04


def _check_fixed_steps(doc, kwargs, solved):
    """``W-TIME-STEP`` at ``study.time`` for a ``"fixed"`` run: the integrator's own error estimates, summed over the steps for each
    species, against that species' own largest concentration (a large inert species must not hide a small one)."""
    from .time_step_error import CODE
    if kwargs.get("time_stepping") != "fixed":
        return
    names = [s.name for s in kwargs["species"]]
    largest = np.array([max(float(np.abs(state.concentration[n]).max()) for state in solved.states) for n in names])
    largest = np.maximum(largest, 1e-9 * largest.max())                      # a species that stays at rounding
    total = np.asarray(solved.step_error_estimates).sum(axis=0)
    share = np.divide(total, largest, out=np.zeros(len(names)), where=largest > 0)
    worst = int(np.argmax(share))
    if not share[worst] > FIXED_STEP_LIMIT:
        return
    step = int(np.argmax(solved.step_error_estimates[:, worst]))
    size = (f"the concentration of {names[worst]!r} is off by an estimated {total[worst]:.3g} mol/m^3 ({share[worst]:.2g} of its largest "
            "concentration) because" if share[worst] <= 1 else
            f"the concentration of {names[worst]!r} cannot be relied on: the errors estimated for the steps add up to more than its largest "
            "concentration, because")
    _note(doc, CODE, "study.time", f"{size} the \"fixed\" steps are long, most of it in the step "
          f"ending at {float(np.sum(solved.step_sizes[:step + 1]) + solved.time[0]):.6g} s; it is judged from the integrator's own estimate of each step. Use time_stepping "
          "\"adaptive\", the default, which keeps each step's error small and still gives the results at these times. More fixed steps "
          "help slowly where a boundary value or a reaction switches on")


def _negative_species(message):
    """The species named by the engine's ``NegativeConcentrationWarning`` text (``'A' to -0.18 mol/m^3, ...``)."""
    import re
    return re.findall(r"'([^']+)' to -", message)


def _entering_text(caught):
    """The sides the velocity enters without an inlet value, from the engine's warnings recorded before a failed
    solve, as one sentence; "" when there is none. A failed solve is most often that inflow."""
    tags = {}
    for w in caught:
        if issubclass(w.category, _species_engine().InflowWithoutInletValueWarning):
            tags.update(_warned_tags(str(w.message)))
    if not tags:
        return ""
    sides = "; ".join(f"{tag!r} ({', '.join(names)})" for tag, names in sorted(tags.items()))
    return (f"the velocity enters through {sides} without an inlet value: give prescribed_concentration there, or "
            "mass_transfer with k_m = u.n for a Danckwerts inlet, or check the direction of the flow")


def _species_engine():
    from galerkin import species_transport as st
    return st


def _flag_concentration_jump(doc, mesh):
    """``W-CONCENTRATION-JUMP`` where two names of ``prescribed_concentration`` meet at different concentrations."""
    _name, p, path = common.entry(doc)
    given = {}
    for tag, per in (p.get("prescribed_concentration") or {}).items():
        nodes = np.unique(np.asarray(mesh.boundary_edges[tag], dtype=int)).tolist()
        for nm, value in per.items():
            given.setdefault(nm, {})[tag] = (f"{path}.prescribed_concentration.{tag}", nodes, float(value))
    common.warn_concentration_jump(doc, given, "the diffusive inflows of the two in the balance")


def _warned_tags(message):
    """``{tag: [species]}`` named by the engine's ``InflowWithoutInletValueWarning`` text: the engine evaluates the
    boundary velocity on its own edge quadrature and counts each boundary edge once (``tags``)."""
    import re
    return {tag: [nm.strip() for nm in names.split(",")]
            for tag, names in re.findall(r"'([^']+)' \(no prescribed concentration or mass transfer for ([^)]*)\)",
                                         message)}


# ----------------------------------------------------------------------------- results

@dataclass
class SpeciesRunResult:
    """A ``species.transport2d`` result in SI, per metre of depth: ``solved`` is galerkin's
    ``SpeciesTransportResult`` (steady) or ``TransientSpeciesTransportResult``."""
    doc: object
    mesh: object
    region_materials: dict
    solver_arguments: dict
    solved: object
    timings: dict
    log: list
    #: the solved ``flow`` block (``FlowSolve``), or None for a constant advection_velocity or none
    flow: object = None

    result_format = RESULT_FORMAT

    @property
    def field_layout(self) -> str:
        return FIELD_LAYOUT if self.flow is None else FIELD_LAYOUT_FLOW

    @property
    def transient(self) -> bool:
        return hasattr(self.solved, "states")

    @property
    def species(self) -> list:
        return [s.name for s in self.solver_arguments["species"]]

    @property
    def final(self):
        """The steady result, or the last state of a transient run."""
        return self.solved.states[-1] if self.transient else self.solved

    @property
    def concentration(self) -> dict:
        """``{species: (N,)}`` mol/m^3 at the nodes (the last state of a transient run)."""
        return {nm: np.asarray(v) for nm, v in self.final.concentration.items()}

    def flag_prescribed_inflow(self):
        """``W-PRESCRIBED-INFLOW`` at a name whose advective inflow of a species is off that of its prescribed
        concentration by more than ``flow2d.FLOW_RATE_LIMIT`` of the largest one prescribed for the species. The
        velocity and the concentrations of a document are constant, so it is the same at every time."""
        from .flow2d import FLOW_RATE_LIMIT
        path = common.entry(self.doc)[2]
        for nm, inlets in self.final.prescribed_inflow.items():
            largest = max(abs(v["requested"]) for v in inlets.values())
            for tag, v in inlets.items():
                off = v["actual"] - v["requested"]
                if largest > 0 and abs(off) > FLOW_RATE_LIMIT * largest:
                    others = ", ".join(repr(t) for t in self.final.shared_nodes.get(nm, {}).get(tag, {}))
                    told = told_apart(v['actual'], v['requested'])
                    _note(self.doc, "W-PRESCRIBED-INFLOW", f"{path}.prescribed_concentration.{tag}.{nm}",
                          f"the velocity carries {told[0]} mol/(m s) of {nm} in through {tag!r}, not the "
                          f"{told[1]} mol/(m s) of its prescribed concentration: the difference is "
                          f"{100 * abs(off) / largest:.3g} % of the largest inflow prescribed for {nm}. The corner node "
                          f"it shares with {others} holds the concentration given there, and one node cannot hold two "
                          "values; the difference falls with the element size, so use a smaller element_size, or give "
                          "both inlets one concentration at the corner")

    def result_lines(self) -> list:
        f = self.final
        lines = [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.triangles)} triangles (P1)"]
        for nm, c in self.concentration.items():
            lines.append(f"concentration {nm}: {float(c.min()):.8g} to {float(c.max()):.8g} mol/m^3; "
                         f"{int(f.negative_node_count[nm])} nodes below 0")
        if self.transient:
            lines.append(f"steps: {self.solved.accepted_steps} accepted, {self.solved.rejected_steps} rejected")
        else:
            lines.append(f"Newton: {f.iteration_count} iterations, scaled residual {f.relative_residual:.3g}")
        if self.flow is not None:
            r = self.flow_report()
            lines.append(f"flow ({self.flow.model}, solved once before the species): {self.flow.split_corner_triangles} "
                         f"corner triangle(s) split; velocity up to {r['maximum_speed']:.8g} m/s; net outward volume "
                         f"flow {r['net_volume_flow_per_depth']:.3g} m^2/s ({r['net_volume_flow_share']:.3g} of the "
                         f"largest boundary flow); largest |div u|·h/U {r['maximum_divergence_ratio']:.3g}"
                         + ("" if r["maximum_divergence_ratio_at"] is None else
                            " at ({:.6g}, {:.6g}) m".format(*r["maximum_divergence_ratio_at"])))
        return lines

    def flow_report(self) -> dict:
        """The reports of amendment 1 (not gates), in SI: the net volume flow through the boundary, the largest
        |div u_h| · h_T / U over the triangles (|div u_h| at the edge midpoints, h_T the longest edge, U the largest
        |u_h| over the P2 degrees of freedom) and, per species, the balance's divergence term over its largest
        advective boundary flow."""
        solved = self.flow.solved
        rates = {t: float(v) for t, v in solved.volumetric_flow_rate_per_depth.items()}
        net = net_volume_flow(self.mesh, solved)
        top = max((abs(v) for v in rates.values()), default=0.0)
        ratio, where = divergence_ratio_at(self.mesh, solved)
        share = {}
        for nm, table in self.solved.balance.items():
            largest = max((abs(float(v)) for v in table["advective_inflow"].values()), default=0.0)
            share[nm] = abs(float(table["divergence_term"])) / largest if largest > 0 else 0.0
        return {"net_volume_flow_per_depth": net, "net_volume_flow_share": abs(net) / top if top > 0 else 0.0,
                "volume_flow_rate_per_depth": rates, "maximum_divergence_ratio": ratio,
                "maximum_divergence_ratio_at": where,
                "divergence_term_share": share,
                "maximum_speed": float(np.max(np.hypot(*np.asarray(solved.velocity).T)))}

    def arrays(self) -> dict:
        """The mesh, ``concentration`` (species, N) (transient: (K, species, N) at every study time, state 0 the
        initial state), ``reaction_rate_density`` (reactions, N) of the last state and, when a reaction gives its
        enthalpy, the reaction heat ``heat_source_density`` (N,)."""
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
               "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64)}
        if self.transient:
            out["time"] = np.asarray(self.solved.time, dtype=float)
            out["concentration"] = np.array([[s.concentration[nm] for nm in self.species]
                                             for s in self.solved.states])
        else:
            out["concentration"] = np.array([self.solved.concentration[nm] for nm in self.species])
        out["reaction_rate_density"] = np.asarray(self.final.reaction_rate, dtype=float)
        if self.final.reaction_heat_source_density is not None:
            out["heat_source_density"] = np.asarray(self.final.reaction_heat_source_density, dtype=float)
        if self.flow is not None:
            out["edges"] = np.asarray(self.flow.solved.edges, dtype=np.int64)
            out["velocity"] = np.asarray(self.flow.solved.velocity, dtype=float)
            out["pressure"] = np.asarray(self.flow.solved.pressure, dtype=float)
        return out

    def field_specs(self) -> dict:
        n, m = len(self.mesh.nodes), len(self.mesh.triangles)
        a = self.arrays()
        out = {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes", "shape": [n, 2],
                                    "components": ["x", "y"]},
               "triangles": {"quantity": None, "location": "triangle_connectivity", "shape": [m, 3]},
               "triangle_regions": {"quantity": None, "location": "triangles", "shape": [m]},
               "concentration": {"quantity": "concentration", "location": "nodes",
                                 "shape": list(a["concentration"].shape), "components": self.species},
               "reaction_rate_density": {"quantity": "reaction_rate_density", "location": "nodes",
                                         "shape": list(a["reaction_rate_density"].shape)}}
        if self.transient:
            out["time"] = {"quantity": "time", "location": "requested_times", "shape": [len(a["time"])]}
            out["concentration"]["time_axis"] = "time"
        if "heat_source_density" in a:
            out["heat_source_density"] = {"quantity": "heat_source_density", "location": "nodes", "shape": [n]}
        if self.flow is not None:
            e = len(a["edges"])
            out["edges"] = {"quantity": None, "location": "edge_connectivity", "shape": [e, 2]}
            out["velocity"] = {"quantity": "velocity", "location": "p2_nodes_then_edge_midpoints",
                               "shape": [n + e, 2], "components": ["x", "y"]}
            out["pressure"] = {"quantity": "pressure", "location": "nodes", "shape": [n]}
        return out

    def balance(self) -> dict:
        """Per species: the engine's balance table, steady or summed over the run (SI, per metre of depth)."""
        return {k: dict(v) for k, v in self.solved.balance.items()}

    def summary(self) -> dict:
        vo = results_common.value_object
        doc = self.doc
        name, p, _path = common.entry(doc)
        f = self.final

        def table(b):
            return {key: ({t: float(v) for t, v in val.items()} if isinstance(val, dict) else float(val))
                    for key, val in b.items()}
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": PHYSICS,
               **results_common.envelope(doc, result_format=RESULT_FORMAT, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "engine": "galerkin.species_transport.solve_species_transport",
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": self.region_materials[r],
                               "triangles": int(np.sum(np.asarray(self.mesh.regions) == i))}
                           for i, r in enumerate(self.mesh.region_names)},
               "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles)),
                        "boundary_tags": sorted(self.mesh.boundary_edges)},
               "species": self.species,
               "stabilization": self.solver_arguments["stabilization"],
               "study": ({"type": "transient", "accepted_steps": int(self.solved.accepted_steps),
                          "rejected_steps": int(self.solved.rejected_steps),
                          "time_stepping": self.solver_arguments["time_stepping"]}
                         if self.transient else {"type": "single", "newton_iterations": int(f.iteration_count),
                                                 "relative_residual": float(f.relative_residual)}),
               "minimum_concentration": {nm: vo(float(v), "concentration") for nm, v in f.minimum_concentration.items()},
               "negative_node_count": {nm: int(v) for nm, v in f.negative_node_count.items()},
               "maximum_cell_peclet_number": float(f.maximum_cell_peclet_number),
               "corner_nodes_taken_from": {nm: {t: dict(of) for t, of in tags.items()}
                                           for nm, tags in f.shared_nodes.items()},
               "prescribed_inflow": {nm: {t: {k: vo(float(x), "species_rate_per_depth") for k, x in v.items()}
                                          for t, v in inlets.items()} for nm, inlets in f.prescribed_inflow.items()},
               "balance_basis": ("per metre of depth, SI: mol/s (steady)" if not self.transient else
                                 "per metre of depth, SI: mol over the run (transient)"),
               "balance": {k: table(v) for k, v in self.solved.balance.items()},
               "save_fields": doc.si["results"]["save_fields"]}
        if self.flow is not None:
            out["flow"] = self.flow_summary()
        results_common.dumps_summary(out)
        return out

    def flow_summary(self) -> dict:
        """The summary's ``flow`` block: how the flow was solved, its stopping information and the reports."""
        from . import flow2d
        vo = results_common.value_object
        fl = self.flow
        r = self.flow_report()
        solved = fl.solved
        pressure = np.asarray(solved.pressure, dtype=float)
        out = {"model": fl.model, "coupling": "one way: solved once, steady, before the species; the concentration "
                                              "changes neither the density nor the viscosity",
               "outlet_velocity": "the flow's own P2 velocity on every boundary edge (vertices and midpoint), also "
                                  "on a stress-free outlet; the species kind imposes no velocity",
               "edges": int(len(solved.edges)), "split_corner_triangles": int(fl.split_corner_triangles),
               "corner_points_taken_from": fl.corner_points_taken_from,
               "pressure_gauge": ("set by the traction boundaries"
                                  if flow2d._stress_free(self.mesh, set(fl.solver_arguments["prescribed_velocity"]))
                                  else "zero mean"),
               "minimum_pressure": vo(float(pressure.min()), "pressure"),
               "maximum_pressure": vo(float(pressure.max()), "pressure"),
               "volumetric_flow_rate_per_depth": {t: vo(v, "volumetric_flow_rate_per_depth")
                                                  for t, v in r["volume_flow_rate_per_depth"].items()},
               "prescribed_flow": flow2d.flow_rate_values(fl.prescribed_flow()),
               "net_volume_flow_per_depth": vo(r["net_volume_flow_per_depth"], "volumetric_flow_rate_per_depth"),
               "net_volume_flow_share": r["net_volume_flow_share"],
               "maximum_divergence_ratio": r["maximum_divergence_ratio"],
               "maximum_divergence_ratio_at": (None if r["maximum_divergence_ratio_at"] is None else
                                               {c: vo(v, "node_coordinates")
                                                for c, v in zip("xy", r["maximum_divergence_ratio_at"])}),
               "divergence_term_share": r["divergence_term_share"],
               "reports": "not gates: the net volume flow and |div u|·h/U measure how far the discrete flow is "
                          "from divergence-free; the balance counts the divergence term, so its closure holds"}
        if fl.duct is not None:
            out.update({"duct_flow": {"judged": False, "reason": fl.duct["reason"]}} if "reason" in fl.duct
                       else flow2d.duct_summary(fl.duct))
        if fl.inertia is not None:
            from . import creeping_inertia
            out["inertia_check"] = creeping_inertia.summary_entry(fl.inertia)
        if fl.model == "flow.navier_stokes2d":
            out["newton_residuals"] = [float(v) for v in solved.newton_residuals]
            out["iteration_count"] = int(solved.iteration_count)
        return out

    def save(self, outdir) -> Path:
        """Write a result without overwriting or mixing earlier result files."""
        outdir = Path(outdir)
        reserved = ("summary.json", "model.json", "log.txt", "fields.npz")
        existing = [n for n in reserved if (outdir / n).exists() or (outdir / n).is_symlink()]
        if existing:
            raise FileExistsError(f"{PHYSICS} output already contains result paths: {', '.join(existing)}; choose a "
                                  "fresh output directory")
        outdir.mkdir(parents=True, exist_ok=True)
        summary = self.summary()
        (outdir / "summary.json").write_text(results_common.dumps_summary(summary), encoding="utf-8")
        (outdir / "log.txt").write_text("\n".join(self.log) + "\n", encoding="utf-8")
        results_common.write_model_json(self.doc, outdir / "model.json")
        if self.doc.si["results"]["save_fields"]:
            np.savez_compressed(outdir / "fields.npz", **self.arrays(), result_format=np.array(RESULT_FORMAT),
                                field_layout=np.array(self.field_layout),
                                metadata_json=results_common.metadata_json(summary))
        return outdir


def net_volume_flow(mesh, flow) -> float:
    """The outward volume flow per depth (m^2/s) through the whole exterior boundary of ``mesh``, each exterior edge
    once (a selection that lies on a side is not counted again), by Simpson's rule on the P2 trace (exact for a
    straight edge)."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    tri = np.asarray(mesh.triangles, dtype=int)
    u = np.asarray(flow.velocity, dtype=float)
    index = {tuple(sorted(e)): k for k, e in enumerate(np.asarray(flow.edges).tolist())}
    count, owner = {}, {}
    for t in tri.tolist():
        for a, b, c in ((t[0], t[1], t[2]), (t[1], t[2], t[0]), (t[2], t[0], t[1])):
            key = (min(a, b), max(a, b))
            count[key] = count.get(key, 0) + 1
            owner[key] = c
    n, total = len(nodes), 0.0
    for (a, b), k in count.items():
        if k != 1:
            continue
        d = nodes[b] - nodes[a]
        normal = np.array([d[1], -d[0]])                       # length |d|, so the integral needs no length factor
        if np.dot(normal, nodes[owner[(a, b)]] - nodes[a]) > 0:
            normal = -normal
        mid = u[n + index[(a, b)]]
        total += float(np.dot((u[a] + 4 * mid + u[b]) / 6.0, normal))
    return total


def divergence_ratio(mesh, flow) -> float:
    """max over triangles T of (max over T's edge midpoints of |div u_h|) · h_T / U (see ``divergence_ratio_at``)."""
    return divergence_ratio_at(mesh, flow)[0]


def divergence_ratio_at(mesh, flow):
    """max over triangles T of (max over T's edge midpoints of |div u_h|) · h_T / U for a Taylor–Hood flow result on
    ``mesh``: h_T the longest edge of T, U the largest |u_h| over the P2 degrees of freedom (global, so that a
    no-slip wall does not divide by zero), and the centroid (x, y) in m of the triangle where it sits. (0, None) for a
    flow at rest."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    tri = np.asarray(mesh.triangles, dtype=int)
    u = np.asarray(flow.velocity, dtype=float)
    top = float(np.max(np.hypot(u[:, 0], u[:, 1]), initial=0.0))
    if top == 0:
        return 0.0, None
    index = {tuple(sorted(e)): k for k, e in enumerate(np.asarray(flow.edges).tolist())}
    local = ((0, 1), (1, 2), (2, 0))
    n = len(nodes)
    mid = np.array([[u[n + index[tuple(sorted((t[a], t[b])))]] for a, b in local] for t in tri.tolist()])
    vert = u[tri]                                                       # (T, 3, 2)
    x = nodes[tri]
    area2 = ((x[:, 1, 0] - x[:, 0, 0]) * (x[:, 2, 1] - x[:, 0, 1])
             - (x[:, 2, 0] - x[:, 0, 0]) * (x[:, 1, 1] - x[:, 0, 1]))
    # gradients of the barycentric coordinates: grad l_a = perp(x_c - x_b) / (2 A)
    grad = np.empty((len(tri), 3, 2))
    for a, (b, c) in enumerate(((1, 2), (2, 0), (0, 1))):
        grad[:, a, 0] = (x[:, b, 1] - x[:, c, 1]) / area2
        grad[:, a, 1] = (x[:, c, 0] - x[:, b, 0]) / area2
    div = np.zeros((len(tri), 3))
    for q, (qa, qb) in enumerate(local):
        lam = np.zeros(3)
        lam[qa] = lam[qb] = 0.5
        for a in range(3):                                              # l (2l - 1): (4l - 1) grad l
            div[:, q] += (4 * lam[a] - 1) * np.einsum("ti,ti->t", vert[:, a], grad[:, a])
        for e, (a, b) in enumerate(local):                              # 4 l_a l_b
            div[:, q] += np.einsum("ti,ti->t", mid[:, e], 4 * (lam[a] * grad[:, b] + lam[b] * grad[:, a]))
    h = np.max(np.linalg.norm(x[:, [1, 2, 0]] - x, axis=2), axis=1)
    ratios = np.max(np.abs(div), axis=1) * h / top
    k = int(np.argmax(ratios))
    return float(ratios[k]), tuple(float(v) for v in x[k].mean(axis=0))


def summary_text(doc) -> str:
    shown = common.shown
    doc.validate()
    name, p, path = common.entry(doc)
    species = species_names(p)
    volume, surface = read_reactions(doc)
    lines = [f"{doc.si['name']} (openphysics 0.3)",
             f"  physics {name}: {PHYSICS}, diluted species {', '.join(species)} on material regions (planar, per "
             f"depth), P1, {'steady' if doc.si['study'].get('type') != 'transient' else 'transient (TR-BDF2)'}"]
    for k, rx in enumerate(p.get("reactions") or []):
        lines.append(f"  reactions[{k}]: {_equation(rx)}; " + _rates_text(doc, rx, f"{path}.reactions[{k}]",
                                                                         species))
    for tag, rxs in (p.get("surface_reactions") or {}).items():
        for k, rx in enumerate(rxs):
            lines.append(f"  surface_reactions.{tag}[{k}]: {_equation(rx)}; "
                         + _rates_text(doc, rx, f"{path}.surface_reactions.{tag}[{k}]", species))
    if p.get("advection_velocity") is not None:
        lines.append(f"  advection_velocity {shown(doc, f'{path}.advection_velocity')}")
    if p.get("flow") is not None:
        flow = p["flow"]
        lines.append(f"  flow {flow.get('model', FLOW_MODELS[0])} (solved once, steady, before the species; one way): "
                     "prescribed_velocity on " + ", ".join(flow["prescribed_velocity"])
                     + ("; traction on " + ", ".join(flow["traction"]) if flow.get("traction") else "")
                     + "; other boundaries stress-free")
    for key in BOUNDARY_MAPS:
        if p.get(key):
            lines.append(f"  {key} on " + ", ".join(p[key]))
    lines.append("  other boundaries: zero diffusive flux")
    lines.append(f"  element_size {shown(doc, 'mesh.element_size')}")
    lines.append(f"  result: {RESULT_FORMAT}; layout: {FIELD_LAYOUT if p.get('flow') is None else FIELD_LAYOUT_FLOW}")
    del volume, surface
    return "\n".join(lines)


def _equation(rx):
    nu = rx["stoichiometry"]
    side = lambda sign: " + ".join(f"{'' if abs(float(v)) == 1 else f'{abs(float(v)):g} '}{nm}"
                                   for nm, v in nu.items() if float(v) * sign > 0) or "0"
    arrow = " <=> " if ("reverse_rate_constant" in rx or "reverse_arrhenius" in rx) else " -> "
    return side(-1) + arrow + side(1)


def _rates_text(doc, rx, at, species):
    out = []
    for direction in ("forward", "reverse"):
        if f"{direction}_rate_constant" not in rx and f"{direction}_arrhenius" not in rx:
            continue
        _given, n, how = orders(rx, at, species, direction)
        text = (rx[f"{direction}_rate_constant"] if f"{direction}_rate_constant" in rx else
                "Arrhenius A " + str(rx[f"{direction}_arrhenius"].get("pre_exponential_factor")))
        out.append(f"{direction} order {n} ({how}), k {text}")
    return "; ".join(out)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset({PHYSICS}), precedence=72,
    validate=validate, run=run, summary=summary_text, result_types=(SpeciesRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a species stage; use run(document) for species.transport2d", slots=species_slots(),
    forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
