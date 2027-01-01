# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``electrochemistry.secondary2d`` and ``electrochemistry.tertiary2d``: 2D electrochemical current distributions.

A format 0.3 document with one version 1 component of dimension ``2d`` (planar: per metre of depth, with totals for
its ``depth``), meshed by ``mesh.element_size`` on the region route of ``em.electrostatics2d``, is solved by
``galerkin.electrochemistry`` on linear (P1) triangles:

- ``electrochemistry.secondary2d``: ``solve_secondary_current_distribution``, an Ohmic electrolyte of uniform
  composition. With electrodes given only as ``prescribed_electric_potential`` it is the primary distribution;
  with Butler-Volmer or linear ``electrodes`` (or a porous electrode) the secondary one. Study ``single`` only.
- ``electrochemistry.tertiary2d``: ``solve_tertiary_current_distribution``, dilute ``species`` transported by
  ``transport`` ``"nernst-planck"`` (migration with electroneutrality, which eliminates ``eliminated_species``) or
  ``"supporting-electrolyte"`` (diffusion, with an Ohmic potential). Steady (study ``single``) or backward Euler
  at the study's times (``{"type": "transient", "time": ...}``, from ``initial_concentration``).

Materials are local records per region and give the electrolyte's ``electrical_conductivity`` (S/m), the
effective one in a porous region; it is read by secondary and by tertiary in the supporting-electrolyte mode.
Boundary maps (each boundary in at most one): ``electrodes``, ``prescribed_electric_potential``,
``inward_current_density``, ``prescribed_electrode_potential`` (a porous electrode's current collector), and in
tertiary ``bulk``, ``prescribed_concentration`` and ``inward_species_flux``. A boundary no map names is insulated
(``I-DEFAULT-BOUNDARY``). Region maps: ``porous_electrodes`` and (tertiary) ``porous_media``.

Values are constants: position callbacks, volume sources, convection, axisymmetric and 3D components are not
taken here. See docs/packages/simcase/electrochemistry2d.md.
"""

from __future__ import annotations

import math
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import _contact_currents
from . import em_axisymmetric as common
from . import results_common
from .registry import PhysicsKind, register
from .schema import Document

SECONDARY = "electrochemistry.secondary2d"
TERTIARY = "electrochemistry.tertiary2d"
TYPES = (SECONDARY, TERTIARY)
KIND_NAME = "electrochemistry2d"
RESULT_FORMATS = {SECONDARY: "electrochemistry.secondary2d-result-v1",
                  TERTIARY: "electrochemistry.tertiary2d-result-v1"}
FIELD_LAYOUTS = {SECONDARY: "electrochemistry-secondary2d-p1-v1", TERTIARY: "electrochemistry-tertiary2d-p1-v1"}
TRANSPORTS = ("nernst-planck", "supporting-electrolyte")
KINETICS = ("butler-volmer", "linear")
#: Faraday's constant (C/mol), exact under the 2019 SI, as the engine uses it
FARADAY = 96485.33212
NAME = "electrochemistry types"
CONVECTION = ("convection with a given flow is not in this version; the engine's convective transport is being "
              "added separately")
ONE_REACTION = "one reaction per electrode: the engine takes one reaction per boundary or porous region"
SOURCES = ("volume sources are not taken in documents (they exist in galerkin for manufactured solutions); use "
           "galerkin.electrochemistry")
_REFUSED = {"velocity": CONVECTION, "flow": CONVECTION, "convection": CONVECTION,
            "species_source_density": SOURCES, "current_source_density": SOURCES,
            "element_order": "electrochemistry types solve on linear (P1) triangles only",
            "homogeneous_reactions": "homogeneous reactions are not in the engine (one reaction per electrode, given "
                                     "sources only)"}
#: boundary maps, in the order a summary lists them; the types that take each
BOUNDARY_MAPS = ("electrodes", "prescribed_electric_potential", "inward_current_density",
                 "prescribed_electrode_potential", "bulk", "prescribed_concentration", "inward_species_flux")
TERTIARY_KEYS = ("transport", "species", "eliminated_species", "bulk", "prescribed_concentration",
                 "inward_species_flux", "initial_concentration", "porous_media")
REACTION_TERTIARY_KEYS = ("electrons", "stoichiometry", "anodic_orders", "cathodic_orders", "reference_concentration")
SUPPORTING_ONLY = ("inward_current_density", "prescribed_concentration")


def _refuse(message, path=None, code="E-CONTRACT"):
    common.refuse(message, path, code)


# ----------------------------------------------------------------------------- slots

def _reaction_slots(r, type_name, *, on_boundary):
    q = lambda key, quantity, **extra: {"pattern": f"{r}.{key}", "kind": "quantity", "quantity": quantity,
                                        "forms": ["QS", "AV"], **extra}
    d = lambda key, quantity, **extra: {"pattern": f"{r}.{key}", "kind": "quantity", "quantity": quantity,
                                        "forms": ["BD", "AV"], **extra}
    out = [q("exchange_current_density", "exchange_current_density", required=True),
           d("anodic_transfer_coefficient", "anodic_transfer_coefficient", default=0.5,
             default_reason="the engine's default anodic transfer coefficient (a symmetric barrier)"),
           d("cathodic_transfer_coefficient", "cathodic_transfer_coefficient", default=0.5,
             default_reason="the engine's default cathodic transfer coefficient (a symmetric barrier)"),
           q("equilibrium_potential", "equilibrium_potential", default="0 V",
             default_reason="the engine's default: the potentials are measured from the reaction's equilibrium"),
           {"pattern": f"{r}.kinetics", "kind": "enum", "values": list(KINETICS), "required": True}]
    if on_boundary:
        out.append(q("electrode_potential", "electrode_potential", required=True))
    else:
        out.append({"pattern": f"{r}.electrode_potential", "kind": "refused", "code": "E-CONTRACT",
                    "message": "a porous electrode's reaction takes no electrode_potential: the solid potential takes "
                               "its place (give prescribed_electrode_potential on its current collector)"})
    if type_name == TERTIARY:
        out += [{"pattern": f"{r}.electrons", "kind": "quantity", "quantity": "electron_number", "forms": ["BC"],
                 "default": 1, "default_reason": "the engine's default: a one-electron reaction"},
                {"pattern": f"{r}.stoichiometry", "kind": "structural", "forms": ["OBJECT"]},
                d("stoichiometry.*", "stoichiometric_number"),
                {"pattern": f"{r}.anodic_orders", "kind": "structural", "forms": ["OBJECT"]},
                d("anodic_orders.*", "reaction_order"),
                {"pattern": f"{r}.cathodic_orders", "kind": "structural", "forms": ["OBJECT"]},
                d("cathodic_orders.*", "reaction_order"),
                {"pattern": f"{r}.reference_concentration", "kind": "structural", "forms": ["OBJECT"]},
                q("reference_concentration.*", "reference_concentration")]
    else:
        out += [{"pattern": f"{r}.{key}", "kind": "refused", "code": "E-CONTRACT",
                 "message": f"{key} is an {TERTIARY} key; {SECONDARY} has uniform concentrations"}
                for key in REACTION_TERTIARY_KEYS]
    return out


def _type_slots(type_name):
    p = "physics.*{" + type_name + "}"
    obj = lambda pattern, **extra: {"pattern": pattern, "kind": "structural", "forms": ["OBJECT"], **extra}
    q = lambda pattern, quantity, **extra: {"pattern": pattern, "kind": "quantity", "quantity": quantity,
                                            "forms": ["QS", "AV"], **extra}
    d = lambda pattern, quantity, **extra: {"pattern": pattern, "kind": "quantity", "quantity": quantity,
                                            "forms": ["BD", "AV"], **extra}
    pe = f"{p}.porous_electrodes.*"
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [type_name], "required": True},
           q(f"{p}.temperature", "temperature", required=True),
           obj(f"{p}.electrodes"), obj(f"{p}.electrodes.*"),
           *_reaction_slots(f"{p}.electrodes.*", type_name, on_boundary=True),
           obj(f"{p}.prescribed_electric_potential"),
           q(f"{p}.prescribed_electric_potential.*", "prescribed_electric_potential"),
           obj(f"{p}.inward_current_density"), q(f"{p}.inward_current_density.*", "inward_current_density"),
           obj(f"{p}.porous_electrodes"), obj(pe),
           q(f"{pe}.specific_interfacial_area", "specific_interfacial_area", required=True),
           q(f"{pe}.electrical_conductivity", "electrical_conductivity", required=True),
           d(f"{pe}.porosity", "porosity", default=1,
             default_reason="the engine's default: the electrolyte fills the region (no storage reduction)"),
           d(f"{pe}.effective_transport_factor", "effective_transport_factor", default=1,
             default_reason="the engine's default: transport is not reduced in the region"),
           obj(f"{pe}.reaction", required=True),
           *_reaction_slots(f"{pe}.reaction", type_name, on_boundary=False),
           obj(f"{p}.prescribed_electrode_potential"),
           q(f"{p}.prescribed_electrode_potential.*", "prescribed_electrode_potential")]
    if type_name == TERTIARY:
        pm = f"{p}.porous_media.*"
        out += [{"pattern": f"{p}.transport", "kind": "enum", "values": list(TRANSPORTS), "required": True},
                obj(f"{p}.species", required=True), obj(f"{p}.species.*"),
                d(f"{p}.species.*.charge_number", "charge_number", required=True),
                q(f"{p}.species.*.diffusion_coefficient", "diffusion_coefficient", required=True),
                {"pattern": f"{p}.eliminated_species", "kind": "string"},
                obj(f"{p}.bulk"), obj(f"{p}.bulk.*"), obj(f"{p}.bulk.*.concentration", required=True),
                q(f"{p}.bulk.*.concentration.*", "concentration"),
                q(f"{p}.bulk.*.electric_potential", "electric_potential"),
                obj(f"{p}.prescribed_concentration"), obj(f"{p}.prescribed_concentration.*"),
                q(f"{p}.prescribed_concentration.*.*", "prescribed_concentration"),
                obj(f"{p}.inward_species_flux"), obj(f"{p}.inward_species_flux.*"),
                q(f"{p}.inward_species_flux.*.*", "inward_species_flux"),
                obj(f"{p}.initial_concentration"), q(f"{p}.initial_concentration.*", "initial_concentration"),
                obj(f"{p}.porous_media"), obj(pm),
                d(f"{pm}.porosity", "porosity", default=1,
                  default_reason="the engine's default: the electrolyte fills the region (no storage reduction)"),
                d(f"{pm}.effective_transport_factor", "effective_transport_factor", default=1,
                  default_reason="the engine's default: transport is not reduced in the region")]
    else:
        out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT",
                 "message": (f"porous_media scales species transport; {SECONDARY} has none (give the region's "
                             "effective conductivity in its material)") if key == "porous_media" else
                 f"{key} is an {TERTIARY} key; {SECONDARY} has uniform concentrations"}
                for key in TERTIARY_KEYS]
    out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": message}
            for key, message in _REFUSED.items()]
    return out


def electrochemistry_slots():
    """The physics slots of both types (``simcase.slots``), data only."""
    out = _type_slots(SECONDARY) + _type_slots(TERTIARY)
    out += [{"pattern": "materials.*", "kind": "override", "reads": {t: ["electrical_conductivity"] for t in TYPES}}]
    return tuple(out + common.common_slots("electrochemistry documents", False))


def _refuse_03(tree):
    """An electrochemistry document has a version 1 block with one ``2d`` component."""
    message = (f"{NAME} take a version 1 geometry block with exactly one component, of dimension 2d (planar; the "
               "engine has no axisymmetric form)")
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", message)
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "2d":
        return (f"geometry.components.{cname}.dimension", message)
    # one reaction per electrode: a list where a reaction object belongs is refused by name, before the slots
    physics = tree.get("physics") if isinstance(tree.get("physics"), dict) else {}
    for pname, entry in physics.items():
        if not isinstance(entry, dict) or entry.get("type") not in TYPES:
            continue
        for tag, rx in (entry.get("electrodes") or {}).items() if isinstance(entry.get("electrodes"), dict) else ():
            if isinstance(rx, list):
                return (f"physics.{pname}.electrodes.{tag}", f"physics.{pname}.electrodes.{tag}: {ONE_REACTION}")
        porous = entry.get("porous_electrodes")
        for region, pe in (porous.items() if isinstance(porous, dict) else ()):
            if isinstance(pe, dict) and isinstance(pe.get("reaction"), list):
                at = f"physics.{pname}.porous_electrodes.{region}.reaction"
                return (at, f"{at}: {ONE_REACTION}")
    return None


# ----------------------------------------------------------------------------- validation

def _transport(p):
    return p.get("transport")


def _species_order(p):
    """The species names in the engine's order: as written, with the eliminated species moved last."""
    names = list(p.get("species") or {})
    out = p.get("eliminated_species")
    if _transport(p) == "nernst-planck" and out in names:
        names.remove(out)
        names.append(out)
    return names


def _charge(value, at):
    """A charge number as an int (the engine takes an int)."""
    v = float(value)
    if not math.isfinite(v) or v != round(v):
        _refuse(f"{at}: a charge number is an integer (got {value})", at, "E-DOMAIN")
    return int(round(v))


def validate(doc) -> None:
    from .geometry import dropped_features
    from .thermal_regions import handoff_03, mesh_controls_03, region_mesh_settings_03
    if doc.si is None:
        _refuse(f'{NAME} read format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    name, p, path = common.entry(doc)
    type_name = p["type"]
    if not doc.is_version_1:
        _refuse(f"{NAME} take a version 1 geometry block with exactly one component, of dimension 2d (planar; the "
                "engine has no axisymmetric form)", "geometry")
    comp = doc.component
    where = f"geometry.components.{comp.name}"
    region_mesh_settings_03(doc, f"a {type_name} document")
    h = handoff_03(doc)
    if h.background.get("material") is None:
        _refuse(f"{where}.background.material: {type_name} needs a background material (the electrolyte); a hole "
                "is a void feature", f"{where}.background.material", "E-KEY-MISSING")
    dropped = dropped_features(h)
    if dropped:
        _refuse(" ".join(dropped) + f" A {type_name} document refuses a feature that contributes nothing.",
                f"{where}.features")
    mesh_controls_03(doc, h)
    regions = {"background"} | {r["name"] for r in h.regions() if r["material"] is not None}
    _check_study(doc, type_name)
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {NAME} are headless; set results.plots to false", "results.plots")
    tertiary = type_name == TERTIARY
    transport = _transport(p) if tertiary else None
    if tertiary:
        _check_species(p, path, transport)
    reads_conductivity = not tertiary or transport == "supporting-electrolyte"
    _check_materials(doc, h, where, reads_conductivity, name)
    _check_boundaries(doc, h, p, path, name, tertiary, transport)
    _check_regions(p, path, regions, tertiary)
    species = _species_order(p) if tertiary else []
    for tag, rx in (p.get("electrodes") or {}).items():
        _check_reaction(rx, f"{path}.electrodes.{tag}", p, species, transport)
    for region, pe in (p.get("porous_electrodes") or {}).items():
        _check_reaction(pe["reaction"], f"{path}.porous_electrodes.{region}.reaction", p, species, transport)
    if tertiary:
        _check_tertiary_values(doc, p, path, species, transport)
        for at, rx in _reactions(p, path):
            _note_reaction(doc, name, rx, at, transport, p)


def _check_study(doc, type_name):
    from .transient_thermal_contract import study_times_03
    study = doc.si["study"]
    if type_name == SECONDARY and study != {"type": "single"}:
        _refuse(f'study: {SECONDARY} supports only {{"type": "single"}}; the Ohmic potential has no time '
                "dependence", "study.type")
    if type_name == TERTIARY:
        if study.get("type") == "transient":
            study_times_03(doc)
        elif study != {"type": "single"}:
            _refuse(f'study: {TERTIARY} takes {{"type": "single"}} (steady) or {{"type": "transient", "time": '
                    '...}}', "study.type")


def _check_species(p, path, transport):
    species = p.get("species") or {}
    if not species:
        _refuse(f"{path}.species: give at least one species", f"{path}.species", "E-KEY-MISSING")
    for nm, sp in species.items():
        _charge(sp["charge_number"], f"{path}.species.{nm}.charge_number")
    out = p.get("eliminated_species")
    if transport == "nernst-planck":
        if out is None:
            _refuse('transport "nernst-planck" eliminates one species by electroneutrality; name it in '
                    "eliminated_species", f"{path}.eliminated_species", "E-KEY-MISSING")
        if out not in species:
            _refuse(f"{path}.eliminated_species: {out!r} is not a name of species (its names: {sorted(species)})",
                    f"{path}.eliminated_species")
        if _charge(species[out]["charge_number"], f"{path}.species.{out}.charge_number") == 0:
            _refuse(f"{path}.eliminated_species: the eliminated species must be charged (electroneutrality solves "
                    "for it)", f"{path}.eliminated_species")
    elif out is not None:
        _refuse(f'{path}.eliminated_species: eliminated_species is taken only with transport "nernst-planck"',
                f"{path}.eliminated_species")


def _check_materials(doc, h, where, reads_conductivity, name):
    from physmat.units import Diagnostic
    materials = doc.si.get("materials") or {}
    used = [h.background.get("material")] + [r["material"] for r in h.regions()]
    for mname in dict.fromkeys(m for m in used if m is not None):
        if mname not in materials:
            _refuse(f"{where}: material {mname!r} is not a name of materials (physmat's library has no electrolyte "
                    "records; write a local record)", "materials", "E-MATERIAL-UNKNOWN")
        at = f"materials.{mname}.electrical_conductivity"
        record = materials[mname]
        if reads_conductivity:
            if isinstance(record.get("electrical_conductivity"), dict):
                _refuse(f"{at}: {NAME} take one constant conductivity per material (a model or table is not taken)",
                        at, "E-VALUE-FORM")
            if "electrical_conductivity" not in record:
                _refuse(f"{at}: the electrolyte's electrical_conductivity is required (the Ohmic potential solves "
                        "with it)", at, "E-PROPERTY-MISSING")
            if not float(record["electrical_conductivity"]) > 0:
                _refuse(f"{at}: must be > 0 (got {record['electrical_conductivity']})", at, "E-DOMAIN")
        elif "electrical_conductivity" in record:
            found = Diagnostic("I-UNUSED-PROPERTY", at, 'with transport "nernst-planck" the conductivity follows from '
                               "the concentrations; electrical_conductivity is checked and not used")
            if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
                doc.diagnostics.append(found)


def _check_boundaries(doc, h, p, path, name, tertiary, transport):
    from physmat.units import Diagnostic
    from .thermal_regions import boundary_names, exterior_sides
    allowed, _axis = common.boundary_choices(h)
    interior = common.interior_selections(h)
    owner = {}
    for key in BOUNDARY_MAPS:
        for tag in (p.get(key) or {}):
            at = f"{path}.{key}.{tag}"
            common.check_boundary_name(tag, at, allowed, None, what=key, interior=interior)
            if tag in owner:
                _refuse(f"{at}: boundary {tag!r} is named in both {owner[tag]} and {key}; a boundary takes one "
                        "condition", at)
            owner[tag] = key
            if tertiary and transport == "nernst-planck" and key in SUPPORTING_ONLY:
                _refuse(f'{path}.{key}: {key} is taken only with transport "supporting-electrolyte" (the engine\'s '
                        "Ohmic and diffusion-only mode)", f"{path}.{key}")
    bulk_potential = any(isinstance(b, dict) and b.get("electric_potential") is not None
                         for b in (p.get("bulk") or {}).values())
    if not any(p.get(k) for k in ("electrodes", "prescribed_electric_potential", "inward_current_density",
                                  "prescribed_electrode_potential")) and not p.get("porous_electrodes") \
            and not bulk_potential:
        _refuse(f"{path}: name at least one electrode condition; without one no current flows and the potential is "
                "not fixed", f"{path}.electrodes", "E-KEY-MISSING")
    voids = any(r["material"] is None for r in h.regions())
    tags = sorted(t for t in boundary_names(h)[0] if t != "outer" or voids)
    curves, named = _named_curves(h, owner)
    for side in [*exterior_sides(h)[1], *tags]:
        if side in owner:
            continue
        mine = curves(side)
        if mine and mine <= named:          # every curve of it is under a named selection: it has its conditions
            continue
        part = bool(mine & named)
        where = f"physics.{name}.electrodes.{side}"
        found = Diagnostic("I-DEFAULT-BOUNDARY", where,
                           (f"part of boundary {side!r} has no condition: that part is insulated" if part else
                            f"boundary {side!r} has no condition: it is insulated") +
                           " (no current and no species flux); name it in a boundary map to give it one")
        if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
            doc.diagnostics.append(found)


def _named_curves(h, owner):
    """``(curves_of, named)``: the exterior curves of a side or tag, and those under a boundary the maps name (a side,
    a tag or a boundary selection). A document without a version 1 complex has no curves to compare (every side is
    then judged by its name, as before)."""
    if not getattr(h, "is_version_1", False):
        return (lambda side: set()), set()
    rc = h.complex()
    exterior = set(rc.exterior_curves())
    by_tag = {}
    for i in exterior:
        by_tag.setdefault(rc.curves[i].tag, set()).add(i)
    named = set()
    for tag in owner:
        chosen = rc.selections.get(tag)
        if chosen is not None and chosen[0] == "boundary":
            named |= set(chosen[1]) & exterior
        else:
            named |= by_tag.get(tag, set())
    return (lambda side: by_tag.get(side, set())), named


def _check_regions(p, path, regions, tertiary):
    seen = {}
    for key in ("porous_electrodes", "porous_media"):
        for region in (p.get(key) or {}):
            at = f"{path}.{key}.{region}"
            if region not in regions:
                _refuse(f"{at}: {region!r} is not a material region of the component (its regions: "
                        f"{sorted(regions)})", at, "E-SELECTION-UNKNOWN")
            if region in seen:
                _refuse(f"{at}: region {region!r} is named in both {seen[region]} and {key}; a region is one kind of "
                        "porous region", at)
            seen[region] = key


def _check_reaction(rx, at, p, species, transport):
    if isinstance(rx, list):
        _refuse(f"{at}: {ONE_REACTION}", at)
    if rx["kinetics"] == "linear" and (rx.get("anodic_orders") or rx.get("cathodic_orders")):
        _refuse(f"{at}: linear kinetics take no reaction orders", at)
    for key in ("stoichiometry", "anodic_orders", "cathodic_orders", "reference_concentration"):
        for nm in (rx.get(key) or {}):
            if nm not in species:
                _refuse(f"{at}.{key}.{nm}: {nm!r} is not a name of species", f"{at}.{key}.{nm}",
                        "E-SELECTION-UNKNOWN")
    for nm in set(rx.get("anodic_orders") or {}) | set(rx.get("cathodic_orders") or {}):
        if nm not in (rx.get("reference_concentration") or {}):
            _refuse(f"{at}.reference_concentration: give {nm!r}, which has a reaction order", f"{at}."
                    "reference_concentration", "E-KEY-MISSING")
    if transport == "nernst-planck":
        z = {nm: _charge(sp["charge_number"], "") for nm, sp in p["species"].items()}
        n = int(rx.get("electrons", 1))
        balance = sum(z[nm] * float(nu) for nm, nu in (rx.get("stoichiometry") or {}).items())
        if abs(balance - n) > 1e-12 * max(1, n):
            _refuse(f"{at}.stoichiometry: sum z_j nu_j = {balance:g} must equal electrons = {n} (charge is "
                    "conserved by the reaction)", f"{at}.stoichiometry")


def _reactions(p, path):
    """``(path, reaction)`` of every electrode and porous electrode reaction, in the document's order."""
    out = [(f"{path}.electrodes.{tag}", rx) for tag, rx in (p.get("electrodes") or {}).items()]
    out += [(f"{path}.porous_electrodes.{region}.reaction", pe["reaction"])
            for region, pe in (p.get("porous_electrodes") or {}).items()]
    return out


#: the sign convention of ``stoichiometry``, in the words of the warnings that refer to it
SIGN_CONVENTION = ("nu is the moles of the species produced per n electrons of the anodic (oxidation) reaction: a "
                   "species that the cathodic reaction consumes (Cu in Cu2+ + 2e -> Cu) has nu = +1, and one that it "
                   "produces has a negative nu")


def _note(doc, entry, code, at, words):
    """A document warning at ``at``, once, acknowledged when the physics block's ``accept`` names its code."""
    from physmat.units import Diagnostic
    from .diagnostics import acknowledge
    found = Diagnostic(code, at, words)
    reason = ((doc.data.get("physics") or {}).get(entry, {}).get("accept") or {}).get(code)
    if reason is not None:
        found = acknowledge(found, reason)
    if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
        doc.diagnostics.append(found)


def _note_reaction(doc, entry, rx, at, transport, p=None):
    """The warnings of a tertiary reaction that runs but is probably not the one meant: it names no species (it moves
    nothing: W-REACTION-NO-SPECIES), its current depends on no concentration (no reaction order, or linear kinetics:
    W-REACTION-CONCENTRATION-INDEPENDENT), or, in the supporting-electrolyte mode, a species' stoichiometric sign is
    the opposite of its order's (W-STOICHIOMETRY-SIGN), or sum z nu over the listed species is not the electron number
    (W-ELECTRONS-MISMATCH: a forgotten or doubled n, or nu). Nernst-Planck already refuses both for charged species
    through sum z nu = n. Signs are checked only for species with an order, and through sum z nu for charged ones."""
    nu = {nm: float(v) for nm, v in (rx.get("stoichiometry") or {}).items()}
    anodic = {nm: float(v) for nm, v in (rx.get("anodic_orders") or {}).items()}
    cathodic = {nm: float(v) for nm, v in (rx.get("cathodic_orders") or {}).items()}
    if not any(nu.values()):
        _note(doc, entry, "W-REACTION-NO-SPECIES", at,
              f"{at}: the reaction names no species in stoichiometry (or every nu is 0), so its current moves no "
              "species: no concentration changes at the electrode and the current never reaches a limit; give "
              f"stoichiometry ({SIGN_CONVENTION})")
    if rx.get("kinetics") == "linear":
        _note(doc, entry, "W-REACTION-CONCENTRATION-INDEPENDENT", at,
              f"{at}: linear kinetics take no reaction orders, so the current depends on no concentration (it does "
              "not fall as the reacting species is depleted); use butler-volmer kinetics with anodic_orders or "
              "cathodic_orders for a current limited by transport")
    elif not any(anodic.values()) and not any(cathodic.values()):
        _note(doc, entry, "W-REACTION-CONCENTRATION-INDEPENDENT", at,
              f"{at}: the reaction has no anodic_orders or cathodic_orders, so its current depends on no "
              "concentration (it does not fall as the reacting species is depleted, and no limiting current "
              "exists); give the order of each reacting species, with its reference_concentration")
    if transport != "supporting-electrolyte" or not any(nu.values()):
        return
    species = (p or {}).get("species") or {}
    if all(nm in species for nm in nu):
        balance = sum(_charge(species[nm]["charge_number"], "") * v for nm, v in nu.items())
        n = int(rx.get("electrons", 1))
        defaulted = any(d["path"] == f"{at}.electrons" for d in doc.defaults_applied)
        if abs(balance - n) > 1e-12 * max(1, n):
            _note(doc, entry, "W-ELECTRONS-MISMATCH", at,
                  f"{at}: sum z nu over the listed species is {balance:g}, but electrons = {n}"
                  + (" (the default: electrons is not given)" if defaulted else "") + ": the current per mole "
                  f"reacted is {n / balance:.3g} times the balanced one if the electron number is wrong, or the species "
                  "move at the wrong rate if a stoichiometric number is; give electrons = sum z nu (Cu2+ + 2e -> Cu: "
                  "electrons 2, nu +1). A reaction whose other ions are not listed as species is the honest "
                  'exception: then acknowledge this with "accept"' if balance else
                  f"{at}: the listed species carry no charge (sum z nu = 0), but electrons = {n}; give the charged "
                  'species of the reaction, or, if they are not listed on purpose, acknowledge this with "accept"')
    wrong = []
    for nm in sorted(set(cathodic) | set(anodic)):
        v = nu.get(nm, 0.0)
        if cathodic.get(nm, 0.0) > 0 and not v > 0:
            wrong.append(f"{nm} has cathodic order {cathodic[nm]:g} and nu = {v:g} (a reactant of the cathodic "
                         "reaction has nu > 0)")
        if anodic.get(nm, 0.0) > 0 and not v < 0:
            wrong.append(f"{nm} has anodic order {anodic[nm]:g} and nu = {v:g} (a reactant of the anodic reaction "
                         "has nu < 0)")
    if wrong:
        _note(doc, entry, "W-STOICHIOMETRY-SIGN", at,
              f"{at}: " + "; ".join(wrong) + f". {SIGN_CONVENTION}. With the opposite sign a cathode makes the "
              "species it consumes, the concentration rises instead of falling and the current is too large. A "
              "product that speeds up its own reaction has these signs on purpose: then acknowledge this with "
              '"accept"')


def _check_tertiary_values(doc, p, path, species, transport):
    transient = doc.si["study"].get("type") == "transient"
    bulk = p.get("bulk") or {}
    if not transient and not bulk:
        _refuse(f"{path}.bulk: a steady tertiary run needs at least one bulk boundary: a closed cell has no steady "
                "solution; add bulk or run a transient study", f"{path}.bulk")
    z = {nm: _charge(sp["charge_number"], "") for nm, sp in p["species"].items()}
    for tag, b in bulk.items():
        at = f"{path}.bulk.{tag}.concentration"
        conc = b["concentration"]
        if set(conc) != set(species):
            _refuse(f"{at}: give every species' concentration (missing {sorted(set(species) - set(conc))}, unknown "
                    f"{sorted(set(conc) - set(species))})", at, "E-KEY-MISSING")
        if transport == "nernst-planck":
            q = sum(z[nm] * float(conc[nm]) for nm in species)
            ref = sum(abs(z[nm]) * abs(float(conc[nm])) for nm in species)
            if abs(q) > 1e-12 * max(ref, 1e-300):
                _refuse(f"{at}: the bulk is not electroneutral (|sum z c| = {abs(q):g} mol/m^3); with "
                        'transport "nernst-planck" it must hold to 1e-12', at)
    for key in ("prescribed_concentration", "inward_species_flux"):
        for tag, per in (p.get(key) or {}).items():
            for nm in per:
                if nm not in species:
                    _refuse(f"{path}.{key}.{tag}.{nm}: {nm!r} is not a name of species",
                            f"{path}.{key}.{tag}.{nm}", "E-SELECTION-UNKNOWN")
    initial = p.get("initial_concentration") or {}
    for nm in initial:
        if nm not in species:
            _refuse(f"{path}.initial_concentration.{nm}: {nm!r} is not a name of species",
                    f"{path}.initial_concentration.{nm}", "E-SELECTION-UNKNOWN")
    if transient and set(initial) != set(species):
        _refuse(f"{path}.initial_concentration: a transient run needs initial_concentration for every species (the "
                "engine's default would depend on boundary order)", f"{path}.initial_concentration", "E-KEY-MISSING")
    if transient and transport == "nernst-planck":
        q = sum(z[nm] * float(initial[nm]) for nm in species)
        ref = sum(abs(z[nm]) * abs(float(initial[nm])) for nm in species)
        if abs(q) > 1e-12 * max(ref, 1e-300):
            _refuse(f"{path}.initial_concentration: the initial state is not electroneutral (|sum z c| = {abs(q):g} "
                    'mol/m^3); with transport "nernst-planck" it must hold to 1e-12',
                    f"{path}.initial_concentration")


# ----------------------------------------------------------------------------- solving

def _reaction(rx, *, on_boundary):
    from galerkin.electrochemistry import ElectrodeReaction
    kw = {"exchange_current_density": float(rx["exchange_current_density"]),
          "anodic_transfer_coefficient": float(rx["anodic_transfer_coefficient"]),
          "cathodic_transfer_coefficient": float(rx["cathodic_transfer_coefficient"]),
          "equilibrium_potential": float(rx["equilibrium_potential"]), "kinetics": rx["kinetics"]}
    if on_boundary:
        kw["electrode_potential"] = float(rx["electrode_potential"])
    if "electrons" in rx:
        kw["electrons"] = int(rx["electrons"])
        kw["stoichiometry"] = {nm: float(v) for nm, v in (rx.get("stoichiometry") or {}).items()}
        kw["anodic_orders"] = {nm: float(v) for nm, v in (rx.get("anodic_orders") or {}).items()}
        kw["cathodic_orders"] = {nm: float(v) for nm, v in (rx.get("cathodic_orders") or {}).items()}
        kw["reference_concentration"] = {nm: float(v) for nm, v in
                                          (rx.get("reference_concentration") or {}).items()}
    return ElectrodeReaction(**kw)


def solver_arguments(doc, mesh, region_materials):
    """``(solve function name, keyword arguments)`` of a validated document on its mesh: the engine call this
    document makes, argument by argument."""
    from galerkin.electrochemistry import ElectrolyteBulk, PorousElectrode, PorousMedium, Species
    _name, p, _path = common.entry(doc)
    tertiary = p["type"] == TERTIARY
    transport = _transport(p) if tertiary else None
    kw = {"temperature": float(p["temperature"])}
    if not tertiary or transport == "supporting-electrolyte":
        kw["electrical_conductivity"] = {r: float(common.material_value(doc, m, "electrical_conductivity", None))
                                         for r, m in region_materials.items()}
    if p.get("electrodes"):
        kw["electrodes"] = {tag: _reaction(rx, on_boundary=True) for tag, rx in p["electrodes"].items()}
    for key in ("prescribed_electric_potential", "inward_current_density", "prescribed_electrode_potential"):
        if p.get(key):
            kw[key] = {tag: float(v) for tag, v in p[key].items()}
    porous = {}
    for region, pe in (p.get("porous_electrodes") or {}).items():
        porous[region] = PorousElectrode(specific_interfacial_area=float(pe["specific_interfacial_area"]),
                                         electrical_conductivity=float(pe["electrical_conductivity"]),
                                         reaction=_reaction(pe["reaction"], on_boundary=False),
                                         porosity=float(pe["porosity"]),
                                         effective_transport_factor=float(pe["effective_transport_factor"]))
    for region, pm in (p.get("porous_media") or {}).items():
        porous[region] = PorousMedium(porosity=float(pm["porosity"]),
                                      effective_transport_factor=float(pm["effective_transport_factor"]))
    if porous:
        kw["porous_regions"] = porous
    if not tertiary:
        return "solve_secondary_current_distribution", kw
    sp = p["species"]
    kw["species"] = tuple(Species(name=nm, charge_number=_charge(sp[nm]["charge_number"], ""),
                                  diffusion_coefficient=float(sp[nm]["diffusion_coefficient"]))
                          for nm in _species_order(p))
    kw["transport"] = transport
    kw["bulk"] = {tag: ElectrolyteBulk(concentration={nm: float(c) for nm, c in b["concentration"].items()},
                                       electric_potential=None if b.get("electric_potential") is None
                                       else float(b["electric_potential"]))
                  for tag, b in (p.get("bulk") or {}).items()}
    for key in ("prescribed_concentration", "inward_species_flux"):
        if p.get(key):
            kw[key] = {tag: {nm: float(v) for nm, v in per.items()} for tag, per in p[key].items()}
    if p.get("initial_concentration"):
        kw["initial_concentration"] = {nm: float(v) for nm, v in p["initial_concentration"].items()}
    if doc.si["study"].get("type") == "transient":
        kw["time"] = np.asarray(doc.si["study"]["time"], dtype=float)
    return "solve_tertiary_current_distribution", kw


def _refuse_after_meshing(doc, mesh):
    _name, p, path = common.entry(doc)
    for key in BOUNDARY_MAPS:
        for tag in (p.get(key) or {}):
            at = f"{path}.{key}.{tag}"
            if tag not in mesh.boundary_edges:
                _refuse(f"{at}: no mesh edge lies on {tag!r} (a side that borders a void only, or a selection without "
                        "mesh edges)", at, "E-SELECTION-UNKNOWN")
    _refuse_electrodes_on_held_edges(mesh, p, path)


def _refuse_electrodes_on_held_edges(mesh, p, path):
    """An electrode under one name on mesh edges where another name holds the concentration of a species its reaction makes or uses
    (``bulk`` holds every species, ``prescribed_concentration`` those it lists): that species would be dropped there. Under one name
    ``_check_boundaries`` refuses the pair. The other pairs under two names all act, as a current and the flux of a species it uses do. A
    ``bulk`` that holds the potential too drops the whole reaction, and is left to the engine, whose words say so."""
    from ._shared_boundaries import edge_keys
    electrodes = {tag: (edge_keys(mesh.boundary_edges[tag]), {nm for nm, nu in (rx.get("stoichiometry") or {}).items() if float(nu) != 0})
                  for tag, rx in (p.get("electrodes") or {}).items()}
    for key in ("bulk", "prescribed_concentration"):
        for tag, given in (p.get(key) or {}).items():
            if key == "bulk" and given.get("electric_potential") is not None:
                continue
            for electrode, (edges, reacting) in electrodes.items():
                lost = "" if key == "bulk" else ", ".join(map(repr, sorted(reacting & set(given))))
                shared = len(edges & edge_keys(mesh.boundary_edges[tag]))
                if shared and (key == "bulk" or lost):
                    at = f"{path}.{key}.{tag}"
                    held = f"the concentration of {lost}" if lost else "every concentration"
                    _refuse(f"{at}: boundary {tag!r} shares {shared} mesh edge{'s' * (shared > 1)} with {electrode!r}, which is named in electrodes; "
                            f"{held} is held there, so what the reaction makes or uses would have no effect. A boundary takes one "
                            f"condition: take the shared edges out of {tag!r} or {electrode!r}", at)


def _next_step(_kwargs=None) -> str:
    """The next step of a stop refusal. A far start is no longer one: a steady solve starts each porous solid at its
    collector's potential (or U), and a transient run's first step is solved from there when it stops from 0 V."""
    return ("Next step: run it with the electrode potentials nearer equilibrium (or smaller exchange current "
            "densities), where the Butler-Volmer kinetics are less steep, and approach the wanted value over "
            "several runs")


#: an electrode is unresolved at study time t when its cells are larger than LAYER_RESOLUTION sqrt(D_min t)
#: (registered; calibrated on development cases) and a species of its reaction has changed there by more than
#: LAYER_DEPLETION of its largest initial concentration (W-LAYER-UNRESOLVED)
LAYER_RESOLUTION = 1.0
LAYER_DEPLETION = 0.03
#: the judged steps above the step-error threshold that W-STEP-ERROR-ESTIMATE names by time
STEPS_NAMED = 10
#: the words of a refusal whose first step stopped twice: from the initial state, and from the steady start
RESTARTED = ("The first step stopped from the initial state (each porous solid at 0 V{first}) and again from the "
             "zero-overpotential start (each porous solid at its collector's potential, or else U plus the "
             "electrolyte's start). ")
#: the words of a refusal whose restarted first step reached a clearly negative concentration
RESTARTED_NEGATIVE = ("The first step stopped from the initial state (each porous solid at 0 V{first}); from the "
                      "zero-overpotential start it converged to a clearly negative concentration, which is refused. ")
#: the words of a refusal whose restarted first step disagreed with the same interval in two half steps
RESTARTED_HALVES = ("The first step stopped from the initial state (each porous solid at 0 V{first}); from the "
                    "zero-overpotential start it converged to a state that the same interval in two half steps does "
                    "not reproduce (the step is too coarse, or has more than one solution), which is refused. ")
#: the next step of a step that does not resolve the current (a small first step alone does not help: the next step
#: is not judged smaller by it)
SMALLER_STEPS = ("Next step: take smaller steps throughout the study, or refine the steps where the current changes (a "
                 "small first step alone does not help when the next step is long)")
#: the next step of each reason the engine gives for a stop
#: the next step of a restarted first step at a clearly negative concentration: a second solution of the step, or a
#: reaction whose stoichiometric sign makes it consume a species it should produce
NEGATIVE_STEPS = ("Next step: check the sign of each stoichiometric number (nu is the moles produced per n electrons "
                  "of anodic reaction; a reaction of the opposite sign consumes a species it should produce); if the "
                  "signs are right, take smaller steps throughout the study, or refine the steps where the current "
                  "changes (a small first step alone does not help when the next step is long)")
NEXT_STEPS = {
    "negative-concentration": NEGATIVE_STEPS,
    "step-halving": SMALLER_STEPS,
    "rounding": ("Next step: measure the potentials from a nearby level (an equilibrium potential and its collector "
                 "lowered together), or ask for a larger current"),
}


def _advice(exc, _kwargs=None):
    """The next step of a stop refusal, after the words of the restart when the first step was restarted."""
    reason = getattr(exc, "reason", None)
    step = NEXT_STEPS.get(reason) or _next_step()
    if not getattr(exc, "first_step_restarted", False):
        return step
    first = getattr(exc, "first_attempt", "")
    words = {"negative-concentration": RESTARTED_NEGATIVE, "step-halving": RESTARTED_HALVES}.get(reason, RESTARTED)
    return words.format(first=f": {first}" if first else "") + step


def _stopped(doc, path, exc, kwargs=None):
    """``E-SOLVE-STOPPED``: the engine's Newton did not converge; its words are kept. The engine does not name the
    step of a transient run that failed, so neither does the refusal. A porous electrode whose start overpotential is
    large is named, with the shift that keeps the solution and starts near it."""
    times = doc.si["study"].get("time") if isinstance(doc.si["study"], dict) else None
    when = (" at one of the study times (the engine does not say which)" if times is not None else "")
    _refuse(f"{path}: the solve did not converge{when}; no result is returned. The engine: {exc}. "
            f"{_advice(exc, kwargs)}", path, "E-SOLVE-STOPPED")


def _singular(doc, path, exc, kwargs):
    """``E-SOLVE-STOPPED``: the factorisation of the Newton matrix (scipy's splu) found it exactly singular, which the
    engine raises as a bare RuntimeError; seen at a start far from the solution (an equilibrium potential of 3 V or
    more), where the same document from a nearer start converges."""
    times = doc.si["study"].get("time") if isinstance(doc.si["study"], dict) else None
    when = (" at one of the study times (the engine does not say which)" if times is not None else "")
    _refuse(f"{path}: the solve stopped{when}: the Newton matrix is singular to the factorisation ({exc}); no result "
            f"is returned. {_advice(exc, kwargs)}", path, "E-SOLVE-STOPPED")


def _potentials(kwargs):
    """``{map: {boundary: V}}``: the electrolyte potentials (``prescribed_electric_potential`` and ``bulk``) and the
    solid's (``prescribed_electrode_potential``), in the order the engine sets them."""
    bulk = {tag: b.electric_potential for tag, b in (kwargs.get("bulk") or {}).items()
            if b.electric_potential is not None}
    return {"electrolyte": {**{t: ("bulk", v) for t, v in bulk.items()},
                            **{t: ("prescribed_electric_potential", v)
                               for t, v in (kwargs.get("prescribed_electric_potential") or {}).items()}},
            "electrode": {t: ("prescribed_electrode_potential", v)
                          for t, v in (kwargs.get("prescribed_electrode_potential") or {}).items()}}


def corner_nodes(mesh, kwargs) -> dict:
    """``{field: {boundary: {boundary whose value it holds: nodes}}}`` of the nodes that two boundaries fix at different
    values, ``concentration`` with a level per species first. The engine sets ``bulk``, then ``prescribed_concentration``,
    then the potentials, each in the order written, and the last one set keeps the node."""
    given = {(field,): [(t, v) for t, (_key, v) in tags.items()] for field, tags in
             zip(("electric_potential", "electrode_potential"), _potentials(kwargs).values(), strict=True)}
    for sp in kwargs.get("species") or ():
        given["concentration", sp.name] = [
            *((t, b.concentration[sp.name]) for t, b in (kwargs.get("bulk") or {}).items()),
            *((t, per[sp.name]) for t, per in (kwargs.get("prescribed_concentration") or {}).items() if sp.name in per)]
    out = {}
    for field, tags in given.items():
        held = {}                                                   # node -> [(boundary, value)] as set
        for tag, value in tags:
            for node in np.unique(np.asarray(mesh.boundary_edges[tag], dtype=int)).tolist():
                held.setdefault(node, []).append((tag, value))
        counts = {}
        for values in held.values():
            keeper, kept = values[-1]
            for tag, value in values[:-1]:
                if value != kept:
                    of = counts.setdefault(tag, {})
                    of[keeper] = of.get(keeper, 0) + 1
        if counts:
            level = out if len(field) == 1 else out.setdefault(field[0], {})
            level[field[-1]] = counts
    return out


def _flag_potential_jump(doc, mesh, kwargs):
    """``W-POTENTIAL-JUMP`` where two boundaries fix one potential at different values and share a node."""
    path = common.entry(doc)[2]
    for given in _potentials(kwargs).values():
        volts = {tag: v for tag, (_key, v) in given.items()}
        held = {tag: (np.unique(np.asarray(mesh.boundary_edges[tag], dtype=int)).tolist(), v)
                for tag, v in volts.items()}
        for a, b in common.meeting_potentials(held):
            common.warn_potential_jump(doc, f"{path}.{given[b][0]}", [(a, b)], volts, "current",
                                       "the currents through them")


def _flag_concentration_jump(doc, mesh, kwargs):
    """``W-CONCENTRATION-JUMP`` where two boundaries (``bulk``, ``prescribed_concentration``) meet at different
    concentrations of a species."""
    path = common.entry(doc)[2]
    given = {}
    for key, tag, per in [*(("bulk", t, b.concentration) for t, b in (kwargs.get("bulk") or {}).items()),
                          *(("prescribed_concentration", t, per)
                            for t, per in (kwargs.get("prescribed_concentration") or {}).items())]:
        nodes = np.unique(np.asarray(mesh.boundary_edges[tag], dtype=int)).tolist()
        for nm, value in per.items():
            given.setdefault(nm, {})[tag] = (f"{path}.{key}.{tag}", nodes, value)
    common.warn_concentration_jump(doc, given, "the species rates through the two")


def electrochemistry2d_mesh(doc):
    """``(mesh, region_materials)`` of an electrochemistry document: the mesh ``run`` solves on (refused after meshing
    as ``run`` refuses)."""
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    mesh, region_materials, _seconds = common.mesh(doc)
    _refuse_after_meshing(doc, mesh)
    return mesh, region_materials


def solve_electrochemistry2d(doc, meshed, verbose=False):
    """Solve an electrochemistry document on ``meshed`` = ``electrochemistry2d_mesh(doc)``: what ``run`` returns on the
    same mesh (equal arrays and summary but for the timing)."""
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    mesh, region_materials = meshed
    return _finish(doc, mesh, region_materials, 0.0, verbose)


def run(doc, verbose=True):
    doc.validate()
    mesh, region_materials, mesh_seconds = common.mesh(doc)
    _refuse_after_meshing(doc, mesh)
    return _finish(doc, mesh, region_materials, mesh_seconds, verbose)


def _finish(doc, mesh, region_materials, mesh_seconds, verbose):
    import galerkin.electrochemistry as ec
    _name, _p, path = common.entry(doc)
    function, kwargs = solver_arguments(doc, mesh, region_materials)
    start = time.perf_counter()
    try:
        solved = getattr(ec, function)(mesh, **kwargs)
    except ValueError as exc:
        common.solver_refusal(exc, path)
    except ec.ElectrochemistryConvergenceError as exc:
        _stopped(doc, path, exc, kwargs)
    except RuntimeError as exc:
        if str(exc) != "Factor is exactly singular":
            raise
        _singular(doc, path, exc, kwargs)
    timings = {"mesh": mesh_seconds, "solve": time.perf_counter() - start}
    cls = Electrochemistry2DTransientRunResult if isinstance(solved, ec.TransientCurrentDistributionResult) \
        else Electrochemistry2DRunResult
    result = cls(doc, mesh, region_materials, function, kwargs, solved, timings, [])
    _flag_potential_jump(doc, mesh, kwargs)
    _flag_concentration_jump(doc, mesh, kwargs)
    result.flag_negative_concentration()
    result.flag_rounding()
    result.flag_halves()
    result.flag_step_estimate()
    result.flag_layer()
    result.flag_restart()
    _contact_currents.flag_electrochemistry(doc, result)
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


# ----------------------------------------------------------------------------- derived numbers

def overpotentials(kwargs, state, mesh) -> dict:
    """``{boundary or porous region: (N_k,) V}``: the activation overpotential eta at the nodes of each kinetic edge
    electrode (eta = V_e - phi - U) and of each porous electrode (eta = phi_1 - phi - U), the engine's definition at
    the reference concentrations."""
    phi = np.asarray(state.electric_potential, dtype=float)
    out = {}
    for tag, rx in (kwargs.get("electrodes") or {}).items():
        nodes = np.unique(np.asarray(mesh.boundary_edges[tag], dtype=int).ravel())
        out[tag] = rx.electrode_potential - phi[nodes] - (rx.equilibrium_potential or 0.0)
    solid = state.electrode_potential
    for region, pe in (kwargs.get("porous_regions") or {}).items():
        if not hasattr(pe, "reaction"):
            continue
        index = list(mesh.region_names).index(region)
        nodes = np.unique(np.asarray(mesh.triangles)[np.asarray(mesh.regions) == index].ravel())
        out[region] = np.asarray(solid, dtype=float)[nodes] - phi[nodes] - (pe.reaction.equilibrium_potential or 0.0)
    return out


def maximum_overpotential(kwargs, state, mesh) -> dict:
    """``{boundary or porous region: largest |eta| (V)}``."""
    return {k: float(np.max(np.abs(v))) for k, v in overpotentials(kwargs, state, mesh).items()}


def charge_balance(state) -> float:
    """|sum of the inward currents| / max |inward current| over the boundaries (0 with no current)."""
    currents = [float(v) for v in state.inward_current_per_depth.values()]
    scale = max((abs(c) for c in currents), default=0.0)
    return abs(math.fsum(currents)) / scale if scale > 0 else 0.0


def reaction_rates(kwargs, state) -> dict:
    """``{species: mol/(m s)}`` entering the electrolyte from the porous electrodes' reactions:
    nu ∫ a i_n / (n F) per region, summed."""
    out = {}
    for region, pe in (kwargs.get("porous_regions") or {}).items():
        if not hasattr(pe, "reaction"):
            continue
        rx = pe.reaction
        current = float(state.faradaic_current_per_depth[region])
        for nm, nu in rx.stoichiometry.items():
            out[nm] = out.get(nm, 0.0) + nu * current / (rx.electrons * FARADAY)
    return out


def _amount(mesh, kwargs, concentration):
    """∫ eps c over the domain (mol/m), P1 exactly: area x mean of the three nodes per triangle, eps per region."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    tri = np.asarray(mesh.triangles, dtype=int)
    a, b, c = nodes[tri[:, 0]], nodes[tri[:, 1]], nodes[tri[:, 2]]
    area = 0.5 * np.abs((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0]))
    eps = np.ones(len(tri))
    for region, pr in (kwargs.get("porous_regions") or {}).items():
        eps[np.asarray(mesh.regions) == list(mesh.region_names).index(region)] = pr.porosity
    return float(np.sum(eps * area * np.asarray(concentration, dtype=float)[tri].mean(axis=1)))


def species_balance(kwargs, state, mesh=None, previous=None, dt=None) -> dict:
    """``{species: relative imbalance}``. Steady: |sum of the species' inward rates + reaction rates| / the largest
    rate of any species in the run (an inert species has no rate scale of its own). A transient step:
    |∫eps c - ∫eps c_prev - dt (inward + reaction)| / ∫eps c."""
    rates = {}
    for per in state.inward_species_rate_per_depth.values():
        for nm, v in per.items():
            rates.setdefault(nm, []).append(float(v))
    for nm, v in reaction_rates(kwargs, state).items():
        rates.setdefault(nm, []).append(float(v))
    out = {}
    scale = max((abs(t) for terms in rates.values() for t in terms), default=0.0)
    for sp in kwargs["species"]:
        terms = rates.get(sp.name, [])
        if previous is None:
            out[sp.name] = abs(math.fsum(terms)) / scale if scale > 0 else 0.0
        else:
            now = _amount(mesh, kwargs, state.concentration[sp.name])
            before = _amount(mesh, kwargs, previous.concentration[sp.name])
            out[sp.name] = abs(now - before - dt * math.fsum(terms)) / abs(now) if now else 0.0
    return out


def reaction_summary(doc) -> dict:
    """``{boundary or porous region: {...}}`` of a tertiary document's reactions as the engine takes them: the
    electron number and whether it is the default (1), the stoichiometric numbers and the reaction orders."""
    _name, p, path = common.entry(doc)
    defaulted = {d["path"] for d in doc.defaults_applied}
    out = {}
    for at, rx in _reactions(p, path):
        key = at.split(".")[-2] if at.endswith(".reaction") else at.split(".")[-1]
        out[key] = {"electrons": int(rx.get("electrons", 1)), "electrons_defaulted": f"{at}.electrons" in defaulted,
                    **{k: {nm: float(v) for nm, v in (rx.get(k) or {}).items()}
                       for k in ("stoichiometry", "anodic_orders", "cathodic_orders")}}
    return out


def electrode_cells(kwargs, mesh) -> dict:
    """``{electrode: (h, D_min, nodes, species)}`` of each electrode whose reaction names a species: h the cell size
    normal to a boundary electrode (the largest height of its triangles over their edge on it; a porous electrode:
    the largest sqrt(2 area) of its triangles), D_min the smallest diffusion coefficient of the species its reaction
    names times the effective-transport factor beside it, and its nodes."""
    from galerkin.electrochemistry import PorousElectrode
    if "species" not in kwargs:
        return {}
    x = np.asarray(mesh.nodes, dtype=float)
    tris = np.asarray(mesh.triangles, dtype=int)
    regions = np.asarray(mesh.regions, dtype=int)
    names = list(mesh.region_names)
    porous = kwargs.get("porous_regions") or {}
    factor = np.array([float(getattr(porous.get(r), "effective_transport_factor", 1.0)) for r in names])[regions]
    d = {sp.name: float(sp.diffusion_coefficient) for sp in kwargs["species"]}
    a, b, c = x[tris[:, 0]], x[tris[:, 1]], x[tris[:, 2]]
    area = 0.5 * np.abs((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0]))

    def named(rx):
        return sorted({nm for nm, v in rx.stoichiometry.items() if v} | set(rx.anodic_orders) | set(rx.cathodic_orders))
    out = {}
    owner = {}
    for k, tri in enumerate(tris):
        for i in range(3):
            owner[tuple(sorted((int(tri[i]), int(tri[(i + 1) % 3]))))] = k
    for tag, rx in (kwargs.get("electrodes") or {}).items():
        species = named(rx)
        if not species or tag not in mesh.boundary_edges:
            continue
        edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
        cells = [owner[tuple(sorted((int(i), int(j))))] for i, j in edges]
        length = np.hypot(*(x[edges[:, 1]] - x[edges[:, 0]]).T)
        h = float(np.max(2.0 * area[cells] / length))
        out[tag] = (h, min(d[nm] for nm in species) * float(np.min(factor[cells])), np.unique(edges), species)
    for region, pe in porous.items():
        if not isinstance(pe, PorousElectrode) or region not in names:
            continue
        species = named(pe.reaction)
        cells = np.flatnonzero(regions == names.index(region))
        if not species or not len(cells):
            continue
        out[region] = (float(np.max(np.sqrt(2.0 * area[cells]))),
                       min(d[nm] for nm in species) * pe.effective_transport_factor, np.unique(tris[cells]), species)
    return out


def unresolved_times(kwargs, mesh, times, states, c=None) -> dict:
    """``{electrode: [(t, h / sqrt(D_min t)), ...]}``: the study times at which an electrode is unresolved (its cells
    larger than ``c`` sqrt(D_min t), t from the start, while a species of its reaction has changed at its nodes by
    more than LAYER_DEPLETION of that species' largest initial concentration)."""
    c = LAYER_RESOLUTION if c is None else c
    first = {nm: np.asarray(v, dtype=float) for nm, v in states[0].concentration.items()}
    out = {}
    for name, (h, d, nodes, species) in electrode_cells(kwargs, mesh).items():
        found = []
        for k in range(1, len(states)):
            t = float(times[k] - times[0])
            ratio = h / math.sqrt(d * t)
            change = max(float(np.max(np.abs(np.asarray(states[k].concentration[nm], dtype=float)[nodes]
                                              - first[nm][nodes]))) / max(float(np.max(np.abs(first[nm]))), 1e-300)
                         for nm in species)
            if ratio > c and change > LAYER_DEPLETION:
                found.append((t, ratio))
        if found:
            out[name] = found
    return out


def distribution(kwargs) -> str:
    """The distribution a run computes: primary, secondary or tertiary (with its transport)."""
    if "species" in kwargs:
        return f"tertiary ({kwargs['transport']})"
    kinetic = bool(kwargs.get("electrodes")) or any(hasattr(pr, "reaction") for pr in
                                                    (kwargs.get("porous_regions") or {}).values())
    return "secondary" if kinetic else "primary"


# ----------------------------------------------------------------------------- results

FIELD_UNITS = {"node_coordinates": "m", "electric_potential": "V", "electrode_potential": "V",
               "concentration": "mol/m^3", "inward_current_per_depth": "A/m", "inward_current": "A",
               "inward_species_rate_per_depth": "mol/(m s)", "inward_current_density": "A/m^2",
               "faradaic_current_per_depth": "A/m", "maximum_overpotential": "V", "time": "s"}


@dataclass
class Electrochemistry2DRunResult:
    """A steady electrochemistry result in SI. ``solved`` is galerkin's ``CurrentDistributionResult`` (planar: per
    metre of depth); the summary adds totals for the component's ``depth``. ``solver_arguments`` is the engine call,
    argument by argument."""
    doc: object
    mesh: object
    region_materials: dict
    function: str
    solver_arguments: dict
    solved: object
    timings: dict
    log: list
    diagnostics: list = field(default_factory=list)

    transient = False

    @property
    def type_name(self) -> str:
        return common.entry(self.doc)[1]["type"]

    @property
    def result_format(self) -> str:
        return RESULT_FORMATS[self.type_name]

    @property
    def field_layout(self) -> str:
        return FIELD_LAYOUTS[self.type_name]

    @property
    def units(self) -> dict:
        """The unit of each field and number of the result (canonical SI)."""
        return dict(FIELD_UNITS)

    @property
    def final(self):
        return self.solved

    @property
    def node_coordinates(self) -> np.ndarray:
        return np.asarray(self.mesh.nodes, dtype=float)

    @property
    def electric_potential(self) -> np.ndarray:
        return np.asarray(self.final.electric_potential)

    @property
    def electrode_potential(self):
        v = self.final.electrode_potential
        return None if v is None else np.asarray(v)

    @property
    def concentration(self) -> dict:
        return {nm: np.asarray(c) for nm, c in self.final.concentration.items()}

    @property
    def depth(self):
        from .thermal_regions import depth_03
        return depth_03(self.doc)

    def inward_current_per_depth(self, state=None) -> dict:
        return {t: float(v) for t, v in (state or self.final).inward_current_per_depth.items()}

    def maximum_overpotential(self, state=None) -> dict:
        return maximum_overpotential(self.solver_arguments, state or self.final, self.mesh)

    def charge_balance(self, state=None) -> float:
        return charge_balance(state or self.final)

    def species_balance(self) -> dict:
        if "species" not in self.solver_arguments:
            return {}
        return species_balance(self.solver_arguments, self.final)

    def flag_negative_concentration(self):
        """W-NEGATIVE-CONCENTRATION for each species that falls below zero. In a transient run whose step falls below
        the engine's NEGATIVE_STEP times the largest initial concentration, the advice adds smaller steps: the
        backward-Euler step may have several solutions."""
        import galerkin.electrochemistry as ec
        from physmat.units import Diagnostic
        states = self.solved.states if self.transient else (self.solved,)
        low = {}
        for state in states:
            for nm, c in state.concentration.items():
                low[nm] = min(low.get(nm, math.inf), float(np.min(c)))
        from .diagnostics import acknowledge
        largest = (max(float(np.max(np.abs(c))) for c in states[0].concentration.values())
                   if self.transient and states[0].concentration else math.inf)
        name = common.entry(self.doc)[0]
        reason = (self.doc.data["physics"][name].get("accept") or {}).get("W-NEGATIVE-CONCENTRATION")
        for nm, value in low.items():
            if value < 0:
                steps = ("; or the time step may have several solutions: take smaller steps"
                         if value < -ec.NEGATIVE_STEP * largest else "")
                found = Diagnostic("W-NEGATIVE-CONCENTRATION", f"physics.{name}.species.{nm}",
                                   f"the solved concentration of {nm!r} falls to {value:.6g} mol/m^3 (below zero). "
                                   "Possible causes: P1 transport without upwinding can undershoot: refine the mesh "
                                   "where the potential or the concentration changes fast; "
                                   f"{self._sign_cause()}{steps}")
                found = found if reason is None else acknowledge(found, reason)
                self.doc.diagnostics.append(found)
                self.diagnostics.append(found)

    def _sign_cause(self):
        """The words of the other cause of a negative concentration: a stoichiometric number of the opposite sign
        (the reaction consumes a species it should produce), naming W-STOICHIOMETRY-SIGN where it was raised."""
        signs = [d.path for d in self.doc.diagnostics if d.code == "W-STOICHIOMETRY-SIGN"]
        return ("a reaction's stoichiometric number may have the opposite sign, so that the reaction consumes a "
                "species it should produce: " + (f"W-STOICHIOMETRY-SIGN was raised at {', '.join(signs)}, check it "
                                                  if signs else "check the sign of each stoichiometric number ")
                + "(nu is the moles produced per n electrons of anodic reaction)")

    def flag_restart(self):
        """I-FIRST-STEP-RESTARTED when the engine solved the first time step from the steady start after it stopped
        from the initial state (the potentials are algebraic: where the step has a single solution the start does not
        choose it; a restart that reaches clearly negative concentrations is refused)."""
        from physmat.units import Diagnostic
        if not (self.transient and getattr(self.solved, "first_step_restarted", False)):
            return
        name = common.entry(self.doc)[0]
        why = getattr(self.solved, "first_attempt", "")
        found = Diagnostic("I-FIRST-STEP-RESTARTED", f"physics.{name}",
                           "the first time step stopped from the initial state (each porous solid at 0 V"
                           + (f"; {why}" if why else "") + ") and was solved from the zero-overpotential start (each "
                           "porous solid at its collector's potential, or else U plus the electrolyte's start); the "
                           "potentials are algebraic, so where the step has a single solution the start does not "
                           "choose it; a restart that reaches clearly negative concentrations is refused")
        self.doc.diagnostics.append(found)
        self.diagnostics.append(found)

    def flag_rounding(self):
        """W-ROUNDING-RESOLUTION for each engine warning that a current row's rounding floor is above WARN_EXCESS times
        its own scale (the buoyant kinds' code and words), at the porous electrodes or the physics entry."""
        from physmat.units import Diagnostic
        states = self.solved.states if self.transient else (self.solved,)
        name = common.entry(self.doc)[0]
        said = []
        for state in states:
            for text in getattr(state, "warnings", ()):
                if text.startswith("rounding limits the resolution") and text not in said:
                    said.append(text)
        for text in said:
            where = f"physics.{name}.porous_electrodes" if "solid (electrode) potential" in text else f"physics.{name}"
            found = Diagnostic("W-ROUNDING-RESOLUTION", where, text)
            self.doc.diagnostics.append(found)
            self.diagnostics.append(found)

    def flag_halves(self):
        """W-STEP-HALVES-DISAGREE for each electrode at which a judged step of the engine and the same interval in two
        half steps disagree (the step does not resolve the current), at the porous electrode named, else at the
        physics entry: one per path, with the first disagreeing step's words and the number of judged steps that
        disagree there. ``accept`` with the code acknowledges it."""
        import re
        from physmat.units import Diagnostic
        from .diagnostics import acknowledge
        if not self.transient:
            return
        name, entry, _path = common.entry(self.doc)
        porous = set(entry.get("porous_electrodes") or {})
        reason = (self.doc.data["physics"][name].get("accept") or {}).get("W-STEP-HALVES-DISAGREE")
        found = {}
        for state in self.solved.states[1:]:
            for text in getattr(state, "warnings", ()):
                if not (text.startswith("the step to t = ") and " and the same interval in two half steps " in text):
                    continue
                at = re.search(r" disagree at '([^']+)'", text)
                where = (f"physics.{name}.porous_electrodes.{at.group(1)}" if at and at.group(1) in porous
                         else f"physics.{name}")
                first, n = found.get(where, (text, 0))
                found[where] = (first, n + 1)
        for where, (text, n) in found.items():
            diagnostic = Diagnostic("W-STEP-HALVES-DISAGREE", where, f"{text} ({n} judged steps disagree)")
            diagnostic = diagnostic if reason is None else acknowledge(diagnostic, reason)
            self.doc.diagnostics.append(diagnostic)
            self.diagnostics.append(diagnostic)

    def flag_step_estimate(self):
        """W-STEP-ERROR-ESTIMATE for each electrode at which a judged step's step-doubling estimate of the error of
        its current (2 |I - I_half| / |I_half|, against the same interval in two half steps) exceeds the engine's
        STEP_ERROR_THRESHOLD, at the porous electrode named, else at the physics entry: one per path, with the first
        such step's words, the number of such steps, and the time and estimate of each, or of the STEPS_NAMED largest
        (in time order) when there are more. ``accept`` with the code acknowledges it."""
        import re
        from physmat.units import Diagnostic
        from .diagnostics import acknowledge
        if not self.transient:
            return
        name, entry, _path = common.entry(self.doc)
        porous = set(entry.get("porous_electrodes") or {})
        reason = (self.doc.data["physics"][name].get("accept") or {}).get("W-STEP-ERROR-ESTIMATE")
        estimates = getattr(self.solved, "step_error_estimates", {})
        times = self.time
        found = {}
        for k, state in enumerate(self.solved.states[1:], start=1):
            for text in getattr(state, "warnings", ()):
                at = re.match(r"the step to t = \S+ s: the step-doubling estimate of the error of the current at "
                              r"'([^']+)'", text)
                if not at:
                    continue
                where = (f"physics.{name}.porous_electrodes.{at.group(1)}" if at.group(1) in porous
                         else f"physics.{name}")
                first, steps = found.get(where, (text, []))
                e = max((estimates.get(k) or {}).values(), default=float("nan"))
                found[where] = (first, steps + [(float(times[k]), e)])
        for where, (text, steps) in found.items():
            shown = sorted(sorted(steps, key=lambda s: -s[1])[:STEPS_NAMED])
            listed = ", ".join(f"t = {t:.6g} s ({100 * e:.3g} %)" for t, e in shown)
            if len(steps) > STEPS_NAMED:
                listed = (f"the {STEPS_NAMED} largest, by time: {listed}; {len(steps) - STEPS_NAMED} more above it are "
                          "counted here and not named")
            diagnostic = Diagnostic("W-STEP-ERROR-ESTIMATE", where,
                                    f"{text} ({len(steps)} judged steps above it: {listed})")
            diagnostic = diagnostic if reason is None else acknowledge(diagnostic, reason)
            self.doc.diagnostics.append(diagnostic)
            self.diagnostics.append(diagnostic)

    def flag_layer(self):
        """W-LAYER-UNRESOLVED for each electrode whose diffusion layer lies inside its first cells at some study time
        while its species change (``unresolved_times``): the currents before t* = (h / c)^2 / D_min are made wrong by
        the mesh, which the step-doubling estimate does not see. At the porous electrode, else at the physics
        entry."""
        from physmat.units import Diagnostic
        from .diagnostics import acknowledge
        if not self.transient:
            return
        name, entry, _path = common.entry(self.doc)
        porous = set(entry.get("porous_electrodes") or {})
        reason = (self.doc.data["physics"][name].get("accept") or {}).get("W-LAYER-UNRESOLVED")
        cells = electrode_cells(self.solver_arguments, self.mesh)
        for electrode, found in unresolved_times(self.solver_arguments, self.mesh, self.time,
                                                 self.solved.states).items():
            h, d, _nodes, species = cells[electrode]
            star = (h / LAYER_RESOLUTION) ** 2 / d
            where = f"physics.{name}.porous_electrodes.{electrode}" if electrode in porous else f"physics.{name}"
            diagnostic = Diagnostic(
                "W-LAYER-UNRESOLVED", where,
                f"the cells at {electrode!r} ({h:.2g} m across) are larger than {LAYER_RESOLUTION:g} sqrt(D t) at "
                f"{len(found)} study times, the last at t = {found[-1][0]:.6g} s (D = {d:.2g} m^2/s, the smallest "
                f"of {', '.join(species)}), while the concentration there changed by more than "
                f"{100 * LAYER_DEPLETION:g} %: the diffusion layer lies inside the first cells, so the currents "
                f"before about t* = {star:.1g} s are made wrong by the mesh (the step-doubling estimate does not "
                "see this). The currents after t* are resolved by the mesh (the time steps can still leave an error "
                "there; see W-STEP-ERROR-ESTIMATE): a run that starts with small steps is spoiled only "
                f"in its early currents. Read the currents from t* on, or refine the mesh at the electrode below "
                f"{LAYER_RESOLUTION:g} sqrt(D t1) for the first time t1 wanted (the cells must be smaller than "
                "sqrt(D dt) of the first step)")
            diagnostic = diagnostic if reason is None else acknowledge(diagnostic, reason)
            self.doc.diagnostics.append(diagnostic)
            self.diagnostics.append(diagnostic)

    def result_lines(self) -> list:
        phi = self.electric_potential
        lines = [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.triangles)} triangles (P1); "
                 f"{distribution(self.solver_arguments)} current distribution",
                 f"electrolyte potential {float(phi.min()):.8g} to {float(phi.max()):.8g} V",
                 "inward current per depth: " + ", ".join(f"{t} {v:.8g} A/m" for t, v in
                                                          self.inward_current_per_depth().items())]
        for nm, c in self.concentration.items():
            lines.append(f"concentration {nm}: {float(c.min()):.8g} to {float(c.max()):.8g} mol/m^3")
        excess = dict(getattr(self.final, "rounding_floor_excess", None) or {})
        lines.append(f"Newton: {self.final.iteration_count} iterations, relative residual "
                     f"{self.final.relative_residual:.3g}"
                     + ("; rounding floor over scale " + ", ".join(f"{k} {v:.3g}" for k, v in excess.items())
                        if any(v > 1 for v in excess.values()) else ""))
        return lines

    def arrays(self) -> dict:
        out = {"node_coordinates": self.node_coordinates,
               "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
               "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64),
               "electric_potential": self.electric_potential}
        if self.electrode_potential is not None:
            out["electrode_potential"] = self.electrode_potential
        if self.concentration:
            out["concentration"] = np.array(list(self.concentration.values()))
        return out

    def field_specs(self) -> dict:
        n, m = len(self.mesh.nodes), len(self.mesh.triangles)
        out = {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes", "shape": [n, 2],
                                    "components": ["x", "y"]},
               "triangles": {"quantity": None, "location": "triangle_connectivity", "shape": [m, 3]},
               "triangle_regions": {"quantity": None, "location": "triangles", "shape": [m]},
               "electric_potential": {"quantity": "electric_potential", "location": "nodes", "shape": [n]}}
        if self.electrode_potential is not None:
            out["electrode_potential"] = {"quantity": "electrode_potential", "location": "nodes", "shape": [n]}
        if self.concentration:
            out["concentration"] = {"quantity": "concentration", "location": "nodes",
                                    "shape": [len(self.concentration), n], "components": list(self.concentration)}
        return out

    def _state_summary(self, state, previous=None, dt=None) -> dict:
        vo = results_common.value_object
        depth = self.depth
        current = self.inward_current_per_depth(state)
        out = {"inward_current_per_depth": {t: vo(v, "inward_current_per_depth") for t, v in current.items()}}
        if depth is not None:
            out["inward_current"] = {t: vo(v * depth, "inward_current") for t, v in current.items()}
        out["relative_charge_balance"] = vo(charge_balance(state), "relative_charge_balance")
        if state.faradaic_current_per_depth:
            far = {r: float(v) for r, v in state.faradaic_current_per_depth.items()}
            out["faradaic_current_per_depth"] = {r: vo(v, "faradaic_current_per_depth") for r, v in far.items()}
            if depth is not None:
                out["faradaic_current"] = {r: vo(v * depth, "current") for r, v in far.items()}
        out["maximum_overpotential"] = {k: vo(v, "maximum_overpotential") for k, v in
                                        maximum_overpotential(self.solver_arguments, state, self.mesh).items()}
        if "species" in self.solver_arguments:
            out["inward_species_rate_per_depth"] = {
                t: {nm: vo(float(v), "inward_species_rate_per_depth") for nm, v in per.items()}
                for t, per in state.inward_species_rate_per_depth.items()}
            out["relative_species_balance"] = {
                nm: vo(v, "relative_species_balance") for nm, v in
                species_balance(self.solver_arguments, state, self.mesh, previous, dt).items()}
            out["minimum_concentration"] = {nm: vo(float(np.min(c)), "minimum_concentration")
                                            for nm, c in state.concentration.items()}
            out["maximum_concentration"] = {nm: vo(float(np.max(c)), "maximum_concentration")
                                            for nm, c in state.concentration.items()}
        out["iteration_count"] = int(state.iteration_count)
        out["relative_residual"] = vo(float(state.relative_residual), "relative_residual")
        excess = getattr(state, "rounding_floor_excess", None) or {}
        if excess:
            out["rounding_floor_excess"] = {row: vo(float(v), "rounding_floor_excess") for row, v in excess.items()}
        return out

    def _envelope(self) -> dict:
        doc = self.doc
        name, _p, _path = common.entry(doc)
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": self.type_name,
               **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "distribution": distribution(self.solver_arguments),
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": self.region_materials[r],
                               "triangles": int(np.sum(np.asarray(self.mesh.regions) == i))}
                           for i, r in enumerate(self.mesh.region_names)},
               "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles)),
                        "boundary_tags": sorted(self.mesh.boundary_edges)},
               "sign_convention": "inward currents are positive entering the electrolyte domain; an electrode's "
                                  "anodic current is positive",
               "corner_nodes_taken_from": corner_nodes(self.mesh, self.solver_arguments),
               "other_boundaries": "insulated (no current, no species flux)"}
        if "species" in self.solver_arguments:
            out["species"] = [s.name for s in self.solver_arguments["species"]]
            out["reactions"] = reaction_summary(doc)
        return out

    def summary(self) -> dict:
        out = self._envelope()
        out.update(self._state_summary(self.final))
        out["save_fields"] = self.doc.si["results"]["save_fields"]
        results_common.dumps_summary(out)
        return out

    def save(self, outdir) -> Path:
        """Write a result without overwriting or mixing earlier result files."""
        outdir = Path(outdir)
        reserved = ("summary.json", "model.json", "log.txt", "fields.npz")
        existing = [n for n in reserved if (outdir / n).exists() or (outdir / n).is_symlink()]
        if existing:
            raise FileExistsError(f"{self.type_name} output already contains result paths: {', '.join(existing)}; "
                                  "choose a fresh output directory")
        outdir.mkdir(parents=True, exist_ok=True)
        summary = self.summary()
        (outdir / "summary.json").write_text(results_common.dumps_summary(summary), encoding="utf-8")
        (outdir / "log.txt").write_text("\n".join(self.log) + "\n", encoding="utf-8")
        results_common.write_model_json(self.doc, outdir / "model.json")
        if self.doc.si["results"]["save_fields"]:
            np.savez_compressed(outdir / "fields.npz", **self.arrays(), result_format=np.array(self.result_format),
                                field_layout=np.array(self.field_layout),
                                metadata_json=results_common.metadata_json(summary))
        return outdir


@dataclass
class Electrochemistry2DTransientRunResult(Electrochemistry2DRunResult):
    """A transient tertiary result: ``solved`` is galerkin's ``TransientCurrentDistributionResult`` (state 0 is the
    initial state); the fields of the last time are the result's fields, and the summary gives every time."""

    transient = True

    @property
    def final(self):
        return self.solved.states[-1]

    @property
    def time(self) -> np.ndarray:
        return np.asarray(self.solved.time)

    def species_balance(self) -> dict:
        """The largest per-step imbalance of each species over the run."""
        out = {}
        states, times = self.solved.states, self.time
        for k in range(1, len(states)):
            step = species_balance(self.solver_arguments, states[k], self.mesh, states[k - 1],
                                   float(times[k] - times[k - 1]))
            for nm, v in step.items():
                out[nm] = max(out.get(nm, 0.0), v)
        return out

    def arrays(self) -> dict:
        """The mesh and, at every time (state 0 is the initial state), the potentials and the concentrations:
        ``electric_potential`` (K, N), ``electrode_potential`` (K, N) with porous electrodes, ``concentration``
        (K, species, N)."""
        states = self.solved.states
        out = {"node_coordinates": self.node_coordinates,
               "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
               "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64), "time": self.time,
               "electric_potential": np.array([s.electric_potential for s in states])}
        if self.electrode_potential is not None:
            out["electrode_potential"] = np.array([s.electrode_potential for s in states])
        out["concentration"] = np.array([[s.concentration[nm] for nm in self.concentration] for s in states])
        return out

    def field_specs(self) -> dict:
        n, m, k = len(self.mesh.nodes), len(self.mesh.triangles), len(self.time)
        out = {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes", "shape": [n, 2],
                                    "components": ["x", "y"]},
               "triangles": {"quantity": None, "location": "triangle_connectivity", "shape": [m, 3]},
               "triangle_regions": {"quantity": None, "location": "triangles", "shape": [m]},
               "time": {"quantity": "time", "location": "times", "shape": [k]},
               "electric_potential": {"quantity": "electric_potential", "location": "times_nodes", "shape": [k, n]}}
        if self.electrode_potential is not None:
            out["electrode_potential"] = {"quantity": "electrode_potential", "location": "times_nodes",
                                          "shape": [k, n]}
        out["concentration"] = {"quantity": "concentration", "location": "times_nodes",
                                "shape": [k, len(self.concentration), n], "components": list(self.concentration)}
        return out

    def summary(self) -> dict:
        vo = results_common.value_object
        out = self._envelope()
        times, states = self.time, self.solved.states
        out["time"] = results_common.tagged_array(times, "time")
        out["steps"] = [{"time": vo(float(times[k]), "time"),
                         **self._state_summary(states[k], states[k - 1], float(times[k] - times[k - 1]))}
                        for k in range(1, len(states))]
        out.update(self._state_summary(states[-1], states[-2], float(times[-1] - times[-2])))
        out["first_step_restarted"] = bool(getattr(self.solved, "first_step_restarted", False))
        # why the first attempt of a restarted first step stopped (the engine's words; "" when it was not restarted),
        # and whether the first step was also taken as two half steps to judge it
        out["first_attempt"] = str(getattr(self.solved, "first_attempt", "") or "")
        out["first_step_halved"] = bool(getattr(self.solved, "first_step_halved", False))
        # the indices of the steps taken again as two half steps to judge them (the engine's halved_steps), and the
        # step-doubling estimate of each judged step's current error per electrode
        out["halved_steps"] = [int(k) for k in getattr(self.solved, "halved_steps", ())]
        out["step_error_estimates"] = {str(int(k)): {e: vo(float(v), "relative_error_estimate") for e, v in per.items()}
                                       for k, per in getattr(self.solved, "step_error_estimates", {}).items()}
        out["save_fields"] = self.doc.si["results"]["save_fields"]
        results_common.dumps_summary(out)
        return out


def summary_text(doc) -> str:
    shown = common.shown
    doc.validate()
    name, p, path = common.entry(doc)
    type_name = p["type"]
    lines = [f"{doc.si['name']} (openphysics 0.3)"]
    if type_name == SECONDARY:
        kinetic = bool(p.get("electrodes")) or bool(p.get("porous_electrodes"))
        lines.append(f"  physics {name}: {SECONDARY}, {'secondary' if kinetic else 'primary'} current distribution "
                     "in an Ohmic electrolyte (planar, per depth), P1")
    else:
        transient = doc.si["study"].get("type") == "transient"
        lines.append(f"  physics {name}: {TERTIARY}, tertiary current distribution, transport {p['transport']} "
                     f"({'transient, backward Euler' if transient else 'steady'}; planar, per depth), P1")
        lines.append("  species: " + ", ".join(_species_order(p)) +
                     (f" (eliminated: {p['eliminated_species']})" if p.get("eliminated_species") else ""))
    lines.append(f"  temperature {shown(doc, f'{path}.temperature')}")
    for key in BOUNDARY_MAPS:
        if p.get(key):
            lines.append(f"  {key}: " + ", ".join(p[key]))
    for key in ("porous_electrodes", "porous_media"):
        if p.get(key):
            lines.append(f"  {key}: " + ", ".join(p[key]))
    if type_name == TERTIARY:
        for key, r in reaction_summary(doc).items():
            nu = ", ".join(f"{nm} {v:+g}" for nm, v in r["stoichiometry"].items()) or "none"
            orders = "; ".join(f"{k.split('_')[0]} orders " + ", ".join(f"{nm} {v:g}" for nm, v in r[k].items())
                               for k in ("anodic_orders", "cathodic_orders") if r[k]) or "no reaction orders"
            lines.append(f"  reaction {key}: n = {r['electrons']}" + (" (default)" if r["electrons_defaulted"] else "")
                         + f", nu (per n electrons of anodic reaction) {nu}; {orders}")
    lines.append("  other boundaries insulated (no current, no species flux)")
    lines.append(f"  element_size {shown(doc, 'mesh.element_size')}")
    lines.append("  output: potentials (V), concentrations (mol/m^3), current per boundary (A/m, totals over depth), "
                 "charge and species balances, maximum |overpotential| per electrode")
    return "\n".join(lines)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset(TYPES), precedence=61,
    validate=validate, run=run, summary=summary_text,
    result_types=(Electrochemistry2DRunResult, Electrochemistry2DTransientRunResult), fresh_output=True,
    stage_refusal="{stage} is not a stage of the electrochemistry types; use run(document)",
    slots=electrochemistry_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
