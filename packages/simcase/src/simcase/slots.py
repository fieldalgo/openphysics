# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The slot table: what every path of a format 0.3 document may hold.

Each entry maps a path pattern to one kind of slot: a structural object or list, a quantity
of the physmat registry, a shape number, an enum, an identifier, a material reference, ...
The reader (``simcase.resolve``) walks a document against it: every authored path must match
exactly one slot, and a path in no slot is ``E-KEY-UNKNOWN``.

Pattern syntax: dotted segments; ``*`` matches one map key; ``[]`` one list item;
``["a.b"]`` a literal key (with or without a dot before it, as in a diagnostic path); ``{type}`` (or ``{type1|type2}``) after ``physics.*`` keeps the
entry for physics entries of that type; ``<rect>``, ``<regions>``, ``<v1>``, ``<machine>`` or ``<frame>`` after
``geometry`` keeps it for that geometry form.

Entry fields: ``pattern``, ``kind`` (``SLOT_KINDS``), ``quantity`` (a registry name),
``forms`` (value forms, see ``FORMS``), ``values`` (an enum), ``required``, ``default``
with ``default_reason`` and ``default_if`` (a sibling key that must be present), ``code``
and ``message`` (a refused key), ``nullable``, ``model_message`` (a quantity slot that refuses a
model object by name), ``model_types`` (with ``model_message``: a slot whose ``MODEL`` form only
documents with a physics entry of one of these types may use; any other document's model is
refused by name, before its keys are read), ``model_readers`` (``{model: {types, message}}``: a model of
that slot that only these types read), ``coupled_model_types`` (``{type: input port}``: a type that reads the
model, or the named table, only while a coupling of a multiphysics document feeds that port), ``coupled_input``
(``{port, code, message}``: a quantity taken only while a coupling feeds ``port``, else refused with these words),
``list_types`` with ``list_message`` (a list form only
documents of these types may give), ``models`` (a key of a model object that belongs to these
values of its ``model`` only), ``read_types`` with ``unread_message`` (a material key only
documents of these types may give), ``domain_hint`` (words added to an ``E-DOMAIN`` refusal) and
``array_keys`` ({key: quantity}: quantity strings beside a tagged array's ``unit`` and ``values``, resolved
as siblings of the array). ``physics_kind`` marks an entry a physics
kind brings (``PhysicsKind.slots``); it applies to that kind's documents only. A kind entry
of kind ``override`` changes ``default``, ``required`` and the material policy fields
(``reads``, ``library``) of the shared slot with the same pattern, for that kind.

The shared entries are here; each kind brings its physics entries. ``python -m simcase.slots
--write`` writes both into ``slot_table.json`` (generated, frozen, shipped); ``--check`` exits
1 when the file differs. The reader uses the frozen file, plus the slots of a kind registered
at run time that the file does not list.
"""

from __future__ import annotations

import json
import re
import sys
from functools import lru_cache
from importlib import resources

from . import crack_life, fatigue_life

TABLE_FILE = "slot_table.json"
TABLE_FORMAT = "simcase-slot-table/1"

SLOT_KINDS = ("structural", "quantity", "material_property", "shape", "length_unit", "depth", "enum", "id", "ref",
              "selector", "bool", "index", "string", "path", "count_list", "study_values", "parameter", "accept",
              "display_unit", "refused", "format", "override")
#: QS quantity string, TA tagged array, SL short list, CO component object, AV annotated value,
#: BD dimensionless number, BC count, CX {re, im}, NK {n, k}, MODEL an object with "model",
#: OBJECT an object whose keys are slots, NULL JSON null, REF a material reference
FORMS = ("QS", "TA", "SL", "CO", "AV", "BD", "BC", "CX", "NK", "MODEL", "OBJECT", "LIST", "NULL", "REF", "BG", "EX")
GEOMETRY_FORMS = ("rect", "regions", "v1", "machine", "frame", "contact", "mesh_file")

LENGTH = ("QS", "AV")
UNITS_MESSAGE = ("units travel with each value; give geometry.length_unit (or geometry.components.<c>.length_unit) "
                 "and write every other number with its unit")


def _obj(pattern, **extra):
    return {"pattern": pattern, "kind": "structural", "forms": ["OBJECT"], **extra}


def _list(pattern, **extra):
    return {"pattern": pattern, "kind": "structural", "forms": ["LIST"], **extra}


def _q(pattern, quantity, forms=LENGTH, kind="quantity", **extra):
    return {"pattern": pattern, "kind": kind, "quantity": quantity, "forms": list(forms), **extra}


def _leaf(pattern, kind, **extra):
    return {"pattern": pattern, "kind": kind, **extra}


def _refused(pattern, code, message):
    return {"pattern": pattern, "kind": "refused", "code": code, "message": message}


def _shape_box(prefix, keys, required=()):
    return [_leaf(f"{prefix}.{k}", "shape", **({"required": True} if k in required else {})) for k in keys]


_DOMAIN = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
_FLAT_SHAPE_NUMBERS = ("x", "y", "w", "h", "cx", "cy", "r", "xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
_V1_SHAPE_NUMBERS = ("x", "y", "w", "h", "cx", "cy", "cz", "r", "w_top", "z0", "xmin", "xmax", "ymin", "ymax", "zmin",
                     "zmax")
_V1_FEATURE_TYPES = ["rect", "circle", "polygon", "trapezoid", "segment", "path", "box", "cylinder", "sphere", "extrude",
                     "layers", "ellipse"]
_RESERVED = "reserved for a later version"
#: registry properties a material record may name that no physics of this release reads
NOT_READ_PROPERTIES = ("bulk_modulus", "mean_linear_expansion_coefficient", "reference_resistivity")
#: material properties of a record and their value forms
MATERIAL_PROPERTIES = {
    "thermal_conductivity": ("QS", "SL", "AV", "MODEL"), "volumetric_heat_capacity": LENGTH,
    "electrical_conductivity": ("QS", "AV", "MODEL"),
    "youngs_modulus": LENGTH, "poisson_ratio": ("BD", "AV"), "linear_expansion_coefficient": LENGTH,
    "mass_density": LENGTH, "refractive_index": ("BD", "NK", "MODEL"), "relative_permittivity": ("BD", "CX", "TA"),
    "relative_permeability": ("BD", "CX"), "dynamic_viscosity": (*LENGTH, "MODEL"),
    "speed_of_sound": LENGTH, "elasticity_tensor": ("TA",), "piezoelectric_stress_coefficient": ("TA",),
    "yield_stress": LENGTH, "isotropic_hardening_modulus": LENGTH, "kinematic_hardening_modulus": LENGTH,
    "mechanical_loss_factor": ("BD", "AV"), "loss_tangent": ("BD", "AV"),
    "remanent_flux_density": ("SL",),
    "isotropic_saturation_stress": LENGTH, "isotropic_saturation_rate": ("BD", "AV"), "friction_angle": LENGTH,
    "dilation_angle": LENGTH, "cohesion": LENGTH, "cohesion_hardening_modulus": LENGTH,
    "specific_heat_capacity": LENGTH, "shear_modulus": LENGTH,
    "permeability": ("QS", "AV", "TA"), "storage_coefficient": LENGTH, "biot_coefficient": ("BD", "AV"),
    "fluid_mass_density": LENGTH, "volumetric_expansion_coefficient": LENGTH,
    "fatigue_strength_coefficient": LENGTH, "fatigue_strength_exponent": ("BD", "AV"),
    "ultimate_tensile_strength": LENGTH,
    "reference_growth_rate": LENGTH, "reference_stress_intensity_range": LENGTH, "paris_exponent": ("BD", "AV"),
    "threshold_stress_intensity_range": LENGTH, "fracture_toughness": LENGTH, "walker_exponent": ("BD", "AV"),
    "seebeck_coefficient": ("QS", "AV", "MODEL"),
    "intrinsic_carrier_concentration": LENGTH, "electron_mobility": LENGTH, "hole_mobility": LENGTH,
    "electron_lifetime": LENGTH, "hole_lifetime": LENGTH, "electron_auger_coefficient": LENGTH,
    "hole_auger_coefficient": LENGTH, "electron_impact_ionisation_coefficient": LENGTH,
    "electron_impact_ionisation_critical_field": LENGTH, "hole_impact_ionisation_coefficient": LENGTH,
    "hole_impact_ionisation_critical_field": LENGTH, "critical_energy_release_rate": LENGTH,
    "absorption_coefficient": LENGTH, "scattering_coefficient": LENGTH,
    "bulk_viscosity": LENGTH, "isobaric_expansion_coefficient": LENGTH,
    "heat_capacity_ratio": ("BD", "AV"), "specific_gas_constant": LENGTH, "prandtl_number": ("BD", "AV"),
    "saturation_stress": LENGTH, "saturation_rate": ("BD", "AV"),
    "diffusion_coefficient": ("QS", "SL", "AV"), "saturated_moisture_concentration": LENGTH,
    "hygroscopic_expansion_coefficient": LENGTH,
    "porosity": ("BD", "AV"), "airflow_resistivity": LENGTH, "tortuosity": ("BD", "AV"),
    "viscous_characteristic_length": LENGTH, "thermal_characteristic_length": LENGTH,
    "static_thermal_permeability": LENGTH, "frame_mass_density": LENGTH,
    "frame_youngs_modulus": LENGTH,
}

#: material properties only some physics types read (``read_types``); for any other type they are refused as
#: properties this release does not read (the message of ``NOT_READ_PROPERTIES``)
MATERIAL_READERS = {
    name: {"read_types": ["piezoelectric.static3d", "piezoelectric.modes3d", "piezoelectric.harmonic3d"],
           "unread_message": f"{name} is a registry property that this release does not read; give the property the "
                             "physics reads"}
    for name in ("elasticity_tensor", "piezoelectric_stress_coefficient")}
MATERIAL_READERS.update({
    name: {"read_types": ["mechanics.plasticity3d", "mechanics.finite_strain_plasticity3d"],
           "unread_message": f"{name} is read by mechanics.plasticity3d and mechanics.finite_strain_plasticity3d "
                             "only; give the property the physics reads"}
    for name in ("kinematic_hardening_modulus",)})
#: the J2 plasticity of mechanics.explicit_dynamics3d reads the same yield stress and linear hardening modulus
PLASTICITY_READ_TYPES = ["mechanics.plasticity3d", "mechanics.finite_strain_plasticity3d",
                         "mechanics.explicit_dynamics3d"]
MATERIAL_READERS.update({
    name: {"read_types": PLASTICITY_READ_TYPES,
           "unread_message": f"{name} is read by mechanics.plasticity3d, mechanics.finite_strain_plasticity3d and "
                             "mechanics.explicit_dynamics3d (model j2_plasticity) only; give the property the physics "
                             "reads"}
    for name in ("isotropic_hardening_modulus",)})
#: the hardening laws only the explicit J2 plasticity takes: Voce's saturation and a flow-stress table
EXPLICIT_PLASTICITY_TYPES = ["mechanics.explicit_dynamics3d"]
MATERIAL_READERS.update({
    name: {"read_types": EXPLICIT_PLASTICITY_TYPES,
           "unread_message": f"{name} (Voce hardening) is read by mechanics.explicit_dynamics3d (model j2_plasticity, "
                             "hardening voce) only; give the property the physics reads"}
    for name in ("saturation_stress", "saturation_rate")})
#: yield_stress is also read by the large-displacement frame type, whose material stays elastic: it marks the state
#: where the largest fibre stress passes it (W-YIELD-EXCEEDED)
MATERIAL_READERS["yield_stress"] = {
    "read_types": [*PLASTICITY_READ_TYPES, "mechanics.frame_large_displacement3d"],
    "unread_message": "yield_stress is read by mechanics.plasticity3d, mechanics.finite_strain_plasticity3d, "
                      "mechanics.explicit_dynamics3d (model j2_plasticity) and "
                      "mechanics.frame_large_displacement3d only; give the property the physics reads"}
#: the physics type whose Chaboche and Drucker-Prager models (``simcase.plastic_models``) read these properties
PLASTIC_MODEL_READER = {
    "read_types": ["mechanics.plasticity3d"],
    "unread_message": "read by the chaboche and drucker_prager models of mechanics.plasticity3d only; give the property the "
                      "physics reads"}
MATERIAL_READERS.update({
    name: PLASTIC_MODEL_READER
    for name in ("isotropic_saturation_stress", "isotropic_saturation_rate", "friction_angle", "dilation_angle", "cohesion",
                 "cohesion_hardening_modulus")})
MATERIAL_READERS.update({
    name: {"read_types": ["piezoelectric.harmonic3d"],
           "unread_message": f"{name} is a material loss read by piezoelectric.harmonic3d only; give the property "
                             "the physics reads"}
    for name in ("loss_tangent",)})
MATERIAL_READERS["mechanical_loss_factor"] = {
    "read_types": ["piezoelectric.harmonic3d", "acoustics.thermoviscous2d", "acoustics.pressure3d"],
    "unread_message": "mechanical_loss_factor is read by piezoelectric.harmonic3d, acoustics.thermoviscous2d and "
                      "acoustics.pressure3d (a porous frame that moves) only; give the property the physics reads"}
MATERIAL_READERS["critical_energy_release_rate"] = {
    "read_types": ["mechanics.phase_field_fracture2d", "mechanics.phase_field_fracture3d"],
    "unread_message": "critical_energy_release_rate is read by mechanics.phase_field_fracture2d and "
                      "mechanics.phase_field_fracture3d only; give the property the physics reads"}
MATERIAL_READERS.update({
    name: {"read_types": ["thermal.participating_radiation2d"],
           "unread_message": f"{name} is the thermal coefficient of a participating medium, read by "
                             "thermal.participating_radiation2d only; give the property the physics reads"}
    for name in ("absorption_coefficient", "scattering_coefficient")})
MATERIAL_READERS["specific_heat_capacity"] = {
    "read_types": ["acoustics.pressure3d", "acoustics.thermoviscous2d", "thermal.buoyant2d",
                   "thermal.transient_buoyant2d", "thermal.low_mach_buoyant2d",
                   "mechanics.elastohydrodynamic_contact", "thermal.buoyant3d"],
    "unread_message": "specific_heat_capacity is read by acoustics.pressure3d (the gas of a narrow duct), "
                      "acoustics.thermoviscous2d, thermal.buoyant2d, thermal.transient_buoyant2d, "
                      "thermal.low_mach_buoyant2d and thermal.buoyant3d (a fluid's) and mechanics.elastohydrodynamic_contact only; give "
                      "the property the physics reads"}
MATERIAL_READERS.update({
    "bulk_viscosity": {
        "read_types": ["acoustics.thermoviscous2d"],
        "unread_message": "bulk_viscosity is read by acoustics.thermoviscous2d only; give the property the physics "
                          "reads"}})
#: a solid's cubic expansion: no physics of this release reads it; the message names the fluid's quantity
MATERIAL_READERS.update({
    "heat_capacity_ratio": {
        "read_types": ["flow.compressible2d"],
        "unread_message": "heat_capacity_ratio is the ideal gas of flow.compressible2d only; give the property the physics "
                          "reads"},
    "specific_gas_constant": {
        "read_types": ["flow.compressible2d", "thermal.low_mach_buoyant2d"],
        "unread_message": "specific_gas_constant is the ideal gas of flow.compressible2d and thermal.low_mach_buoyant2d only; "
                          "give the property the physics reads"},
    "prandtl_number": {
        "read_types": ["thermal.low_mach_buoyant2d"],
        "unread_message": "prandtl_number gives the conductivity of the gas of thermal.low_mach_buoyant2d only; give "
                          "thermal_conductivity"}})
MATERIAL_READERS["volumetric_expansion_coefficient"] = {
    "read_types": [],
    "unread_message": "volumetric_expansion_coefficient (a solid's cubic expansion) is a registry property that this "
                      "release does not read; for the buoyancy of a fluid (thermal.buoyant2d, "
                      "thermal.transient_buoyant2d, thermal.buoyant3d) give "
                      "isobaric_expansion_coefficient"}
MATERIAL_READERS["isobaric_expansion_coefficient"] = {
    "read_types": ["acoustics.thermoviscous2d", "thermal.buoyant2d", "thermal.mhd_duct2d",
                   "thermal.transient_buoyant2d",
                   "thermal.low_mach_buoyant2d",           # refuses it with its reason
                   "mechanics.elastohydrodynamic_contact", "thermal.buoyant3d"],
    "unread_message": "isobaric_expansion_coefficient (a fluid's) is read by acoustics.thermoviscous2d, "
                      "thermal.buoyant2d, thermal.mhd_duct2d, thermal.transient_buoyant2d, thermal.buoyant3d and "
                      "mechanics.elastohydrodynamic_contact only; give the property the physics reads"}
#: the porous-media types (``simcase.porous2d``) and the properties each reads
POROUS_TYPES = {"permeability": ["flow.darcy2d", "flow.darcy_transient2d", "mechanics.poroelasticity2d"],
                "fluid_mass_density": ["flow.darcy2d", "flow.darcy_transient2d", "mechanics.poroelasticity2d"],
                "storage_coefficient": ["flow.darcy_transient2d", "mechanics.poroelasticity2d"],
                "biot_coefficient": ["mechanics.poroelasticity2d"]}
MATERIAL_READERS.update({
    name: {"read_types": types,
           "unread_message": f"{name} is a porous-media property read by {', '.join(types)} only; give the property "
                             "the physics reads"}
    for name, types in POROUS_TYPES.items()})
#: the thermoelectric types (``simcase.thermoelectric3d``), the only readers of ``seebeck_coefficient`` and of a
#: ``temperature_table`` of ``electrical_conductivity``
THERMOELECTRIC_TYPES = ["thermoelectric.steady3d", "thermoelectric.transient3d"]
MATERIAL_READERS["seebeck_coefficient"] = {
    "read_types": THERMOELECTRIC_TYPES,
    "unread_message": "seebeck_coefficient is read by thermoelectric.steady3d and thermoelectric.transient3d only; give "
                      "the property the physics reads"}
#: the parameters of a porous sound absorber (``simcase._porous_absorbers``)
MATERIAL_READERS.update({
    name: {"read_types": ["acoustics.pressure3d", "acoustics.thermoviscous2d"],
           "unread_message": f"{name} as a material property belongs to a porous sound absorber, read by acoustics.pressure3d "
                             "and acoustics.thermoviscous2d only; give the property the physics reads"}
    for name in ("porosity", "airflow_resistivity", "tortuosity", "viscous_characteristic_length",
                 "thermal_characteristic_length", "static_thermal_permeability", "frame_mass_density", "frame_youngs_modulus")})
#: the semiconductor properties (``simcase.semiconductor2d``), read by semiconductor.steady2d only
SEMICONDUCTOR_PROPERTIES = ("intrinsic_carrier_concentration", "electron_mobility", "hole_mobility", "electron_lifetime",
                            "hole_lifetime", "electron_auger_coefficient", "hole_auger_coefficient",
                            "electron_impact_ionisation_coefficient", "electron_impact_ionisation_critical_field",
                            "hole_impact_ionisation_coefficient", "hole_impact_ionisation_critical_field")
MATERIAL_READERS.update({
    name: {"read_types": ["semiconductor.steady2d"],
           "unread_message": f"{name} is a semiconductor property read by semiconductor.steady2d only; give the "
                             "property the physics reads"}
    for name in SEMICONDUCTOR_PROPERTIES})
#: the physics types of the frame documents (``simcase.mechanics_frame``), the only readers of ``shear_modulus``
#: the physics type of the lubricated contact (``simcase.elastohydrodynamic_contact``)
CONTACT_TYPES = ["mechanics.elastohydrodynamic_contact"]
FRAME_TYPES = ["mechanics.frame3d", "mechanics.frame_modes3d", "mechanics.frame_buckling3d"]
#: the large-displacement frame type (``simcase.mechanics_frame_large``), which reads the same frame block
FRAME_LARGE_TYPE = "mechanics.frame_large_displacement3d"
#: every physics type that reads a ``geometry.frame`` block
FRAME_BLOCK_TYPES = [*FRAME_TYPES, FRAME_LARGE_TYPE]
MATERIAL_READERS["shear_modulus"] = {
    "read_types": FRAME_BLOCK_TYPES,
    "unread_message": "shear_modulus is read by the frame types (mechanics.frame3d, .frame_modes3d, "
                      ".frame_buckling3d, .frame_large_displacement3d) only; give the property the physics reads"}
#: the S-N constants of ``results.fatigue`` (``simcase.fatigue_life``)
FATIGUE_TYPES = list(fatigue_life.TYPES)
MATERIAL_READERS.update({
    name: {"read_types": FATIGUE_TYPES,
           "unread_message": f"{name} is a fatigue constant read by results.fatigue of {' and '.join(FATIGUE_TYPES)} "
                             "only; give the property the physics reads"}
    for name in fatigue_life.MATERIAL_KEYS})
#: the crack growth constants of ``results.crack_growth`` (``simcase.crack_life``)
MATERIAL_READERS.update({
    name: {"read_types": list(crack_life.TYPES),
           "unread_message": f"{name} is a crack growth constant read by results.crack_growth of "
                             f"{' and '.join(crack_life.TYPES)} only; give the property the physics reads"}
    for name in crack_life.MATERIAL_KEYS})
#: the physics types that read a material's ``bh_model`` and ``remanent_flux_density``
MAGNETIC_MATERIAL_TYPES = ["em.magnetostatics3d"]
MATERIAL_READERS["remanent_flux_density"] = {
    "read_types": MAGNETIC_MATERIAL_TYPES,
    "unread_message": "remanent_flux_density (a linear permanent magnet) is read by em.magnetostatics3d only; give the "
                      "property the physics reads"}
#: the physics types that read a material's ``bh_model`` (a nonlinear B-H curve)
BH_MODEL_READ_TYPES = ["em.magnetostatics3d", "em.transient_eddy3d"]
#: the moisture types (``simcase.moisture3d``) and the material keys each reads
MOISTURE_TYPES = {"diffusion_coefficient": ["moisture.transient3d", "mechanics.hygrothermal3d"],
                  "saturated_moisture_concentration": ["moisture.transient3d", "mechanics.hygrothermal3d"],
                  "hygroscopic_expansion_coefficient": ["moisture.transient3d", "mechanics.hygrothermal3d"],
                  "impermeable": ["moisture.transient3d", "mechanics.hygrothermal3d"]}
MATERIAL_READERS.update({
    name: {"read_types": types,
           "unread_message": f"{name} is a moisture property read by {' and '.join(types)} only; give the property the "
                             "physics reads"}
    for name, types in MOISTURE_TYPES.items()})
MATERIAL_READERS["diffusion_coefficient"]["domain_hint"] = ("A material that takes up no moisture gives "
                                                            "impermeable: true")
#: the types of a material's ``bh_model`` (a nonlinear B-H curve)
BH_MODEL_TYPES = ("frohlich", "table")

#: material properties whose tagged-array (tensor) form only some physics types read (``array_types``)
MATERIAL_ARRAYS = {
    name: {"array_types": ["piezoelectric.static3d", "piezoelectric.modes3d", "piezoelectric.harmonic3d"],
           "array_message": f"{name} as an array (a tensor) is read by the piezoelectric types only; give one number"}
    for name in ("relative_permittivity",)}

#: material properties whose list form (three values along the material axes) only some physics types read
#: (``list_types``)
MATERIAL_LISTS = {
    "thermal_conductivity": {
        "list_types": ["thermal.steady3d", "thermal.transient3d", "mechanics.thermoelastic3d"],
        "list_message": "three values of thermal_conductivity, along the material axes, are read by thermal.steady3d, "
                        "thermal.transient3d and mechanics.thermoelastic3d only; give one value, not a list"}}

#: the physics types that read a ``temperature_table`` of ``thermal_conductivity``
THERMAL_CONDUCTIVITY_TABLE_TYPES = ["thermal.steady2d", "thermal.steady3d", "thermal.transient2d",
                                    "thermal.transient3d", *THERMOELECTRIC_TYPES,
                                    "thermal.phase_change3d", "thermal.phase_change2d"]
#: material properties whose model form only some physics types read (``model_types``)
MATERIAL_MODELS = {
    "thermal_conductivity": {
        "model_types": THERMAL_CONDUCTIVITY_TABLE_TYPES,
        "model_message": "a temperature table of thermal_conductivity is read by "
                         + ", ".join(THERMAL_CONDUCTIVITY_TABLE_TYPES[:-1]) + " and "
                         + THERMAL_CONDUCTIVITY_TABLE_TYPES[-1]
                         + " (in 2D, region documents); give one constant value such as \"2 W/(m K)\""},
    "electrical_conductivity": {
        "model_types": ["joule.temperature2d", "joule.steady3d", "joule.transient3d", *THERMOELECTRIC_TYPES],
        "model_message": "a conductivity model needs an evaluation temperature, which only joule.temperature2d, "
                         "joule.steady3d, joule.transient3d, thermoelectric.steady3d and thermoelectric.transient3d "
                         "have; give one constant value such as \"2 S/m\"",
        # with its temperature coming through a coupling (simcase.multiphysics); alone it refuses a model as it did
        "coupled_model_types": {"electric.steady3d": "temperature"},
        "model_readers": {"temperature_table": {
            "types": THERMOELECTRIC_TYPES,
            "message": "a temperature table of electrical_conductivity is read by thermoelectric.steady3d and "
                       "thermoelectric.transient3d only; give one constant value such as \"2 S/m\", or the "
                       "linear_resistivity model where the physics reads it"}}},
}
#: fluid properties a physmat temperature table may give, read by the buoyant flow kinds at their reference_temperature
MATERIAL_MODELS.update({
    name: {"model_types": ["thermal.buoyant2d", "thermal.transient_buoyant2d", "thermal.buoyant3d"],
           "model_message": f"a temperature table of {name} is read by thermal.buoyant2d, "
                            f"thermal.transient_buoyant2d and thermal.buoyant3d only (at their reference_temperature); give one constant "
                            "value"}
    for name in ("mass_density", "specific_heat_capacity")})
#: the viscosity: a physmat table in the buoyant flow kinds, and Sutherland's law in the one that follows the temperature
MATERIAL_MODELS["dynamic_viscosity"] = {
    "model_types": ["thermal.buoyant2d", "thermal.transient_buoyant2d", "thermal.buoyant3d", "thermal.low_mach_buoyant2d"],
    "model_message": "a temperature table of dynamic_viscosity is read by thermal.buoyant2d, thermal.transient_buoyant2d and thermal.buoyant3d (at "
                     "their reference_temperature) and by thermal.low_mach_buoyant2d (at the solved temperature) only; give one "
                     "constant value",
    "model_readers": {"sutherland": {
        "types": ["thermal.low_mach_buoyant2d"],
        "message": "the sutherland model of dynamic_viscosity is read by thermal.low_mach_buoyant2d only; give one constant value, or "
                   "a physmat temperature table where the physics reads it"}}}


def _geometry_flat(form: str) -> list[dict]:
    g = f"geometry<{form}>"
    out = [_leaf(f"{g}.length_unit", "length_unit", required=True), _leaf(f"{g}.depth", "depth"),
           _obj(f"{g}.domain", required=True), _leaf(f"{g}.accept", "accept")]
    out += _shape_box(f"{g}.domain", _DOMAIN, required=("xmin", "xmax", "ymin", "ymax"))
    if form == "regions":
        s = f"{g}.shapes[]"
        out += [_obj(f"{g}.background"), _leaf(f"{g}.background.material", "ref"),
                _q(f"{g}.background.element_size", "element_size"),
                _list(f"{g}.shapes", default=[], default_reason="structural default: no shapes"), _obj(s),
                _leaf(f"{s}.name", "id", rule="name", required=True),
                _leaf(f"{s}.type", "enum", values=["rect", "circle", "polygon", "box"], required=True),
                _leaf(f"{s}.material", "ref", required=True), _q(f"{s}.element_size", "element_size"),
                _list(f"{s}.points"), _list(f"{s}.points[]"), _leaf(f"{s}.points[][]", "shape")]
        out += _shape_box(s, _FLAT_SHAPE_NUMBERS)
    return out


def _feature(f: str, *, profile: bool = False) -> list[dict]:
    out = [_leaf(f"{f}.type", "enum", values=_V1_FEATURE_TYPES if not profile else ["rect", "circle", "polygon",
                                                                                     "trapezoid"]),
           _list(f"{f}.points"), _list(f"{f}.points[]"), _leaf(f"{f}.points[][]", "shape"),
           _list(f"{f}.edges"), _leaf(f"{f}.edges[]", "string")]
    out += _shape_box(f, _V1_SHAPE_NUMBERS)
    if profile:
        return out
    out += [_leaf(f"{f}.id", "string"), _leaf(f"{f}.name", "string"), _leaf(f"{f}.region", "string"),
            _leaf(f"{f}.material", "ref", nullable=True), _leaf(f"{f}.axis", "string"),
            _q(f"{f}.element_size", "element_size"),
            _list(f"{f}.start"), _leaf(f"{f}.start[]", "shape"),
            _list(f"{f}.segments"), _obj(f"{f}.segments[]"), _leaf(f"{f}.segments[].name", "string"),
            _list(f"{f}.segments[].line"), _leaf(f"{f}.segments[].line[]", "shape"),
            _obj(f"{f}.segments[].arc"), _leaf(f"{f}.segments[].arc.ccw", "bool"),
            _list(f"{f}.segments[].arc.center"), _leaf(f"{f}.segments[].arc.center[]", "shape"),
            _list(f"{f}.segments[].arc.to"), _leaf(f"{f}.segments[].arc.to[]", "shape"),
            _obj(f"{f}.profile"), *_feature(f"{f}.profile", profile=True),
            _list(f"{f}.layers"), _obj(f"{f}.layers[]"), _leaf(f"{f}.layers[].name", "string"),
            _leaf(f"{f}.layers[].thickness", "shape"), _leaf(f"{f}.layers[].material", "ref", nullable=True),
            _leaf(f"{f}.layers[].footprint", "string"), _leaf(f"{f}.layers[].region", "string"),
            _obj(f"{f}.layers[].map"), _leaf(f"{f}.layers[].map.*", "ref", nullable=True, forms=["REF", "OBJECT"]),
            _leaf(f"{f}.layers[].map.*.material", "ref", nullable=True),
            _leaf(f"{f}.layers[].map.*.region", "string"),
            _refused(f"{f}.layers[].below", "E-CONTRACT", f"below is {_RESERVED}"),
            _refused(f"{f}.layers[].above", "E-CONTRACT", f"above is {_RESERVED}")]
    out += [_refused(f"{f}.{k}", "E-CONTRACT", f"{k} is {_RESERVED}") for k in ("rotation", "offset", "surface")]
    out.append(_refused(f"{f}.mesh_size", "E-KEY-UNKNOWN",
                        "mesh_size is the 0.2 name; write element_size with its unit, such as \"0.5 um\""))
    return out


def _machine_layers(side: str) -> list[dict]:
    lay, sec = f"{side}.layers[]", f"{side}.layers[].sectors[]"
    return [_list(f"{side}.layers", required=True), _obj(lay),
            _leaf(f"{lay}.name", "id", rule="name", required=True),
            _leaf(f"{lay}.outer_radius", "shape", required=True),
            _q(f"{lay}.radial_divisions", "layer_division_count", ("BC",), required=True),
            _leaf(f"{lay}.material", "ref", required=True), _leaf(f"{lay}.remainder", "string"),
            _list(f"{lay}.sectors"), _obj(sec), _leaf(f"{sec}.name", "id", rule="name", required=True),
            _q(f"{sec}.centre", "arc_angle", required=True), _q(f"{sec}.width", "arc_angle", required=True),
            _leaf(f"{sec}.material", "ref", required=True), _obj(f"{sec}.repeat"),
            _q(f"{sec}.repeat.count", "subdivision_count", ("BC",), required=True),
            _q(f"{sec}.repeat.step", "arc_angle", required=True), _leaf(f"{sec}.repeat.alternate", "bool")]


def _geometry_machine() -> list[dict]:
    """The ``machine`` block of the rotating-machine types: a rotor disk and a stator annulus of concentric
    layers split by angle into sectors, meeting on a sliding circle (``simcase.em_rotating_machine2d``)."""
    m = "geometry<machine>.machine"
    return [_obj(m, required=True), _leaf(f"{m}.version", "enum", values=[1], required=True),
            _leaf(f"{m}.length_unit", "length_unit", required=True),
            _q(f"{m}.angular_divisions", "layer_division_count", ("BC",), required=True),
            _leaf(f"{m}.cell_diagonals", "enum", values=["alternating", "one_direction"], default="alternating",
                  default_reason="a mesh cut in one direction only gives a symmetric machine a false torque"),
            _q(f"{m}.axial_length", "length", required=True),
            _obj(f"{m}.rotor", required=True), *_machine_layers(f"{m}.rotor"),
            _obj(f"{m}.stator", required=True), _leaf(f"{m}.stator.inner_radius", "shape", required=True),
            *_machine_layers(f"{m}.stator")]


#: the cross-section shapes of a frame block and the keys each takes (galerkin.frame3d's constructors)
FRAME_SECTION_KEYS = {
    "rectangle": ("width", "height"), "circle": ("radius",), "tube": ("tube_outer_radius", "tube_inner_radius"),
    "i": ("height", "flange_width", "flange_thickness", "web_thickness"),
    "general": ("cross_section_area", "second_moment_of_area", "torsion_constant", "shear_correction_factor",
                "section_points")}


def _geometry_frame() -> list[dict]:
    """The ``frame`` block of the frame types: named nodes (bare numbers in the block's length_unit), named
    cross-sections and named straight members (``simcase.mechanics_frame``)."""
    g = "geometry<frame>.frame"
    sec, mem = f"{g}.sections.*", f"{g}.members.*"
    out = [_obj(g, required=True), _leaf(f"{g}.version", "enum", values=[1], required=True),
           _leaf(f"{g}.length_unit", "length_unit", required=True),
           _q(f"{g}.subdivision_count", "subdivision_count", ("BC",)),
           _obj(f"{g}.nodes", required=True), _list(f"{g}.nodes.*"), _leaf(f"{g}.nodes.*[]", "shape"),
           _obj(f"{g}.sections", required=True), _obj(sec),
           _leaf(f"{sec}.shape", "enum", values=list(FRAME_SECTION_KEYS), required=True)]
    out += [_q(f"{sec}.{k}", k, ("QS",)) for k in ("width", "height", "radius", "tube_outer_radius",
                                                    "tube_inner_radius", "flange_width", "flange_thickness",
                                                    "web_thickness", "cross_section_area", "torsion_constant")]
    out += [_q(f"{sec}.second_moment_of_area", "second_moment_of_area", ("SL",)),
            _q(f"{sec}.shear_correction_factor", "shear_correction_factor", ("SL",)),
            _list(f"{sec}.section_points"), _q(f"{sec}.section_points[]", "position", ("SL",)),
            _obj(f"{g}.members", required=True), _obj(mem),
            _leaf(f"{mem}.start", "id", required=True), _leaf(f"{mem}.end", "id", required=True),
            _leaf(f"{mem}.section", "id", required=True), _leaf(f"{mem}.material", "ref", required=True),
            _q(f"{mem}.orientation", "orientation_vector", ("SL",)),
            _obj(f"{mem}.released"), _list(f"{mem}.released.start"), _list(f"{mem}.released.end"),
            _leaf(f"{mem}.released.start[]", "enum", values=["ux", "rx", "ry", "rz"]),
            _leaf(f"{mem}.released.end[]", "enum", values=["ux", "rx", "ry", "rz"]),
            _leaf(f"{mem}.kind", "enum", values=["beam", "truss"]),
            _q(f"{mem}.subdivision_count", "subdivision_count", ("BC",))]
    return out


def _geometry_contact() -> list[dict]:
    """The ``contact`` block of the lubricated contact: two named bodies that touch, by their radii of curvature
    (``simcase.elastohydrodynamic_contact``)."""
    g = "geometry<contact>.contact"
    body = f"{g}.bodies.*"
    return [_obj(g, required=True), _leaf(f"{g}.version", "enum", values=[1], required=True),
            _leaf(f"{g}.shape", "enum", values=["point", "line"], required=True),
            _q(f"{g}.length", "length", ("QS",)), _obj(f"{g}.bodies", required=True), _obj(body),
            _list(f"{body}.radius", required=True), _q(f"{body}.radius[]", "radius_of_curvature", ("QS",), words=["flat"]),
            _leaf(f"{body}.material", "ref", required=True), _q(f"{body}.rms_roughness", "rms_roughness", ("QS",))]


def _geometry_mesh_file() -> list[dict]:
    from . import mesh_file
    return mesh_file.slots(_leaf, _obj, _list)


def _geometry_v1() -> list[dict]:
    g, c = "geometry<v1>", "geometry<v1>.components.*"
    out = [_leaf(f"{g}.version", "enum", values=[1], required=True),
           _obj(f"{g}.parameters"), _obj(f"{g}.parameters.*"), _leaf(f"{g}.parameters.*.value", "parameter",
                                                                       required=True),
           _leaf(f"{g}.parameters.*.kind", "enum", values=["length", "ratio", "angle", "count"]),
           _leaf(f"{g}.parameters.*.range", "parameter"),
           _obj(f"{g}.components", required=True), _obj(c),
           _leaf(f"{c}.dimension", "enum", values=["2d", "axisymmetric", "3d"], required=True),
           _leaf(f"{c}.length_unit", "length_unit", required=True), _leaf(f"{c}.depth", "depth"),
           _obj(f"{c}.domain", required=True), _obj(f"{c}.background"),
           _leaf(f"{c}.background.material", "ref", nullable=True), _q(f"{c}.background.element_size", "element_size"),
           _refused(f"{c}.background.mesh_size", "E-KEY-UNKNOWN",
                    "mesh_size is the 0.2 name; write element_size with its unit, such as \"0.5 um\""),
           _list(f"{c}.features"), _obj(f"{c}.features[]"), *_feature(f"{c}.features[]"),
           _leaf(f"{c}.finalize", "enum", values=["later_wins", "imprint"]),
           _obj(f"{c}.selections"), _leaf(f"{c}.selections.*", "selector"),
           _list(f"{c}.boundary_tags"), _obj(f"{c}.boundary_tags[]"), _leaf(f"{c}.boundary_tags[].tag", "string"),
           _leaf(f"{c}.boundary_tags[].select", "selector"), _leaf(f"{c}.accept", "accept"),
           _refused(f"{c}.periodic", "E-CONTRACT", f"periodic is {_RESERVED}"),
           _refused(f"{g}.length_unit", "E-KEY-UNKNOWN",
                    "a version 1 block gives length_unit on each component (geometry.components.<c>.length_unit), "
                    "so no document-wide unit applies"),
           _refused(f"{g}.depth", "E-KEY-UNKNOWN",
                    "a version 1 block gives depth on each 2d component (geometry.components.<c>.depth)")]
    out += _shape_box(f"{c}.domain", _DOMAIN)
    return out


def _materials() -> list[dict]:
    m, n = "materials.*", "materials.*.refractive_index"
    out = [_obj("materials", default={}, default_reason="structural default: no local materials", keys="material"),
           _obj(m), _leaf(f"{m}.source", "string"),
           _refused(f"{m}.base", "E-KEY-UNKNOWN", "material overrides (base) are not supported in this release; "
                                                  "write the whole record")]
    out += [_q(f"{m}.{name}", name, forms, kind="material_property", **MATERIAL_MODELS.get(name, {}),
               **MATERIAL_ARRAYS.get(name, {}), **MATERIAL_LISTS.get(name, {}), **MATERIAL_READERS.get(name, {}))
            for name, forms in MATERIAL_PROPERTIES.items()]
    out.append(_leaf(f"{m}.impermeable", "bool", **MATERIAL_READERS["impermeable"]))
    out += [_refused(f"{m}.{name}", "E-CONTRACT", f"{name} is a registry property that this release does not read; "
                                                  "give the property the physics reads") for name in NOT_READ_PROPERTIES]
    out += [_refused(f"{m}.{name}", "E-CONTRACT", f"{name} is a Coffin-Manson constant, which needs a plastic strain "
                                                  "history; results.fatigue reads the Basquin constants "
                                                  "fatigue_strength_coefficient and fatigue_strength_exponent")
            for name in ("fatigue_ductility_coefficient", "fatigue_ductility_exponent")]
    out += [_leaf(f"{n}.model", "enum", values=["sellmeier"], required=True,
                  refused_values={"rii_formula": "the rii_formula model is not read in this release; write the "
                                                 "Sellmeier model"}),
            _q(f"{n}.constant", "constant", ("BD",), default=1, default_reason="the Sellmeier constant A is 1"),
            _list(f"{n}.terms", required=True), _obj(f"{n}.terms[]"),
            _q(f"{n}.terms[].strength", "strength", ("BD",), required=True),
            _q(f"{n}.terms[].resonance_wavelength_squared", "resonance_wavelength_squared", ("QS",)),
            _q(f"{n}.terms[].resonance_wavelength", "resonance_wavelength", ("QS",)),
            _obj(f"{n}.valid"), _q(f"{n}.valid.vacuum_wavelength", "vacuum_wavelength", ("SL",), range=True),
            _leaf(f"{n}.reference_medium", "enum", values=["vacuum"], required=True,
                  object_message="a reference medium other than vacuum (such as {\"air\": ...}) is not implemented "
                                 "in this release")]
    out += conductivity_model_slots(f"{m}.electrical_conductivity")
    out += temperature_table_slots(f"{m}.thermal_conductivity")
    out += sutherland_slots(f"{m}.dynamic_viscosity")
    out += temperature_table_slots(f"{m}.seebeck_coefficient", "seebeck_coefficient")
    out += bh_model_slots(f"{m}.bh_model")
    out += flow_stress_table_slots(f"{m}.flow_stress_table")
    out += phase_change_slots(f"{m}.phase_change")
    out += orthotropic_slots(f"{m}.orthotropic")
    from .mechanics_laminate import material_slots
    out += material_slots(m, PLY_STRENGTH_TYPES, LAMINATE_TYPES)
    out += [{"pattern": f"{m}.back_stresses", "kind": "structural", "forms": ["LIST"], **PLASTIC_MODEL_READER},
            _obj(f"{m}.back_stresses[]"), _q(f"{m}.back_stresses[].modulus", "back_stress_modulus", required=True),
            _q(f"{m}.back_stresses[].recovery", "back_stress_recovery", ("BD", "AV"), required=True)]
    return out


#: the plate, shell and laminate damage types that read the ply strengths beside an ``orthotropic`` record
PLY_STRENGTH_TYPES = ["mechanics.plate2d", "mechanics.shell3d", "mechanics.laminate_damage2d"]
#: the types that take a named stack of plies, a material's ``laminate`` record
LAMINATE_TYPES = [*PLY_STRENGTH_TYPES, "mechanics.shell_large_displacement3d"]

#: the physics types that read a material's ``orthotropic`` record: as the ply of a plate or shell (two moduli), or as a
#: 3D solid (three)
ORTHOTROPIC_PLY_TYPES = [*LAMINATE_TYPES, "mechanics.plate_modes2d", "mechanics.plate_buckling2d",
                         "mechanics.shell_modes3d", "mechanics.shell_buckling3d"]
ORTHOTROPIC_SOLID_TYPES = ["mechanics.elasticity3d", "mechanics.thermoelastic3d", "mechanics.hygrothermal3d"]
ORTHOTROPIC_TYPES = [*ORTHOTROPIC_PLY_TYPES, *ORTHOTROPIC_SOLID_TYPES]


def orthotropic_slots(m: str) -> list[dict]:
    """A material's ``orthotropic`` record. A ply of the plate and shell documents (galerkin's ``OrthotropicPly``)
    gives [E1, E2], nu12, [G12, G13, G23] and optional [alpha1, alpha2]; a 3D solid gives three values of each
    (nu12, nu13, nu23 for Poisson's ratio). The kind checks the counts."""
    return [_obj(m, read_types=ORTHOTROPIC_TYPES,
                 unread_message="orthotropic is read by the plate and shell types (mechanics.plate2d, .shell3d, .plate_modes2d, "
                                ".plate_buckling2d, .shell_modes3d, .shell_buckling3d), mechanics.laminate_damage2d, "
                                "mechanics.shell_large_displacement3d, "
                                "mechanics.elasticity3d, mechanics.thermoelastic3d and mechanics.hygrothermal3d only; give the "
                                "properties the physics reads"),
            _q(f"{m}.youngs_modulus", "youngs_modulus", ("SL",), required=True),
            _q(f"{m}.poisson_ratio", "orthotropic_poisson_ratio", ("BD", "SL"), required=True),
            _q(f"{m}.shear_modulus", "shear_modulus", ("SL",), required=True),
            _q(f"{m}.linear_expansion_coefficient", "linear_expansion_coefficient", ("SL",))]


#: the physics types that read a material's ``phase_change`` record
PHASE_CHANGE_TYPES = ["thermal.phase_change2d", "thermal.phase_change3d"]


def phase_change_slots(m: str) -> list[dict]:
    """A material's ``phase_change`` record, read by thermal.phase_change2d and thermal.phase_change3d: the solid and liquid
    ``thermal_conductivity`` and ``volumetric_heat_capacity``, the ``volumetric_latent_heat`` and either a
    ``melting_temperature`` or a ``solidus_temperature`` and ``liquidus_temperature`` (the kind checks which)."""
    out = [_obj(m, read_types=PHASE_CHANGE_TYPES,
                unread_message="phase_change (melting and freezing) is read by thermal.phase_change2d and "
                               "thermal.phase_change3d only; give the "
                               "properties the physics reads")]
    for phase in ("solid", "liquid"):
        out += [_obj(f"{m}.{phase}", required=True),
                _q(f"{m}.{phase}.thermal_conductivity", "thermal_conductivity", LENGTH, required=True),
                _q(f"{m}.{phase}.volumetric_heat_capacity", "volumetric_heat_capacity", LENGTH, required=True)]
    out += [_q(f"{m}.volumetric_latent_heat", "volumetric_latent_heat", LENGTH, required=True),
            _q(f"{m}.melting_temperature", "temperature", LENGTH),
            _q(f"{m}.solidus_temperature", "solidus_temperature", LENGTH),
            _q(f"{m}.liquidus_temperature", "liquidus_temperature", LENGTH)]
    return out


def bh_model_slots(m: str) -> list[dict]:
    """A material's ``bh_model``, a nonlinear single-valued B-H curve read by em.magnetostatics3d and
    em.transient_eddy3d: ``frohlich``
    (``initial_relative_permeability`` and ``saturation_flux_density``) or ``table`` (``magnetic_flux_density`` and
    ``magnetic_field`` tagged arrays); the kind checks which keys a type needs."""
    return [_obj(m, read_types=BH_MODEL_READ_TYPES,
                 unread_message="bh_model (a nonlinear B-H curve) is read by em.magnetostatics3d and "
                                "em.transient_eddy3d only; give relative_permeability"),
            _leaf(f"{m}.type", "enum", values=list(BH_MODEL_TYPES), required=True),
            _q(f"{m}.initial_relative_permeability", "initial_relative_permeability", ("BD",)),
            _q(f"{m}.saturation_flux_density", "saturation_flux_density", ("QS",)),
            _q(f"{m}.magnetic_flux_density", "magnetic_flux_density", ("TA",)),
            _q(f"{m}.magnetic_field", "magnetic_field", ("TA",))]


def conductivity_model_slots(m: str) -> list[dict]:
    """A material's ``electrical_conductivity`` model: ``linear_resistivity`` or a ``temperature_table``. The keys
    of each form carry ``models``: they are required, and taken, with that ``model`` only."""
    linear, table = linear_resistivity_slots(m), temperature_table_slots(m, "electrical_conductivity")
    return [_leaf(f"{m}.model", "enum", values=["linear_resistivity", "temperature_table"], required=True),
            *({**e, "models": ["linear_resistivity"]} for e in linear[1:]),
            *({**e, "models": ["temperature_table"]} for e in table[1:])]


def flow_stress_table_slots(m: str) -> list[dict]:
    """A material's ``flow_stress_table``, the tabulated hardening of the explicit J2 plasticity
    (``mechanics.explicit_dynamics3d`` with ``hardening: "table"``): the equivalent plastic strains, from 0 and
    increasing, and the flow stress at each; the kind checks the order and the first stress."""
    return [_obj(m, read_types=EXPLICIT_PLASTICITY_TYPES,
                 unread_message="flow_stress_table (a hardening table) is read by mechanics.explicit_dynamics3d "
                                "(model j2_plasticity, hardening table) only; give the property the physics reads"),
            _q(f"{m}.equivalent_plastic_strain", "equivalent_plastic_strain", ("SL", "TA"), required=True),
            _q(f"{m}.flow_stress", "flow_stress", ("TA",), required=True)]


def temperature_table_slots(m: str, quantity: str = "thermal_conductivity") -> list[dict]:
    """The ``temperature_table`` model of ``quantity`` at ``m``: two to
    ``TEMPERATURE_TABLE_POINTS`` strictly increasing temperatures and as many values, linear
    between them (``materials.check_record_model`` checks the counts and the order)."""
    return [_leaf(f"{m}.model", "enum", values=["temperature_table"], required=True),
            _q(f"{m}.temperature", "temperature", ("TA",), required=True),
            _q(f"{m}.values", quantity, ("TA",), required=True)]


def sutherland_slots(m: str) -> list[dict]:
    """The ``sutherland`` model of a gas's ``dynamic_viscosity`` at ``m``: value(T) = reference_value (T/T_0)^(3/2)
    (T_0 + S)/(T + S), in the temperature range it is given for."""
    return [_leaf(f"{m}.model", "enum", values=["sutherland"], required=True),
            _q(f"{m}.reference_value", "dynamic_viscosity", LENGTH, required=True),
            _q(f"{m}.reference_temperature", "reference_temperature", required=True),
            _q(f"{m}.sutherland_temperature", "sutherland_temperature", required=True),
            _q(f"{m}.temperature_range", "temperature", ("SL", "TA"), required=True)]


def linear_resistivity_slots(m: str) -> list[dict]:
    """The ``linear_resistivity`` conductivity model at ``m``: on the physics entry of a rectangle
    ``joule.temperature2d`` and on a material record (read by region ``joule.temperature2d``
    only; the other electric kinds refuse it by name)."""
    return [_leaf(f"{m}.model", "enum", values=["linear_resistivity"], required=True),
            _q(f"{m}.reference_conductivity", "reference_conductivity", required=True),
            _q(f"{m}.reference_temperature", "reference_temperature", required=True),
            _q(f"{m}.resistivity_temperature_coefficient", "resistivity_temperature_coefficient", required=True),
            _obj(f"{m}.valid", required=True),
            _q(f"{m}.valid.temperature", "temperature", ("SL",), required=True, range=True),
            _refused(f"{m}.reference_resistivity", "E-CONTRACT", "linear_resistivity takes reference_conductivity; "
                                                                 "reference_resistivity is not read"),
            _refused(f"{m}.alpha", "E-KEY-UNKNOWN", '"alpha" is not a key of linear_resistivity; write '
                                                    'resistivity_temperature_coefficient (the slope of the '
                                                    'resistivity, 1/K)'),
            _refused(f"{m}.conductivity_temperature_coefficient", "E-KEY-UNKNOWN",
                     '"conductivity_temperature_coefficient" is not a key of linear_resistivity, which takes '
                     'resistivity_temperature_coefficient (the slope of the resistivity)')]


def _mesh() -> list[dict]:
    c = "mesh.controls[]"
    out = [_q("mesh.element_size", "element_size"),
           _leaf("mesh.element_type", "enum", values=["tetrahedron", "hexahedron"]),
           _q("mesh.minimum_angle", "minimum_angle", default="28 deg", default_if="element_size",
              default_reason="dimensionless default (an angle); meshine's quality bound", maximum="33 deg"),
           _leaf("mesh.subdivision_count", "count_list", quantity="subdivision_count"),
           _leaf("mesh.cell_diagonals", "enum", values=["one_direction", "alternating"],
                 read_types=["mechanics.elasticity2d", "mechanics.plate2d"],
                 unread_message="read by mechanics.elasticity2d rectangles and by mechanics.plate2d only (the other plate and "
                                "shell types always alternate the diagonals); remove it"),
           _q("mesh.element_count_limit", "element_count_limit", ("BC",), default=600000, default_if="element_size",
              default_reason="count default: the E-MESH-ESTIMATE limit"),
           _obj("mesh.grading"), _q("mesh.grading.position", "position", ("SL", "TA"), required=True),
           _q("mesh.grading.near", "element_size", required=True), _q("mesh.grading.far", "element_size", required=True),
           _q("mesh.grading.refinement_distance", "refinement_distance", required=True),
           _list("mesh.controls"), _obj(c), _leaf(f"{c}.select", "selector", required=True),
           _q(f"{c}.element_size", "element_size"), _q(f"{c}.near", "element_size"), _q(f"{c}.far", "element_size"),
           _q(f"{c}.refinement_distance", "refinement_distance"),
           _q(f"{c}.circle_segment_count", "circle_segment_count", ("BC",)),
           _refused(f"{c}.z_divisions", "E-CONTRACT", "z_divisions is not implemented yet (its registry name is "
                                                      "layer_division_count); circle_segment_count, element_size and "
                                                      "the distance grading (near, far, refinement_distance) are")]
    return out


def _derived() -> list[dict]:
    """``results.derived``: the derived-value requests (simcase.derived), evaluated on the saved result."""
    r = "results.derived[]"
    return [_list("results.derived"), _obj(r), _leaf(f"{r}.name", "id", required=True),
            _leaf(f"{r}.type", "enum", required=True,
                  values=["probe", "integral", "average", "maximum", "minimum", "flux", "section"]),
            _leaf(f"{r}.field", "string"), _leaf(f"{r}.component", "string"),
            _list(f"{r}.points"), _q(f"{r}.points[]", "position", ("SL",)),
            _list(f"{r}.regions"), _leaf(f"{r}.regions[]", "string"),
            _leaf(f"{r}.region_boundary", "string"), _list(f"{r}.interface"), _leaf(f"{r}.interface[]", "string"),
            _leaf(f"{r}.exterior", "bool"), _obj(f"{r}.plane"),
            _q(f"{r}.plane.point", "position", ("SL",), required=True),
            _q(f"{r}.plane.normal", "normal_direction", ("SL",), required=True),
            _leaf(f"{r}.time_index", "index"), _leaf(f"{r}.output", "string")]


def shared_slots() -> list[dict]:
    """The slots every format 0.3 document shares, before any kind's physics entries."""
    out = [_leaf("openphysics", "format", required=True), _leaf("name", "string"),
           _refused("units", "E-KEY-UNKNOWN", UNITS_MESSAGE),
           _obj("display_units"), _leaf("display_units.*", "display_unit"),
           _obj("geometry", required=True), _obj("physics", required=True, keys="physics"), _obj("physics.*"),
           _leaf("physics.*.accept", "accept"),
           _obj("mesh"), _obj("study"), _obj("results"),
           _leaf("study.type", "enum", values=["single", "sweep", "transient"]),
           _leaf("study.parameter", "path"), _leaf("study.values", "study_values"),
           _q("study.time", "time", ("TA",)),
           _leaf("results.save_fields", "bool"), _leaf("results.plots", "bool"),
           _leaf("results.mesh_check", "bool", read_types=["mechanics.plate2d", "mechanics.shell3d", "mechanics.shell_modes3d",
                                                          "mechanics.shell_buckling3d", "thermal.steady2d",
                                                          "mechanics.elasticity2d", "mechanics.thermoelastic2d",
                                                          "thermal.steady3d", "mechanics.elasticity3d", "thermal.buoyant3d"],
                 unread_message="read by the plate2d and shell documents of mechanics, and by the documents of "
                                "thermal.steady2d, thermal.steady3d, mechanics.elasticity2d, mechanics.elasticity3d, "
                                "mechanics.thermoelastic2d and thermal.buoyant3d only (a second solve on another grid); "
                                "remove it")]
    out += _derived()
    out += fatigue_life.slots()
    out += crack_life.slots()
    out += (_geometry_flat("rect") + _geometry_flat("regions") + _geometry_v1() + _geometry_machine() + _geometry_frame()
           + _geometry_contact() + _geometry_mesh_file()
           + _materials()
            + _mesh())
    return out


# -- patterns -------------------------------------------------------------------------------------

_TOKEN = re.compile(r'(?P<lit>\["(?:[^"\\]|\\.)*"\])|(?P<item>\[\])|(?P<star>\*)|(?P<name>[A-Za-z_][A-Za-z0-9_]*)'
                    r'|(?P<type>\{[^}]*\})|(?P<form><[a-z0-9_]+>)|(?P<dot>\.)')


class Segment:
    """One pattern segment: a literal key, any key (``*``) or a list item (``[]``), with a guard."""

    __slots__ = ("kind", "name", "types", "form")

    def __init__(self, kind: str, name: str | None = None):
        self.kind, self.name, self.types, self.form = kind, name, None, None

    def matches(self, segment) -> bool:
        if self.kind == "item":
            return isinstance(segment, int)
        if not isinstance(segment, str):
            return False
        return self.kind == "any" or segment == self.name


@lru_cache(maxsize=None)
def compile_pattern(pattern: str) -> tuple[Segment, ...]:
    out: list[Segment] = []
    pos, expect_key = 0, True
    while pos < len(pattern):
        m = _TOKEN.match(pattern, pos)
        if m is None:
            raise ValueError(f"slot pattern {pattern!r}: cannot read {pattern[pos:]!r}")
        pos = m.end()
        kind = m.lastgroup
        if kind == "dot":
            if expect_key:
                raise ValueError(f"slot pattern {pattern!r}: empty segment")
            expect_key = True
        elif kind in ("name", "star", "lit"):
            if not expect_key and kind != "lit":          # a quoted key may follow without a dot
                raise ValueError(f"slot pattern {pattern!r}: missing '.'")
            name = m.group(kind) if kind == "name" else json.loads(m.group(kind)[1:-1]) if kind == "lit" else None
            out.append(Segment("any" if kind == "star" else "key", name))
            expect_key = False
        elif kind == "item":
            if not out:
                raise ValueError(f"slot pattern {pattern!r}: '[]' needs a list before it")
            out.append(Segment("item"))
            expect_key = False
        elif kind == "type":
            if not out or out[-1].kind != "any" or len(out) != 2 or out[0].name != "physics":
                raise ValueError(f"slot pattern {pattern!r}: a type guard follows physics.*")
            out[-1].types = frozenset(t.strip() for t in m.group(kind)[1:-1].split("|"))
        elif kind == "form":
            form = m.group(kind)[1:-1]
            if len(out) != 1 or out[0].name != "geometry" or form not in GEOMETRY_FORMS:
                raise ValueError(f"slot pattern {pattern!r}: a form guard <{'|'.join(GEOMETRY_FORMS)}> follows "
                                 "geometry")
            out[-1].form = form
    if expect_key:
        raise ValueError(f"slot pattern {pattern!r}: ends with '.'")
    return tuple(out)


def geometry_form(geometry) -> str | None:
    """``machine`` for a block with ``machine``, ``frame`` with ``frame``, ``contact`` with ``contact``, ``mesh_file`` with ``mesh_file``, ``v1`` with ``version``, ``regions`` with
    a background or shapes, else ``rect``."""
    if not isinstance(geometry, dict):
        return None
    if "machine" in geometry:
        return "machine"
    if "frame" in geometry:
        return "frame"
    if "contact" in geometry:
        return "contact"
    if "mesh_file" in geometry:
        return "mesh_file"
    if "version" in geometry:
        return "v1"
    if "background" in geometry or "shapes" in geometry:
        return "regions"
    return "rect"


def _guards_hold(segments: tuple[Segment, ...], path, tree) -> bool:
    for i, s in enumerate(segments):
        if s.form is not None and geometry_form(tree.get("geometry") if isinstance(tree, dict) else None) != s.form:
            return False
        if s.types is not None:
            physics = tree.get("physics") if isinstance(tree, dict) else None
            entry = physics.get(path[i]) if isinstance(physics, dict) else None
            if not isinstance(entry, dict) or entry.get("type") not in s.types:
                return False
    return True


#: a path segment's shape when no pattern names it as a literal key there, and a list index's
_OTHER_KEY, _INDEX = object(), object()


class SlotTable:
    """The slots of one document kind: matching, siblings, requirements and defaults."""

    def __init__(self, entries, kind_name: str | None):
        self.kind_name = kind_name
        overrides = {e["pattern"]: e for e in entries if e["kind"] == "override"
                     and e.get("physics_kind") == kind_name}
        self.entries = []
        for e in entries:
            if e["kind"] == "override" or (e.get("physics_kind") not in (None, kind_name)):
                continue
            if e["pattern"] in overrides:
                e = {**e, **{k: v for k, v in overrides[e["pattern"]].items()
                             if k not in ("pattern", "kind", "physics_kind")}}
            self.entries.append((compile_pattern(e["pattern"]), e))
        self._by_length: dict[int, list] = {}
        for compiled, e in self.entries:
            self._by_length.setdefault(len(compiled), []).append((compiled, e))
        # the literal keys any pattern names at each position: a path segment that is none of them
        # matches exactly the patterns that any string matches there
        self._literals: dict[int, set] = {}
        for compiled, _e in self.entries:
            for i, seg in enumerate(compiled):
                if seg.kind == "key":
                    self._literals.setdefault(i, set()).add(seg.name)
        self._matching: dict[tuple, list] = {}
        self._below: dict[tuple, list] = {}

    def _shape(self, path) -> tuple:
        """``path`` as the segment patterns see it: a literal some pattern names at that position, or
        any other string, or a list index. Two paths of one shape match the same patterns, guards aside."""
        out = []
        for i, p in enumerate(path):
            if isinstance(p, str):
                out.append(p if p in self._literals.get(i, ()) else _OTHER_KEY)
            elif isinstance(p, int):
                out.append(_INDEX)
            else:
                return None                          # not a document path: matched pattern by pattern
        return tuple(out)

    def match(self, path, tree) -> list[dict]:
        """Every slot whose pattern matches ``path`` (a list of keys and indices) in ``tree``."""
        shape = self._shape(path)
        candidates = self._matching.get(shape) if shape is not None else None
        if candidates is None:
            candidates = [(compiled, e) for compiled, e in self._by_length.get(len(path), ())
                          if all(s.matches(p) for s, p in zip(compiled, path))]
            if shape is not None:
                self._matching[shape] = candidates
        return [e for compiled, e in candidates if _guards_hold(compiled, path, tree)]

    def children(self, path, tree) -> list[dict]:
        """The slots one segment below ``path`` that name a literal key."""
        shape = self._shape(path)
        candidates = self._below.get(shape) if shape is not None else None
        if candidates is None:
            candidates = [(compiled, e) for compiled, e in self._by_length.get(len(path) + 1, ())
                          if compiled[-1].kind == "key" and all(s.matches(p) for s, p in zip(compiled, path))]
            if shape is not None:
                self._below[shape] = candidates
        return [e for compiled, e in candidates if _guards_hold(compiled[:-1], path, tree)]

    def policy(self) -> dict:
        """The material policy of this kind: the ``materials.*`` slot with its overrides
        (``library``: ``any``, ``vacuum`` or ``none``; ``reads``: physics type -> properties)."""
        return next((e for _c, e in self.entries if e["pattern"] == "materials.*"), {})

    def sibling_names(self, path, tree) -> list[str]:
        return sorted({compile_pattern(e["pattern"])[-1].name for e in self.children(path, tree)
                       if e["kind"] != "refused"})


# -- the generated table --------------------------------------------------------------------------

def _validate(entries) -> None:
    from physmat import units
    seen = set()
    for e in entries:
        compile_pattern(e["pattern"])
        if e["kind"] not in SLOT_KINDS:
            raise ValueError(f"slot {e['pattern']!r}: unknown kind {e['kind']!r}")
        key = (e["pattern"], e.get("physics_kind"), e["kind"] == "override")
        if key in seen:
            raise ValueError(f"slot {e['pattern']!r} is listed twice")
        seen.add(key)
        if e["kind"] == "accept" and e.get("physics_kind") and re.sub(r"\{[^}]*\}", "", e["pattern"]).count(".") == 2:
            raise ValueError(f"slot {e['pattern']!r}: every entry has it (shared_slots); a kind does not add its own")
        for form in e.get("forms", ()):
            if form not in FORMS:
                raise ValueError(f"slot {e['pattern']!r}: unknown form {form!r}")
        if e["kind"] in ("quantity", "material_property") or (e["kind"] == "count_list" and "quantity" in e):
            q = units.quantity(e["quantity"])
            if not {"document", "material"} & set(q.places):
                raise ValueError(f"slot {e['pattern']!r}: {e['quantity']} is not placed in documents or materials")


def _annotatable(entry: dict) -> dict:
    """Every value takes ``{"value": ..., "accept": {...}}``: a warning about it must have a place to be accepted."""
    if entry["kind"] not in ("quantity", "material_property") or "AV" in entry.get("forms", ("AV",)):
        return entry
    return {**entry, "forms": [*entry["forms"], "AV"]}


def generate() -> str:
    """The text of ``slot_table.json``: the shared slots and every built-in kind's (deterministic)."""
    from .registry import kinds
    entries = [dict(e) for e in shared_slots()]
    names = {}
    for kind in kinds():
        if kind.slots is None:
            continue
        names[kind.name] = sorted(kind.types)
        entries += [{**e, "physics_kind": kind.name} for e in kind.slots]
    entries = [_annotatable(e) for e in entries]
    _validate(entries)
    entries.sort(key=lambda e: (e["pattern"], e.get("physics_kind") or "", e["kind"]))
    lines = [json.dumps(e, sort_keys=True, ensure_ascii=False) for e in entries]
    head = json.dumps({"format": TABLE_FORMAT, "kinds": names}, sort_keys=True, ensure_ascii=False)[:-1]
    return (head + ', "note": "generated by python -m simcase.slots --write; do not edit", "slots": [\n'
            + ",\n".join(lines) + "\n]}\n")


@lru_cache(maxsize=1)
def _frozen() -> dict:
    return json.loads(resources.files("simcase").joinpath(TABLE_FILE).read_text(encoding="utf-8"))


@lru_cache(maxsize=None)
def _frozen_table(name: str | None) -> SlotTable:
    return SlotTable(_frozen()["slots"], name)


def table_for(kind) -> SlotTable:
    """The slot table of documents of ``kind``: the frozen file, plus the kind's own slots when
    the file does not list the kind (a kind registered at run time). A kind of the file has one table for the
    life of the process: a sweep reads thousands of documents of one kind."""
    frozen = _frozen()
    if kind is None or kind.slots is None or kind.name in frozen["kinds"]:
        return _frozen_table(None if kind is None else kind.name)
    added = [_annotatable({**e, "physics_kind": kind.name}) for e in kind.slots]
    _validate(added)
    return SlotTable([*frozen["slots"], *added], kind.name)


def _main(argv=None) -> int:
    import argparse
    ap = argparse.ArgumentParser(prog="python -m simcase.slots", description="the generated slot table")
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--check", action="store_true", help="exit 1 when slot_table.json differs from the generator")
    group.add_argument("--write", action="store_true", help="regenerate slot_table.json")
    args = ap.parse_args(argv)
    text = generate()
    target = resources.files("simcase").joinpath(TABLE_FILE)
    if args.write:
        with resources.as_file(target) as path:
            path.write_text(text, encoding="utf-8", newline="\n")
        print(f"wrote {TABLE_FILE}")
        return 0
    current = target.read_text(encoding="utf-8") if target.is_file() else None
    if current != text:
        print(f"{TABLE_FILE} is stale: run python -m simcase.slots --write", file=sys.stderr)
        return 1
    print(f"{TABLE_FILE} is current")
    return 0


if __name__ == "__main__":
    sys.exit(_main())
