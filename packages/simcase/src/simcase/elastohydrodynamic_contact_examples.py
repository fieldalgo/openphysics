# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped lubricated contacts (``examples/simcase/ehl_*.json``), as ``simcase.examples`` lists them.

The oil has round numbers of the size of an ISO VG 46 mineral oil; they are document values, not a product's.

- ``ehl_ball_on_race``: one ball of a deep groove bearing on its inner race at 70 degC.
- ``ehl_roller_on_flat``: a steel roller on a flat, a line contact.
- ``ehl_sliding_rollers``: two steel rollers that slide on each other, with the heat of the film.
"""

_STEEL = {"youngs_modulus": "207 GPa", "poisson_ratio": 0.3, "source": "document values"}
_OIL = {"data_sheet": {"temperature": ["40 degC", "100 degC"], "kinematic_viscosity": ["46 mm^2/s", "6.8 mm^2/s"],
                       "mass_density": "870 kg/m^3", "density_temperature": "15 degC",
                       "isobaric_expansion_coefficient": "7e-4 1/K"},
        "pressure_viscosity_coefficient": "2e-8 1/Pa",
        "source": "document values of the size of those of an ISO VG 46 mineral oil; not a product's data"}


def _document(name, contact, physics):
    return {"openphysics": "0.3", "name": name, "geometry": {"contact": {"version": 1, **contact}},
            "materials": {"steel": dict(_STEEL), "oil": {**_OIL, "data_sheet": dict(_OIL["data_sheet"])}},
            "physics": {"contact": {"type": "mechanics.elastohydrodynamic_contact", "lubricant": "oil", **physics}},
            "study": {"type": "single"}, "results": {"save_fields": True, "plots": False}}


EHL_BALL_ON_RACE = _document(
    "Oil film between a ball and the inner race of a deep groove bearing",
    {"shape": "point", "bodies": {
        "ball": {"radius": ["6.35 mm", "6.35 mm"], "material": "steel", "rms_roughness": "0.02 um"},
        "race": {"radius": ["19.65 mm", "-6.6 mm"], "material": "steel", "rms_roughness": "0.05 um"}}},
    {"temperature": "70 degC", "force": "200 N", "wall_velocity": {"ball": "5 m/s", "race": "5 m/s"}})

EHL_ROLLER_ON_FLAT = _document(
    "Oil film under a steel roller on a flat",
    {"shape": "line", "length": "10 mm", "bodies": {
        "roller": {"radius": ["10 mm"], "material": "steel", "rms_roughness": "0.05 um"},
        "flat": {"radius": ["flat"], "material": "steel", "rms_roughness": "0.05 um"}}},
    {"temperature": "60 degC", "force": "1 kN", "wall_velocity": {"roller": "2 m/s", "flat": "2 m/s"}})

EHL_SLIDING_ROLLERS = _document(
    "Oil film between two sliding steel rollers, with its heat",
    {"shape": "line", "length": "10 mm", "bodies": {
        "driver": {"radius": ["20 mm"], "material": "steel", "rms_roughness": "0.03 um"},
        "follower": {"radius": ["20 mm"], "material": "steel", "rms_roughness": "0.03 um"}}},
    {"temperature": "60 degC", "force": "500 N", "wall_velocity": {"driver": "3 m/s", "follower": "2 m/s"}, "heat": True,
     "accept": {"W-EHL-FRICTION": "the oil does not thin or yield here"}})
EHL_SLIDING_ROLLERS["materials"]["steel"].update(thermal_conductivity="47 W/(m K)", mass_density="7850 kg/m^3", specific_heat_capacity="460 J/(kg K)")
EHL_SLIDING_ROLLERS["materials"]["oil"].update(thermal_conductivity="0.14 W/(m K)", specific_heat_capacity="2000 J/(kg K)")
