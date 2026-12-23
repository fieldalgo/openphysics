# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped ``thermal.participating_radiation2d`` examples (``examples/simcase/participating_*.json``), as
``simcase.examples`` lists them."""

_RESULTS = {"save_fields": True, "plots": False}


def _box(width, height, unit, material):
    return {"version": 1, "components": {"medium": {
        "dimension": "2d", "length_unit": unit, "depth": None,
        "domain": {"xmin": 0, "xmax": width, "ymin": 0, "ymax": height}, "background": {"material": material}}}}


#: a 1 m layer of grey gas between black walls at 1000 K and 500 K; k gives k beta/(4 sigma T^3) = 0.1 at 1000 K
PARTICIPATING_GAS_SLAB = {
    "openphysics": "0.3",
    "name": "Conduction and radiation across a gas layer",
    "geometry": _box(1, 0.1, "m", "gas"),
    "materials": {"gas": {"thermal_conductivity": "22.68 W/(m K)", "absorption_coefficient": "1 1/m",
                          "source": "illustrative values: conduction and radiation of similar size, not a real gas"}},
    "physics": {"heat": {
        "type": "thermal.participating_radiation2d", "method": "discrete-ordinates",
        "angular_quadrature": {"polar": 8, "azimuthal": 32},
        "prescribed_temperature": {"left": "1000 K", "right": "500 K"},
        "wall_radiation": {"left": {"emissivity": 1}, "right": {"emissivity": 1}}, "symmetry": ["bottom", "top"]}},
    "mesh": {"element_size": "25 mm"}, "study": {"type": "single"}, "results": dict(_RESULTS)}

#: a 1 m square of burning gas over a cooled load, with insulated refractory walls
PARTICIPATING_FURNACE_SQUARE = {
    "openphysics": "0.3",
    "name": "Square furnace with a cooled load",
    "geometry": _box(1, 1, "m", "gas"),
    "materials": {"gas": {"thermal_conductivity": "5 W/(m K)", "absorption_coefficient": "0.5 1/m",
                          "source": "illustrative grey gas; the conductivity is an effective value for a stirred gas"}},
    "physics": {"heat": {
        "type": "thermal.participating_radiation2d", "method": "discrete-ordinates",
        "angular_quadrature": {"polar": 4, "azimuthal": 16},
        "heat_source_density": "100000 W/m^3", "prescribed_temperature": {"bottom": "800 K"},
        "wall_radiation": {"bottom": {"emissivity": 0.8}, "left": {"emissivity": 0.6}, "right": {"emissivity": 0.6},
                           "top": {"emissivity": 0.6}}}},
    "mesh": {"element_size": "50 mm"}, "study": {"type": "single"}, "results": dict(_RESULTS)}

#: a 50 mm layer of fibrous insulation between plates at 800 K and 300 K: optically thick, mostly scattering
PARTICIPATING_FIBROUS_INSULATION = {
    "openphysics": "0.3",
    "name": "Heat through fibrous insulation",
    "geometry": _box(50, 10, "mm", "fibres"),
    "materials": {"fibres": {"thermal_conductivity": "0.03 W/(m K)", "absorption_coefficient": "50 1/m",
                             "scattering_coefficient": "950 1/m",
                             "source": "illustrative values, not a product: isotropic scattering, air between fibres"}},
    "physics": {"heat": {
        "type": "thermal.participating_radiation2d", "method": "p1",
        "prescribed_temperature": {"left": "800 K", "right": "300 K"},
        "wall_radiation": {"left": {"emissivity": 0.8}, "right": {"emissivity": 0.8}}, "symmetry": ["bottom", "top"]}},
    "mesh": {"element_size": "0.5 mm"}, "study": {"type": "single"}, "results": dict(_RESULTS)}
