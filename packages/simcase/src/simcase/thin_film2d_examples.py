# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped ``flow.thin_film2d`` examples (``examples/simcase/thin_film_*.json``), as ``simcase.examples`` lists them."""

_AMBIENT = "0 Pa"
_STUDY = {"study": {"type": "single"}, "results": {"save_fields": True, "plots": False}}

#: a 50 mm shaft in a 25 mm wide bearing unrolled along its circumference (2 pi 25 mm), eccentricity 0.6, turning at 5 m/s: the
#: oil enters at 0.2 MPa through an axial groove at the largest gap (both ends of the rectangle) and leaves at the sides
THIN_FILM_JOURNAL_BEARING = {
    "openphysics": "0.3", "name": "Journal bearing with an axial groove",
    "geometry": {"version": 1, "components": {"film": {
        "dimension": "2d", "length_unit": "mm", "depth": None,
        "domain": {"xmin": 0, "xmax": 157.079632679, "ymin": 0, "ymax": 25}, "background": {"material": "oil"}}}},
    "materials": {"oil": {"source": "document value: a mineral oil near its working temperature", "dynamic_viscosity": "0.02 Pa s",
                          "mass_density": "860 kg/m^3"}},
    "physics": {"bearing": {
        "type": "flow.thin_film2d", "film": "liquid",
        "gap": {"type": "journal", "radius": "25 mm", "radial_clearance": "25 um", "eccentricity_ratio": 0.6,
                "smallest_gap_at": "78.5398163395 mm"},
        "wall_velocity": {"lower": ["5 m/s", "0 m/s"]},
        "prescribed_pressure": {"left": "0.2 MPa", "right": "0.2 MPa", "bottom": _AMBIENT, "top": _AMBIENT},
        "cavitation": "mass-conserving", "cavitation_pressure": "0 Pa"}},
    "mesh": {"element_size": "1.5 mm"}, **_STUDY}

#: a 50 mm x 50 mm pad whose gap narrows from 40 um to 20 um along the motion, at 5 m/s
THIN_FILM_THRUST_PAD = {
    "openphysics": "0.3", "name": "Inclined thrust pad",
    "geometry": {"version": 1, "components": {"pad": {
        "dimension": "2d", "length_unit": "mm", "depth": None,
        "domain": {"xmin": 0, "xmax": 50, "ymin": 0, "ymax": 50}, "background": {"material": "oil"}}}},
    "materials": {"oil": {"source": "document value: a mineral oil near its working temperature", "dynamic_viscosity": "0.02 Pa s",
                          "mass_density": "860 kg/m^3"}},
    "physics": {"pad": {
        "type": "flow.thin_film2d", "film": "liquid",
        "gap": {"type": "linear", "gap": "40 um", "gradient": [-0.0004, 0]},
        "wall_velocity": {"lower": ["5 m/s", "0 m/s"]},
        "prescribed_pressure": {"left": _AMBIENT, "right": _AMBIENT, "bottom": _AMBIENT, "top": _AMBIENT},
        "cavitation_pressure": "0 Pa"}},
    "mesh": {"element_size": "1.5 mm"}, **_STUDY}

#: a 400 um x 200 um plate that vibrates at 100 kHz over a 2 um gap of air, open on all sides
THIN_FILM_SQUEEZED_PLATE = {
    "openphysics": "0.3", "name": "MEMS plate over an air gap",
    "geometry": {"version": 1, "components": {"plate": {
        "dimension": "2d", "length_unit": "um", "depth": None,
        "domain": {"xmin": 0, "xmax": 400, "ymin": 0, "ymax": 200}, "background": {"material": "air"}}}},
    "materials": {"air": {"source": "document value: air near 20 degC", "dynamic_viscosity": "1.82e-5 Pa s",
                          "mass_density": "1.2 kg/m^3"}},
    "physics": {"air_gap": {
        "type": "flow.thin_film2d", "film": "squeeze", "gap": {"type": "uniform", "gap": "2 um"},
        "absolute_pressure": "101.325 kPa", "displacement": "1 nm", "frequency": "100 kHz",
        "vented_boundaries": ["left", "right", "bottom", "top"], "slip_model": "first-order", "mean_free_path": "66 nm"}},
    "mesh": {"element_size": "5 um"}, **_STUDY}
