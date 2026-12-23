# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Supplied ``em.electrostatic_actuation2d`` documents (the JSON files of ``examples/simcase``)."""

#: a clamped silicon beam, 100 um x 2 um, over a 1 um gap: pull-in is the limit
ACTUATED_BEAM = {
    "openphysics": "0.3", "name": "Clamped beam over an electrode",
    "geometry": {"version": 1, "components": {"switch": {
        "dimension": "2d", "length_unit": "um", "depth": "20 um",
        "domain": {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 3},
        "background": {"material": "physmat:vacuum"},
        "features": [{"name": "beam", "type": "rect", "x": 0, "y": 1, "w": 100, "h": 2, "material": "silicon"}]}}},
    "materials": {"silicon": {"youngs_modulus": "169 GPa", "poisson_ratio": 0.22}},
    "physics": {"actuator": {
        "type": "em.electrostatic_actuation2d", "solid_regions": ["beam"], "ground": ["bottom"],
        "prescribed_displacement": {"left": {"x": "0 um", "y": "0 um"}, "right": {"x": "0 um", "y": "0 um"}},
        "prescribed_electric_potential": {"unit": "V", "values": [50, 100, 150]}, "maximum_travel": 0.45}},
    "mesh": {"element_size": "1 um"},
}

#: a soft layer as thick as the gap, a periodic cell with rollers: its surface ripples before the voltage maximum
RIPPLING_LAYER = {
    "openphysics": "0.3", "name": "Soft layer that ripples before pull-in",
    "geometry": {"version": 1, "components": {"cell": {
        "dimension": "2d", "length_unit": "um", "depth": None,
        "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 20},
        "background": {"material": "physmat:vacuum"},
        "features": [{"name": "layer", "type": "rect", "x": 0, "y": 10, "w": 20, "h": 10, "material": "elastomer"}]}}},
    "materials": {"elastomer": {"youngs_modulus": "1 MPa", "poisson_ratio": 0.3}},
    "physics": {"actuator": {
        "type": "em.electrostatic_actuation2d", "solid_regions": ["layer"], "ground": ["bottom"],
        "prescribed_displacement": {"top": {"x": "0 um", "y": "0 um"}, "left": {"x": "0 um"}, "right": {"x": "0 um"}},
        "sliding_boundary": ["left", "right"],
        "prescribed_electric_potential": {"unit": "V", "values": [1000, 2500]}, "maximum_travel": 0.45}},
    "mesh": {"element_size": "2.5 um"},
}
